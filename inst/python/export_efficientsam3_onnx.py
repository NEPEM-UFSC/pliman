"""
Export EfficientSAM3 (SimonZeng7108/efficientsam3, Apache-2.0 code; public weights at
Simon7108528/EfficientSAM3) to ONNX graphs compatible with pliman's run_sam3_cpp() and
sam3_decoder.onnx (FP32).

Graphs exported (FP32 by default for native DirectML / CPU speed):

  efficientsam3_vision_encoder.onnx
      images [B, 3, 1008, 1008]  (x / 255 - 0.5) / 0.5
      -> fpn_feat_0 [B, 256, 288, 288], fpn_feat_1 [B, 256, 144, 144],
         fpn_feat_2 [B, 256, 72, 72],  fpn_pos_2  [B, 256, 72, 72]

  efficientsam3_text_encoder.onnx
      input_ids [B, 32] int64, attention_mask [B, 32] int64
      -> text_features [B, 32, 256] float32, text_mask [B, 32] bool (True = valid)
      (slices first 16 tokens for MobileCLIP-S0 ctx=16 and right-pads 16..31 with
       zeros / False so it plugs directly into SAM 3's 32-token decoder)

Usage example:
  python export_efficientsam3_onnx.py ^
      --efficientsam3-repo path/to/efficientsam3 ^
      --checkpoint efficientsam3_repvit.pt ^
      --backbone-type repvit --model-name m1.1 ^
      --output-dir models ^
      --decoder-onnx models/sam3_decoder.onnx ^
      --validate image.jpg --text "seed"
"""

import argparse
import gc
import sys
from pathlib import Path

import numpy as np
import onnx
import onnxruntime as ort
import torch
import torch.nn as nn
from PIL import Image


DEFAULT_HF_REPO = "Simon7108528/EfficientSAM3"
BACKBONE_DEFAULTS = {
    "efficientvit": ("b1", "efficientsam3_ft/efficientsam3_efficientvit.pt"),
    "repvit": ("m1.1", "efficientsam3_ft/efficientsam3_repvit.pt"),
    "tinyvit": ("11m", "efficientsam3_ft/efficientsam3_tinyvit.pt"),
}


class EfficientSam3VisionEncoderWrapper(nn.Module):
    """Wraps EfficientSAM3's student backbone + Sam3DualViTDetNeck."""

    def __init__(self, vision_backbone: nn.Module):
        super().__init__()
        self.vision_backbone = vision_backbone

    def forward(self, images: torch.Tensor):
        sam3_out, sam3_pos, _, _ = self.vision_backbone(images)
        return sam3_out[0], sam3_out[1], sam3_out[2], sam3_pos[2]


class EfficientSam3TextEncoderWrapper(nn.Module):
    """Wraps MobileCLIP-S0 TextStudentEncoder (ctx=16) with 32-token I/O for sam3_decoder.onnx."""

    def __init__(self, language_backbone: nn.Module, ctx_len: int = 16, out_len: int = 32):
        super().__init__()
        self.encoder = language_backbone.encoder
        self.projector = language_backbone.projector
        self.ctx_len = int(ctx_len)
        self.out_len = int(out_len)

    def forward(self, input_ids: torch.Tensor, attention_mask: torch.Tensor):
        ids_ctx = input_ids[:, : self.ctx_len]
        mask_ctx = attention_mask[:, : self.ctx_len] > 0
        # SimpleTokenizer uses 0 for padding; replace any other pad token id (e.g. 49407) with 0.
        ids_ctx = torch.where(mask_ctx, ids_ctx, torch.zeros_like(ids_ctx))

        input_embeds = self.encoder.forward_embedding(ids_ctx)
        text_memory = self.encoder(
            input_embeds, return_all_tokens=True, input_is_embeddings=True
        )
        feats_ctx = self.projector(text_memory)  # [B, ctx_len, 256]

        pad_len = self.out_len - self.ctx_len
        if pad_len > 0:
            bsz = feats_ctx.shape[0]
            dim = feats_ctx.shape[2]
            zero_feats = torch.zeros(
                (bsz, pad_len, dim), dtype=feats_ctx.dtype, device=feats_ctx.device
            )
            zero_mask = torch.zeros(
                (bsz, pad_len), dtype=torch.bool, device=mask_ctx.device
            )
            text_features = torch.cat([feats_ctx, zero_feats], dim=1)
            text_mask = torch.cat([mask_ctx, zero_mask], dim=1)
        else:
            text_features = feats_ctx[:, : self.out_len, :]
            text_mask = mask_ctx[:, : self.out_len]

        return text_features, text_mask


def _strip_reshape_allowzero(onnx_path: Path) -> int:
    """Remove allowzero=1 from Reshape nodes for DirectML compatibility."""
    model = onnx.load(str(onnx_path))
    changed = 0
    for node in model.graph.node:
        if node.op_type == "Reshape":
            for attr in list(node.attribute):
                if attr.name == "allowzero" and attr.i != 0:
                    node.attribute.remove(attr)
                    changed += 1
    if changed > 0:
        onnx.save(model, str(onnx_path))
    return changed


def _annotate_onnx_metadata(onnx_path: Path, props: dict[str, str]) -> None:
    if not props:
        return
    model = onnx.load(str(onnx_path))
    existing = {p.key: p for p in model.metadata_props}
    for k, v in props.items():
        if k in existing:
            existing[k].value = str(v)
        else:
            p = model.metadata_props.add()
            p.key = k
            p.value = str(v)
    onnx.save(model, str(onnx_path))


def _convert_to_fp16(src_path: Path, dst_path: Path) -> None:
    from onnxconverter_common import float16

    model = onnx.load(str(src_path))
    model_fp16 = float16.convert_float_to_float16(
        model,
        keep_io_types=True,
        disable_shape_infer=True,
    )
    onnx.save(model_fp16, str(dst_path))


def _preprocess_image_nchw(image_path: Path, size: int = 1008) -> tuple[np.ndarray, Image.Image]:
    pil = Image.open(image_path).convert("RGB")
    resized = pil.resize((size, size), Image.BILINEAR)
    arr = np.asarray(resized, dtype=np.float32) / 255.0
    arr = (arr - 0.5) / 0.5
    nchw = np.transpose(arr, (2, 0, 1))[None, ...].astype(np.float32)
    return nchw, pil


def _onnx_sigmoid(x: np.ndarray) -> np.ndarray:
    x_clip = np.clip(x, -60.0, 60.0)
    return 1.0 / (1.0 + np.exp(-x_clip))


def _validate_parity(
    model,
    tokenizer,
    vision_onnx: Path,
    text_onnx: Path,
    decoder_onnx: Path | None,
    image_path: Path,
    text_prompt: str,
    box_xyxy: str | None = None,
    conf_threshold: float = 0.25,
) -> None:
    from sam3.model.data_misc import FindStage
    from sam3.model import box_ops

    print("\n" + "=" * 72)
    print(f"PARITY VALIDATION on {image_path} | prompt={text_prompt!r} | box={box_xyxy}")
    print("=" * 72)

    nchw, pil = _preprocess_image_nchw(image_path, 1008)
    orig_w, orig_h = pil.size
    px = torch.from_numpy(nchw)

    # Parse optional exemplar box in image pixels -> normalized cx,cy,w,h
    has_box = bool(box_xyxy)
    if has_box:
        x1, y1, x2, y2 = [float(v) for v in box_xyxy.split(",")]
        cx = ((x1 + x2) * 0.5) / orig_w
        cy = ((y1 + y2) * 0.5) / orig_h
        bw = abs(x2 - x1) / orig_w
        bh = abs(y2 - y1) / orig_h
        pt_boxes = torch.tensor([[[cx, cy, bw, bh]]], dtype=torch.float32)
        pt_labels = torch.tensor([[True]], dtype=torch.bool)
        ort_boxes = np.array([[[cx, cy, bw, bh]]], dtype=np.float32)
        ort_box_labels = np.array([[1]], dtype=np.int64)
    else:
        ort_boxes = np.zeros((1, 1, 4), dtype=np.float32)
        ort_box_labels = np.array([[-10]], dtype=np.int64)

    # 1. PyTorch forward_grounding (raw logits + boxes using exact same nchw input)
    with torch.no_grad():
        backbone_out = model.backbone.forward_image(px)
        text_out = model.backbone.forward_text([text_prompt], device="cpu")
        backbone_out.update(text_out)

        geom = model._get_dummy_prompt(num_prompts=1)
        if has_box:
            geom.append_boxes(pt_boxes, pt_labels)
        find_stage = FindStage(
            img_ids=torch.tensor([0], dtype=torch.long),
            text_ids=torch.tensor([0], dtype=torch.long),
            input_boxes=None,
            input_boxes_mask=None,
            input_boxes_label=None,
            input_points=None,
            input_points_mask=None,
        )
        pt_out = model.forward_grounding(
            backbone_out=backbone_out,
            find_input=find_stage,
            geometric_prompt=geom,
            find_target=None,
        )
        pt_boxes_xyxy = box_ops.box_cxcywh_to_xyxy(pt_out["pred_boxes"]).cpu().numpy()
        pt_logits = pt_out["pred_logits"].squeeze(-1).cpu().numpy()
        pt_presence = pt_out["presence_logit_dec"].squeeze(-1).cpu().numpy()
        pt_scores = _onnx_sigmoid(pt_logits) * _onnx_sigmoid(pt_presence)[:, None]

    # 2. ONNX Vision & Text check against PyTorch internals
    so_v = ort.InferenceSession(str(vision_onnx), providers=["CPUExecutionProvider"])
    v_outs = so_v.run(None, {"images": nchw})
    fpn0, fpn1, fpn2, pos2 = v_outs

    fpn2_diff = float(np.max(np.abs(fpn2 - backbone_out["backbone_fpn"][2].cpu().numpy())))
    pos2_diff = float(np.max(np.abs(pos2 - backbone_out["vision_pos_enc"][2].cpu().numpy())))
    print(f"Vision FPN2 max_abs_diff vs PyTorch: {fpn2_diff:.6e}")
    print(f"Vision POS2 max_abs_diff vs PyTorch: {pos2_diff:.6e}")

    tok_16 = tokenizer([text_prompt], context_length=16).numpy().astype(np.int64)
    input_ids = np.zeros((1, 32), dtype=np.int64)
    attn_mask = np.zeros((1, 32), dtype=np.int64)
    input_ids[:, :16] = tok_16
    attn_mask[:, :16] = (tok_16 != 0).astype(np.int64)

    so_t = ort.InferenceSession(str(text_onnx), providers=["CPUExecutionProvider"])
    text_features, text_mask = so_t.run(
        None, {"input_ids": input_ids, "attention_mask": attn_mask}
    )
    pt_lang_feats = text_out["language_features"].transpose(0, 1).cpu().numpy()  # [1, 16, 256]
    txt_diff = float(np.max(np.abs(text_features[:, :16, :] - pt_lang_feats)))
    print(f"Text features (ctx=16) max_abs_diff vs PyTorch: {txt_diff:.6e}")
    print(f"Text mask valid tokens: {int(text_mask.sum())} (expected {int(attn_mask.sum())})")

    if decoder_onnx is None or not decoder_onnx.exists():
        print("Skipping decoder comparison (--decoder-onnx not provided or missing).")
        return

    so_d = ort.InferenceSession(str(decoder_onnx), providers=["CPUExecutionProvider"])
    pred_masks, pred_boxes, pred_logits, presence_logits = so_d.run(
        None,
        {
            "fpn_feat_0": fpn0,
            "fpn_feat_1": fpn1,
            "fpn_feat_2": fpn2,
            "fpn_pos_2": pos2,
            "text_features": text_features,
            "text_mask": text_mask,
            "input_boxes": ort_boxes,
            "input_boxes_labels": ort_box_labels,
        },
    )
    ort_scores = _onnx_sigmoid(pred_logits) * _onnx_sigmoid(presence_logits.reshape(-1, 1))

    diff_boxes = float(np.max(np.abs(pred_boxes - pt_boxes_xyxy)))
    diff_logits = float(np.max(np.abs(pred_logits - pt_logits)))
    diff_pres = float(np.max(np.abs(presence_logits.reshape(-1) - pt_presence.reshape(-1))))
    diff_scores = float(np.max(np.abs(ort_scores - pt_scores)))

    n_pt = int((pt_scores[0] >= conf_threshold).sum())
    n_ort = int((ort_scores[0] >= conf_threshold).sum())
    print(f"Decoder parity vs PyTorch (using {decoder_onnx.name}):")
    print(f"  pred_boxes      max_abs_diff = {diff_boxes:.6e}")
    print(f"  pred_logits     max_abs_diff = {diff_logits:.6e}")
    print(f"  presence_logits max_abs_diff = {diff_pres:.6e}")
    print(f"  scores          max_abs_diff = {diff_scores:.6e}")
    print(f"  detections >= {conf_threshold}: PyTorch={n_pt}, ONNX={n_ort}")
    top5_pt = np.sort(pt_scores[0])[::-1][:5]
    top5_ort = np.sort(ort_scores[0])[::-1][:5]
    print(f"  top-5 scores PyTorch: {[round(float(x), 4) for x in top5_pt]}")
    print(f"  top-5 scores ONNX   : {[round(float(x), 4) for x in top5_ort]}")


def parse_args():
    p = argparse.ArgumentParser(description="Export EfficientSAM3 to FP32 ONNX for pliman.")
    p.add_argument(
        "--efficientsam3-repo",
        default=None,
        help="Path to local clone of SimonZeng7108/efficientsam3 (containing sam3/).",
    )
    p.add_argument(
        "--backbone-type",
        choices=["efficientvit", "repvit", "tinyvit"],
        default="tinyvit",
    )
    p.add_argument(
        "--model-name",
        default=None,
        help="Backbone variant (default: b1 for efficientvit, m1.1 for repvit, 11m for tinyvit).",
    )
    p.add_argument("--checkpoint", default=None, help="Path to local Stage 3 .pt checkpoint.")
    p.add_argument(
        "--hf-file",
        default=None,
        help="Filename inside Simon7108528/EfficientSAM3 if --checkpoint is omitted.",
    )
    p.add_argument("--text-encoder-type", default="MobileCLIP-S0")
    p.add_argument("--text-context-length", type=int, default=16)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--prefix", default="efficientsam3")
    p.add_argument("--opset", type=int, default=17)
    p.add_argument("--fp16", action="store_true", help="Also write *_fp16.onnx files.")
    p.add_argument(
        "--decoder-onnx",
        default=None,
        help="Existing sam3_decoder.onnx to validate end-to-end parity against.",
    )
    p.add_argument("--validate", default=None, help="Image path for parity validation.")
    p.add_argument("--text", default="seed", help="Prompt text for --validate.")
    p.add_argument(
        "--box",
        default=None,
        help="Optional exemplar box 'xmin,ymin,xmax,ymax' in pixels for --validate.",
    )
    p.add_argument("--conf", type=float, default=0.25, help="Confidence threshold for summary.")
    return p.parse_args()


def main():
    args = parse_args()
    default_mname, default_hf_file = BACKBONE_DEFAULTS[args.backbone_type]
    model_name = args.model_name or default_mname
    hf_file = args.hf_file or default_hf_file

    if args.efficientsam3_repo:
        repo_sam3_dir = Path(args.efficientsam3_repo).resolve() / "sam3"
        if not (repo_sam3_dir / "sam3").exists():
            raise FileNotFoundError(f"Could not find sam3 package under {repo_sam3_dir}")
        sys.path.insert(0, str(repo_sam3_dir))

    from sam3.model_builder import build_efficientsam3_image_model

    ckpt_path = args.checkpoint
    if ckpt_path is None:
        from huggingface_hub import hf_hub_download

        print(f"Downloading {hf_file} from {DEFAULT_HF_REPO}...")
        ckpt_path = hf_hub_download(repo_id=DEFAULT_HF_REPO, filename=hf_file)

    print(f"Loading EfficientSAM3 ({args.backbone_type}/{model_name}) from {ckpt_path}...")
    model = build_efficientsam3_image_model(
        checkpoint_path=str(ckpt_path),
        backbone_type=args.backbone_type,
        model_name=model_name,
        text_encoder_type=args.text_encoder_type,
        text_encoder_context_length=args.text_context_length,
        load_from_HF=False,
        device="cpu",
    )
    model.eval()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    vision_onnx = out_dir / f"{args.prefix}_vision_encoder.onnx"
    text_onnx = out_dir / f"{args.prefix}_text_encoder.onnx"

    meta = {
        "pliman.model": "efficientsam3",
        "pliman.backbone": f"{args.backbone_type}:{model_name}",
        "pliman.text_encoder": args.text_encoder_type,
        "pliman.text_context_length": str(args.text_context_length),
    }

    # 1. Export Vision Encoder
    vision_wrapper = EfficientSam3VisionEncoderWrapper(model.backbone.vision_backbone).eval()
    dummy_img = torch.randn(1, 3, 1008, 1008, dtype=torch.float32)
    print(f"Exporting vision encoder -> {vision_onnx}")
    with torch.no_grad():
        torch.onnx.export(
            vision_wrapper,
            dummy_img,
            str(vision_onnx),
            input_names=["images"],
            output_names=["fpn_feat_0", "fpn_feat_1", "fpn_feat_2", "fpn_pos_2"],
            dynamic_axes={
                "images": {0: "batch"},
                "fpn_feat_0": {0: "batch"},
                "fpn_feat_1": {0: "batch"},
                "fpn_feat_2": {0: "batch"},
                "fpn_pos_2": {0: "batch"},
            },
            opset_version=args.opset,
            dynamo=False,
        )
    stripped_v = _strip_reshape_allowzero(vision_onnx)
    _annotate_onnx_metadata(vision_onnx, meta)
    onnx.checker.check_model(str(vision_onnx))
    print(
        f"Vision ONNX saved ({vision_onnx.stat().st_size / 1e6:.1f} MB; "
        f"stripped allowzero={stripped_v})."
    )

    # 2. Export Text Encoder (ctx=16 wrapped as [B, 32] I/O)
    text_wrapper = EfficientSam3TextEncoderWrapper(
        model.backbone.language_backbone,
        ctx_len=args.text_context_length,
        out_len=32,
    ).eval()
    dummy_ids = torch.full((1, 32), 49407, dtype=torch.int64)
    dummy_ids[0, 0] = 49406
    dummy_ids[0, 1] = 100
    dummy_mask = torch.zeros((1, 32), dtype=torch.int64)
    dummy_mask[0, :3] = 1
    print(f"Exporting text encoder -> {text_onnx}")
    with torch.no_grad():
        torch.onnx.export(
            text_wrapper,
            (dummy_ids, dummy_mask),
            str(text_onnx),
            input_names=["input_ids", "attention_mask"],
            output_names=["text_features", "text_mask"],
            dynamic_axes={
                "input_ids": {0: "batch"},
                "attention_mask": {0: "batch"},
                "text_features": {0: "batch"},
                "text_mask": {0: "batch"},
            },
            opset_version=args.opset,
            dynamo=False,
        )
    stripped_t = _strip_reshape_allowzero(text_onnx)
    _annotate_onnx_metadata(text_onnx, meta)
    onnx.checker.check_model(str(text_onnx))
    print(
        f"Text ONNX saved ({text_onnx.stat().st_size / 1e6:.1f} MB; "
        f"stripped allowzero={stripped_t})."
    )

    if args.fp16:
        for src in (vision_onnx, text_onnx):
            dst = src.with_name(src.stem + "_fp16.onnx")
            _convert_to_fp16(src, dst)
            _annotate_onnx_metadata(dst, meta)
            print(f"FP16 ONNX saved ({dst.stat().st_size / 1e6:.1f} MB): {dst}")

    if args.validate:
        dec_path = Path(args.decoder_onnx) if args.decoder_onnx else None
        _validate_parity(
            model=model,
            tokenizer=model.backbone.language_backbone.tokenizer,
            vision_onnx=vision_onnx,
            text_onnx=text_onnx,
            decoder_onnx=dec_path,
            image_path=Path(args.validate),
            text_prompt=args.text,
            box_xyxy=args.box,
            conf_threshold=args.conf,
        )

    del model
    gc.collect()


if __name__ == "__main__":
    main()
