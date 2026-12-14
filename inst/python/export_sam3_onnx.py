"""
Export Meta's SAM 3 (Segment Anything with Concepts) to the three ONNX graphs used by
pliman (model = "sam3" in yolo_dataset_export() and image_segment_dl()).

Graphs (inputs -> outputs):

  sam3_vision_encoder.onnx  images [1, 3, 1008, 1008]  RGB stretched to 1008 x 1008,
                            (x / 255 - 0.5) / 0.5
                            -> fpn_feat_0, fpn_feat_1, fpn_feat_2, fpn_pos_2
  sam3_text_encoder.onnx    input_ids, attention_mask int64 [1, 32]  CLIP BPE ids,
                            padded with 49407
                            -> text_features [1, 32, 256], text_mask bool [1, 32]
  sam3_decoder.onnx         the four FPN maps, text_features, text_mask,
                            input_boxes [1, N, 4] (cx, cy, w, h normalized),
                            input_boxes_labels int64 [1, N] (1 positive exemplar,
                            0 negative, -10 = no box)
                            -> pred_masks [1, Q, 288, 288] (logits),
                               pred_boxes [1, Q, 4] (x1, y1, x2, y2 normalized),
                               pred_logits [1, Q], presence_logits [1, 1]

With --fp16 each graph is also written as *_fp16.onnx: weights and activations in
float16, inputs and outputs kept in float32 (pliman converts either way). RoiAlign and
the other ops in onnxruntime's default block list stay in float32.

With --int8 the vision encoder and the decoder are also written as *_int8.onnx by
quantize_sam3_int8.py (dynamic quantization: MatMul / Gemm weights in int8 per channel,
activations quantized at run time); pliman pairs them with the fp16 text encoder (in INT8
it lost most detections). The INT8 graphs are for the CPU; they do not save GPU memory.

Usage (needs a GPU only for speed; the weights are gated on Hugging Face, accept the
SAM License at https://huggingface.co/facebook/sam3 and run `hf auth login` first):

  pip install torch torchvision "transformers==5.0.*" onnx onnxruntime onnxconverter-common

The wrappers use transformers internals that changed after 5.0 (create_bidirectional_mask's
`input_embeds` was renamed `inputs_embeds` in 5.3, and Sam3ViTRotaryEmbedding no longer takes
end_x / end_y / scale in later 5.x releases), so pin transformers 5.0 for the export.
Exporting the vision encoder in float32 traces attention over 5,184 tokens: it needs more than
8 GB of RAM on the CPU (use a GPU or a larger machine).
  hf download facebook/sam3 --local-dir sam3-hf
  python export_sam3_onnx.py --model-path sam3-hf --output-dir sam3-onnx --fp16 \
      --validate image.jpg --text "capsule"

--validate runs the fp32 graphs and each reduced precision written (fp16, int8) on the
image with onnxruntime and reports how far their detections are from the fp32 ones;
check it before publishing those files. The SAM License is copied next to the graphs as sam3_LICENSE.txt: it must
travel with them (section 1.b.i).

To publish for pliman, upload the graphs (*.onnx, *_fp16.onnx, *_int8.onnx) and sam3_LICENSE.txt to the
NEPEM-UFSC/dl_models dataset on Hugging Face (pliman_models_base_url()).

The model wrappers below come from the usls project's SAM 3 exporter
(scripts/sam3-image/export_v2.py, https://github.com/jamjamjon/usls), used under its
MIT License:

  Copyright (c) 2024 Jamjamjon

  Permission is hereby granted, free of charge, to any person obtaining a copy of this
  software and associated documentation files (the "Software"), to deal in the Software
  without restriction, including without limitation the rights to use, copy, modify,
  merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
  permit persons to whom the Software is furnished to do so, subject to the following
  conditions: The above copyright notice and this permission notice shall be included in
  all copies or substantial portions of the Software. THE SOFTWARE IS PROVIDED "AS IS",
  WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED.
"""

import argparse
import math
import shutil
from pathlib import Path

import numpy as np
import torch
import torch.nn as nn
import torchvision

from transformers.masking_utils import create_bidirectional_mask
from transformers.models.sam3.modeling_sam3 import Sam3Model, Sam3ViTRotaryEmbedding

GRAPH_NAMES = {
    "vision": "sam3_vision_encoder",
    "text": "sam3_text_encoder",
    "decoder": "sam3_decoder",
}


def compute_sine_position_encoding(
    shape: tuple,
    device: torch.device,
    dtype: torch.dtype,
    num_pos_feats: int = 128,
    temperature: int = 10000,
    scale: float = 2 * math.pi,
) -> torch.Tensor:
    batch_size, channels, height, width = shape

    y_embed = (
        torch.arange(1, height + 1, dtype=dtype, device=device)
        .view(1, height, 1)
        .expand(batch_size, height, width)
    )
    x_embed = (
        torch.arange(1, width + 1, dtype=dtype, device=device)
        .view(1, 1, width)
        .expand(batch_size, height, width)
    )

    eps = 1e-6
    y_embed = y_embed / (height + eps) * scale
    x_embed = x_embed / (width + eps) * scale

    dim_t = torch.arange(num_pos_feats, dtype=dtype, device=device)
    dim_t = temperature ** (2 * (dim_t // 2) / num_pos_feats)

    pos_x = x_embed[:, :, :, None] / dim_t
    pos_y = y_embed[:, :, :, None] / dim_t

    pos_x = torch.stack(
        (pos_x[:, :, :, 0::2].sin(), pos_x[:, :, :, 1::2].cos()), dim=4
    ).flatten(3)
    pos_y = torch.stack(
        (pos_y[:, :, :, 0::2].sin(), pos_y[:, :, :, 1::2].cos()), dim=4
    ).flatten(3)

    return torch.cat((pos_y, pos_x), dim=3).permute(0, 3, 1, 2)


class VisionEncoderWrapperV2(nn.Module):
    def __init__(
        self,
        sam3_model: Sam3Model,
        device: str = "cpu",
        image_height: int = 504,
        image_width: int = 896,
    ):
        super().__init__()

        backbone = sam3_model.vision_encoder.backbone
        self.patch_embeddings = backbone.embeddings.patch_embeddings
        self.dropout = backbone.embeddings.dropout
        self.layer_norm = backbone.layer_norm
        self.layers = backbone.layers
        self.neck = sam3_model.vision_encoder.neck

        patch_size = backbone.config.patch_size
        self.height_patches = image_height // patch_size
        self.width_patches = image_width // patch_size
        hidden_size = backbone.config.hidden_size

        for layer in self.layers:
            if getattr(layer, "window_size", 0) != 0:
                continue
            config = getattr(layer, "config", backbone.config)
            rotary_scale = config.window_size / self.height_patches
            layer.rotary_emb = Sam3ViTRotaryEmbedding(
                config,
                end_x=self.height_patches,
                end_y=self.width_patches,
                scale=rotary_scale,
            ).to(device)

        orig_pos_embed = backbone.embeddings.position_embeddings.data
        pretrain_size = int(orig_pos_embed.shape[1] ** 0.5)

        pos_embed = orig_pos_embed.reshape(
            1, pretrain_size, pretrain_size, hidden_size
        ).permute(0, 3, 1, 2)
        repeat_h = self.height_patches // pretrain_size + 1
        repeat_w = self.width_patches // pretrain_size + 1
        pos_embed = pos_embed.tile(
            [1, 1, repeat_h, repeat_w]
        )[  # type: ignore[attr-defined]
            :, :, : self.height_patches, : self.width_patches
        ]
        pos_embed = pos_embed.permute(0, 2, 3, 1).reshape(
            1, self.height_patches * self.width_patches, hidden_size
        )
        self.register_buffer("vit_pos_embed", pos_embed.to(device))

        num_pos_feats = sam3_model.vision_encoder.neck.config.fpn_hidden_size // 2
        pos_enc_2 = compute_sine_position_encoding(
            shape=(1, 256, self.height_patches, self.width_patches),
            device=torch.device(device),
            dtype=torch.float32,
            num_pos_feats=num_pos_feats,
        )
        self.register_buffer("pos_enc_2", pos_enc_2)

    def forward(self, images: torch.Tensor):
        batch_size = images.shape[0]

        embeddings = self.patch_embeddings(images)
        embeddings = embeddings + self.vit_pos_embed
        embeddings = self.dropout(embeddings)

        hidden_states = embeddings.view(
            batch_size, self.height_patches, self.width_patches, -1
        )
        hidden_states = self.layer_norm(hidden_states)
        for layer in self.layers:
            hidden_states = layer(hidden_states)

        hidden_states = hidden_states.view(
            batch_size, self.height_patches * self.width_patches, -1
        )
        hidden_states_spatial = hidden_states.view(
            batch_size, self.height_patches, self.width_patches, -1
        ).permute(0, 3, 1, 2)

        fpn_hidden_states, _ = self.neck(hidden_states_spatial)

        return (
            fpn_hidden_states[0],
            fpn_hidden_states[1],
            fpn_hidden_states[2],
            self.pos_enc_2.expand(batch_size, -1, -1, -1),
        )


class TextEncoderWrapper(nn.Module):
    def __init__(self, sam3_model: Sam3Model):
        super().__init__()
        self.text_encoder = sam3_model.text_encoder
        self.text_projection = sam3_model.text_projection

    def forward(self, input_ids: torch.Tensor, attention_mask: torch.Tensor):
        text_features = self.text_encoder(
            input_ids=input_ids, attention_mask=attention_mask
        ).last_hidden_state
        text_features = self.text_projection(text_features)
        text_mask = attention_mask > 0
        return text_features, text_mask


class GeometryEncoderWrapper(nn.Module):
    def __init__(self, sam3_model: Sam3Model):
        super().__init__()
        self.geometry_encoder = sam3_model.geometry_encoder
        self.hidden_size = self.geometry_encoder.hidden_size
        self.roi_size = self.geometry_encoder.roi_size

    def forward(
        self,
        input_boxes: torch.Tensor,
        input_boxes_labels: torch.Tensor,
        fpn_feat: torch.Tensor,
        fpn_pos: torch.Tensor,
    ):
        batch_size, num_boxes = input_boxes.shape[:2]
        device = input_boxes.device

        box_mask = input_boxes_labels != -10
        box_labels = torch.where(
            input_boxes_labels == -10,
            torch.zeros_like(input_boxes_labels),
            input_boxes_labels,
        )

        ge = self.geometry_encoder

        vision_feats_flat = fpn_feat.flatten(2).transpose(1, 2)
        vision_pos_embeds_flat = fpn_pos.flatten(2).transpose(1, 2)

        img_feats_last = fpn_feat.permute(0, 2, 3, 1)
        normalized_img_feats = ge.vision_layer_norm(img_feats_last).permute(0, 3, 1, 2)

        height, width = normalized_img_feats.shape[-2:]
        boxes_embed = ge.boxes_direct_project(input_boxes)

        boxes_xyxy = self._box_cxcywh_to_xyxy(input_boxes)
        scale = torch.tensor(
            [width, height, width, height], dtype=boxes_xyxy.dtype, device=device
        )
        boxes_xyxy = boxes_xyxy * scale.view(1, 1, 4)

        batch_indices = (
            torch.arange(batch_size, device=device)
            .view(-1, 1)
            .expand(-1, num_boxes)
            .reshape(-1, 1)
            .float()
        )
        boxes_flat = boxes_xyxy.view(-1, 4)
        boxes_with_batch = torch.cat([batch_indices, boxes_flat], dim=1)

        dtype = (
            torch.float16
            if normalized_img_feats.dtype == torch.bfloat16
            else normalized_img_feats.dtype
        )
        sampled_features = torchvision.ops.roi_align(
            normalized_img_feats.to(dtype),
            boxes_with_batch.to(dtype),
            self.roi_size,
            sampling_ratio=0,
        ).to(normalized_img_feats.dtype)

        pooled_projection = ge.boxes_pool_project(sampled_features).view(
            batch_size, num_boxes, self.hidden_size
        )
        boxes_embed = boxes_embed + pooled_projection

        center_x, center_y = input_boxes[:, :, 0], input_boxes[:, :, 1]
        box_width, box_height = input_boxes[:, :, 2], input_boxes[:, :, 3]
        pos_enc = ge._encode_box_coordinates(
            center_x.flatten(),
            center_y.flatten(),
            box_width.flatten(),
            box_height.flatten(),
        )
        pos_enc = pos_enc.view(batch_size, num_boxes, pos_enc.shape[-1])
        boxes_embed = boxes_embed + ge.boxes_pos_enc_project(pos_enc)

        label_embed = ge.label_embed(box_labels.long())
        prompt_embeds = label_embed + boxes_embed
        prompt_mask = box_mask

        cls_embed = ge.cls_embed.weight.view(1, 1, self.hidden_size).expand(
            batch_size, -1, -1
        )
        cls_mask_internal = torch.ones(batch_size, 1, dtype=torch.bool, device=device)
        cls_mask_out = box_mask.any(dim=1, keepdim=True)

        prompt_embeds = torch.cat([prompt_embeds, cls_embed], dim=1)
        prompt_mask_internal = torch.cat([prompt_mask, cls_mask_internal], dim=1)
        prompt_mask = torch.cat([prompt_mask, cls_mask_out], dim=1)

        prompt_embeds = ge.prompt_layer_norm(ge.final_proj(prompt_embeds))

        # positional: the keyword is `input_embeds` in transformers 5.0-5.2, `inputs_embeds` later
        prompt_attention_mask = create_bidirectional_mask(
            ge.config,
            prompt_embeds,
            attention_mask=prompt_mask_internal,
        )

        for layer in ge.layers:
            prompt_embeds = layer(
                prompt_feats=prompt_embeds,
                vision_feats=vision_feats_flat,
                vision_pos_encoding=vision_pos_embeds_flat,
                prompt_mask=prompt_attention_mask,
            )

        return ge.output_layer_norm(prompt_embeds), prompt_mask

    @staticmethod
    def _box_cxcywh_to_xyxy(x: torch.Tensor) -> torch.Tensor:
        x_c, y_c, w, h = x.unbind(-1)
        return torch.stack(
            [(x_c - 0.5 * w), (y_c - 0.5 * h), (x_c + 0.5 * w), (y_c + 0.5 * h)], dim=-1
        )


class DecoderCoreWrapper(nn.Module):
    def __init__(self, sam3_model: Sam3Model):
        super().__init__()
        self.detr_encoder = sam3_model.detr_encoder
        self.detr_decoder = sam3_model.detr_decoder
        self.mask_decoder = sam3_model.mask_decoder
        self.dot_product_scoring = sam3_model.dot_product_scoring
        self.box_head = sam3_model.detr_decoder.box_head

    def forward(
        self,
        fpn_feat_0,
        fpn_feat_1,
        fpn_feat_2,
        fpn_pos_2,
        prompt_features,
        prompt_mask,
    ):
        encoder_outputs = self.detr_encoder(
            vision_features=[fpn_feat_2],
            text_features=prompt_features,
            vision_pos_embeds=[fpn_pos_2],
            text_mask=prompt_mask,
        )

        decoder_outputs = self.detr_decoder(
            vision_features=encoder_outputs.last_hidden_state,
            text_features=encoder_outputs.text_features,
            vision_pos_encoding=encoder_outputs.pos_embeds_flattened,
            text_mask=prompt_mask,
            spatial_shapes=encoder_outputs.spatial_shapes,
        )

        all_box_offsets = self.box_head(decoder_outputs.intermediate_hidden_states)
        reference_boxes_inv_sig = self._inverse_sigmoid(decoder_outputs.reference_boxes)
        all_pred_boxes = self._box_cxcywh_to_xyxy(
            (reference_boxes_inv_sig + all_box_offsets).sigmoid()
        )

        all_pred_logits = self.dot_product_scoring(
            decoder_hidden_states=decoder_outputs.intermediate_hidden_states,
            text_features=encoder_outputs.text_features,
            text_mask=prompt_mask,
        ).squeeze(-1)

        pred_logits = all_pred_logits[-1]
        pred_boxes = all_pred_boxes[-1]
        decoder_hidden_states = decoder_outputs.intermediate_hidden_states[-1]
        presence_logits = decoder_outputs.presence_logits[-1]

        mask_outputs = self.mask_decoder(
            decoder_queries=decoder_hidden_states,
            backbone_features=[fpn_feat_0, fpn_feat_1, fpn_feat_2],
            encoder_hidden_states=encoder_outputs.last_hidden_state,
            prompt_features=prompt_features,
            prompt_mask=prompt_mask,
        )

        return mask_outputs.pred_masks, pred_boxes, pred_logits, presence_logits

    @staticmethod
    def _inverse_sigmoid(x, eps=1e-3):
        x = x.clamp(min=0, max=1)
        return torch.log(x.clamp(min=eps) / (1 - x).clamp(min=eps))

    @staticmethod
    def _box_cxcywh_to_xyxy(x):
        x_c, y_c, w, h = x.unbind(-1)
        return torch.stack(
            [(x_c - 0.5 * w), (y_c - 0.5 * h), (x_c + 0.5 * w), (y_c + 0.5 * h)], dim=-1
        )


class DecoderWithGeometryWrapper(nn.Module):
    def __init__(self, sam3_model: Sam3Model):
        super().__init__()
        self.geometry = GeometryEncoderWrapper(sam3_model)
        self.decoder = DecoderCoreWrapper(sam3_model)

    def forward(
        self,
        fpn_feat_0,
        fpn_feat_1,
        fpn_feat_2,
        fpn_pos_2,
        text_features,
        text_mask,
        input_boxes,
        input_boxes_labels,
    ):
        geometry_features, geometry_mask = self.geometry(
            input_boxes=input_boxes,
            input_boxes_labels=input_boxes_labels,
            fpn_feat=fpn_feat_2,
            fpn_pos=fpn_pos_2,
        )

        prompt_features = torch.cat([text_features, geometry_features], dim=1)
        prompt_mask = torch.cat([text_mask, geometry_mask], dim=1)

        return self.decoder(
            fpn_feat_0=fpn_feat_0,
            fpn_feat_1=fpn_feat_1,
            fpn_feat_2=fpn_feat_2,
            fpn_pos_2=fpn_pos_2,
            prompt_features=prompt_features,
            prompt_mask=prompt_mask,
        )


def export_vision_encoder(
    model: Sam3Model,
    output_dir: Path,
    device: str = "cuda",
    image_height: int = 504,
    image_width: int = 896,
):
    wrapper = (
        VisionEncoderWrapperV2(
            model, device=device, image_height=image_height, image_width=image_width
        )
        .to(device)
        .eval()
    )

    torch.onnx.export(
        wrapper,
        (torch.randn(1, 3, image_height, image_width, device=device),),
        str(output_dir / (GRAPH_NAMES["vision"] + ".onnx")),
        input_names=["images"],
        output_names=["fpn_feat_0", "fpn_feat_1", "fpn_feat_2", "fpn_pos_2"],
        opset_version=17,
        do_constant_folding=True,
        dynamo=False,
        dynamic_axes={
            "images": {0: "batch"},
            "fpn_feat_0": {0: "batch"},
            "fpn_feat_1": {0: "batch"},
            "fpn_feat_2": {0: "batch"},
            "fpn_pos_2": {0: "batch"},
        },
    )


def export_text_encoder(model: Sam3Model, output_dir: Path, device: str = "cuda"):
    wrapper = TextEncoderWrapper(model).to(device).eval()

    torch.onnx.export(
        wrapper,
        (
            torch.randint(0, 49408, (1, 32), device=device, dtype=torch.long),
            torch.ones(1, 32, dtype=torch.long, device=device),
        ),
        str(output_dir / (GRAPH_NAMES["text"] + ".onnx")),
        input_names=["input_ids", "attention_mask"],
        output_names=["text_features", "text_mask"],
        opset_version=17,
        do_constant_folding=True,
        dynamo=False,
        dynamic_axes={
            "input_ids": {0: "batch"},
            "attention_mask": {0: "batch"},
            "text_features": {0: "batch"},
            "text_mask": {0: "batch"},
        },
    )


def export_decoder(
    model: Sam3Model,
    output_dir: Path,
    device: str = "cuda",
    image_height: int = 504,
    image_width: int = 896,
):
    wrapper = DecoderWithGeometryWrapper(model).to(device).eval()

    patch_h = image_height // 14
    patch_w = image_width // 14
    fpn2_h, fpn2_w = patch_h, patch_w
    fpn1_h, fpn1_w = patch_h * 2, patch_w * 2
    fpn0_h, fpn0_w = patch_h * 4, patch_w * 4

    torch.onnx.export(
        wrapper,
        (
            torch.randn(1, 256, fpn0_h, fpn0_w, device=device),
            torch.randn(1, 256, fpn1_h, fpn1_w, device=device),
            torch.randn(1, 256, fpn2_h, fpn2_w, device=device),
            torch.randn(1, 256, fpn2_h, fpn2_w, device=device),
            torch.randn(1, 32, 256, device=device),
            torch.ones(1, 32, dtype=torch.bool, device=device),
            torch.rand(1, 5, 4, device=device),
            torch.ones(1, 5, dtype=torch.long, device=device),
        ),
        str(output_dir / (GRAPH_NAMES["decoder"] + ".onnx")),
        input_names=[
            "fpn_feat_0",
            "fpn_feat_1",
            "fpn_feat_2",
            "fpn_pos_2",
            "text_features",
            "text_mask",
            "input_boxes",
            "input_boxes_labels",
        ],
        output_names=["pred_masks", "pred_boxes", "pred_logits", "presence_logits"],
        opset_version=17,
        do_constant_folding=True,
        dynamo=False,
        dynamic_axes={
            "fpn_feat_0": {0: "batch"},
            "fpn_feat_1": {0: "batch"},
            "fpn_feat_2": {0: "batch"},
            "fpn_pos_2": {0: "batch"},
            "text_features": {0: "batch"},
            "text_mask": {0: "batch"},
            "input_boxes": {0: "batch", 1: "num_boxes"},
            "input_boxes_labels": {0: "batch", 1: "num_boxes"},
            "pred_masks": {0: "batch"},
            "pred_boxes": {0: "batch"},
            "pred_logits": {0: "batch"},
            "presence_logits": {0: "batch"},
        },
    )



# ---------------------------------------------------------------------------------------
# fp16 conversion
# ---------------------------------------------------------------------------------------
def convert_fp16(src: Path, dst: Path) -> None:
    """float32 graph -> float16 weights/activations with float32 inputs and outputs."""
    import onnx

    try:
        from onnxruntime.transformers.float16 import (
            DEFAULT_OP_BLOCK_LIST,
            convert_float_to_float16,
        )
    except ImportError:  # older onnxruntime: same converter in onnxconverter-common
        from onnxconverter_common.float16 import (
            DEFAULT_OP_BLOCK_LIST,
            convert_float_to_float16,
        )

    model = onnx.load(str(src), load_external_data=True)
    model_fp16 = convert_float_to_float16(
        model,
        keep_io_types=True,
        op_block_list=list(DEFAULT_OP_BLOCK_LIST),
        disable_shape_infer=True,
    )
    # A float16 copy of the vision encoder is ~0.9 GB, under the 2 GB protobuf limit,
    # so every graph is written as a single file (no .onnx.data next to it).
    onnx.save_model(model_fp16, str(dst))
    print(f"  fp16: {dst.name} ({dst.stat().st_size / 2**20:.0f} MB)")


# ---------------------------------------------------------------------------------------
# Validation: fp32 vs fp16 with onnxruntime, same pre/post-processing as pliman
# ---------------------------------------------------------------------------------------
def _tokenize(tokenizer, text: str):
    enc = tokenizer(text, padding="max_length", max_length=32, truncation=True)
    ids = np.array([enc["input_ids"]], dtype=np.int64)
    mask = np.array([enc["attention_mask"]], dtype=np.int64)
    ids[mask == 0] = 49407
    return ids, mask


def _run(graph_dir: Path, suffix: str, pixels, ids, mask, providers, conf: float):
    import onnxruntime as ort

    def sess(name):
        # pliman's int8 set keeps the fp16 text encoder
        sfx = "_fp16" if (name == "text" and suffix == "_int8") else suffix
        return ort.InferenceSession(str(graph_dir / f"{GRAPH_NAMES[name]}{sfx}.onnx"), providers=providers)

    v = sess("vision").run(None, {"images": pixels})
    t = sess("text").run(None, {"input_ids": ids, "attention_mask": mask})
    d = sess("decoder").run(
        None,
        {
            "fpn_feat_0": v[0],
            "fpn_feat_1": v[1],
            "fpn_feat_2": v[2],
            "fpn_pos_2": v[3],
            "text_features": t[0],
            "text_mask": t[1],
            "input_boxes": np.zeros((1, 1, 4), dtype=np.float32),
            "input_boxes_labels": np.full((1, 1), -10, dtype=np.int64),
        },
    )
    masks, boxes, logits, presence = d[0][0], d[1][0], d[2][0], d[3][0, 0]
    scores = 1 / (1 + np.exp(-logits)) * (1 / (1 + np.exp(-presence)))
    keep = np.where(scores >= conf)[0]
    keep = keep[np.argsort(-scores[keep])]
    return boxes[keep], scores[keep], masks[keep] > 0


def _iou(a, b):
    iw = max(0.0, min(a[2], b[2]) - max(a[0], b[0]))
    ih = max(0.0, min(a[3], b[3]) - max(a[1], b[1]))
    inter = iw * ih
    union = (a[2] - a[0]) * (a[3] - a[1]) + (b[2] - b[0]) * (b[3] - b[1]) - inter
    return inter / union if union > 0 else 0.0


def validate(graph_dir: Path, model_path: str, image: str, text: str, conf: float, device: str,
             suffixes=("_fp16",)) -> None:
    from PIL import Image
    from transformers import AutoTokenizer

    tokenizer = AutoTokenizer.from_pretrained(model_path)
    ids, mask = _tokenize(tokenizer, text)
    print(f"Token ids for {text!r} (compare with pliman:::.sam3_tokenize()):")
    print("  " + " ".join(str(int(i)) for i in ids[0][mask[0] > 0]))

    img = Image.open(image).convert("RGB").resize((1008, 1008), Image.BILINEAR)
    pixels = (np.asarray(img, dtype=np.float32) / 127.5 - 1.0).transpose(2, 0, 1)[None]
    providers = ["CUDAExecutionProvider", "CPUExecutionProvider"] if device == "cuda" else ["CPUExecutionProvider"]

    b32, s32, m32 = _run(graph_dir, "", pixels, ids, mask, providers, conf)
    for suffix in suffixes:
        _compare(graph_dir, suffix, pixels, ids, mask, providers, conf, b32, s32, m32)


def _compare(graph_dir, suffix, pixels, ids, mask, providers, conf, b32, s32, m32):
    name = suffix.lstrip("_")
    b16, s16, m16 = _run(graph_dir, suffix, pixels, ids, mask, providers, conf)
    print(f"Detections with score >= {conf}: fp32 {len(s32)}, {name} {len(s16)}")
    matched, box_ious, mask_ious, score_diffs = 0, [], [], []
    used = set()
    for i in range(len(b32)):
        best, best_j = 0.0, -1
        for j in range(len(b16)):
            if j in used:
                continue
            v = _iou(b32[i], b16[j])
            if v > best:
                best, best_j = v, j
        if best_j >= 0 and best >= 0.5:
            used.add(best_j)
            matched += 1
            box_ious.append(best)
            inter = np.logical_and(m32[i], m16[best_j]).sum()
            union = np.logical_or(m32[i], m16[best_j]).sum()
            mask_ious.append(inter / union if union else 1.0)
            score_diffs.append(abs(float(s32[i]) - float(s16[best_j])))
    print(f"fp32 detections matched in {name} (box IoU >= 0.5): {matched}/{len(b32)}")
    if matched:
        print(f"  mean box IoU {np.mean(box_ious):.3f}, mean mask IoU {np.mean(mask_ious):.3f}, "
              f"max score difference {np.max(score_diffs):.3f}")
    ok = len(b32) == len(b16) == matched and (not matched or (np.mean(mask_ious) > 0.9 and np.max(score_diffs) < 0.05))
    print(f"{name} graphs look equivalent to fp32." if ok else
          f"{name} differs from fp32 on this image: inspect before publishing (or publish the fp32 graphs).")


def main():
    parser = argparse.ArgumentParser(description="Export SAM 3 to ONNX for pliman")
    parser.add_argument("--model-path", type=str, required=True,
                        help="Local copy of facebook/sam3 (Transformers format)")
    parser.add_argument("--output-dir", type=str, default="sam3-onnx")
    parser.add_argument("--module", type=str, choices=["vision", "text", "decoder"], default=None,
                        help="Export one graph only (default: all three)")
    parser.add_argument("--device", type=str, default="cuda" if torch.cuda.is_available() else "cpu")
    parser.add_argument("--image-size", type=int, default=1008, help="Square input size, multiple of 14")
    parser.add_argument("--fp16", action="store_true", help="Also write float16 copies (*_fp16.onnx)")
    parser.add_argument("--int8", action="store_true",
                        help="Also write int8 copies (*_int8.onnx, dynamic quantization, for the CPU)")
    parser.add_argument("--skip-export", action="store_true",
                        help="Reuse float32 graphs already in --output-dir (fp16 / int8 / validation only)")
    parser.add_argument("--validate", type=str, default=None, metavar="IMAGE",
                        help="Compare the fp32 detections on this image with the fp16 / int8 graphs written")
    parser.add_argument("--text", type=str, default="object", help="Text prompt used by --validate")
    parser.add_argument("--conf", type=float, default=0.5, help="Score threshold used by --validate")
    args = parser.parse_args()

    if args.image_size % 14 != 0:
        raise ValueError("--image-size must be a multiple of 14")
    if args.image_size != 1008:
        print("Note: pliman feeds 1008 x 1008 images unless options(pliman.sam3_size) is set.")

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    modules = [args.module] if args.module else ["vision", "text", "decoder"]

    if not args.skip_export:
        model = Sam3Model.from_pretrained(args.model_path).to(args.device).eval()
        with torch.no_grad():
            for m in modules:
                print(f"Exporting {GRAPH_NAMES[m]}.onnx ...")
                if m == "vision":
                    export_vision_encoder(model, output_dir, args.device,
                                          image_height=args.image_size, image_width=args.image_size)
                elif m == "text":
                    export_text_encoder(model, output_dir, args.device)
                else:
                    export_decoder(model, output_dir, args.device,
                                   image_height=args.image_size, image_width=args.image_size)
        del model

    if args.fp16:
        for m in modules:
            src = output_dir / f"{GRAPH_NAMES[m]}.onnx"
            convert_fp16(src, output_dir / f"{GRAPH_NAMES[m]}_fp16.onnx")

    if args.int8:
        import sys
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        from quantize_sam3_int8 import convert_int8
        # the text encoder stays in fp16 in pliman's int8 set (see quantize_sam3_int8.py)
        for m in [m for m in modules if m != "text"]:
            src = output_dir / f"{GRAPH_NAMES[m]}.onnx"
            convert_int8(src, output_dir / f"{GRAPH_NAMES[m]}_int8.onnx")

    lic = Path(args.model_path) / "LICENSE"
    if lic.exists():
        shutil.copyfile(lic, output_dir / "sam3_LICENSE.txt")
        print("Copied the SAM License to sam3_LICENSE.txt (ship it with the graphs).")
    else:
        print("LICENSE not found in --model-path: add the SAM License as sam3_LICENSE.txt before publishing.")

    if args.validate:
        suffixes = [s for s, on in (("_fp16", args.fp16), ("_int8", args.int8)) if on] or ["_fp16"]
        validate(output_dir, args.model_path, args.validate, args.text, args.conf, args.device, suffixes)


if __name__ == "__main__":
    main()
