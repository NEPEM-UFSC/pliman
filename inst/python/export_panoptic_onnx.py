"""
Export a Hugging Face universal-segmentation model (Mask2Former / MaskFormer)
to a single ONNX file usable by pliman::image_panoptic_dl().

The exported graph has one input and two outputs:

  pixel_values          float32 [1, 3, S, S]   ImageNet-normalized RGB, letterboxed
                                               (image at top-left, padding = 0)
  class_queries_logits  float32 [1, Q, C + 1]  last column = "no object"
  masks_queries_logits  float32 [1, Q, S/4, S/4]

All post-processing (softmax, sigmoid, panoptic merge, stuff fusion,
letterbox undo) is done in C++ by pliman (run_panoptic_cpp), so any model
with this output contract works.

Metadata embedded in the ONNX file (read by pliman):
  names      {0: 'person', 1: 'bicycle', ...}   (same format as Ultralytics)
  thing_ids  [0, 1, ..., 79]                    contiguous ids that are "things"
  imgsz      [S, S]
  task       panoptic
  mean, std  ImageNet normalization
  source     HF repo id

Usage
-----
  python export_panoptic_onnx.py                                  # Swin-T, 1024
  python export_panoptic_onnx.py --model facebook/mask2former-swin-large-coco-panoptic \
         --name mask2former-swin-l-coco-panoptic --size 1024

Requirements: torch, transformers, onnx, onnxruntime (for the check).
"""

import argparse
import json
import os
import sys

import numpy as np
import torch


class PanopticWrapper(torch.nn.Module):
    def __init__(self, model):
        super().__init__()
        self.model = model

    def forward(self, pixel_values):
        out = self.model(pixel_values=pixel_values)
        return out.class_queries_logits, out.masks_queries_logits


def load_model(repo):
    from transformers import AutoConfig

    cfg = AutoConfig.from_pretrained(repo)
    arch = (cfg.architectures or [""])[0]
    if "Mask2Former" in arch:
        from transformers import Mask2FormerForUniversalSegmentation as M
    elif "MaskFormer" in arch:
        from transformers import MaskFormerForInstanceSegmentation as M
    else:
        from transformers import AutoModelForUniversalSegmentation as M
    model = M.from_pretrained(repo)
    model.eval()
    return model, cfg


def thing_ids_from_config(cfg, n_classes):
    """Return contiguous ids flagged as 'thing'.

    COCO-panoptic checkpoints on the Hub list the 80 thing classes first
    (ids 0..79) followed by the 53 stuff classes. Some configs carry an
    explicit flag; otherwise fall back to the COCO convention.
    """
    for key in ("thing_ids", "isthing"):
        val = getattr(cfg, key, None)
        if val:
            if key == "isthing":
                return [i for i, f in enumerate(val) if f]
            return sorted(int(i) for i in val)
    if n_classes == 133:
        return list(range(80))
    if n_classes == 19:  # Cityscapes: person..bicycle are things
        return list(range(11, 19))
    if n_classes == 150:  # ADE20K panoptic is not standard; treat all as stuff
        return []
    print("! Could not infer thing ids; treating every class as 'thing'.")
    return list(range(n_classes))


def fix_gridsample_dtype(m):
    """Cast GridSample grids to float32.

    The tracer exports the deformable-attention sampling grid as float64
    (the offset normalizer is built from Python ints), while the sampled
    values are float32. ONNX Runtime has no mixed-type GridSample kernel
    ("Could not find an implementation for GridSample(16)").
    """
    import onnx
    from onnx import TensorProto, helper

    inferred = onnx.shape_inference.infer_shapes(m)
    types = {
        v.name: v.type.tensor_type.elem_type
        for v in list(inferred.graph.value_info) + list(inferred.graph.input)
    }
    new_nodes, n_fixed = [], 0
    for node in m.graph.node:
        if node.op_type == "GridSample" and types.get(node.input[1]) not in (None, TensorProto.FLOAT):
            cast_out = node.input[1] + "_f32"
            new_nodes.append(helper.make_node(
                "Cast", [node.input[1]], [cast_out], to=TensorProto.FLOAT,
                name=node.name + "_grid_cast"))
            node.input[1] = cast_out
            n_fixed += 1
        new_nodes.append(node)
    del m.graph.node[:]
    m.graph.node.extend(new_nodes)
    if n_fixed:
        print(f"  cast {n_fixed} GridSample grid(s) to float32")
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default="facebook/mask2former-swin-tiny-coco-panoptic")
    ap.add_argument("--name", default="coco_panoptic")
    ap.add_argument("--size", type=int, default=1024, help="square input size (multiple of 32)")
    ap.add_argument("--out", default=".", help="output directory")
    ap.add_argument("--opset", type=int, default=17)
    ap.add_argument("--no-check", action="store_true")
    args = ap.parse_args()

    if args.size % 32 != 0:
        sys.exit("--size must be a multiple of 32")

    import onnx

    print(f"> Loading {args.model}")
    model, cfg = load_model(args.model)
    id2label = {int(k): v for k, v in cfg.id2label.items()}
    n_classes = len(id2label)
    thing_ids = thing_ids_from_config(cfg, n_classes)
    print(f"  {n_classes} classes ({len(thing_ids)} things, {n_classes - len(thing_ids)} stuff)")

    wrapper = PanopticWrapper(model).eval()
    S = args.size
    dummy = torch.randn(1, 3, S, S)

    os.makedirs(args.out, exist_ok=True)
    onnx_path = os.path.join(args.out, args.name + ".onnx")
    print(f"> Exporting to {onnx_path} ({S}x{S}, opset {args.opset})")
    with torch.no_grad():
        torch.onnx.export(
            wrapper,
            (dummy,),
            onnx_path,
            input_names=["pixel_values"],
            output_names=["class_queries_logits", "masks_queries_logits"],
            opset_version=args.opset,
            do_constant_folding=True,
            dynamo=False,
        )

    m = fix_gridsample_dtype(onnx.load(onnx_path))
    names = "{" + ", ".join(f"{i}: '{id2label[i]}'" for i in range(n_classes)) + "}"
    meta = {
        "names": names,
        "thing_ids": json.dumps(thing_ids),
        "imgsz": json.dumps([S, S]),
        "task": "panoptic",
        "mean": json.dumps([0.485, 0.456, 0.406]),
        "std": json.dumps([0.229, 0.224, 0.225]),
        "source": args.model,
        "exporter": "pliman/inst/python/export_panoptic_onnx.py",
    }
    del m.metadata_props[:]
    for k, v in meta.items():
        p = m.metadata_props.add()
        p.key, p.value = k, v
    onnx.save(m, onnx_path)
    onnx.checker.check_model(onnx_path)
    print(f"  saved {os.path.getsize(onnx_path) / 1e6:.1f} MB")

    if args.no_check:
        return
    import onnxruntime as ort

    print("> Checking ONNX Runtime vs PyTorch")
    x = torch.randn(1, 3, S, S)
    with torch.no_grad():
        ref_cls, ref_msk = wrapper(x)
    sess = ort.InferenceSession(onnx_path, providers=["CPUExecutionProvider"])
    cls, msk = sess.run(None, {"pixel_values": x.numpy()})
    print(f"  class logits {cls.shape}  max|diff| = {np.abs(cls - ref_cls.numpy()).max():.2e}")
    print(f"  mask  logits {msk.shape}  max|diff| = {np.abs(msk - ref_msk.numpy()).max():.2e}")
    same_label = (cls.argmax(-1) == ref_cls.numpy().argmax(-1)).mean()
    print(f"  query label agreement = {same_label * 100:.1f}%")


if __name__ == "__main__":
    main()
