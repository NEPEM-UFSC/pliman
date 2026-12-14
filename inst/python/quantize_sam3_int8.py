"""
INT8 copies of the SAM 3 graphs used by pliman (model = "sam3", options(pliman.sam3_precision = "int8")).

Dynamic quantization with onnxruntime: the weights of MatMul and Gemm are stored as int8
(per output channel) and the activations are quantized on the fly at each run, so no
calibration images are needed. Everything else (convolutions, normalizations, RoiAlign)
stays in float32. The INT8 graphs are meant for the CPU: they are about a third of the
float32 size and run faster where the CPU has integer dot-product instructions (AVX-512
VNNI / AVX-VNNI), less so on older AVX2-only CPUs. They do not save GPU memory, since the
activations stay in float32.

Usage (needs only onnx and onnxruntime; no torch):

  pip install onnx onnxruntime
  python quantize_sam3_int8.py --input-dir sam3-onnx

reads sam3_vision_encoder.onnx and sam3_decoder.onnx (the float32 graphs, as written by
export_sam3_onnx.py or downloaded by pliman) and writes *_int8.onnx next to them. The
int8 set used by pliman pairs them with sam3_text_encoder_fp16.onnx: the text encoder in
INT8 lost most detections (2-8 of the 20-59 flax capsules found in fp32, with exemplar
boxes), while the INT8 vision encoder and decoder gave the same detections as fp32. The
text encoder can still be quantized with --module text, for experiments. Compare the
detections with the float32 graphs before publishing (export_sam3_onnx.py --validate ...
--int8 does it).
"""

import argparse
import os
import tempfile
from pathlib import Path

GRAPH_NAMES = {
    "vision": "sam3_vision_encoder",
    "text": "sam3_text_encoder",
    "decoder": "sam3_decoder",
    "click": "sam3_click_decoder",
}


def convert_int8(src: Path, dst: Path, per_channel: bool = True, reduce_range: bool = False) -> None:
    """float32 graph -> int8 weights for MatMul / Gemm (dynamic quantization)."""
    import onnx
    from onnxruntime.quantization import QuantType, quantize_dynamic

    src_props = [(p.key, p.value) for p in onnx.load(str(src), load_external_data=False).metadata_props]

    # The float32 vision encoder is over the 2 GB protobuf limit, so the quantizer works
    # with external data in a temporary folder; the int8 result fits in a single file.
    with tempfile.TemporaryDirectory(dir=str(dst.parent)) as tmp:
        tmp_out = Path(tmp) / dst.name
        quantize_dynamic(
            model_input=str(src),
            model_output=str(tmp_out),
            op_types_to_quantize=["MatMul", "Gemm"],
            per_channel=per_channel,
            reduce_range=reduce_range,
            weight_type=QuantType.QInt8,
            use_external_data_format=True,
        )

        model = onnx.load(str(tmp_out), load_external_data=True)
        del model.metadata_props[:]
        for k, v in src_props:
            p = model.metadata_props.add()
            p.key = k
            p.value = v
        onnx.save_model(model, str(dst))
        del model
    print(f"  int8: {dst.name} ({os.path.getsize(dst) / 2**20:.0f} MB)")


def main():
    parser = argparse.ArgumentParser(description="INT8 (dynamic) copies of the SAM 3 ONNX graphs")
    parser.add_argument("--input-dir", type=str, required=True, help="Folder with the float32 graphs")
    parser.add_argument("--output-dir", type=str, default=None, help="Default: --input-dir")
    parser.add_argument("--module", type=str, choices=list(GRAPH_NAMES), default=None,
                        help="Quantize one graph only (default: vision and decoder)")
    parser.add_argument("--per-tensor", action="store_true", help="One scale per weight tensor (default: per channel)")
    parser.add_argument("--reduce-range", action="store_true",
                        help="7-bit weights: can help accuracy on CPUs without VNNI")
    args = parser.parse_args()

    src_dir = Path(args.input_dir)
    out_dir = Path(args.output_dir) if args.output_dir else src_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    modules = [args.module] if args.module else [
        m for m in ("vision", "decoder", "click")
        if m != "click" or (src_dir / f"{GRAPH_NAMES['click']}.onnx").exists()
    ]
    for m in modules:
        src = src_dir / f"{GRAPH_NAMES[m]}.onnx"
        print(f"Quantizing {src.name} ...")
        convert_int8(src, out_dir / f"{GRAPH_NAMES[m]}_int8.onnx",
                     per_channel=not args.per_tensor, reduce_range=args.reduce_range)


if __name__ == "__main__":
    main()
