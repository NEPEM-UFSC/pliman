"""
Rewrite global self-attention in SAM 3's ONNX vision encoder into query chunks.

The four global attention layers in SAM 3's ViT backbone (over 72 x 72 = 5,184 tokens
at 1008 x 1008) materialize [B, 16, 5184, 5184] score and probability tensors (~860 MB
each in float16, ~1.72 GB retained together under DirectML), causing OOM on 4 GB GPUs.
Splitting only the query sequence Q into K chunks (MatMul -> Softmax -> MatMul
interleaved per chunk) keeps the mathematics identical while reducing attention activation
memory by ~K x so the original SAM 3 vision encoder fits on a 4 GB GTX 1650.

Requires only `onnx` to rewrite the graph (plus `numpy` and `onnxruntime` for --verify).
"""

import argparse
import os
import re
import shutil
import tempfile
from pathlib import Path

import onnx
from onnx import TensorProto, helper, numpy_helper

META_CHUNKS_KEY = "pliman.sam3_attn_chunks"
DEFAULT_CHUNKS = 24
_LAYER_RE = re.compile(r"^(/layers\.\d+/)")
_DECODER_SA_RE = re.compile(r"^(/decoder/detr_encoder/layers\.\d+/self_attn/)")


def _get_metadata(model: onnx.ModelProto, key: str) -> str | None:
    for prop in model.metadata_props:
        if prop.key == key:
            return prop.value
    return None


def _set_metadata(model: onnx.ModelProto, key: str, value: str) -> None:
    for prop in model.metadata_props:
        if prop.key == key:
            prop.value = value
            return
    prop = model.metadata_props.add()
    prop.key = key
    prop.value = value


def _infer_seq_len(model: onnx.ModelProto, patch_size: int = 14) -> int:
    for inp in model.graph.input:
        dims = inp.type.tensor_type.shape.dim
        if inp.name == "fpn_feat_2" and len(dims) >= 4:
            h, w = dims[2].dim_value, dims[3].dim_value
            if h > 0 and w > 0:
                return h * w
    if model.graph.input:
        dims = model.graph.input[0].type.tensor_type.shape.dim
        if len(dims) >= 4:
            h = dims[2].dim_value
            w = dims[3].dim_value
            if h > 0 and w > 0 and h % patch_size == 0 and w % patch_size == 0:
                return (h // patch_size) * (w // patch_size)
    return 72 * 72  # 5184 for 1008 x 1008


def _find_global_attention_triples(model: onnx.ModelProto, include_decoder: bool = False):
    """
    Locate (MatMul, Softmax, MatMul) triples in global self-attention layers:
    - Vision encoder ViT global layers (`/layers.{idx}/` with 5 Transpose ops).
    - Optionally (`include_decoder=True`) decoder DETR encoder self-attention.
    """
    vit_nodes: dict[str, list[onnx.NodeProto]] = {}
    dec_nodes: dict[str, list[onnx.NodeProto]] = {}
    node_by_output: dict[str, onnx.NodeProto] = {}
    consumers: dict[str, list[onnx.NodeProto]] = {}

    for node in model.graph.node:
        for out in node.output:
            if out:
                node_by_output[out] = node
        for inp in node.input:
            if inp:
                consumers.setdefault(inp, []).append(node)
        name = node.name or ""
        m = _LAYER_RE.match(name)
        if m:
            vit_nodes.setdefault(m.group(1), []).append(node)
            continue
        if include_decoder:
            m_dec = _DECODER_SA_RE.match(name)
            if m_dec:
                dec_nodes.setdefault(m_dec.group(1), []).append(node)

    candidate_groups = []
    for prefix, nodes in vit_nodes.items():
        # Windowed ViT attention layers have 8 Transpose ops; global layers have 5.
        if sum(1 for n in nodes if n.op_type == "Transpose") == 5:
            candidate_groups.append((prefix, nodes))
    for prefix, nodes in dec_nodes.items():
        candidate_groups.append((prefix, nodes))

    triples = []
    for prefix, nodes in candidate_groups:
        softmax_nodes = [n for n in nodes if n.op_type == "Softmax"]
        if len(softmax_nodes) != 1:
            continue
        sm = softmax_nodes[0]
        mm0 = node_by_output.get(sm.input[0]) if sm.input else None
        nxt = consumers.get(sm.output[0], []) if sm.output else []
        if mm0 is None or mm0.op_type != "MatMul" or len(nxt) != 1 or nxt[0].op_type != "MatMul":
            continue
        mm1 = nxt[0]
        if mm1.input[0] != sm.output[0]:
            continue
        sm_axis = -1
        for attr in sm.attribute:
            if attr.name == "axis":
                sm_axis = attr.i
                break
        triples.append((prefix, mm0, sm, mm1, sm_axis))

    return triples


def _balanced_splits(seq_len: int, num_chunks: int) -> list[int]:
    if num_chunks < 2 or num_chunks > seq_len:
        raise ValueError(f"num_chunks ({num_chunks}) must be between 2 and seq_len ({seq_len}).")
    base, rem = divmod(seq_len, num_chunks)
    return [base + (1 if i < rem else 0) for i in range(num_chunks)]


def _save_atomic(model: onnx.ModelProto, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    # Protobuf limit is 2 GB; keep single-file when safely under 1.9 GB.
    total_bytes = model.ByteSize()
    use_external = total_bytes >= 1_900_000_000

    fd, tmp_name = tempfile.mkstemp(prefix=".tmp_sam3_chunk_", suffix=".onnx", dir=str(dst.parent))
    os.close(fd)
    tmp_path = Path(tmp_name)
    tmp_data = Path(tmp_name + ".data")
    try:
        if use_external:
            onnx.save_model(
                model,
                str(tmp_path),
                save_as_external_data=True,
                all_tensors_to_one_file=True,
                location=dst.name + ".data",
                size_threshold=1024,
            )
            data_written = tmp_path.parent / (dst.name + ".data")
            os.replace(tmp_path, dst)
            if not data_written.exists():
                raise RuntimeError("External data file was not written as expected.")
        else:
            onnx.save_model(model, str(tmp_path))
            os.replace(tmp_path, dst)
    except Exception:
        for p in (tmp_path, tmp_data):
            if p.exists():
                p.unlink(missing_ok=True)
        raise


def chunk_global_attention(
    src: Path,
    dst: Path,
    num_chunks: int = DEFAULT_CHUNKS,
    seq_len: int | None = None,
    force: bool = False,
    include_decoder: bool = False,
) -> int:
    """
    Rewrite global attention layers in `src` using `num_chunks` query slices and save to `dst`.
    Returns the number of rewritten layers (0 if already chunked and force=False).
    """
    src = Path(src)
    dst = Path(dst)
    model = onnx.load(str(src), load_external_data=True)

    existing = _get_metadata(model, META_CHUNKS_KEY)
    if existing is not None and not force:
        print(f"{src.name} already has {META_CHUNKS_KEY}={existing}; skipping rewrite.")
        if src.resolve() != dst.resolve():
            shutil.copyfile(src, dst)
            ext = Path(str(src) + ".data")
            if ext.exists():
                shutil.copyfile(ext, Path(str(dst) + ".data"))
        return 0

    if seq_len is None:
        seq_len = _infer_seq_len(model)

    triples = _find_global_attention_triples(model, include_decoder=include_decoder)
    if not triples:
        raise RuntimeError(f"No global attention layers found in {src}.")

    split_sizes = _balanced_splits(seq_len, num_chunks)
    del model.graph.value_info[:]

    mm0_map = {id(mm0): (prefix, mm0, sm, mm1, sm_axis) for prefix, mm0, sm, mm1, sm_axis in triples}
    skip_ids = {id(sm) for _, _, sm, _, _ in triples} | {id(mm1) for _, _, _, mm1, _ in triples}

    new_nodes: list[onnx.NodeProto] = []
    for node in model.graph.node:
        nid = id(node)
        if nid in skip_ids:
            continue
        if nid not in mm0_map:
            new_nodes.append(node)
            continue

        prefix, mm0, sm, mm1, sm_axis = mm0_map[nid]
        attn_sub = prefix if prefix.endswith("self_attn/") else f"{prefix}attention/"
        base_name = attn_sub.strip("/").replace(".", "_").replace("/", "_")
        q_tensor = mm0.input[0]
        kt_tensor = mm0.input[1]
        v_tensor = mm1.input[1]
        out_tensor = mm1.output[0]

        split_init_name = f"{attn_sub}chunk_split_sizes"
        # Replace if re-chunking with force=True
        for idx, init in enumerate(model.graph.initializer):
            if init.name == split_init_name:
                del model.graph.initializer[idx]
                break
        model.graph.initializer.append(
            numpy_helper.from_array(
                _as_int64_array(split_sizes),
                name=split_init_name,
            )
        )

        q_chunks = [f"{attn_sub}q_chunk_{c}" for c in range(num_chunks)]
        split_node = helper.make_node(
            "Split",
            inputs=[q_tensor, split_init_name],
            outputs=q_chunks,
            name=f"{base_name}_q_split",
            axis=2,
        )
        new_nodes.append(split_node)

        out_chunks: list[str] = []
        # Interleave MatMul -> Softmax -> MatMul per chunk so ORT_SEQUENTIAL releases
        # each [B, H, chunk, seq] score/prob buffer before allocating the next chunk.
        for c in range(num_chunks):
            scores_c = f"{attn_sub}chunk_{c}_scores"
            probs_c = f"{attn_sub}chunk_{c}_probs"
            out_c = f"{attn_sub}chunk_{c}_out"
            new_nodes.append(
                helper.make_node(
                    "MatMul",
                    inputs=[q_chunks[c], kt_tensor],
                    outputs=[scores_c],
                    name=f"{base_name}_qk_{c}",
                )
            )
            new_nodes.append(
                helper.make_node(
                    "Softmax",
                    inputs=[scores_c],
                    outputs=[probs_c],
                    name=f"{base_name}_sm_{c}",
                    axis=sm_axis,
                )
            )
            new_nodes.append(
                helper.make_node(
                    "MatMul",
                    inputs=[probs_c, v_tensor],
                    outputs=[out_c],
                    name=f"{base_name}_pv_{c}",
                )
            )
            out_chunks.append(out_c)

        concat_node = helper.make_node(
            "Concat",
            inputs=out_chunks,
            outputs=[out_tensor],
            name=f"{base_name}_out_concat",
            axis=2,
        )
        new_nodes.append(concat_node)

    del model.graph.node[:]
    model.graph.node.extend(new_nodes)
    _set_metadata(model, META_CHUNKS_KEY, str(num_chunks))
    _save_atomic(model, dst)
    print(f"Rewrote {len(triples)} global attention layer(s) into {num_chunks} chunks -> {dst}")
    return len(triples)


def _as_int64_array(vals: list[int]):
    # Keep zero external deps outside onnx by constructing TensorProto directly when numpy is absent,
    # while still using numpy_helper if numpy is installed.
    try:
        import numpy as np

        return np.asarray(vals, dtype=np.int64)
    except ImportError:
        t = helper.make_tensor("_tmp", TensorProto.INT64, [len(vals)], vals)
        return numpy_helper.to_array(t)


def _build_synthetic_inputs(session, rng):
    import numpy as np

    defaults = {
        "images": [1, 3, 1008, 1008],
        "input_boxes": [1, 2, 4],
        "input_boxes_labels": [1, 2],
    }
    feed = {}
    for inp in session.get_inputs():
        fallback = defaults.get(inp.name)
        shape = []
        for idx, d in enumerate(inp.shape):
            if isinstance(d, int) and d > 0:
                shape.append(d)
            elif fallback is not None and idx < len(fallback):
                shape.append(fallback[idx])
            elif idx == 0:
                shape.append(1)
            else:
                shape.append(2)

        t = inp.type
        if "float16" in t:
            arr = rng.uniform(-1.0, 1.0, size=shape).astype(np.float16)
        elif "float" in t:
            if inp.name == "input_boxes":
                arr = rng.uniform(0.1, 0.4, size=shape).astype(np.float32)
            else:
                arr = rng.uniform(-1.0, 1.0, size=shape).astype(np.float32)
        elif "bool" in t:
            arr = np.ones(shape, dtype=bool)
        elif "int64" in t:
            arr = np.ones(shape, dtype=np.int64)
        elif "int32" in t:
            arr = np.ones(shape, dtype=np.int32)
        else:
            arr = rng.uniform(-1.0, 1.0, size=shape).astype(np.float32)
        feed[inp.name] = arr
    return feed


def verify_parity(orig_path: Path, chunked_path: Path) -> None:
    import numpy as np
    import onnxruntime as ort

    rng = np.random.default_rng(42)
    s_orig = ort.InferenceSession(str(orig_path), providers=["CPUExecutionProvider"])
    s_chk = ort.InferenceSession(str(chunked_path), providers=["CPUExecutionProvider"])

    feed = _build_synthetic_inputs(s_orig, rng)
    out_names = [o.name for o in s_orig.get_outputs()]
    y_orig = s_orig.run(out_names, feed)
    y_chk = s_chk.run(out_names, feed)

    print("Parity verification (CPUExecutionProvider):")
    for name, a, b in zip(out_names, y_orig, y_chk):
        a32 = a.astype(np.float32).ravel()
        b32 = b.astype(np.float32).ravel()
        max_diff = float(np.max(np.abs(a32 - b32)))
        denom = float(np.linalg.norm(a32) * np.linalg.norm(b32))
        cos_sim = float(np.dot(a32, b32) / denom) if denom > 0 else 1.0
        print(f"  {name:16s} max_abs_diff={max_diff:.6f}  cosine_sim={cos_sim:.8f}")
        if max_diff > 1e-2 or cos_sim < 0.9999:
            raise RuntimeError(f"Parity check failed on {name}: max_abs_diff={max_diff}, cosine_sim={cos_sim}")


def main():
    parser = argparse.ArgumentParser(
        description="Chunk global self-attention in SAM 3 ONNX vision encoder for 4 GB GPUs"
    )
    parser.add_argument("--input", type=str, required=True, help="Input ONNX vision encoder path")
    parser.add_argument("--output", type=str, default=None, help="Output path (default: overwrite --input)")
    parser.add_argument("--chunks", type=int, default=DEFAULT_CHUNKS, help="Number of query chunks (default: 24)")
    parser.add_argument("--seq-len", type=int, default=None, help="Override token sequence length (default: infer)")
    parser.add_argument("--force", action="store_true", help="Rewrite even if already marked chunked")
    parser.add_argument("--include-decoder", action="store_true",
                        help="Also chunk DETR encoder self-attention in sam3_decoder (experimental)")
    parser.add_argument("--verify", action="store_true", help="Verify CPU parity against --input (requires --output != --input)")
    args = parser.parse_args()

    src = Path(args.input)
    dst = Path(args.output) if args.output else src
    if args.verify and src.resolve() == dst.resolve():
        raise ValueError("--verify requires --output to differ from --input.")

    chunk_global_attention(src, dst, num_chunks=args.chunks, seq_len=args.seq_len,
                           force=args.force, include_decoder=args.include_decoder)
    if args.verify:
        verify_parity(src, dst)


if __name__ == "__main__":
    main()
