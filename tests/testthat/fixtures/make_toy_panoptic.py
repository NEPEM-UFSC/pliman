"""Regenerate the tiny panoptic ONNX fixtures used by tests/testthat/test-panoptic-dl.R.

Each fixture mimics one output contract the module accepts and is ~20-40 KB, so the
suite can exercise the real C++ merge and the input/preprocessing plumbing without
downloading any weights:

    toy_panoptic.onnx          [1,Q,C+1] class logits + [1,Q,h,w] mask logits
    toy_panoptic_task.onnx     same, plus a `task_tokens` input (OneFormer style)
    toy_panoptic_aux.onnx      same, plus an unknown `box_prompts` input
    toy_panoptic_nometa.onnx   same, without metadata_props
    toy_panoptic_wide.onnx     non-square image input [1,3,64,32]
    toy_panoptic_dense.onnx    dense semantic output [1,C,H,W] (no queries)
    toy_panoptic_post.onnx     post-processed outputs (classes, scores, bool masks)
    toy_panoptic_uint8.onnx    uint8 image input (must be rejected by the preflight)

    python tests/testthat/fixtures/make_toy_panoptic.py
"""
import os

import numpy as np
import onnx
from onnx import TensorProto, helper, numpy_helper

HERE = os.path.dirname(os.path.abspath(__file__))
S, Q, C, MG = 32, 4, 3, 16  # input size, queries, real classes, mask grid

META = {
    "names": "{0: 'thing_a', 1: 'thing_b', 2: 'stuff_c'}",
    "thing_ids": "[0,1]",
    "imgsz": "[32]",
}


def logits_bias():
    b = np.full(Q * (C + 1), -8.0, np.float32)
    for q in range(Q):
        b[q * (C + 1) + q] = 3.0        # q0->class0, q1->class1, q2->class2, q3->no-object
    return b


def mask_bias():
    b = np.full((Q, MG, MG), -8.0, np.float32)
    b[0, :8, :8] = 8.0                  # thing_a: top-left quadrant
    b[1, :8, 8:] = 8.0                  # thing_b: top-right quadrant
    b[2, 8:, :] = 8.0                   # stuff_c: bottom band
    b[3, :, :] = 8.0                    # no-object query (dropped before the merge)
    return b.reshape(-1)


def save(model, path, metadata=True, meta=None):
    model.ir_version = 8
    if metadata:
        for k, v in (meta or META).items():
            e = model.metadata_props.add()
            e.key, e.value = k, v
    onnx.checker.check_model(model, full_check=False)
    onnx.save(model, os.path.join(HERE, path))
    print("wrote", path, os.path.getsize(os.path.join(HERE, path)), "bytes")


def build(extra=None, metadata=True, path="", input_shape=(1, 3, S, S),
          input_dtype=TensorProto.FLOAT, meta=None):
    """extra: (name, shape, width) -> a zero-weight MatMul added to the class logits."""
    inits = [
        numpy_helper.from_array(np.array([1, 3], np.int64), "flat_shape"),
        numpy_helper.from_array(np.zeros((3, Q * (C + 1)), np.float32), "W1"),
        numpy_helper.from_array(logits_bias(), "b1"),
        numpy_helper.from_array(np.zeros((3, Q * MG * MG), np.float32), "W2"),
        numpy_helper.from_array(mask_bias(), "b2"),
        numpy_helper.from_array(np.array([1, Q, C + 1], np.int64), "cls_shape"),
        numpy_helper.from_array(np.array([1, Q, MG, MG], np.int64), "msk_shape"),
    ]
    nodes = [
        helper.make_node("GlobalAveragePool", ["images"], ["gap"]),
        helper.make_node("Reshape", ["gap", "flat_shape"], ["flat"]),
        helper.make_node("Gemm", ["flat", "W1", "b1"], ["logits_flat"]),
        helper.make_node("Gemm", ["flat", "W2", "b2"], ["masks_flat"]),
        helper.make_node("Reshape", ["masks_flat", "msk_shape"], ["pred_masks"]),
    ]
    inputs = [helper.make_tensor_value_info("images", input_dtype, list(input_shape))]
    if input_dtype not in (TensorProto.FLOAT, TensorProto.FLOAT16):
        # Keep the graph loadable with a non-float image input (the preflight must
        # reject it by type, before inference).
        nodes.insert(0, helper.make_node("Cast", ["images"], ["images_f"], to=TensorProto.FLOAT))
        nodes[1] = helper.make_node("GlobalAveragePool", ["images_f"], ["gap"])
    cls_source = "logits_flat"

    if extra is not None:
        name, shape, width = extra
        inputs.append(helper.make_tensor_value_info(name, TensorProto.FLOAT, shape))
        last = shape[-1] if isinstance(shape, (list, tuple)) else shape
        inits.append(numpy_helper.from_array(np.zeros((last, width), np.float32), "W_" + name))
        nodes += [
            helper.make_node("MatMul", [name, "W_" + name], ["aux_" + name]),
            helper.make_node("Add", ["logits_flat", "aux_" + name], ["logits_aux"]),
        ]
        cls_source = "logits_aux"

    nodes.append(helper.make_node("Reshape", [cls_source, "cls_shape"], ["pred_logits"]))

    graph = helper.make_graph(
        nodes, "toy_panoptic", inputs,
        [helper.make_tensor_value_info("pred_logits", TensorProto.FLOAT, [1, Q, C + 1]),
         helper.make_tensor_value_info("pred_masks", TensorProto.FLOAT, [1, Q, MG, MG])],
        inits)

    model = helper.make_model(graph, opset_imports=[helper.make_opsetid("", 17)])
    save(model, path, metadata=metadata, meta=meta)


def build_dense(path, h=32, w=32):
    """One dense tensor [1, C, h, w]: channel c wins the region c of the partition."""
    cls = np.full((C, h * w), -8.0, np.float32)
    for y in range(h):
        for x in range(w):
            k = 0 if (y < h // 2 and x < w // 2) else (1 if y < h // 2 else 2)
            cls[k, y * w + x] = 8.0
    inits = [
        numpy_helper.from_array(np.array([1, 3], np.int64), "flat_shape"),
        numpy_helper.from_array(np.zeros((3, C * h * w), np.float32), "Wd"),
        numpy_helper.from_array(cls.reshape(-1), "bd"),
        numpy_helper.from_array(np.array([1, C, h, w], np.int64), "dense_shape"),
    ]
    nodes = [
        helper.make_node("GlobalAveragePool", ["images"], ["gap"]),
        helper.make_node("Reshape", ["gap", "flat_shape"], ["flat"]),
        helper.make_node("Gemm", ["flat", "Wd", "bd"], ["dense_flat"]),
        helper.make_node("Reshape", ["dense_flat", "dense_shape"], ["pred_logits"]),
    ]
    graph = helper.make_graph(
        nodes, "toy_panoptic_dense",
        [helper.make_tensor_value_info("images", TensorProto.FLOAT, [1, 3, h, w])],
        [helper.make_tensor_value_info("pred_logits", TensorProto.FLOAT, [1, C, h, w])],
        inits)
    model = helper.make_model(graph, opset_imports=[helper.make_opsetid("", 17)])
    save(model, path)


def build_post(path):
    """Post-processed trio: int64 classes [1,Q], float scores [1,Q], bool masks [1,Q,h,w]."""
    classes = np.array([0, 1, 2, 0], np.float32)
    scores = np.array([0.9, 0.9, 0.9, 0.1], np.float32)      # q3 dropped by score_threshold
    masks = np.zeros((Q, MG, MG), np.float32)
    masks[0, :8, :8] = 1.0
    masks[1, :8, 8:] = 1.0
    masks[2, 8:, :] = 1.0
    inits = [
        numpy_helper.from_array(np.array([1, 3], np.int64), "flat_shape"),
        numpy_helper.from_array(np.zeros((3, Q), np.float32), "Wc"),
        numpy_helper.from_array(classes, "bc"),
        numpy_helper.from_array(np.zeros((3, Q), np.float32), "Ws"),
        numpy_helper.from_array(scores, "bs"),
        numpy_helper.from_array(np.zeros((3, Q * MG * MG), np.float32), "Wm"),
        numpy_helper.from_array(masks.reshape(-1), "bm"),
        numpy_helper.from_array(np.array([1, Q, MG, MG], np.int64), "msk_shape"),
    ]
    nodes = [
        helper.make_node("GlobalAveragePool", ["images"], ["gap"]),
        helper.make_node("Reshape", ["gap", "flat_shape"], ["flat"]),
        helper.make_node("Gemm", ["flat", "Wc", "bc"], ["cls_f"]),
        helper.make_node("Cast", ["cls_f"], ["pred_classes"], to=TensorProto.INT64),
        helper.make_node("Gemm", ["flat", "Ws", "bs"], ["pred_scores"]),
        helper.make_node("Gemm", ["flat", "Wm", "bm"], ["msk_f"]),
        helper.make_node("Reshape", ["msk_f", "msk_shape"], ["msk_r"]),
        helper.make_node("Cast", ["msk_r"], ["pred_masks"], to=TensorProto.BOOL),
    ]
    graph = helper.make_graph(
        nodes, "toy_panoptic_post",
        [helper.make_tensor_value_info("images", TensorProto.FLOAT, [1, 3, S, S])],
        [helper.make_tensor_value_info("pred_classes", TensorProto.INT64, [1, Q]),
         helper.make_tensor_value_info("pred_scores", TensorProto.FLOAT, [1, Q]),
         helper.make_tensor_value_info("pred_masks", TensorProto.BOOL, [1, Q, MG, MG])],
        inits)
    model = helper.make_model(graph, opset_imports=[helper.make_opsetid("", 17)])
    save(model, path)


def build_plugin(path):
    """A graph that only TensorRT can run: one node in the nvidia domain (as in the
    TAO deployable exports) next to the usual panoptic outputs."""
    inits = [
        numpy_helper.from_array(np.array([1, 3], np.int64), "flat_shape"),
        numpy_helper.from_array(np.zeros((3, Q * (C + 1)), np.float32), "Wf"),
        numpy_helper.from_array(logits_bias(), "b1"),
        numpy_helper.from_array(mask_bias().reshape(Q, MG, MG), "b2"),
        numpy_helper.from_array(np.array([1, Q, MG, MG], np.int64), "msk_shape"),
    ]
    nodes = [
        helper.make_node("GlobalAveragePool", ["images"], ["gap"]),
        helper.make_node("MultiscaleDeformableAttnPlugin_TRT", ["gap"], ["attn"],
                         domain="nvidia"),
        helper.make_node("MatMul", ["attn", "Wf"], ["logits_flat"]),
        helper.make_node("Add", ["logits_flat", "b1"], ["pred_logits"]),
        helper.make_node("Reshape", ["b2", "msk_shape"], ["pred_masks"]),
    ]
    graph = helper.make_graph(
        nodes, "toy_panoptic_plugin",
        [helper.make_tensor_value_info("images", TensorProto.FLOAT, [1, 3, S, S])],
        [helper.make_tensor_value_info("pred_logits", TensorProto.FLOAT, [1, Q, C + 1]),
         helper.make_tensor_value_info("pred_masks", TensorProto.FLOAT, [1, Q, MG, MG])],
        inits)
    model = helper.make_model(graph, opset_imports=[helper.make_opsetid("", 17),
                                                    helper.make_opsetid("nvidia", 1)])
    save(model, path, metadata=False)


build(path="toy_panoptic.onnx")
build_plugin(path="toy_panoptic_plugin.onnx")
build(extra=("task_tokens", [1, 77], Q * (C + 1)), path="toy_panoptic_task.onnx")
build(extra=("box_prompts", [1, 2], Q * (C + 1)), path="toy_panoptic_aux.onnx")
build(metadata=False, path="toy_panoptic_nometa.onnx")
# Non-square input, no `imgsz` metadata: the graph's own 64 x 32 (W x H) must be adopted.
build(path="toy_panoptic_wide.onnx", input_shape=(1, 3, 32, 64),
      meta={k: v for k, v in META.items() if k != "imgsz"})
build(path="toy_panoptic_uint8.onnx", input_dtype=TensorProto.UINT8)
build(path="toy_panoptic_fp16.onnx", input_dtype=TensorProto.FLOAT16)
build_dense(path="toy_panoptic_dense.onnx")
build_post(path="toy_panoptic_post.onnx")
