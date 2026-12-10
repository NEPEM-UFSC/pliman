"""Regenerate the tiny panoptic ONNX fixtures used by tests/testthat/test-panoptic-dl.R.

They mimic the output contract of the panoptic module ([1, Q, C+1] class logits with
"no object" last, [1, Q, h, w] mask logits) and are ~30 KB each, so the test suite can
exercise the real C++ merge and the input-plumbing fixes without any model download.

    python tests/testthat/fixtures/make_toy_panoptic.py
"""
import os

import numpy as np
import onnx
from onnx import TensorProto, helper, numpy_helper

HERE = os.path.dirname(os.path.abspath(__file__))
S, Q, C, MG = 32, 4, 3, 16  # input size, queries, real classes, mask grid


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


def build(extra=None, metadata=True, path=""):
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
    inputs = [helper.make_tensor_value_info("images", TensorProto.FLOAT, [1, 3, S, S])]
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
    model.ir_version = 8
    if metadata:
        for k, v in {
            "names": "{0: 'thing_a', 1: 'thing_b', 2: 'stuff_c'}",
            "thing_ids": "[0,1]",
            "imgsz": "[32]",
        }.items():
            e = model.metadata_props.add()
            e.key, e.value = k, v
    onnx.checker.check_model(model, full_check=False)
    onnx.save(model, os.path.join(HERE, path))
    print("wrote", path, os.path.getsize(os.path.join(HERE, path)), "bytes")


build(path="toy_panoptic.onnx")
build(extra=("task_tokens", [1, 77], Q * (C + 1)), path="toy_panoptic_task.onnx")
build(extra=("box_prompts", [1, 2], Q * (C + 1)), path="toy_panoptic_aux.onnx")
build(metadata=False, path="toy_panoptic_nometa.onnx")
