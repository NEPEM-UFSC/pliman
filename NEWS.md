# pliman 4.0.0

## Major Release: Next-Generation Computer Vision & Deep Learning Ecosystem
`pliman 4.0.0` represents a transformative milestone, establishing an end-to-end, zero-Python deep learning and computer vision framework directly in R. Key innovations include:

### Breaking changes and licensing
* `image_line_segment()` and `image_contour_line()` are now defunct (they throw an informative error). They relied on the Line Segment Detector and the sub-pixel contour detector by R. Grompone von Gioi, distributed under the GNU Affero General Public License; that code (`src/lsd.c`, `src/smooth_contours.c`) was removed so that pliman stays under GPL (>= 3). Use `image_canny_edge()` instead. `plot_line_segment()` is kept and works with any list of segments.
* Bundled third-party code is now credited in `inst/COPYRIGHTS` and as copyright holders (`cph`) in `DESCRIPTION`.
* Removed the unused `BiocManager` suggestion and the empty `biocViews` field.

* `mosaic_extract()` was rewritten (native C++ engine): it now returns raw pixel values by default (`fun = NULL`) and a data frame (`return = "df"`). To get the pliman < 4.0 behaviour (median per polygon bound to the shapefile) use `mosaic_extract(mosaic, shp, fun = "median", return = "shapefile")`; with a single statistic the columns are named after the layers (e.g. `NDVI` instead of `median.NDVI`).

### Totals with valid uncertainty from a reviewed sample
* New `count_ppi()`: combines the model's detections on every unit of a survey (photos, tiles of a mosaic, plots) with the human review of a random sample of units into an estimate of the true total with an interval (prediction-powered inference for a finite population). It accepts an `image_review_dl()` result (units are its tiles) or vectors of detections, true positives (or false positives) and missed objects. The default `method = "bayes"` models false positives as Beta-binomial (precision varying between units, intra-unit correlation `rho`) and missed objects as negative binomial (miss rate varying between units, dispersion `phi`), computes the posteriors exactly on a grid (no MCMC) and returns the posterior predictive interval of the total, which stays non-degenerate when the review finds few or no errors. `method = "difference"` gives the design-based difference estimator with the finite-population correction. On 35 flax photographs with 5 reviewed at random, the default intervals covered the true total in 100% of 400 random samples, against 77% for the difference estimator; in 24 synthetic scenarios their mean coverage was 96%.
* New `count_ppi_sample()`: draws the simple random sample of units to review (pass it to `tiles` in `image_review_dl()`). With `take_largest = k` and the model `counts`, the `k` units with the largest model counts are always reviewed (a certainty stratum) and the rest are drawn at random: a small random sample usually misses a crowded photo that holds a large share of the objects and of the errors. `count_ppi()` gains `certainty`: both methods then take those units as known totals and treat the other reviewed units as a simple random sample of the rest (`method = "bayes"` learns its hyperparameters from them only, since units chosen for their large counts may hold a burst of false positives or a crowd of misses that, pooled, would bias the estimate). On 25 flax photographs counted by YOLO models bootstrapped from 4 to 25 photos, reviewing the two largest photos plus a random sample raised the coverage of the default intervals from 55-94% to 85-100%.
* `yolo_dataset_export()` with a YOLO model now writes `proposals.csv` (every label line with the confidence of its detection) and fills `proposed` in `annotation_log.csv`. New `yolo_dataset_proposals()` compares, after `yolo_dataset_review()`, the proposals of each reviewed image with its final labels (one-to-one at IoU 0.5) and returns true positives, false positives, missed objects and an uncertainty score per image; `count_ppi()` accepts its result or the dataset folder directly.
* `yolo_train_workflow()` gains `labels`: a folder (or files) of existing YOLO labels for the sampled images. The few-shot labeling step is then skipped and the workflow starts from those labels (crop, augmentation, tiling, training), for images already labeled in another tool or with `yolo_dataset_review()`.
* New `set_hf_token()`: sets the Hugging Face token in `HF_TOKEN` (asked for once, with a hidden prompt in RStudio, and saved in `~/.Renviron` for new sessions; `persist = FALSE` keeps it for the session only), where `pliman_model_share()` finds it with `token = NULL`, so the token is not written in scripts.
* `image_mosaic(blend = "feather")`, also used by `yolo_dataset_augment(mosaic_blend = "feather")`, no longer leaves objects without labels in the overlap zone. Each tile is cross-faded beyond the canvas midpoint, but its labels were cut at the midpoint, so the semi-transparent objects there had no box and objects crossing it became thin slivers. Labels of each tile are now clipped to the whole tile and kept while the tile's blending weight at the object center is at least the new `min_alpha` (default 0.15). The new `feather_prop` (`mosaic_feather_prop` in `yolo_dataset_augment()`) sets the fraction of the overlap zone over which the tiles are cross-faded, centred on the seam (default 0.5, the central half; 1 fades across the whole zone, as before); small values such as 0.1 only soften the seams, so almost no object is drawn semi-transparent.

### Faster video inference on NVIDIA GPUs
* New `pliman_cuda_graph()` (opt-in): with the CUDA provider, YOLO inference on frames of a fixed size (`video_detect_dl()`, loops over same-size images) is recorded once as a CUDA graph and replayed with a single launch per frame, instead of launching every kernel from the CPU. The frame goes into a fixed GPU buffer and the outputs come back into ordinary CPU tensors, so predictions and downstream steps are unchanged. The first frame of each model and size builds a second session (extra GPU memory for one more copy of the weights); models with layers on the CPU, other sizes, YOLO-World text inputs and any failure fall back to the normal path automatically. `pliman_cuda_graph_status()` reports the state, how many frames each path served and the last error. `pliman_cuda_graph(nhwc = TRUE)` also asks the CUDA provider for channels-last kernels (`prefer_nhwc`), which mainly help FP16 models on GPUs with Tensor Cores. Both can also be set with the environment variables `PLIMAN_CUDA_GRAPH=1` and `PLIMAN_CUDA_NHWC=1`.

### Windows paths
* Every exported function that takes a file or folder (arguments such as `dir`, `path`, `file`, `out_dir`, `data`, `video` or `model`) now turns back slashes into forward slashes. When a path typed with single back slashes was silently turned into control characters by R's escapes (e.g. `"D:\novo\teste"`, which R reads as `"D:"`, a newline, `"ovo"`, a tab and `"este"`), the lost letters are rebuilt and a warning explains what happened. A path such as `"F:\minneapple"` is still a parse error (`'\m' is an unrecognized escape`) that no function can catch.
* New `pliman_path()`: reads a path copied from the file explorer (Windows: `Ctrl+Shift+C` or *Copy as path*; macOS: `Option+Command+C`) from the clipboard, or takes it as text, removes surrounding quotes and returns it with forward slashes, so that a folder can be used without typing its path or changing the working directory, e.g. `yolo_dataset_preview(pliman_path())`.

### Bug fixes
* SAM 3 exemplars (`yolo_dataset_export(model = "sam3")`, `image_segment_dl(model = "sam3")` with `prompt = NULL`): two clicks on the same spot now mark the object with a point, which the SAM 3 click decoder turns into its exemplar box, instead of being dropped as a box "too small (< 3 px)". Before, points needed `double_click = TRUE`, which remains for fast double-clicks (both clicks read at once).
* Models given as a URL (`model = "https://..."` in `image_detect_dl()`, `image_segment_dl()` and `pliman_download_model()`) now work. The file was downloaded but the function then looked the URL up in the model catalog and failed with "Unknown model(s)". Links to a file's web page (`huggingface.co/.../blob/...`, `github.com/.../blob/...`) are turned into raw-file links (`/resolve/`, `raw.githubusercontent.com`); a download that turns out to be a web page stops with an explicit error and is fetched again on the next call instead of being reused from the cache. PyTorch weights (`.pt`, given as a URL or a path) are exported once to an `.onnx` next to them with `yolo_export()` (needs Python and `ultralytics`) and that file is reused afterwards, e.g. `image_detect_dl(img, model = "https://huggingface.co/dronefreak/gwhd-yolo11x/blob/main/best.pt")`.
* `yolo_export()` no longer fails with "cannot copy a file onto itself" when `output_dir` is the folder of the `.pt` being exported.
* `image_embed_dl()` (and `.extract_object_features()` with `feature_model = "clip-vit-b32"`) failed with "CLIP vision run failed: Unexpected input data type ... expected: (tensor(int64))": the model name matched the CLIP text encoder (`clip-vit-b32-text.onnx`, first in alphabetical order) instead of the vision encoder. `clip-vit-b32` now resolves to `clip-vit-b32-vision.onnx`.
* `image_detect_dl(return_features = TRUE, feature_model = "dinov2")` (or `"clip-vit-b32"`) returned `attr(, "embeddings")` with zero columns for models without native embeddings; it now holds the foundation-model vectors (also in `attr(, "features")`), one row per instance.
* Object and mask contours were 1 pixel to the right of and below the objects. The contour tracers (`extract_contours_cpp()`, `instance_contours_cpp()`, `instance_contour_parts_cpp()` and the one inside `analyze_objects()`) added 2 to the 0-based pixel indices instead of 1, so contours drawn over `plot(img)` (which centres pixel k on k) sat half outside the mask on one side and inside it on the other. Contours now run through the centres of the edge pixels. **Visible change**: the `x` and `y` centroid columns of `analyze_objects()` (and the coordinates of every returned contour, as in `object_contour()`, `image_segment_dl()` and `image_detect_dl()`) are 1 pixel smaller than before; areas, perimeters, radii and the other shape measures are unchanged. Polygons written to YOLO labels by the dataset augmentation and auto-labelling tools are 1 pixel closer to the object as well (the auto-labeller now maps pixel k to `(k - 0.5) / size`).
* Native (Windows, Media Foundation) video reading now numbers frames as ffmpeg/av does. Media Foundation ignores the MP4 edit list, so H.264 files with B-frames start at a timestamp above zero (e.g. 0.2 s); `frame_to_img()` returned the first frame for `frames = 1:3` and then ran two frames behind, and `video_split(backend = "native")` and `video_detect_dl()` reported times shifted by that offset. Timestamps are now taken from the first decoded frame. When the declared frame rate disagrees with the spacing of the timestamps by more than 1% (as in MP4 files written by `av`, whose duration stops at the start of the last frame), the spacing is used to map frame numbers to times. In videos with a variable frame rate, `frame_to_img(frames =)` still locates frames by time and may differ from a sequential frame count.
* `yolo_dataset_export(model = "persam")` no longer accumulates prototypes that fire on the wrong background. Since resampling (`s`) keeps the prototype memory, prototypes learned on one background were reused on images with another one and produced false positives there. The memory is now limited to `max_prototypes = 8` (was 48), and PerSAM prototypes describe only the object:
  * the positive prototype of each clicked exemplar is taken from the interior of its mask (eroded by one cell of the 64 x 64 embedding grid); the cells on the rim mix object and background and pulled the prototype toward the background it was clicked on;
  * the background is learned as negative prototypes, in a separate memory of the same size, when an image is accepted: one for each proposal removed in the review (`r`, confirmed false positives) and up to three appearance groups (e.g. paper, shadow, soil) from the ring around the accepted objects, using only cells that touch no accepted object, so neighbouring instances never become background. A cell that is more similar to a stored background than to the object has its similarity lowered by four times the difference, so a background or a false positive seen before is not proposed again even when it resembles the object. On the image being labeled, the background around the clicked exemplars is also used, but not stored. New argument `negative_prototypes` (default `TRUE`) turns this off; new internal `persam_background_prototypes_cpp()` builds the reviewed negatives from the cached encoder features.
* Elsewhere PerSAM keeps its previous memory and uses no negatives: `image_segment_dl(model = "persam")` and the few-shot models (`yolo_fewshot_fit()`, `yolo_fewshot_predict()`, 48 prototypes) only get the interior-of-mask positive prototype.
* `image_panoptic_dl()` now runs non-square models: the input canvas follows the graph shape (e.g. the TAO Mask2Former exports at 960 x 544), then `imgsz` (`c(width, height)`), then the `imgsz` metadata. The letterbox offset is carried into the mask-grid mapping, and `preprocess = list(pad = "center")` supports models padded in the middle.
* `image_panoptic_dl()` now accepts the other two output contracts besides query logits: dense semantic logits (`[1, C, H, W]`, argmaxed per pixel, e.g. SegFormer) and post-processed results (integer classes, float scores and bool/0-1 masks, as in TAO exports). A graph that follows none of them fails listing the outputs it actually produced.
* `image_panoptic_dl()` gained `preprocess` (`mean`, `std`, `scale`, `rgb`, `pad`) for models with their own normalization or channel order, and the preflight now rejects a non-float image input (e.g. uint8) before inference instead of failing inside ONNX Runtime.
* `image_panoptic_dl()` explains TensorRT-only graphs: TAO `deployable` artifacts embed `nvidia::*` plugin operators that ONNX Runtime cannot run, and the error now says so and points to a plain ONNX export.
* `image_panoptic_dl()` now feeds every input declared by the ONNX graph. Models that need a second tensor (e.g. the NVIDIA TAO OneFormer `task_tokens`) work with `task = "panoptic"` (or explicit `task_tokens`), and an unsupported extra input fails with a message naming it instead of a raw ONNX Runtime "Missing Input" error.
* `image_panoptic_dl()` no longer fails with `Expecting a single string value: [type=NULL; extent=0]` when the GPU runtime is not installed: `engine = "gpu"` (the default) falls back to the CPU runtime with a warning, and the CPU fallback after a GPU/VRAM failure now reloads the CPU library path.
* `image_panoptic_dl()` warns when the model carries no `names` metadata (segments would be labeled `class_<id>`) or no `thing_ids` (every class would be fused as stuff) and accepts `class_names`/`thing_ids` overrides, so third-party exports no longer require editing the `.onnx` file.
* `plot_index_shp(viewer = "mapview")` failed with `could not find function "compute_downsample"` when the image had more pixels than `max_pixels` (#7). `compute_downsample()` is now a single internal helper instead of local copies inside other functions.
* `plot_index_shp(viewer = "mapview")` and `mosaic_view()` with an `image` object failed with `[setValues] values must be numeric...`, because 8-bit images are stored as raw bytes since 4.0.0; they are now converted to the 0-1 scale before building the raster.
* `contour()` (and therefore `object_contour()`) returns the list of contours named by object label again (`"1"`, `"2"`, ...), as in pliman < 4.0. Note that the contour matrices now have columns `x` and `y` (they were unnamed, i.e. `V1`/`V2` in a data frame), and that objects may be numbered differently from pliman < 4.0 because of the new labelling engine.
* `image_to_mat()` returns 0-1 numeric values again for 8-bit images (raw bytes broke `image_palette()` and `image_segment_kmeans()`).
* `image_palette()` and `image_expand()` used `image_combine(..., along =)`, which no longer concatenates images; they now use an internal helper.
* `shapefile_build(controlpoints =)` accepts an `sf` object again (e.g. read with `shapefile_input()`), besides the result of `mosaic_view(edit = TRUE)`.
* `mosaic_analyze(segment_plot = TRUE)` failed with `[mask] extents do not match` when the analysis was cropped to the shapefile extent, and passed `summarize_quantiles = NULL` to `mosaic_extract()`, which rejected it.
* `plot_index()` gives the colour bars an absolute width, fixing "figure margins too large" with several indexes on small devices.
* `mosaic_chm_extract()`, `mosaic_segment_pick()` and `mosaic_draw()` referenced variables that did not exist in the function (`shp`, `mind_temp`, `summarize_quantiles`) and always failed. These names were listed in `globalVariables()`, which hid the problem from `R CMD check`; they were removed from the list.
* `mosaic_chm_extract()` names the height quantiles `min`, `q05`, `q50`, `q95` and `max` again (as documented and as in pliman < 4.0), instead of `q0`, `q0.05`, ...
* `mosaic_aggregate()` (also used by `mosaic_view()`) falls back to `terra::resample()` when `gdal_translate` fails, e.g. on a mosaic read from a URL.
* `poly_area()` and `plot_polygon()` report empty elements in a list of polygons (e.g. a name that does not exist) instead of failing in compiled code.

### Deep Learning Architecture & Foundation Models
* **Layered overlays of deep-learning results**: new `overlay_box()`, `overlay_mask()`, `overlay_contour()`, `overlay_label()`, `overlay_point()` and `overlay_pose()` add the boxes (rotated for OBB models), semi-transparent masks (`alpha`, optional `border`), mask outlines (traced from the label map when the result has no contours, as in `image_panoptic_dl()`), badges, centres or pose keypoints and skeleton (`kpt_conf`, a custom `skeleton` matrix, `limb_col`) of a result of `image_detect_dl()`, `image_segment_dl()`, `image_detect_sahi()`, `image_panoptic_dl()` or `image_pose_dl()` to the current plot (`plot(img); overlay_box(res, id = c(1, 3))`). All select instances by `id`, score (`conf = 0.8` or `conf = c(min, max)`) and `class` (names or class ids); an instance keeps the color it has in `plot(res)` whatever the selection, and colors can be given per class (`col = c(cow = "red")`). `overlay_mask()` paints the instance label map (holes stay empty), or the contours when there is no map. Since instance ids are positions in their own result (sorted by score), `match` takes another result as reference: `overlay_mask(seg, match = det, id = 3)` draws the segmentation mask of the object that is id 3 in the detection, in its color, pairing instances one to one by box IoU (`match_iou = 0.5`; `match_class = TRUE` to require the same class). All return the result invisibly, so calls chain: `res |> overlay_mask(add = FALSE) |> overlay_box(conf = 0.9)`.
* **SAM 3 (Segment Anything with Concepts)**: new `model = "sam3"` in `yolo_dataset_export()`, `image_segment_dl()` and `image_detect_dl()`. SAM 3 segments every instance of a short English noun phrase (`"capsule"`, `"yellow leaf"`) in one pass, and takes positive and negative exemplar boxes as extra prompts.
  * In the interactive review of `yolo_dataset_export()`, boxes drawn with `a` become positive exemplars and instances removed with `r` become negative ones, and the image is re-segmented after each correction (and after `t`). One correction therefore also fixes similar instances elsewhere on the image. Exemplars apply to the image they were drawn on, and the text carries the concept to the other images.
  * Runs natively through ONNX Runtime (`run_sam3_cpp()`), with three graphs: vision encoder, text encoder, and decoder with the geometry encoder inside. Inputs and outputs are matched by name and converted to each graph's precision, so fp32 and fp16 exports both run.
  * The vision features of the last images and the text features are cached, so a re-segmentation in the review runs only the decoder.
  * `image_segment_dl()` accepts several concepts separated by commas (one pass each), or exemplar boxes as a data frame. When two concepts find the same object (a sheep returned as both `"sheep"` and `"cow"`; box IoU >= 0.7, `options(pliman.sam3_cross_iou)`), only the higher-scoring instance is kept.
  * New `inst/python/export_sam3_onnx.py` exports the graphs from `facebook/sam3`, writes fp16 copies with float32 I/O, and with `--validate` compares fp16 and fp32 detections on an image. The model wrappers come from the usls project (MIT).
  * The fp16 graphs (~1.7 GB) are downloaded on first use from `pliman_models_base_url()`, together with the SAM License. The weights are under Meta's SAM License (commercial use allowed, with exclusions), not under pliman's license; see `inst/MODEL_LICENSES.md`.
  * `.interactive_fewshot_review_step()` gains `rerun_fn`, which `model = "sam3"` uses to re-segment from the review's exemplars. Without it, the PerSAM review behaves as before.
  * **PerSAM-like exemplars.** As with `model = "persam"`, the concept can be given by clicking 1 to 5 objects: `prompt = c(x, y)` / a 2-column matrix, or `prompt = NULL` (or `"exemplar"`) in an interactive session. SAM 2.1 turns each click into the object's box (the largest good mask, so the whole object and not the part under the click), which SAM 3 uses as an exemplar. `negative_points` (in `...`) are clicks on objects to exclude. Exemplar boxes can also be given as `c(xmin, ymin, xmax, ymax)`.
  * **Exemplar memory across images.** SAM 3 exemplars refer to the image they are drawn on, so `yolo_dataset_export()` keeps crops of the clicked exemplars and of the accepted instances (`memory_size`, default 3) and shows them to SAM 3 on a strip next to each new image; detections on the strip are dropped. With `prompt_mode = "first"` only the first image needs clicks. On a flax capsule photo, the crops from its top half found 12 of the 13 capsules of the bottom half, where the text `"capsule"` found none. Classes given by text keep the previous behaviour. The memory is off by default in interactive sessions, where the exemplars are drawn on every image: the strip shrinks the image seen by the encoder, which lowered the scores. `memory_size` (in `...`) or `options(pliman.sam3_memory)` turns it on; without interaction it defaults to 3.
  * In the review, `e` adds positive exemplars by clicking the missed objects (one click each), besides `a` (boxes).
  * `image_detect_dl(model = "sam3")`: boxes of every instance of the concepts in `labels` and/or of the exemplars in `prompt`, plotted and returned as for YOLO models.
  * `run_sam2_inference_cpp()` gains `mask_select` (`1` = the largest of the good masks); the default keeps the mask with the best predicted IoU.
  * GPU on Linux and macOS: `engine = "gpu"` uses the provider chosen with `pliman_gpu_provider()` (`"cuda"`, `"tensorrt"`, `"coreml"`, `"openvino"`) for SAM 3 and for the SAM 2.1 click conversion; without one, the CPU is used. A GPU failure falls back to the CPU with a warning. As before, Windows uses DirectML.
  * SAM 2.1 stays loaded between clicks (0.3 s per click on the CPU instead of 1.6 s when its session had to be created again); `options(pliman.sam3_keep_sam2 = FALSE)` releases it after each conversion on machines with little RAM.
  * Memory and time on the CPU: the first pass on an image takes about a minute and needs about 6 GB of free RAM (the vision encoder's global attention over 5,184 tokens, in fp16 or fp32 alike); re-runs on the same image reuse the cached features.
  * Fixed: `.resolve_sam3_files()` lost the graph names in `normalizePath()`, so every SAM 3 call failed with "Expecting a single string value".
  * **Exemplar boxes are drawn, not clicked.** In interactive sessions, `image_segment_dl(model = "sam3", prompt = NULL)` and `yolo_dataset_export(model = "sam3")` ask for a box around each exemplar (2 opposite corners, `<Esc>` when done). SAM 3 takes exemplars as boxes, so the drawn boxes are used as they are: SAM 2.1 is no longer loaded for the prompt, which also avoids swapping SAM 2.1 and SAM 3 in and out of a small GPU. Exemplar points given in code (`prompt = c(x, y)`, `points`) are still turned into boxes by SAM 2.1, and so are the clicks of `e` in the review.
  * **Three precisions**: `options(pliman.sam3_precision = "fp32" | "fp16" | "int8")` (default `"fp16"`). The new `"int8"` set has the vision encoder and decoder with dynamic INT8 weights in MatMul/Gemm and the fp16 text encoder (the text encoder in INT8 lost most detections). It always runs on the CPU. Build it locally with `pliman_build_model_variant("sam3-int8")` (Python with onnx and onnxruntime; quantizes the fp32 graphs with the new `inst/python/quantize_sam3_int8.py`), or `export_sam3_onnx.py --int8`. On an i7-9750H (12 threads, no VNNI), four flax photos with complex background and two exemplar boxes, CPU:

    | | fp32 | fp16 | int8 |
    |---|---|---|---|
    | Files | 3.4 GB | 1.7 GB | 1.2 GB |
    | Vision encoder | 23.7 s | 41.8 s | 16.8 s |
    | Decoder | 3.3 s | 6.4 s | 3.0 s |
    | Capsules found (fp32 = 132) | 132 | 132 | 132 |
    | Mask IoU with fp32 | 1 | 0.994-0.999 | 0.986-0.995 |

    Speed depends on the CPU: INT8 gains more where the CPU has VNNI instructions. fp16 is the slowest on the CPU (its kernels cast around fp16) and is meant for the GPU.
  * **SAM 3 runs on the GPU through CUDA.** The vision encoder files declared the three FPN outputs (288, 144 and 72 px) with the same symbolic size, so ONNX Runtime reused a buffer of the wrong size on the GPU: "Shape mismatch attempting to re-use buffer" at `/neck/fpn_layers.1/proj2/Conv` on CUDA, and error 8007023E at the same node on DirectML, which had been taken for a lack of memory. `export_sam3_onnx.py` now writes the real sizes (`fix_vision_output_shapes()`, also applied with `--skip-export` to graphs exported earlier), and the published encoders (fp32, fp16 and int8; weights unchanged) were corrected. With the CUDA build of ONNX Runtime (`onnx_install(engine = "cuda")`) and the CUDA 12 / cuDNN 9 libraries, SAM 3 now uses CUDA whatever provider the other models use; on Windows the libraries shipped with PyTorch are found automatically (`options(pliman.cuda_path)` for other folders). After a CUDA run the memory arena is returned (`memory.enable_memory_arena_shrinkage`), so the next image does not page to system memory, and on CUDA fp16 the encoder and decoder stay loaded together on a 4 GB card.
  * Without CUDA, SAM 3 runs on the CPU, and `options(pliman.sam3_precision)` unset (or `"auto"`) now means `"int8"` there and `"fp16"` on the GPU, as before. On GPUs without Tensor Cores `options(pliman.sam3_precision = "fp32")` is faster, at twice the download (3.4 GB); on the GTX 1650 it was the fastest at every step: first click 20.0 s (fp16 24.2 s, CPU int8 28.6 s), a new click on the same photo 1.6 s (4.4 s, 3.9 s), the next photo 17.2 s (18.9 s, 22.5 s). DirectML is used for SAM 3 only after `pliman_gpu_provider("dml")`: with the corrected files, each DirectML run on a GTX 1650 still made Windows reset the driver. EfficientSAM3 keeps using DirectML.
  * Twelve flax photos with complex background (377 labelled capsules), two exemplar boxes each, i7-9750H + GTX 1650 4 GB, seconds per photo (vision encoder + decoder):

    | | CUDA fp32 | CUDA fp16 | CPU int8 | CPU fp32 | CPU fp16 |
    |---|---|---|---|---|---|
    | Time | 12.3 | 17.3 | 22.4 | 31.7 | 48.8 |
    | Precision / recall | 0.878 / 0.973 | 0.874 / 0.971 | 0.886 / 0.966 | 0.878 / 0.973 | 0.878 / 0.973 |
    | Mask IoU with CPU fp32 | 1 | 0.996 | 0.987 | 1 | 0.996 |

    The GTX 1650 has no Tensor Cores: fp16 is no faster than fp32 there, and gains on other GPUs depend on the hardware. Through pliman, with the text encoder and the image preprocessing, CUDA fp16 took about 20 s per photo.
  * **Clicks without SAM 2.1.** The vision encoder now also gives the outputs of SAM 3's tracker neck (`embedding`, `high0`, `high1`; the four FPN outputs are identical to the previous files, maximum difference 0 in fp32, fp16 and int8), and the new SAM 3 click decoder (`sam3_click_decoder.onnx`, 22 MB; 11 MB in fp16) turns each click into the object's box and outline from the image features already in memory. The `e` clicks of the review and exemplar points in `prompt` no longer load SAM 2.1 and encode the image a second time. On 98 clicks at the centre of labelled flax capsules (4 photos), the box IoU with the reference was 0.807 (SAM 2.1: 0.816), 92% of the clicks with IoU >= 0.7 for both. On a GTX 1650 (CUDA fp16) the decoder runs in 0.05 s, and with the background encoder busy on the next image a correction with `e` took 3.9 to 4.6 s instead of 7 to 17 s, and with `a` 2.8 to 3.8 s instead of 8 to 13 s: SAM 2.1 no longer competes for GPU memory (3.2 instead of 3.9 GB at the peak). SAM 2.1 is still used when the click decoder is missing (`options(pliman.sam3_force_sam2 = TRUE)` forces it). Sets already downloaded are updated once (the vision encoder is downloaded again: the weights are unchanged, and the files grew by 14 to 28 MB) and the click decoder is fetched; `export_sam3_onnx.py` exports both by default. The int8 set uses the fp32 click decoder.
  * **Exemplars by double-click.** With `double_click = TRUE` in `yolo_dataset_export(model = "sam3", interactive = TRUE)` or in `image_segment_dl(model = "sam3")` with no prompt (or `options(pliman.sam3_double_click = TRUE)`; off by default), two clicks on the same spot mark an exemplar with a point instead of a box, and the SAM 3 click decoder turns it into the object's box; boxes and points can be mixed. The interactive exemplar drawing of `image_segment_dl(model = "sam3")` follows the same option. The time of the click decoder is counted as model time in the annotation log.
  * **The next images are encoded in the background.** In `yolo_dataset_export(model = "sam3", interactive = TRUE)`, a background R session (`callr`, now in Suggests) runs the vision encoder for the next 2 images while the current one is reviewed, and writes their features to a temporary folder. The interactive session reads them into its feature cache and no longer loads the vision encoder itself, so on a 4 GB card only one copy of the encoder is in GPU memory (3.1 GB used at the peak on a GTX 1650, with the decoder in the interactive session). Inputs that were not prepared ahead, such as an `e` click on a photo shown with an exemplar strip, go to the same session ahead of the queue. When the exemplar memory is turned on (`memory_size`), an image is encoded with the memory as it was when it was queued, one image older than without prefetching. On four flax photos (GTX 1650, CUDA fp16, 25 s of review per photo), the first proposal took 34 s on the first photo (the background session starts), then 4.2, 2.9 and 2.3 s, against 19 to 21 s without prefetching, with the same boxes. `options(pliman.sam3_prefetch = 0)` turns it off; another number changes the number of images encoded ahead. It needs a CUDA GPU or the CPU (DirectML is not used by the background session), and image files (not `Image` objects).
  * **Encoding while the exemplars are marked.** `image_segment_dl(model = "sam3")` and `image_detect_dl(model = "sam3")` without `prompt` ask for the exemplars on the image before anything runs, and the vision encoder used to start only after `<Esc>`. The encoder does not depend on the exemplars, so the image is now sent to the same background session as soon as it is shown, and the features are ready, or nearly so, when the exemplars are done. On a wheat photo (1024 x 1024 px, 45 heads, GTX 1650, CUDA fp16) the wait after `<Esc>` fell from 27.2 to 8.6 s after 25 s of marking, with the same 45 boxes. It needs the SAM 3 graphs already downloaded (on first use they are downloaded after the exemplars, as before) and is turned off with `options(pliman.sam3_prefetch = 0)`.
  * **Labeling part by part.** `yolo_dataset_export(revise_tiles = TRUE)`, for `model = "persam"`, `"sam3"` and `"efficientsam3"`, cuts each image in overlapping parts (automatic, or `2`, `c(3, 2)`) that go through the labeling loop like images, for photos with many small objects. Each part is analysed at the full input size of the model, shown enlarged and reviewed; the exemplars of the first part are used on the others (for SAM 3, as crops with a margin of background), and SAM 3 encodes the next parts in the background. The dataset stores whole images with one label file each, and an object found in two parts is kept once. The default is `FALSE`; the time grows with the number of parts and depends on the hardware. `yolo_dataset_review(revise_tiles = )` also accepts the number of parts.
    The background session does not start a new image while the interactive session runs the SAM 3 decoder or a click (a `busy` file in the queue folder; jobs the interactive session waits for are not held, and a stale file is ignored after 30 s), and the image after the next one is queued only when the review of the next one starts. Encoding the next image during the decoder of the current one slowed that decoder from 1.7 to 3.4 s on a GTX 1650 (CUDA fp16); with 20 s of review per photo, six photos took 147 s instead of 155 s.
  * Fixed: a GPU run of SAM 3 that returned an empty output (device reset, exhausted memory) was reported as "0 instances". The C++ code now checks the vision features, the decoder scores and the click masks of GPU runs; such a run is repeated on the CPU (with the int8 set when the precision is automatic) with a warning, and the GPU is not used again by SAM 3 in the R session (`pliman_clear_sessions()` re-enables it).
  * GPU memory: before running the vision encoder on DirectML, the other cached GPU sessions are released and, when the free memory is still under the estimate (`options(pliman.sam3_vram_mb)`, default 3500 MB at 1008 px), SAM 3 runs on the CPU with a warning. On a 4 GB GTX 1650 (3345 MB budget) the fp16 encoder fails under DirectML even with nothing else loaded, and DirectML hung the device instead of failing cleanly; with the estimate, SAM 3 goes to the CPU there without trying the GPU (use `options(pliman.sam3_precision = "int8")` on such machines).
  * After a DirectML failure of SAM 3 or of its SAM 2.1 click step, the cached sessions are dropped and the GPU is marked lost for the R session, as for the other models; the next clicks no longer return empty masks from the hung device. `pliman_clear_sessions()` re-enables the GPU.
  * Fixed: the vision encoder's run option `memory.enable_memory_arena_shrinkage = "cpu:0"` made every DirectML run fail ("not an arena based allocator") and fall back to the CPU. It is now set only in CPU sessions, and a run rejected for it is repeated without run options.
* **Segment Anything 2.1 (SAM 2.1)**: Full ONNX Runtime C++ execution for sub-pixel instance segmentation masks, zero-shot polygon extraction, and interactive exemplar prompting.
* **PerSAM (Personalized Segment Anything)**: One-shot visual exemplar segmentation and high-density counting via multi-prototype max-pooling, dense stride-1 convolutional ZNCC matching, and ViT semantic guidance.
* **Grounded-SAM & Open-Vocabulary Detection**: Zero-shot text-prompted instance segmentation and bounding box proposals combining Grounding DINO with SAM 2.1.
* **Optical Character Recognition (OCR)**: High-throughput scene text detection and recognition via `image_ocr_dl()` powered by DBNet and PaddleOCRv4/v5 (Latin, English, multilingual), plus Microsoft TrOCR transformer decoders.
* **Automated Batch OCR Renaming**: `image_rename_ocr()` with regex-based tag extraction, automatic folder restructuring, and collision-free `image_rename_undo()` rollback logs.
* **Low-Light Image Restoration & Enhancement**: `image_restore_dl()` featuring Zero-DCE (Zero-Reference Deep Curve Estimation) and NAFNet for noise removal and deblurring.
* **Deep Feature Embeddings & Visual Discovery**: High-dimensional semantic feature representations via OpenAI CLIP ViT-B/32 (512-D) and Meta DINOv2-S (384-D), with spatial PCA false-color mapping.
* **Real-ESRGAN Super-Resolution**: Neural upscaling (`2x` and `4x`) via `image_superres_dl()` for enhancing low-resolution plant imagery and similarity heatmaps.
* **Zero-Shot World Detection**: `image_detect_world()` enabling open-vocabulary object localization across arbitrary text prompts.
* **Keypoint Pose Estimation**: `image_pose_dl()` and `yolo_dataset_label_pose()` for joint detection, skeleton analysis, and custom pose dataset annotation.

### YOLO Dataset Curation, Annotation & Training Pipeline
* **Interactive Manual Bounding Box Labeling**: `yolo_dataset_export(model = "manual")` (or `"box"`, `"boxes"`) allows instant, lightweight 2-click bounding box drawing (zero AI downloads or GPU required) with live interactive review, undo, and multi-class support.
* **Automated Dataset Export & Active Learning**: `yolo_dataset_export()` supports PerSAM one-shot exemplars, Grounded-SAM text prompts, pre-trained YOLO pseudo-labeling, classical contour extraction, and pure manual labeling with automatic `train`/`val`/`test` splitting and `data.yaml` generation.
* **Few-Shot Fitting & Rapid Propagation**: `yolo_fewshot_fit()` and `yolo_fewshot_predict()` for fitting compact visual prototype memories from 1-5 sample images and propagating labels across thousands of images in seconds.
* **SAM 3 in `yolo_dataset_review()`** (and its aliases): with `model = "sam3"` (or `"efficientsam3"`) the labels already in each image are the exemplars, so no click or prompt is needed. The image opens with its labels plus the similar objects that had none (drawn with a slightly thicker line and in warm colors, while the existing labels are thin and cyan; `rainbow = FALSE` draws all the added ones in magenta), ready to check and save.
  * Small objects: the image is analysed in overlapping parts, each at the full 1008 x 1008 input. `sam3_tiles = "auto"` (default) chooses 1 to 3 parts per side from the size of the labelled objects. On a photo of flax capsules ~24 px wide on a wooden board, SAM 3 recovered 29 of 164 labels on the whole photo and 164 of 164 in 3 x 3 parts, and it also proposed 148 objects without a label.
  * As in `yolo_dataset_export()`, only the first image is waited for: a background process encodes the next ones during the review (`options(pliman.sam3_prefetch)`; needs `callr`). Times depend on the hardware and on the number of parts.
  * `revise_tiles = TRUE` reviews each photo part by part: the first part appears, enlarged, as soon as it is encoded, and the others are encoded while it is reviewed. If the review stops before the last part, the work is saved and the photo is shown again on resume.
  * **The search of the next part is also made in the background.** The background process runs the SAM 3 decoder of each part right after encoding it, with the labels that part would use as exemplars, so with `revise_tiles` the boxes of the next part appear on `<Enter>` without waiting for the decoder. While a part is reviewed, the next one is searched again whenever its exemplars change (labels drawn or removed near it). A search made ahead is used only when its exemplars, threshold and model are exactly those of the search that would run on `<Enter>`; otherwise it runs again in the session, so the boxes are identical to a review without it. `options(pliman.sam3_predecode)`: `"auto"` (default; on with the CPU and with GPUs of at least 6 GB, where the background decoder fits next to the encoder), `TRUE` or `FALSE`. The number of searches made ahead is reported at the end of the session. The gain depends on the hardware.
  * New editor commands, all with continuous clicks until `<Esc>`: `e` (one click per missing object) and `f` (click badly placed boxes to refit them; also `f 3,5` and `f all`), besides `x` (search again with the current labels) and `t <value>` (confidence threshold of the added objects). `u` undoes the last change and `z` enlarges an area of the photo, with or without a model. Box lines get thinner when the objects are small on the screen.
  * New editor command `model sam3` (or `model efficientsam3`): a review started without a model can turn SAM 3 on when it is needed, for example on a photo with many unlabeled objects. The photo is saved and opened again with its labels as exemplars, so SAM 3 adds the missing objects, and its commands (`e`, `x`, `t`, `f`) stay available until `model off`, which goes back to reviewing without a model (keeping the boxes on screen and stopping the background process).
  * New editor command `pick` (SAM 3) in `yolo_dataset_review()`: for a photo whose labels are wrong, draw 1 or 2 typical objects and SAM 3 finds the similar ones, replacing the old labels (`u` brings them back); in parts, only those of the part on screen. `model sam3 pick` turns SAM 3 on in a review without a model and starts the photo with `pick`, without searching from the wrong labels first.
  * `yolo_dataset_export()`: zoom (`z`, 2 clicks; `z off` shows the whole image) in the manual box annotation (`model = "manual"`; press `<Esc>` before the first box to zoom first, and drawing starts in the area right away), in the review of PerSAM and SAM 3, as in `yolo_dataset_review()`, and before the exemplars of PerSAM and SAM 3 (press `<Esc>` with no exemplar, then `z`; the exemplars are then given in the area; after `s` in a zoomed PerSAM review, the new exemplars are clicked in the same zoom). An unknown answer at the PerSAM "no point clicked" prompt now asks again instead of skipping the image.
  * `yolo_dataset_review(split = "val")` (or `"train"`, `"test"`) without `image` now reviews only the images of that split; before, `split` was used only with numeric indices and the whole dataset was listed. When `split` is not given, all splits are reviewed, as before.
  * New editor command `crop` in `yolo_dataset_review()`: crops the photo on screen to an area with the photo's proportion (2 clicks and a confirmation), adjusting boxes and polygons (objects cut by the edge keep the part inside; those mostly outside are left out). The original image is kept in `<dir>/crop_backup`.
  * New editor command `tiles` in `yolo_dataset_review()`: reviews the photo on screen in parts (`tiles` for 2 x 2, `tiles 3`, `tiles 3x2`) or whole (`tiles off`), with or without `revise_tiles` and with or without a model. Without a model, `revise_tiles = TRUE` now splits every photo into at least 2 x 2 parts; before, the automatic grid (made for the input size of SAM 3) left photos with large objects, or with no labels, whole.
  * Default `mode` with SAM 3 is `"append"`: existing labels are never replaced unless `mode = "replace"` is given. Previously `model = "sam3"` fell through to `analyze_objects()`.
* Fixed: adding a box by hand (`a`) in `yolo_dataset_review()` to a segmentation dataset saved the whole label file as bounding boxes, losing the polygons. The new box is now saved as a 4-corner polygon and the others are kept.
* **Interactive Dataset Review & Correction**: `yolo_dataset_review()` (and `yolo_dataset_edit()`) provides visual auditing, one-click false positive deletion (`r`), 2-point box addition (`a`), threshold tuning (`t`), and live annotation synchronization.
* **Dataset Auditing, Hygiene & Manipulation**: Comprehensive suite for dataset lifecycle management:
  - `yolo_dataset_audit()`: Validates label syntax, detects out-of-bounds coordinates, empty annotations, and missing image pairs.
  - `yolo_dataset_dedup()`: Identifies duplicate or near-duplicate frames via perceptual and feature hashing.
  - `yolo_dataset_merge()` & `yolo_dataset_split()`: Merges multiple datasets with automated class ID remapping and splits datasets into balanced partitions.
  - `yolo_dataset_augment()`: Rich offline data augmentation (photometric jitter, perspective shifts, cutouts, rotations, noise).
  - `yolo_dataset_copypaste()`: Automated foreground object copy-paste augmentation for expanding rare object classes.
  - `yolo_dataset_tiling()`: Ultra-resolution image slicing for small object detection.
  - `yolo_dataset_balance()`: Balances class distributions via selective oversampling or undersampling.
  - `yolo_dataset_anonymize()`: Automated blurring/pixelation of sensitive objects (faces, license plates, badges).
  - `yolo_dataset_convert()` & `yolo_dataset_to_segment()`: Converts between detection bounding boxes and instance segmentation polygons.
  - `yolo_dataset_zip()` & `yolo_dataset_unzip()`: Lossless compression and sharing of YOLO datasets.

### Model Training, Testing & Diagnostics
* **Integrated YOLO Training Workflow**: `yolo_train()` and `yolo_train_workflow()` provide complete training management with automated dependency setup, tensorboard tracking, checkpoint recovery, and hyperparameter tuning.
* **Model Evaluation & Error Analysis**: `yolo_model_test()` and `yolo_error_analysis()` generate detailed confusion matrices, precision-recall breakdowns, and diagnostic error classifications (background confusion, localization errors, false positives).
* **Model & Pipeline Comparison**: `image_compare_dl()` (with `plot.image_compare_dl()`) compares two detection or segmentation outputs (`image_detect_dl()` or `image_segment_dl()`) via IoU instance matching, supporting intersection (`mode = "intersection"`), symmetric or one-sided difference (`mode = "difference"`, `"only_x"`, `"only_y"`), and union (`mode = "all"`), with automatic status color-coding, legend, and Jaccard/Dice metrics.
* **Dedicated Plot Methods & Enriched Geometry**:
  - Added S3 methods `plot.image_segment_dl()` and `plot.image_detect_dl()` for re-rendering segmentation and detection overlays with customizable visual parameters and seamless `image_combine()` integration.
  - `image_detect_dl()` and `image_segment_dl()` now report bounding-box geometry (`width`, `height`, `box_area`) alongside polygon mask `area` and `box_fill` (`area / box_area` mask-to-box fill ratio), and consistently attach `attr(x, "labels")` and `attr(x, "semantic_map")` (including `-sem` semantic segmentation models).
* **Publication-Ready Grid Headers in `image_combine()`**: Added `row_labels`, `col_labels`, `strip_bg`, `strip_col`, `strip_cex`, and automatic device-aspect-ratio-fitted `strip_size` for multi-row and multi-column image panels.
* **Quantization & Edge Optimization**: `model_to_int8()`, `model_to_fp16()`, `onnx_quantize()`, and `yolo_export_engine()` for deploying lightweight INT8/FP16 models and TensorRT engines.

### 3D Reconstruction & Video Analytics
* **Gaussian Splatting & 3D Phenotyping**: `gs_create()`, `gs_render()`, `gs_measure()`, and `gs_segment_sam()` for 3D point cloud generation, volumetric plant reconstruction, and novel view synthesis.
  - `gs_fit()` now follows Kerbl et al. (2023): anisotropic Gaussians (scales + rotations), SH up to degree 3, L1 + D-SSIM loss, extent-relative densification, opacity reset and exact analytical gradients. The GPU back end (PyTorch + CuPy runtime-compiled CUDA kernels) bins splats into tiles correctly (previously each tile received an arbitrary slice of Gaussians).
  - COLMAP reconstructions with lens distortion (e.g. `"OPENCV"`) are undistorted with `image_undistorter` before training; point clouds are initialized with opacity 0.1 and k-NN scales.
  - `gs_viewer()` renders true anisotropic, depth-sorted splats (WebGL2) and opens trained splats in `"splats"` mode; fixed a duplicated `let` declaration that prevented the viewer script from running, plus crop/export errors.
  - `gs_export_ply()` writes the full 3DGS PLY layout (`f_rest_*`), and `gs_import_metashape()` reads trained 3DGS PLY files back.
  - `gs_viewer()` gains the **GS Studio** panel (`tools = TRUE`; code in `inst/viewer/`):
    - *Render*: view-dependent color from the spherical harmonics (bands 1-3, 8-bit quantized), floater filter (minimum opacity and maximum splat size), exposure/contrast/saturation/gamma and background color.
    - *Edit*: rectangle, lasso and brush selection with delete, keep-selected, invert and undo; a section (clipping) plane along X, Y, Z or the view direction; export of the visible splats as a full 3DGS PLY (SH, opacity, scales, rotations), readable by `gs_import_metashape()`.
    - *Measure*: scale calibration from two points of known distance (new argument `unit_scale`; COLMAP reconstructions are shown in model units until calibrated), polyline, angle and area measurements (live value while drawing; finish with double-click, Enter, right-click, the Finish button or by leaving the tool), and voxel volume plus principal dimensions of the selection.
    - *Output*: camera animations recorded as WebM (turntable, spiral/helix, vortex spiral zoom-in, zoom in-out, orbit with zoom pulses, wiggle and fly-through along the training cameras, with turns, height, zoom, direction and easing controls), high-resolution and transparent PNG snapshots, and a blend/split comparison of the render with the original photo of a training camera.
    - New arguments `focus_subject = TRUE` (opens with the *Focus on Subject* region, 35%) and `min_opacity = 0.2` (initial floater filter; skipped when it would hide more than 90% of the splats). Area measurements are drawn as filled polygons (salmon, alpha 0.5).
    - Picking (ruler, coordinates, measurements) now snaps to the front-most *visible* splat and works in model coordinates, fixing misplaced ruler markers and coordinates when the model is rotated; measurement labels are drawn on top of the splats.
  - `gs_filter_outliers()` gains `method = "density"` (now the default), the same voxel-grid density filter as the *Online Noise Filter* of `gs_viewer()` (`density = "light"`, `"medium"`, `"strong"` or a percentile; `cell_size`). The SOR cut-off (`mean + std_ratio * sd`) is inflated by a few very distant tie points and left most floating noise in SfM clouds; it remains available with `method = "sor"` (or `"both"`). The viewer now uses the same voxel grid as R, so both filters agree.
* **High-Throughput Video Analytics**: `video_detect_dl()` with multi-object tracking (ByteTrack/SORT), C++ state management, and real-time bounding box and mask rendering.
* **Image Stitching & Focus Stacking**: `image_stitch()` for seamless panoramic mosaic construction and `focus_stack()` for extended depth-of-field macro photography.

# pliman 3.2.0
## New Functions
* New `yolo_benchmark()` to measure YOLO inference speed (raw C++ inference, the full `image_detect_dl()` pipeline and, optionally, SAHI) with warm-up iterations excluded from the timings.
* New `pliman_session_info()` and `pliman_max_sessions()` to inspect and size the cache of ONNX Runtime sessions.
* New `pliman_gpu_provider()` and `onnx_available_providers()`: GPU sessions can now use the NVIDIA CUDA and TensorRT execution providers (Windows and Linux, with `onnx_install(engine = "cuda")`), CoreML (macOS) and OpenVINO, besides DirectML. The default (`"auto"`) keeps the previous behaviour; a provider that cannot start falls back to CUDA, DirectML and then the CPU. `pliman_session_info()` reports the provider actually used.
* New `pliman_onnx_profiling()` and `onnx_profile_summary()` to trace which execution provider ran each operator (finds CPU fallbacks inside GPU sessions).
* New `pliman_onnx_graph_cache()` (opt-in): saves ONNX Runtime's optimized graphs to disk so later CPU sessions start faster (SAM 2.1 encoder 3.3 s -> 0.18 s, Grounding DINO 1.7 s -> 0.7 s), with identical predictions.
* New `pliman_build_model_variant()` to build INT8/FP16 SAM 2.1 encoders and a mixed-precision FP16 Grounding DINO, selectable with `options(pliman.sam_encoder = )` and used automatically for Grounding DINO under CUDA/TensorRT. Speed depends on the hardware (see its documentation).
* Modernized `get_card_colors()` with perspective-aware **Bilinear Homography**, dynamic **Negative Buffering** (`buffer = 0.45`), outer margins, multi-statistic extraction (`mean`, `median`, `sd`, `n_pixels`), automated reference matching, $\Delta E$ calculations, and modern overlay/swatch plotting.
* Modernized `image_correction()` to support industry-standard **CCM (Color Correction Matrix 3x3)** with Ridge Regularization, **Affine (4x3)**, **White Balance**, **Cubic (9-term)**, and **Root-Polynomial (20-term)** models with native C++ acceleration and direct integration with `get_card_colors()`.
* New `colorchecker_ref()` providing standard reference sRGB coordinates for 24-patch ColorChecker Classic (Macbeth) charts.
* New `order_quad_corners()` helper for topological quadrilateral vertex sorting.
* New `pick_rgb_area()` to pick RGB mean values of an area drawn by picking points in the image.
* New `object_scatter()` function to plot object thumbnails at x-y coordinates derived from image features.
* New functions for geometric operation on shapefiles.
* New `mosaic_classify()` function to classify orthomosaics based on break values defined by users.
* New `image_contour_line()` function allows users to detect smooth contour lines in an image.
* New `image_canny_edge()` function, which implements Canny Edge detection.
* New `image_line_segment()` function that enables automatic line segment detection using the Line Segment Detector (LSD) algorithm.
* New `measure_injury()` function to compute injury.
* New `image_alpha()` function to create or manipulate alpha channels.
* New `get_uuid()` function for generating unique identifiers.

## Minor Improvements
* **Faster deep-learning inference** (outputs unchanged unless noted):
  - ONNX Runtime sessions: a single process-wide environment, cached input/output metadata, up to 8 cached sessions (was 3) and no eviction of other thread/device variants of the same model, so Grounded-SAM, PerSAM and feature extraction no longer reload models on every call. GPU sessions with static input shapes are warmed up at creation.
  - YOLO decoding reads class scores contiguously (class-major) in parallel, and non-maximum suppression runs per class. Instance masks are decoded in parallel across detections.
  - `image_detect_sahi()` runs all slices (and the full-image pass) in one C++ call (`run_yolo_tiles_cpp()`) for detection and pose models instead of calling `image_detect_dl()` per slice. `video_detect_dl()` with `sahi = TRUE` uses the same path.
  - `video_detect_dl()`: object tracking state is kept in C++ (only per-frame results return to R), the nested-box filter runs in C++, the model is warmed up before the first frame, per-frame records are bound column-wise at the end, and video frames are converted from BGRA to RGB in parallel.
  - Model lookups are cached: alias table built once, directory listings and failed lookups cached, `pliman_download_model()` returns cached paths, model input sizes come from a static table, and GPU and Python environment checks run once per session.
  - Grounded-SAM no longer clears all cached sessions on GPUs with less than 6 GB of memory. Grounded-SAM and PerSAM process each instance mask in a window around its box instead of the full image.
  - `.preprocess_nchw()` (U2Net, RMBG, BEN2, SAM, Grounding DINO, StarDist, DINOv2, CLIP, depth) runs in C++ with identical results.
  - Parallel batch functions give each CPU worker `physical cores / workers` ONNX threads, cap concurrent GPU workers at `getOption("pliman.gpu_workers", 2)`, and no longer serialise the whole input list with every chunk.
  - `save_image = TRUE` in `image_detect_dl_batch()` and `image_detect_sahi_batch()` draws and encodes annotated images natively instead of through the R graphics device (falls back to it for other formats or with `options(pliman.native_save = FALSE)`).
  - SAHI tiles of batch-dynamic YOLO exports run in batches of 8 under CUDA/TensorRT (`PLIMAN_YOLO_TILE_BATCH`), with the same post-processing per tile.
  - Grounding DINO accepts FP16 exports; with an FP16 model the pixel tensor is converted and the outputs widened automatically.
  - Grounded-SAM / PerSAM in `image_segment_dl()` no longer default to the CPU on GPUs with less than 6 GB of memory; any dedicated GPU is used. On such GPUs Grounded-SAM keeps Grounding DINO on the GPU and runs SAM 2.1 on the CPU (`options(pliman.gsam_sam_device =)` overrides), instead of releasing and rebuilding DINO for every image: about 3 s per image after warm-up on a 4 GB GTX 1650, versus ~50 s with the former release policy and ~13 s on the CPU.
  - GPU memory guard (Windows): idle GPU sessions are released before a new one is built when the process is above 80% of its video-memory budget, and a session built over budget is rebuilt once memory frees up. A YOLO model loaded after Grounded-SAM on a 4 GB GPU ran at 145-390 ms per image (part of its memory demoted to system RAM, permanently) and now runs at ~50 ms.
  - A GPU session that fails to build (e.g. GPU memory held by another process) now warns, records the reason in `pliman_session_info()$fallback_reason` and is retried on the GPU after 30 s, instead of silently staying on the CPU for the rest of the R session.
  - Opt-in `options(pliman.video_pipeline = TRUE)` overlaps YOLO inference of the next video frame with tracking/drawing of the current one (identical detections).
* New `max_det` argument in `image_detect_dl()` and `video_detect_dl()` (maximum detections kept after NMS; `0` keeps all). New `filter_nested` argument in `video_detect_dl()`.
* Documented inference-speed guidance and hardware dependence of FP16, INT8 and TensorRT (Tensor Cores; `.engine` files cannot be run by pliman) in `image_detect_dl()`, `video_detect_dl()`, batch and SAHI functions, `yolo_export_engine()`, `onnx_quantize()` and the README. Added deep-learning groups to the pkgdown reference.
* Reduced external package dependencies by replacing heavy external imports (such as **EBImage**`) with native, standalone C++ algorithms for image processing and segmentation.
* Removed dependencies on **future**, **foreach** and **doFuture** in favour of the new **mirai** background engine. This simplifies installation and delivers faster, more reliable parallel processing across all image-based functions.
* Added **cli**-based messages (rules, progress steps and alerts) throughout both parallel and sequential workflows to provide clear, informative status updates during long-running image processing tasks.
* Include morphologic operation when `foreground` and `background` arguments are used in `analyze_objects()`.
* Include option to draw circles in `shapefile_build()`.
* Remove dependency on `lwgeom` package to compute perimeter.
* `mosaic_crop()` now have a `type` argument, that allows returning a cropped or masked raster.
* `image_autocrop()` now has `threshold` and `invert` arguments.
* Include option to compute leaf area using sample images.
* Add `smooth` argument to all `compute_measures()` calls.
* Add prefix and suffix options to measures.
* Include opening/closing in top of morphological operations.
* Update `mosaic_analyze()` to avoid generating basemap when shapefile is available.
* Include shapefile transform and update `shapefile_build()`.
* Include curvilinear layout and color correction.
* Update `ccc` function.
* Clear progress bar after finishing batch processing.
* Include erode and dilate options.
* Added `return_exact = TRUE` to `image_opening()` and `analyze_objects()` to remove noise (including noise touching large objects) while preserving 100% of exact original object boundaries.

## Bug fixes
* `image_detect_dl()` now processes every path of a character vector (previously only the first) and forwards `filter_nested` when given a list of images.
* `image_detect_sahi()` reports `cx`/`cy` in global image coordinates (they were left in slice coordinates).
* YOLO segmentation: where instance masks overlap, the pixel now belongs to the highest-scoring instance (previously the lowest-scoring one overwrote it).
* `update_tracker_cpp()` no longer modifies vectors returned for previous frames in place.
* ONNX Runtime library lookup now honours `engine` in YOLO and StarDist inference.
* `src/Makevars` no longer defines self-referencing linker variables that break builds on Linux/macOS.
* Fix bug with `mosaic_chm()` with lat/lon projection.
* Fix error in `mosaic_chm_extract()`.
* Fix bug with `as_sf = FALSE`.
* Fix bug with `get_measures()` when `verbose = FALSE`.
* Fix bug when importing mosaics with blocks.
* Fix bug when using palettes with reference.

# pliman 3.1.1
## New Functions
* New `object_scatter()` function to plot object thumbnails at x-y coordinates derived from image features

## Minor Improvements
Include morphologic operation when `foreground` and `background` arguments are used in `analyze_objects()`.

# pliman 3.0.0
## New Functions
* Added the `image_label()` to label binary images with options to control a `max_gap`, ie., the maximum allowable gap (in pixels) between connected components to be considered as part of the same object.
# pliman 3.0.0
* Introduced the `mosaic_*()` family of functions for high-throughput phenotyping, enabling efficient analysis of large-scale image data.
* Added the `shapefile_*()` functions for handling and manipulating shapefiles, providing streamlined spatial data management.

## Minor Improvements
* Fixed a documentation bug related to missing references.
* Additional performance enhancements and minor bug fixes.

# pliman 2.2.0
## New functions
* `mosaic_analyze()` to analyze orthomosaics.

## Minor improvements
* Imports the [poorman](https://github.com/nathaneastwood/poorman) package for data manipulation.
# pliman 2.1.0
## New functions
* A new `mosaic_*()` family of functions to handle orthomosaics from RGB and multispectral images.

* `object_export()` and `object_export_shp()` to export objects from single images to multiple images.
* `image_augment()` to augment an image by rotating it multiple times.


## Bug fixes
* Setting `save_image = TRUE` in `measure_disease_byl()` now exports the processed images to a local directory, allowing the use of `sad()` call to the created object.


## Minor improvements 
* Arguments r, g, b, re, and nir now included in `analyze_objects()`, `analyze_objects_shp()`, and `image_view()`, allowing to correctly choose the image band.
* `image_segment_mask()` now has a `col_background` argument.
* Argument `width_at` included in `analyze_objects()`.

# pliman 2.0.1
## New functions

* `object_export_shp()` and `object_export()` to export objects from an image to multiple images in the current working directory.
* `plot_index_shp()` to plot rectangles on top of an RGB image, where each rectangle is colored based on a quantitative variable.

## Bug fixes
* Fix bug in `poly_center()` by calling the column position instead column name (`X1`)


# pliman 2.0.0
## New functions
* `analyze_objects_iter()` to execute an interactive section of `analyze_objects()`.
* `measure_disease_byl()` to measure disease severity '`by` `l`eaf' in an image with several leaves.

* `object_split()` to split multiples objects of an image into a list of images.
* `pca()`, `plot.pca()`, `get_biplot()` as helper functions to perform Principal Component Analysis.
* `rownames_to_column()`, `column_to_rownames()`, `separate_col()`, `round_cols()` as helper functions to manipulate data.

* A set of `poly_*()` function to analyze polygons. All of them are based on a set of coordinate points describing the edge of the object(s). See ?`utils_polygon` for more details.

* `get_wd_here()` and `set_wd_here()` to deal with working directories.

* `apply_fun_to_imgs()` to apply a function (or functions) to a set of images stored in the working directory.

* `make_brush()`, `make_mask()`, and `image_segment_mask()` to create masks and segment images based on such a mask.

* `image_segment_manual()`, `image segment kmeans()`, and `image_segment_mask()` to perform image segmentation in different ways.

* A new family of `efourier_*()` functions to performs Elliptical Fourier Analysis.
   - `efourier()`:	Elliptical Fourier Analysis
   - `efourier_coefs()`:	Get Fourier coefficients
   - `efourier_error()`:	Erros between the original and reconstructed outline
   - `efourier_inv()`:	Inverse Elliptical Fourier Analysis
   - `efourier_norm()`:	Normalized Fourier coefficients
   - `efourier_power()`:	Power in Fourier Analysis
   - `efourier_shape()`:	Draw shapes based on Fourier coefficients
   
* A new family of `landmarks_*()` functions to handle landmarks
   - `landmarks()`: Create image landmarks
   - `landmarks_add()`:	Artificially inflates the number of landmarks
   - `landmarks_angle()`:	Angles between landmarks
   - `landmarks_dist()`:	Distances between landmarks
   - `landmarks_regradi()`:	Pseudolandmarks with equally spaced angles
   
* `object_edge()` to detect edges in images using Sobel-Feldman Operator.

* A new family of `*_shp()` functions to analyze shape files.
   - `image_shp()` to construct a shape file from an image.
   - `object_split_shp()` to splits image objects based on a shapefile.
   - `analyze_objects_shp()` to analyze objects using shapefiles.
   - `measure_disease_shp()` to measure disease using shapefiles.
   
* New `plot_index()` function to plot an image index using raster package, and optionaly using the mapview package to show the image index.

* New `image_view()` function to create an interactive map view of an image. This function allows users to interactively edit and analyze an image using [mapview](https://r-spatial.github.io/mapview/) and [mapedit](https://github.com/r-spatial/mapedit) packages.

* New `image_prepare_mv()` function to prepare an image to be analyzed for `analyze_objects_shp()`. This function aligns and crops the image using either base or mapview visualization.

## New features
* New `viewer` option added. Now, iterative functions such as `pick_palette()` and `measure_disease_iter()` have an argument `viewer`. If not provided, the value is retrieved using `get_pliman_viewer()`. This option controls the type of viewer to use for interactive plotting. The available options are "base" and "mapview". If set to "base", the base R graphics system is used for interactive plotting. If set to "mapview", the [mapview](https://r-spatial.github.io/mapview/) package is used, allowing the users to draw shapes like points and polygons with [mapedit](https://github.com/r-spatial/mapedit) package. To set this argument globally for all functions in the package, you can use the `set_pliman_viewer()` function. For example, you can run `set_pliman_viewer("mapview")` to set the viewer option to "mapview" for all functions.

* [Haralick's features](https://ieeexplore.ieee.org/document/4309314) that quantify pixel texture for image objects were included.

* Several measures were added in `analyze_objects()`. The function now wraps some `poly_*()` functions to compute shape measures such as width, length, elongation, circularity. Haralick's features are now computed by default. .  This improvement was at cost of a slight increase in computation time.

* `analyze_objects()`, `measure_disease()`, and `measure_disease_byl()` have now a `filter` argument that applies a median filtering in the binary mask. This is useful to reduce the noise in the segmentation of objects.

* Arguments `reference_larger` and `reference_smaller` were included in `analyze_objects()` indicating when the larger/smaller object in the image must be used as the reference object.

* Arguments `efourier` and `nharm` included in `analyze_objects()`. If `efourier = TRUE`, Elliptical Fourier analysis is computed for each object depending on the number of harmonics (`nharm`).

* Logical arguments `reference_larger` and `reference_smaller` included in `analyze_objects()`. Those indicates when the larger/smaller object in the image must be used as the reference object. This only is valid when `reference = TRUE` and `reference_area` indicates the area of the reference object. **IMPORTANT**. When `reference_smaller` is used, objects with an area smaller than 1% of the mean of all the objects are ignored. This is used to remove possible noise in the image such as dust. So, be sure the reference object has an area that will be not removed by that cutpoint.

* `Rcpp` and `RcppArmadillo` dependencies were included, allowing the implementation of `C++` code. This will dramatically reduce the time computing of some functions/procesures. As an example, we wave.
  - Reduction in time processing from more than 5 minutes to less than 1 second using the new `object_rgb()` function to extract the RGB values from an image (1445 x 1084) with ~1400 objects.
  - Reduction in time processing of the set of `*_poly()` functions.


## Minor changes
* `get_measures()` now remove known objects from the results when using the `id` argument.
* The right-hand of argument `measure` in `get_measures()` now accepts a numeric object stored in the global environment.
* `analyze_objects()` now returns the objects `object_index` and `object_rgb` when the argument `pattern` is used. Thanks to [João Paulo Oliveira Ribeiro](https://www.researchgate.net/profile/Joao-Paulo-Ribeiro) for alerting me regarding this issue.
* New argument `reference` in `analyze_objects()` to adjust measures using a reference object in the image.
* Argument `object_index` in `analyze_objects()` now recognizes the names of built-in indexes (see ?`pliman_indexes()`).
* `plot.image_index()` not limits the number of pixels to reduce plotting time.
* `show_image` argument changed with `plot` to standardize the argument across functions.
* `rgb_to_hsb()` optimized using `C++`.
* Change `rows` and `cols` with `nrow` and `ncol`, respectively, in functions `analyze_objects_shp()`, `image_shp()`, `measure_disease_shp()`, and `object_split_shp()`, to standardize the arguments across functions.




# pliman 1.1.0
## New functions
* `measure_disease_iter()` to measure disease in an interactive section.
* `pick_count()` to count objects in an image manually.
* `pick_palette()` to create an image palette by picking up color point(s) from the image
* `pick_rgb()` to pick up the RGB values from selected point(s) in the image.
* `summary_index()` to summary the index either between and within objects.
* `pliman` now exports the foward-pipe operator `%>%`. Code from [poorman](https://github.com/nathaneastwood/poorman/blob/master/R/pipe.R) package.

## Minor changes
* Deprecated functions in the last version (`count_objects()`, `image_show()`, `leaf_area()`, `objects_rgb()`, `prop_segmented()`, and `symptomatic_area()`) were removed.
* Use Bootstrap 5 from [pkgdown 2.0.0](https://pkgdown.r-lib.org/news/index.html#bootstrap-2-0-0) in the package site.


# pliman 1.0.0
## New functions
* `analyze_objects()` is now used as the main function to compute the number and shape of objects.
* `measure_disease()` is now used as the main function to perform phytopatometry studies. The function can compute symptomatic area, as well as the number and shape of lesions.
* `image_segment_iter()` is used to performs iterative image segmentation.
* `conv_hull()`, `poly_area()`, `poly_mass()`, `poly_spline()`, `plot_contour()`, and `plot_ellipse()` as utilities for analyzing polygons.
* `dpi()` to compute the resolution (dots per inch) of an image.
* `tune_tolerance()` for tunning the `tolerance` parameter.

## Deprecated functions.
* `objects_rgb()` will be depracated in the future. Now, to compute an index for each object use the `object_index` argument in  `analyze_objects()`, for example, `analyze_objects(object_index = "B")`.
* `leaf_area()` will be depracated in the future. Now, combine `analyze_objects()` with `get_measures()` to obtain the area and shape of objects (leaves).
* `prop_segmented()` is now deprecated in favour of `image_segment_iter()`.
* `count_lesions()` is now deprecated. Now, to compute the number and shape of lesions, use the argument `show_features = TRUE` in `measure_disease()`.
* `image_show()` is now deprecated in favour of `plot()`.
   
## Minor improvements
* Include `fill_hull` argument in `symptomatic_area()` and `count_lesions()`
* Improve `image_contrast()` function to avoid error regarding image resolution.
* New argument `subfolder` in `image_export()` to export an image to a subfolder.
* Now `EBImage` installation is checked when pliman is installed.
* `image_pliman()` now returns the image object instead of the path to the image. So, it is not necessarily to call it within `image_import()`.

# pliman 0.3.0
## New functions
* `image_autocrop()` for automatic image cropping.
* `image_filter()` to perform median-based filtering.
* `image_contrast()` to improve contrast by performing adaptive histogram equalization
* `object_coord()` to get the object coordinates and (optionally) draw a bounding rectangle around multiple objects in an image.
* `object_id()` to get the object identification in an image.
* `object_isolate()` to isolate an object from an image.
* `prop_segmented()` to perform (iterative) image segmentation with pixels proportion.

## Minor improvements
* New argument `filter` in `count_objects()` and `prop_segmented()`.

# pliman 0.2.0
* Includes the suggestions given by the CRAN team in the first submission

# pliman 0.1.0

* The first version of `pliman` package submitted to CRAN.
