.index_csv_cache_env <- new.env(parent = emptyenv())
get_cached_indexes_df <- function() {
  if (is.null(.index_csv_cache_env$df)) {
    fpath <- system.file("indexes.csv", package = "pliman", mustWork = TRUE)
    .index_csv_cache_env$df <- read.csv(file = fpath, header = TRUE, sep = ";")
  }
  .index_csv_cache_env$df
}

#' Analyzes objects in an image
#'
#' @description
#' * [analyze_objects()] provides tools for counting and extracting object
#' features (e.g., area, perimeter, radius, pixel intensity, Haralick texture,
#' veins, and Fourier descriptors) in an image using an ultra-fast, cache-optimized
#' C++ computer vision engine. See more at the **Details** section.
#' * [analyze_objects_iter()] provides an iterative section to measure object
#' features using an object with a known area.
#' * [plot.anal_obj()] produces a histogram or density plot for object measures or
#' R, G, and B values when argument `object_index` is used in [analyze_objects()].
#' * `analyze_objects2()` is maintained as an exact alias for [analyze_objects()].
#'
#' @details A binary image is first generated to segment the foreground and
#'   background. The argument `index` is useful to choose a proper index to
#'   segment the image (see [image_binary()] for more details). It is also
#'   possible to provide color palettes for background and foreground (arguments
#'   `background` and `foreground`, respectively). When this is used, a general
#'   linear model (binomial family) is fitted to the RGB values to segment fore- and
#'   background.
#'
#'   Then, the number of objects in the foreground is counted. By setting up
#'   arguments such as `lower_size` and `upper_size`, it is possible to set a
#'   threshold for lower and upper sizes of the objects, respectively. The
#'   argument `object_size` or `sensitivity` can be used to set up pre-defined values of
#'   `tolerance` and `extension` depending on the image resolution. This will
#'   influence the watershed-based object segmentation. Users can also tune up
#'   `tolerance` and `extension` explicitly for a better precision of watershed
#'   segmentation.
#'
#'   If `watershed = FALSE` is used, all pixels for each connected set of
#'   foreground pixels in `img` are set to a unique object. This is faster,
#'   especially for a large number of objects, but it is not able to segment
#'   touching objects.
#'
#'   There are some ways to correct the measures based on a reference object. If
#'   a reference object with a known area (`reference_area`) is used in the image
#'   and `reference = TRUE` is used, the measures of the objects will be
#'   corrected, considering the unit of measure informed in `reference_area`.
#'   There are two main ways to work with reference objects:
#'     * The first is to provide a reference object that has a contrasting color with
#'   both the background and object of interest. In this case, the arguments
#'   `back_fore_index` and `fore_ref_index` can be used to define an index to
#'   first segment the reference object and objects to be measured from the
#'   background, then the reference object from objects to be measured.
#'
#'     * The second one is to use a reference object that has a similar color to the
#'   objects to be measured, but has a contrasting size. For example, if we are
#'   counting small brown grains, we can use a brown reference template that has
#'   an area larger (says 3 times the area of the grains) and then uses
#'   `reference_larger = TRUE`. With this, the larger object in the image will be
#'   used as the reference object. This is particularly useful when images are
#'   captured with background light. The argument `reference_smaller` can be used in the same way.
#'
#'   By using `pattern`, it is possible to process several images with common
#'   pattern names that are stored in the current working directory or in the
#'   subdirectory informed in `dir_original`. To speed up the computation time,
#'   one can set `parallel = TRUE`.
#'
#'   [analyze_objects_iter()] can be used to process several images using an
#'   object with a known area as a template. In this case, all the images in the
#'   current working directory that match the `pattern` will be processed.
#'
#' * Additional measures:
#'    - If `haralick = TRUE`, the function computes 13 Haralick texture features for
#'   each object based on a gray-level co-occurrence matrix (Haralick et al. 1973).
#'    - If `efourier = TRUE` is used, an Elliptical Fourier Analysis (Kuhl and
#'   Giardina, 1982) is computed for each object contour using [efourier()].
#'    - If `veins = TRUE`, vein features are computed for each object using
#'   Difference of Gaussians (DoG) bandpass filtering.
#'    - If `ab_angles = TRUE`, the apex and base angles of each object are
#'   computed with [poly_apex_base_angle()].
#'    - If `width_at = TRUE`, the widths at given percentiles of object height are computed.
#'    - If `pcv = TRUE`, the Perimeter Complexity Value is computed.
#'
#' @param img The image to be analyzed.
#' @param foreground,background,reference_img A color palette for the foreground,
#'   background, and reference object, respectively (optional). If a character
#'   is used (e.g., `foreground = "fore"`), the function will search in the
#'   current working directory a valid image named "fore".
#' @param opening,closing,filter,erode,dilate **Morphological operations (brush
#'   size)**, applied in hierarchical order.
#' @param pick_palettes Logical argument indicating whether the user needs to
#'   pick up the color palettes for foreground and background for the image.
#' @param segment_objects Segment objects in the image? Defaults to `TRUE`. If
#'   `segment_objects = FALSE`, the objects are not segmented and the entire image
#'   is analyzed (useful for whole-canopy indices).
#' @param viewer The viewer option for interactive plotting.
#' @param reference Logical to indicate if a reference object is present in the image.
#' @param reference_area The known area of the reference object.
#' @param back_fore_index A character value to indicate the index to segment the
#'   foreground (objects and reference) from the background. Defaults to `"R/(G/B)"`.
#' @param fore_ref_index A character value to indicate the index to segment
#'   objects and the reference object. Defaults to `"B-R"`.
#' @param reference_larger,reference_smaller Logical argument indicating when the
#'   larger/smaller object in the image must be used as the reference object.
#' @param pattern A pattern of file name used to identify images to be imported.
#' @param parallel If `TRUE` processes the images asynchronously in parallel.
#' @param workers Number of parallel processes.
#' @param watershed If `TRUE` (default) performs watershed-based object detection.
#' @param veins Logical argument indicating whether vein features are computed per object.
#' @param sigma_veins Fine Gaussian scale parameter for vein detection (default `1`).
#' @param veins_thinning Logical value indicating whether Guo-Hall skeleton thinning should
#'   be applied to detected veins (default `FALSE`).
#' @param veins_rel_erode Relative boundary erosion fraction of `min(width, height)` (default `0.005`).
#' @param ab_angles Logical argument indicating whether apex and base angles should be computed.
#' @param ab_angles_percentiles The percentiles indicating the heights of the object for angles.
#' @param width_at Logical. If `TRUE`, widths at quantiles of height are computed.
#' @param width_at_percentiles A vector of heights along the vertical axis of the object.
#' @param haralick Logical value indicating whether Haralick features are computed.
#' @param har_nbins An integer indicating the number of bins for the Haralick matrix. Defaults to 32.
#' @param har_scales An integer vector indicating the number of scales for Haralick features.
#' @param har_band The band to compute Haralick features (1 = R, 2 = G, 3 = B, or `"GRAY"`).
#' @param smooth Whether the object contours should be smoothed with [poly_smooth()].
#' @param pcv Computes the Perimeter Complexity Value? Defaults to `FALSE`.
#' @param pcv_niter An integer specifying the number of smoothing iterations for PCV.
#' @param resize Resize the image before processing?
#' @param trim Number of pixels removed from edges in the analysis.
#' @param fill_hull Fill holes in the binary image? Defaults to `FALSE`.
#' @param invert Inverts the binary image if desired.
#' @param object_size The size of the object (`"small"`, `"medium"`, `"large"`, `"elarge"`).
#'   Used to automatically set up `tolerance` and `extension` parameters.
#' @param sensitivity Sensitivity level for thresholding (`"low"`, `"medium"`, `"high"`, `"extreme"`, or numeric).
#'   Defaults to `"medium"`.
#' @param area_mode The method to compute object area (`"contour"` or `"pixel"`).
#' @param index A character value specifying the index for conversion to binary image.
#' @param r,g,b,re,nir The red, green, blue, red-edge, and near-infrared bands, respectively.
#' @param swir The short-wave infrared band.
#' @param object_index If informed, the average index value for each object is returned.
#' @param pixel_level_index Return indexes computed in `object_index` at pixel level?
#' @param return_mask Returns the mask for the analyzed image?
#' @param return_exact Logical. If `TRUE`, exact morphological reconstruction is performed.
#' @param filter_order Hierarchical order of morphological operations.
#' @param rel_size Relative size threshold as a fraction of mean object area.
#' @param efourier Logical argument indicating if Elliptical Fourier should be computed.
#' @param nharm Number of harmonics for Fourier analysis. Defaults to 10.
#' @param threshold The threshold method (`"Otsu"`, `"Adaptive"`, or numeric).
#' @param k,windowsize Parameters for adaptive thresholding.
#' @param tolerance Minimum height for watershed segmentation.
#' @param extension Neighborhood radius for watershed segmentation.
#' @param lower_noise Objects with area less than `lower_noise` * mean area are removed.
#'   Defaults to `0.10` (i.e., 10% of the mean area).
#' @param upper_noise Objects with area greater than `upper_noise` * mean area are removed.
#'   Defaults to `NULL` (no upper noise filter).
#' @param lower_size,upper_size Lower and upper size limits for object filtering.
#' @param topn_lower,topn_upper Select top `n` objects based on area.
#' @param lower_eccent,upper_eccent,lower_circ,upper_circ Eccentricity and circularity limits.
#' @param randomize Randomize rows before training GLM model?
#' @param nrows Number of rows to sample for GLM training.
#' @param plot Show image after processing?
#' @param show_original Show count objects on the original image?
#' @param show_chull Show convex hull around objects?
#' @param show_contour Show contour line around objects?
#' @param show_bbox Show bounding box around objects?
#' @param contour_col,contour_size Color and size for contour line.
#' @param show_lw Plot length and width lines on each object?
#' @param show_background Show the background?
#' @param show_segmentation Shows object segmentation colored with random permutations?
#' @param col_foreground,col_background Foreground and background colors.
#' @param marker,marker_col,marker_size Type, color, and size of object marker.
#' @param save_image Save the image after processing?
#' @param max_pixels Maximum number of pixels to render when plotting or saving.
#' @param prefix Prefix for processed images.
#' @param dir_original,dir_processed Directories for original and processed images.
#' @param verbose If `TRUE` (default) shows progress summary in console.
#' @param known_area Known area of template object in [analyze_objects_iter()].
#' @param ... Additional arguments passed to methods.
#'
#' @return An object of class `anal_obj` (single image) or `anal_obj_ls` (batch).
#'
#' @references
#' Haralick, R.M., K. Shanmugam, and I. Dinstein. 1973. Textural Features for Image
#' Classification. IEEE Transactions on Systems, Man, and Cybernetics SMC-3(6): 610–621.
#' \doi{10.1109/TSMC.1973.4309314}
#'
#' Kuhl, F. P., and Giardina, C. R. (1982). Elliptic Fourier features of a
#' closed contour. Computer Graphics and Image Processing 18, 236-258.
#'
#' @export
#' @name analyze_objects
#' @aliases analyze_objects2
#' @importFrom utils install.packages
#' @importFrom grDevices col2rgb dev.off jpeg png rgb hcl.colors
#' @importFrom graphics lines par points rect text hist
#' @importFrom stats aggregate binomial glm kmeans predict sd runif dist var density
#' @importFrom utils menu
#' @md
#' @author Tiago Olivoto \email{tiagoolivoto@@gmail.com}
#' @examplesIf interactive()
#' library(pliman)
#' img <- image_pliman("soybean_touch.jpg")
#' obj <- analyze_objects(img)
#' obj$statistics
#'
#' # Top-5 grains with largest area
#' top <- analyze_objects(img, marker = "id", topn_upper = 5)
#' top$results
#'
#' # Reference object correction
#' img <- image_pliman("flax_grains.jpg")
#' res <- analyze_objects(img,
#'                        index = "GRAY",
#'                        reference = TRUE,
#'                        reference_area = 6,
#'                        reference_larger = TRUE,
#'                        lower_noise = 0.3)
#'
analyze_objects <- function(img,
                            foreground = NULL,
                            background = NULL,
                            pick_palettes = FALSE,
                            segment_objects = TRUE,
                            viewer = get_pliman_viewer(),
                            reference = FALSE,
                            reference_area = NULL,
                            back_fore_index = "R/(G/B)",
                            fore_ref_index = "B-R",
                            reference_img = NULL,
                            reference_larger = FALSE,
                            reference_smaller = FALSE,
                            pattern = NULL,
                            parallel = FALSE,
                            workers = NULL,
                            watershed = TRUE,
                            veins = FALSE,
                            sigma_veins = 1,
                            veins_thinning = FALSE,
                            veins_rel_erode = 0.005,
                            ab_angles = FALSE,
                            ab_angles_percentiles = c(0.25, 0.75),
                            width_at = FALSE,
                            width_at_percentiles = c(0.05, 0.25, 0.50, 0.75, 0.95),
                            haralick = FALSE,
                            har_nbins = 32,
                            har_scales = 1,
                            har_band = 1,
                            smooth = FALSE,
                            pcv = FALSE,
                            pcv_niter = 100,
                            resize = FALSE,
                            trim = FALSE,
                            fill_hull = FALSE,
                            erode = FALSE,
                            dilate = FALSE,
                            opening = FALSE,
                            closing = FALSE,
                            filter = FALSE,
                            return_exact = FALSE,
                            filter_order = c("erode", "dilate", "opening", "closing", "filter", "fill_hull"),
                            invert = FALSE,
                            object_size = "medium",
                            sensitivity = "medium",
                            area_mode = c("contour", "pixel"),
                            index = "NB",
                            r = 1,
                            g = 2,
                            b = 3,
                            re = 4,
                            nir = 5,
                            swir = 6,
                            object_index = NULL,
                            pixel_level_index = FALSE,
                            return_mask = FALSE,
                            efourier = FALSE,
                            nharm = 10,
                            threshold = "Otsu",
                            k = 0.1,
                            windowsize = NULL,
                            tolerance = NULL,
                            extension = NULL,
                            lower_noise = 0.10,
                            upper_noise = NULL,
                            rel_size = NULL,
                            lower_size = NULL,
                            upper_size = NULL,
                            topn_lower = NULL,
                            topn_upper = NULL,
                            lower_eccent = NULL,
                            upper_eccent = NULL,
                            lower_circ = NULL,
                            upper_circ = NULL,
                            randomize = TRUE,
                            nrows = 1000,
                            plot = TRUE,
                            show_original = TRUE,
                            show_chull = FALSE,
                            show_contour = FALSE,
                            show_bbox = FALSE,
                            contour_col = "red",
                            contour_size = 1,
                            show_lw = FALSE,
                            show_background = TRUE,
                            show_segmentation = FALSE,
                            col_foreground = NULL,
                            col_background = NULL,
                            marker = "point",
                            marker_col = "red",
                            marker_size = NULL,
                            save_image = FALSE,
                            max_pixels = 2e6,
                            prefix = "proc_",
                            dir_original = NULL,
                            dir_processed = NULL,
                            verbose = TRUE){
  .fix_path_args()

  t0 <- Sys.time()
  format_time <- function(t_start) {
    elapsed_sec <- as.numeric(difftime(Sys.time(), t_start, units = "secs"))
    if (elapsed_sec < 60) {
      sprintf("%.2fs", elapsed_sec)
    } else if (elapsed_sec < 3600) {
      mins <- floor(elapsed_sec / 60)
      secs <- round(elapsed_sec %% 60, 1)
      sprintf("%dm %.1fs", mins, secs)
    } else {
      hrs <- floor(elapsed_sec / 3600)
      rem_mins <- floor((elapsed_sec %% 3600) / 60)
      sprintf("%dh %dm", hrs, rem_mins)
    }
  }

  area_mode <- area_mode[[1]]
  if (!area_mode %in% c("contour", "pixel")) {
    cli::cli_abort("Argument {.arg area_mode} must be one of {.val contour} or {.val pixel}.")
  }

  check_filter_order(filter_order, verbose, erode, dilate, opening, closing, filter, fill_hull)
  if (!is.null(rel_size)) {
    lower_noise <- rel_size
  }
  lower_noise <- ifelse(isTRUE(reference_larger), lower_noise * 3, lower_noise)

  if (!object_size %in% c("small", "medium", "large", "elarge")) {
    cli::cli_abort("Argument {.arg object_size} must be one of {.val small}, {.val medium}, {.val large}, or {.val elarge}.")
  }

  if (!missing(img) && !missing(pattern)) {
    cli::cli_abort("Only one of {.arg img} or {.arg pattern} can be used.")
  }

  if(is.null(dir_original)){
    diretorio_original <- "./"
  } else{
    diretorio_original <- ifelse(grepl("[/\\]", dir_original), dir_original, paste0("./", dir_original))
  }
  if(is.null(dir_processed)){
    diretorio_processada <- "./"
  } else{
    diretorio_processada <- ifelse(grepl("[/\\]", dir_processed), dir_processed, paste0("./", dir_processed))
  }

  help_count <- function(img,
                         foreground = NULL,
                         background = NULL,
                         pick_palettes = FALSE,
                         resize = FALSE,
                         trim = FALSE,
                         fill_hull = FALSE,
                         threshold = "Otsu",
                         erode = FALSE,
                         dilate = FALSE,
                         opening = FALSE,
                         closing = FALSE,
                         filter = FALSE,
                         filter_order = c("erode", "dilate", "opening", "closing", "filter", "fill_hull"),
                         tolerance = NULL,
                         extension = NULL,
                         object_size = "medium",
                         sensitivity = "medium",
                         randomize = TRUE,
                         nrows = 1000,
                         plot = TRUE,
                         show_original = TRUE,
                         show_chull = FALSE,
                         show_contour = FALSE,
                         show_bbox = FALSE,
                         contour_col = "red",
                         contour_size = 1,
                         show_lw = FALSE,
                         show_background = TRUE,
                         show_segmentation = FALSE,
                         marker = "point",
                         marker_col = "red",
                         marker_size = NULL,
                         save_image = FALSE,
                         prefix = "proc_",
                         dir_original = NULL,
                         dir_processed = NULL,
                         verbose = TRUE,
                         col_background = NULL,
                         col_foreground = NULL,
                         lower_noise = 0.1,
                         upper_noise = NULL,
                         lower_size = NULL,
                         upper_size = NULL,
                         topn_lower = NULL,
                         topn_upper = NULL,
                         lower_eccent = NULL,
                         upper_eccent = NULL,
                         lower_circ = NULL,
                         upper_circ = NULL,
                         ab_angles = FALSE,
                         ab_angles_percentiles = c(0.25, 0.75),
                         width_at = FALSE,
                         width_at_percentiles = c(0.05, 0.25, 0.50, 0.75, 0.95),
                         return_mask = FALSE,
                         pcv = FALSE,
                         pcv_niter = 100,
                         object_index = NULL,
                         max_pixels = 2e6,
                         return_exact = FALSE,
                         area_mode = "contour",
                         watershed = TRUE,
                         reference = FALSE,
                         reference_area = NULL,
                         reference_larger = FALSE,
                         reference_smaller = FALSE,
                         reference_img = NULL,
                         back_fore_index = "R/(G/B)",
                         fore_ref_index = "B-R",
                         segment_objects = TRUE,
                         veins = FALSE,
                         sigma_veins = 1,
                         veins_thinning = FALSE,
                         veins_rel_erode = 0.005,
                         haralick = FALSE,
                         har_nbins = 32,
                         har_scales = 1,
                         har_band = 1,
                         smooth = FALSE,
                         index = "NB",
                         r = 1,
                         g = 2,
                         b = 3,
                         re = 4,
                         nir = 5,
                         swir = 6,
                         invert = FALSE,
                         k = 0.1,
                         windowsize = NULL,
                         pixel_level_index = FALSE,
                         efourier = FALSE,
                         nharm = 10,
                         viewer = get_pliman_viewer()) {

    if (is.null(dir_original)) {
      diretorio_original <- "./"
    } else {
      diretorio_original <- ifelse(grepl("[/\\]", dir_original), dir_original, paste0("./", dir_original))
    }
    if (is.null(dir_processed)) {
      diretorio_processada <- "./"
    } else {
      diretorio_processada <- ifelse(grepl("[/\\]", dir_processed), dir_processed, paste0("./", dir_processed))
    }

    if (is.character(img)) {
      all_files <- sapply(list.files(diretorio_original), file_name)
      check_names_dir(img, all_files, diretorio_original)
      imag <- list.files(diretorio_original, pattern = paste0("^", img, "\\."))
      name_ori <- file_name(imag)
      extens_ori <- file_extension(imag)
      img <- image_import(paste(name_ori, ".", extens_ori, sep = ""), path = diretorio_original)
    } else {
      name_ori <- as.character(substitute(img))[1]
      if (is.na(name_ori) || length(name_ori) == 0 || nchar(name_ori) == 0) name_ori <- "img"
      extens_ori <- "png"
    }

    im_dat <- if (inherits(img, "Image")) img@.Data else image_data(img)
    d_img <- dim(im_dat)
    if (length(d_img) == 2) {
      arr <- array(c(im_dat, im_dat, im_dat), dim = c(d_img[1], d_img[2], 3))
      img <- as_image(arr)
      im_dat <- img@.Data
      d_img <- dim(im_dat)
    } else if (length(d_img) == 3 && d_img[3] == 1) {
      im_data_1 <- im_dat[,,1]
      arr <- array(c(im_data_1, im_data_1, im_data_1), dim = c(d_img[1], d_img[2], 3))
      img <- as_image(arr)
      im_dat <- img@.Data
      d_img <- dim(im_dat)
    }

    if(trim != FALSE){
      if(!is.numeric(trim)) cli::cli_abort("Argument {.arg trim} must be numeric.")
      img <- image_trim(img, trim)
      im_dat <- if (inherits(img, "Image")) img@.Data else image_data(img)
      d_img <- dim(im_dat)
    }
    if(resize != FALSE){
      if(!is.numeric(resize)) cli::cli_abort("Argument {.arg resize} must be numeric.")
      img <- image_resize(img, resize)
      im_dat <- if (inherits(img, "Image")) img@.Data else image_data(img)
      d_img <- dim(im_dat)
    }

    # Watershed tolerance & extension setup
    tol_val <- if (is.null(tolerance)) {
      if (!missing(object_size) && missing(sensitivity)) {
        switch(object_size,
               "small"  = 0.05,
               "medium" = 0.10,
               "large"  = 0.20,
               "elarge" = 0.35)
      } else {
        if (is.character(sensitivity)) {
          sens_str <- tolower(trimws(sensitivity[1]))
          lvl <- switch(sens_str,
                        "low"     = 1.0,
                        "medium"  = 2.0,
                        "high"    = 3.0,
                        "extreme" = 4.0,
                        cli::cli_abort("Invalid {.arg sensitivity} '{sens_str}'. Must be one of: 'low', 'medium', 'high', 'extreme', or a numeric value."))
        } else if (is.numeric(sensitivity)) {
          lvl <- as.double(sensitivity[1])
        } else {
          cli::cli_abort("{.arg sensitivity} must be a character string ('low', 'medium', 'high', 'extreme') or a numeric value.")
        }
        0.20 / (2.0 ^ (lvl - 1.0))
      }
    } else {
      as.double(tolerance)
    }

    ext_val <- if (is.null(extension)) {
      if (!missing(object_size) && missing(sensitivity)) {
        switch(object_size,
               "small"  = 1L,
               "medium" = 1L,
               "large"  = 2L,
               "elarge" = 3L)
      } else {
        1L
      }
    } else {
      as.integer(extension)
    }

    bin_precomputed <- NULL
    two_stage_ref <- FALSE

    if (isTRUE(pick_palettes) && interactive()) {
      viewopt <- c("base", "mapview")
      viewopt <- viewopt[pmatch(viewer[[1]], viewopt)]
      if (viewopt == "base") {
        plot(img, max_pixels = max_pixels)
        cli::cli_alert_info("Use the first mouse button to pick up {.strong BACKGROUND} colors. Press ESC to exit.")
      }
      background <- pick_palette(img, r = 5, verbose = FALSE, palette = FALSE, plot = FALSE, col = "blue", external_device = FALSE, title = "Pick BACKGROUND colors", viewer = viewer)
      if (viewopt != "base") {
        image_view(img[1:10, 1:10, ], edit = TRUE)
      }
      if (viewopt == "base") {
        cli::cli_alert_info("Use the first mouse button to pick up {.strong FOREGROUND} colors. Press ESC to exit.")
      }
      foreground <- pick_palette(img, r = 5, verbose = FALSE, palette = FALSE, plot = FALSE, col = "salmon", external_device = FALSE, title = "Pick FOREGROUND colors", viewer = viewer)
      if (isTRUE(verbose)) {
        cli::cli_progress_step(
          msg = "{.pkg pliman} is processing the image. Please wait.",
          msg_done = "Image successfully analyzed!"
        )
        on.exit(cli::cli_progress_done(), add = TRUE)
      }
    }

    if (isFALSE(segment_objects)) {
      bin_precomputed <- matrix(TRUE, nrow = d_img[1], ncol = d_img[2])
      watershed <- FALSE
    } else if (isTRUE(reference)) {
      if (is.null(reference_area)) {
        cli::cli_abort("A known {.strong area} must be declared when a reference object is used.")
      }
      if (isFALSE(reference_larger) && isFALSE(reference_smaller)) {
        two_stage_ref <- TRUE
        invert1 <- if (length(invert) > 1) invert[1] else isTRUE(invert)
        invert2 <- if (length(invert) > 1) invert[2] else isTRUE(invert)

        if (!is.null(background) && !is.null(foreground) && !is.null(reference_img)) {
          if (is.character(foreground)) foreground <- image_import(foreground)
          if (is.character(background)) background <- image_import(background)
          if (is.character(reference_img)) reference_img <- image_import(reference_img)

          img_num  <- image_data(img, type = "numeric")
          fore_num <- image_data(foreground, type = "numeric")
          ref_num  <- image_data(reference_img, type = "numeric")
          back_num <- image_data(background, type = "numeric")

          fore <- data.frame(CODE = "foreground", R = c(fore_num[,,1]), G = c(fore_num[,,2]), B = c(fore_num[,,3]))
          ref  <- data.frame(CODE = "reference",  R = c(ref_num[,,1]),  G = c(ref_num[,,2]),  B = c(ref_num[,,3]))
          back <- data.frame(CODE = "background", R = c(back_num[,,1]), G = c(back_num[,,2]), B = c(back_num[,,3]))

          n_sample <- min(nrows, nrow(fore), nrow(ref), nrow(back))
          back_fore <- transform(rbind(fore[sample(1:nrow(fore)), ][1:n_sample, ],
                                       ref[sample(1:nrow(ref)), ][1:n_sample, ],
                                       back[sample(1:nrow(back)), ][1:n_sample, ]),
                                 Y = ifelse(CODE == "background", 0, 1))
          formula_bf <- as.formula("Y ~ R + G + B")
          modelo_bf <- suppressWarnings(glm(formula_bf, family = binomial("logit"), data = back_fore))
          img_bf <- as_image(predict_binary_glm(modelo_bf, img))
          for (op in filter_order) {
            if (op == "erode" && is.numeric(erode) && erode > 0) img_bf <- image_erode(img_bf, size = erode, verbose = FALSE)
            else if (op == "dilate" && is.numeric(dilate) && dilate > 0) img_bf <- image_dilate(img_bf, size = dilate, verbose = FALSE)
            else if (op == "opening" && is.numeric(opening) && opening > 0) img_bf <- image_opening(img_bf, size = opening, verbose = FALSE)
            else if (op == "closing" && is.numeric(closing) && closing > 0) img_bf <- image_closing(img_bf, size = closing, verbose = FALSE)
            else if (op == "filter" && !isFALSE(filter) && filter > 1) img_bf <- image_filter(img_bf, size = filter, verbose = FALSE)
            else if (op == "fill_hull" && isTRUE(fill_hull)) img_bf <- image_fill_hull(img_bf, verbose = FALSE)
          }

          fore_ref <- transform(rbind(fore[sample(1:nrow(fore)), ][1:n_sample, ],
                                      ref[sample(1:nrow(ref)), ][1:n_sample, ],
                                      back[sample(1:nrow(back)), ][1:n_sample, ]),
                                Y = ifelse(CODE == "reference", 0, 1))
          modelo_fr <- suppressWarnings(glm(formula_bf, family = binomial("logit"), data = fore_ref))
          img4 <- as_image(predict_binary_glm(modelo_fr, img))
          for (op in filter_order) {
            if (op == "erode" && is.numeric(erode) && erode > 0) img4 <- image_erode(img4, size = erode, verbose = FALSE)
            else if (op == "dilate" && is.numeric(dilate) && dilate > 0) img4 <- image_dilate(img4, size = dilate, verbose = FALSE)
            else if (op == "opening" && is.numeric(opening) && opening > 0) img4 <- image_opening(img4, size = opening, verbose = FALSE)
            else if (op == "closing" && is.numeric(closing) && closing > 0) img4 <- image_closing(img4, size = closing, verbose = FALSE)
            else if (op == "filter" && !isFALSE(filter) && filter > 1) img4 <- image_filter(img4, size = filter, verbose = FALSE)
            else if (op == "fill_hull" && isTRUE(fill_hull)) img4 <- image_fill_hull(img4, verbose = FALSE)
          }
        } else {
          img_bf <- help_binary(img,
                                threshold = threshold,
                                index = back_fore_index,
                                erode = erode,
                                dilate = dilate,
                                opening = opening,
                                closing = closing,
                                filter = filter,
                                r = r, g = g, b = b, re = re, nir = nir,
                                k = k, windowsize = windowsize,
                                invert = invert1,
                                fill_hull = fill_hull,
                                filter_order = filter_order)
          img3 <- img
          img3[,,1][which(img_bf != 1)] <- 2
          img3[,,2][which(img_bf != 1)] <- 2
          img3[,,3][which(img_bf != 1)] <- 2
          img4 <- help_binary(img3,
                              threshold = threshold,
                              index = fore_ref_index,
                              r = r, g = g, b = b, re = re, nir = nir,
                              erode = erode,
                              dilate = dilate,
                              opening = opening,
                              closing = closing,
                              filter = filter,
                              k = k, windowsize = windowsize,
                              invert = invert2,
                              filter_order = filter_order)
        }

        mask <- img_bf
        pix_ref <- which(img4 != 1)
        npix_ref <- length(pix_ref)
        r_val <- if (is.raw(img)) 255 else 1
        img[,,1][pix_ref] <- r_val
        img[,,2][pix_ref] <- 0
        img[,,3][pix_ref] <- 0
        mask[pix_ref] <- 0
        if (is.numeric(filter) && filter > 1) {
          mask <- image_filter(mask, size = filter)
        }
        bin_precomputed <- (mask == 1)
      }
    } else {
      if (!is.null(foreground) && !is.null(background)) {
        if (is.character(foreground)) foreground <- image_import(foreground)
        if (is.character(background)) background <- image_import(background)
        fore_num <- image_data(foreground, type = "numeric")
        back_num <- image_data(background, type = "numeric")
        df_fore <- data.frame(CODE = "foreground", R = c(fore_num[,,1]), G = c(fore_num[,,2]), B = c(fore_num[,,3]))
        df_back <- data.frame(CODE = "background", R = c(back_num[,,1]), G = c(back_num[,,2]), B = c(back_num[,,3]))
        n_sample <- min(nrows, nrow(df_fore), nrow(df_back))
        back_fore <- transform(rbind(df_fore[sample(1:nrow(df_fore)), ][1:n_sample, ],
                                     df_back[sample(1:nrow(df_back)), ][1:n_sample, ]),
                               Y = ifelse(CODE == "background", 0, 1))
        formula_glm <- as.formula(paste("Y ~ ", back_fore_index))
        modelo1 <- suppressWarnings(glm(formula_glm, family = binomial("logit"), data = back_fore))
        img_bf <- as_image(predict_binary_glm(modelo1, img))
        for (op in filter_order) {
          if (op == "erode" && is.numeric(erode) && erode > 0) img_bf <- image_erode(img_bf, size = erode, verbose = FALSE)
          else if (op == "dilate" && is.numeric(dilate) && dilate > 0) img_bf <- image_dilate(img_bf, size = dilate, verbose = FALSE)
          else if (op == "opening" && is.numeric(opening) && opening > 0) img_bf <- image_opening(img_bf, size = opening, verbose = FALSE)
          else if (op == "closing" && is.numeric(closing) && closing > 0) img_bf <- image_closing(img_bf, size = closing, verbose = FALSE)
          else if (op == "filter" && !isFALSE(filter) && filter > 1) img_bf <- image_filter(img_bf, size = filter, verbose = FALSE)
          else if (op == "fill_hull" && isTRUE(fill_hull)) img_bf <- image_fill_hull(img_bf, verbose = FALSE)
        }
        bin_precomputed <- (img_bf == 1)
      }
    }

    img_data_raw <- im_dat
    thresh_method <- if (is.character(threshold)) threshold[[1]] else "numeric"
    thresh_num <- if (is.numeric(threshold)) threshold[[1]] else 0.5
    win_sz <- if (is.null(windowsize)) 0L else as.integer(windowsize)
    smooth_val <- if (is.numeric(smooth)) as.integer(smooth) else 0L

    # Execute fast C++ pipeline
    cpp_res <- analyze_objects_cpp(
      img_sexp = img_data_raw,
      bin_sexp = if (!is.null(bin_precomputed)) bin_precomputed else NULL,
      index_str = as.character(index),
      r = as.integer(r), g = as.integer(g), b = as.integer(b),
      re = as.integer(re), nir = as.integer(nir), swir = as.integer(swir),
      threshold_method = thresh_method,
      threshold_val = thresh_num,
      k_adj = as.numeric(k),
      windowsize = win_sz,
      invert = isTRUE(invert),
      erode_sz = if (is.numeric(erode)) as.integer(erode) else 0L,
      dilate_sz = if (is.numeric(dilate)) as.integer(dilate) else 0L,
      opening_sz = if (is.numeric(opening)) as.integer(opening) else 0L,
      closing_sz = if (is.numeric(closing)) as.integer(closing) else 0L,
      filter_sz = if (is.numeric(filter)) as.integer(filter) else 0L,
      fill_hull = isTRUE(fill_hull),
      filter_order = filter_order,
      return_exact = isTRUE(return_exact),
      watershed = isTRUE(watershed),
      tolerance = tol_val,
      ext = ext_val,
      haralick = isTRUE(haralick),
      har_nbins = as.integer(har_nbins),
      har_band = if (is.numeric(har_band)) as.integer(har_band) else 1L,
      smooth = smooth_val
    )

    nmask <- cpp_res[["labels"]]
    ocont <- cpp_res[["contours"]]
    shape <- cpp_res[["shape"]]

    valid <- which(!is.na(shape$x))
    if (length(valid) < nrow(shape)) {
      shape <- shape[valid, , drop = FALSE]
      ocont <- ocont[valid]
    }
    names(ocont) <- shape$id

    if (area_mode == "pixel") {
      pix_areas <- get_area_mask(nmask)
      shape$area <- pix_areas[shape$id]
      shape$coverage <- shape$area / (nrow(nmask) * ncol(nmask))
      shape$form_factor <- 4 * pi * shape$area / (shape$perimeter ^ 2)
      shape$rectangularity <- (shape$length * shape$width) / shape$area
      shape$solidity <- shape$area / shape$area_ch
      shape$circularity <- (shape$perimeter ^ 2) / shape$area
      shape$circularity_norm <- (shape$area * 4 * pi) / (shape$perimeter ^ 2)
    }

    if (isTRUE(haralick) && !is.null(cpp_res[["haralick"]]) && nrow(cpp_res[["haralick"]]) > 0) {
      hal <- as.data.frame(cpp_res[["haralick"]])
      shape <- cbind(shape, hal[valid, , drop = FALSE])
      colnames(shape) <- c(names_measures(), har_names())
    }

    ch <- if (!is.null(cpp_res[["chull"]])) {
      if (length(valid) < length(cpp_res[["chull"]])) cpp_res[["chull"]][valid] else cpp_res[["chull"]]
    } else {
      conv_hull(ocont)
    }
    if (!is.null(ch)) names(ch) <- shape$id

    # Reference Correction
    if (isTRUE(two_stage_ref)) {
      if (exists("npix_ref") && npix_ref > 0) {
        px_side <- sqrt(reference_area / npix_ref)
        shape$area <- shape$area * px_side ^ 2
        shape$area_ch <- shape$area_ch * px_side ^ 2
        shape[6:18] <- apply(shape[6:18], 2, function(x) x * px_side)
        ref_measures <- data.frame(area = npix_ref)
      }
    } else if (isTRUE(reference)) {
      r_val <- if (is.raw(img)) 255 else 1
      if (isTRUE(reference_larger)) {
        lineid <- which.max(shape$area)
        id_ref <- shape[lineid, "id"]
        ref_measures <- shape[lineid, , drop = FALSE]
        rownames(ref_measures) <- NULL
        pix_ref <- which(nmask == id_ref)
        img[,,1][pix_ref] <- r_val
        img[,,2][pix_ref] <- 0
        img[,,3][pix_ref] <- 0
        npix_ref <- shape[lineid, "area"]
        shape <- shape[-lineid, ]
        shape <- shape[shape$area > mean(shape$area) * lower_noise, ]
      } else if (isTRUE(reference_smaller)) {
        shape <- shape[shape$area > mean(shape$area) * lower_noise, ]
        lineid <- which.min(shape$area)
        id_ref <- shape[lineid, "id"]
        ref_measures <- shape[lineid, , drop = FALSE]
        rownames(ref_measures) <- NULL
        pix_ref <- which(nmask == id_ref)
        img[,,1][pix_ref] <- r_val
        img[,,2][pix_ref] <- 0
        img[,,3][pix_ref] <- 0
        npix_ref <- shape[lineid, "area"]
        shape <- shape[-lineid, ]
      }
      if (exists("npix_ref") && npix_ref > 0) {
        px_side <- sqrt(reference_area / npix_ref)
        shape$area <- shape$area * px_side ^ 2
        shape$area_ch <- shape$area_ch * px_side ^ 2
        shape[6:18] <- apply(shape[6:18], 2, function(x) x * px_side)
      }
    }

    # Size and Shape Filters
    if (!is.null(lower_size) && !is.null(topn_lower) || !is.null(upper_size) && !is.null(topn_upper)) {
      cli::cli_abort("Only one of {.arg lower_*} or {.arg topn_*} can be used.")
    }
    if (nrow(shape) > 0) {
      if (!is.null(lower_size)) {
        shape <- shape[which(shape$area > lower_size), , drop = FALSE]
      } else if (!is.null(lower_noise)) {
        shape <- shape[which(shape$area > mean(shape$area, na.rm = TRUE) * lower_noise), , drop = FALSE]
      }
      if (!is.null(upper_size) && nrow(shape) > 0) shape <- shape[which(shape$area < upper_size), , drop = FALSE]
      if (!is.null(upper_noise) && nrow(shape) > 0) shape <- shape[which(shape$area < mean(shape$area, na.rm = TRUE) * upper_noise), , drop = FALSE]
      if (!is.null(topn_lower) && nrow(shape) > 0) shape <- shape[order(shape$area), , drop = FALSE][1:min(nrow(shape), topn_lower), , drop = FALSE]
      if (!is.null(topn_upper) && nrow(shape) > 0) shape <- shape[order(shape$area, decreasing = TRUE), , drop = FALSE][1:min(nrow(shape), topn_upper), , drop = FALSE]
      if (!is.null(lower_eccent) && nrow(shape) > 0) shape <- shape[which(shape$eccentricity > lower_eccent), , drop = FALSE]
      if (!is.null(upper_eccent) && nrow(shape) > 0) shape <- shape[which(shape$eccentricity < upper_eccent), , drop = FALSE]
      if (!is.null(lower_circ) && nrow(shape) > 0) shape <- shape[which(shape$circularity > lower_circ), , drop = FALSE]
      if (!is.null(upper_circ) && nrow(shape) > 0) shape <- shape[which(shape$circularity < upper_circ), , drop = FALSE]
    }

    keep_idx <- match(shape$id, names(ocont))
    ocont <- ocont[keep_idx]
    if (!is.null(ch)) ch <- ch[keep_idx]
    if (nrow(shape) > 0) {
      filter_labels_cpp(nmask, shape$id)
    } else {
      nmask[] <- 0L
    }

    # Secondary Analyses
    if (isTRUE(efourier) && nrow(shape) > 0) {
      efr <- efourier(ocont, nharm = nharm)
      efer <- efourier_error(efr, plot = FALSE)$stats
      efpowwer <- efourier_power(efr, plot = FALSE)
      efpow <- efpowwer$cum_power
      min_harm <- efpowwer$min_harm
      efrn <- efourier_norm(efr)
      efr <- efourier_coefs(efr)
      names(efr)[1] <- "id"
      efrn <- efourier_coefs(efrn)
      names(efrn)[1] <- "id"
    } else {
      efr <- efrn <- efer <- efpow <- min_harm <- NULL
    }

    angles <- if (isTRUE(ab_angles) && nrow(shape) > 0) poly_apex_base_angle(ocont, ab_angles_percentiles) else NULL

    if (isTRUE(width_at) && nrow(shape) > 0) {
      widths <- do.call(rbind, lapply(ocont, function(x) {
        x |> poly_align(plot = FALSE) |> poly_width_at(width_at_percentiles)
      })) |> as.data.frame() |> rownames_to_column("id")
      names(widths) <- c("id", paste0("width", width_at_percentiles))
    } else {
      widths <- NULL
    }

    if (isTRUE(veins) && nrow(shape) > 0) {
      vein_result <- detect_veins_cpp(
        R_sexp = img[,,1], G_sexp = img[,,2], B_sexp = img[,,3],
        labels_sexp = as.matrix(nmask),
        sigma1 = sigma_veins, sigma2 = sigma_veins * 5,
        threshold = -1, channel = 0, erode_size = -1,
        rel_erode = veins_rel_erode, thinning = veins_thinning,
        return_map = FALSE
      )
      vein_props <- vein_result$proportion
      valid_labs <- which(!is.na(vein_props) & seq_along(vein_props) > 0)
      prop_veins <- data.frame(id = valid_labs, prop_veins = vein_props[valid_labs])
      prop_veins <- prop_veins[prop_veins$id %in% shape$id, ]
    } else {
      prop_veins <- NULL
    }

    pcv_res <- if (isTRUE(pcv) && nrow(shape) > 0) poly_pcv(ocont, niter = pcv_niter) else NULL

    # Object Indexing
    if (!is.null(object_index) && nrow(shape) > 0) {
      object_index_used <- object_index[1]
      ind_df <- get_cached_indexes_df()
      ind_formula <- ifelse(object_index %in% ind_df$Index, ind_df[match(object_index, ind_df$Index), 2], object_index)
      parsed <- lapply(ind_formula, function(f) parse(text = f)[[1]])
      valid_ids <- as.integer(shape$id)

      # Fast path: fórmulas apenas em R, G, B são avaliadas em C++ somente nos
      # pixels rotulados (sem materializar a imagem inteira em R nem HSB).
      means_mat <- NULL
      if (!isTRUE(pixel_level_index) && all(vapply(parsed, is_rgb_only_formula, logical(1)))) {
        means_mat <- object_index_means_cpp(
          image_data(img), nmask, vapply(parsed, rgb_formula_to_infix, character(1)), valid_ids,
          vapply(parsed, is_bare_band_formula, logical(1))
        )
      }

      if (is.null(means_mat)) {
        R_ch <- img[,,1]; G_ch <- img[,,2]; B_ch <- img[,,3]
        eval_env <- list(R = R_ch, G = G_ch, B = B_ch)
        # HSB só é calculado quando alguma fórmula o utiliza
        if (any(c("h", "s", "b", "H", "S") %in% unlist(lapply(parsed, all.vars)))) {
          hsb_arrays <- rgb_to_hsb_cpp(R_ch, G_ch, B_ch)
          eval_env <- c(eval_env, list(
            h = hsb_arrays$H, s = hsb_arrays$S, b = hsb_arrays$B,
            H = hsb_arrays$H, S = hsb_arrays$S
          ))
        }
        idx_mat <- do.call(cbind, lapply(parsed, function(expr) {
          as.vector(eval(expr, envir = list2env(eval_env, parent = baseenv())))
        }))
        means_mat <- compute_index_means_cpp(idx_mat, as.vector(nmask), valid_ids)
      }
      colnames(means_mat) <- object_index
      indexes <- data.frame(id = valid_ids, means_mat, check.names = FALSE)
      if (isTRUE(pixel_level_index)) {
        obj_rgb <- object_rgb(img, nmask)
        obj_rgb <- subset(obj_rgb, id %in% shape$id)
        obj_rgb <- cbind(obj_rgb, rgb_to_hsb(obj_rgb[, 2:4]))
        pixel_idx <- idx_mat
        mask_flat <- as.vector(nmask)
        pixel_keep <- mask_flat %in% valid_ids
        obj_rgb <- cbind(obj_rgb, as.data.frame(pixel_idx[pixel_keep, , drop = FALSE], col.names = object_index))
      } else {
        obj_rgb <- NULL
      }
    } else {
      obj_rgb <- NULL
      indexes <- NULL
      object_index_used <- NULL
    }

    mask_out <- if (isTRUE(return_mask)) nmask else NULL

    n_obj  <- nrow(shape)
    a_mean <- if (n_obj > 0) round(mean(shape$area, na.rm = TRUE), 1) else 0
    a_min  <- if (n_obj > 0) round(min(shape$area, na.rm = TRUE), 1) else 0
    a_max  <- if (n_obj > 0) round(max(shape$area, na.rm = TRUE), 1) else 0
    a_sd   <- if (n_obj > 0) round(sd(shape$area, na.rm = TRUE), 1) else 0
    a_sum  <- if (n_obj > 0) round(sum(shape$area, na.rm = TRUE), 1) else 0
    cov_val <- if (n_obj > 0) sum(shape$coverage) else 0

    stats <- data.frame(
      stat = c("n", "min_area", "mean_area", "max_area", "sd_area", "sum_area", "coverage"),
      value = c(n_obj, a_min, a_mean, a_max, a_sd, a_sum, cov_val)
    )

    results <- list(
      results = shape, statistics = stats, object_rgb = obj_rgb,
      object_index = indexes, efourier = efr, efourier_norm = efrn,
      efourier_error = efer, efourier_power = efpow, efourier_minharm = min_harm,
      veins = prop_veins, angles = angles, width_at = widths, mask = mask_out,
      pcv = pcv_res, contours = ocont,
      parms = list(
        index = index,
        object_index = object_index_used,
        reference = isTRUE(reference),
        reference_area = reference_area,
        reference_larger = reference_larger,
        reference_smaller = reference_smaller,
        npix_ref = if (exists("npix_ref")) npix_ref else NULL,
        px_side = if (exists("px_side")) px_side else NULL,
        reference_measures = if (exists("ref_measures")) ref_measures else NULL
      )
    )
    class(results) <- "anal_obj"

    shape_markers <- if (!is.null(object_index) && nrow(shape) > 0) cbind(shape, indexes) else shape

    if (plot == TRUE || save_image == TRUE) {
      backg <- !is.null(col_background)
      if (is.null(col_background)) {
        col_bg <- col2rgb("white")
      } else if (is.character(col_background)) {
        col_bg <- col2rgb(col_background)
      } else {
        col_bg <- col_background
      }
      if (is.null(col_foreground)) {
        col_fg <- col2rgb("gray")
      } else if (is.character(col_foreground)) {
        col_fg <- col2rgb(col_foreground)
      } else {
        col_fg <- col_foreground
      }
      ID <- which(nmask != 0)
      ID2 <- which(nmask == 0)

      is_raw_img <- is.raw(image_data(img))
      if (is_raw_img) {
        col_bg_val <- as.raw(round(pmin(pmax(col_bg, 0), 255)))
        col_fg_val <- as.raw(round(pmin(pmax(col_fg, 0), 255)))
      } else {
        col_bg_val <- if (max(col_bg) > 1) col_bg / 255 else col_bg
        col_fg_val <- if (max(col_fg) > 1) col_fg / 255 else col_fg
      }

      if (show_original == TRUE && show_segmentation == FALSE) {
        im2 <- img[, , 1:3]
        if (backg) {
          im2[, , 1][ID2] <- col_bg_val[1]
          im2[, , 2][ID2] <- col_bg_val[2]
          im2[, , 3][ID2] <- col_bg_val[3]
        }
      } else if (show_original == TRUE && show_segmentation == TRUE) {
        im2 <- image_color_labels(nmask)
        if (is_raw_img && !is.raw(image_data(im2))) {
          im2 <- as_image(im2, storage = "raw")
        } else if (!is_raw_img && !is.double(image_data(im2))) {
          im2 <- as_image(im2, storage = "double")
        }
        if (backg) {
          im2[, , 1][ID2] <- col_bg_val[1]
          im2[, , 2][ID2] <- col_bg_val[2]
          im2[, , 3][ID2] <- col_bg_val[3]
        } else {
          im2[, , 1][ID2] <- img[, , 1][ID2]
          im2[, , 2][ID2] <- img[, , 2][ID2]
          im2[, , 3][ID2] <- img[, , 3][ID2]
        }
      } else {
        if (show_segmentation == TRUE) {
          im2 <- image_color_labels(nmask)
          if (is_raw_img && !is.raw(image_data(im2))) {
            im2 <- as_image(im2, storage = "raw")
          } else if (!is_raw_img && !is.double(image_data(im2))) {
            im2 <- as_image(im2, storage = "double")
          }
          im2[, , 1][ID2] <- col_bg_val[1]
          im2[, , 2][ID2] <- col_bg_val[2]
          im2[, , 3][ID2] <- col_bg_val[3]
        } else {
          im2 <- img[, , 1:3]
          im2[, , 1][ID] <- col_fg_val[1]
          im2[, , 2][ID] <- col_fg_val[2]
          im2[, , 3][ID] <- col_fg_val[3]
          im2[, , 1][ID2] <- col_bg_val[1]
          im2[, , 2][ID2] <- col_bg_val[2]
          im2[, , 3][ID2] <- col_bg_val[3]
        }
      }

      show_mark <- ifelse(isFALSE(marker), FALSE, TRUE)
      marker_val <- ifelse(is.null(marker), "id", marker)
      if (!isFALSE(show_mark) && marker_val != "point" && !marker_val %in% colnames(shape_markers)) {
        cli::cli_warn("Accepted {.arg marker} values are: {.val {paste(colnames(shape_markers), collapse = \", \")}}. Drawing object id instead.")
        marker_val <- "id"
      }
      marker_col_val <- ifelse(is.null(marker_col), "white", marker_col)
      marker_sz <- ifelse(is.null(marker_size), 0.75, marker_size)

      if (plot == TRUE) {
        plot(im2, max_pixels = max_pixels)
        if (nrow(shape) > 0) {
          if (isTRUE(show_contour)) plot_contour(ocont, col = contour_col, lwd = contour_size)
          if (show_bbox) plot_bbox(ocont, col = contour_col)
          if (show_mark && marker_val != "point") {
            text(shape_markers[, 2], shape_markers[, 3], round(shape_markers[, marker_val], 3), col = marker_col_val, cex = marker_sz)
          } else if (show_mark && marker_val == "point") {
            points(shape_markers[, 2], shape_markers[, 3], col = marker_col_val, pch = 16, cex = marker_sz)
          }
          if (isTRUE(show_chull)) plot_contour(ch |> poly_close(), col = "black")
          if (isTRUE(show_lw)) plot_lw(results)
        }
      }

      if (save_image == TRUE) {
        if (!dir.exists(diretorio_processada)) {
          dir.create(diretorio_processada, recursive = TRUE)
        }
        png_file <- file.path(diretorio_processada, paste0(prefix, name_ori, ".", extens_ori))
        img_d <- dim(image_data(im2))
        tot_pix <- img_d[1] * img_d[2]
        if (!is.null(max_pixels) && tot_pix > max_pixels) {
          scale_factor <- sqrt(max_pixels / tot_pix)
          png_w <- round(img_d[1] * scale_factor)
          png_h <- round(img_d[2] * scale_factor)
        } else {
          png_w <- img_d[1]
          png_h <- img_d[2]
        }
        png(png_file, width = png_w, height = png_h)
        dev_num <- dev.cur()
        on.exit(if (dev.cur() == dev_num) dev.off(), add = TRUE)

        plot(im2, max_pixels = max_pixels)
        if (nrow(shape) > 0) {
          if (isTRUE(show_contour)) plot_contour(ocont, col = contour_col, lwd = contour_size)
          if (show_bbox) plot_bbox(ocont, col = contour_col)
          if (show_mark && marker_val != "point") {
            text(shape_markers[, 2], shape_markers[, 3], round(shape_markers[, marker_val], 3), col = marker_col_val, cex = marker_sz)
          } else if (show_mark && marker_val == "point") {
            points(shape_markers[, 2], shape_markers[, 3], col = marker_col_val, pch = 16, cex = marker_sz)
          }
          if (isTRUE(show_lw)) plot_lw(results)
        }
        footer_txt <- sprintf("N: %d  |  Area (px\u00b2)  mean: %s  |  min: %s  |  max: %s", n_obj, a_mean, a_min, a_max)
        usr <- par("usr")
        text(usr[1] + diff(usr[1:2]) * 0.01, usr[3] + diff(usr[3:4]) * 0.01, footer_txt, adj = c(0, 0), cex = 1, col = "#555555", font = 1, xpd = NA)
        dev.off()
      }
    }

    invisible(results)
  }

  if (missing(pattern)) {
    if (isTRUE(verbose) && !(isTRUE(pick_palettes) && interactive())) {
      cli::cli_progress_step(
        msg = "{.pkg pliman} is processing the image. Please wait.",
        msg_done = "Image successfully analyzed!"
      )
      on.exit(cli::cli_progress_done(), add = TRUE)
    }
    help_count(
      img = img, foreground = foreground, background = background, pick_palettes = pick_palettes,
      resize = resize, trim = trim, fill_hull = fill_hull, threshold = threshold,
      erode = erode, dilate = dilate, opening = opening, closing = closing, filter = filter, filter_order = filter_order,
      tolerance = tolerance, extension = extension, object_size = object_size, sensitivity = sensitivity,
      randomize = randomize, nrows = nrows, plot = plot, show_original = show_original, show_chull = show_chull,
      show_contour = show_contour, show_bbox = show_bbox, contour_col = contour_col, contour_size = contour_size, show_lw = show_lw,
      show_background = show_background, show_segmentation = show_segmentation, marker = marker, marker_col = marker_col, marker_size = marker_size, save_image = save_image,
      prefix = prefix, dir_original = dir_original, dir_processed = dir_processed, verbose = verbose, col_background = col_background,
      col_foreground = col_foreground, lower_noise = lower_noise, upper_noise = upper_noise, lower_size = lower_size, upper_size = upper_size, topn_lower = topn_lower, topn_upper = topn_upper,
      lower_eccent = lower_eccent, upper_eccent = upper_eccent, lower_circ = lower_circ, upper_circ = upper_circ,
      ab_angles = ab_angles, ab_angles_percentiles = ab_angles_percentiles, width_at = width_at, width_at_percentiles = width_at_percentiles,
      return_mask = return_mask, pcv = pcv, pcv_niter = pcv_niter, object_index = object_index, max_pixels = max_pixels, return_exact = return_exact, area_mode = area_mode,
      watershed = watershed, reference = reference, reference_area = reference_area, reference_larger = reference_larger, reference_smaller = reference_smaller,
      reference_img = reference_img, back_fore_index = back_fore_index, fore_ref_index = fore_ref_index, segment_objects = segment_objects,
      veins = veins, sigma_veins = sigma_veins, veins_thinning = veins_thinning, veins_rel_erode = veins_rel_erode,
      haralick = haralick, har_nbins = har_nbins, har_scales = har_scales, har_band = har_band, smooth = smooth,
      index = index, r = r, g = g, b = b, re = re, nir = nir, swir = swir, invert = invert, k = k, windowsize = windowsize,
      pixel_level_index = pixel_level_index, efourier = efourier, nharm = nharm, viewer = viewer
    )
  } else {
    if (pattern %in% as.character(0:9)) {
      pattern <- "^[0-9].*$"
    }
    plants <- list.files(pattern = pattern, diretorio_original)
    extensions <- as.character(sapply(plants, file_extension))
    names_plant <- as.character(sapply(plants, file_name))
    imgpath <- file.path(getwd(), sub('./', '', diretorio_original)) |> trunc_path(max_chars = 50)

    if (length(grep(pattern, names_plant)) == 0) {
      cli::cli_abort("Pattern {.val {pattern}} not found in directory {.path {imgpath}}.")
    }

    allowed_ext <- c("png", "jpeg", "jpg", "tiff", "PNG", "JPEG", "JPG", "TIFF")

    if (!all(extensions %in% allowed_ext)) {
      cli::cli_abort("Allowed extensions are {.val {allowed_ext}}.")
    }

    old_opt <- options(cli.progress_bar_style = "bar")
    on.exit(options(old_opt), add = TRUE)

    args_list <- list(
      foreground = foreground, background = background, pick_palettes = pick_palettes,
      resize = resize, trim = trim, fill_hull = fill_hull, threshold = threshold,
      erode = erode, dilate = dilate, opening = opening, closing = closing, filter = filter, filter_order = filter_order,
      tolerance = tolerance, extension = extension, object_size = object_size, sensitivity = sensitivity,
      randomize = randomize, nrows = nrows, plot = plot, show_original = show_original, show_chull = show_chull,
      show_contour = show_contour, show_bbox = show_bbox, contour_col = contour_col, contour_size = contour_size, show_lw = show_lw,
      show_background = show_background, show_segmentation = show_segmentation, marker = marker, marker_col = marker_col, marker_size = marker_size, save_image = save_image,
      prefix = prefix, dir_original = dir_original, dir_processed = dir_processed, verbose = verbose, col_background = col_background,
      col_foreground = col_foreground, lower_noise = lower_noise, upper_noise = upper_noise, lower_size = lower_size, upper_size = upper_size, topn_lower = topn_lower, topn_upper = topn_upper,
      lower_eccent = lower_eccent, upper_eccent = upper_eccent, lower_circ = lower_circ, upper_circ = upper_circ,
      ab_angles = ab_angles, ab_angles_percentiles = ab_angles_percentiles, width_at = width_at, width_at_percentiles = width_at_percentiles,
      return_mask = return_mask, pcv = pcv, pcv_niter = pcv_niter, object_index = object_index, max_pixels = max_pixels, return_exact = return_exact, area_mode = area_mode,
      watershed = watershed, reference = reference, reference_area = reference_area, reference_larger = reference_larger, reference_smaller = reference_smaller,
      reference_img = reference_img, back_fore_index = back_fore_index, fore_ref_index = fore_ref_index, segment_objects = segment_objects,
      veins = veins, sigma_veins = sigma_veins, veins_thinning = veins_thinning, veins_rel_erode = veins_rel_erode,
      haralick = haralick, har_nbins = har_nbins, har_scales = har_scales, har_band = har_band, smooth = smooth,
      index = index, r = r, g = g, b = b, re = re, nir = nir, swir = swir, invert = invert, k = k, windowsize = windowsize,
      pixel_level_index = pixel_level_index, efourier = efourier, nharm = nharm, viewer = viewer
    )

    if (parallel == TRUE) {
      if (!requireNamespace("mirai", quietly = TRUE)) {
        cli::cli_abort("Package {.val mirai} is required for parallel processing. Please install it with {.code install.packages('mirai')}.")
      }
      nworkers <- if (is.null(workers)) {
        max(1L, floor(parallel::detectCores() * 0.6))
      } else {
        as.integer(workers)
      }
      eff_workers <- min(nworkers, length(names_plant))

      st <- tryCatch(mirai::status()$daemons, error = function(e) 0L)
      existing_daemons <- if (is.numeric(st)) st else 0L

      daemon_status <- tryCatch({
        if (existing_daemons == 0L || (!is.null(workers) && existing_daemons != eff_workers)) {
          # Protect workers from crashing if current directory has a broken .Rprofile
          empty_prof <- tempfile()
          file.create(empty_prof)
          old_prof <- Sys.getenv("R_PROFILE_USER", unset = NA)
          Sys.setenv(R_PROFILE_USER = empty_prof)

          mirai::daemons(eff_workers)

          if (is.na(old_prof)) Sys.unsetenv("R_PROFILE_USER") else Sys.setenv(R_PROFILE_USER = old_prof)
          unlink(empty_prof)

          if (existing_daemons == 0L) {
            on.exit(mirai::daemons(0), add = TRUE)
          }
          mirai::everywhere(
            {
              .libPaths(lp)
              library(pliman)
            },
            lp = .libPaths()
          )
        }
        TRUE
      }, error = function(e) {
        cli::cli_warn("Failed to initialize parallel daemons: {e$message}. Falling back to sequential execution.")
        FALSE
      })

      if (isTRUE(daemon_status)) {
        if (verbose) {
          cli::cli_rule(
            left = cli::col_blue("Parallel processing using {eff_workers} cores"),
            right = cli::col_blue("Started on {format(Sys.time(), format = '%Y-%m-%d | %H:%M:%OS0')}")
          )
        }

        # Chunking: group images into balanced batches to minimize IPC overhead
        n_imgs <- length(names_plant)
        n_chunks <- if (n_imgs <= eff_workers) {
          eff_workers
        } else {
          min(n_imgs, eff_workers * 3L)
        }
        chunk_size <- ceiling(n_imgs / n_chunks)
        chunk_factor <- rep(seq_len(n_chunks), each = chunk_size, length.out = n_imgs)
        chunks <- split(names_plant, chunk_factor)

        results_chunks <- mirai::mirai_map(
          .x = chunks,
          .f = function(chunk_imgs, fn, args) {
            lapply(chunk_imgs, function(im) {
              do.call(fn, c(list(img = im), args))
            })
          },
          .args = list(fn = help_count, args = args_list)
        )[.progress]

        # Check for chunk-level worker errors
        failed_chunks <- sapply(results_chunks, function(res) inherits(res, "errorValue") || !is.list(res))
        if (any(failed_chunks)) {
          err_msg <- paste(sapply(which(failed_chunks), function(idx) {
            if (inherits(results_chunks[[idx]], "errorValue")) as.character(results_chunks[[idx]]) else "Worker failed to return results"
          }), collapse = "; ")
          cli::cli_abort("Parallel processing failed: {err_msg}")
        }

        results <- do.call(c, results_chunks)

        failed_imgs <- sapply(results, function(res) inherits(res, "errorValue") || !is.list(res) || is.null(res[["statistics"]]))
        if (any(failed_imgs)) {
          err_msg <- paste(sapply(which(failed_imgs), function(idx) {
            if (inherits(results[[idx]], "errorValue")) as.character(results[[idx]]) else "Worker failed to return results"
          }), collapse = "; ")
          cli::cli_abort("Parallel processing failed for image(s) {.val {names_plant[failed_imgs]}}: {err_msg}")
        }
      } else {
        parallel <- FALSE
      }
    }

    if (parallel == FALSE) {
      if (verbose) {
        cli::cli_rule(
          left = cli::col_blue("Analyzing {length(names_plant)} images"),
          right = cli::col_blue("Started at {format(Sys.time(), '%H:%M:%S')}")
        )

        cli::cli_progress_bar(
          format = "{cli::pb_spin} {cli::pb_bar} {cli::pb_current}/{cli::pb_total} | ETA: {cli::pb_eta}",
          total = length(names_plant),
          clear = FALSE
        )
      }
      results <- vector("list", length(names_plant))
      for (i in seq_along(names_plant)) {
        if (verbose) cli::cli_progress_update()
        results[[i]] <- do.call(help_count, c(list(img = names_plant[i]), args_list))
      }
      if (verbose) {
        cli::cli_progress_done()
      }
    }

    ## bind the results
    names(results) <- names_plant
    stats <-
      do.call(rbind,
              lapply(seq_along(results), function(i){
                st <- results[[i]][["statistics"]]
                st$img <- names(results[i])
                st[, c(3, 1, 2)]
              })
      )

    if (!is.null(object_index)) {
      obj_rgb_list <- lapply(seq_along(results), function(i) {
        df <- results[[i]][["object_rgb"]]
        if (!is.null(df) && nrow(df) > 0) {
          df$img <- names(results[i])
          df[, c(ncol(df), 1:(ncol(df) - 1))]
        } else NULL
      })
      obj_rgb <- if (any(!sapply(obj_rgb_list, is.null))) do.call(rbind, obj_rgb_list) else NULL

      obj_idx_list <- lapply(seq_along(results), function(i) {
        df <- results[[i]][["object_index"]]
        if (!is.null(df) && nrow(df) > 0) {
          df$img <- names(results[i])
          df[, c(ncol(df), 1:(ncol(df) - 1))]
        } else NULL
      })
      object_index <- if (any(!sapply(obj_idx_list, is.null))) do.call(rbind, obj_idx_list) else NULL
    } else {
      obj_rgb <- NULL
      object_index <- NULL
    }

    if (!isFALSE(efourier)) {
      bind_ef <- function(key, col2_name = "id") {
        lst <- lapply(seq_along(results), function(i) {
          df <- results[[i]][[key]]
          if (!is.null(df) && nrow(df) > 0) {
            df$img <- names(results[i])
            df <- df[, c(ncol(df), 1:(ncol(df) - 1))]
            if (!is.null(col2_name) && ncol(df) >= 2) names(df)[2] <- col2_name
            df
          } else NULL
        })
        if (any(!sapply(lst, is.null))) do.call(rbind, lst) else NULL
      }
      efourier <- bind_ef("efourier")
      efourier_norm <- bind_ef("efourier_norm")
      efourier_error <- bind_ef("efourier_error")
      efourier_power <- bind_ef("efourier_power")
      efourier_minharm <- bind_ef("efourier_minharm")
    } else {
      efourier <- efourier_norm <- efourier_error <- efourier_power <- efourier_minharm <- NULL
    }

    if (isTRUE(veins)) {
      veins_list <- lapply(seq_along(results), function(i) {
        df <- results[[i]][["veins"]]
        if (!is.null(df) && nrow(df) > 0) {
          df$img <- names(results[i])
          df[, c(ncol(df), 1:(ncol(df) - 1))]
        } else NULL
      })
      veins <- if (any(!sapply(veins_list, is.null))) do.call(rbind, veins_list) else NULL
    } else {
      veins <- NULL
    }

    if (isTRUE(ab_angles)) {
      angles_list <- lapply(seq_along(results), function(i) {
        df <- results[[i]][["angles"]]
        if (!is.null(df) && nrow(df) > 0) {
          df$img <- names(results[i])
          df[, c(ncol(df), 1:(ncol(df) - 1))]
        } else NULL
      })
      angles <- if (any(!sapply(angles_list, is.null))) do.call(rbind, angles_list) else NULL
    } else {
      angles <- NULL
    }

    if (isTRUE(width_at)) {
      width_list <- lapply(seq_along(results), function(i) {
        df <- results[[i]][["width_at"]]
        if (!is.null(df) && nrow(df) > 0) {
          df$img <- names(results[i])
          df[, c(ncol(df), 1:(ncol(df) - 1))]
        } else NULL
      })
      width_at <- if (any(!sapply(width_list, is.null))) do.call(rbind, width_list) else NULL
    } else {
      width_at <- NULL
    }

    if (isTRUE(pcv)) {
      pcv_list <- lapply(seq_along(results), function(i) {
        df <- results[[i]][["pcv"]]
        if (!is.null(df) && length(df) > 0) {
          data.frame(img = names(results[i]), pcv = df)
        } else NULL
      })
      pcv <- if (any(!sapply(pcv_list, is.null))) do.call(rbind, pcv_list) else NULL
    } else {
      pcv <- NULL
    }

    res_list <- lapply(seq_along(results), function(i) {
      df <- results[[i]][["results"]]
      if (nrow(df) > 0) {
        df$img <- names(results[i])
      } else {
        df$img <- character(0)
      }
      df
    })
    results <- do.call(rbind, res_list)

    if ("img" %in% colnames(results) && nrow(results) > 0) {
      results <- results[, c("img", setdiff(colnames(results), "img"))]
    }
    nimages <- length(unique(stats$img))
    n_img <-
      results |>
      dplyr::group_by(img) |>
      dplyr::summarise(
        n = dplyr::n(),
        area_mean = mean(area, na.rm = TRUE),
        area_min = min(area, na.rm = TRUE),
        area_max = max(area, na.rm = TRUE),
        area_sum = sum(area, na.rm = TRUE),
        area_sd = sd(area, na.rm = TRUE)
      )

    if(verbose == TRUE){
      average_n <- mean(n_img$n)
      min_n <- min(n_img$n)
      max_n <- max(n_img$n)
      average_area <- mean(n_img$area_mean)
      min_area <- min(n_img$area_max)
      max_area <- max(n_img$area_min)

      glob_stat <- cli::ansi_columns(
        paste(
          c(
            "Total objects:",
            "Total area:",
            "Overall mean area:",
            "Overall SD:",
            "Min area:",
            "Max area:"
          ),
          c(
            sum(n_img$n),
            round(sum(n_img$area_sum, na.rm = TRUE), 2),
            round(mean(results$area, na.rm = TRUE), 2),
            round(sd(results$area, na.rm = TRUE), 2),
            round(min(results$area, na.rm = TRUE), 2),
            round(max(results$area, na.rm = TRUE), 2)
          )
        ),
        width = 60,
        fill = "rows",
        align = "left",
        sep = "",
        max_cols = 2
      )
      cli::boxx(glob_stat, header = "Global statistics ") |> cat(sep = "\n")

      cross_imgstat <-
        cli::ansi_columns(
          paste(
            c(
              "Avg objects:",
              "Avg sum area:",
              "Min objects:",
              "Max objects:",
              "Avg area:",
              "Avg SD area:",
              "Min mean area:",
              "Max mean area:"
            ),
            c(
              round(mean(n_img$n), 2),
              round(mean(n_img$area_sum, na.rm = TRUE), 2),
              min(n_img$n),
              max(n_img$n),
              round(mean(n_img$area_mean, na.rm = TRUE), 2),
              round(mean(n_img$area_sd, na.rm = TRUE), 2),
              round(min(n_img$area_mean, na.rm = TRUE), 2),
              round(max(n_img$area_mean, na.rm = TRUE), 2)
            )
          ),
          width = 60,
          fill = "rows",
          align = "left",
          sep = "",
          max_cols = 2
        )

      cli::boxx(cross_imgstat,
                header = "Across-image statistics (per-image averages)",
                footer = paste0("Based on ", nimages, " images")) |>
        cat(sep = "\n")

      cli::cli_progress_done()

      time_str <- format_time(t0)
      cli::cli_rule(
        left = cli::col_green(paste0("\u2714 Processing successfully finished in ", time_str)),
        right = cli::col_blue(format(Sys.time(), format = "%Y-%m-%d | %H:%M:%S"))
      )
    }

    invisible(
      structure(
        list(statistics = n_img,
             count = stats[stats$stat == "n", c(1, 3)],
             results = results,
             obj_rgb = obj_rgb,
             object_index = object_index,
             efourier = efourier,
             efourier_norm = efourier_norm,
             efourier_error = efourier_error,
             efourier_minharm = efourier_minharm,
             veins = veins,
             angles = angles,
             width_at = width_at,
             pcv = pcv),
        class = "anal_obj_ls"
      )
    )
  }
}

#' @rdname analyze_objects
#' @export
#' @aliases analyze_objects2
analyze_objects2 <- analyze_objects

#' @name analyze_objects
#' @param x An object of class `anal_obj`.
#' @param which Which to plot. Either 'measure' (object measures) or 'index'
#'   (object index). Defaults to `"measure"`.
#' @param measure The measure to plot. Defaults to `"area"`.
#' @param type The type of plot. Either `"hist"` or `"density"`. Partial matches
#'   are recognized.
#' @method plot anal_obj
#' @export
#'
#' @examplesIf interactive()
#' library(pliman)
#'
#' img <- image_pliman("soy_green.jpg")
#' rgb <- analyze_objects(img,
#'                        marker = "id",
#'                        object_index = "B",
#'                        pixel_level_index = TRUE)
#' # density of area
#' plot(rgb)
#'
#' # histogram of perimeter
#' plot(rgb, measure = "perimeter", type = "histogram")
#'
#' # density of the blue (B) index
#' plot(rgb, which = "index")
plot.anal_obj <- function(x,
                          which = "measure",
                          measure = "area",
                          type = c("density", "histogram"),
                          ...){
  if(!which %in% c("measure", "index")){
    cli::cli_abort("{.arg which} must be one of {.val measure} or {.val index}.")
  }
  if(which == "measure"){
    nam <- colnames(x$results)
    if(!measure %in% nam){
      cli::cli_abort(c(
        "x" = "Measure {.val {measure}} not available in {.arg x}.",
        "i" = "Try one of {.val {paste(nam, collapse = \", \")}}."
      ))
    }
    temp <- x$results[[measure]]
    types <- c("density", "histogram")
    matches <- grepl(type[1], types)
    type <- types[matches]
    if(type == "histogram"){
      hist(temp,  xlab = paste(measure), main = NA, col = "cyan")
    } else{
      density_data <- density(temp)
      plot(density_data, col = "red", main = NA, lwd = 2, xlab = paste(measure), ylab = "Density")
      points(x = temp, y = rep(0, length(temp)), col = "red")
    }
  } else{
    rgb <- x$object_rgb
    if(is.null(rgb)){
      cli::cli_abort(c(
        "x" = "RGB values not found. Use {.arg object_index} in {.fn analyze_objects}().",
        "i" = "Have you accidentally missed the {.arg pixel_level_index} = TRUE argument?"
      ))
    }
    plot(density(rgb$R),
         main = NA,
         col = "red",
         lwd = 2,
         xlim = c(min(rgb$R, rgb$G, rgb$B), max(rgb$R, rgb$G, rgb$B)),
         ylim = c(0, max(density(rgb$R)$y, density(rgb$G)$y, density(rgb$B)$y)),
         xlab = "Pixel value",
         ylab = "Density")

    lines(density(rgb$G), col = "green", lwd = 2)
    lines(density(rgb$B), col = "blue", lwd = 2)
    legend("topright", legend = c("R", "G", "B"), col = c("red", "green", "blue"), lty = 1,
           lwd = 2)
  }
}

#' @name analyze_objects
#' @export
plot.anal_obj_ls <- function(x,
                             which = "measure",
                             measure = "area",
                             type = c("density", "histogram"),
                             ...){
  if(!which %in% c("measure", "index")){
    cli::cli_abort("{.arg which} must be one of {.val measure} or {.val index}.")
  }
  if(which == "measure"){
    nam <- colnames(x$results)
    if (!measure %in% nam) {
      cli::cli_abort(c(
        "x" = "Measure {.val {measure}} not available in {.arg x}.",
        "i" = "Try one of {.val {paste(nam, collapse = \", \")}}."
      ))
    }

    temp <- x$results[[measure]]
    types <- c("density", "histogram")
    matches <- grepl(type[1], types)
    type <- types[matches]
    if(type == "histogram"){
      hist(temp,  xlab = paste(measure), main = NA, col = "cyan")
    } else{
      density_data <- density(temp)
      plot(density_data, col = "red", main = NA, lwd = 2, xlab = paste(measure), ylab = "Density")
      points(x = temp, y = rep(0, length(temp)), col = "red")
    }
  } else{
    rgb <- x$object_rgb
    if (is.null(rgb)) {
      cli::cli_abort(c(
        "x" = "RGB values not found. Use {.arg object_index} in {.fn analyze_objects}().",
        "i" = "Have you accidentally missed the {.arg pixel_level_index} = TRUE argument?"
      ))
    }

    plot(density(rgb$R),
         main = NA,
         col = "red",
         lwd = 2,
         xlim = c(min(rgb$R, rgb$G, rgb$B), max(rgb$R, rgb$G, rgb$B)),
         ylim = c(0, max(density(rgb$R)$y, density(rgb$G)$y, density(rgb$B)$y)),
         xlab = "Pixel value",
         ylab = "Density")

    lines(density(rgb$G), col = "green", lwd = 2)
    lines(density(rgb$B), col = "blue", lwd = 2)
    legend("topright", legend = c("R", "G", "B"), col = c("red", "green", "blue"), lty = 1,
           lwd = 2)
  }
}

#' @export
#' @name analyze_objects
analyze_objects_iter <- function(pattern,
                                 known_area,
                                 verbose = TRUE,
                                 ...){
  if (interactive()) {
    imgs <- list.files(pattern = pattern)
    measures <- list()
    for (i in 1:length(imgs)) {
      tmp <-
        analyze_objects(img = file_name(imgs[[i]]),
                        marker = "id",
                        ...)
      object <- as.numeric(readline("Known object: "))
      tmp <- get_measures(tmp,
                          id = object,
                          measure = area ~ known_area,
                          verbose = verbose)
      tmp$img <- file_name(imgs[[i]])
      tmp <- tmp[, c(ncol(tmp), 1:ncol(tmp) - 1)]
      measures[[i]] <- tmp
    }
    do.call(rbind, lapply(measures, function(x){x}))
  }
}

# Helpers do fast path de `object_index` em analyze_objects()
# TRUE quando a expressão usa apenas R, G, B, constantes e operadores/funções
# suportados pelo avaliador RPN em C++ (object_index_means_cpp()).
is_rgb_only_formula <- function(expr) {
  allowed <- c("R", "G", "B", "+", "-", "*", "/", "^", "(",
               "abs", "sqrt", "exp", "log", "sin", "cos", "tan")
  ok_names <- all(all.names(expr) %in% allowed)
  if (!ok_names) return(FALSE)
  # funções devem ter exatamente um argumento (ex.: log(x, base) não é suportado)
  check_calls <- function(e) {
    if (is.call(e)) {
      fn <- as.character(e[[1]])
      if (fn %in% c("abs", "sqrt", "exp", "log", "sin", "cos", "tan", "(") && length(e) != 2) return(FALSE)
      for (a in as.list(e)[-1]) if (!check_calls(a)) return(FALSE)
    } else if (!is.name(e) && !(is.numeric(e) && is.double(e) && length(e) == 1 && is.finite(e))) {
      return(FALSE)
    }
    TRUE
  }
  check_calls(expr)
}

# TRUE quando a expressão é apenas uma banda (ex.: `R` ou `(G)`); nesse caso o
# caminho em R retorna a banda raw na escala 0-255, comportamento preservado.
is_bare_band_formula <- function(expr) {
  while (is.call(expr) && identical(expr[[1]], as.name("("))) expr <- expr[[2]]
  is.name(expr) && as.character(expr) %in% c("R", "G", "B")
}

# Reescreve a expressão (já interpretada pelo parser do R) em notação infixa
# totalmente parentizada, para que o parser RPN em C++ não dependa de regras de
# precedência/associatividade (ex.: `-G^2` é `-(G^2)` no R).
rgb_formula_to_infix <- function(expr) {
  if (is.name(expr)) return(as.character(expr))
  if (is.numeric(expr)) return(sprintf("%.17g", expr))
  fn <- as.character(expr[[1]])
  if (fn == "(") return(rgb_formula_to_infix(expr[[2]]))
  if (length(expr) == 2) {
    inner <- rgb_formula_to_infix(expr[[2]])
    if (fn == "+") return(paste0("(", inner, ")"))
    if (fn == "-") return(paste0("(-(", inner, "))"))
    return(paste0(fn, "(", inner, ")"))
  }
  paste0("(", rgb_formula_to_infix(expr[[2]]), fn, rgb_formula_to_infix(expr[[3]]), ")")
}
