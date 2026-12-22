make_grid <- function(points,
                      nrow,
                      ncol = NULL,
                      method = "radial",
                      buffer_col = 0,
                      buffer_row = 0,
                      plot_width = NULL,
                      plot_height = NULL,
                      n_spline = 2000,
                      density = 20,
                      curved = TRUE,
                      engine = c("cpp", "cpp_old")) {
  engine <- match.arg(engine)
  coords <- sf::st_coordinates(points)[, 1:2]
  if(all(coords[1,] == coords[base::nrow(coords),])){
    coords <- coords[1:(base::nrow(coords)-1), , drop=FALSE]
  }

  n_pts <- base::nrow(coords)
  if (method == "landmark" && n_pts %% 2 != 0) {
    cli::cli_abort(c(
      "For the {.val landmark} method, an even number of control points is required.",
      "x" = "You provided {.val {n_pts}} points.",
      "i" = "Points must form matched pairs (Rail 1 and Rail 2)."
    ))
  }

  mid_idx <- ceiling(n_pts / 2)

  rail1_raw <- coords[1:mid_idx, , drop = FALSE]
  rail2_raw <- coords[(mid_idx + 1):n_pts, , drop = FALSE]
  p1_start <- rail1_raw[1, ]
  p1_end   <- rail1_raw[base::nrow(rail1_raw), ]
  p2_start <- rail2_raw[1, ]
  p2_end   <- rail2_raw[base::nrow(rail2_raw), ]

  dist_direct <- sum((p1_start - p2_start)^2) + sum((p1_end - p2_end)^2)
  dist_cross  <- sum((p1_start - p2_end)^2) + sum((p1_end - p2_start)^2)

  if (dist_cross < dist_direct) {
    # Reverse rail 2
    rail2_raw <- rail2_raw[base::nrow(rail2_raw):1, , drop = FALSE]
  }

  # 3. Generate Dense Splines
  smooth_rail_coords <- function(mtx_coords, n_out) {
    if(base::nrow(mtx_coords) < 2) return(mtx_coords)
    t <- 1:base::nrow(mtx_coords)
    t_new <- seq(1, base::nrow(mtx_coords), length.out = n_out)
    cbind(
      x = stats::spline(t, mtx_coords[,1], xout = t_new)$y,
      y = stats::spline(t, mtx_coords[,2], xout = t_new)$y
    )
  }
  c_rail1 <- smooth_rail_coords(rail1_raw, n_spline)
  c_rail2 <- smooth_rail_coords(rail2_raw, n_spline)

  fn_structure <- if (engine == "cpp") make_grid_structure else make_grid_structure_old
  fn_curved    <- if (engine == "cpp") make_grid_curved else make_grid_curved_old
  fn_landmarks <- if (engine == "cpp") make_grid_landmarks else make_grid_landmarks_old

  # 4. Method Dispatch (C++ Backend)
  raw_list <- list()
  if (method == "rectangular") {
    # Classic/Structural Method
    if(is.null(ncol)) {
      cli::cli_abort("The {.arg ncol} argument is required for the {.val rectangular} method.")
    }
    raw_list <- fn_structure(
      rail1 = c_rail1,
      rail2 = c_rail2,
      nrow = nrow,
      ncol = ncol,
      buffer_col = buffer_col,
      buffer_row = buffer_row,
      plot_width_opt = plot_width,
      plot_height_opt = plot_height
    )

  } else if (method == "radial") {
    # Orthogonal/Tangential Method with Fixed Ends
    if(is.null(ncol)) {
      cli::cli_abort("The {.arg ncol} argument is required for the {.val radial} method.")
    }
    if(is.null(ncol)) cli::cli_abort("{.arg ncol} required for {.val radial}.")
    raw_list <- fn_curved(rail1 = c_rail1,
                          rail2 = c_rail2,
                          nrow = nrow,
                          ncol = ncol,
                          density = density,
                          curved = curved)

  } else if (method == "landmark") {
    find_anchors <- function(raw, smooth) {
      indices <- vapply(1:base::nrow(raw), function(i) {
        pt <- raw[i,]
        dists <- (smooth[,1] - pt[1])^2 + (smooth[,2] - pt[2])^2
        as.integer(which.min(dists) - 1L)
      }, integer(1))
      indices[1] <- 0L
      indices[length(indices)] <- as.integer(base::nrow(smooth) - 1L)
      return(indices)
    }
    raw_list <- fn_landmarks(
      rail1 = c_rail1,
      rail2 = c_rail2,
      anchors1 = find_anchors(rail1_raw, c_rail1),
      anchors2 = find_anchors(rail2_raw, c_rail2),
      nrow = nrow,
      density = 30,
      curved = curved
    )
  }
  all_x <- c(c_rail1[,1], c_rail2[,1])
  all_y <- c(c_rail1[,2], c_rail2[,2])

  bbox <- structure(c(xmin = min(all_x), ymin = min(all_y),
                      xmax = max(all_x), ymax = max(all_y)),
                    class = "bbox",
                    crs = sf::st_crs(points))

  attr(raw_list, "class") <- c("sfc_POLYGON", "sfc")
  attr(raw_list, "precision") <- 0
  attr(raw_list, "bbox") <- bbox
  attr(raw_list, "crs") <- sf::st_crs(points)
  attr(raw_list, "n_empty") <- 0L

  return(sf::st_sf(geometry = raw_list))
}

#' Generate plot IDs with different layouts
#'
#' Based on a shapefile, number of columns and rows, generate plot IDs with
#' different layouts.
#'
#' @param shapefile An object computed with [shapefile_build()]
#' @param nrow The number of columns
#' @param ncol The number of rows
#' @param layout Character: one of
#'  * `'tblr'` for top/bottom left/right orientation
#'  * `'tbrl'` for top/bottom right/left orientation
#'  * `'btlr'` for bottom/top left/right orientation
#'  * `'btrl'` for bottom/top right/left orientation
#'  * `'lrtb'` for left/right top/bottom orientation
#'  * `'lrbt'` for left/right bottom/top orientation
#'  * `'rltb'` for right/left top/bottom orientation
#'  * `'rlbt'` for right/left bottom/top orientation
#' @param plot_prefix The plot_id prefix. Defaults to `'P'`.
#' @param serpentine Create a serpentine-based layout? Defaults to `FALSE`.
#' @return A list of plot IDs with specified layout and updated rows/columns.
#' @export
#'
plot_id <- function(shapefile = NULL,
                    nrow,
                    ncol,
                    layout = c("tblr", "tbrl", "btlr", "btrl", "lrtb", "lrbt", "rltb", "rlbt"),
                    plot_prefix = "P",
                    serpentine = FALSE) {
  layout <- layout[[1]]
  allowed <- c("tblr", "tbrl", "btlr", "btrl", "lrtb", "lrbt", "rltb", "rlbt")
  if (!layout %in% allowed) {
    cli::cli_abort(c("!" = "{.arg layout} invalid.", "v" = "Use: {.val {paste(allowed, collapse = ', ')}}"))
  }
  total_plots <- nrow * ncol
  if (!is.null(shapefile)) {
    if (base::nrow(shapefile) != total_plots) {
      cli::cli_abort("Expected {.val {total_plots}} rows, but input has {.val {base::nrow(shapefile)}}.")
    }
  }
  is_row_major <- grepl("^(lr|rl)", layout)
  invert_row <- grepl("^bt|bt$", layout)
  invert_col <- grepl("^rl|rl$", layout)
  ids_mat <- matrix(seq_len(total_plots),
                    nrow = nrow,
                    ncol = ncol,
                    byrow = is_row_major)
  if (serpentine) {
    if (is_row_major) {
      even_rows <- if (nrow >= 2) seq(2, nrow, by = 2) else integer(0)
      if (length(even_rows) > 0) {
        ids_mat[even_rows, ] <- ids_mat[even_rows, ncol:1]
      }
    } else {
      even_cols <- if (ncol >= 2) seq(2, ncol, by = 2) else integer(0)
      if (length(even_cols) > 0) {
        ids_mat[, even_cols] <- ids_mat[nrow:1, even_cols]
      }
    }
  }
  if (invert_row) {
    ids_mat <- ids_mat[nrow:1, , drop = FALSE]
  }
  if (invert_col) {
    ids_mat <- ids_mat[, ncol:1, drop = FALSE]
  }
  final_ids <- as.vector(ids_mat)
  n_digits <- floor(log10(total_plots)) + 1
  n_digits <- max(4, n_digits)
  fmt <- paste0(plot_prefix, "%0", n_digits, "d")
  plots_vec <- sprintf(fmt, final_ids)
  base_rows <- 1:nrow
  base_cols <- 1:ncol
  if (invert_row){
    base_rows <- rev(base_rows)
  }
  if (invert_col){
    base_cols <- rev(base_cols)
  }
  rows_vec <- rep(base_rows, times = ncol)
  cols_vec <- rep(base_cols, each = nrow)
  return(list(plots = plots_vec, rows = rows_vec, cols = cols_vec))
}

#' Build a shapefile from a mosaic raster
#'
#' This function takes a mosaic raster to create a shapefile containing polygons
#' for the specified regions. Users can drawn Areas of Interest (AOIs) that can
#' be either a polygon with `n` sides or a rectangular/curvilinear grid, defined
#' by `nrow`, and `ncol` arguments.
#'
#' @details
#' The function supports three generation methods:
#' * **Rectangular:** Uses standard interpolation, ideal for regular grids. Supports buffers and fixed plot sizes.
#' * **Radial:** Uses an orthogonal projection from a centerline, ideal for curvilinear grids (e.g., contour farming).
#' * **Landmark:** Uses the specific control points defined by the user as anchors for the plot boundaries.
#'
#' Since multiple blocks can be created, the length of arguments `grid`, `nrow`,
#' `ncol`, `buffer_edge`, `buffer_col`, and `buffer_row` can be either an scalar
#' (the same argument applied to all the drawn blocks), or a vector with the
#' same length as the number of drawn blocks. In the last, shapefiles in each
#' block can be created with different dimensions.
#'
#' **Curvilinear Grid Handling:** When defining an AOI using the **Polygon** or **Rectangle**
#' tools, the corners drawn by the user establish the **path and orientation**
#' of the grid. The function automatically checks the angle formed by these
#' drawn control points, creates the grid using user-defined `nrow` and `ncol`
#' and uses a rotation-adjusted `layout` to ensure the plot ID sequence follows
#' the intended serpentine or linear pattern along the long axis of the drawn
#' boundary.
#'
#' @param sf_to_polygon Convert sf geometry like POINTS and LINES to POLYGONS?
#'   Defaults to `FALSE`. Using `TRUE` allows using POINTS to extract values
#'   from a raster using `mosaic_extract()`.
#' @param mosaic A `SpatRaster` object, typically imported using
#'   [mosaic_input()].  If not provided, a latitude/longitude basemap will be
#'   generated in the "EPSG:4326" coordinate reference system.
#' @param method Character. The generation method: `"rectangular"` (default),
#'   `"radial"`, or `"landmark"`.
#' @param basemap An optional `mapview` object.
#' @param controlpoints An object created with [mosaic_view()] using the
#'   argument `edit = TRUE`, or an `sf` object (e.g. read with
#'   [shapefile_input()]). This must contain the points that defines the
#'   region of interest to be analyzed.
#' @param buffer Numeric. A buffer distance (in map units) to be applied uniformly
#'   to the final generated plots. If negative, the plots will be shrunk; if
#'   positive, the plots will be expanded. Default is `FALSE` (no buffer).
#' @param curved Logical. If \code{TRUE} (default), the function uses vertex
#'   densification logic to draw the longitudinal borders of the plots as smooth
#'   arcs, following the rail's curvature (recommended for radial and landmark
#'   grids). If \code{FALSE}, the plots are generated using only the four corners
#'   (simple/faceted polygons), which is faster but geometrically less accurate
#'   on curves.
#' @param density Integer. The number of intermediate points used to draw the
#'   curved edges of each polygon. This argument is ignored if \code{curved} is
#'   \code{FALSE} (as the border will be drawn with only 1 step). Typical values
#'   are 20 to 50 for visual smoothness.
#' @param engine Character string specifying the computation engine to use: `"cpp"` (default)
#'   or `"cpp_old"`.
#' @inheritParams mosaic_analyze
#' @inheritParams mosaic_index
#' @inheritParams mosaic_view
#' @inheritParams utils_shapefile
#' @inheritParams plot_id
#' @return A list with the built shapefile. Each element is an `sf` object with
#'   the coordinates of the drawn polygons.
#' @export
#' @examplesIf interactive()
#' library(pliman)
#' mosaic <- image_pliman("soy_ortho.tif")
#'
#' # Draw a regular polygon with 7 rows and 3 columns
#' shps <-
#'       shapefile_build(mosaic,
#'                       nrow = 7,
#'                       ncol = 3,
#'                       build_shapefile = FALSE)
#' mosaic_plot(mosaic)
#' shapefile_plot(shps[[1]], add = TRUE)
#'
#' # Here, you'll need to draw the four control points that defines the grid
#' # top left, top right, bottom right, bottom left
#' shps <-
#'       shapefile_build(mosaic,
#'                       nrow = 5,
#'                       ncol = 3)
#' mosaic_plot(mosaic)
#' shapefile_plot(shps[[1]], add = TRUE)
#'
shapefile_build <- function(mosaic,
                            basemap = NULL,
                            controlpoints = NULL,
                            r = 3,
                            g = 2,
                            b = 1,
                            crop_to_shape_ext = FALSE,
                            grid = TRUE,
                            method = c("rectangular", "radial", "landmark"),
                            engine = c("cpp", "cpp_old"),
                            nrow = 1,
                            ncol = 1,
                            curved = TRUE,
                            density = 30,
                            plot_width = NULL,
                            plot_height = NULL,
                            layout = "lrtb",
                            serpentine = TRUE,
                            build_shapefile = TRUE,
                            check_shapefile = FALSE,
                            sf_to_polygon = FALSE,
                            buffer = FALSE,
                            buffer_edge = 1,
                            buffer_col = 0,
                            buffer_row = 0,
                            as_sf = TRUE,
                            verbose = TRUE,
                            max_pixels = 1000000,
                            downsample = NULL,
                            quantiles =  c(0, 1)){

  method <- match.arg(method)
  engine <- match.arg(engine)

  nomosaic <- missing(mosaic)
  if(nomosaic){
    mosaic <- terra::rast(nrows=180, ncols=360, nlyrs=3, crs = "EPSG:4326")
  }
  if(terra::crs(mosaic) == ""){
    terra::crs(mosaic) <- terra::crs("EPSG:4326")
  }
  ress <- terra::res(mosaic)

  if(build_shapefile){
    check_mapview(c("mapview", "mapedit", "leaflet"))
    if(verbose){
      cli::cli_progress_step("Building the mosaic", msg_done = "Mosaic built")
    }

    # Basemap Logic
    if(is.null(basemap) & is.null(controlpoints)){
      basemap <- mosaic_view(mosaic, r=r, g=g, b=b, max_pixels=max_pixels,
                             downsample=downsample, quantiles=quantiles)
      if(nomosaic){
        basemap@map <- leaflet::setView(basemap@map, lng = -51, lat = -14, zoom = 4)
      }
    }

    # Control Points Logic
    if(is.null(controlpoints)){
      points <- mapedit::editMap(basemap, editor = "leafpm",
                                 editorOptions = list(toolbarOptions = list(drawMarker = TRUE,
                                                                            drawPolygon = TRUE,
                                                                            drawPolyline = TRUE,
                                                                            drawCircle = TRUE,
                                                                            drawRectangle = TRUE,
                                                                            editMode = TRUE,
                                                                            cutPolygon = TRUE,
                                                                            removalMode = TRUE,
                                                                            position = "topleft")))

      geom_type <- sf::st_geometry(points$finished) |> sf::st_geometry_type(by_geometry = FALSE)

      if (geom_type == "POINT") {
        pts_coords <- points$finished |> sf::st_transform(sf::st_crs(mosaic)) |> sf::st_coordinates()
        polygon_geom <- sf::st_polygon(list(rbind(pts_coords, pts_coords[1, ])))
        cpoints <- sf::st_sf(data.frame(id = 1), geometry = sf::st_sfc(polygon_geom), crs = sf::st_crs(mosaic))
      } else if (geom_type == "POLYGON") {
        cpoints <- points$finished |> sf::st_transform(sf::st_crs(mosaic))
        if (!"id" %in% names(cpoints)) cpoints$id <- 1
      } else {
        cli::cli_abort("Unsupported geometry type: {.val {geom_type}}.")
      }
    } else{
      # accept an `sf` object (e.g. control points saved to / read from a file,
      # as in pliman < 4.0) as well as the list returned by mosaic_view(edit = TRUE)
      if (inherits(controlpoints, "sf")) {
        controlpoints <- list(finished = controlpoints)
      }
      if (!"finished" %in% names(controlpoints)) {
        cli::cli_abort("Input {.arg controlpoints} must be an {.cls sf} object or the result of {.code mosaic_view(..., edit = TRUE)}.")
      }
      geom_type <- sf::st_geometry(controlpoints$finished) |> sf::st_geometry_type(by_geometry = FALSE)
      if (geom_type == "POINT") {
        pts_coords <-
          controlpoints$finished |>
          sf::st_transform(sf::st_crs(mosaic)) |>
          sf::st_coordinates()
        polygon_geom <- sf::st_polygon(list(rbind(pts_coords, pts_coords[1, ])))
        cpoints <- sf::st_sf(data.frame(id = 1), geometry = sf::st_sfc(polygon_geom), crs = sf::st_crs(mosaic))
      } else if (geom_type == "POLYGON") {
        cpoints <- controlpoints$finished |> sf::st_transform(sf::st_crs(mosaic))
        if (!"id" %in% names(cpoints)) cpoints$id <- 1
      }
    }
    if(sf_to_polygon){
      cpoints <- cpoints |> sf_to_polygon()
    }
  } else {
    # No build_shapefile logic
    extm <- terra::ext(mosaic)
    coords <- matrix(c(extm[1], extm[4], extm[2], extm[4], extm[2], extm[3], extm[1], extm[3], extm[1], extm[4]), ncol = 2, byrow = TRUE)
    polygon <- sf::st_polygon(list(coords))
    if(sum(ress) == 2) crop_to_shape_ext <- FALSE
    cpoints <- sf::st_sf(data.frame(id = 1), geometry = sf::st_sfc(polygon), crs = sf::st_crs(mosaic))
  }

  # Crop Logic
  if(crop_to_shape_ext){
    if(verbose) cli::cli_progress_step("Cropping the mosaic", msg_done = "Mosaic cropped")
    if(sum(ress) != 2){
      cpoints <- cpoints |> sf::st_transform(crs = sf::st_crs(terra::crs(mosaic)))
    }
    poly_ext <- cpoints |> terra::vect() |> terra::buffer(buffer_edge) |> terra::ext()
    mosaiccr <- terra::crop(mosaic, poly_ext)
  } else{
    mosaiccr <- mosaic
  }

  # Validate params
  nrow <- validate_and_replicate2(nrow, cpoints, verbose = verbose)
  ncol <- validate_and_replicate2(ncol, cpoints, verbose = verbose)
  layout <- validate_and_replicate2(layout, cpoints, verbose = verbose)
  buffer_col <- validate_and_replicate2(buffer_col, cpoints, verbose = verbose)
  buffer_row <- validate_and_replicate2(buffer_row, cpoints, verbose = verbose)
  plot_width <- validate_and_replicate2(plot_width, cpoints, verbose = verbose)
  plot_height <- validate_and_replicate2(plot_height, cpoints, verbose = verbose)
  serpentine <- validate_and_replicate2(serpentine, cpoints, verbose = verbose)
  grid <- validate_and_replicate2(grid, cpoints, verbose = verbose)

  # --- OTIMIZAÇÃO AQUI ---
  if(verbose){
    cli::cli_progress_step("Creating the shapes", msg_done = "Shapes created")
  }

  created_shapes <- vector("list", nrow(cpoints))

  for(k in 1:nrow(cpoints)){
    if(inherits(cpoints[k, ]$geometry, "sfc_POLYGON") & grid[[k]]){
      pdata <- cpoints[k, ] |> sf::st_coordinates()
      npdis <- if(nrow(pdata) == 5) 2 else (nrow(pdata) - 1) / 2
      difcoord <- diff(pdata[c(1, npdis), 1:2])
      angle <- abs(atan2(difcoord[2], difcoord[1]) * (180 / pi))
      if(angle <= 45){
        use_nrow <- nrow[k]
        use_ncol <- ncol[k]
        use_buf_col <- buffer_col[k]
        use_buf_row <- buffer_row[k]
        use_width <- plot_width[k]
        use_height <- plot_height[k]
        use_layout <- layout[k]
        rotate_logic <- FALSE
      } else {
        use_nrow <- ncol[k]
        use_ncol <- nrow[k]
        use_buf_col <- buffer_row[k]
        use_buf_row <- buffer_col[k]
        use_width <- plot_height[k]
        use_height <- plot_width[k]
        use_layout <- switch(layout[k],
                             "rltb"="tblr", "rlbt"="tbrl", "lrtb"="btlr", "lrbt"="btrl",
                             "tbrl"="lrtb", "tblr"="lrbt", "btrl"="rltb", "btlr"="rlbt")
        rotate_logic <- TRUE
      }
      pg_sf <- make_grid(cpoints[k, ],
                         nrow = use_nrow,
                         ncol = ifelse(method == "landmark", NA, use_ncol),
                         method = method[[1]],
                         buffer_col = use_buf_col,
                         buffer_row = use_buf_row,
                         plot_width = use_width,
                         plot_height = use_height,
                         density = density,
                         curved = curved,
                         engine = engine)
      if (method == "landmark") {
        use_ncol <- nrow(pg_sf) / use_nrow
      }
      if(is.numeric(buffer)){
        pg_sf <- sf::st_buffer(pg_sf, buffer)
      }
      updateids <- plot_id(nrow = use_nrow, ncol = use_ncol, layout = use_layout, serpentine = serpentine[k])
      if(rotate_logic){
        final_rows <- updateids$cols
        final_cols <- updateids$rows
      } else {
        final_rows <- updateids$rows
        final_cols <- updateids$cols
      }
      pg_sf$unique_id <- seq_len(base::nrow(pg_sf))
      pg_sf$block <- paste0("B", leading_zeros(k, 2))
      pg_sf$plot_id <- updateids$plots
      pg_sf$row <- final_rows
      pg_sf$column <- final_cols

      sf_col <- attr(pg_sf, "sf_column")
      pg_final <- pg_sf[, c("unique_id", "block", "plot_id", "row", "column", sf_col)]

      created_shapes[[k]] <- pg_final

    } else {
      pg <-
        cpoints[k, ] |>
        sf::st_transform(sf::st_crs(mosaic)) |>
        dplyr::select(geometry)

      created_shapes[[k]] <- sf::st_sf(data.frame(
        unique_id = 1,
        block = paste0("B", leading_zeros(k, 2)),
        plot_id = "P0001",
        row = 1,
        column = 1
      ),
      geometry = sf::st_geometry(pg))
    }
  }
  if(check_shapefile){
    if(verbose){
      cli::cli_progress_step("Checking the built shapefile", msg_done = "Shapefile checked")
    }

    pg_edit_list <- lapply(seq_along(created_shapes), function(i){
      created_shapes[[i]] |>
        dplyr::mutate(`_leaflet_id` = dplyr::row_number(), feature_type = "polygon") |>
        sf::st_transform(crs = 4326)
    })

    # Combina lista
    pg_edit <- do.call(rbind, pg_edit_list) # ou dplyr::bind_rows(pg_edit_list)

    downsample <- find_aggrfact(mosaiccr, max_pixels = max_pixels)
    if(downsample > 0){
      mosaiccr <- mosaic_aggregate(mosaiccr, pct = round(100 / downsample))
    }

    check_mapview(c("mapview", "mapedit"))
    edited <- mapedit::editFeatures(pg_edit, basemap) |>
      dplyr::select(geometry, block, plot_id, row, column) |>
      dplyr::mutate(unique_id = dplyr::row_number(), .before = 1) |>
      sf::st_transform(sf::st_crs(mosaic))

    # Reconstrói SF
    sfeat <- sf::st_as_sf(edited)
    created_shapes <- split(sfeat, edited$block)
  }

  if(verbose){
    cli::cli_progress_step("Finishing the shapefile", msg_done = "Shapefile built")
  }
  if(!as_sf){
    return(shapefile_input(created_shapes, info = FALSE, as_sf = FALSE))
  } else{
    return(created_shapes)
  }
}


#' A wrapper around terra::plot()
#'
#' Plot the values of a SpatVector
#'
#' @param shapefile An SpatVector of sf object.
#' @param ... Further arguments passed on to [terra::plot()].
#'
#' @return A `NULL` object
#' @export
#'
#' @examplesIf interactive()
#' library(pliman)
#' r <- shapefile_input(system.file("ex/lux.shp", package="terra"))
#' shapefile_plot(r)
shapefile_plot <- function(shapefile, ...){
  if(!inherits(shapefile, "SpatVector") & !inherits(shapefile, "sf") ){
    cli::cli_abort(c(
      "!" = "{.arg shapefile} must be an object of class {.cls SpatVector} or {.cls sf}."
    ))
  }
  if(inherits(shapefile, "sf")){
    shapefile <- terra::vect(shapefile)
  }
  terra::plot(shapefile, ...)
}


#' Import/export shapefiles
#' @description
#'
#' * `shapefile_input()` creates or imports a shapefile and optionally converts
#'  it to an `sf` object. It can also cast `POLYGON` or `MULTIPOLYGON` geometries
#'  to `MULTILINESTRING` if required.
#' * `shapefile_export()` exports an object (`sf` or `SpatVector`) to a file.
#' * `shapefile_view()` is a simple wrapper around `mapview()` to plot a shapefile.
#'
#' @name utils_shapefile
#'
#' @param shapefile For `shapefile_input()`, character (filename), or an object that can be
#'   coerced to a SpatVector, such as an `sf` (simple features) object. See
#'   [terra::vect()] for more details.
#'
#'   For `shapefile_export()`, a `SpatVector` or an `sf` object to be exported as
#'   a shapefile.
#'
#' @param info Logical value indicating whether to print information about the
#'   imported shapefile (default is `TRUE`).
#' @param as_sf Logical value indicating whether to convert the imported
#'   shapefile to an `sf` object (default is `TRUE`).
#' @param multilinestring Logical value indicating whether to cast polygon geometries
#'   to `MULTILINESTRING` geometries (default is `FALSE`).
#' @param make_valid If `TRUE` makes an invalid geometry valid.
#' @param type A character string specifying whether to visualize the shapefile
#'   as `"shape"` or as `"centroid"`. Partial matching is allowed. If set to
#'   `"centroid"`, the function will convert the shapefile's geometry to
#'   centroids before displaying. Defaults to `"shape"`.
#' @param filename The path to the output shapefile.
#' @param attribute The attribute to be shown in the color key. It must be a
#'   variable present in `shapefile`.
#' @param color_regions The color palette to represent `attribute`.
#' @param ... Additional arguments to be passed to [terra::vect()]
#'   (`shapefile_input()`), [terra::writeVector()] (`shapefile_export()`) or
#'   [mapview::mapview()] (`shapefile_view()`).
#'
#' @return
#'  * `shapefile_input()` returns an object of class `sf` (default) representing
#'  the imported shapefile.
#'
#'  * `shapefile_export()` returns a `NULL` object.
#'
#'  * `shapefile_view()` returns an object of class `mapview`.
#'
#' @examplesIf interactive()
#' library(pliman)
#' shp <- system.file("ex/lux.shp", package="terra")
#' shp_file <- shapefile_input(shp, as_sf = FALSE)
#' shapefile_view(shp_file)
#'
#' @export
shapefile_input <- function(shapefile,
                            info = TRUE,
                            as_sf = TRUE,
                            multilinestring = FALSE,
                            make_valid = FALSE,
                            ...) {
  if (is.character(shapefile) && grepl("^http", shapefile)) {
    check_and_install_package("curl")
    temp_shapefile <- tempfile(fileext = ".rds")
    curl::curl_download(shapefile, temp_shapefile)
    shapefile <- temp_shapefile
  }

  create_shp <- function(shapefile, info, as_sf, multilinestring, ...) {
    shp <- try(
      {
        shp_terra <- terra::vect(shapefile, ...)
        if (terra::crs(shp_terra) == "") {
          cli::cli_alert_warning("Missing CRS in terra::vect(). Setting to EPSG:3857")
          terra::crs(shp_terra) <- terra::crs("EPSG:3857")
        }
        if (as_sf) {
          shp <- sf::st_as_sf(shp_terra)
          if (multilinestring) {
            shp <- sf::st_cast(shp, "MULTILINESTRING")
          }
          if(make_valid){
            shp <- sf::st_make_valid(shp)
          }
        } else {
          shp <- shp_terra # Mantém como objeto terra
        }
        shp
      },
      silent = TRUE # Suprime mensagens de erro se falhar
    )
    if (inherits(shp, "try-error")) {
      shp <- tryCatch(
        {
          shp_sf <- sf::st_read(shapefile, quiet = TRUE, ...)
          if(make_valid){
            shp_sf <- sf::st_make_valid(shp_sf)
          }
          if (sf::st_crs(shp_sf) == sf::st_crs(NA)) {
            cli::cli_alert_warning("Missing CRS in sf::st_read(). Setting to EPSG:3857")
            shp_sf <- sf::st_set_crs(shp_sf, 3857)
          }
          if (multilinestring) {
            shp_sf <- sf::st_cast(shp_sf, "MULTILINESTRING")
          }
          if (!as_sf) {
            shp <- terra::vect(shp_sf)
          } else {
            shp <- shp_sf
          }
          shp
        },
        error = function(e) {
          cli::cli_abort(paste("Failed to import shapefile using both terra::vect() and sf::st_read():", e$message))
        }
      )
    }
    if (info) {
      print(shp)
    }
    return(shp)
  }
  if(inherits(shapefile, "list")){
    if(all(vapply(shapefile, inherits, logical(1), "sf"))){
      shapes <- do.call(rbind, shapefile)
      if (!as_sf) {
        shapes <- terra::vect(shapes)
      }
      if (info) print(shapes)
      return(add_missing_columns(shapes))
    }
    shapes <- do.call(rbind, lapply(shapefile, function(x){x}))
    create_shp(shapes, info, as_sf, multilinestring, ...) |> add_missing_columns()
  } else if (inherits(shapefile, "sf")){
    if (!as_sf) {
      shapefile <- terra::vect(shapefile)
    }
    if (info) print(shapefile)
    return(add_missing_columns(shapefile))
  } else{
    create_shp(shapefile, info, as_sf, multilinestring, ...) |> add_missing_columns()
  }
}
#' @name utils_shapefile
#' @export
shapefile_export <- function(shapefile, filename, ...) {
  .fix_path_args()
  if (inherits(shapefile, "list")) {
    shapefile <- shapefile_input(shapefile, info = FALSE)
  }
  if (!inherits(shapefile, "SpatVector")) {
    shapefile <- try(terra::vect(shapefile))
  }
  if (inherits(shapefile, "try-error")) {
    cli::cli_abort(c(
      "!" = "{.arg shapefile} must be an object of class {.cls SpatVector} or {.cls sf}."
    ))
  }
  terra::writeVector(shapefile, filename, ...)
}

#' @name utils_shapefile
#' @export
shapefile_view <- function(shapefile,
                           attribute = NULL,
                           type = c("shape", "centroid"),
                           color_regions = custom_palette(c("red", "yellow", "forestgreen")),
                           ...){
  check_mapview("mapview")
  type <- match.arg(type, choices = c("shape", "centroid"))
  # Example usage of the checked 'type'
  if (type == "centroid") {
    shapefile <- suppressWarnings(sf::st_centroid(shapefile))
  }
  if(!is.null(attribute) && attribute == "plot_id"){
    if(inherits(shapefile, "list")){
      shapefile <-
        lapply(shapefile, function(x){
          x |> dplyr::mutate(plot_id = as.numeric(gsub("\\D", "", plot_id)))
        })
    } else{
      shapefile <- shapefile |> dplyr::mutate(plot_id = as.numeric(gsub("\\D", "", plot_id)))
    }
  }
  suppressWarnings(
    mapview::mapview(shapefile,
                     zcol = attribute,
                     col.regions = color_regions,
                     ...)
  )
}

#' Edit Features in a Shapefile
#'
#' This function allows you to interactively edit features in a shapefile using
#' the mapedit package.
#'
#' @param shapefile A shapefile (`sf` object) that can be created with
#'   [shapefile_input()].
#' @param mosaic Optionally, a mosaic (SpatRaster) to be displayed as a
#'   background.
#' @param basemap An optional `mapview` object.
#' @param r Red band index for RGB display (default is 3).
#' @param g Green band index for RGB display (default is 2).
#' @param b Blue band index for RGB display (default is 1).
#' @param max_pixels Maximum number of pixels for down-sampling the mosaic
#'   (default is 3e6).
#' @export
#' @return A modified shapefile with user-edited features.
#'
#' @examplesIf interactive()
#' library(pliman)
#' shp <- shapefile_input(system.file("ex/lux.shp", package="terra"))
#' edited <- shapefile_edit(shp)
shapefile_edit <- function(shapefile,
                           mosaic = NULL,
                           basemap = NULL,
                           r = 3,
                           g = 2,
                           b = 1,
                           max_pixels = 3e6){
  check_mapview(c("mapview", "mapedit", if (!is.null(mosaic)) "leafem"))
  shapefile <- shapefile_input(shapefile, info = FALSE)
  if(!is.null(mosaic)){
    if(is.null(basemap)){
      downsample <- find_aggrfact(mosaic, max_pixels = max_pixels)
      if(downsample > 0){
        mosaic <- mosaic_aggregate(mosaic, pct = round(100 / downsample))
      }
      nlyrs <- terra::nlyr(mosaic)
      if(nlyrs > 2){
        map <-
          mapview::viewRGB(
            x = as(mosaic, "Raster"),
            layer.name = "base",
            r = r,
            g = g,
            b = b,
            na.color = "#00000000",
            maxpixels = 5e6
          )
      } else{
        map <-
          mapview::mapview() %>%
          leafem::addGeoRaster(x = as(mosaic[[1]], "Raster"),
                               colorOptions = leafem::colorOptions(palette = custom_palette(),
                                                                   na.color = "transparent"))
      }
    } else{
      map <- basemap
    }
    edited <- mapedit::editFeatures(shapefile |> sf::st_transform(crs = 4326), map)
  } else{
    edited <- mapedit::editFeatures(shapefile)
  }
  return(edited)
}

#' Extract geometric measures from a shapefile object
#'
#' `shapefile_measures()` calculates key geometric measures such as the number
#' of points, area, perimeter, width, height, and centroid coordinates for a
#' given shapefile (polygon) object.
#'
#' @param shapefile An `sf` object representing the shapefile. It should contain
#'   polygonal geometries for which the measures will be calculated.
#' @param n An integer specifying the number of polygons to process. If `NULL`,
#'   all polygons are considered.
#' @param verbose Trigger an alert when complex geometries are used?
#' @return A modified `sf` object with added columns for:
#' - `xcoord`: The x-coordinate of the centroid.
#' - `ycoord`: The y-coordinate of the centroid.
#' - `area`: The area of the polygon (in square units).
#' - `perimeter`: The perimeter of the polygon (in linear units).
#' - `width`: The calculated width based on sequential distances between points.
#'  The result will only be accurate if the polygon is rectangular.
#' - `height`: The calculated height based on sequential distances between points.
#'  The result will only be accurate if the polygon is rectangular.
#'
#' @details
#' This function processes a single or multi-polygon `sf` object and computes
#' geometric properties. It calculates distances between points, extracts the
#' centroid coordinates, and computes the area and perimeter of the polygons.
#' The width and height are derived from sequential distances between points.
#'
#' @export
#' @examplesIf interactive()
#' library(pliman)
#'
#' path_shp <- paste0(image_pliman(), "/soy_shape.rds")
#' shp <- shapefile_input(path_shp)
#' shapefile_measures(shp)
#'
#'

shapefile_measures <- function(shapefile, n = NULL, verbose = TRUE) {
  if (inherits(shapefile, "list")) {
    shapefile <- shapefile_input(shapefile, info = FALSE)
  }
  if(!is.null(n)){
    shapefile <- shapefile |> dplyr::slice(1:n)
  }
  if(nrow(sf::st_coordinates(shapefile[1, ])) > 5){
    if(verbose){
      cli::cli_alert_warning("Complex geometries detected (> 5 vertices). Length and width are being estimated using the Minimum Rotated Rectangle.")
    }
    shapefile <- sf::st_minimum_rotated_rectangle(shapefile)
  }

  res_mat <- cpp_shapefile_measures(as.list(sf::st_geometry(shapefile)))

  sf_col <- attr(shapefile, "sf_column")
  if (is.null(sf_col)) sf_col <- "geometry"

  shapefile$xcoord <- res_mat[, 1]
  shapefile$ycoord <- res_mat[, 2]
  shapefile$area <- res_mat[, 3]
  shapefile$perimeter <- res_mat[, 4]
  shapefile$width <- res_mat[, 5]
  shapefile$height <- res_mat[, 6]

  other_cols <- setdiff(names(shapefile), sf_col)
  measures <- shapefile[, c(other_cols, sf_col)]

  return(measures)
}


#' Interpolate values at specific points based on coordinates and a target variable
#'
#' This function interpolates values at specified points using x, y coordinates and a target variable
#' from a shapefile. It supports "Kriging" and "Tps" interpolation methods.
#'
#' @param shapefile An sf object containing the x, y, and target variable (z)
#'   columns. It is highly recommended to use `shapefile_measures()` to obtain
#'   this data.
#' @param z A string specifying the name of the column in the shapefile that
#'   contains the target variable to be interpolated.
#' @param x A string specifying the name of the column containing x-coordinates.
#'   Default is 'x'.
#' @param y A string specifying the name of the column containing y-coordinates.
#'   Default is 'y'.
#' @param interpolation A character vector specifying the interpolation method.
#'   Options are "Kriging" or "Tps".
#' @param verbose Logical; if TRUE, progress messages will be displayed.
#'
#' @return A vector of interpolated values at the specified points.
#' @export
shapefile_interpolate <- function(shapefile,
                                  z,
                                  x = 'x',
                                  y = 'y',
                                  interpolation = c("Kriging", "Tps"),
                                  verbose = FALSE) {

  check_and_install_package("fields")

  # Validate shapefile input
  if (!all(c(x, y, z) %in% names(shapefile))) {
    cli::cli_abort(c(
      "!" = "{.arg shapefile} must contain the columns {.val x}, {.val y}, and {.val z}."
    ))
  }

  # Extract coordinates and values from shapefile object
  xy <- cbind(shapefile[[x]], shapefile[[y]])
  values <- shapefile[[z]]  # The target variable to be interpolated

  if (verbose){
    cli::cli_alert_info("Interpolating the points using ", interpolation[[1]], "...")
  }

  # Perform interpolation
  if (interpolation[[1]] == "Kriging") {
    fit <- suppressMessages(suppressWarnings(fields::Krig(xy, values, aRange = 20)))
  } else if (interpolation[[1]] == "Tps") {
    fit <- suppressMessages(suppressWarnings(fields::Tps(xy, values)))
  } else {
    cli::cli_abort("Invalid interpolation method. Choose {.val Kriging} or {.val Tps}.")
  }
  return(fit)
}

#' Generate a spatial surface plot based on interpolated values
#'
#' This function creates a surface plot from an interpolated spatial model, with options to customize
#' plot appearance, grid resolution, and color palette.
#'
#' @param model An interpolated spatial object (e.g., from `shapefile_interpolate()`) containing the data for plotting.
#' @param curve Logical; if TRUE, a contour plot is generated (`type = "C"`), otherwise an image plot (`type = "I"`). Default is TRUE.
#' @param nx Integer; the number of grid cells in the x-direction. Default is 300.
#' @param ny Integer; the number of grid cells in the y-direction. Default is 300.
#' @param xlab Character; label for the x-axis. Default is "Longitude (UTM)".
#' @param ylab Character; label for the y-axis. Default is "Latitude (UTM)".
#' @param col A color palette function for the surface plot. Default is a custom palette from dark red to yellow to forest green.
#' @param ... Additional parameters to pass to `fields::surface`.
#'
#' @return A surface plot showing spatially interpolated data.
#' @export

shapefile_surface <- function(model,
                              curve = TRUE,
                              nx = 300,
                              ny = 300,
                              xlab = "Longitude (UTM)",
                              ylab = "Latitude (UTM)",
                              col = custom_palette(c("darkred", "yellow", "forestgreen"), n = 100),
                              ...) {
  .fix_path_args()

  check_and_install_package("fields")

  # Generate the surface plot
  fields::surface(model,
                  type = ifelse(curve, "C", "I"), # "C" for contour, "I" for image plot
                  nx = nx,
                  ny = ny,
                  xlab = xlab,
                  ylab = ylab,
                  col = col,
                  ...)
}

check_cols_shp <- function(shpimp){
  if(!"unique_id" %in% colnames(shpimp)){
    shpimp <- shpimp |> dplyr::mutate(unique_id = dplyr::row_number())
  }
  if(!"block" %in% colnames(shpimp)){
    shpimp <- shpimp |> dplyr::mutate(block = "B01")
  }
  if(!"plot_id" %in% colnames(shpimp)){
    shpimp <- shpimp |> dplyr::mutate(plot_id = paste0("P", leading_zeros(1:nrow(shpimp), 3)))
  }
  if(!"row" %in% colnames(shpimp)){
    shpimp <- shpimp |> dplyr::mutate(row = 1)
  }
  if(!"column" %in% colnames(shpimp)){
    shpimp <- shpimp |> dplyr::mutate(column = 1)
  }
  shpimp |> dplyr::relocate(geometry, .after = dplyr::last_col())
}

#' Spatial Operations on Shapefiles
#'
#' These functions perform various spatial operations on two shapefiles, including determining which geometries fall within, outside, touch, cross, overlap, or intersect another geometry. They also include functions for geometric operations such as intersection, difference, and union.
#'
#' @param shp1 An `sf` object representing the first shapefile.
#' @param shp2 An `sf` object representing the second shapefile.
#'
#' @details All functions ensure that the coordinate reference systems (CRS) of both shapefiles are the same before performing operations. If the CRSs are different, `shp2` will be transformed to match the CRS of `shp1`.
#' - `shapefile_within()`: Filters features in `shp1` that are fully within `shp2`.
#' - `shapefile_outside()`: Filters features in `shp1` that are outside or do not overlap `shp2`.
#' - `shapefile_overlaps()`: Filters features in `shp1` that overlap with `shp2`.
#' - `shapefile_touches()`: Filters features in `shp1` that touch the boundary of `shp2`.
#' - `shapefile_crosses()`: Filters features in `shp1` that cross through `shp2`.
#' - `shapefile_intersection()`: Computes the geometric intersection of `shp1` and `shp2`.
#' - `shapefile_difference()`: Computes the geometric difference of `shp1` minus `shp2`.
#' - `shapefile_union()`: Computes the geometric union of `shp1` and `shp2`.
#'
#' @return A filtered `sf` object or the result of the geometric operation.
#' @examplesIf interactive()
#' library(pliman)
#'
#' shp1 <- shapefile_input(paste0(image_pliman(), "/shp1.rds"))
#' shp2 <- shapefile_input(paste0(image_pliman(), "/shp2.rds"))
#' shapefile_view(shp1) + shapefile_view(shp1)
#'
#' # Apply operations
#' shapefile_within(shp1, shp2)
#' shapefile_outside(shp1, shp2)
#' shapefile_overlaps(shp1, shp2)
#' shapefile_touches(shp1, shp2)
#' shapefile_crosses(shp1, shp2)
#' shapefile_intersection(shp1, shp2)
#' shapefile_difference(shp1, shp2)
#' shapefile_union(shp1, shp2)
#' @name shapefile_operations
#' @export
#'
shapefile_within <- function(shp1, shp2){
  if(sf::st_crs(shp1) != sf::st_crs(shp2)){
    cli::cli_alert_warning("CRS are different. Matching CRS of {.arg shp2} to {.arg shp1}.")
    shp2 <- shp2 |> sf::st_transform(sf::st_crs(shp1))
  }
  bin <- sf::st_within(shp1, shp2) |> as.logical()
  bin[is.na(bin)] <- FALSE
  shp1 |> dplyr::filter(bin)
}
#' @name shapefile_operations
#' @export
shapefile_outside <- function(shp1, shp2){
  if(sf::st_crs(shp1) != sf::st_crs(shp2)){
    cli::cli_alert_warning("CRS are different. Matching CRS of {.arg shp2} to {.arg shp1}.")
    shp2 <- shp2 |> sf::st_transform(sf::st_crs(shp1))
  }
  bin <- sf::st_within(shp1, shp2) |> as.logical()
  over <- sf::st_overlaps(shp1, shp2) |> as.logical()
  bin[is.na(bin)] <- FALSE
  over[is.na(over)] <- FALSE
  filt <- as.logical(bin + over)
  shp1 |> dplyr::filter(!filt)
}
#' @name shapefile_operations
#' @export
shapefile_overlaps <- function(shp1, shp2){
  if(sf::st_crs(shp1) != sf::st_crs(shp2)){
    cli::cli_alert_warning("CRS are different. Matching CRS of {.arg shp2} to {.arg shp1}.")
    shp2 <- shp2 |> sf::st_transform(sf::st_crs(shp1))
  }
  bin <- sf::st_overlaps(shp1, shp2) |> as.logical()
  bin[is.na(bin)] <- FALSE
  shp1 |> dplyr::filter(bin)
}
#' @name shapefile_operations
#' @export
shapefile_touches <- function(shp1, shp2){
  if(sf::st_crs(shp1) != sf::st_crs(shp2)){
    cli::cli_alert_warning("CRS are different. Matching CRS of {.arg shp2} to {.arg shp1}.")
    shp2 <- shp2 |> sf::st_transform(sf::st_crs(shp1))
  }
  bin <- sf::st_touches(shp1, shp2) |> as.logical()
  bin[is.na(bin)] <- FALSE
  shp1 |> dplyr::filter(bin)
}
#' @name shapefile_operations
#' @export
shapefile_crosses <- function(shp1, shp2){
  if(sf::st_crs(shp1) != sf::st_crs(shp2)){
    cli::cli_alert_warning("CRS are different. Matching CRS of {.arg shp2} to {.arg shp1}.")
    shp2 <- shp2 |> sf::st_transform(sf::st_crs(shp1))
  }
  bin <- sf::st_crosses(shp1, shp2) |> as.logical()
  bin[is.na(bin)] <- FALSE
  shp1 |> dplyr::filter(bin)
}
#' @name shapefile_operations
#' @export
shapefile_intersection <- function(shp1, shp2){
  if(sf::st_crs(shp1) != sf::st_crs(shp2)){
    cli::cli_alert_warning("CRS are different. Matching CRS of {.arg shp2} to {.arg shp1}.")
    shp2 <- shp2 |> sf::st_transform(sf::st_crs(shp1))
  }
  suppressWarnings(sf::st_intersection(shp1, shp2))
}
#' @name shapefile_operations
#' @export
shapefile_difference <- function(shp1, shp2){
  if(sf::st_crs(shp1) != sf::st_crs(shp2)){
    cli::cli_alert_warning("CRS are different. Matching CRS of {.arg shp2} to {.arg shp1}.")
    shp2 <- shp2 |> sf::st_transform(sf::st_crs(shp1))
  }
  suppressWarnings(sf::st_difference(shp1, shp2))
}
#' @name shapefile_operations
#' @export
shapefile_union <- function(shp1, shp2){
  if(sf::st_crs(shp1) != sf::st_crs(shp2)){
    cli::cli_alert_warning("CRS are different. Matching CRS of {.arg shp2} to {.arg shp1}.")
    shp2 <- shp2 |> sf::st_transform(sf::st_crs(shp1))
  }
  suppressWarnings(sf::st_union(shp1, shp2))
}

#' Extract mid‐lines from half‐plots
#'
#' For each polygon in an `sf` object, computes the line segment joining
#' the midpoints of the longer pair of opposite edges (the “half‐plot line”).
#'
#' @param shapefile An `sf` object of polygons. Each geometry must be closed
#'   (first and last coordinate coincide) so that `st_coordinates(...)`
#'   yields a repeating start point.
#' @return A `SpatVector` (from the **terra** package) of line geometries
#'   representing the half‐plot midlines.
#' @export
#'
#' @examplesIf interactive()
#' library(pliman)
#' shp <- shapefile_input( paste0(image_pliman(), "/soy_shape.rds"))
#' mosaic <- mosaic_input( paste0(image_pliman(), "/soy_dsm.tif"))
#' mosaic_plot(mosaic)
#' half <- line_on_halfplot(shp)
#' shapefile_plot(half, add = TRUE, col = "blue")
#'
line_on_halfplot <- function(shapefile) {
  coords <- sf::st_coordinates(shapefile)
  corners_list <- split(coords[, c("X","Y")], coords[, "L2"])
  wkt_lines <- corners_to_wkt(corners_list)
  terra::vect(wkt_lines)
}

#' Apply Affine Transformations to Spatial Grids
#'
#' @description
#' Rotates, shifts, and scales (anisotropically) an `sf` object containing
#' grid polygons. This function is particularly useful for manually aligning
#' experimental grids over non-georeferenced imagery (e.g., drone flights)
#' by adjusting the grid's pose to match the visual features.
#'
#' @details
#' The transformations are applied in the following order for each vertex:
#' 1. **Centering:** Vertices are translated so the grid's global centroid becomes (0,0).
#' 2. **Scaling:** Anisotropic scaling is applied (`scale_x`, `scale_y`).
#' 3. **Rotation:** Rotation is applied around the centroid. Positive angles rotate **clockwise**.
#' 4. **Translation:** The grid is moved back to its original position plus the defined offsets (`shift_x`, `shift_y`).
#'
#' This logic ensures the grid rotates and expands "in place" rather than flying
#' off relative to the coordinate origin.
#'
#' @param shapefile An `sf` object containing the polygons to be transformed.
#' @param shift_x Numeric. Translation along the X-axis (in map units). Positive values move right. Default is 0.
#' @param shift_y Numeric. Translation along the Y-axis (in map units). Positive values move up. Default is 0.
#' @param angle Numeric. Rotation angle in degrees. Positive values rotate the grid **clockwise** (compass direction). Default is 0.
#' @param scale_x Numeric. Scaling factor for the X-axis (width). Values > 1 expand, values < 1 compress. Default is 1.0.
#' @param scale_y Numeric. Scaling factor for the Y-axis (height). Values > 1 expand, values < 1 compress. Default is 1.0.
#'
#' @return An `sf` object with the transformed geometry, preserving all original attributes.
#' @export
#'
#' @examplesIf interactive()
#' library(pliman)
#' shp <- system.file("ex/lux.shp", package="terra")
#' shp_file <- shapefile_input(shp)
#' shapefile_plot(shp_file)
#' rot <- shapefile_transform(shp_file, angle = 5)
#' shapefile_plot(rot, add = TRUE, border = "red")
#'
shapefile_transform <- function(shapefile,
                                shift_x = 0,
                                shift_y = 0,
                                angle = 0,
                                scale_x = 1,
                                scale_y = 1) {
  new_geoms_list <- transform_polygons(
    sf::st_geometry(shapefile),
    shift_x,
    shift_y,
    angle,
    scale_x,
    scale_y
  )
  sf::st_geometry(shapefile) <- sf::st_sfc(new_geoms_list, crs = sf::st_crs(shapefile))
  return(shapefile)
}
