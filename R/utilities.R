#' @title Utilities for handling with rows and columns
#' @name utils_rows_cols
#' @description
#'
#' * `columns_to_rownames()`: Move a column of `.data` to its row
#' names.
#' * `rownames_to_column()`: Move the row names of `.data` to a new
#' column.
#' * `remove_rownames()`: Remove the row names of `.data`.
#'
#' * `round_cols()` Rounds the values of all numeric variables to the specified
#' number of decimal places (default 2).
#'
#' @param .data A data frame
#' @param var Name of column to use for rownames.
#' @param digits The number of significant figures. Defaults to `2.`
#' @md
#' @author Tiago Olivoto \email{tiagoolivoto@@gmail.com}
#' @export
#' @examplesIf interactive()
#' library(pliman)
#' iris2 <- iris |> rownames_to_column()
#' head(iris2)
#' iris2$rowname <- paste0("r", iris2$rowname)
#' iris2 |> column_to_rownames("rowname") |> head()
#'
column_to_rownames <- function(.data, var = "rowname"){
  df <-
    as.data.frame(.data)  |>
    remove_rownames()
  if (!var %in% colnames(df)) {
    cli::cli_abort("Variable {.val {var}} not found in data (columns are: {.val {colnames(df)}}).")
  }
  rownames(df) <- df[[var]]
  df[[var]] <- NULL
  df
}
#' @name utils_rows_cols
#' @export
rownames_to_column <-  function(.data, var = "rowname"){
  col_names <- colnames(.data)
  if (var %in% col_names) {
    cli::cli_abort("Column {.field {var}} already exists in {.obj .data}.")
  }
  .data[, var] <- rownames(.data)
  rownames(.data) <- NULL
  .data[, c(var, setdiff(col_names, var))]
}
#' @name utils_rows_cols
#' @export
remove_rownames <- function(.data){
  rownames(.data) <- NULL
  .data
}

#' @name utils_rows_cols
#' @export
round_cols <- function(.data, digits = 2){
  num_col <- which(sapply(.data,  is.numeric))
  .data[num_col] <- apply(.data[num_col], 2, round, digits  = digits)
  invisible(.data)
}



#' Utilities for Principal Component Axis analysis
#' @description
#' * `pca()` Computes a Principal Component Analysis. It wrappers
#' [stats::prcomp()], but returns more results such as data, scores,
#' contributions and quality of measurements for individuals and variables.
#' * `get_biplot()`: Produces a biplot for an object computed with `pca()`.
#' * `plot.pca()`: Produces several types of plots, depending on the `type` and `which`
#' arguments.
#'    - `type = "var"` Produces a barplot with the contribution (`which =
#'    "contrib"`), qualitity of adjustment `which = "cos2"`, and a scatter plot
#'    with coordinates (`which = "coord"`) for the variables.
#'    - `type = "ind"` Produces a barplot with the contribution (`which =
#'    "contrib"`), qualitity of adjustment `which = "cos2"`, and a scatter plot
#'    with coordinates (`which = "coord"`) for the individuals.
#'    - `type = "biplot"` Produces a biplot.
#'
#' @param x
#' * For `pca()`, a numeric or complex matrix (or data frame) which provides the
#' data for the principal components analysis.
#' * For `plot.pca()` and `get_biplot()`, an object computed with `pca()`.
#' @param scale A logical value indicating whether the variables should be
#'   scaled to have unit variance before the analysis takes place. Defaults to
#'   `TRUE`.
#' @param axes The principal component axes to plot. Defaults to `axes = c(1, 2)`,
#'   i.e., the first and second interaction principal component axis.
#' @param show Which to show in the biplot. Defaults to `"both"` (both variables
#'   and individuals). One can also use `"var"`, or `"ind"`.
#' @param show_ind_id Shows the labels for individuals? Defaults to `TRUE`.
#' @param show_unit_circle Shows the unit variance circle? Defaults to `TRUE`.
#' @param expand An expansion factor to apply when plotting the second set of
#'   points relative to the first. This can be used to tweak the scaling of the
#'   two sets to a physically comparable scale. Setting to `TRUE` will
#'   automatically compute the expansion factor. Alternatively, a numeric value
#'   can be informed.
#' @param type One of `"var"` (to plot variables), `"ind"` (to plot
#'   individuals), or `"biplot"` to create a biplot.
#' @param which Which measure to plot. Either `which = "contribution"`
#'   (default),  `which = "cos2"` (quality of representation), or `which =
#'   "coord"` (coordinates)
#' @param axis The axist to plot the contribution/cos2. Defaults to 1.
#' @param ... Further arguments passed on to [get_biplot()] when `type =
#'   "biplot"`. Otherwise, When `which = "coord"`, further arguments passed on
#'   to [get_biplot()]. When `which = "contrib"`, or `which = "cos2"` further
#'   arguments passed on to [graphics::barplot()].
#' @return
#'  * `pca()` returns a list including:
#'    - `data`: The raw data used to compute the PCA.
#'    - `variances`: Variances (eigenvalues), and proportion of explained
#'    variance for each component.
#'    - `center,scale`: the centering and scaling used.
#'    - `ind,var` A list with the following objects for individuals/variables, respectively.
#'    - `coord`: coordinates for the individuals/variables (loadings * the
#' component standard deviations)
#'    - `cos2`: cos2 for the individuals/variables (coord^2)
#'    -  `contrib`: The contribution  (in percentage) of a variable to a given
#' principal component: (cos2 * 100) / (total cos2 of the component)
#'
#' * `plot.pca()` returns a list with the coordinates used.
#' * `get_biplot()` returns a `NULL` object
#' @export
#' @name utils_pca
#' @importFrom  stats lm cov
#' @importFrom  graphics arrows
#' @importFrom  graphics  axis box mtext plot.new plot.window polygon title
#'
#' @examples
#' library(pliman)
#' pc <- pca(mtcars[1:10 ,1:6])
#' plot(pc)
#' plot(pc, type = "ind")
#' plot(pc, type = "var", which = "coord")
#' plot(pc, type = "ind", which = "coord")
#' plot(pc, type = "biplot")


pca <- function(x, scale = TRUE){
  if(scale == TRUE){
    df <- scale(x)
    center <- attributes(df)$`scaled:center`
    scale <- attributes(df)$`scaled:scale`
  } else{
    df <- x
    center <- apply(df, 2, mean)
    scale <- NULL
  }
  # eigenvalues and variances
  covdf <- cov(df)
  eigenvalue <- eigen(covdf)$values
  std <- sqrt(eigenvalue)
  prop <- round(eigenvalue / sum(eigenvalue), 3)
  accum <- round(cumsum(prop), digits = 3)
  variances <- data.frame(eigenvalue, std, prop, accum)
  variances$PCA <- paste0("PC", 1:nrow(variances))
  variances <- variances[, c(5, 1:4)]

  s <- svd(df)
  U <- s$u
  D <- diag(s$d)
  V <- s$v
  loadings <- V |> as.data.frame()
  rownames(loadings) <- colnames(df)
  colnames(loadings) <- paste0("PC", 1:ncol(loadings))
  scores <- U %*% D |> as.data.frame()


  # variables
  var_cord <- sweep(V, 2, std, FUN = "*") |> as.data.frame()
  colnames(var_cord) <- paste0("PC", 1:ncol(var_cord))
  rownames(var_cord) <- colnames(df)

  var_coord_func <- function(loadings, comp.sdev){
    loadings*comp.sdev
  }
  var.coord <- t(apply(loadings, 1, var_coord_func, std))
  var.cos2 <- var.coord^2 |> as.data.frame()
  comp.cos2 <- apply(var.cos2, 2, sum)
  contribv <- function(var.cos2, comp.cos2){var.cos2*100/comp.cos2}
  var.contrib <- t(apply(var.cos2,1, contribv, comp.cos2)) |> as.data.frame()

  var <- list(
    contrib = var.contrib,
    cos2 = var.cos2,
    coord = var_cord,
    loadings = loadings
  )

  ind_cord <- data.frame(U %*% D)
  rownames(ind_cord) <- rownames(df)
  colnames(ind_cord) <- paste0("PC", 1:ncol(ind_cord))

  getdistance <- function(ind_row, center, scale){
    invisible(sum(((ind_row - center)/scale)^2))
  }
  d2 <- apply(df, 1, getdistance, center, scale)
  cos2 <- function(ind, d2){invisible(ind^2/d2)}
  ind.cos2 <- apply(scores, 2, cos2, d2) |> as.data.frame()
  colnames(ind.cos2) <- paste0("PC", 1:ncol(ind.cos2))
  contribi <- function(ind, comp.sdev, n.ind){
    100*(1/n.ind)*ind^2/comp.sdev^2
  }
  ind.contrib <- t(apply(scores, 1, contribi, std, nrow(scores))) |> as.data.frame()
  rownames(ind.contrib) <- rownames(df)
  colnames(ind.contrib) <- paste0("PC", 1:ncol(ind.contrib))
  ind <- list(
    contrib = ind.contrib,
    cos2 = ind.cos2,
    coord = ind_cord
  )

  invisible(structure(
    list(
      data = df,
      variances = variances,
      scale = scale,
      center = center,
      ind = ind,
      var = var

    ),
    class = "pca"
  ))
}

#' @export
#' @name utils_pca
get_biplot <- function(x,
                       axes = c(1, 2),
                       show = c("both"),
                       show_ind_id = TRUE,
                       show_unit_circle = TRUE,
                       expand = NULL){
  if(!show %in% c("both", "var", "ind")){
    cli::cli_abort("Invalid value for {.arg show}. Must be one of 'var', 'ind', or 'both'.")
  }
  if(!inherits(x, "pca")){
    cli::cli_abort("Invalid object type for {.arg x}. Must be an object computed with {.fn pca()}.")
  }
  var <- x$var$coord
  ind <- x$ind$coord

  if(!is.null(expand)){
    if(isTRUE(expand)){
      expand <- min((max(ind[, axes[1]]) - min(ind[, axes[1]])/(max(var[, axes[1]]) - min(var[, axes[1]]))),
                    (max(ind[, axes[2]]) - min(ind[, axes[2]])/(max(var[, axes[2]]) - min(var[, axes[2]]))))

    }
    ind <- ind / expand
  }

  # adapted from https://bit.ly/3Lo34B0
  op <- par(pty = "s",
            cex.main = 1.2,
            cex.lab = 1,
            font.main = 2,
            font.lab = 2,
            family = "sans",
            col.main = "gray10",
            col.lab = "gray10",
            fg = "gray10",
            las = 1)
  on.exit(par(op))

  plot.new()

  if(show %in% c("both", "ind")){
    plot(x = ind[,c(axes[1], axes[2])],
         xlab = NA,
         ylab = NA,
         pch = 16,
         cex = 1,
         col = "red")
    if(isTRUE(show_ind_id)){
      text(x = ind[,c(axes[1], axes[2])],
           labels = row.names(ind),
           pos = 3,
           cex = 0.6)
    }
    if(show == "ind"){
      abline(v = 0, h = 0, lty = 2, col = "grey25")
    }
  }
  summ <- x$variances$prop
  title(xlab = paste("PC1 (", round(summ[axes[1]]*100, digits = 1), "%)", sep = ""),
        ylab = paste("PC1 (", round(summ[axes[2]]*100, digits = 1), "%)", sep = ""),
        line = 2.5,
        adj = 0.5)

  if(show %in% c("both", "var")){
    if (show == "var"){
      plot(x = var[,c(axes[1], axes[2])],
           xlim = c(-1, 1),
           ylim = c(-1, 1),
           xlab = NA,
           ylab = NA,
           asp = 1,
           type = "n")
      arrows(x0 = 0,
             x1 = var[[axes[1]]],
             y0 = 0,
             y1 = var[[axes[2]]],
             col = "blue",
             length = 0.08,
             lwd = 1,
             angle = 30)
      title(xlab = paste("PC1 (", round(summ[axes[1]]*100, digits = 1), "%)", sep = ""),
            ylab = paste("PC1 (", round(summ[axes[2]]*100, digits = 1), "%)", sep = ""),
            line = 2.5,
            adj = 0.5)
    } else{
      op2 <- par(new = TRUE, las = 1)
      on.exit(par(op2))
      plot.window(xlim = c(-1, 1),
                  ylim = c(-1, 1),
                  asp = 1)
      axis(side = 3,
           at = c(-1, 0.5, 0, -0.5, 1),
           labels = TRUE,
           col = "blue")
      axis(side = 4,
           at = c(-1, 0.5, 0, -0.5, 1),
           labels = TRUE,
           col = "blue")
      mtext((text = "PC1 rotations"),
            side = 3,
            cex = 1,
            font = 2,
            family = "sans",
            col = "blue",
            line = 2)
      mtext((text = "PC2 rotations"),
            side = 4,
            cex = 1,
            font = 2,
            family = "sans",
            col = "blue",
            line = 2,
            las = 3)
      box()
    }
    abline(v = 0, h = 0, lty = 2, col = "grey25")
    arrows(x0 = 0,
           x1 = var[[axes[1]]],
           y0 = 0,
           y1 = var[[axes[2]]],
           col = "blue",
           length = 0.08,
           lwd = 1,
           angle = 30)
    x_labs <- var[[axes[1]]]
    y_labs <- var[[axes[2]]]
    ylab_r <- data.frame(y_labs = c(1, -1), adj = c(-2, 2))
    mod <- lm(adj ~ y_labs, data = ylab_r)
    ylab_pos <- predict(mod, newdata = data.frame(y_labs))
    xlab_r <- data.frame(x_labs = c(-1, 1), adj = c(1.2, 0))
    mod <- lm(adj ~ x_labs, data = xlab_r)
    xlab_pos <- predict(mod, newdata = data.frame(x_labs))
    for (i in 1:length(x_labs)){
      text(x = x_labs[i],
           y = y_labs[i],
           labels = row.names(var)[i],
           adj = c(xlab_pos[i], ylab_pos[i]),
           cex = 0.7,
           col = "blue")
    }
    if(isTRUE(show_unit_circle)){
      ucircle = cbind(cos((0:360)/180*pi), sin((0:360)/180*pi))
      polygon(ucircle,
              lty = "solid",
              border = "blue",
              lwd = 1)
    }
  }
  invisible(list(ind, var))
}



#' @export
#' @name utils_pca
plot.pca <- function(x,
                     type = "var",
                     which = "contrib",
                     axis = 1,
                     ...){
  if(!which %in% c("contrib", "cos2", "coord")){
    cli::cli_abort("Invalid value for {.arg show}. Must be one of 'contrib', 'cos2', or 'coord'.")
  }
  if(!type %in% c("var", "ind", "biplot")){
    cli::cli_abort("{.arg show} must be one of 'var', 'ind', or 'biplot'.")
  }
  rotate_x <- function(data, column_to_plot, labels_vec, rot_angle, ...) {
    data <- data[order(data[,column_to_plot], decreasing = TRUE), ]
    plt <- barplot(data[[column_to_plot]],
                   col = 'steelblue',
                   xaxt = "n",
                   ...)
    text(plt,
         par("usr")[3],
         labels = labels_vec,
         srt = rot_angle,
         adj = c(1.1,1.1),
         xpd = TRUE,
         cex = 0.7)
  }


  if (type  %in% c("ind", "var") & which == "contrib"){
    x <- x[[type]][["contrib"]] |> as.data.frame()
    rotate_x(x, axis, row.names(x), 45,
             xlab = "Traits",
             ylab = "Contribution (%)")
    abline(h = mean(x[[axis]]), lty  = 2)
  }
  if (type  %in% c("ind", "var") & which == "cos2"){
    x <- x[[type]][["cos2"]] |> as.data.frame()
    rotate_x(x, axis, row.names(x), 45,
             xlab = "Traits",
             ylab = "Cos2 - Quality of representation")
  }

  if (type == "ind" & which == "coord"){
    get_biplot(x, show = "ind", ...)
  }
  if (type == "var" & which == "coord"){
    get_biplot(x, show = "var", ...)
  }

  if (type == "biplot"){
    get_biplot(x, ...)

  }
}




# Progress bar
# used in metan R package
# https://github.com/TiagoOlivoto/metan/blob/master/R/utils_progress.R
sec_to_hms <- function(t){
  paste(formatC(t %/% (60*60) %% 24, width = 2, format = "d", flag = "0"),
        formatC(t %/% 60 %% 60, width = 2, format = "d", flag = "0"),
        formatC(t %% 60, width = 2, format = "d", flag = "0"),
        sep = ":"
  )
}
progress <- function(min = 0,
                     max = 100,
                     leftd = "|",
                     rightd = "|",
                     char = "=",
                     style = 2,
                     width = getOption("width"),
                     time = Sys.time()){
  # Adapted from https://stackoverflow.com/a/26920123/15245107
  invisible(list(min = min,
                 max = max,
                 leftd = leftd,
                 rightd = rightd,
                 char = char,
                 style = style,
                 width = width,
                 time = time))
}
run_progress <- function(pb,
                         actual,
                         text = "",
                         digits = 0,
                         sleep = 0){
  Sys.sleep(sleep)
  elapsed <- sec_to_hms(as.numeric(difftime(Sys.time(), pb$time, units = "secs")))
  temp <- switch(
    pb$style,
    list(extra = nchar(text) + nchar(pb$leftd) + nchar(pb$rightd),
         text = paste(text, paste(pb$leftd, '%s%s', pb$right, sep = ""))),
    list(extra = nchar(text) + nchar(pb$leftd) + nchar(pb$rightd) + 6,
         text =  paste(text, paste(pb$leftd, '%s%s', pb$right, sep = ""), '% s%%')),
    list(extra = nchar(text) + nchar(pb$leftd) + nchar(pb$rightd) + 9,
         text = paste(text, paste(pb$leftd, '%s%s', pb$rightd, sep = ""), elapsed)),
    list(extra = nchar(text) + nchar(pb$leftd) + nchar(pb$rightd) + 15,
         text = paste(text, paste(pb$leftd, '%s%s', pb$rightd, sep = ""), '% s%%', elapsed))
  )
  step <- round(actual / pb$max * (pb$width - temp$extra))
  cat(sprintf(temp$text,
              strrep(pb$char, step),
              strrep(' ', pb$width - step - temp$extra),
              round(actual / pb$max * 100, digits = digits)), "\r")
  if(actual == pb$max){
    cat("\n")
  }
}

check_names_dir <- function(name, names_dir, dir){
  if (!name %in% names_dir) {
    cli::cli_abort("{.val {name}} not found in {.path {file.path(getwd(), sub('.', '', dir))}}.")
  }
}





# correct coordinates in analyze_objects_shp()
correct_coords <- function(coords, nrowimg, ncolimg, nrow, ncol){
  get_row_number <- function(vector, rows, cols) {
    row_numbers <- ((vector - 1) %/% cols) + 1
    invisible(row_numbers)
  }
  npixperrow <- ncolimg / nrow
  npixpercol <- nrowimg / ncol

  coords <-
    coords |>
    transform(plotn = as.numeric(gsub("[^0-9]", "", img)),
              row = get_row_number(as.numeric(gsub("[^0-9]", "", img)), nrow, ncol)) |>
    transform(col = ifelse(row == 1, plotn, plotn -  ncol * (row - 1))) |>
    transform(y = ifelse(row == 1, y, y + npixperrow * (row - 1)),
              x = ifelse(col == 1, x, x + npixpercol * (col - 1)))

  invisible(coords[, 1:4])
}




# Checks (without loading them) that the packages of the interactive map viewer are
# installed. Called by each function right where it uses them, never at package load.
# With `viewer` not "mapview" nothing is checked. Interactively, offers to install the
# missing packages; otherwise (or if the user declines) stops with an informative error.
check_mapview <- function(pkgs = c("mapview", "mapedit", "leaflet", "leafem"), viewer = NULL) {
  if (!is.null(viewer) && !identical(as.character(viewer[[1]]), "mapview")) {
    return(invisible(TRUE))
  }
  is_inst <- function(p) nzchar(system.file(package = p))
  missing <- pkgs[!vapply(pkgs, is_inst, logical(1))]
  if (!length(missing)) return(invisible(TRUE))
  if (interactive()) {
    cli::cli_alert_danger("The interactive map viewer needs the package{?s} {.pkg {missing}}, not installed.")
    inst <- utils::menu(c("Yes", "No"), title = "Do you want to install them now?")
    if (identical(inst, 1L)) {
      cli::cli_alert_info("Installing {.pkg {missing}}")
      utils::install.packages(missing, quiet = TRUE)
      missing <- missing[!vapply(missing, is_inst, logical(1))]
      if (!length(missing)) return(invisible(TRUE))
    }
  }
  cli::cli_abort(c(
    "The interactive map viewer needs the package{?s} {.pkg {missing}}.",
    "i" = "Install with {.code install.packages(c({paste0('\"', missing, '\"', collapse = ', ')}))}.",
    "i" = "Where available, {.code viewer = \"base\"} plots without them."
  ))
}


# check for infinite values
check_inf <- function(data){
  indx <- apply(data, 2, function(x){
    any(is.na(x) | is.infinite(x))
  })
  if (any(indx)) {
    cli::cli_warn(c(
      "!" = "The following columns contain {.val Inf} or {.val NA} values and were removed:",
      " " = "{.val {colnames(data[indx])}}"
    ))
  }

  data[,colnames(data[!indx])]
}


clear_td <- function(){
  unlink(paste0(normalizePath(tempdir()), "/", dir(tempdir())), recursive = TRUE)
}

#' Turns a single character column into multiple columns
#'
#' Given either a regular expression or a vector of character positions,
#' `separate_col()` turns a single character column into multiple columns.
#'
#' @param .data A data frame
#' @param col Column name
#' @param into Names of new variables to create as character vector
#' @param sep The separator between columns. By default, a regular expression
#'   that matches any sequence of non-alphanumeric values.
#'
#' @return A mutated `.data`
#' @export
#'
#' @examples
#' library(pliman)
#' df <- data.frame(x = paste0("TRAT_", 1:5),
#'                  y = 1:5)
#' df
#' separate_col(df, x, into = c("TRAT", "REP"))
separate_col <- function(.data, col, into, sep = "[^[:alnum:]]+"){
  var <- deparse(substitute(col))
  df <- strsplit(.data[[var]], split = sep)
  df <-
    do.call(rbind,
            lapply(df, function(x)x)) |>
    as.data.frame()
  .data[[var]] <- NULL
  names(df) <- into
  invisible(cbind(df, .data))
}



#' Random built-in color names
#'
#' Randomly chooses single or multiple built-in color names which R knows about.
#' See more at [grDevices::colors()]
#'
#' @param n The number of color names. Defaults to 1.
#' @param distinct Logical indicating if the colors returned should all be
#'   distinct. Defaults to `FALSE`.
#'
#' @return A character vector of color names
#' @importFrom grDevices colors
#' @export
#'
#' @examples
#' library(pliman)
#' random_color(n = 3)
random_color <- function(n = 1, distinct = FALSE){
  replace <- ifelse(n > length(colors()), TRUE, FALSE)
  invisible(sample(colors(distinct = distinct), n, replace = replace))
}


#' ggplot2-like colors generation
#'
#' Generate ggplot2
#'
#' @param n The number of colors. This works well for up to about eight colours,
#'   but after that it becomes hard to tell the different colours apart.
#'
#' @importFrom grDevices hcl
#' @export
#' @examples
#'
#' library(pliman)
#' ggplot_color(n = 3)
ggplot_color <- function(n = 1){
  # adapted from https://stackoverflow.com/a/8197703
  hues = seq(15, 375, length = n + 1)
  hcl(h = hues, l = 65, c = 100)[1:n]
}


# Directory of the script open in the RStudio editor, or NULL (with a warning) when there
# is none. rstudioapi::documentPath() fails with an Encoding() error when the active
# document is unsaved or is not a file (e.g. the console or a data viewer is focused), so
# the source editor context is tried next.
.current_script_dir <- function() {
  doc <- tryCatch(rstudioapi::documentPath(), error = function(e) NULL)
  if (!is.character(doc) || length(doc) != 1L || !nzchar(doc)) {
    doc <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) NULL)
  }
  if (!is.character(doc) || length(doc) != 1L || !nzchar(doc)) {
    cli::cli_alert_warning("The active script has no file path; save it first (or open a saved script) and try again.")
    return(NULL)
  }
  dirname(normalizePath(doc, winslash = "/", mustWork = FALSE))
}

#' Set and get the Working Directory quicky
#'
#' * [get_wd_here()] gets the working directory to the path of the current script.
#' * [set_wd_here()] sets the working directory to the path of the current script.
#' * [open_wd_here()] Open the File Explorer at the directory path of the current script.
#' * [open_wd()] Open the File Explorer at the current working directory.
#'
#' @param path Path components below the project root. Defaults to `NULL`. This means that
#'   the directory will be set to the path of the file. If the path doesn't exist, the
#'   user will be asked if he wants to create such a folder.
#' @return
#' * [get_wd_here()] returns a full-path directory name.
#' * [get_wd_here()] returns a message showing the current working directory.
#' * [open_wd_here()] Opens the File Explorer of the path returned by `get_wd_here()`.
#' @export
#' @name utils_wd
#' @examplesIf interactive()
#' get_wd_here()
#' set_wd_here()
#' open_wd_here()
set_wd_here <- function(path = NULL) {
  .fix_path_args()
  if (!requireNamespace("rstudioapi", quietly = TRUE)) {
    if (interactive()) {
      inst <- switch(menu(c("Yes", "No"),
                          title = cli::cli_alert_danger(
                            "Package {.pkg rstudioapi} is required but not installed.\nDo you want to install it now?"
                          )),
                     "yes", "no")

      if (inst == "yes") {
        cli::cli_alert_info("Installing {.pkg rstudioapi}...")
        install.packages("rstudioapi", quiet = TRUE)
      } else {
        cli::cli_alert_warning("To use {.fn set_wd_here}, please install {.pkg rstudioapi}.")
        return(invisible(NULL))
      }
    } else {
      cli::cli_alert_warning("To use {.fn set_wd_here}, please install {.pkg rstudioapi}.")
      return(invisible(NULL))
    }
  }

  dir_path <- .current_script_dir()
  if (is.null(dir_path)) return(invisible(NULL))

  if (!is.null(path)) {
    dir_path <- file.path(dir_path, path)
  }

  d <- try(setwd(dir_path), silent = TRUE)

  if (inherits(d, "try-error")) {
    cli::cli_alert_danger("Cannot change working directory to {.path {dir_path}}.")
    if (interactive()) {
      done <- readline(prompt = "Do you want to create this folder now? (y/n) ")
      if (tolower(done) == "y") {
        dir.create(dir_path, recursive = TRUE)
        cli::cli_alert_success("Directory {.path {dir_path}} created.")
        setwd(dir_path)
        cli::cli_alert_success("Working directory set to {.path {dir_path}}.")
      }
    }
  } else {
    cli::cli_alert_success("Working directory set to {.path {dir_path}}.")
  }

  invisible(getwd())
}

#' @export
#' @name utils_wd
get_wd_here <- function(path = NULL) {
  .fix_path_args()
  if (!requireNamespace("rstudioapi", quietly = TRUE)) {
    if (interactive()) {
      inst <- switch(menu(c("Yes", "No"),
                          title = cli::cli_alert_danger(
                            "Package {.pkg rstudioapi} is required but not installed.\nDo you want to install it now?"
                          )),
                     "yes", "no")
      if (inst == "yes") {
        cli::cli_alert_info("Installing {.pkg rstudioapi}...")
        install.packages("rstudioapi", quiet = TRUE)
      } else {
        cli::cli_alert_warning("To use {.fn get_wd_here}, please install {.pkg rstudioapi}.")
        return(invisible(NULL))
      }
    } else {
      cli::cli_alert_warning("To use {.fn get_wd_here}, please install {.pkg rstudioapi}.")
      return(invisible(NULL))
    }
  }

  dir_path <- .current_script_dir()
  if (is.null(dir_path)) return(invisible(NULL))
  if (!is.null(path)) {
    dir_path <- file.path(dir_path, path)
  }
  return(dir_path)
}
#' @export
#' @name utils_wd
open_wd_here <- function(path = get_wd_here()) {
  .fix_path_args()
  if (!requireNamespace("utils", quietly = TRUE)) {
    if (interactive()) {
      inst <- switch(menu(c("Yes", "No"),
                          title = cli::cli_alert_danger(
                            "Package {.pkg utils} is required but not installed.\nDo you want to install it now?"
                          )),
                     "yes", "no")
      if (inst == "yes") {
        cli::cli_alert_info("Installing {.pkg utils}...")
        install.packages("utils", quiet = TRUE)
      } else {
        cli::cli_alert_warning("To use {.fn open_wd_here}, please install {.pkg utils}.")
        return(invisible(NULL))
      }
    } else {
      cli::cli_alert_warning("To use {.fn open_wd_here}, please install {.pkg utils}.")
      return(invisible(NULL))
    }
  }

  if (is.null(path)) return(invisible(NULL))
  cli::cli_alert_info("Opening directory: {.path {path}}")
  utils::browseURL(url = path)
}
#' @export
#' @name utils_wd
open_wd <- function(path = getwd()) {
  .fix_path_args()
  if (!requireNamespace("utils", quietly = TRUE)) {
    if (interactive()) {
      inst <- switch(menu(c("Yes", "No"),
                          title = cli::cli_alert_danger(
                            "Package {.pkg utils} is required but not installed.\nDo you want to install it now?"
                          )),
                     "yes", "no")
      if (inst == "yes") {
        cli::cli_alert_info("Installing {.pkg utils}...")
        install.packages("utils", quiet = TRUE)
      } else {
        cli::cli_alert_warning("To use {.fn open_wd}, please install {.pkg utils}.")
        return(invisible(NULL))
      }
    } else {
      cli::cli_alert_warning("To use {.fn open_wd}, please install {.pkg utils}.")
      return(invisible(NULL))
    }
  }

  cli::cli_alert_info("Opening directory: {.path {path}}")
  utils::browseURL(url = path)
}


parse_formula <- function(formula, valid_indices) {
  eval(parse(text = sprintf("function(%s) %s", paste0(toupper(names(valid_indices)), collapse = ", "), formula)))
}
used_layers <- function(indices, formula) {
  formula_lower <- tolower(formula)
  vars_extracted <- unique(unlist(regmatches(formula_lower, gregexpr("[a-z]+", formula_lower))))
  used_names <- names(indices)[names(indices) %in% vars_extracted & !is.na(indices)]
  as.numeric(indices[used_names])
}
unavailable_layers <- function(indices, formula) {
  formula_lower <- tolower(formula)
  vars_extracted <- unique(unlist(regmatches(formula_lower, gregexpr("[a-z]+", formula_lower))))
  used_names <- names(indices)[names(indices) %in% vars_extracted & is.na(indices)]
  which(names(indices) %in% used_names)
}
compute_outsize <- function(pct) {
  if (length(pct) == 1) {
    pct <- rep(pct, 2)
  }
  outsize <- NULL
  for (i in seq_along(pct)) {
    outsize[i] <- paste0(pct[[i]], "%")
  }
  return(outsize)
}

add_missing_columns <- function(data) {
  if(inherits(data, "data.frame")){
    data <- data %>%
      mutate(
        unique_id = if (!"unique_id" %in% names(data)) dplyr::row_number() else unique_id,
        block = if (!"block" %in% names(data)) "B01" else block,
        plot_id = if (!"plot_id" %in% names(data)) paste0("P", leading_zeros(unique_id, 4)) else plot_id,
        row = if (!"row" %in% names(data)) 1 else row,
        column = if (!"column" %in% names(data)) 1 else column,
        .before = 1
      )
  }
  return(data)
}

check_and_install_package <- function(pkg, reason = NULL) {
  if (!requireNamespace(pkg, quietly = TRUE)) {

    # Mensagem personalizada com ou sem razão
    pkg_msg <- if (!is.null(reason)) {
      cli::cli_alert_danger("Package {.pkg {pkg}} is required to {reason}, but it is not installed.")
    } else {
      cli::cli_alert_danger("Package {.pkg {pkg}} is required but not installed.")
    }

    if (interactive()) {
      inst <- menu(
        choices = c("Yes", "No"),
        title = paste0("Do you want to install {.pkg ", pkg, "} now?")
      )

      if (inst == 1) {
        cli::cli_alert_info("Installing {.pkg {pkg}}...")
        install.packages(pkg, quiet = TRUE)

        if (requireNamespace(pkg, quietly = TRUE)) {
          cli::cli_alert_success("Package {.pkg {pkg}} successfully installed.")
        } else {
          cli::cli_abort("Installation of {.pkg {pkg}} failed. Please try again manually.")
        }

      } else {
        cli::cli_alert_warning("You chose not to install {.pkg {pkg}}. The feature requiring it will not be available.")
      }

    } else {
      # Modo não interativo: erro direto
      cli::cli_abort(c(
        "!" = "Package {.pkg {pkg}} is required{if (!is.null(reason)) paste0(' to ', reason)}.",
        "i" = "Please install it manually with {.code install.packages('{pkg}')}"
      ))
    }
  }
}


#' Generate Version 7 UUIDs or Random UUIDs
#'
#' This function generates one or more UUIDs (Universally Unique Identifiers).
#' By default, it generates Version 7 UUIDs, which are time-ordered and suitable
#' for use cases requiring efficient indexing and sorting by creation time.
#' Alternatively, random Version 4 UUIDs can be generated by setting `usetime = FALSE`.
#'
#' @param n Integer. Number of UUIDs to generate. Default is `1`.
#' @param uppercase Logical. If `TRUE`, the generated UUIDs are returned in uppercase letters. Default is `FALSE`.
#' @param usetime Logical. If `TRUE`, generates Version 7 UUIDs using the current timestamp.
#' If `FALSE`, generates random Version 4 UUIDs. Default is `FALSE`.
#'
#' @details
#' - **Version 7 UUIDs**: These are time-ordered UUIDs based on the current timestamp in milliseconds
#' since the Unix epoch (`1970-01-01 00:00:00 UTC`). They are ideal for scenarios requiring
#' chronological sorting or indexing.
#' - **Version 4 UUIDs**: These are randomly generated UUIDs that do not depend on time,
#' ensuring uniqueness through random hexadecimal values.
#'
#' @return A character vector of UUIDs of length `n`.
#'
#' @export
#' @examples
#' library(pliman)
#' # Generate a single UUID
#' uuid()
#'
#' # Generate 5 UUIDs in uppercase
#' uuid(n = 3, uppercase = TRUE)
#'
#' # Generate two random UUIDs
#' uuid(n = 2, usetime = FALSE)
#'
uuid <- function(n = 1,
                 uppercase = FALSE,
                 usetime = FALSE){
  uuidhelp <- function(){
    hex_digits <- c(0:9, letters[1:6])

    uuid <- paste0(
      paste0(sample(hex_digits, 8, replace = TRUE), collapse = ""),
      "-",
      paste0(sample(hex_digits, 4, replace = TRUE), collapse = ""),
      "-",
      "4", paste0(sample(hex_digits, 3, replace = TRUE), collapse = ""), # Version 4 UUID
      "-",
      sample(c("8", "9", "a", "b"), 1), paste0(sample(hex_digits, 3, replace = TRUE), collapse = ""), # Variant
      "-",
      paste0(sample(hex_digits, 12, replace = TRUE), collapse = "")
    )
  }

  if(usetime){
    uuids <- replicate(n, uuid_v7())
  } else{
    uuids <- replicate(n, uuidhelp())
  }

  if(uppercase){
    uuids <- toupper(uuids)
  }
  return(uuids)
}



#' Compute Shannon Entropy
#'
#' This function calculates the Shannon entropy of a numeric vector.
#'
#' @param x A numeric vector containing the values for which entropy will be computed.
#'
#' @return A numeric value representing the entropy.
#' @export
#'
#' @examples
#' library(pliman)
#' x <- c(1, 2, 2, 3, 3, 3, 4, 4, 4, 4)
#' entropy(x)
entropy <- function(x){
  helper_entropy(x)
}

#' Extract UUID from filenames
#'
#' This function extracts a UUID (Universal Unique Identifier) from the
#' filename, using a regular expression that specifically identifies the
#' standard UUID format.
#'
#' @param filename A character vector containing filenames or strings
#' @return A character vector with extracted UUIDs (or NA if none found)
#' @export
#' @examples
#' library(pliman)
#' file <- "Grãos - contagem_f68bca60-c8cf-4272-9448-3f28891a97cd.jpg"
#' file2 <- "Grãos - contagem_f68bca60-c8cf-4272-9448-3f8891a97cd.jpg"
#' get_uuid(file)
get_uuid <- function(filename) {
  .fix_path_args()
  patterns <- "[a-fA-F0-9]{8}-[a-fA-F0-9]{4}-[a-fA-F0-9]{4}-[a-fA-F0-9]{4}-[a-fA-F0-9]{12}"
  uuidtext <- regmatches(filename, regexpr(patterns, filename))
  texts <- unname(
    sapply(filename, function(x){
      val <- regmatches(x, regexpr(patterns, x))
      if(length(val) > 0){
        val
      } else{
        NA
      }
    })
  )
  no_uuid_idx <- which(is.na(texts))
  if (length(no_uuid_idx) > 0) {
    cli::cli_warn("No UUID found in {length(no_uuid_idx)} entr{?y/ies} ({.val {filename[no_uuid_idx]}})")
  }
  return(texts)
}


#' Model performance statistics
#'
#' Computes several statistics to evaluate the agreement and accuracy between
#' observed (real) and predicted values. It includes Lin's Concordance
#' Correlation Coefficient (CCC), Pearson's correlation, Willmott's index of
#' agreement, and error metrics like RMSE and Bias.
#'
#' @details
#' The function evaluates model performance through different lenses:
#' * **Precision**: Pearson's `r` and `r2` measure how well the predicted values
#' follow a linear relationship with the observed values.
#' * **Accuracy/Agreement**: `ccc` and `d` measure how close the predictions
#' are to the 1:1 line (perfect agreement).
#' * **Error magnitude**: `rmse`, `mae`, and `rrmse` quantify the average
#' deviation in absolute and relative terms.
#' * **Directional Bias**: `bias` indicates if the model consistently overestimates
#' (positive) or underestimates (negative) the real values.
#'
#' Lin's CCC is defined as:
#' \deqn{\rho_c = \frac{2 \cdot \text{Cov}(x, y)}{\text{Var}(x) + \text{Var}(y) + (\bar{x} - \bar{y})^2}}
#'
#' Willmott's index of agreement (d) is defined as:
#' \deqn{d = 1 - \frac{\sum (y - x)^2}{\sum (|y - \bar{x}| + |x - \bar{x}|)^2}}
#'
#' @param data A data frame or a grouped data frame (`grouped_df`).
#' @param real The column containing the observed/reference values.
#' @param predito The column containing the predicted/estimated values.
#' @param na.rm Logical. Should missing values (`NA`) be removed before computing the metrics? Defaults to `TRUE`.
#'
#' @return A data frame with the following columns:
#' * `r`: Pearson correlation coefficient.
#' * `r2`: Coefficient of determination (R-squared).
#' * `ccc`: Lin's Concordance Correlation Coefficient.
#' * `d`: Willmott's Index of Agreement.
#' * `rmse`: Root Mean Squared Error.
#' * `rrmse`: Relative Root Mean Squared Error (%).
#' * `mae`: Mean Absolute Error.
#' * `bias`: Mean bias error.
#'
#' @export
#' @examples
#' library(dplyr)
#' library(pliman)
#' df <- data.frame(
#'   group = rep(c("A", "B"), each = 5),
#'   real = c(1:4, NA, 2:6),
#'   predicted = c(1.1, 2, NA, 4.1, 5, 2.2, 3.1, 4, 4.8, 6.1)
#' )
#'
#' # Without grouping (NA values handled automatically)
#' ccc(df, real, predicted)
#'
#' # With grouping
#' df |>
#'   group_by(group) |>
#'   ccc(real, predicted)
#'
ccc <- function(data, real, predito, na.rm = TRUE) {
  .fix_path_args()
  if (dplyr::is.grouped_df(data)) {
    data |>
      dplyr::group_modify(~ccc(.x, {{real}}, {{predito}}, na.rm = na.rm)) |>
      dplyr::ungroup()
  } else {
    x <- data |> dplyr::select({{real}}) |> dplyr::pull()
    y <- data |> dplyr::select({{predito}}) |> dplyr::pull()

    if (isTRUE(na.rm)) {
      valid <- !is.na(x) & !is.na(y)
      x <- x[valid]
      y <- y[valid]
    } else if (any(is.na(x)) || any(is.na(y))) {
      return(data.frame(
        r = NA_real_,
        r2 = NA_real_,
        ccc = NA_real_,
        d = NA_real_,
        rmse = NA_real_,
        rrmse = NA_real_,
        mae = NA_real_,
        bias = NA_real_
      ))
    }

    n <- length(x)
    if (n < 2L) {
      return(data.frame(
        r = NA_real_,
        r2 = NA_real_,
        ccc = NA_real_,
        d = NA_real_,
        rmse = NA_real_,
        rrmse = NA_real_,
        mae = NA_real_,
        bias = NA_real_
      ))
    }

    mean_x <- mean(x)
    mean_y <- mean(y)
    var_x  <- var(x)
    var_y  <- var(y)
    cov_xy <- cov(x, y)

    # Métricas Base
    sd_prod <- sqrt(var_x) * sqrt(var_y)
    r <- if (!is.na(sd_prod) && sd_prod > 0) cov_xy / sd_prod else NA_real_
    rmse <- sqrt(mean((x - y)^2))
    denom_ccc <- var_x + var_y + (mean_x - mean_y)^2
    ccc_val <- if (!is.na(denom_ccc) && denom_ccc > 0) (2 * cov_xy) / denom_ccc else NA_real_

    # Novas Métricas
    bias <- mean(y - x)
    mae <- mean(abs(y - x))
    fit_lm <- tryCatch(lm(y ~ x), error = function(e) NULL)
    r_2 <- if (!is.null(fit_lm)) summary(fit_lm)$r.squared else NA_real_

    # Índice de concordância de Willmott (d)
    denom_d <- sum((abs(y - mean_x) + abs(x - mean_x))^2)
    d <- if (!is.na(denom_d) && denom_d > 0) 1 - (sum((y - x)^2) / denom_d) else NA_real_

    # Erro relativo (%)
    rrmse <- if (!is.na(mean_x) && mean_x != 0) (rmse / mean_x) * 100 else NA_real_

    return(data.frame(
      r = r,
      r2 = r_2,
      ccc = ccc_val,
      d = d,
      rmse = rmse,
      rrmse = rrmse,
      mae = mae,
      bias = bias
    ))
  }
}

trunc_path <- function(path, max_chars = 100, sep = "...") {
  n <- nchar(path)
  if (n <= max_chars) return(path)
  # allocate half the remaining length to prefix/suffix
  half <- floor((max_chars - nchar(sep)) / 2)
  paste0(
    substr(path, 1, half),
    sep,
    substr(path, n - half + 1, n)
  )
}

#' Clear cached files created by pliman
#'
#' @description
#' Deletes cached `.rds` files used by functions such as [object_scatter()].
#' You can either remove the entire cache directory or only files older
#' than a given number of days.
#'
#' @param all Logical. If `TRUE` (default), deletes the entire cache directory.
#' @param days Integer (optional). If provided, removes only files older than
#'   `days`. Ignored if `all = TRUE`.
#'
#' @return Invisibly returns `TRUE` if the operation was successful.
#'
#' @export
#' @examplesIf interactive()
#' # Clear everything
#' clear_pliman_cache()
#'
#' # Clear only files older than 7 days
#' clear_pliman_cache(all = FALSE, days = 7)
#'
clear_pliman_cache <- function(all = TRUE, days = NULL) {
  cache_dir <- tools::R_user_dir("plimanshiny", which = "config")

  if (!dir.exists(cache_dir)) {
    cli::cli_alert_info("Cache directory does not exist: {.path {cache_dir}}")
    return(invisible(FALSE))
  }

  if (isTRUE(all)) {
    unlink(tools::R_user_dir("plimanshiny", which = "config"), recursive = TRUE, force = TRUE)
    cli::cli_alert_success("All cached files have been removed from {.path {cache_dir}}")
  } else if (!is.null(days)) {
    files <- list.files(cache_dir, full.names = TRUE)
    info  <- file.info(files)
    old_files <- rownames(info[info$mtime < Sys.time() - days*24*60*60, ])
    unlink(old_files, force = TRUE)
    cli::cli_alert_success("Removed {length(old_files)} files older than {days} days from {.path {cache_dir}}")
  } else {
    cli::cli_alert_warning("No action taken. Use {.code all = TRUE} or set {.code days}.")
  }

  invisible(TRUE)
}
# Moore-Penrose inverse using base R
mpinv <- function(A, tol = .Machine$double.eps) {
  svdA <- svd(A)
  d <- svdA$d
  d_inv <- ifelse(d > tol * max(d), 1 / d, 0)
  Aplus <- svdA$v %*% (diag(d_inv, length(d_inv))) %*% t(svdA$u)
  return(Aplus)
}
create_poly_matrix <- function(df, model = "cubic") {
  df <- as.data.frame(df)
  R <- df$R
  G <- df$G
  B <- df$B
  if (model == "cubic") {
    # Modelo cúbico de 9 termos (sem interação)
    poly_matrix <- cbind(
      R, G, B,
      R^2, G^2, B^2,
      R^3, G^3, B^3
    )
    colnames(poly_matrix) <- c("R", "G", "B", "R2", "G2", "B2", "R3", "G3", "B3")
  } else if (model == "root_polynomial") {
    # Modelo de 20 termos (com interações)
    # 1 (Intercept) é adicionado para o ajuste
    poly_matrix <- cbind(
      Intercept = 1,
      R, G, B,
      R*G, R*B, G*B,
      R^2, G^2, B^2,
      R^3, G^3, B^3,
      (R^2)*G, (R^2)*B,
      (G^2)*R, (G^2)*B,
      (B^2)*R, (B^2)*G,
      R*G*B
    )
    # Nomes de colunas para clareza
    colnames(poly_matrix) <- c(
      "Int", "R", "G", "B", "RG", "RB", "GB", "R2", "G2", "B2",
      "R3", "G3", "B3", "R2G", "R2B", "G2R", "G2B", "B2R", "B2G", "RGB"
    )
  } else {
    stop("Model '", model, "' is not accepted. Use 'cubic' or 'root_polynomial'.")
  }
  return(poly_matrix)
}

#' @keywords internal
.open_plot_device <- function(save = FALSE,
                              file_name = NULL,
                              width = NULL,
                              height = NULL,
                              dpi = 300,
                              default_name = "plot.png",
                              default_w = 8,
                              default_h = 6) {
  should_save <- isTRUE(save) || (!is.null(file_name) && nzchar(file_name))
  if (!should_save) {
    return(NULL)
  }

  if (is.null(file_name) || !nzchar(file_name)) {
    file_name <- default_name
  }

  out_dir <- dirname(file_name)
  if (!dir.exists(out_dir) && nzchar(out_dir) && out_dir != ".") {
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  }

  if (is.null(width)) width <- default_w
  if (is.null(height)) height <- default_h
  if (is.null(dpi) || is.na(dpi) || dpi <= 0) dpi <- 300

  ext <- tolower(tools::file_ext(file_name))
  if (!nzchar(ext)) {
    ext <- "png"
    file_name <- paste0(file_name, ".png")
  }

  if (ext %in% c("pdf", "svg", "ps")) {
    units <- "in"
    w_in <- if (width > 50) width / dpi else width
    h_in <- if (height > 50) height / dpi else height
    if (ext == "pdf") {
      grDevices::pdf(file = file_name, width = w_in, height = h_in)
    } else if (ext == "svg") {
      grDevices::svg(filename = file_name, width = w_in, height = h_in)
    } else {
      grDevices::postscript(file = file_name, width = w_in, height = h_in)
    }
  } else {
    units <- if (width > 50 || height > 50) "px" else "in"
    if (ext == "png") {
      grDevices::png(filename = file_name, width = width, height = height, units = units, res = dpi)
    } else if (ext %in% c("jpg", "jpeg")) {
      grDevices::jpeg(filename = file_name, width = width, height = height, units = units, res = dpi, quality = 95)
    } else if (ext %in% c("tif", "tiff")) {
      grDevices::tiff(filename = file_name, width = width, height = height, units = units, res = dpi, compression = "lzw")
    } else {
      grDevices::png(filename = file_name, width = width, height = height, units = units, res = dpi)
    }
  }

  return(list(
    active = TRUE,
    file_name = file_name,
    width = width,
    height = height,
    units = units,
    dpi = dpi
  ))
}

#' @keywords internal
.close_plot_device <- function(dev_info) {
  if (!is.null(dev_info) && isTRUE(dev_info$active)) {
    if (grDevices::dev.cur() > 1L) {
      grDevices::dev.off()
    }
    cli::cli_alert_success("Plot saved to {.path {dev_info$file_name}} ({dev_info$width}x{dev_info$height} {dev_info$units} at {dev_info$dpi} DPI)")
  }
}
