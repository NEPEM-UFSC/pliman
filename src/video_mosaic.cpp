// Helpers for video_mosaic(): grayscale reduction of RGB frame buffers (dim c(3, w, h))
// used to estimate the motion between consecutive frames by phase correlation.

#include <Rcpp.h>
#include <algorithm>

//' Downscaled grayscale copy of an RGB frame buffer (internal)
//'
//' Averages `factor x factor` blocks of the luminance of a raw RGB buffer with
//' dim c(3, w, h). Returns a numeric matrix with h / factor rows (y) and
//' w / factor columns (x). With `transpose = TRUE` rows are x and columns are y.
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericMatrix frame_gray_downscale_cpp(Rcpp::RawVector bm, int factor = 4,
                                             bool transpose = false) {
  SEXP dim_attr = bm.attr("dim");
  if (Rf_isNull(dim_attr) || Rf_length(dim_attr) < 3) Rcpp::stop("Frame buffer must have dim c(3, w, h).");
  Rcpp::IntegerVector dims(dim_attr);
  const int w = dims[1];
  const int h = dims[2];
  const int k = std::max(1, factor);
  const int ow = std::max(1, w / k);
  const int oh = std::max(1, h / k);
  const unsigned char* p = RAW(bm);
  Rcpp::NumericMatrix out(transpose ? ow : oh, transpose ? oh : ow);
  const double norm = 1.0 / (255.0 * k * k);
  for (int by = 0; by < oh; ++by) {
    for (int bx = 0; bx < ow; ++bx) {
      double acc = 0.0;
      for (int yy = by * k; yy < by * k + k; ++yy) {
        const unsigned char* row = p + 3 * ((size_t)yy * w + (size_t)bx * k);
        for (int xx = 0; xx < k; ++xx) {
          acc += 0.299 * row[3 * xx] + 0.587 * row[3 * xx + 1] + 0.114 * row[3 * xx + 2];
        }
      }
      if (transpose) out(bx, by) = acc * norm; else out(by, bx) = acc * norm;
    }
  }
  return out;
}
