// Helpers for the first-plane (foreground) detection filter of video_detect_dl():
// a normalised NCHW tensor straight from an RGB frame buffer (dim c(3, w, h)) for
// Depth Anything, and the median depth inside the central part of each box.

#include <Rcpp.h>
#include <algorithm>
#include <vector>
#include <cmath>

//' NCHW tensor of an RGB frame buffer resized to out_w x out_h (internal)
//'
//' Bilinear resampling of a raw RGB buffer with dim c(3, w, h), scaled to the 0-1 range
//' and normalised with `mean` / `sd`. Planes are R, G, B, each with x fastest.
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector frame_nchw_cpp(Rcpp::RawVector bm, int out_w, int out_h,
                                   Rcpp::NumericVector mean, Rcpp::NumericVector sd) {
  SEXP dim_attr = bm.attr("dim");
  if (Rf_isNull(dim_attr) || Rf_length(dim_attr) < 3) Rcpp::stop("Frame buffer must have dim c(3, w, h).");
  Rcpp::IntegerVector dims(dim_attr);
  const int w = dims[1];
  const int h = dims[2];
  if (out_w < 1 || out_h < 1) Rcpp::stop("Invalid output size.");
  const unsigned char* p = RAW(bm);
  const size_t plane = (size_t)out_w * (size_t)out_h;
  Rcpp::NumericVector out(3 * plane);
  double* o = REAL(out);
  const double m[3] = {mean[0], mean[1], mean[2]};
  const double s[3] = {sd[0], sd[1], sd[2]};
  const double sx = (double)w / out_w, sy = (double)h / out_h;
  for (int oy = 0; oy < out_h; ++oy) {
    double fy = (oy + 0.5) * sy - 0.5;
    if (fy < 0) fy = 0;
    int y0 = std::min((int)fy, h - 1);
    int y1 = std::min(y0 + 1, h - 1);
    double wy = fy - y0;
    for (int ox = 0; ox < out_w; ++ox) {
      double fx = (ox + 0.5) * sx - 0.5;
      if (fx < 0) fx = 0;
      int x0 = std::min((int)fx, w - 1);
      int x1 = std::min(x0 + 1, w - 1);
      double wx = fx - x0;
      const unsigned char* a = p + 3 * ((size_t)y0 * w + x0);
      const unsigned char* b = p + 3 * ((size_t)y0 * w + x1);
      const unsigned char* c = p + 3 * ((size_t)y1 * w + x0);
      const unsigned char* d = p + 3 * ((size_t)y1 * w + x1);
      const size_t idx = (size_t)oy * out_w + ox;
      for (int k = 0; k < 3; ++k) {
        double v = (1 - wy) * ((1 - wx) * a[k] + wx * b[k]) + wy * ((1 - wx) * c[k] + wx * d[k]);
        o[k * plane + idx] = (v / 255.0 - m[k]) / s[k];
      }
    }
  }
  return out;
}

//' Median of a depth map inside the central part of each box (internal)
//'
//' `depth` is x-first (rows = x) at `scale` times the frame resolution. Boxes are in
//' frame pixels; only the central `frac` of each side is used, so the background
//' visible at the corners of a box does not bias its depth.
//' @noRd
// [[Rcpp::export]]
Rcpp::NumericVector box_center_median_cpp(Rcpp::NumericMatrix depth, Rcpp::NumericMatrix boxes,
                                          double scale, double frac = 0.5) {
  const int W = depth.nrow(), H = depth.ncol();
  const int n = boxes.nrow();
  Rcpp::NumericVector out(n, NA_REAL);
  std::vector<double> buf;
  const double cut = (1.0 - frac) / 2.0;
  for (int i = 0; i < n; ++i) {
    double x1 = boxes(i, 0), y1 = boxes(i, 1), x2 = boxes(i, 2), y2 = boxes(i, 3);
    double bw = x2 - x1, bh = y2 - y1;
    int ix1 = (int)std::floor((x1 + cut * bw) * scale);
    int ix2 = (int)std::ceil((x2 - cut * bw) * scale);
    int iy1 = (int)std::floor((y1 + cut * bh) * scale);
    int iy2 = (int)std::ceil((y2 - cut * bh) * scale);
    ix1 = std::max(0, std::min(ix1, W - 1)); ix2 = std::max(ix1 + 1, std::min(ix2, W));
    iy1 = std::max(0, std::min(iy1, H - 1)); iy2 = std::max(iy1 + 1, std::min(iy2, H));
    buf.clear();
    for (int y = iy1; y < iy2; ++y)
      for (int x = ix1; x < ix2; ++x) {
        double v = depth(x, y);
        if (std::isfinite(v)) buf.push_back(v);
      }
    if (buf.empty()) continue;
    size_t mid = buf.size() / 2;
    std::nth_element(buf.begin(), buf.begin() + mid, buf.end());
    out[i] = buf[mid];
  }
  return out;
}

//' Paint a depth map into an RGB frame buffer (internal)
//'
//' Replaces, in place, the region `x0, y0, rw, rh` of the frame buffer `bm`
//' (dim c(3, w, h)) by the colour-mapped `depth` (x-first, bilinear upsampling).
//' Values are scaled linearly from `lo` (first colour of `lut`) to `hi` (last colour);
//' `lut` is a raw vector of RGB triplets. `alpha` blends the colour over the frame
//' (1 = depth only). Pixels outside the region are multiplied by `dim_outside`.
//' @noRd
// [[Rcpp::export]]
void depth_paint_rgb_cpp(Rcpp::RawVector bm, Rcpp::NumericMatrix depth,
                         int x0, int y0, int rw, int rh,
                         Rcpp::RawVector lut, double lo, double hi,
                         double alpha = 1.0, double dim_outside = 0.35) {
  SEXP dim_attr = bm.attr("dim");
  if (Rf_isNull(dim_attr) || Rf_length(dim_attr) < 3) Rcpp::stop("Frame buffer must have dim c(3, w, h).");
  Rcpp::IntegerVector dims(dim_attr);
  const int w = dims[1], h = dims[2];
  const int DW = depth.nrow(), DH = depth.ncol();
  const int nl = lut.size() / 3;
  if (nl < 2 || DW < 1 || DH < 1) return;
  unsigned char* p = RAW(bm);
  const unsigned char* L = RAW(lut);
  const double* D = REAL(depth);
  x0 = std::max(0, x0); y0 = std::max(0, y0);
  const int x1 = std::min(w, x0 + rw), y1 = std::min(h, y0 + rh);
  if (alpha < 0) alpha = 0;
  if (alpha > 1) alpha = 1;
  const double span = (hi > lo) ? (hi - lo) : 1.0;
  const double sx = (double)DW / std::max(1, rw), sy = (double)DH / std::max(1, rh);
  const bool dim_out = dim_outside < 1.0;
  for (int y = 0; y < h; ++y) {
    const bool row_in = (y >= y0 && y < y1);
    double fy = 0; int dy0 = 0, dy1 = 0; double wy = 0;
    if (row_in) {
      fy = (y - y0 + 0.5) * sy - 0.5;
      if (fy < 0) fy = 0;
      dy0 = std::min((int)fy, DH - 1);
      dy1 = std::min(dy0 + 1, DH - 1);
      wy = fy - dy0;
    }
    unsigned char* row = p + 3 * (size_t)y * w;
    for (int x = 0; x < w; ++x) {
      unsigned char* px = row + 3 * x;
      if (!row_in || x < x0 || x >= x1) {
        if (dim_out) for (int k = 0; k < 3; ++k) px[k] = (unsigned char)(px[k] * dim_outside);
        continue;
      }
      double fx = (x - x0 + 0.5) * sx - 0.5;
      if (fx < 0) fx = 0;
      const int dx0 = std::min((int)fx, DW - 1);
      const int dx1 = std::min(dx0 + 1, DW - 1);
      const double wx = fx - dx0;
      const double a = D[dx0 + (size_t)dy0 * DW], b = D[dx1 + (size_t)dy0 * DW];
      const double c = D[dx0 + (size_t)dy1 * DW], d = D[dx1 + (size_t)dy1 * DW];
      double v = (1 - wy) * ((1 - wx) * a + wx * b) + wy * ((1 - wx) * c + wx * d);
      if (!std::isfinite(v)) v = lo;
      double t = (v - lo) / span;
      if (t < 0) t = 0;
      if (t > 1) t = 1;
      const int li = (int)std::lround(t * (nl - 1));
      const unsigned char* col = L + 3 * li;
      if (alpha >= 1.0) {
        px[0] = col[0]; px[1] = col[1]; px[2] = col[2];
      } else {
        for (int k = 0; k < 3; ++k) px[k] = (unsigned char)std::lround(alpha * col[k] + (1 - alpha) * px[k]);
      }
    }
  }
}
