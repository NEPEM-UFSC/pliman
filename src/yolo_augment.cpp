// [[Rcpp::depends(Rcpp)]]
// [[Rcpp::plugins(openmp)]]
// [[Rcpp::plugins(cpp17)]]

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>
#ifdef _OPENMP
  #include <omp.h>
#endif

using namespace Rcpp;

namespace {

inline void parse_img_dims(SEXP img_sexp, int& W, int& H, int& nch, const char* fn) {
  RObject obj(img_sexp);
  if (!obj.hasAttribute("dim")) {
    Rcpp::stop("%s: input must be a 2D matrix or 3D array.", fn);
  }
  IntegerVector dims = obj.attr("dim");
  if (dims.size() == 2) {
    W = dims[0]; H = dims[1]; nch = 1;
  } else if (dims.size() == 3) {
    W = dims[0]; H = dims[1]; nch = dims[2];
  } else {
    Rcpp::stop("%s: input must be a 2D matrix or 3D array.", fn);
  }
}

template <int RTYPE>
SEXP do_bgr_swap(SEXP img_sexp, int W, int H, int nch) {
  typedef typename Rcpp::Vector<RTYPE> VecType;
  typedef typename VecType::stored_type T;

  VecType src_v(img_sexp);
  if (nch < 3) return Rcpp::clone(src_v);

  const std::ptrdiff_t plane = static_cast<std::ptrdiff_t>(W) * H;
  VecType out = Rcpp::no_init(src_v.size());

  const T* __restrict__ src = src_v.begin();
  T*       __restrict__ dst = out.begin();

#ifdef _OPENMP
  #pragma omp parallel for schedule(static)
#endif
  for (int ch = 0; ch < nch; ++ch) {
    int src_ch = ch;
    if (ch == 0) src_ch = 2;
    else if (ch == 2) src_ch = 0;
    std::memcpy(
      dst + static_cast<std::ptrdiff_t>(ch) * plane,
      src + static_cast<std::ptrdiff_t>(src_ch) * plane,
      static_cast<std::size_t>(plane) * sizeof(T)
    );
  }

  IntegerVector dims = src_v.attr("dim");
  out.attr("dim") = Rcpp::clone(dims);
  return out;
}

struct ImgPtr {
  int type;
  double scale_div;
  const Rbyte* raw_p;
  const double* real_p;
  const int* int_p;
};

inline ImgPtr extract_img_ptr(SEXP sexp, const char* fn) {
  ImgPtr ip{TYPEOF(sexp), 1.0, nullptr, nullptr, nullptr};
  if (ip.type == RAWSXP) {
    ip.raw_p = RAW(sexp);
    ip.scale_div = 255.0;
  } else if (ip.type == REALSXP) {
    ip.real_p = REAL(sexp);
    const R_xlen_t n = Rf_xlength(sexp);
    const R_xlen_t step = std::max<R_xlen_t>(1, n / 256);
    for (R_xlen_t i = 0; i < n; i += step) {
      if (ip.real_p[i] > 1.5) { ip.scale_div = 255.0; break; }
    }
  } else if (ip.type == INTSXP) {
    ip.int_p = INTEGER(sexp);
    ip.scale_div = 255.0;
  } else {
    Rcpp::stop("%s: unsupported image data type.", fn);
  }
  return ip;
}

inline double read_ptr_pixel(const ImgPtr& ip, std::ptrdiff_t idx) {
  if (ip.raw_p)  return static_cast<double>(ip.raw_p[idx]) / 255.0;
  if (ip.real_p) return ip.real_p[idx] / ip.scale_div;
  if (ip.int_p)  return static_cast<double>(ip.int_p[idx]) / ip.scale_div;
  return 0.0;
}

struct YoloLine {
  int cid;
  std::vector<double> coords;
};

inline bool parse_yolo_line(const char* s, YoloLine& out) {
  out.coords.clear();
  const char* p = s;
  while (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n') ++p;
  if (*p == '\0') return false;

  char* endp = nullptr;
  double v0 = std::strtod(p, &endp);
  if (endp == p || !std::isfinite(v0)) return false;
  out.cid = static_cast<int>(v0);
  p = endp;

  while (*p != '\0') {
    while (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n') ++p;
    if (*p == '\0') break;
    double v = std::strtod(p, &endp);
    if (endp == p || !std::isfinite(v)) return false;
    out.coords.push_back(v);
    p = endp;
  }
  return out.coords.size() >= 4;
}

inline bool detect_pose_line(const YoloLine& yl, bool is_pose_task, bool task_known) {
  const size_t nc = yl.coords.size();
  if (nc <= 4 || (nc - 4) % 3 != 0) return false;
  if (task_known) return is_pose_task;
  for (size_t idx = 6; idx < nc; idx += 3) {
    double kv = yl.coords[idx];
    if (kv != 0.0 && kv != 1.0 && kv != 2.0) return false;
  }
  return true;
}

inline void append_fmt6(std::string& s, double v) {
  char buf[32];
  std::snprintf(buf, sizeof(buf), " %.6f", v);
  s += buf;
}

inline void append_int(std::string& s, int v) {
  s += ' ';
  s += std::to_string(v);
}

inline double poly_area_shoelace(const std::vector<double>& xs, const std::vector<double>& ys) {
  const size_t n = xs.size();
  if (n < 3) return 0.0;
  double acc = 0.0;
  for (size_t i = 0; i < n; ++i) {
    size_t j = (i + 1 == n) ? 0 : (i + 1);
    acc += xs[i] * ys[j] - xs[j] * ys[i];
  }
  return 0.5 * std::abs(acc);
}

template <typename InsideFn, typename IntersectFn>
inline void clip_edge_sh(const std::vector<double>& in_x,
                         const std::vector<double>& in_y,
                         std::vector<double>& out_x,
                         std::vector<double>& out_y,
                         InsideFn inside_fn,
                         IntersectFn intersect_fn) {
  out_x.clear();
  out_y.clear();
  const size_t n = in_x.size();
  if (n == 0) return;

  double sx = in_x[n - 1], sy = in_y[n - 1];
  bool s_in = inside_fn(sx, sy);
  for (size_t i = 0; i < n; ++i) {
    double ex = in_x[i], ey = in_y[i];
    bool e_in = inside_fn(ex, ey);
    if (e_in) {
      if (!s_in) {
        double ix, iy;
        intersect_fn(sx, sy, ex, ey, ix, iy);
        out_x.push_back(ix); out_y.push_back(iy);
      }
      out_x.push_back(ex); out_y.push_back(ey);
    } else if (s_in) {
      double ix, iy;
      intersect_fn(sx, sy, ex, ey, ix, iy);
      out_x.push_back(ix); out_y.push_back(iy);
    }
    sx = ex; sy = ey; s_in = e_in;
  }
}

inline void clip_poly_rect(const std::vector<double>& xs,
                           const std::vector<double>& ys,
                           double x1, double y1, double x2, double y2,
                           std::vector<double>& ox,
                           std::vector<double>& oy) {
  std::vector<double> ax, ay, bx, by;
  // Left: x >= x1
  clip_edge_sh(xs, ys, ax, ay,
    [x1](double x, double) { return x >= x1; },
    [x1](double x0, double y0, double x3, double y3, double& ix, double& iy) {
      double dx = x3 - x0;
      double t = (std::abs(dx) < 1e-12) ? 0.0 : (x1 - x0) / dx;
      ix = x1; iy = y0 + t * (y3 - y0);
    });
  // Right: x <= x2
  clip_edge_sh(ax, ay, bx, by,
    [x2](double x, double) { return x <= x2; },
    [x2](double x0, double y0, double x3, double y3, double& ix, double& iy) {
      double dx = x3 - x0;
      double t = (std::abs(dx) < 1e-12) ? 0.0 : (x2 - x0) / dx;
      ix = x2; iy = y0 + t * (y3 - y0);
    });
  // Top: y >= y1
  clip_edge_sh(bx, by, ax, ay,
    [y1](double, double y) { return y >= y1; },
    [y1](double x0, double y0, double x3, double y3, double& ix, double& iy) {
      double dy = y3 - y0;
      double t = (std::abs(dy) < 1e-12) ? 0.0 : (y1 - y0) / dy;
      ix = x0 + t * (x3 - x0); iy = y1;
    });
  // Bottom: y <= y2
  clip_edge_sh(ax, ay, ox, oy,
    [y2](double, double y) { return y <= y2; },
    [y2](double x0, double y0, double x3, double y3, double& ix, double& iy) {
      double dy = y3 - y0;
      double t = (std::abs(dy) < 1e-12) ? 0.0 : (y2 - y0) / dy;
      ix = x0 + t * (x3 - x0); iy = y2;
    });
}

} // namespace

// [[Rcpp::export]]
SEXP bgr_swap_cpp(SEXP img_sexp) {
  int W = 0, H = 0, nch = 1;
  parse_img_dims(img_sexp, W, H, nch, "bgr_swap_cpp");

  if (TYPEOF(img_sexp) == RAWSXP) {
    return do_bgr_swap<RAWSXP>(img_sexp, W, H, nch);
  } else if (TYPEOF(img_sexp) == REALSXP) {
    return do_bgr_swap<REALSXP>(img_sexp, W, H, nch);
  } else if (TYPEOF(img_sexp) == INTSXP) {
    return do_bgr_swap<INTSXP>(img_sexp, W, H, nch);
  } else {
    Rcpp::stop("bgr_swap_cpp: unsupported input type.");
    return R_NilValue;
  }
}

// [[Rcpp::export]]
NumericVector mixup_images_cpp(SEXP img1_sexp, SEXP img2_sexp, double lam = 0.5) {
  int W1 = 0, H1 = 0, c1 = 1;
  int W2 = 0, H2 = 0, c2 = 1;
  parse_img_dims(img1_sexp, W1, H1, c1, "mixup_images_cpp");
  parse_img_dims(img2_sexp, W2, H2, c2, "mixup_images_cpp");

  if (W1 != W2 || H1 != H2) {
    Rcpp::stop("mixup_images_cpp: image dimensions must match.");
  }

  const ImgPtr p1 = extract_img_ptr(img1_sexp, "mixup_images_cpp");
  const ImgPtr p2 = extract_img_ptr(img2_sexp, "mixup_images_cpp");
  const double w1 = lam;
  const double w2 = 1.0 - lam;
  const std::ptrdiff_t plane = static_cast<std::ptrdiff_t>(W1) * H1;

  NumericVector out = Rcpp::no_init(plane * 3);
  double* __restrict__ dst = out.begin();

#ifdef _OPENMP
  #pragma omp parallel for schedule(static)
#endif
  for (int ch = 0; ch < 3; ++ch) {
    const int ch1 = (c1 == 1) ? 0 : std::min(ch, c1 - 1);
    const int ch2 = (c2 == 1) ? 0 : std::min(ch, c2 - 1);
    const std::ptrdiff_t off1 = static_cast<std::ptrdiff_t>(ch1) * plane;
    const std::ptrdiff_t off2 = static_cast<std::ptrdiff_t>(ch2) * plane;
    double* __restrict__ dp = dst + static_cast<std::ptrdiff_t>(ch) * plane;

    for (std::ptrdiff_t i = 0; i < plane; ++i) {
      double v = w1 * read_ptr_pixel(p1, off1 + i) +
                 w2 * read_ptr_pixel(p2, off2 + i);
      if (v < 0.0) v = 0.0;
      else if (v > 1.0) v = 1.0;
      dp[i] = v;
    }
  }

  out.attr("dim") = IntegerVector::create(W1, H1, 3);
  return out;
}

// [[Rcpp::export]]
NumericVector cutmix_paste_cpp(SEXP img1_sexp, SEXP img2_sexp,
                               int rx1, int rx2, int ry1, int ry2) {
  int W1 = 0, H1 = 0, c1 = 1;
  int W2 = 0, H2 = 0, c2 = 1;
  parse_img_dims(img1_sexp, W1, H1, c1, "cutmix_paste_cpp");
  parse_img_dims(img2_sexp, W2, H2, c2, "cutmix_paste_cpp");

  if (W1 != W2 || H1 != H2) {
    Rcpp::stop("cutmix_paste_cpp: image dimensions must match.");
  }

  const int x_lo = std::max(0, rx1 - 1);
  const int x_hi = std::min(W1 - 1, rx2 - 1);
  const int y_lo = std::max(0, ry1 - 1);
  const int y_hi = std::min(H1 - 1, ry2 - 1);

  const ImgPtr p1 = extract_img_ptr(img1_sexp, "cutmix_paste_cpp");
  const ImgPtr p2 = extract_img_ptr(img2_sexp, "cutmix_paste_cpp");
  const std::ptrdiff_t plane = static_cast<std::ptrdiff_t>(W1) * H1;

  NumericVector out = Rcpp::no_init(plane * 3);
  double* __restrict__ dst = out.begin();

#ifdef _OPENMP
  #pragma omp parallel for schedule(static)
#endif
  for (int ch = 0; ch < 3; ++ch) {
    const int ch1 = (c1 == 1) ? 0 : std::min(ch, c1 - 1);
    const int ch2 = (c2 == 1) ? 0 : std::min(ch, c2 - 1);
    const std::ptrdiff_t off1 = static_cast<std::ptrdiff_t>(ch1) * plane;
    const std::ptrdiff_t off2 = static_cast<std::ptrdiff_t>(ch2) * plane;
    double* __restrict__ dp = dst + static_cast<std::ptrdiff_t>(ch) * plane;

    for (std::ptrdiff_t i = 0; i < plane; ++i) {
      dp[i] = read_ptr_pixel(p1, off1 + i);
    }
    for (int y = y_lo; y <= y_hi; ++y) {
      const std::ptrdiff_t row_off = static_cast<std::ptrdiff_t>(y) * W1;
      for (int x = x_lo; x <= x_hi; ++x) {
        dp[row_off + x] = read_ptr_pixel(p2, off2 + row_off + x);
      }
    }
  }

  out.attr("dim") = IntegerVector::create(W1, H1, 3);
  return out;
}

// [[Rcpp::export]]
NumericVector apply_cutout_cpp(SEXP img_sexp,
                               NumericMatrix rects,
                               NumericVector fill_vals,
                               bool fill_noise = false,
                               int seed = 42) {
  int W = 0, H = 0, nch = 1;
  parse_img_dims(img_sexp, W, H, nch, "apply_cutout_cpp");
  const ImgPtr p = extract_img_ptr(img_sexp, "apply_cutout_cpp");
  const std::ptrdiff_t plane = static_cast<std::ptrdiff_t>(W) * H;

  NumericVector out = Rcpp::no_init(plane * nch);
  double* __restrict__ dst = out.begin();

#ifdef _OPENMP
  #pragma omp parallel for schedule(static)
#endif
  for (std::ptrdiff_t i = 0; i < plane * nch; ++i) {
    dst[i] = read_ptr_pixel(p, i);
  }

  std::mt19937 rng(static_cast<uint32_t>(seed));
  std::uniform_real_distribution<double> u01(0.0, 1.0);

  const int n_rects = rects.nrow();
  for (int r = 0; r < n_rects; ++r) {
    int x1 = std::max(0, std::min(W - 1, static_cast<int>(std::round(rects(r, 0))) - 1));
    int y1 = std::max(0, std::min(H - 1, static_cast<int>(std::round(rects(r, 1))) - 1));
    int x2 = std::max(0, std::min(W - 1, static_cast<int>(std::round(rects(r, 2))) - 1));
    int y2 = std::max(0, std::min(H - 1, static_cast<int>(std::round(rects(r, 3))) - 1));
    if (x2 < x1 || y2 < y1) continue;

    for (int ch = 0; ch < nch; ++ch) {
      double fv = (fill_vals.size() > ch) ? fill_vals[ch] : (fill_vals.size() > 0 ? fill_vals[0] : 0.0);
      double* __restrict__ dp = dst + static_cast<std::ptrdiff_t>(ch) * plane;
      for (int y = y1; y <= y2; ++y) {
        std::ptrdiff_t row_off = static_cast<std::ptrdiff_t>(y) * W;
        if (fill_noise) {
          for (int x = x1; x <= x2; ++x) dp[row_off + x] = u01(rng);
        } else {
          for (int x = x1; x <= x2; ++x) dp[row_off + x] = fv;
        }
      }
    }
  }

  RObject img_obj(img_sexp);
  IntegerVector orig_dims = img_obj.attr("dim");
  if (nch == 1 && orig_dims.size() == 2) {
    out.attr("dim") = IntegerVector::create(W, H);
  } else {
    out.attr("dim") = IntegerVector::create(W, H, nch);
  }
  return out;
}

// [[Rcpp::export]]
CharacterVector yolo_flip_labels_cpp(CharacterVector raw_lines,
                                     bool do_h = false,
                                     bool do_v = false,
                                     IntegerVector flip_idx = IntegerVector::create(),
                                     bool is_pose_task = false,
                                     bool task_known = false) {
  if (raw_lines.size() == 0 || (!do_h && !do_v)) return raw_lines;
  std::vector<std::string> out;
  out.reserve(raw_lines.size());
  YoloLine yl;

  for (int i = 0; i < raw_lines.size(); ++i) {
    if (raw_lines[i] == NA_STRING) continue;
    if (!parse_yolo_line(CHAR(raw_lines[i]), yl)) continue;

    const size_t nc = yl.coords.size();
    bool is_pose = detect_pose_line(yl, is_pose_task, task_known);

    if (is_pose && nc >= 7) {
      double xc = do_h ? (1.0 - yl.coords[0]) : yl.coords[0];
      double yc = do_v ? (1.0 - yl.coords[1]) : yl.coords[1];
      const int nk = static_cast<int>((nc - 4) / 3);
      std::vector<double> kx(nk), ky(nk);
      std::vector<int> kv(nk);
      for (int k = 0; k < nk; ++k) {
        double x = yl.coords[4 + k * 3 + 0];
        double y = yl.coords[4 + k * 3 + 1];
        int v = static_cast<int>(yl.coords[4 + k * 3 + 2]);
        if (v > 0) {
          if (do_h) x = 1.0 - x;
          if (do_v) y = 1.0 - y;
        }
        kx[k] = std::max(0.0, std::min(1.0, x));
        ky[k] = std::max(0.0, std::min(1.0, y));
        kv[k] = v;
      }
      std::string line = std::to_string(yl.cid);
      append_fmt6(line, xc);
      append_fmt6(line, yc);
      append_fmt6(line, yl.coords[2]);
      append_fmt6(line, yl.coords[3]);
      bool reorder = do_h && flip_idx.size() == nk;
      for (int k = 0; k < nk; ++k) {
        int src_k = reorder ? (flip_idx[k] - 1) : k;
        if (src_k < 0 || src_k >= nk) src_k = k;
        append_fmt6(line, kx[src_k]);
        append_fmt6(line, ky[src_k]);
        append_int(line, kv[src_k]);
      }
      out.push_back(std::move(line));
    } else if (nc == 4) {
      double xc = do_h ? (1.0 - yl.coords[0]) : yl.coords[0];
      double yc = do_v ? (1.0 - yl.coords[1]) : yl.coords[1];
      std::string line = std::to_string(yl.cid);
      append_fmt6(line, xc);
      append_fmt6(line, yc);
      append_fmt6(line, yl.coords[2]);
      append_fmt6(line, yl.coords[3]);
      out.push_back(std::move(line));
    } else {
      std::string line = std::to_string(yl.cid);
      const size_t npts = nc / 2;
      for (size_t k = 0; k < npts; ++k) {
        double x = do_h ? (1.0 - yl.coords[k * 2]) : yl.coords[k * 2];
        double y = do_v ? (1.0 - yl.coords[k * 2 + 1]) : yl.coords[k * 2 + 1];
        append_fmt6(line, x);
        append_fmt6(line, y);
      }
      out.push_back(std::move(line));
    }
  }

  CharacterVector res(out.size());
  for (size_t i = 0; i < out.size(); ++i) res[i] = out[i];
  return res;
}

// [[Rcpp::export]]
CharacterVector yolo_transform_labels_cpp(CharacterVector raw_lines,
                                          double W_src, double H_src,
                                          double W_dst, double H_dst,
                                          NumericMatrix M,
                                          double min_area = 0.0,
                                          bool clip_polys = false,
                                          bool is_pose_task = false,
                                          bool task_known = false) {
  if (raw_lines.size() == 0) return CharacterVector(0);

  const double m00 = M(0, 0), m01 = M(0, 1), m02 = M(0, 2);
  const double m10 = M(1, 0), m11 = M(1, 1), m12 = M(1, 2);
  const double m20 = M(2, 0), m21 = M(2, 1), m22 = M(2, 2);

  static double cos_ell[32];
  static double sin_ell[32];
  static bool ell_init = false;
  if (!ell_init) {
    const double two_pi_32 = 2.0 * M_PI / 32.0;
    for (int i = 0; i < 32; ++i) {
      cos_ell[i] = std::cos(i * two_pi_32);
      sin_ell[i] = std::sin(i * two_pi_32);
    }
    ell_init = true;
  }

  std::vector<std::string> out;
  out.reserve(raw_lines.size());
  YoloLine yl;
  std::vector<double> tx_v, ty_v, cl_x, cl_y;

  for (int i = 0; i < raw_lines.size(); ++i) {
    if (raw_lines[i] == NA_STRING) continue;
    if (!parse_yolo_line(CHAR(raw_lines[i]), yl)) continue;

    const size_t nc = yl.coords.size();
    bool is_pose = detect_pose_line(yl, is_pose_task, task_known);

    if (nc == 4 || (is_pose && nc >= 7)) {
      double cx = yl.coords[0] * W_src;
      double cy = yl.coords[1] * H_src;
      double rx = (yl.coords[2] * W_src) * 0.5;
      double ry = (yl.coords[3] * H_src) * 0.5;

      double bx1 = 1e18, bx2 = -1e18, by1 = 1e18, by2 = -1e18;
      int n_valid = 0;
      for (int e = 0; e < 32; ++e) {
        double px = cx + rx * cos_ell[e];
        double py = cy + ry * sin_ell[e];
        double tw = m20 * px + m21 * py + m22;
        if (tw <= 0.01) continue;
        double tx = (m00 * px + m01 * py + m02) / tw;
        double ty = (m10 * px + m11 * py + m12) / tw;
        if (tx < bx1) bx1 = tx;
        if (tx > bx2) bx2 = tx;
        if (ty < by1) by1 = ty;
        if (ty > by2) by2 = ty;
        ++n_valid;
      }
      if (n_valid == 0) continue;

      double cx1 = std::max(0.0, std::min(W_dst, bx1));
      double cx2 = std::max(0.0, std::min(W_dst, bx2));
      double cy1 = std::max(0.0, std::min(H_dst, by1));
      double cy2 = std::max(0.0, std::min(H_dst, by2));
      if ((cx2 - cx1) < 2.0 || (cy2 - cy1) < 2.0) continue;
      if (min_area > 0.0) {
        double full_a = std::max(1e-9, (bx2 - bx1) * (by2 - by1));
        if (((cx2 - cx1) * (cy2 - cy1)) / full_a < min_area) continue;
      }

      std::string line = std::to_string(yl.cid);
      append_fmt6(line, std::max(0.0, std::min(1.0, (cx1 + cx2) / (2.0 * W_dst))));
      append_fmt6(line, std::max(0.0, std::min(1.0, (cy1 + cy2) / (2.0 * H_dst))));
      append_fmt6(line, std::max(0.0, std::min(1.0, (cx2 - cx1) / W_dst)));
      append_fmt6(line, std::max(0.0, std::min(1.0, (cy2 - cy1) / H_dst)));

      if (is_pose) {
        const int nk = static_cast<int>((nc - 4) / 3);
        for (int k = 0; k < nk; ++k) {
          double kx = yl.coords[4 + k * 3 + 0] * W_src;
          double ky = yl.coords[4 + k * 3 + 1] * H_src;
          int kv = static_cast<int>(yl.coords[4 + k * 3 + 2]);
          double nkx = 0.0, nky = 0.0;
          if (kv > 0) {
            double tw = m20 * kx + m21 * ky + m22;
            if (std::abs(tw) < 1e-9) tw = 1e-9;
            double txk = (m00 * kx + m01 * ky + m02) / tw;
            double tyk = (m10 * kx + m11 * ky + m12) / tw;
            if (txk >= 0.0 && txk <= W_dst && tyk >= 0.0 && tyk <= H_dst) {
              nkx = std::max(0.0, std::min(1.0, txk / W_dst));
              nky = std::max(0.0, std::min(1.0, tyk / H_dst));
            } else {
              kv = 0;
            }
          } else {
            kv = 0;
          }
          append_fmt6(line, nkx);
          append_fmt6(line, nky);
          append_int(line, kv);
        }
      }
      out.push_back(std::move(line));
    } else {
      const size_t npts = nc / 2;
      if (npts < 3) continue;
      tx_v.resize(npts);
      ty_v.resize(npts);
      for (size_t k = 0; k < npts; ++k) {
        double px = yl.coords[k * 2] * W_src;
        double py = yl.coords[k * 2 + 1] * H_src;
        double tw = m20 * px + m21 * py + m22;
        if (std::abs(tw) < 1e-9) tw = 1e-9;
        tx_v[k] = (m00 * px + m01 * py + m02) / tw;
        ty_v[k] = (m10 * px + m11 * py + m12) / tw;
      }

      if (clip_polys) {
        double orig_a = poly_area_shoelace(tx_v, ty_v);
        clip_poly_rect(tx_v, ty_v, 0.0, 0.0, W_dst, H_dst, cl_x, cl_y);
        if (cl_x.size() < 3) continue;
        auto [mnx, mxx] = std::minmax_element(cl_x.begin(), cl_x.end());
        auto [mny, mxy] = std::minmax_element(cl_y.begin(), cl_y.end());
        if ((*mxx - *mnx) < 2.0 || (*mxy - *mny) < 2.0) continue;
        if (orig_a > 1e-6 && min_area > 0.0 && (poly_area_shoelace(cl_x, cl_y) / orig_a) < min_area) continue;
        std::string line = std::to_string(yl.cid);
        for (size_t k = 0; k < cl_x.size(); ++k) {
          append_fmt6(line, std::max(0.0, std::min(1.0, cl_x[k] / W_dst)));
          append_fmt6(line, std::max(0.0, std::min(1.0, cl_y[k] / H_dst)));
        }
        out.push_back(std::move(line));
      } else {
        std::string line = std::to_string(yl.cid);
        for (size_t k = 0; k < npts; ++k) {
          append_fmt6(line, std::max(0.0, std::min(1.0, tx_v[k] / W_dst)));
          append_fmt6(line, std::max(0.0, std::min(1.0, ty_v[k] / H_dst)));
        }
        out.push_back(std::move(line));
      }
    }
  }

  CharacterVector res(out.size());
  for (size_t i = 0; i < out.size(); ++i) res[i] = out[i];
  return res;
}

// [[Rcpp::export]]
CharacterVector yolo_scale_labels_cpp(CharacterVector raw_lines,
                                      double W, double H,
                                      double sx, double sy,
                                      double tx, double ty,
                                      double W_out, double H_out,
                                      double min_area = 0.10,
                                      bool is_pose_task = false,
                                      bool task_known = false) {
  if (raw_lines.size() == 0) return CharacterVector(0);
  std::vector<std::string> out;
  out.reserve(raw_lines.size());
  YoloLine yl;
  std::vector<double> xs, ys;

  for (int i = 0; i < raw_lines.size(); ++i) {
    if (raw_lines[i] == NA_STRING) continue;
    if (!parse_yolo_line(CHAR(raw_lines[i]), yl)) continue;

    const size_t nc = yl.coords.size();
    bool is_pose = detect_pose_line(yl, is_pose_task, task_known);

    if (nc == 4 || is_pose) {
      double x1 = (yl.coords[0] - yl.coords[2] * 0.5) * W * sx + tx;
      double x2 = (yl.coords[0] + yl.coords[2] * 0.5) * W * sx + tx;
      double y1 = (yl.coords[1] - yl.coords[3] * 0.5) * H * sy + ty;
      double y2 = (yl.coords[1] + yl.coords[3] * 0.5) * H * sy + ty;
      double cx1 = std::max(0.0, std::min(W_out, x1));
      double cx2 = std::max(0.0, std::min(W_out, x2));
      double cy1 = std::max(0.0, std::min(H_out, y1));
      double cy2 = std::max(0.0, std::min(H_out, y2));
      if ((cx2 - cx1) < 2.0 || (cy2 - cy1) < 2.0) continue;
      double full_a = std::max(1e-9, (x2 - x1) * (y2 - y1));
      if (((cx2 - cx1) * (cy2 - cy1)) / full_a < min_area) continue;

      std::string line = std::to_string(yl.cid);
      append_fmt6(line, (cx1 + cx2) / (2.0 * W_out));
      append_fmt6(line, (cy1 + cy2) / (2.0 * H_out));
      append_fmt6(line, (cx2 - cx1) / W_out);
      append_fmt6(line, (cy2 - cy1) / H_out);

      if (is_pose) {
        const int nk = static_cast<int>((nc - 4) / 3);
        for (int k = 0; k < nk; ++k) {
          double kx = yl.coords[4 + k * 3 + 0] * W * sx + tx;
          double ky = yl.coords[4 + k * 3 + 1] * H * sy + ty;
          int kv = static_cast<int>(yl.coords[4 + k * 3 + 2]);
          double nkx = 0.0, nky = 0.0;
          if (kv > 0 && kx >= 0.0 && kx <= W_out && ky >= 0.0 && ky <= H_out) {
            nkx = kx / W_out;
            nky = ky / H_out;
          } else {
            kv = 0;
          }
          append_fmt6(line, nkx);
          append_fmt6(line, nky);
          append_int(line, kv);
        }
      }
      out.push_back(std::move(line));
    } else {
      const size_t npts = nc / 2;
      if (npts < 3) continue;
      xs.resize(npts); ys.resize(npts);
      double minx = 1e18, maxx = -1e18, miny = 1e18, maxy = -1e18;
      for (size_t k = 0; k < npts; ++k) {
        xs[k] = yl.coords[k * 2] * W * sx + tx;
        ys[k] = yl.coords[k * 2 + 1] * H * sy + ty;
        if (xs[k] < minx) minx = xs[k];
        if (xs[k] > maxx) maxx = xs[k];
        if (ys[k] < miny) miny = ys[k];
        if (ys[k] > maxy) maxy = ys[k];
      }
      double bw = maxx - minx, bh = maxy - miny;
      double vw = std::min(W_out, maxx) - std::max(0.0, minx);
      double vh = std::min(H_out, maxy) - std::max(0.0, miny);
      if (vw < 2.0 || vh < 2.0) continue;
      if ((vw * vh) / std::max(1e-9, bw * bh) < min_area) continue;
      std::string line = std::to_string(yl.cid);
      for (size_t k = 0; k < npts; ++k) {
        append_fmt6(line, std::max(0.0, std::min(1.0, xs[k] / W_out)));
        append_fmt6(line, std::max(0.0, std::min(1.0, ys[k] / H_out)));
      }
      out.push_back(std::move(line));
    }
  }

  CharacterVector res(out.size());
  for (size_t i = 0; i < out.size(); ++i) res[i] = out[i];
  return res;
}

// [[Rcpp::export]]
List yolo_cutmix_labels_cpp(CharacterVector lines1,
                            CharacterVector lines2,
                            double nx1, double ny1,
                            double nx2, double ny2,
                            int W, int H,
                            double min_area = 0.10,
                            bool is_pose_task = false,
                            bool task_known = false) {
  std::vector<std::string> kept;
  std::vector<std::string> partial_base_polys;
  kept.reserve(lines1.size() + lines2.size());

  YoloLine yl;
  std::vector<double> xs, ys, cl_x, cl_y;

  // 1. Base image (im1) labels
  for (int i = 0; i < lines1.size(); ++i) {
    if (lines1[i] == NA_STRING) continue;
    if (!parse_yolo_line(CHAR(lines1[i]), yl)) continue;
    const size_t nc = yl.coords.size();
    bool is_pose = detect_pose_line(yl, is_pose_task, task_known);

    if (nc == 4 || is_pose) {
      double bx1 = yl.coords[0] - yl.coords[2] * 0.5;
      double bx2 = yl.coords[0] + yl.coords[2] * 0.5;
      double by1 = yl.coords[1] - yl.coords[3] * 0.5;
      double by2 = yl.coords[1] + yl.coords[3] * 0.5;

      double ix1 = std::max(bx1, nx1), ix2 = std::min(bx2, nx2);
      double iy1 = std::max(by1, ny1), iy2 = std::min(by2, ny2);
      if (ix2 <= ix1 || iy2 <= iy1) {
        kept.push_back(CHAR(lines1[i]));
        continue;
      }

      double orig_a = std::max(1e-9, (bx2 - bx1) * (by2 - by1));
      double occ_a  = (ix2 - ix1) * (iy2 - iy1);
      if ((1.0 - occ_a / orig_a) < min_area) continue;

      double nbx1 = bx1, nbx2 = bx2, nby1 = by1, nby2 = by2;
      if (nx1 <= bx1 && nx2 >= bx2) {
        if (ny1 <= by1 && ny2 < by2) nby1 = ny2;
        else if (ny1 > by1 && ny2 >= by2) nby2 = ny1;
      } else if (ny1 <= by1 && ny2 >= by2) {
        if (nx1 <= bx1 && nx2 < bx2) nbx1 = nx2;
        else if (nx1 > bx1 && nx2 >= bx2) nbx2 = nx1;
      }
      if ((nbx2 - nbx1) * W < 2.0 || (nby2 - nby1) * H < 2.0) continue;

      std::string line = std::to_string(yl.cid);
      append_fmt6(line, (nbx1 + nbx2) * 0.5);
      append_fmt6(line, (nby1 + nby2) * 0.5);
      append_fmt6(line, nbx2 - nbx1);
      append_fmt6(line, nby2 - nby1);

      if (is_pose) {
        const int nk = static_cast<int>((nc - 4) / 3);
        for (int k = 0; k < nk; ++k) {
          double kx = yl.coords[4 + k * 3 + 0];
          double ky = yl.coords[4 + k * 3 + 1];
          int kv = static_cast<int>(yl.coords[4 + k * 3 + 2]);
          if (kv > 0 && kx >= nx1 && kx <= nx2 && ky >= ny1 && ky <= ny2) {
            kv = 0; kx = 0.0; ky = 0.0;
          }
          append_fmt6(line, kx);
          append_fmt6(line, ky);
          append_int(line, kv);
        }
      }
      kept.push_back(std::move(line));
    } else {
      const size_t npts = nc / 2;
      if (npts < 3) continue;
      double bx1 = 1e9, bx2 = -1e9, by1 = 1e9, by2 = -1e9;
      for (size_t k = 0; k < npts; ++k) {
        double x = yl.coords[k * 2];
        double y = yl.coords[k * 2 + 1];
        if (x < bx1) bx1 = x;
        if (x > bx2) bx2 = x;
        if (y < by1) by1 = y;
        if (y > by2) by2 = y;
      }
      if (bx2 <= nx1 || bx1 >= nx2 || by2 <= ny1 || by1 >= ny2) {
        kept.push_back(CHAR(lines1[i]));
        continue;
      }
      if (bx1 >= nx1 && bx2 <= nx2 && by1 >= ny1 && by2 <= ny2) {
        continue;
      }
      partial_base_polys.push_back(CHAR(lines1[i]));
    }
  }

  // 2. Donor image (im2) labels
  for (int i = 0; i < lines2.size(); ++i) {
    if (lines2[i] == NA_STRING) continue;
    if (!parse_yolo_line(CHAR(lines2[i]), yl)) continue;
    const size_t nc = yl.coords.size();
    bool is_pose = detect_pose_line(yl, is_pose_task, task_known);

    if (nc == 4 || is_pose) {
      double bx1 = yl.coords[0] - yl.coords[2] * 0.5;
      double bx2 = yl.coords[0] + yl.coords[2] * 0.5;
      double by1 = yl.coords[1] - yl.coords[3] * 0.5;
      double by2 = yl.coords[1] + yl.coords[3] * 0.5;

      double ix1 = std::max(bx1, nx1), ix2 = std::min(bx2, nx2);
      double iy1 = std::max(by1, ny1), iy2 = std::min(by2, ny2);
      if ((ix2 - ix1) * W < 2.0 || (iy2 - iy1) * H < 2.0) continue;
      double orig_a = std::max(1e-9, (bx2 - bx1) * (by2 - by1));
      if (((ix2 - ix1) * (iy2 - iy1)) / orig_a < min_area) continue;

      std::string line = std::to_string(yl.cid);
      append_fmt6(line, (ix1 + ix2) * 0.5);
      append_fmt6(line, (iy1 + iy2) * 0.5);
      append_fmt6(line, ix2 - ix1);
      append_fmt6(line, iy2 - iy1);

      if (is_pose) {
        const int nk = static_cast<int>((nc - 4) / 3);
        for (int k = 0; k < nk; ++k) {
          double kx = yl.coords[4 + k * 3 + 0];
          double ky = yl.coords[4 + k * 3 + 1];
          int kv = static_cast<int>(yl.coords[4 + k * 3 + 2]);
          if (!(kv > 0 && kx >= nx1 && kx <= nx2 && ky >= ny1 && ky <= ny2)) {
            kv = 0; kx = 0.0; ky = 0.0;
          }
          append_fmt6(line, kx);
          append_fmt6(line, ky);
          append_int(line, kv);
        }
      }
      kept.push_back(std::move(line));
    } else {
      const size_t npts = nc / 2;
      if (npts < 3) continue;
      xs.resize(npts); ys.resize(npts);
      double bx1 = 1e9, bx2 = -1e9, by1 = 1e9, by2 = -1e9;
      for (size_t k = 0; k < npts; ++k) {
        xs[k] = yl.coords[k * 2];
        ys[k] = yl.coords[k * 2 + 1];
        if (xs[k] < bx1) bx1 = xs[k];
        if (xs[k] > bx2) bx2 = xs[k];
        if (ys[k] < by1) by1 = ys[k];
        if (ys[k] > by2) by2 = ys[k];
      }
      if (bx2 <= nx1 || bx1 >= nx2 || by2 <= ny1 || by1 >= ny2) continue;
      double orig_a = poly_area_shoelace(xs, ys);
      if (orig_a <= 1e-10) continue;
      clip_poly_rect(xs, ys, nx1, ny1, nx2, ny2, cl_x, cl_y);
      if (cl_x.size() < 3) continue;
      auto [mnx, mxx] = std::minmax_element(cl_x.begin(), cl_x.end());
      auto [mny, mxy] = std::minmax_element(cl_y.begin(), cl_y.end());
      if ((*mxx - *mnx) * W < 2.0 || (*mxy - *mny) * H < 2.0) continue;
      if ((poly_area_shoelace(cl_x, cl_y) / orig_a) < min_area) continue;
      std::string line = std::to_string(yl.cid);
      for (size_t k = 0; k < cl_x.size(); ++k) {
        append_fmt6(line, std::max(0.0, std::min(1.0, cl_x[k])));
        append_fmt6(line, std::max(0.0, std::min(1.0, cl_y[k])));
      }
      kept.push_back(std::move(line));
    }
  }

  CharacterVector kept_r(kept.size());
  for (size_t i = 0; i < kept.size(); ++i) kept_r[i] = kept[i];
  CharacterVector partial_r(partial_base_polys.size());
  for (size_t i = 0; i < partial_base_polys.size(); ++i) partial_r[i] = partial_base_polys[i];

  return List::create(
    Named("kept") = kept_r,
    Named("partial_base_polys") = partial_r
  );
}
