// [[Rcpp::depends(Rcpp)]]
// [[Rcpp::plugins(openmp)]]
// [[Rcpp::plugins(cpp17)]]

#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#include <type_traits>

#ifdef _OPENMP
  #include <omp.h>
#endif

using namespace Rcpp;

static const double LANCZOS_A = 3.0;

static inline double sinc(double x) {
  if (std::fabs(x) < 1e-12) return 1.0;
  const double px = M_PI * x;
  return std::sin(px) / px;
}

static inline double lanczos3(double x) {
  if (std::fabs(x) >= LANCZOS_A) return 0.0;
  return sinc(x) * sinc(x / LANCZOS_A);
}

struct FilterEntry {
  int    start;
  int    count;
};

struct FilterTable {
  std::vector<FilterEntry> entries;
  std::vector<double>      weights;
  std::vector<int>         offsets;
};

static FilterTable build_filter_table(int src_len, int dst_len, bool use_lanczos) {
  FilterTable ft;
  ft.entries.resize(dst_len);
  ft.offsets.resize(dst_len);

  const double ratio  = (double)src_len / (double)dst_len;
  const double scale  = std::max(1.0, ratio);
  const double support = use_lanczos ? (LANCZOS_A * scale) : (1.0 * scale);
  const double inv_scale = 1.0 / scale;

  int total_weights = 0;
  for (int j = 0; j < dst_len; ++j) {
    const double centre = ((double)j + 0.5) * ratio - 0.5;
    int start = (int)std::floor(centre - support);
    int end   = (int)std::ceil(centre + support);
    if (start < 0) start = 0;
    if (end >= src_len) end = src_len - 1;
    const int count = end - start + 1;

    ft.entries[j].start = start;
    ft.entries[j].count = count;
    ft.offsets[j] = total_weights;
    total_weights += count;
  }

  ft.weights.resize(total_weights);

  for (int j = 0; j < dst_len; ++j) {
    const double centre = ((double)j + 0.5) * ratio - 0.5;
    const int start = ft.entries[j].start;
    const int count = ft.entries[j].count;
    double* w = ft.weights.data() + ft.offsets[j];

    double sum = 0.0;
    for (int k = 0; k < count; ++k) {
      const double x = ((double)(start + k) - centre) * inv_scale;
      double val = use_lanczos ? lanczos3(x) : std::max(0.0, 1.0 - std::fabs(x));
      w[k] = val;
      sum += val;
    }

    if (sum > 0.0) {
      const double inv_sum = 1.0 / sum;
      for (int k = 0; k < count; ++k) w[k] *= inv_sum;
    }
  }

  return ft;
}

template <typename T>
static void resample_horizontal(const T* __restrict__ src,
                                double*  __restrict__ dst,
                                int W, int H, int nch, int oW,
                                const FilterTable& ft) {
  const std::ptrdiff_t src_plane = (std::ptrdiff_t)W  * H;
  const std::ptrdiff_t dst_plane = (std::ptrdiff_t)oW * H;
  const int total_rows = nch * H;

#ifdef _OPENMP
  #pragma omp parallel for if((long long)total_rows * oW > 100000) schedule(static)
#endif
  for (int abs_r = 0; abs_r < total_rows; ++abs_r) {
    const int ch = abs_r / H;
    const int y  = abs_r % H;

    const T*      __restrict__ src_row = src + (std::ptrdiff_t)ch * src_plane + (std::ptrdiff_t)y * W;
    double*       __restrict__ dst_row = dst + (std::ptrdiff_t)ch * dst_plane + (std::ptrdiff_t)y * oW;

    for (int ox = 0; ox < oW; ++ox) {
      const FilterEntry& e = ft.entries[ox];
      const double* w = ft.weights.data() + ft.offsets[ox];
      const T* sp = src_row + e.start;

      double acc = 0.0;
      for (int k = 0; k < e.count; ++k) {
        acc += w[k] * (double)sp[k];
      }
      dst_row[ox] = acc;
    }
  }
}

template <typename T>
static void resample_vertical(const double* __restrict__ src,
                              T*            __restrict__ dst,
                              int oW, int H, int nch, int oH,
                              const FilterTable& ft) {
  const std::ptrdiff_t src_plane = (std::ptrdiff_t)oW * H;
  const std::ptrdiff_t dst_plane = (std::ptrdiff_t)oW * oH;
  const int total_rows = nch * oH;

  // One output row at a time, with the inner loop over contiguous x. The former loop
  // walked each output column top to bottom (a stride of oW elements per step), which
  // missed the cache at every read and made this pass several times slower than the
  // horizontal one on large images. Each output value is the same sum, accumulated in
  // the same order of k, so the result is bit-identical.
#ifdef _OPENMP
  #pragma omp parallel for if((long long)total_rows * oW > 100000) schedule(static)
#endif
  for (int abs_r = 0; abs_r < total_rows; ++abs_r) {
    const int ch = abs_r / oH;
    const int oy = abs_r % oH;
    const FilterEntry& e = ft.entries[oy];
    const double* w = ft.weights.data() + ft.offsets[oy];
    const double* __restrict__ src_ch = src + (std::ptrdiff_t)ch * src_plane;
    T* __restrict__ dst_row = dst + (std::ptrdiff_t)ch * dst_plane + (std::ptrdiff_t)oy * oW;

    for (int x = 0; x < oW; ++x) {
      double acc = 0.0;
      for (int k = 0; k < e.count; ++k) {
        acc += w[k] * src_ch[(std::ptrdiff_t)(e.start + k) * oW + x];
      }

      if constexpr (std::is_same_v<T, Rbyte>) {
        if (acc < 0.0) acc = 0.0;
        else if (acc > 255.0) acc = 255.0;
        dst_row[x] = (T)std::round(acc);
      } else {
        if (acc < 0.0) acc = 0.0;
        else if (acc > 1.0) acc = 1.0;
        dst_row[x] = (T)acc;
      }
    }
  }
}

template <typename T>
static void resample_nearest(const T* __restrict__ src,
                             T*       __restrict__ dst,
                             int W, int H, int nch, int oW, int oH) {
  const std::ptrdiff_t src_plane = (std::ptrdiff_t)W  * H;
  const std::ptrdiff_t dst_plane = (std::ptrdiff_t)oW * oH;

  std::vector<int> x_map(oW);
  for (int ox = 0; ox < oW; ++ox) {
    x_map[ox] = std::min((int)((ox + 0.5) * W / oW), W - 1);
  }

  const int total_work = nch * oH;

#ifdef _OPENMP
  #pragma omp parallel for if((long long)total_work * oW > 100000) schedule(static)
#endif
  for (int abs_r = 0; abs_r < total_work; ++abs_r) {
    const int ch = abs_r / oH;
    const int oy = abs_r % oH;

    const int sy = std::min((int)((oy + 0.5) * H / oH), H - 1);
    const T* __restrict__ src_row = src + (std::ptrdiff_t)ch * src_plane + (std::ptrdiff_t)sy * W;
    T*       __restrict__ dst_row = dst + (std::ptrdiff_t)ch * dst_plane + (std::ptrdiff_t)oy * oW;

    for (int ox = 0; ox < oW; ++ox) {
      dst_row[ox] = src_row[x_map[ox]];
    }
  }
}

static inline bool is_identity(int W, int H, int oW, int oH) {
  return (W == oW && H == oH);
}

template <int RTYPE>
SEXP do_resize(SEXP img_sexp, int W, int H, int nch, int out_w, int out_h, int filter) {
  typedef typename Rcpp::Vector<RTYPE> VecType;
  typedef typename VecType::stored_type T;
  
  VecType img(img_sexp);
  const T* src = img.begin();
  
  if (is_identity(W, H, out_w, out_h)) {
    return Rcpp::clone(img_sexp);
  }
  
  VecType out = Rcpp::no_init((std::size_t)out_w * out_h * nch);
  T* dst = out.begin();
  
  if (filter == 2) {
    resample_nearest<T>(src, dst, W, H, nch, out_w, out_h);
  } else {
    bool use_lanczos = (filter == 0);
    FilterTable ft_h = build_filter_table(W, out_w, use_lanczos);
    FilterTable ft_v = build_filter_table(H, out_h, use_lanczos);
    
    std::vector<double> tmp((std::size_t)out_w * H * nch);
    resample_horizontal<T>(src, tmp.data(), W, H, nch, out_w, ft_h);
    resample_vertical<T>(tmp.data(), dst, out_w, H, nch, out_h, ft_v);
  }
  
  if (nch == 1) {
    out.attr("dim") = IntegerVector::create(out_w, out_h);
  } else {
    out.attr("dim") = IntegerVector::create(out_w, out_h, nch);
  }
  return out;
}

// [[Rcpp::export]]
SEXP image_resize_cpp(SEXP img_sexp, int out_w, int out_h, int filter = 0) {
  IntegerVector dims = Rf_getAttrib(img_sexp, R_DimSymbol);
  
  int W, H, nch;
  if (dims.size() == 2) {
    W = dims[0]; H = dims[1]; nch = 1;
  } else if (dims.size() == 3) {
    W = dims[0]; H = dims[1]; nch = dims[2];
  } else {
    Rcpp::stop("image_resize_cpp: input must be a 2-D matrix or 3-D array.");
    return R_NilValue;
  }

  if (out_w <= 0 || out_h <= 0) {
    Rcpp::stop("image_resize_cpp: out_w and out_h must be positive.");
    return R_NilValue;
  }

  if (TYPEOF(img_sexp) == RAWSXP) {
    return do_resize<RAWSXP>(img_sexp, W, H, nch, out_w, out_h, filter);
  } else if (TYPEOF(img_sexp) == REALSXP) {
    return do_resize<REALSXP>(img_sexp, W, H, nch, out_w, out_h, filter);
  } else if (TYPEOF(img_sexp) == INTSXP) {
    return do_resize<INTSXP>(img_sexp, W, H, nch, out_w, out_h, filter);
  } else {
    Rcpp::stop("image_resize_cpp: unsupported input type, must be raw, integer, or numeric.");
    return R_NilValue;
  }
}

// Computes only the window [x0, x0 + rw) x [y0, y0 + rh) (0-based) of
// image_resize_cpp(mat, out_w, out_h, filter = 1) for a single-channel double matrix.
// Uses the same filter tables and accumulation order, so the values are identical to
// cropping the full-resolution resize, at a cost proportional to the window size.
// Used to post-process SAM instance masks per box instead of per full image.
// [[Rcpp::export]]
Rcpp::NumericMatrix resize_roi_bilinear_cpp(Rcpp::NumericMatrix mat, int out_w, int out_h,
                                            int x0, int y0, int rw, int rh) {
  const int W = mat.nrow();
  const int H = mat.ncol();
  if (out_w <= 0 || out_h <= 0) Rcpp::stop("resize_roi_bilinear_cpp: invalid output size.");
  x0 = std::max(0, std::min(out_w - 1, x0));
  y0 = std::max(0, std::min(out_h - 1, y0));
  rw = std::max(1, std::min(rw, out_w - x0));
  rh = std::max(1, std::min(rh, out_h - y0));
  Rcpp::NumericMatrix out(rw, rh);
  const double* src = mat.begin();
  double* dst = out.begin();
  if (W == out_w && H == out_h) {
    for (int y = 0; y < rh; ++y)
      for (int x = 0; x < rw; ++x)
        dst[(size_t)y * rw + x] = src[(size_t)(y0 + y) * W + (x0 + x)];
    return out;
  }
  FilterTable ft_h = build_filter_table(W, out_w, false);
  FilterTable ft_v = build_filter_table(H, out_h, false);
  // Source rows needed by the vertical filter for the requested output rows.
  int r_min = H, r_max = -1;
  for (int oy = y0; oy < y0 + rh; ++oy) {
    const FilterEntry& e = ft_v.entries[oy];
    r_min = std::min(r_min, e.start);
    r_max = std::max(r_max, e.start + e.count - 1);
  }
  if (r_max < r_min) return out;
  const int nr = r_max - r_min + 1;
  std::vector<double> tmp((size_t)rw * nr);
  for (int r = 0; r < nr; ++r) {
    const double* src_row = src + (size_t)(r_min + r) * W;
    for (int x = 0; x < rw; ++x) {
      const FilterEntry& e = ft_h.entries[x0 + x];
      const double* w = ft_h.weights.data() + ft_h.offsets[x0 + x];
      const double* sp = src_row + e.start;
      double acc = 0.0;
      for (int k = 0; k < e.count; ++k) acc += w[k] * sp[k];
      tmp[(size_t)r * rw + x] = acc;
    }
  }
  for (int y = 0; y < rh; ++y) {
    const FilterEntry& e = ft_v.entries[y0 + y];
    const double* w = ft_v.weights.data() + ft_v.offsets[y0 + y];
    for (int x = 0; x < rw; ++x) {
      double acc = 0.0;
      for (int k = 0; k < e.count; ++k) acc += w[k] * tmp[(size_t)(e.start + k - r_min) * rw + x];
      // same [0, 1] clamp as resample_vertical() applies to double output
      if (acc < 0.0) acc = 0.0;
      else if (acc > 1.0) acc = 1.0;
      dst[(size_t)y * rw + x] = acc;
    }
  }
  return out;
}

// C++ version of the R helper `.preprocess_nchw()`: image array [W, H, C] (raw or
// double) -> normalised NCHW float tensor (returned as double) of size 3 x SH x SW.
// `target_w`/`target_h` default to `target_size`; `pad` ("top-left" | "center") sets where
// a letterboxed image sits on the canvas.
// Matches the R implementation step by step (value scale detection, bilinear resize via
// the same filter tables with the same [0, 1] clamp, optional top-left letterbox padded
// with 0 before normalisation, (x - mean) / std) while avoiding the ~10 full-resolution
// double copies the R version allocates.
// [[Rcpp::export]]
Rcpp::NumericVector preprocess_nchw_cpp(SEXP mat, int target_size,
                                        Rcpp::NumericVector mean, Rcpp::NumericVector std_,
                                        bool letterbox = false,
                                        int target_w = 0, int target_h = 0,
                                        std::string pad = "top-left",
                                        double value_scale = 0.0) {
  SEXP dim_attr = Rf_getAttrib(mat, R_DimSymbol);
  if (dim_attr == R_NilValue || Rf_length(dim_attr) < 2) Rcpp::stop("preprocess_nchw_cpp: mat must be a matrix or array.");
  const int* d = INTEGER(dim_attr);
  const int W = d[0], H = d[1];
  const int nch = (Rf_length(dim_attr) >= 3) ? d[2] : 1;
  const int SW = target_w > 0 ? target_w : target_size;
  const int SH = target_h > 0 ? target_h : target_size;
  if (SW <= 0 || SH <= 0) Rcpp::stop("preprocess_nchw_cpp: invalid target size.");
  const bool centre_pad = (pad == "center");
  if (mean.size() < 3 || std_.size() < 3) Rcpp::stop("preprocess_nchw_cpp: mean and std must have length 3.");
  const bool is_raw = (TYPEOF(mat) == RAWSXP);
  if (!is_raw && TYPEOF(mat) != REALSXP && TYPEOF(mat) != INTSXP) Rcpp::stop("preprocess_nchw_cpp: unsupported storage.");

  const size_t plane = (size_t)W * H;
  double val_scale = 1.0;
  if (value_scale > 0.0) {
    // explicit override: models that take 0-255 pixels pass 1, 0-1 arrays 1/255, ...
    val_scale = value_scale;
  } else if (is_raw) {
    val_scale = 1.0 / 255.0;
  } else {
    size_t nchk = std::min((size_t)1000, (size_t)Rf_xlength(mat));
    double mx = -INFINITY;
    for (size_t i = 0; i < nchk; ++i) {
      double v = (TYPEOF(mat) == REALSXP) ? REAL(mat)[i] : (double)INTEGER(mat)[i];
      if (!ISNAN(v) && v > mx) mx = v;
    }
    val_scale = (mx > 1.5) ? (1.0 / 255.0) : 1.0;
  }

  int ow = SW, oh = SH;
  int off_x = 0, off_y = 0;
  if (letterbox) {
    double sc = std::min((double)SW / (double)W, (double)SH / (double)H);
    ow = std::max(1, std::min(SW, (int)std::nearbyint(W * sc)));
    oh = std::max(1, std::min(SH, (int)std::nearbyint(H * sc)));
    if (centre_pad) {
      off_x = (SW - ow) / 2;
      off_y = (SH - oh) / 2;
    }
  }
  const bool identity = (ow == W && oh == H);

  // every element is written below, so the vector is not zero-filled first
  Rcpp::NumericVector out(Rcpp::no_init((R_xlen_t)3 * SW * SH));
  double* out_ptr = out.begin();
  FilterTable ft_h, ft_v;
  if (!identity) {
    ft_h = build_filter_table(W, ow, false);
    ft_v = build_filter_table(H, oh, false);
  }
  // R inputs and the output vector are read/written through raw pointers only, so the
  // three channels can be processed in parallel (each with its own buffers).
  const int mat_type = TYPEOF(mat);
  const Rbyte* raw_base = is_raw ? RAW(mat) : NULL;
  const double* real_base = (mat_type == REALSXP) ? REAL(mat) : NULL;
  const int* int_base = (mat_type == INTSXP) ? INTEGER(mat) : NULL;
  const double mean_c[3] = {mean[0], mean[1], mean[2]};
  const double std_c[3] = {std_[0], std_[1], std_[2]};

  // The resampling passes are already multi-threaded; the per-pixel loops below are
  // parallelised too (they were single-threaded and dominated for large images).
  for (int c = 0; c < 3; ++c) {
    std::vector<double> src_plane(plane);
    std::vector<double> tmp;
    std::vector<double> res;
    if (!identity) {
      tmp.resize((size_t)ow * H);
      res.resize((size_t)ow * oh);
    }
    const int sc_idx = (nch >= 3) ? c : 0;
    const size_t off = (size_t)sc_idx * plane;
    if (raw_base != NULL) {
      const Rbyte* p = raw_base + off;
      #pragma omp parallel for schedule(static) if(plane > 250000)
      for (long long i = 0; i < (long long)plane; ++i) src_plane[i] = (double)p[i] * val_scale;
    } else if (real_base != NULL) {
      const double* p = real_base + off;
      #pragma omp parallel for schedule(static) if(plane > 250000)
      for (long long i = 0; i < (long long)plane; ++i) src_plane[i] = p[i] * val_scale;
    } else {
      const int* p = int_base + off;
      #pragma omp parallel for schedule(static) if(plane > 250000)
      for (long long i = 0; i < (long long)plane; ++i) src_plane[i] = (double)p[i] * val_scale;
    }
    const double* resized = src_plane.data();
    if (!identity) {
      resample_horizontal<double>(src_plane.data(), tmp.data(), W, H, 1, ow, ft_h);
      resample_vertical<double>(tmp.data(), res.data(), ow, H, 1, oh, ft_v);
      resized = res.data();
    }
    const double mu = mean_c[c], sd = std_c[c];
    double* dst = out_ptr + (size_t)c * SW * SH;
    if (letterbox) {
      const double pad_val = (0.0 - mu) / sd;
      for (size_t i = 0; i < (size_t)SW * SH; ++i) dst[i] = pad_val;
      for (int y = 0; y < oh; ++y)
        for (int x = 0; x < ow; ++x)
          dst[(size_t)(y + off_y) * SW + (x + off_x)] = (resized[(size_t)y * ow + x] - mu) / sd;
    } else {
      #pragma omp parallel for schedule(static) if((long long)SW * SH > 250000)
      for (long long i = 0; i < (long long)SW * SH; ++i) dst[i] = (resized[i] - mu) / sd;
    }
  }
  out.attr("dims") = Rcpp::IntegerVector::create(1, 3, SH, SW);
  if (letterbox) {
    out.attr("letterbox_dims") = Rcpp::NumericVector::create(ow, oh);
    out.attr("pad_offset") = Rcpp::NumericVector::create(off_x, off_y);
  }
  return out;
}
