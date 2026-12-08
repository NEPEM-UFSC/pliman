// Helpers for video_mosaic():
// 1. Fast grayscale downscaling (frame_gray_downscale_cpp)
// 2. Reusable FFTW3 multi-band phase correlation tracker (mosaic_tracker_*)
// 3. Direct C++/OpenMP canvas compositing with optional parallax row-warping & feathering

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <cstring>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(PLIMAN_HAVE_FFTW)
#include <fftw3.h>
#endif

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

//' Check if FFTW3 mosaic tracker is available (internal)
//' @noRd
// [[Rcpp::export]]
bool has_fftw_mosaic_cpp() {
#if defined(PLIMAN_HAVE_FFTW)
  return true;
#else
  return false;
#endif
}

#if defined(PLIMAN_HAVE_FFTW)

namespace {

inline double subpixel_peak_1d(const double* v, int idx, int stride, int n) {
  int im = (idx - 1 + n) % n;
  int ip = (idx + 1) % n;
  double vm = v[(size_t)im * stride];
  double v0 = v[(size_t)idx * stride];
  double vp = v[(size_t)ip * stride];
  double den = vm - 2.0 * v0 + vp;
  if (!std::isfinite(den) || std::abs(den) < 1e-12) return 0.0;
  return 0.5 * (vm - vp) / den;
}

struct Fftw2DWorkspace {
  int rows = 0;
  int cols = 0;
  int nc = 0;
  fftw_plan fwd = nullptr;
  fftw_plan inv = nullptr;
  double* real_buf = nullptr;
  fftw_complex* cplx_buf = nullptr;
  std::vector<double> hann;

  void init(int r, int c) {
    destroy();
    rows = r;
    cols = c;
    nc = rows * (cols / 2 + 1);
    real_buf = (double*)fftw_malloc(sizeof(double) * (size_t)rows * cols);
    cplx_buf = (fftw_complex*)fftw_malloc(sizeof(fftw_complex) * (size_t)nc);
    fwd = fftw_plan_dft_r2c_2d(rows, cols, real_buf, cplx_buf, FFTW_ESTIMATE);
    inv = fftw_plan_dft_c2r_2d(rows, cols, cplx_buf, real_buf, FFTW_ESTIMATE);

    std::vector<double> hr(rows, 1.0), hc(cols, 1.0);
    const double pi = 3.14159265358979323846;
    if (rows >= 2) {
      for (int i = 0; i < rows; ++i) hr[i] = 0.5 - 0.5 * std::cos(2.0 * pi * i / (rows - 1));
    }
    if (cols >= 2) {
      for (int j = 0; j < cols; ++j) hc[j] = 0.5 - 0.5 * std::cos(2.0 * pi * j / (cols - 1));
    }
    hann.resize((size_t)rows * cols);
    for (int i = 0; i < rows; ++i) {
      for (int j = 0; j < cols; ++j) {
        hann[(size_t)i * cols + j] = hr[i] * hc[j];
      }
    }
  }

  void compute_spectrum(const double* gray_full, int full_cols, int row0,
                        std::vector<double>& out_spec) {
    double sum = 0.0;
    const size_t total = (size_t)rows * cols;
    for (int r = 0; r < rows; ++r) {
      const double* src = gray_full + (size_t)(row0 + r) * full_cols;
      for (int c = 0; c < cols; ++c) sum += src[c];
    }
    const double mean = sum / (double)total;
    for (int r = 0; r < rows; ++r) {
      const double* src = gray_full + (size_t)(row0 + r) * full_cols;
      double* dst = real_buf + (size_t)r * cols;
      const double* hrow = hann.data() + (size_t)r * cols;
      for (int c = 0; c < cols; ++c) {
        dst[c] = (src[c] - mean) * hrow[c];
      }
    }
    fftw_execute(fwd);
    out_spec.resize(2 * (size_t)nc);
    std::memcpy(out_spec.data(), cplx_buf, sizeof(fftw_complex) * (size_t)nc);
  }

  void correlate(const std::vector<double>& prev_spec,
                 const std::vector<double>& cur_spec,
                 int scale,
                 double& out_along,
                 double& out_across,
                 double& out_peak) {
    for (int i = 0; i < nc; ++i) {
      const double ar = prev_spec[2 * i], ai = prev_spec[2 * i + 1];
      const double br = cur_spec[2 * i],  bi = cur_spec[2 * i + 1];
      // F_prev * Conj(F_cur)
      const double rr = ar * br + ai * bi;
      const double ri = ai * br - ar * bi;
      const double mag = std::sqrt(rr * rr + ri * ri) + 1e-12;
      cplx_buf[i][0] = rr / mag;
      cplx_buf[i][1] = ri / mag;
    }
    fftw_execute(inv);

    const size_t total = (size_t)rows * cols;
    const double inv_n = 1.0 / (double)total;
    size_t best_idx = 0;
    double best_val = real_buf[0];
    for (size_t i = 1; i < total; ++i) {
      if (real_buf[i] > best_val) {
        best_val = real_buf[i];
        best_idx = i;
      }
    }
    const int ir = (int)(best_idx / (size_t)cols);
    const int ic = (int)(best_idx % (size_t)cols);
    double d_ac = (double)ir + subpixel_peak_1d(real_buf + ic, ir, cols, rows);
    double d_al = (double)ic + subpixel_peak_1d(real_buf + (size_t)ir * cols, ic, 1, cols);
    if (d_ac > rows * 0.5) d_ac -= rows;
    if (d_al > cols * 0.5) d_al -= cols;

    out_along = d_al * scale;
    out_across = d_ac * scale;
    out_peak = best_val * inv_n;
  }

  void destroy() {
    if (fwd) { fftw_destroy_plan(fwd); fwd = nullptr; }
    if (inv) { fftw_destroy_plan(inv); inv = nullptr; }
    if (real_buf) { fftw_free(real_buf); real_buf = nullptr; }
    if (cplx_buf) { fftw_free(cplx_buf); cplx_buf = nullptr; }
  }

  ~Fftw2DWorkspace() { destroy(); }
};

struct MosaicTracker {
  int w = 0;
  int h = 0;
  int scale = 4;
  bool vertical = true;
  int ow = 0;   // columns = along motion (downscaled)
  int oh = 0;   // rows    = across motion (downscaled)
  int n_along = 0;
  int n_across = 0;
  int main_r0 = 0;
  int main_rows = 0;
  int n_bands = 0;
  int band_rows = 0;
  int lp_px = 0;
  std::vector<int> band_r0;
  bool has_prev = false;

  Fftw2DWorkspace ws_main;
  std::vector<double> prev_main;
  std::vector<double> cur_main;
  std::vector<double> prev_strip;
  std::vector<double> cur_strip;
  int strip_x0 = 0;
  int strip_w = 0;
  std::vector<double> gray_buf;
};

} // namespace

#endif

// [[Rcpp::export]]
SEXP mosaic_tracker_create_cpp(int w, int h, int scale = 4, bool vertical = true,
                               int n_bands = 0, double band_min = 0.0, double band_max = 1.0,
                               double lp_frac = 0.5) {
#if defined(PLIMAN_HAVE_FFTW)
  MosaicTracker* tr = new MosaicTracker();
  tr->w = w;
  tr->h = h;
  tr->scale = std::max(1, scale);
  tr->vertical = vertical;
  tr->n_along = vertical ? w : h;
  tr->n_across = vertical ? h : w;

  const int raw_ow = std::max(1, w / tr->scale);
  const int raw_oh = std::max(1, h / tr->scale);
  // Internal matrix layout: rows = across motion (oh), cols = along motion (ow)
  tr->ow = vertical ? raw_ow : raw_oh;
  tr->oh = vertical ? raw_oh : raw_ow;
  tr->gray_buf.resize((size_t)tr->oh * tr->ow);
  tr->lp_px = std::max(0, std::min(tr->n_along - 1, (int)std::round(lp_frac * tr->n_along)));

  int r0 = std::max(0, std::min(tr->oh - 4, (int)std::floor(band_min * tr->oh)));
  int r1 = std::max(r0 + 4, std::min(tr->oh, (int)std::ceil(band_max * tr->oh)));
  tr->main_r0 = r0;
  tr->main_rows = r1 - r0;
  tr->ws_main.init(tr->main_rows, tr->ow);

  if (n_bands > 1 && tr->n_across >= 32) {
    tr->n_bands = std::min(n_bands, tr->n_across / 8);
    if (tr->n_bands > 1) {
      tr->band_rows = std::max(8, (int)std::ceil((double)tr->n_across / tr->n_bands));
      tr->band_rows = std::min(tr->band_rows, tr->n_across);
      tr->band_r0.resize(tr->n_bands);
      for (int b = 0; b < tr->n_bands; ++b) {
        tr->band_r0[b] = (int)std::round((double)b * (tr->n_across - tr->band_rows) / (tr->n_bands - 1));
      }
      // Full-resolution narrow vertical strip centered on lp_px
      int half_strip = std::min(96, std::max(40, tr->n_along / 16));
      tr->strip_x0 = std::max(0, tr->lp_px - half_strip);
      int strip_x1 = std::min(tr->n_along - 1, tr->lp_px + half_strip);
      tr->strip_w = strip_x1 - tr->strip_x0 + 1;
      tr->prev_strip.resize((size_t)tr->n_across * tr->strip_w);
      tr->cur_strip.resize((size_t)tr->n_across * tr->strip_w);
    } else {
      tr->n_bands = 0;
    }
  }

  Rcpp::XPtr<MosaicTracker> ptr(tr, true);
  return ptr;
#else
  return R_NilValue;
#endif
}

// [[Rcpp::export]]
Rcpp::List mosaic_tracker_step_cpp(SEXP tracker_ptr, Rcpp::RawVector bm) {
#if defined(PLIMAN_HAVE_FFTW)
  Rcpp::XPtr<MosaicTracker> tr(tracker_ptr);
  const unsigned char* p = RAW(bm);
  const int w = tr->w;
  const int h = tr->h;
  const int k = tr->scale;
  const int raw_ow = std::max(1, w / k);
  const int raw_oh = std::max(1, h / k);
  const double norm = 1.0 / (255.0 * k * k);
  double* gbuf = tr->gray_buf.data();
  const bool vertical = tr->vertical;
  const int ow = tr->ow;

  #pragma omp parallel for schedule(static) if(raw_oh > 32)
  for (int by = 0; by < raw_oh; ++by) {
    for (int bx = 0; bx < raw_ow; ++bx) {
      double acc = 0.0;
      for (int yy = by * k; yy < by * k + k; ++yy) {
        const unsigned char* row = p + 3 * ((size_t)yy * w + (size_t)bx * k);
        for (int xx = 0; xx < k; ++xx) {
          acc += 0.299 * row[3 * xx] + 0.587 * row[3 * xx + 1] + 0.114 * row[3 * xx + 2];
        }
      }
      if (vertical) {
        gbuf[(size_t)by * ow + bx] = acc * norm;
      } else {
        gbuf[(size_t)bx * ow + by] = acc * norm;
      }
    }
  }

  tr->ws_main.compute_spectrum(gbuf, tr->ow, tr->main_r0, tr->cur_main);

  // Extract full-resolution luminance only on the narrow strip around lp_px
  if (tr->n_bands > 1) {
    double* sbuf = tr->cur_strip.data();
    const int sx0 = tr->strip_x0;
    const int sw = tr->strip_w;
    const int nac = tr->n_across;
    const double inv255 = 1.0 / 255.0;
    #pragma omp parallel for schedule(static) if(nac > 64)
    for (int y = 0; y < nac; ++y) {
      double* dst = sbuf + (size_t)y * sw;
      for (int x = 0; x < sw; ++x) {
        const int al = sx0 + x;
        const size_t off = vertical
          ? 3 * ((size_t)y * w + al)
          : 3 * ((size_t)al * w + y);
        dst[x] = (0.299 * p[off] + 0.587 * p[off + 1] + 0.114 * p[off + 2]) * inv255;
      }
    }
  }

  double m_al = 0.0, m_ac = 0.0, m_pk = 0.0;
  Rcpp::NumericVector b_al(tr->n_bands);
  Rcpp::NumericVector b_ac(tr->n_bands);
  Rcpp::NumericVector b_pk(tr->n_bands);

  bool had_prev = tr->has_prev;
  if (had_prev) {
    tr->ws_main.correlate(tr->prev_main, tr->cur_main, tr->scale, m_al, m_ac, m_pk);

    // Full-resolution localized ZNCC around `lp_px` for each vertical band
    if (tr->n_bands > 1) {
      const int sw = tr->strip_w;
      const int nac = tr->n_across;
      const int lp_local = tr->lp_px - tr->strip_x0;
      const int max_s = std::min(sw / 3, std::max(3, (int)std::ceil(std::abs(m_al)) + 2));
      const int s_min = (m_al >= 0.0) ? -1 : -(max_s + 1);
      const int s_max = (m_al >= 0.0) ? (max_s + 1) : 1;
      const int n_shifts = s_max - s_min + 1;
      const int d_ac_px = (int)std::round(m_ac);
      const int win_half_x = std::min(28, std::max(12, (sw - 2 * max_s - 4) / 2));
      const int x_start = std::max(max_s + 2, lp_local - win_half_x);
      const int x_end = std::min(sw - max_s - 3, lp_local + win_half_x);
      const double* pg = tr->prev_strip.data();
      const double* cg = tr->cur_strip.data();
      const int step_y = (tr->band_rows >= 32) ? 2 : 1;

      if (x_end > x_start + 6) {
        #pragma omp parallel for schedule(static) if(tr->n_bands >= 4)
        for (int b = 0; b < tr->n_bands; ++b) {
          const int r0 = tr->band_r0[b];
          const int r1 = std::min(nac - 1, r0 + tr->band_rows - 1);

          double p_sum = 0.0;
          int cnt = 0;
          for (int r = r0; r <= r1; r += step_y) {
            if (r - d_ac_px < 0 || r - d_ac_px >= nac) continue;
            const double* prow = pg + (size_t)r * sw;
            for (int x = x_start; x <= x_end; ++x) {
              p_sum += prow[x];
              ++cnt;
            }
          }
          if (cnt < 16) {
            b_al[b] = m_al;
            b_pk[b] = 0.0;
            continue;
          }
          const double p_mean = p_sum / cnt;
          double p_ss = 0.0;
          for (int r = r0; r <= r1; r += step_y) {
            if (r - d_ac_px < 0 || r - d_ac_px >= nac) continue;
            const double* prow = pg + (size_t)r * sw;
            for (int x = x_start; x <= x_end; ++x) {
              double d = prow[x] - p_mean;
              p_ss += d * d;
            }
          }
          if (p_ss < 1e-5) {
            b_al[b] = m_al;
            b_pk[b] = 0.0;
            continue;
          }

          std::vector<double> zncc(n_shifts, -1.0);
          int best_si = 0;
          double best_z = -2.0;
          double min_z = 2.0;
          for (int si = 0; si < n_shifts; ++si) {
            const int s = s_min + si;
            double c_sum = 0.0;
            for (int r = r0; r <= r1; r += step_y) {
              const int cr = r - d_ac_px;
              if (cr < 0 || cr >= nac) continue;
              const double* crow = cg + (size_t)cr * sw;
              for (int x = x_start; x <= x_end; ++x) {
                c_sum += crow[x - s];
              }
            }
            const double c_mean = c_sum / cnt;
            double dot = 0.0, c_ss = 0.0;
            for (int r = r0; r <= r1; r += step_y) {
              const int cr = r - d_ac_px;
              if (cr < 0 || cr >= nac) continue;
              const double* prow = pg + (size_t)r * sw;
              const double* crow = cg + (size_t)cr * sw;
              for (int x = x_start; x <= x_end; ++x) {
                double dp = prow[x] - p_mean;
                double dc = crow[x - s] - c_mean;
                dot += dp * dc;
                c_ss += dc * dc;
              }
            }
            double den = std::sqrt(p_ss * c_ss);
            double z = (den > 1e-9) ? (dot / den) : -1.0;
            zncc[si] = z;
            if (z > best_z) {
              best_z = z;
              best_si = si;
            }
            if (z < min_z) {
              min_z = z;
            }
          }

          double sub = 0.0;
          if (best_si > 0 && best_si + 1 < n_shifts) {
            double den = zncc[best_si - 1] - 2.0 * zncc[best_si] + zncc[best_si + 1];
            if (std::abs(den) > 1e-9) {
              sub = 0.5 * (zncc[best_si - 1] - zncc[best_si + 1]) / den;
              if (sub < -0.5) sub = -0.5;
              if (sub > 0.5) sub = 0.5;
            }
          }
          b_al[b] = (double)(s_min + best_si) + sub;
          b_ac[b] = m_ac;
          // Require a distinct correlation peak so horizontal-only textures
          // (aperture problem, e.g. terraced grass hills) are interpolated from
          // neighboring confident bands instead of emitting ambiguous shifts.
          b_pk[b] = ((best_z - min_z) >= 0.06) ? best_z : 0.0;
        }
      }
    }
  }

  tr->prev_main.swap(tr->cur_main);
  if (tr->n_bands > 1) {
    tr->prev_strip.swap(tr->cur_strip);
  }
  tr->has_prev = true;

  return Rcpp::List::create(
    Rcpp::Named("has_prev") = had_prev,
    Rcpp::Named("along") = m_al,
    Rcpp::Named("across") = m_ac,
    Rcpp::Named("peak") = m_pk,
    Rcpp::Named("band_along") = b_al,
    Rcpp::Named("band_across") = b_ac,
    Rcpp::Named("band_peak") = b_pk
  );
#else
  Rcpp::stop("FFTW3 mosaic tracker is not compiled in this build.");
  return Rcpp::List::create();
#endif
}

//' Composite mosaic pieces directly into an Image raw buffer (internal)
//' @noRd
// [[Rcpp::export]]
Rcpp::RawVector mosaic_composite_cpp(Rcpp::List pieces,
                                       int L,
                                       int C,
                                       int al_min,
                                       int ac_min,
                                       int n_across,
                                       bool vertical,
                                       int blend = 8,
                                       bool parallax = false) {
  const int out_w = vertical ? L : C;
  const int out_h = vertical ? C : L;
  const size_t n_px = (size_t)out_w * out_h;
  const int np = pieces.size();

  // Fast direct-overwrite path when blending and parallax are disabled
  if (blend <= 0 && !parallax) {
    Rcpp::RawVector out(n_px * 3);
    unsigned char* dst = RAW(out);
    std::memset(dst, 0, n_px * 3);

    for (int pi = 0; pi < np; ++pi) {
      Rcpp::List piece = pieces[pi];
      Rcpp::RawVector px = piece["px"];
      SEXP dim_attr = px.attr("dim");
      int* dims = INTEGER(dim_attr);
      const int pw = dims[1];
      const int ph = dims[2];
      const int p_al = vertical ? pw : ph;
      const int start_al = Rcpp::as<int>(piece["start"]);
      const int off_ac = Rcpp::as<int>(piece["off_ac"]);
      const int al_base = start_al - al_min;
      const int ac_base = off_ac - ac_min;
      const unsigned char* src = RAW(px);

      for (int y = 0; y < n_across; ++y) {
        const int oy = ac_base + y;
        if (oy < 0 || oy >= C) continue;
        for (int x = 0; x < p_al; ++x) {
          const int ox = al_base + x;
          if (ox < 0 || ox >= L) continue;
          const size_t s_off = vertical
            ? 3 * ((size_t)y * pw + x)
            : 3 * ((size_t)x * pw + y);
          const size_t d_idx = vertical
            ? ((size_t)oy * out_w + ox)
            : ((size_t)ox * out_w + oy);
          dst[d_idx]               = src[s_off + 0];
          dst[d_idx + n_px]        = src[s_off + 1];
          dst[d_idx + 2 * n_px]    = src[s_off + 2];
        }
      }
    }
    out.attr("dim") = Rcpp::IntegerVector::create(out_w, out_h, 3);
    return out;
  }

  // Blended and/or parallax-compensated compositing path
  std::vector<float> acc_r(n_px, 0.0f);
  std::vector<float> acc_g(n_px, 0.0f);
  std::vector<float> acc_b(n_px, 0.0f);
  std::vector<float> acc_w(n_px, 0.0f);

  for (int pi = 0; pi < np; ++pi) {
    Rcpp::List piece = pieces[pi];
    Rcpp::RawVector px = piece["px"];
    SEXP dim_attr = px.attr("dim");
    int* dims = INTEGER(dim_attr);
    const int pw = dims[1];
    const int ph = dims[2];
    const int p_al = vertical ? pw : ph;
    const int start_al = Rcpp::as<int>(piece["start"]);
    const int off_ac = Rcpp::as<int>(piece["off_ac"]);
    const int pad_l = piece.containsElementNamed("pad_l") ? Rcpp::as<int>(piece["pad_l"]) : 0;
    const int pad_r = piece.containsElementNamed("pad_r") ? Rcpp::as<int>(piece["pad_r"]) : 0;
    const int anchor = piece.containsElementNamed("anchor") ? Rcpp::as<int>(piece["anchor"]) : 0; // 0 = left edge of core, 1 = right edge of core
    const int core_len = std::max(1, p_al - pad_l - pad_r);

    bool use_ratios = false;
    std::vector<double> ratios;
    if (parallax && piece.containsElementNamed("ratios")) {
      SEXP r_sexp = piece["ratios"];
      if (!Rf_isNull(r_sexp) && Rf_length(r_sexp) > 0) {
        Rcpp::NumericVector rv(r_sexp);
        ratios.assign(rv.begin(), rv.end());
        use_ratios = true;
      }
    }

    const int al_base = start_al - al_min;
    const int ac_base = off_ac - ac_min;
    const unsigned char* src = RAW(px);
    const int nb = (int)ratios.size();

    #pragma omp parallel for schedule(static) if(n_across > 64 && p_al > 4)
    for (int y = 0; y < n_across; ++y) {
      const int oy = ac_base + y;
      if (oy < 0 || oy >= C) continue;

      double ratio = 1.0;
      if (use_ratios) {
        if (nb == 1) {
          ratio = ratios[0];
        } else {
          double t = (double)y * (nb - 1) / std::max(1, n_across - 1);
          int b0 = std::min(nb - 2, std::max(0, (int)std::floor(t)));
          double frac = t - b0;
          ratio = ratios[b0] * (1.0 - frac) + ratios[b0 + 1] * frac;
        }
        if (ratio > 0.96) ratio = 1.0;
        if (ratio < 0.08) ratio = 0.08;
      }

      const double anchor_src = (anchor == 0) ? (double)pad_l : (double)(pad_l + core_len);

      for (int x = 0; x < p_al; ++x) {
        const int ox = al_base + x;
        if (ox < 0 || ox >= L) continue;

        float wt = 1.0f;
        if (pad_l > 0 && x < pad_l) {
          wt = (float)(x + 1) / (float)(pad_l + 1);
        } else if (pad_r > 0 && x >= pad_l + core_len) {
          wt = (float)(p_al - x) / (float)(pad_r + 1);
        }
        if (wt <= 0.0f) continue;

        float rr = 0.0f, gg = 0.0f, bb = 0.0f;
        if (ratio == 1.0) {
          const size_t s_off = vertical
            ? 3 * ((size_t)y * pw + x)
            : 3 * ((size_t)x * pw + y);
          rr = (float)src[s_off + 0];
          gg = (float)src[s_off + 1];
          bb = (float)src[s_off + 2];
        } else {
          // Resample along motion anchored at the strip boundary so adjacent
          // background strips meet continuously without step-back stripes.
          double sx = anchor_src + ((double)x - anchor_src) * ratio;
          if (sx < 0.0) sx = 0.0;
          if (sx > (double)(p_al - 1)) sx = (double)(p_al - 1);
          int x0 = (int)std::floor(sx);
          int x1 = std::min(p_al - 1, x0 + 1);
          float f1 = (float)(sx - x0);
          float f0 = 1.0f - f1;
          const size_t s0 = vertical ? 3 * ((size_t)y * pw + x0) : 3 * ((size_t)x0 * pw + y);
          const size_t s1 = vertical ? 3 * ((size_t)y * pw + x1) : 3 * ((size_t)x1 * pw + y);
          rr = f0 * src[s0 + 0] + f1 * src[s1 + 0];
          gg = f0 * src[s0 + 1] + f1 * src[s1 + 1];
          bb = f0 * src[s0 + 2] + f1 * src[s1 + 2];
        }

        const size_t d_idx = vertical
          ? ((size_t)oy * out_w + ox)
          : ((size_t)ox * out_w + oy);
        acc_r[d_idx] += wt * rr;
        acc_g[d_idx] += wt * gg;
        acc_b[d_idx] += wt * bb;
        acc_w[d_idx] += wt;
      }
    }
  }

  Rcpp::RawVector out(n_px * 3);
  unsigned char* dst = RAW(out);

  #pragma omp parallel for schedule(static) if(n_px > 50000)
  for (size_t i = 0; i < n_px; ++i) {
    float wsum = acc_w[i];
    if (wsum > 0.0f) {
      float inv = 1.0f / wsum;
      int ir = (int)std::round(acc_r[i] * inv);
      int ig = (int)std::round(acc_g[i] * inv);
      int ib = (int)std::round(acc_b[i] * inv);
      dst[i]            = (unsigned char)std::max(0, std::min(255, ir));
      dst[i + n_px]     = (unsigned char)std::max(0, std::min(255, ig));
      dst[i + 2 * n_px] = (unsigned char)std::max(0, std::min(255, ib));
    } else {
      dst[i] = 0;
      dst[i + n_px] = 0;
      dst[i + 2 * n_px] = 0;
    }
  }

  out.attr("dim") = Rcpp::IntegerVector::create(out_w, out_h, 3);
  return out;
}

//' Per-pixel foreground vs. slower-parallax score on a frame strip (internal)
//' @noRd
// [[Rcpp::export]]
Rcpp::RawVector mosaic_strip_parallax_score_cpp(Rcpp::RawVector cur_bm,
                                                Rcpp::RawVector nxt_bm,
                                                int from_al,
                                                int to_al,
                                                double d_fg,
                                                double d_ac,
                                                bool vertical) {
  SEXP dim_attr = cur_bm.attr("dim");
  int* dims = INTEGER(dim_attr);
  const int w = dims[1];
  const int h = dims[2];
  const int n_along = vertical ? w : h;
  const int n_across = vertical ? h : w;

  const int c0 = std::max(0, from_al - 1);
  const int c1 = std::min(n_along - 1, to_al - 1);
  if (c1 < c0) return Rcpp::RawVector(0);
  const int len_al = c1 - c0 + 1;

  Rcpp::RawVector out((size_t)len_al * n_across);
  unsigned char* dst = RAW(out);
  const unsigned char* p_cur = RAW(cur_bm);
  const unsigned char* p_nxt = RAW(nxt_bm);

  if (std::abs(d_fg) < 1.5) {
    std::memset(dst, 128 + 20, (size_t)len_al * n_across);
    return out;
  }

  const int shift_fg = (int)std::round(d_fg);
  const int shift_s0 = 0;
  const int shift_s1 = (int)std::round(0.20 * d_fg);
  const int shift_s2 = (int)std::round(0.45 * d_fg);
  const int shift_s3 = (int)std::round(0.70 * d_fg);
  const int shifts_bg[4] = { shift_s0, shift_s1, shift_s2, shift_s3 };
  const int shift_ac = (int)std::round(d_ac);

  #pragma omp parallel for schedule(static) if(n_across > 64)
  for (int ac = 0; ac < n_across; ++ac) {
    const int ac_nxt = std::max(0, std::min(n_across - 1, ac - shift_ac));
    unsigned char* drow = dst + (size_t)ac * len_al;

    for (int dx = 0; dx < len_al; ++dx) {
      const int al = c0 + dx;
      const size_t off_c = vertical
        ? 3 * ((size_t)ac * w + al)
        : 3 * ((size_t)al * w + ac);
      const int rc = p_cur[off_c + 0];
      const int gc = p_cur[off_c + 1];
      const int bc = p_cur[off_c + 2];

      const int al_fg = std::max(0, std::min(n_along - 1, al - shift_fg));
      const size_t off_fg = vertical
        ? 3 * ((size_t)ac_nxt * w + al_fg)
        : 3 * ((size_t)al_fg * w + ac_nxt);
      const int e_fg = std::abs(rc - (int)p_nxt[off_fg + 0]) +
                       std::abs(gc - (int)p_nxt[off_fg + 1]) +
                       std::abs(bc - (int)p_nxt[off_fg + 2]);

      int e_slow = 10000;
      for (int k = 0; k < 4; ++k) {
        if (shifts_bg[k] == shift_fg) continue;
        const int al_bg = std::max(0, std::min(n_along - 1, al - shifts_bg[k]));
        const size_t off_bg = vertical
          ? 3 * ((size_t)ac_nxt * w + al_bg)
          : 3 * ((size_t)al_bg * w + ac_nxt);
        const int err = std::abs(rc - (int)p_nxt[off_bg + 0]) +
                        std::abs(gc - (int)p_nxt[off_bg + 1]) +
                        std::abs(bc - (int)p_nxt[off_bg + 2]);
        if (err < e_slow) e_slow = err;
      }
      if (e_slow == 10000) e_slow = e_fg;

      int sc = (e_slow - e_fg) / 2;
      if (sc < -120) sc = -120;
      if (sc > 120) sc = 120;
      drow[dx] = (unsigned char)(sc + 128);
    }
  }

  return out;
}

//' Composite crisp foreground strips over full-resolution DP-stitched background keyframes (internal)
//' @noRd
// [[Rcpp::export]]
Rcpp::RawVector mosaic_composite_sharp_bg_cpp(Rcpp::List pieces,
                                              Rcpp::List keyframes,
                                              int L,
                                              int C,
                                              int al_min,
                                              int ac_min,
                                              int n_across,
                                              bool vertical,
                                              int blend = 8) {
  const int n_kf = keyframes.size();
  if (n_kf < 1) {
    return mosaic_composite_cpp(pieces, L, C, al_min, ac_min, n_across, vertical, blend, false);
  }

  const int out_w = vertical ? L : C;
  const int out_h = vertical ? C : L;
  const size_t n_px = (size_t)L * C;
  const int np = pieces.size();

  // 1. Accumulate crisp foreground strip mosaic (tight <=2px micro-seam to avoid ghost blur)
  std::vector<float> acc_r(n_px, 0.0f);
  std::vector<float> acc_g(n_px, 0.0f);
  std::vector<float> acc_b(n_px, 0.0f);
  std::vector<float> acc_w(n_px, 0.0f);
  std::vector<float> score_sum(n_px, 0.0f);
  std::vector<unsigned char> has_score(n_px, 0);

  for (int pi = 0; pi < np; ++pi) {
    Rcpp::List piece = pieces[pi];
    Rcpp::RawVector px = piece["px"];
    int* dims = INTEGER(px.attr("dim"));
    const int pw = dims[1];
    const int ph = dims[2];
    const int p_al = vertical ? pw : ph;
    const int start_al = Rcpp::as<int>(piece["start"]);
    const int off_ac = Rcpp::as<int>(piece["off_ac"]);
    const int pad_l = piece.containsElementNamed("pad_l") ? Rcpp::as<int>(piece["pad_l"]) : 0;
    const int pad_r = piece.containsElementNamed("pad_r") ? Rcpp::as<int>(piece["pad_r"]) : 0;
    const int core_len = std::max(1, p_al - pad_l - pad_r);

    const unsigned char* pscore_ptr = nullptr;
    if (piece.containsElementNamed("pscore")) {
      SEXP ps_sexp = piece["pscore"];
      if (!Rf_isNull(ps_sexp) && TYPEOF(ps_sexp) == RAWSXP &&
          (size_t)Rf_length(ps_sexp) == (size_t)core_len * n_across) {
        pscore_ptr = RAW(ps_sexp);
      }
    }

    const int al_base = start_al - al_min;
    const int ac_base = off_ac - ac_min;
    const unsigned char* src = RAW(px);

    #pragma omp parallel for schedule(static) if(n_across > 64)
    for (int y = 0; y < n_across; ++y) {
      const int oy = ac_base + y;
      if (oy < 0 || oy >= C) continue;
      const size_t row_off = (size_t)oy * L;

      for (int x = 0; x < p_al; ++x) {
        const int ox = al_base + x;
        if (ox < 0 || ox >= L) continue;

        float wt = 1.0f;
        if (pad_l > 0 && x < pad_l) {
          wt = (float)(x + 1) / (float)(pad_l + 1);
        } else if (pad_r > 0 && x >= pad_l + core_len) {
          wt = (float)(p_al - x) / (float)(pad_r + 1);
        }
        if (wt <= 0.0f) continue;

        const size_t s_off = vertical
          ? 3 * ((size_t)y * pw + x)
          : 3 * ((size_t)x * pw + y);
        const size_t gidx = row_off + ox;
        acc_r[gidx] += wt * (float)src[s_off + 0];
        acc_g[gidx] += wt * (float)src[s_off + 1];
        acc_b[gidx] += wt * (float)src[s_off + 2];
        acc_w[gidx] += wt;

        if (pscore_ptr != nullptr && x >= pad_l && x < pad_l + core_len) {
          const int dx = x - pad_l;
          const int sc_val = (int)pscore_ptr[(size_t)y * core_len + dx] - 128;
          score_sum[gidx] = (float)(sc_val * 2);
          has_score[gidx] = 1;
        }
      }
    }
  }

  std::vector<unsigned char> fg_r(n_px, 0), fg_g(n_px, 0), fg_b(n_px, 0), valid_fg(n_px, 0);
  #pragma omp parallel for schedule(static) if(n_px > 50000)
  for (size_t i = 0; i < n_px; ++i) {
    if (acc_w[i] > 0.0f) {
      float inv = 1.0f / acc_w[i];
      fg_r[i] = (unsigned char)std::max(0, std::min(255, (int)std::round(acc_r[i] * inv)));
      fg_g[i] = (unsigned char)std::max(0, std::min(255, (int)std::round(acc_g[i] * inv)));
      fg_b[i] = (unsigned char)std::max(0, std::min(255, (int)std::round(acc_b[i] * inv)));
      valid_fg[i] = 1;
    }
  }
  std::vector<float>().swap(acc_r);
  std::vector<float>().swap(acc_g);
  std::vector<float>().swap(acc_b);
  std::vector<float>().swap(acc_w);

  // 2. Separable box smoothing (33 along x 11 across) on parallax evidence
  const int rx = 16;
  const int ry = 5;
  std::vector<float> tmp_s(n_px, 0.0f);
  std::vector<float> tmp_c(n_px, 0.0f);

  #pragma omp parallel for schedule(static) if(C > 32)
  for (int oy = 0; oy < C; ++oy) {
    const size_t roff = (size_t)oy * L;
    std::vector<float> ps(L + 1, 0.0f), pc(L + 1, 0.0f);
    for (int ox = 0; ox < L; ++ox) {
      ps[ox + 1] = ps[ox] + (has_score[roff + ox] ? score_sum[roff + ox] : 0.0f);
      pc[ox + 1] = pc[ox] + (has_score[roff + ox] ? 1.0f : 0.0f);
    }
    for (int ox = 0; ox < L; ++ox) {
      int x0 = std::max(0, ox - rx);
      int x1 = std::min(L - 1, ox + rx);
      tmp_s[roff + ox] = ps[x1 + 1] - ps[x0];
      tmp_c[roff + ox] = pc[x1 + 1] - pc[x0];
    }
  }

  std::vector<float> s_smooth(n_px, 0.0f);
  #pragma omp parallel for schedule(static) if(L > 32)
  for (int ox = 0; ox < L; ++ox) {
    std::vector<float> ps(C + 1, 0.0f), pc(C + 1, 0.0f);
    for (int oy = 0; oy < C; ++oy) {
      ps[oy + 1] = ps[oy] + tmp_s[(size_t)oy * L + ox];
      pc[oy + 1] = pc[oy] + tmp_c[(size_t)oy * L + ox];
    }
    for (int oy = 0; oy < C; ++oy) {
      int y0 = std::max(0, oy - ry);
      int y1 = std::min(C - 1, oy + ry);
      float cnt = pc[y1 + 1] - pc[y0];
      s_smooth[(size_t)oy * L + ox] = (cnt > 0.5f) ? ((ps[y1 + 1] - ps[y0]) / cnt) : 0.0f;
    }
  }
  std::vector<float>().swap(tmp_s);
  std::vector<float>().swap(tmp_c);
  std::vector<float>().swap(score_sum);

  // Tri-state classification + column-wise top-down ambiguity resolution
  std::vector<signed char> state(n_px, 1);
  std::vector<int> sil(L, C);  // first row of the foreground silhouette in each column
  #pragma omp parallel for schedule(static) if(L > 32)
  for (int ox = 0; ox < L; ++ox) {
    // First assign raw tri-state
    for (int oy = 0; oy < C; ++oy) {
      const size_t gidx = (size_t)oy * L + ox;
      if (!has_score[gidx]) {
        state[gidx] = valid_fg[gidx] ? 1 : -1;
      } else {
        float sv = s_smooth[gidx];
        if (sv > 2.5f) state[gidx] = 1;       // Confident foreground
        else if (sv < -1.5f) state[gidx] = -1; // Confident slower background
        else state[gidx] = 0;                  // Ambiguous (sky, horizontal grass, smooth wood)
      }
    }

    // Find first sustained foreground silhouette (>= 4 consecutive confident FG rows)
    int first_fg_oy = C;
    int run_fg = 0;
    for (int oy = 0; oy < C; ++oy) {
      const size_t gidx = (size_t)oy * L + ox;
      if (!has_score[gidx]) continue;
      if (state[gidx] == 1) {
        ++run_fg;
        if (run_fg >= 4) {
          first_fg_oy = oy - 3;
          break;
        }
      } else {
        run_fg = 0;
      }
    }

    sil[ox] = first_fg_oy;
  }
  std::vector<float>().swap(s_smooth);

  // Smooth the silhouette across columns and raise it: a median over a few columns
  // removes isolated spikes, then the highest point of the neighbourhood (minus a
  // margin) is used, so the smooth tops of the uppermost logs, which give little
  // parallax evidence, still come whole from the strips instead of being cut by a
  // keyframe seen from another viewpoint.
  {
    const int med_r = 6, min_r = 32, margin = 16;
    std::vector<int> med(L, C);
    std::vector<int> win;
    for (int ox = 0; ox < L; ++ox) {
      win.clear();
      for (int k = std::max(0, ox - med_r); k <= std::min(L - 1, ox + med_r); ++k) win.push_back(sil[k]);
      std::nth_element(win.begin(), win.begin() + win.size() / 2, win.end());
      med[ox] = win[win.size() / 2];
    }
    for (int ox = 0; ox < L; ++ox) {
      int m = C;
      for (int k = std::max(0, ox - min_r); k <= std::min(L - 1, ox + min_r); ++k) m = std::min(m, med[k]);
      sil[ox] = (m >= C) ? C : std::max(0, m - margin);
    }
  }

  // Above the silhouette every strip pixel is background (taken from the keyframes),
  // below it every strip pixel is foreground. Recessed logs and the dark gaps between
  // them move slightly slower than the face and used to be classified as background, so
  // keyframe content (seen from another viewpoint) was pasted inside the stack, cutting
  // or duplicating log ends; isolated "foreground" pixels above the stack left fragments
  // of logs floating in the sky.
  #pragma omp parallel for schedule(static) if(L > 32)
  for (int ox = 0; ox < L; ++ox) {
    for (int oy = 0; oy < C; ++oy) {
      const size_t gidx = (size_t)oy * L + ox;
      if (has_score[gidx]) state[gidx] = (oy < sil[ox]) ? -1 : 1;
    }
  }

  // 7x7 majority cleanup + 5x5 feather -> alpha_fg in [0, 1]
  std::vector<float> mask_a(n_px, 1.0f), mask_b(n_px, 1.0f);
  for (size_t i = 0; i < n_px; ++i) mask_a[i] = (state[i] > 0) ? 1.0f : 0.0f;
  std::vector<signed char>().swap(state);

  auto box_filter_2d = [&](const std::vector<float>& src_m, std::vector<float>& dst_m, int rad) {
    std::vector<float> mid(n_px, 0.0f);
    #pragma omp parallel for schedule(static) if(C > 32)
    for (int oy = 0; oy < C; ++oy) {
      const size_t roff = (size_t)oy * L;
      std::vector<float> ps(L + 1, 0.0f);
      for (int ox = 0; ox < L; ++ox) ps[ox + 1] = ps[ox] + src_m[roff + ox];
      for (int ox = 0; ox < L; ++ox) {
        int x0 = std::max(0, ox - rad);
        int x1 = std::min(L - 1, ox + rad);
        mid[roff + ox] = (ps[x1 + 1] - ps[x0]) / (float)(x1 - x0 + 1);
      }
    }
    #pragma omp parallel for schedule(static) if(L > 32)
    for (int ox = 0; ox < L; ++ox) {
      std::vector<float> ps(C + 1, 0.0f);
      for (int oy = 0; oy < C; ++oy) ps[oy + 1] = ps[oy] + mid[(size_t)oy * L + ox];
      for (int oy = 0; oy < C; ++oy) {
        int y0 = std::max(0, oy - rad);
        int y1 = std::min(C - 1, oy + rad);
        dst_m[(size_t)oy * L + ox] = (ps[y1 + 1] - ps[y0]) / (float)(y1 - y0 + 1);
      }
    }
  };

  box_filter_2d(mask_a, mask_b, 3);
  for (size_t i = 0; i < n_px; ++i) mask_a[i] = (mask_b[i] >= 0.5f) ? 1.0f : 0.0f;
  box_filter_2d(mask_a, mask_b, 2); // alpha_fg in mask_b
  std::vector<float>& alpha_fg = mask_b;

  // 3. Prepare sorted full-frame background keyframes & visibility-weighted DP seams
  struct KfInfo {
    const unsigned char* ptr;
    int w;
    int h;
    int n_al;
    int n_ac;
    int al0;
    int al1;
    int ac0;
    float gain;
  };
  std::vector<KfInfo> kfs(n_kf);
  for (int k = 0; k < n_kf; ++k) {
    Rcpp::List kl = keyframes[k];
    Rcpp::RawVector bm = kl["bm"];
    int* dims = INTEGER(bm.attr("dim"));
    kfs[k].ptr = RAW(bm);
    kfs[k].w = dims[1];
    kfs[k].h = dims[2];
    kfs[k].n_al = vertical ? dims[1] : dims[2];
    kfs[k].n_ac = vertical ? dims[2] : dims[1];
    kfs[k].al0 = Rcpp::as<int>(kl["start"]) - al_min;
    kfs[k].al1 = kfs[k].al0 + kfs[k].n_al - 1;
    kfs[k].ac0 = Rcpp::as<int>(kl["off_ac"]) - ac_min;
    kfs[k].gain = 1.0f;
  }
  std::sort(kfs.begin(), kfs.end(), [](const KfInfo& a, const KfInfo& b) {
    return a.al0 < b.al0;
  });

  auto sample_kf = [&](int k, int ox, int oy, float& rr, float& gg, float& bb) -> bool {
    const KfInfo& kf = kfs[k];
    const int x_local = ox - kf.al0;
    const int y_local = oy - kf.ac0;
    if (x_local < 0 || x_local >= kf.n_al || y_local < 0 || y_local >= kf.n_ac) return false;
    const size_t off = vertical
      ? 3 * ((size_t)y_local * kf.w + x_local)
      : 3 * ((size_t)x_local * kf.w + y_local);
    rr = std::min(255.0f, kf.ptr[off + 0] * kf.gain);
    gg = std::min(255.0f, kf.ptr[off + 1] * kf.gain);
    bb = std::min(255.0f, kf.ptr[off + 2] * kf.gain);
    return true;
  };

  // Gentle auto-exposure normalization across consecutive keyframes in visible BG overlaps
  if (n_kf > 1) {
    std::vector<float> rel_gains(n_kf, 1.0f);
    for (int k = 0; k + 1 < n_kf; ++k) {
      int ov_l = std::max(0, std::max(kfs[k].al0, kfs[k + 1].al0));
      int ov_r = std::min(L - 1, std::min(kfs[k].al1, kfs[k + 1].al1));
      double sum_a = 0.0, sum_b = 0.0;
      size_t cnt = 0;
      if (ov_r >= ov_l) {
        for (int pass = 0; pass < 2 && cnt < 64; ++pass) {
          sum_a = 0.0; sum_b = 0.0; cnt = 0;
          for (int oy = 0; oy < C; oy += 2) {
            for (int ox = ov_l; ox <= ov_r; ox += 4) {
              if (pass == 0 && alpha_fg[(size_t)oy * L + ox] >= 0.5f) continue;
              float ra, ga, ba, rb, gb, bb;
              if (sample_kf(k, ox, oy, ra, ga, ba) && sample_kf(k + 1, ox, oy, rb, gb, bb)) {
                double la = 0.299 * ra + 0.587 * ga + 0.114 * ba;
                double lb = 0.299 * rb + 0.587 * gb + 0.114 * bb;
                if (la > 8.0 && lb > 8.0 && la < 248.0 && lb < 248.0) {
                  sum_a += la;
                  sum_b += lb;
                  ++cnt;
                }
              }
            }
          }
        }
      }
      float ratio_ab = (cnt >= 32 && sum_b > 1e-3) ? (float)(sum_a / sum_b) : 1.0f;
      ratio_ab = std::max(0.90f, std::min(1.11f, ratio_ab));
      rel_gains[k + 1] = rel_gains[k] * ratio_ab;
    }
    std::vector<float> sorted_g = rel_gains;
    std::sort(sorted_g.begin(), sorted_g.end());
    float med_g = sorted_g[n_kf / 2];
    if (med_g > 1e-3f) {
      for (int k = 0; k < n_kf; ++k) {
        kfs[k].gain = std::max(0.84f, std::min(1.18f, rel_gains[k] / med_g));
      }
    }
  }

  // Visibility-weighted Efros-Freeman DP minimum-error vertical seam between kfs[k] and kfs[k+1]
  std::vector<std::vector<int>> seams(std::max(0, n_kf - 1), std::vector<int>(C, 0));
  for (int k = 0; k + 1 < n_kf; ++k) {
    int ov_l = std::max(0, std::max(kfs[k].al0, kfs[k + 1].al0));
    int ov_r = std::min(L - 1, std::min(kfs[k].al1, kfs[k + 1].al1));
    if (ov_r <= ov_l) {
      int mid = (kfs[k].al1 + kfs[k + 1].al0) / 2;
      std::fill(seams[k].begin(), seams[k].end(), mid);
      continue;
    }
    int margin = (int)std::round(0.175 * (ov_r - ov_l));
    int s_l = ov_l + margin;
    int s_r = ov_r - margin;
    if (s_r < s_l) { s_l = ov_l; s_r = ov_r; }
    const int sw = s_r - s_l + 1;

    std::vector<float> dp((size_t)C * sw, 0.0f);
    std::vector<signed char> back((size_t)C * sw, 0);

    for (int oy = 0; oy < C; ++oy) {
      const size_t roff = (size_t)oy * L;
      for (int ix = 0; ix < sw; ++ix) {
        const int ox = s_l + ix;
        float ra, ga, ba, rb, gb, bb;
        bool oka = sample_kf(k, ox, oy, ra, ga, ba);
        bool okb = sample_kf(k + 1, ox, oy, rb, gb, bb);
        float c_px = 1e5f;
        if (oka && okb) {
          float vis_w = 1.05f - 0.95f * alpha_fg[roff + ox];
          c_px = (std::abs(ra - rb) + std::abs(ga - gb) + std::abs(ba - bb)) * vis_w;
        } else if (oka || okb) {
          c_px = 5e4f;
        }

        if (oy == 0) {
          dp[ix] = c_px;
        } else {
          const float* prev = dp.data() + (size_t)(oy - 1) * sw;
          int best_d = 0;
          float best_v = prev[ix];
          if (ix > 0 && prev[ix - 1] < best_v) {
            best_v = prev[ix - 1];
            best_d = -1;
          }
          if (ix + 1 < sw && prev[ix + 1] < best_v) {
            best_v = prev[ix + 1];
            best_d = 1;
          }
          dp[(size_t)oy * sw + ix] = c_px + best_v;
          back[(size_t)oy * sw + ix] = (signed char)best_d;
        }
      }
    }

    int best_ix = 0;
    float best_end = dp[(size_t)(C - 1) * sw];
    for (int ix = 1; ix < sw; ++ix) {
      float v = dp[(size_t)(C - 1) * sw + ix];
      if (v < best_end) {
        best_end = v;
        best_ix = ix;
      }
    }
    seams[k][C - 1] = s_l + best_ix;
    for (int oy = C - 1; oy > 0; --oy) {
      best_ix += (int)back[(size_t)oy * sw + best_ix];
      best_ix = std::max(0, std::min(sw - 1, best_ix));
      seams[k][oy - 1] = s_l + best_ix;
    }
  }

  // 4. Final OpenMP composite: sharp 1:1 foreground over sharp 1:1 DP-stitched background
  Rcpp::RawVector out(n_px * 3);
  unsigned char* dst = RAW(out);
  const int seam_feather = std::max(2, std::min(blend, 6));

  #pragma omp parallel for schedule(static) if(C > 32)
  for (int oy = 0; oy < C; ++oy) {
    const size_t roff = (size_t)oy * L;
    for (int ox = 0; ox < L; ++ox) {
      const size_t gidx = roff + ox;
      const size_t d_idx = vertical
        ? ((size_t)oy * out_w + ox)
        : ((size_t)ox * out_w + oy);

      if (valid_fg[gidx] == 0) {
        dst[d_idx]            = 0;
        dst[d_idx + n_px]     = 0;
        dst[d_idx + 2 * n_px] = 0;
        continue;
      }

      float afg = alpha_fg[gidx];
      float fr = (float)fg_r[gidx];
      float fg = (float)fg_g[gidx];
      float fb = (float)fg_b[gidx];

      if (afg < 0.999f) {
        // Locate active keyframe via DP seams
        int k_sel = n_kf - 1;
        for (int k = 0; k + 1 < n_kf; ++k) {
          if (ox <= seams[k][oy]) {
            k_sel = k;
            break;
          }
        }

        float br = 0.0f, bg_c = 0.0f, bb = 0.0f;
        bool ok_bg = sample_kf(k_sel, ox, oy, br, bg_c, bb);

        // Narrow feather right across the DP minimum-error seam
        if (ok_bg && seam_feather > 0) {
          if (k_sel + 1 < n_kf) {
            int dist_r = seams[k_sel][oy] - ox;
            if (dist_r >= 0 && dist_r < seam_feather) {
              float r2, g2, b2;
              if (sample_kf(k_sel + 1, ox, oy, r2, g2, b2)) {
                float w2 = 0.5f * (float)(seam_feather - dist_r) / (float)seam_feather;
                br = (1.0f - w2) * br + w2 * r2;
                bg_c = (1.0f - w2) * bg_c + w2 * g2;
                bb = (1.0f - w2) * bb + w2 * b2;
              }
            }
          }
          if (k_sel > 0) {
            int dist_l = ox - seams[k_sel - 1][oy];
            if (dist_l > 0 && dist_l <= seam_feather) {
              float r1, g1, b1;
              if (sample_kf(k_sel - 1, ox, oy, r1, g1, b1)) {
                float w1 = 0.5f * (float)(seam_feather - dist_l + 1) / (float)seam_feather;
                br = (1.0f - w1) * br + w1 * r1;
                bg_c = (1.0f - w1) * bg_c + w1 * g1;
                bb = (1.0f - w1) * bb + w1 * b1;
              }
            }
          }
        }

        // Fallback to any covering keyframe if k_sel was out of vertical bounds
        if (!ok_bg) {
          for (int k = 0; k < n_kf; ++k) {
            if (sample_kf(k, ox, oy, br, bg_c, bb)) {
              ok_bg = true;
              break;
            }
          }
        }

        if (ok_bg) {
          fr = afg * fr + (1.0f - afg) * br;
          fg = afg * fg + (1.0f - afg) * bg_c;
          fb = afg * fb + (1.0f - afg) * bb;
        }
      }

      dst[d_idx]            = (unsigned char)std::max(0, std::min(255, (int)std::round(fr)));
      dst[d_idx + n_px]     = (unsigned char)std::max(0, std::min(255, (int)std::round(fg)));
      dst[d_idx + 2 * n_px] = (unsigned char)std::max(0, std::min(255, (int)std::round(fb)));
    }
  }

  out.attr("dim") = Rcpp::IntegerVector::create(out_w, out_h, 3);
  return out;
}
