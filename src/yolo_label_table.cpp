// yolo_label_table.cpp - fast, parallel reader of YOLO label files.
//
// Reads every label file once (OpenMP over files) and returns one row per object with
// the class id, the number of values on the line, the normalized bounding box
// (centre, width, height) and the normalized area. It understands the four YOLO label
// layouts:
//   detect   class xc yc w h                          (5 values)
//   segment  class x1 y1 x2 y2 ... xn yn              (odd number >= 7)
//   obb      class x1 y1 x2 y2 x3 y3 x4 y4            (9 values)
//   pose     class xc yc w h px1 py1 [v1] ...          (5 + 2k or 5 + 3k values)
// For polygons (segment/obb) the box is the polygon's extent and the area is its
// shoelace area; for boxes (detect/pose) the area is w * h.
//
// File paths are expected in UTF-8 and opened with _wfopen() on Windows, so that
// folders with accents or other non-ASCII characters work.

// [[Rcpp::plugins(openmp)]]
// [[Rcpp::plugins(cpp17)]]

#include <Rcpp.h>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <string>
#include <vector>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#endif

namespace {

FILE* open_utf8(const std::string& path) {
#ifdef _WIN32
  int n = MultiByteToWideChar(CP_UTF8, 0, path.c_str(), -1, NULL, 0);
  if (n > 0) {
    std::wstring w(n, L'\0');
    MultiByteToWideChar(CP_UTF8, 0, path.c_str(), -1, &w[0], n);
    FILE* fp = _wfopen(w.c_str(), L"rb");
    if (fp) return fp;
  }
  return std::fopen(path.c_str(), "rb");  // fall back to the native code page
#else
  return std::fopen(path.c_str(), "rb");
#endif
}

bool read_all(const std::string& path, std::string& buf) {
  buf.clear();
  FILE* fp = open_utf8(path);
  if (!fp) return false;
  char chunk[65536];
  size_t n;
  while ((n = std::fread(chunk, 1, sizeof(chunk), fp)) > 0) buf.append(chunk, n);
  std::fclose(fp);
  return true;
}

inline bool is_sep(char c) { return c == ' ' || c == '\t' || c == '\r' || c == '\n' || c == ','; }

// Locale-free decimal parser (sign, digits, '.', digits, optional exponent). The
// mantissa is accumulated as an integer and scaled once, which keeps full double
// precision for the 5-8 significant digits of YOLO labels. Much faster than strtod()
// on MinGW, which consults the locale (and takes a lock) on every call.
inline bool parse_num(const char*& p, const char* end, double& out) {
  static const double p10[] = {1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10,
                               1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18};
  const char* s = p;
  bool neg = false;
  if (p < end && (*p == '-' || *p == '+')) { neg = (*p == '-'); ++p; }
  unsigned long long mant = 0;
  int ndig = 0, scale = 0;
  bool any = false;
  while (p < end && *p >= '0' && *p <= '9') {
    if (ndig < 18) { mant = mant * 10 + (*p - '0'); ++ndig; } else { ++scale; }
    any = true; ++p;
  }
  if (p < end && *p == '.') {
    ++p;
    while (p < end && *p >= '0' && *p <= '9') {
      if (ndig < 18) { mant = mant * 10 + (*p - '0'); ++ndig; --scale; }
      any = true; ++p;
    }
  }
  if (!any) { p = s; while (p < end && !is_sep(*p)) ++p; return false; }
  if (p < end && (*p == 'e' || *p == 'E')) {
    ++p;
    bool eneg = false;
    if (p < end && (*p == '-' || *p == '+')) { eneg = (*p == '-'); ++p; }
    int e = 0;
    bool edig = false;
    while (p < end && *p >= '0' && *p <= '9') { if (e < 10000) e = e * 10 + (*p - '0'); edig = true; ++p; }
    if (!edig) { while (p < end && !is_sep(*p)) ++p; return false; }
    scale += eneg ? -e : e;
  }
  if (p < end && !is_sep(*p)) { while (p < end && !is_sep(*p)) ++p; return false; }
  double v = static_cast<double>(mant);
  if (scale > 0) v *= (scale <= 18) ? p10[scale] : std::pow(10.0, scale);
  else if (scale < 0) v /= (-scale <= 18) ? p10[-scale] : std::pow(10.0, -scale);
  out = neg ? -v : v;
  return std::isfinite(out);
}

struct Obj {
  int cls;
  int nval;
  double xc, yc, w, h, area;
};

struct FileOut {
  std::vector<Obj> objs;
  int bad_lines = 0;
  bool exists = false;
};

}  // namespace

// [[Rcpp::export]]
Rcpp::List yolo_label_table_cpp(Rcpp::CharacterVector files,
                                std::string task = "auto",
                                int num_threads = 0) {
  const int n = files.size();
  std::vector<std::string> paths(n);
  for (int i = 0; i < n; ++i) {
    paths[i] = Rcpp::as<std::string>(files[i]);
  }
  const int mode = task == "detect" ? 1 : task == "segment" ? 2 : task == "obb" ? 3 :
                   task == "pose" ? 4 : 0;  // 0 = infer per line

  std::vector<FileOut> out(n);
  int nth = 1;
#ifdef _OPENMP
  nth = num_threads > 0 ? num_threads : std::max(1, omp_get_max_threads());
#endif

#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(dynamic, 16) if (n > 8)
#endif
  for (int i = 0; i < n; ++i) {
    std::string buf;
    FileOut& fo = out[i];
    if (paths[i].empty() || !read_all(paths[i], buf)) continue;
    fo.exists = true;
    std::vector<double> v;
    v.reserve(64);
    const char* p = buf.data();
    const char* end = p + buf.size();
    while (p < end) {
      // one line
      v.clear();
      bool ok = true;
      while (p < end && *p != '\n' && *p != '\r') {
        while (p < end && (*p == ' ' || *p == '\t' || *p == ',')) p++;
        if (p >= end || *p == '\n' || *p == '\r') break;
        double x;
        if (!parse_num(p, end, x)) {
          ok = false;
          while (p < end && *p != '\n' && *p != '\r') p++;
          break;
        }
        v.push_back(x);
      }
      while (p < end && (*p == '\n' || *p == '\r')) p++;
      if (v.empty()) continue;            // blank line
      const int k = static_cast<int>(v.size());
      if (!ok || k < 5 || v[0] < 0 || std::floor(v[0]) != v[0]) { fo.bad_lines++; continue; }

      int m = mode;
      if (m == 0) m = (k == 5) ? 1 : (k == 9) ? 3 : (k % 2 == 1 && k >= 7) ? 2 : 4;
      Obj o{static_cast<int>(v[0]), k, 0, 0, 0, 0, 0};
      if ((m == 2 || m == 3) && k >= 7 && k % 2 == 1) {
        double x0 = v[1], x1 = v[1], y0 = v[2], y1 = v[2], a = 0;
        const int np = (k - 1) / 2;
        for (int j = 0; j < np; ++j) {
          const double xa = v[1 + 2 * j], ya = v[2 + 2 * j];
          const double xb = v[1 + 2 * ((j + 1) % np)], yb = v[2 + 2 * ((j + 1) % np)];
          x0 = std::min(x0, xa); x1 = std::max(x1, xa);
          y0 = std::min(y0, ya); y1 = std::max(y1, ya);
          a += xa * yb - xb * ya;
        }
        o.xc = (x0 + x1) / 2; o.yc = (y0 + y1) / 2;
        o.w = x1 - x0; o.h = y1 - y0; o.area = std::fabs(a) / 2;
      } else {
        o.xc = v[1]; o.yc = v[2]; o.w = v[3]; o.h = v[4]; o.area = v[3] * v[4];
      }
      fo.objs.push_back(o);
    }
  }

  // flatten
  size_t total = 0;
  for (const auto& fo : out) total += fo.objs.size();
  Rcpp::IntegerVector file(total), cls(total), nval(total);
  Rcpp::NumericVector xc(total), yc(total), w(total), h(total), area(total);
  Rcpp::IntegerVector n_obj(n), bad(n);
  Rcpp::LogicalVector exists(n);
  size_t r = 0;
  for (int i = 0; i < n; ++i) {
    const FileOut& fo = out[i];
    n_obj[i] = static_cast<int>(fo.objs.size());
    bad[i] = fo.bad_lines;
    exists[i] = fo.exists;
    for (const Obj& o : fo.objs) {
      file[r] = i + 1; cls[r] = o.cls; nval[r] = o.nval;
      xc[r] = o.xc; yc[r] = o.yc; w[r] = o.w; h[r] = o.h; area[r] = o.area;
      ++r;
    }
  }
  Rcpp::DataFrame objects = Rcpp::DataFrame::create(
      Rcpp::Named("file") = file, Rcpp::Named("class_id") = cls,
      Rcpp::Named("n_values") = nval, Rcpp::Named("xc") = xc, Rcpp::Named("yc") = yc,
      Rcpp::Named("w") = w, Rcpp::Named("h") = h, Rcpp::Named("area") = area);
  Rcpp::DataFrame per_file = Rcpp::DataFrame::create(
      Rcpp::Named("n_objects") = n_obj, Rcpp::Named("bad_lines") = bad,
      Rcpp::Named("exists") = exists);
  return Rcpp::List::create(Rcpp::Named("objects") = objects,
                            Rcpp::Named("files") = per_file);
}

// Rasterise a polygon into a w x h logical mask (pliman layout: rows = x, columns = y).
// Pixel (i, j) is inside when its centre (i, j), in the same 1-based pixel coordinates as
// the vertices, is inside the polygon (even-odd rule). Scanline fill: O(h x vertices).
// Always returns exactly w x h, whatever the extent of the polygon.
// [[Rcpp::export]]
Rcpp::LogicalMatrix polygon_mask_cpp(Rcpp::NumericVector x, Rcpp::NumericVector y, int w, int h) {
  Rcpp::LogicalMatrix m(std::max(0, w), std::max(0, h));
  const int n = std::min(x.size(), y.size());
  if (n < 3 || w <= 0 || h <= 0) return m;
  std::vector<double> xs;
  xs.reserve(n);
  for (int j = 1; j <= h; ++j) {
    const double yc = static_cast<double>(j);
    xs.clear();
    for (int k = 0; k < n; ++k) {
      const double x0 = x[k], y0 = y[k];
      const double x1 = x[(k + 1) % n], y1 = y[(k + 1) % n];
      if ((y0 <= yc && y1 > yc) || (y1 <= yc && y0 > yc)) {
        xs.push_back(x0 + (yc - y0) * (x1 - x0) / (y1 - y0));
      }
    }
    if (xs.size() < 2) continue;
    std::sort(xs.begin(), xs.end());
    for (size_t k = 0; k + 1 < xs.size(); k += 2) {
      int a = static_cast<int>(std::ceil(xs[k]));
      int b = static_cast<int>(std::floor(xs[k + 1]));
      a = std::max(a, 1);
      b = std::min(b, w);
      for (int i = a; i <= b; ++i) m(i - 1, j - 1) = true;
    }
  }
  return m;
}
