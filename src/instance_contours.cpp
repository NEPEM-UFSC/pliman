// [[Rcpp::plugins(openmp)]]
#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// =============================================================================
// Contours of instance label images (YOLO / SAM / StarDist instance masks)
//
// extract_contours_cpp() and the R helper .mask_contour_parts() scan the whole label
// image once per call and, for the parts, once per instance from R. For instance
// masks every label occupies a small region of the image, so here each label is
// processed only inside its own bounding region, and labels are processed in parallel
// (OpenMP). The outputs are identical, point by point, to those of the original code:
//
//   * instance_contours_cpp(labels)  ==  extract_contours_cpp(labels)
//   * instance_contour_parts_cpp(labels, boxes...)  ==  .mask_contour_parts() (R)
//
// Both use the same 8-neighbour boundary tracing as extract_contours_cpp().
// =============================================================================

namespace {

const int DR[8] = {-1, -1,  0,  1, 1, 1, 0, -1};
const int DC[8] = { 0,  1,  1,  1, 0,-1,-1, -1};

// A rectangular frame of the label image (0-based, inclusive bounds).
struct Frame {
  int r0, r1, c0, c1;
};

// Pixel (r, c) of the frame belongs to the region being traced?
// `in_region` must return false for pixels outside the frame.
template <class InRegion>
void trace_boundary(const Frame& f, int sr, int sc, InRegion in_region,
                    std::vector<int>& bx, std::vector<int>& by) {
  bx.clear();
  by.clear();
  bx.push_back(sr);
  by.push_back(sc);

  int curr_r = sr, curr_c = sc;
  int backtrack = 6;  // background guaranteed to the west (column-major scan)
  int next_r = -1, next_c = -1, next_backtrack = -1;
  bool found = false;

  for (int i = 1; i <= 8; i++) {
    int dir = backtrack + i;
    if (dir >= 8) dir -= 8;
    int nr = curr_r + DR[dir];
    int nc = curr_c + DC[dir];
    if (nr >= f.r0 && nr <= f.r1 && nc >= f.c0 && nc <= f.c1 && in_region(nr, nc)) {
      next_r = nr; next_c = nc;
      next_backtrack = dir + 4;
      if (next_backtrack >= 8) next_backtrack -= 8;
      found = true;
      break;
    }
  }
  if (!found || (next_r == sr && next_c == sc)) return;

  const int second_r = next_r, second_c = next_c;
  curr_r = next_r; curr_c = next_c;
  backtrack = next_backtrack;
  bx.push_back(curr_r);
  by.push_back(curr_c);

  const long long max_iter = (long long)(f.r1 - f.r0 + 1) * (long long)(f.c1 - f.c0 + 1);
  long long iter = 0;
  while (iter < max_iter) {
    iter++;
    bool step_found = false;
    for (int i = 1; i <= 8; i++) {
      int dir = backtrack + i;
      if (dir >= 8) dir -= 8;
      int nr = curr_r + DR[dir];
      int nc = curr_c + DC[dir];
      if (nr >= f.r0 && nr <= f.r1 && nc >= f.c0 && nc <= f.c1 && in_region(nr, nc)) {
        next_r = nr; next_c = nc;
        next_backtrack = dir + 4;
        if (next_backtrack >= 8) next_backtrack -= 8;
        step_found = true;
        break;
      }
    }
    if (!step_found) break;
    if (curr_r == sr && curr_c == sc && next_r == second_r && next_c == second_c) break;
    curr_r = next_r; curr_c = next_c;
    backtrack = next_backtrack;
    bx.push_back(curr_r);
    by.push_back(curr_c);
  }
}

// 8-connected pieces of the pixels equal to `id` inside frame `f`, found in
// column-major order of their first pixel (the order of bwlabel_cpp()).
// For each piece: its size and its first pixel. `seen` is a scratch buffer.
struct Piece {
  int size, r, c;
};

// Scratch buffers of one thread for find_pieces().
struct RunScratch {
  std::vector<int> rs, re, rc, parent, comp, size;
};

static inline int uf_find(std::vector<int>& p, int x) {
  while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; }
  return x;
}

// Run-length labelling (as in bwlabel_cpp()): the runs of `id` in each column of the
// frame are joined to the 8-adjacent runs of the previous column with union-find. The
// first run of a piece (in column-major order) holds its first pixel, so the pieces
// come out in the same order, with the same first pixel, as a column-major flood fill.
void find_pieces(const int* ptr, int nrow, const Frame& f, int id,
                 RunScratch& s, std::vector<Piece>& pieces, long long* n_pixels) {
  s.rs.clear(); s.re.clear(); s.rc.clear(); s.parent.clear();
  pieces.clear();
  int prev_from = 0, prev_to = 0;  // runs of the previous column: [prev_from, prev_to)
  for (int c = f.c0; c <= f.c1; c++) {
    const int* col = ptr + (size_t)c * nrow;
    const int cur_from = (int)s.rs.size();
    int pj = prev_from;
    int r = f.r0;
    while (r <= f.r1) {
      if (col[r] != id) { r++; continue; }
      const int st = r;
      while (r <= f.r1 && col[r] == id) r++;
      const int en = r - 1;
      const int me = (int)s.rs.size();
      s.rs.push_back(st); s.re.push_back(en); s.rc.push_back(c);
      s.parent.push_back(me);
      // 8-connectivity: previous-column runs overlapping [st - 1, en + 1]
      while (pj < prev_to && s.re[pj] < st - 1) pj++;
      for (int j = pj; j < prev_to && s.rs[j] <= en + 1; j++) {
        int a = uf_find(s.parent, j), b = uf_find(s.parent, me);
        if (a == b) continue;
        if (a < b) s.parent[b] = a; else s.parent[a] = b;
      }
    }
    prev_from = cur_from;
    prev_to = (int)s.rs.size();
  }
  const int n_runs = (int)s.rs.size();
  s.comp.assign(n_runs, -1);
  long long npx = 0;
  for (int i = 0; i < n_runs; i++) {
    const int root = uf_find(s.parent, i);
    // the root is the smallest run index of the piece, i.e. its first run
    if (s.comp[root] < 0) {
      s.comp[root] = (int)pieces.size();
      pieces.push_back(Piece{0, s.rs[root], s.rc[root]});
    }
    const int len = s.re[i] - s.rs[i] + 1;
    pieces[s.comp[root]].size += len;
    npx += len;
  }
  if (n_pixels) *n_pixels = npx;
}

// Bounding frame of every label value 1..max_label (r0 = -1 when absent).
// Frames of the labels found in columns [c_from, c_to); the table grows with the
// largest label met so far.
void label_frames_cols(const int* ptr, int nrow, int c_from, int c_to,
                       std::vector<Frame>& frames) {
  frames.assign(1, Frame{-1, -1, -1, -1});
  for (int c = c_from; c < c_to; c++) {
    const int* col = ptr + (size_t)c * nrow;
    for (int r = 0; r < nrow; r++) {
      const int id = col[r];
      if (id <= 0) continue;
      if ((size_t)id >= frames.size()) frames.resize((size_t)id + 1, Frame{-1, -1, -1, -1});
      Frame& f = frames[id];
      if (f.r0 < 0) { f.r0 = f.r1 = r; f.c0 = f.c1 = c; continue; }
      if (r < f.r0) f.r0 = r;
      if (r > f.r1) f.r1 = r;
      if (c > f.c1) f.c1 = c;  // columns are visited in increasing order
    }
  }
}

// Bounding frame of every label value 1..max_label (r0 = -1 when absent). Blocks of
// columns are scanned in parallel and their frames merged.
int label_frames(const int* ptr, int nrow, int ncol, std::vector<Frame>& frames) {
  int n_blocks = 1;
  #ifdef _OPENMP
  if ((long long)nrow * ncol >= 200000LL) n_blocks = std::max(1, std::min(omp_get_max_threads(), ncol));
  #endif
  if (n_blocks == 1) {
    label_frames_cols(ptr, nrow, 0, ncol, frames);
  } else {
    std::vector<std::vector<Frame> > part(n_blocks);
    #ifdef _OPENMP
    #pragma omp parallel for schedule(static, 1) num_threads(n_blocks)
    #endif
    for (int b = 0; b < n_blocks; b++) {
      const int c_from = (int)((long long)ncol * b / n_blocks);
      const int c_to = (int)((long long)ncol * (b + 1) / n_blocks);
      label_frames_cols(ptr, nrow, c_from, c_to, part[b]);
    }
    size_t n = 1;
    for (int b = 0; b < n_blocks; b++) n = std::max(n, part[b].size());
    frames.assign(n, Frame{-1, -1, -1, -1});
    for (int b = 0; b < n_blocks; b++) {   // blocks in column order
      for (size_t id = 1; id < part[b].size(); id++) {
        const Frame& p = part[b][id];
        if (p.r0 < 0) continue;
        Frame& f = frames[id];
        if (f.r0 < 0) { f = p; continue; }
        f.r0 = std::min(f.r0, p.r0);
        f.r1 = std::max(f.r1, p.r1);
        f.c1 = std::max(f.c1, p.c1);
      }
    }
  }
  int max_label = 0;
  for (size_t id = 1; id < frames.size(); id++) if (frames[id].r0 >= 0) max_label = (int)id;
  frames.resize((size_t)max_label + 1);
  return max_label;
}

} // namespace

//' Contours of the labels of an instance label image (fast)
//'
//' Same output as `extract_contours_cpp()`: a list with one slot per label value
//' (`NULL` for absent labels) holding the boundary of the largest 8-connected piece of
//' that label, as an integer matrix with columns `x` and `y`. Each label is processed
//' only inside its bounding region, and labels are processed in parallel.
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List instance_contours_cpp(IntegerMatrix labels) {
  const int nrow = labels.nrow(), ncol = labels.ncol();
  const int* ptr = INTEGER(labels);
  std::vector<Frame> frames;
  const int max_label = label_frames(ptr, nrow, ncol, frames);

  std::vector<std::vector<int> > out_x(max_label + 1), out_y(max_label + 1);
  const Frame full{0, nrow - 1, 0, ncol - 1};

  #ifdef _OPENMP
  #pragma omp parallel if(max_label > 1)
  #endif
  {
    RunScratch scratch;
    std::vector<Piece> pieces;
    #ifdef _OPENMP
    #pragma omp for schedule(dynamic, 1)
    #endif
    for (int id = 1; id <= max_label; id++) {
      const Frame& f = frames[id];
      if (f.r0 < 0) continue;
      find_pieces(ptr, nrow, f, id, scratch, pieces, NULL);
      if (pieces.empty()) continue;
      // largest piece; ties keep the first one met in column-major order
      int best = 0;
      for (size_t i = 1; i < pieces.size(); i++) if (pieces[i].size > pieces[best].size) best = (int)i;
      auto in_region = [ptr, nrow, id](int r, int c) { return ptr[(size_t)c * nrow + r] == id; };
      trace_boundary(full, pieces[best].r, pieces[best].c, in_region, out_x[id], out_y[id]);
    }
  }

  List out_list(max_label);
  CharacterVector col_names = CharacterVector::create("x", "y");
  for (int id = 1; id <= max_label; id++) {
    const int n_points = (int)out_x[id].size();
    if (n_points == 0) continue;
    IntegerMatrix m(n_points, 2);
    int* mp = INTEGER(m);
    for (int j = 0; j < n_points; j++) {
      mp[j] = out_x[id][j] + 1;          // 1-based pixel coordinates
      mp[j + n_points] = out_y[id][j] + 1;
    }
    colnames(m) = col_names;
    out_list[id - 1] = m;
  }
  return out_list;
}

//' Every piece of each instance mask, for drawing (fast)
//'
//' Same output as the R helper `.mask_contour_parts()` (before this function existed):
//' for each instance `k` in `1..num_inst`, an empty list when its mask (inside its box
//' plus an 8-pixel margin) has fewer than two 8-connected pieces or none large enough,
//' and otherwise the contours (double matrices with columns `x`, `y`) of the pieces with
//' at least `max(50, 0.02 * n)` pixels, largest first.
//' @keywords internal
//' @noRd
// [[Rcpp::export]]
List instance_contour_parts_cpp(IntegerMatrix labels, int num_inst, bool use_boxes,
                                NumericVector xmin, NumericVector ymin,
                                NumericVector xmax, NumericVector ymax) {
  const int nrow = labels.nrow(), ncol = labels.ncol();
  const int* ptr = INTEGER(labels);
  if (num_inst < 1) return List(0);
  if (use_boxes && (xmin.size() < num_inst || ymin.size() < num_inst ||
                    xmax.size() < num_inst || ymax.size() < num_inst)) {
    use_boxes = false;
  }

  // frame of each instance (0-based); valid = false -> empty list()
  std::vector<Frame> frames(num_inst);
  std::vector<char> valid(num_inst, 1);
  for (int k = 0; k < num_inst; k++) {
    if (!use_boxes) { frames[k] = Frame{0, nrow - 1, 0, ncol - 1}; continue; }
    double vx0 = xmin[k], vx1 = xmax[k], vy0 = ymin[k], vy1 = ymax[k];
    if (!std::isfinite(vx0) || !std::isfinite(vx1) || !std::isfinite(vy0) || !std::isfinite(vy1)) {
      valid[k] = 0; continue;
    }
    // same 1-based bounds as the R code, then converted to 0-based
    double r0 = std::max(1.0, std::floor(vx0) - 8.0);
    double r1 = std::min((double)nrow, std::ceil(vx1) + 8.0);
    double c0 = std::max(1.0, std::floor(vy0) - 8.0);
    double c1 = std::min((double)ncol, std::ceil(vy1) + 8.0);
    if (r1 < r0 || c1 < c0) { valid[k] = 0; continue; }
    frames[k] = Frame{(int)r0 - 1, (int)r1 - 1, (int)c0 - 1, (int)c1 - 1};
  }

  std::vector<std::vector<std::vector<int> > > parts_x(num_inst), parts_y(num_inst);

  #ifdef _OPENMP
  #pragma omp parallel if(num_inst > 1)
  #endif
  {
    RunScratch scratch;
    std::vector<Piece> pieces;
    std::vector<int> bx, by;
    #ifdef _OPENMP
    #pragma omp for schedule(dynamic, 1)
    #endif
    for (int k = 0; k < num_inst; k++) {
      if (!valid[k]) continue;
      const Frame& f = frames[k];
      const int id = k + 1;
      long long n_k = 0;
      find_pieces(ptr, nrow, f, id, scratch, pieces, &n_k);
      if (n_k == 0 || pieces.size() <= 1) continue;
      const double thr = std::max(50.0, 0.02 * (double)n_k);
      std::vector<int> keep;
      for (size_t i = 0; i < pieces.size(); i++) if ((double)pieces[i].size >= thr) keep.push_back((int)i);
      if (keep.empty()) continue;
      // largest first; ties keep the order of the labels (stable, as order() in R)
      std::stable_sort(keep.begin(), keep.end(), [&pieces](int a, int b) {
        return pieces[a].size > pieces[b].size;
      });
      auto in_region = [ptr, nrow, id](int r, int c) { return ptr[(size_t)c * nrow + r] == id; };
      for (int i : keep) {
        trace_boundary(f, pieces[i].r, pieces[i].c, in_region, bx, by);
        if (bx.size() < 3) continue;
        parts_x[k].push_back(bx);
        parts_y[k].push_back(by);
      }
    }
  }

  // The R code shifted the contours by the box offset, a double when boxes are used
  // (floor()), so those contours are double matrices; without boxes they stay integer.
  List out(num_inst);
  CharacterVector col_names = CharacterVector::create("x", "y");
  for (int k = 0; k < num_inst; k++) {
    const size_t np = parts_x[k].size();
    List pk(np);
    for (size_t i = 0; i < np; i++) {
      const std::vector<int>& vx = parts_x[k][i];
      const std::vector<int>& vy = parts_y[k][i];
      const int n_points = (int)vx.size();
      if (use_boxes) {
        NumericMatrix m(n_points, 2);
        double* mp = REAL(m);
        for (int j = 0; j < n_points; j++) {
          mp[j] = (double)(vx[j] + 1);    // 1-based pixel coordinates
          mp[j + n_points] = (double)(vy[j] + 1);
        }
        colnames(m) = col_names;
        pk[i] = m;
      } else {
        IntegerMatrix m(n_points, 2);
        int* mp = INTEGER(m);
        for (int j = 0; j < n_points; j++) {
          mp[j] = vx[j] + 1;              // 1-based pixel coordinates
          mp[j + n_points] = vy[j] + 1;
        }
        colnames(m) = col_names;
        pk[i] = m;
      }
    }
    out[k] = pk;
  }
  return out;
}
