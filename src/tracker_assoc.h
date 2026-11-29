// Motion model and assignment used by the video tracker (tracker.cpp):
//  * constant-velocity Kalman filter on (cx, cy, w, h), with the noise model of
//    ByteTrack / BoT-SORT;
//  * optimal (Hungarian) or greedy assignment over a sparse list of gated pairs.
// Header only, no dependencies beyond the C++ standard library.
#ifndef PLIMAN_TRACKER_ASSOC_H
#define PLIMAN_TRACKER_ASSOC_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace plmtrk {

// ---------------------------------------------------------------------------
// Kalman filter.
// The usual 8-state filter [cx, cy, w, h, vcx, vcy, vw, vh] has a transition matrix
// that only couples each coordinate with its own velocity, and diagonal initial,
// process and measurement noise. It therefore factorises exactly into four independent
// 2-state (position, velocity) filters, which avoids any matrix inversion.
// ---------------------------------------------------------------------------
struct Kalman1D {
  double x = 0.0, v = 0.0;                    // state
  double pxx = 1.0, pxv = 0.0, pvv = 1.0;     // covariance

  void init(double z, double std_pos, double std_vel) {
    x = z;
    v = 0.0;
    pxx = std_pos * std_pos;
    pxv = 0.0;
    pvv = std_vel * std_vel;
  }
  // One step with unit time interval.
  void predict(double std_pos, double std_vel) {
    x += v;
    const double nxx = pxx + 2.0 * pxv + pvv + std_pos * std_pos;
    const double nxv = pxv + pvv;
    pvv += std_vel * std_vel;
    pxx = nxx;
    pxv = nxv;
  }
  void update(double z, double std_meas) {
    const double s = pxx + std_meas * std_meas;
    if (!(s > 0.0)) return;
    const double kx = pxx / s;
    const double kv = pxv / s;
    const double innov = z - x;
    x += kx * innov;
    v += kv * innov;
    const double oxx = pxx, oxv = pxv;
    pxx = (1.0 - kx) * oxx;
    pxv = (1.0 - kx) * oxv;
    pvv = pvv - kv * oxv;
  }
};

static const double kStdPos = 1.0 / 20.0;
static const double kStdVel = 1.0 / 160.0;

struct KalmanBox {
  Kalman1D cx, cy, w, h;

  void init(double zcx, double zcy, double zw, double zh) {
    const double sw = std::max(1.0, zw), sh = std::max(1.0, zh);
    cx.init(zcx, 2.0 * kStdPos * sw, 10.0 * kStdVel * sw);
    w.init(zw, 2.0 * kStdPos * sw, 10.0 * kStdVel * sw);
    cy.init(zcy, 2.0 * kStdPos * sh, 10.0 * kStdVel * sh);
    h.init(zh, 2.0 * kStdPos * sh, 10.0 * kStdVel * sh);
  }
  // `lost` tracks keep their size: the size velocities are zeroed before predicting.
  void predict(bool lost) {
    if (lost) {
      w.v = 0.0;
      h.v = 0.0;
    }
    const double sw = std::max(1.0, w.x), sh = std::max(1.0, h.x);
    cx.predict(kStdPos * sw, kStdVel * sw);
    w.predict(kStdPos * sw, kStdVel * sw);
    cy.predict(kStdPos * sh, kStdVel * sh);
    h.predict(kStdPos * sh, kStdVel * sh);
  }
  void update(double zcx, double zcy, double zw, double zh) {
    const double sw = std::max(1.0, w.x), sh = std::max(1.0, h.x);
    cx.update(zcx, kStdPos * sw);
    w.update(zw, kStdPos * sw);
    cy.update(zcy, kStdPos * sh);
    h.update(zh, kStdPos * sh);
  }
};

// ---------------------------------------------------------------------------
// Assignment over gated candidate pairs. Each pair has a strictly positive gain;
// tracks and detections may stay unmatched (gain 0).
// ---------------------------------------------------------------------------
struct Candidate {
  int row;
  int col;
  double gain;
};

// Shortest augmenting path Hungarian algorithm (minimisation), n <= m.
// `cost` is row-major n x m. Returns the column assigned to each row.
inline std::vector<int> hungarian_min(const std::vector<double>& cost, int n, int m) {
  const double inf = std::numeric_limits<double>::infinity();
  std::vector<double> u(n + 1, 0.0), v(m + 1, 0.0), minv(m + 1);
  std::vector<int> p(m + 1, 0), way(m + 1, 0);
  std::vector<char> used(m + 1);
  for (int i = 1; i <= n; ++i) {
    p[0] = i;
    int j0 = 0;
    std::fill(minv.begin(), minv.end(), inf);
    std::fill(used.begin(), used.end(), 0);
    do {
      used[j0] = 1;
      const int i0 = p[j0];
      int j1 = 0;
      double delta = inf;
      for (int j = 1; j <= m; ++j) {
        if (used[j]) continue;
        const double cur = cost[(size_t)(i0 - 1) * m + (j - 1)] - u[i0] - v[j];
        if (cur < minv[j]) {
          minv[j] = cur;
          way[j] = j0;
        }
        if (minv[j] < delta) {
          delta = minv[j];
          j1 = j;
        }
      }
      for (int j = 0; j <= m; ++j) {
        if (used[j]) {
          u[p[j]] += delta;
          v[j] -= delta;
        } else {
          minv[j] -= delta;
        }
      }
      j0 = j1;
    } while (p[j0] != 0);
    do {
      const int j1 = way[j0];
      p[j0] = p[j1];
      j0 = j1;
    } while (j0);
  }
  std::vector<int> ans(n, -1);
  for (int j = 1; j <= m; ++j) {
    if (p[j] > 0) ans[p[j] - 1] = j - 1;
  }
  return ans;
}

inline int uf_root(std::vector<int>& parent, int i) {
  while (parent[i] != i) {
    parent[i] = parent[parent[i]];
    i = parent[i];
  }
  return i;
}

// Returns the selected pairs. With `optimal` the total gain is maximised (Hungarian),
// solved independently on each connected component of the candidate graph, which keeps
// the cost low with hundreds of objects; otherwise pairs are taken greedily.
inline std::vector<Candidate> assign_pairs(std::vector<Candidate> cand, int n_rows, int n_cols,
                                           bool optimal) {
  std::vector<Candidate> out;
  if (cand.empty()) return out;

  if (!optimal) {
    std::stable_sort(cand.begin(), cand.end(), [](const Candidate& a, const Candidate& b) {
      return a.gain > b.gain;
    });
    std::vector<char> row_used(n_rows, 0), col_used(n_cols, 0);
    for (const Candidate& c : cand) {
      if (row_used[c.row] || col_used[c.col]) continue;
      row_used[c.row] = 1;
      col_used[c.col] = 1;
      out.push_back(c);
    }
    return out;
  }

  std::vector<int> parent(n_rows + n_cols);
  for (int i = 0; i < n_rows + n_cols; ++i) parent[i] = i;
  for (const Candidate& c : cand) {
    const int a = uf_root(parent, c.row);
    const int b = uf_root(parent, n_rows + c.col);
    if (a != b) parent[b] = a;
  }
  std::vector<std::vector<int> > comp(n_rows + n_cols);
  for (size_t k = 0; k < cand.size(); ++k) comp[uf_root(parent, cand[k].row)].push_back((int)k);

  std::vector<int> row_pos(n_rows, -1), col_pos(n_cols, -1);
  for (const std::vector<int>& edges : comp) {
    if (edges.empty()) continue;
    if (edges.size() == 1) {
      out.push_back(cand[edges[0]]);
      continue;
    }
    std::vector<int> rows, cols;
    for (int k : edges) {
      const Candidate& c = cand[k];
      if (row_pos[c.row] < 0) {
        row_pos[c.row] = (int)rows.size();
        rows.push_back(c.row);
      }
      if (col_pos[c.col] < 0) {
        col_pos[c.col] = (int)cols.size();
        cols.push_back(c.col);
      }
    }
    const bool flip = rows.size() > cols.size();
    const int n = (int)(flip ? cols.size() : rows.size());
    const int m = (int)(flip ? rows.size() : cols.size());
    std::vector<double> cost((size_t)n * m, 0.0);
    std::vector<int> edge_at((size_t)n * m, -1);
    for (int k : edges) {
      const Candidate& c = cand[k];
      const int i = flip ? col_pos[c.col] : row_pos[c.row];
      const int j = flip ? row_pos[c.row] : col_pos[c.col];
      cost[(size_t)i * m + j] = -c.gain;
      edge_at[(size_t)i * m + j] = k;
    }
    const std::vector<int> sol = hungarian_min(cost, n, m);
    for (int i = 0; i < n; ++i) {
      if (sol[i] < 0) continue;
      const int k = edge_at[(size_t)i * m + sol[i]];
      if (k >= 0) out.push_back(cand[k]);  // dummy (non-gated) assignments are dropped
    }
    for (int r : rows) row_pos[r] = -1;
    for (int c : cols) col_pos[c] = -1;
  }
  return out;
}

}  // namespace plmtrk

#endif
