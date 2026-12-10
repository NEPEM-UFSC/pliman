// Greedy matching of SAHI candidate boxes (Greedy NMM / NMS), used by
// .sahi_postprocess() in R/utils_yolo_sahi.R.
#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <numeric>

// One greedy pass over boxes already sorted by decreasing confidence. Each seed (the
// first box still unmatched) takes the unmatched boxes that overlap it, with the
// metric of the seed's own box (not of a growing merged box):
//   IOS: intersection / smaller area >= thr and IoU >= 0.30;
//   IOU: IoU >= thr.
// Areas and intersections use the +1 pixel convention of the R code it replaces.
// Returns `group` (1-based output index of every box), `seed` (1-based box index of
// every output) and, per output, the union box and the largest confidence of its
// members (NMM) or the seed box and confidence (NMS).
// [[Rcpp::export]]
Rcpp::List sahi_greedy_cpp(Rcpp::NumericVector x1, Rcpp::NumericVector y1,
                           Rcpp::NumericVector x2, Rcpp::NumericVector y2,
                           Rcpp::NumericVector conf, bool ios_metric,
                           double thr, bool nmm) {
  const int n = x1.size();
  std::vector<double> area(n);
  for (int i = 0; i < n; ++i) area[i] = (x2[i] - x1[i] + 1.0) * (y2[i] - y1[i] + 1.0);

  // Boxes sorted by xmin: the boxes that can overlap a seed have xmin in
  // [seed xmin - widest box, seed xmax].
  std::vector<int> ox(n);
  std::iota(ox.begin(), ox.end(), 0);
  std::stable_sort(ox.begin(), ox.end(), [&](int a, int b) { return x1[a] < x1[b]; });
  std::vector<double> xs(n);
  double max_w = 0.0;
  for (int k = 0; k < n; ++k) {
    xs[k] = x1[ox[k]];
    max_w = std::max(max_w, x2[ox[k]] - x1[ox[k]]);
  }

  std::vector<char> alive(n, 1);
  Rcpp::IntegerVector group(n);
  std::vector<int> seeds;
  std::vector<double> ox1, oy1, ox2, oy2, ocf;
  seeds.reserve(n);
  std::vector<int> matched;

  for (int s = 0; s < n; ++s) {
    if (!alive[s]) continue;
    alive[s] = 0;
    const int out = (int)seeds.size();
    seeds.push_back(s + 1);
    group[s] = out + 1;
    const double bx1 = x1[s], by1 = y1[s], bx2 = x2[s], by2 = y2[s], ba = area[s];
    double mx1 = bx1, my1 = by1, mx2 = bx2, my2 = by2, mcf = conf[s];

    const int lo = (int)(std::upper_bound(xs.begin(), xs.end(), bx1 - max_w) - xs.begin());
    const int hi = (int)(std::upper_bound(xs.begin(), xs.end(), bx2) - xs.begin());
    matched.clear();
    for (int k = lo; k < hi; ++k) {
      const int j = ox[k];
      if (!alive[j]) continue;
      if (x2[j] < bx1 || x1[j] > bx2 || y2[j] < by1 || y1[j] > by2) continue;
      const double iw = std::min(bx2, x2[j]) - std::max(bx1, x1[j]) + 1.0;
      const double ih = std::min(by2, y2[j]) - std::max(by1, y1[j]) + 1.0;
      const double inter = iw * ih;
      const double ca = area[j];
      const double iou = inter / (ba + ca - inter);
      bool hit;
      if (ios_metric) {
        const double ios = inter / std::min(ba, ca);
        hit = (ios >= thr) && (iou >= 0.30);
      } else {
        hit = iou >= thr;
      }
      if (hit) matched.push_back(j);
    }
    for (int j : matched) {
      alive[j] = 0;
      group[j] = out + 1;
      if (nmm) {
        mx1 = std::min(mx1, x1[j]); my1 = std::min(my1, y1[j]);
        mx2 = std::max(mx2, x2[j]); my2 = std::max(my2, y2[j]);
        mcf = std::max(mcf, conf[j]);
      }
    }
    ox1.push_back(mx1); oy1.push_back(my1); ox2.push_back(mx2); oy2.push_back(my2);
    ocf.push_back(mcf);
  }

  return Rcpp::List::create(
    Rcpp::Named("group") = group,
    Rcpp::Named("seed") = Rcpp::IntegerVector(seeds.begin(), seeds.end()),
    Rcpp::Named("xmin") = Rcpp::NumericVector(ox1.begin(), ox1.end()),
    Rcpp::Named("ymin") = Rcpp::NumericVector(oy1.begin(), oy1.end()),
    Rcpp::Named("xmax") = Rcpp::NumericVector(ox2.begin(), ox2.end()),
    Rcpp::Named("ymax") = Rcpp::NumericVector(oy2.begin(), oy2.end()),
    Rcpp::Named("conf") = Rcpp::NumericVector(ocf.begin(), ocf.end())
  );
}
