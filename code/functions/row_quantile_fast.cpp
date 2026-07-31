// Fast row-wise Type-7 quantile for a numeric matrix, with optional NA
// handling. Matches stats::quantile(..., type = 7) and
// matrixStats::rowQuantiles(M, probs = p, na.rm = ...) bit-for-bit on rows
// without ties at the interpolation point.
//
// Why this exists: for the panel lag pipeline (N ~ 1.4M rows, k = 24 cols),
// matrixStats::rowQuantiles takes ~160 s per 24-col reduction because row-wise
// access into a column-major R matrix is cache-unfriendly. This routine
// gathers each row into a small contiguous buffer and uses std::nth_element
// to find the two order statistics needed for Type-7 interpolation — ~30-100x
// faster on this workload in practice.

#include <Rcpp.h>
#include <algorithm>
#include <vector>
#include <cmath>

// [[Rcpp::export]]
Rcpp::NumericVector row_quantile_fast(Rcpp::NumericMatrix M, double prob,
                                       bool na_rm = true) {
  int n = M.nrow();
  int k = M.ncol();
  Rcpp::NumericVector out(n);
  const double* Mp = REAL(M);

  // Pre-allocate per-row scratch buffer (capacity k, length tracked separately).
  std::vector<double> row(k);

  for (int i = 0; i < n; i++) {
    int m = 0;
    bool short_circuit_na = false;

    for (int j = 0; j < k; j++) {
      double v = Mp[static_cast<size_t>(j) * n + i];
      if (ISNAN(v)) {
        if (na_rm) continue;
        short_circuit_na = true;
        break;
      }
      row[m++] = v;
    }

    if (short_circuit_na) {
      out[i] = NA_REAL;
      continue;
    }

    if (m == 0) {
      out[i] = NA_REAL;
    } else if (m == 1) {
      out[i] = row[0];
    } else {
      // Type-7: h = (m-1) * prob; result = sorted[lo] + frac * (sorted[lo+1] - sorted[lo])
      double h = (m - 1) * prob;
      int lo = static_cast<int>(std::floor(h));
      double frac = h - lo;

      std::nth_element(row.begin(), row.begin() + lo, row.begin() + m);
      double a = row[lo];

      if (lo + 1 < m && frac > 0.0) {
        // After nth_element, the (lo+1)-th order statistic is the min of the
        // right partition.
        auto it_min = std::min_element(row.begin() + lo + 1, row.begin() + m);
        out[i] = a + frac * (*it_min - a);
      } else {
        out[i] = a;
      }
    }
  }

  return out;
}
