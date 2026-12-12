// Row-wise Type-7 quantile of a numeric matrix, with optional NA removal.
// Gives the same values as stats::quantile(..., type = 7) and
// matrixStats::rowQuantiles().
//
// On the lag panel (about 1.4M rows x 24 columns) rowQuantiles() takes about
// 160 s per call, because row access to a column-major matrix is slow. Here
// each row is copied to a small buffer and std::nth_element finds the two
// order statistics needed, which is 30-100x faster.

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

  // Row buffer of capacity k. m tracks the number of non-NA values.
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
      // Type 7: h = (m-1) * prob, q = x[lo] + frac * (x[lo+1] - x[lo])
      double h = (m - 1) * prob;
      int lo = static_cast<int>(std::floor(h));
      double frac = h - lo;

      std::nth_element(row.begin(), row.begin() + lo, row.begin() + m);
      double a = row[lo];

      if (lo + 1 < m && frac > 0.0) {
        // After nth_element, the next order statistic is the minimum of the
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
