#include <Rcpp.h>
#include <cmath>
using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix revision_gaussian_kde(NumericVector query, NumericVector reference,
                                    double h, bool symmetric = false) {
  int n = query.size(), m = reference.size();
  NumericMatrix out(n, 2);
  const double normalizer = 0.39894228040143267794;
  if (symmetric && n == m) {
    for (int i = 0; i < n; ++i) {
      out(i, 0) += normalizer;
      for (int j = i + 1; j < n; ++j) {
        double u = (query[i] - query[j]) / h;
        double k = normalizer * std::exp(-0.5 * u * u);
        out(i, 0) += k;
        out(j, 0) += k;
        out(i, 1) -= u * k;
        out(j, 1) += u * k;
      }
    }
  } else {
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < m; ++j) {
        double u = (query[i] - reference[j]) / h;
        double k = normalizer * std::exp(-0.5 * u * u);
        out(i, 0) += k;
        out(i, 1) -= u * k;
      }
    }
  }
  for (int i = 0; i < n; ++i) {
    out(i, 0) /= m * h;
    out(i, 1) /= m * h * h;
  }
  return out;
}
