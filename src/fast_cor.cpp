// [[Rcpp::depends(RcppParallel)]]
#include <Rcpp.h>
#include <RcppParallel.h>
#include <cmath>

using namespace Rcpp;
using namespace RcppParallel;

namespace {

inline void colMeansAndSS(const RMatrix<double>& M, std::size_t col, double& mean, double& ss) {
  const std::size_t n = M.nrow();
  mean = 0.0;
  for (std::size_t i = 0; i < n; ++i) mean += M(i, col);
  mean /= static_cast<double>(n);

  ss = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    const double d = M(i, col) - mean;
    ss += d * d;
  }
}

struct CorSymWorker : public Worker {
  const RMatrix<double> X;
  RMatrix<double> out;

  CorSymWorker(const NumericMatrix& X_, NumericMatrix& out_) : X(X_), out(out_) {}

  void operator()(std::size_t begin, std::size_t end) {
    const std::size_t n = X.nrow();
    const std::size_t p = X.ncol();

    for (std::size_t j = begin; j < end; ++j) {
      double meanJ = 0.0, ssJ = 0.0;
      colMeansAndSS(X, j, meanJ, ssJ);

      // diagonal
      out(j, j) = 1.0;

      for (std::size_t i = j + 1; i < p; ++i) {
        double meanI = 0.0, ssI = 0.0;
        colMeansAndSS(X, i, meanI, ssI);

        double sumXY = 0.0;
        for (std::size_t r = 0; r < n; ++r) {
          sumXY += (X(r, j) - meanJ) * (X(r, i) - meanI);
        }

        double corr = 0.0;
        if (ssJ > 0.0 && ssI > 0.0) corr = sumXY / std::sqrt(ssJ * ssI);

        out(i, j) = corr;
        out(j, i) = corr;
      }
    }
  }
};

struct CorCrossWorker : public Worker {
  const RMatrix<double> Y;
  const RMatrix<double> X;
  RMatrix<double> out;

  CorCrossWorker(const NumericMatrix& Y_, const NumericMatrix& X_, NumericMatrix& out_) : Y(Y_), X(X_), out(out_) {}

  void operator()(std::size_t begin, std::size_t end) {
    const std::size_t n = Y.nrow();
    const std::size_t p = Y.ncol();

    for (std::size_t j = begin; j < end; ++j) {
      double meanX = 0.0, ssX = 0.0;
      colMeansAndSS(X, j, meanX, ssX);

      for (std::size_t i = 0; i < p; ++i) {
        double meanY = 0.0, ssY = 0.0;
        colMeansAndSS(Y, i, meanY, ssY);

        double sumXY = 0.0;
        for (std::size_t r = 0; r < n; ++r) {
          sumXY += (X(r, j) - meanX) * (Y(r, i) - meanY);
        }

        double corr = 0.0;
        if (ssX > 0.0 && ssY > 0.0) corr = sumXY / std::sqrt(ssX * ssY);

        out(i, j) = corr;
      }
    }
  }
};

} // namespace

// [[Rcpp::export]]
NumericMatrix fast_cor_cpp(NumericMatrix X) {
  NumericMatrix out(X.ncol(), X.ncol());
  CorSymWorker worker(X, out);
  parallelFor(0, X.ncol(), worker);
  return out;
}

// [[Rcpp::export]]
NumericMatrix fast_cor_cross_cpp(NumericMatrix Y, NumericMatrix X) {
  if (Y.nrow() != X.nrow()) stop("Y and X must have same number of rows");
  NumericMatrix out(Y.ncol(), X.ncol());
  CorCrossWorker worker(Y, X, out);
  parallelFor(0, X.ncol(), worker);
  return out;
}
