#' Fast Pearson correlation (Rcpp)
#'
#' Fast computation of Pearson correlation coefficients.
#'
#' This is a performance-oriented alternative to \code{stats::cor} used in
#' \code{taco_ld} / CLI. It supports:
#' \itemize{
#'   \item \code{fast_cor(X)}: correlation among columns of \code{X}
#'   \item \code{fast_cor(Y, X)}: cross-correlation between columns of \code{Y} and \code{X}
#' }
#'
#' @param Y A numeric matrix. If \code{X} is \code{NULL}, this is treated as \code{X}.
#' @param X Optional numeric matrix.
#'
#' @return A numeric matrix of correlations.
#'
#' @examples
#' set.seed(1)
#' X <- matrix(rnorm(20000), 200, 100)
#' Y <- matrix(rnorm(12000), 200, 60)
#'
#' # correctness
#' C1 <- fast_cor(X)
#' C2 <- stats::cor(X)
#' max(abs(C1 - C2))
#' Cx1 <- fast_cor(Y, X)
#' Cx2 <- stats::cor(Y, X)
#' max(abs(Cx1 - Cx2))
#'
#' # timing (small benchmark; adjust sizes on your workstation)
#' X <- matrix(rnorm(30000 * 10000), nrow = 30000, ncol = 10000)
#' Y <- matrix(rnorm(30000 * 50), nrow = 30000, ncol = 50)
#' system.time(stats::cor(Y, X))
#' system.time(fast_cor(Y, X))
#'
#' @useDynLib taco, .registration = TRUE
#'
#' @importFrom stats cor
#' @importFrom RcppParallel RcppParallelLibs
#'
#' @export
fast_cor <- function(Y, X = NULL) {
  if (is.null(X)) {
    if (is.loaded("_taco_fast_cor_cpp")) {
      return(.Call("_taco_fast_cor_cpp", Y))
    }
    return(stats::cor(Y))
  }

  if (is.loaded("_taco_fast_cor_cross_cpp")) {
    return(.Call("_taco_fast_cor_cross_cpp", Y, X))
  }
  stats::cor(Y, X)
}
