#' Generalized Method of Moments (GMM) for TACO
#'
#' Performs GMM estimation to integrate TWAS summary statistics across populations,
#' accounting for gene co-regulation and polygenic pleiotropy.
#'
#' @param betas A numeric matrix of dimensions \code{G x 2}, containing the effect sizes (betas) for \code{G} genes across 2 populations.
#' @param ses A numeric matrix of dimensions \code{G x 2}, containing the standard errors of the effect sizes.
#' @param ld_gene A numeric matrix of dimensions \code{G x 3} representing gene-level LD/correlation information.
#'   Columns correspond to \code{ld_gene1}, \code{ld_gene2}, and \code{ld_gene12}.
#' @param ld_snp A numeric matrix of dimensions \code{G x 3} representing SNP-level LD/correlation information.
#'   Columns correspond to \code{ld_snp1}, \code{ld_snp2}, and \code{ld_snp12}.
#' @param Omega_gene A \code{2 x 2} matrix representing the covariance of Genetically Regulated Expression (GReX) effects.
#' @param Omega_snp A \code{2 x 2} matrix representing the covariance of SNP effects (polygenic pleiotropy).
#' @param Sigma A \code{2 x 2} matrix representing the covariance of residual errors.
#'
#' @return A list containing the following components (each is a \code{G x 2} matrix):
#' \describe{
#'   \item{betahat}{The adjusted effect sizes.}
#'   \item{se}{The estimated standard errors of the adjusted effect sizes.}
#'   \item{z}{The z-scores calculated as \code{betahat / se}.}
#'   \item{p}{The two-sided p-values derived from the z-scores.}
#' }
#'
#' @importFrom stats pnorm
#' @export
taco_gmm <- function(betas, ses, ld_gene, ld_snp, Omega_gene, Omega_snp, Sigma) {
  G <- nrow(betas)
  npop <- ncol(betas)

  var_bluex <- beta_bluex <- matrix(0, G, 2)

  for (g in 1:G) {
    Omegag <- Omega_gene
    Omegag[1, 1] <- Omegag[1, 1] * ld_gene[g, 1]
    Omegag[2, 2] <- Omegag[2, 2] * ld_gene[g, 2]
    Omegag[1, 2] <- Omegag[1, 2] * ld_gene[g, 3]
    Omegag[2, 1] <- Omegag[2, 1] * ld_gene[g, 3]

    Omega_snpg <- Omega_snp
    Omega_snpg[1, 1] <- Omega_snpg[1, 1] * ld_snp[g, 1]
    Omega_snpg[2, 2] <- Omega_snpg[2, 2] * ld_snp[g, 2]
    Omega_snpg[1, 2] <- Omega_snpg[1, 2] * ld_snp[g, 3]
    Omega_snpg[2, 1] <- Omega_snpg[2, 1] * ld_snp[g, 3]

    for (t in 1:npop) {
      b <- Omegag[, t] / Omegag[t, t]

      invLambda <- Omegag - outer(Omegag[, t], Omegag[, t]) / Omegag[t, t] + Omega_snpg + diag(ses[g, ]) %*% Sigma %*% diag(ses[g, ])
      Lambda <- solve(invLambda)

      var_bluex[g, t] <- 1 / (t(b) %*% Lambda %*% b)
      beta_bluex[g, t] <- var_bluex[g, t] * t(b) %*% Lambda %*% betas[g, ]
    }
  }

  return(list(
    betahat = beta_bluex,
    se = sqrt(var_bluex),
    z = beta_bluex / sqrt(var_bluex),
    p = 2 * pnorm(abs(beta_bluex / sqrt(var_bluex)), lower.tail = FALSE)
  ))
}
