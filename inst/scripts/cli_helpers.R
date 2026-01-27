# Helpers used by the CLI app (kept under inst/ so `system.file()` can find it)

.taco_log <- function(msg, file = NULL, append = TRUE, verbose = TRUE) {
  # Intermediate logs should be clean (no timestamps). The CLI prints explicit
  # start/end datetime separately.
  if (isTRUE(verbose)) cat(msg, "\n")
  if (!is.null(file)) {
    dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
    cat(msg, "\n", file = file, append = append)
  }
  invisible(msg)
}

.taco_parse_named_list <- function(x) {
  # Parse "a=b,c=d" into list(a="b", c="d").
  if (is.null(x) || is.na(x) || !nzchar(x)) {
    return(list())
  }
  parts <- unlist(strsplit(x, ",", fixed = TRUE))
  kv <- strsplit(parts, "=", fixed = TRUE)
  out <- list()
  for (pair in kv) {
    if (length(pair) != 2) next
    out[[trimws(pair[[1]])]] <- trimws(pair[[2]])
  }
  out
}

.taco_chr_filter <- function(df, chr_col, chr_i) {
  # Handle both numeric 1 and string chr1.
  mask <- df[[chr_col]] == chr_i
  if (sum(mask) == 0) mask <- df[[chr_col]] == paste0("chr", chr_i)
  df[mask, ]
}

.taco_apply_constraints <- function(Sigmahat, Omegahat_grex, Omegahat_alt,
                                    min_var = 1e-12, min_sigma_diag = 1) {
  before <- list(Sigmahat = Sigmahat, Omegahat_grex = Omegahat_grex, Omegahat_alt = Omegahat_alt)

  # Constraint 1: Residual variance >= 1
  Sigmahat[1, 1] <- ifelse(Sigmahat[1, 1] < min_sigma_diag, min_sigma_diag, Sigmahat[1, 1])
  Sigmahat[2, 2] <- ifelse(Sigmahat[2, 2] < min_sigma_diag, min_sigma_diag, Sigmahat[2, 2])

  # Constraint 2: Non-negative SNP variance and valid correlation
  Omegahat_alt[1, 1] <- ifelse(Omegahat_alt[1, 1] < min_var, min_var, Omegahat_alt[1, 1])
  Omegahat_alt[2, 2] <- ifelse(Omegahat_alt[2, 2] < min_var, min_var, Omegahat_alt[2, 2])
  ralt <- abs(Omegahat_alt[1, 2]) / sqrt(Omegahat_alt[1, 1] * Omegahat_alt[2, 2])
  ralt <- ifelse(ralt > 1, 1, ralt)
  covalt <- ralt * sqrt(Omegahat_alt[1, 1] * Omegahat_alt[2, 2])
  Omegahat_alt <- matrix(c(Omegahat_alt[1, 1], covalt, covalt, Omegahat_alt[2, 2]), 2, 2)

  # Constraint 3: Non-negative Gene variance and valid correlation
  Omegahat_grex[1, 1] <- ifelse(Omegahat_grex[1, 1] < min_var, min_var, Omegahat_grex[1, 1])
  Omegahat_grex[2, 2] <- ifelse(Omegahat_grex[2, 2] < min_var, min_var, Omegahat_grex[2, 2])
  rgrex <- abs(Omegahat_grex[1, 2]) / sqrt(Omegahat_grex[1, 1] * Omegahat_grex[2, 2])
  rgrex <- ifelse(rgrex > 1, 1, rgrex)
  covgrex <- rgrex * sqrt(Omegahat_grex[1, 1] * Omegahat_grex[2, 2])
  Omegahat_grex <- matrix(c(Omegahat_grex[1, 1], covgrex, covgrex, Omegahat_grex[2, 2]), 2, 2)

  after <- list(Sigmahat = Sigmahat, Omegahat_grex = Omegahat_grex, Omegahat_alt = Omegahat_alt)
  list(before = before, after = after)
}

.taco_format_est <- function(est, name) {
  coefs <- as.numeric(est$coefs)
  se <- est$coefs_se
  se_txt <- if (length(se) == 1 && is.na(se)) rep(NA_real_, length(coefs)) else as.numeric(se)
  data.frame(component = name, idx = seq_along(coefs), coef = coefs, se = se_txt)
}
