#!/usr/bin/env Rscript


suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(genio)
  # The CLI is shipped with the taco package and is intended to run in an
  # installed context.
  library(taco)
  library(stats)
})

helpers_path <- system.file("scripts", "cli_helpers.R", package = "taco")
if (!nzchar(helpers_path) || !file.exists(helpers_path)) {
  # dev-mode fallback (when running from a source checkout)
  args_file <- sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grepl("^--file=", commandArgs(trailingOnly = FALSE))][1])
  this_file <- tryCatch(normalizePath(args_file), error = function(e) "")
  # expected layout: <repo>/inst/scripts/taco_cli.R
  repo_root <- if (nzchar(this_file)) dirname(dirname(dirname(this_file))) else normalizePath(getwd())
  helpers_path <- file.path(repo_root, "inst", "scripts", "cli_helpers.R")
}
if (!nzchar(helpers_path) || !file.exists(helpers_path)) {
  stop("Cannot locate taco CLI helpers. Tried: ", helpers_path)
}
source(helpers_path)

option_list <- list(
  make_option(c("--gwas1"), type = "character", help = "GWAS summary stats for pop1"),
  make_option(c("--gwas2"), type = "character", help = "GWAS summary stats for pop2"),
  make_option(c("--eqtl1"), type = "character", help = "eQTL weights for pop1"),
  make_option(c("--eqtl2"), type = "character", help = "eQTL weights for pop2"),
  make_option(c("--plink-prefix"), type = "character", help = "PLINK prefix. Use either a single prefix or a template with {CHR} placeholder."),
  make_option(c("--map"), type = "character", help = "Sample to population map file"),
  make_option(c("--pop1"), type = "character", default = "AFR", help = "Population 1 label [default %default]"),
  make_option(c("--pop2"), type = "character", default = "EUR", help = "Population 2 label [default %default]"),
  make_option(c("--chr"), type = "character", default = "1-22", help = "Chromosomes, e.g. 1-22 or 1,2,5 [default %default]"),
  make_option(c("--minsnp"), type = "integer", default = 2, help = "Min SNP per gene [default %default]"),
  make_option(c("--cols-gwas1"), type = "character", default = "", help = "Override GWAS1 cols, e.g. chr=chr,pos38=pos38,eff=eff,ref=ref,beta=beta,se=se,N=N"),
  make_option(c("--cols-gwas2"), type = "character", default = "", help = "Override GWAS2 cols"),
  make_option(c("--cols-eqtl"), type = "character", default = "", help = "Override eQTL cols, e.g. chr=chr,pos38=pos38,gene=gene,weight=weight,eff=eff,ref=ref"),
  make_option(c("--cols-map"), type = "character", default = "", help = "Override map cols, e.g. id=id,pop=pop"),
  make_option(c("--method"), type = "character", default = "marginal", help = "Parameter estimation: marginal|joint|both [default %default]"),
  make_option(c("--jknife"), type = "logical", default = TRUE, help = "Use jackknife SE inside taco_esti [default %default]"),
  make_option(c("--nblocks"), type = "integer", default = 200, help = "Jackknife blocks [default %default]"),
  make_option(c("--parallel-chr"), type = "logical", default = FALSE, help = "Compute 22 chr in parallel (uses parallel::mclapply) [default %default]"),
  make_option(c("--ncores"), type = "integer", default = 2, help = "Cores for parallel-chr [default %default]"),
  make_option(c("--use-fast-cor"), type = "logical", default = TRUE, help = "Use fast_cor for correlation [default %default]"),
  make_option(c("-o", "--out"), type = "character", default = "taco_cli_out", help = "Output directory [default %default]"),
  make_option(c("--prefix"), type = "character", default = "taco", help = "Output prefix [default %default]"),
  make_option(c("--log"), type = "character", default = "", help = "Log file path (default: <out>/<prefix>.log)"),
  make_option(c("--save-per-chr"), type = "logical", default = TRUE, help = "Save each chr's taco_ld output to <out>/<prefix>_perchr [default %default]"),
  make_option(c("--save-tsv"), type = "logical", default = TRUE, help = "Save main p-values table as TSV [default %default]"),
  make_option(c("--seed"), type = "integer", default = 1, help = "Random seed for any stochastic steps [default %default]"),
  make_option(c("--verbose"), type = "logical", default = TRUE, help = "Print log on screen [default %default]"),
  make_option(c("--keep-matrices"), type = "logical", default = FALSE, help = "Keep yhat matrices in final output RDS (may be large) [default %default]"),
  make_option(c("--report"), type = "logical", default = FALSE, help = "Render a single analysis report (HTML/PDF) after the run [default %default]"),
  make_option(c("--report-format"), type = "character", default = "html", help = "Report format: html|pdf [default %default]"),
  make_option(c("--report-file"), type = "character", default = "", help = "Report output path (default: <out>/<prefix>_report.<ext>)"),
  make_option(c("--report-pthr"), type = "double", default = NA_real_, help = "Significance threshold for report summaries (default: 0.05/number_of_genes)"),
  make_option(c("--report-topN"), type = "integer", default = 50, help = "Top N genes to show per method in report [default %default]"),
  make_option(c("--report-title"), type = "character", default = "TACO CLI report", help = "Report title [default %default]"),
  make_option(c("--report-open"), type = "logical", default = FALSE, help = "Try to open report after rendering (best-effort) [default %default]")
)

opt <- parse_args(OptionParser(option_list = option_list))

dir.create(opt$out, recursive = TRUE, showWarnings = FALSE)
log_file <- if (nzchar(opt$log)) opt$log else file.path(opt$out, paste0(opt$prefix, ".log"))

run_start <- Sys.time()
.taco_log(sprintf("TACO CLI start: %s", format(run_start, "%Y-%m-%d %H:%M:%S")), file = log_file, verbose = opt$verbose)

.taco_log(sprintf("Method: %s", opt$method), file = log_file, verbose = opt$verbose)
.taco_log(sprintf("R version: %s", paste(R.version$major, R.version$minor, sep = ".")), file = log_file, verbose = opt$verbose)

set.seed(opt$seed)

if (is.null(opt$gwas1) || is.null(opt$gwas2) || is.null(opt$eqtl1) || is.null(opt$eqtl2) || is.null(opt$`plink-prefix`) || is.null(opt$map)) {
  stop("Missing required inputs: --gwas1 --gwas2 --eqtl1 --eqtl2 --plink-prefix --map")
}

cols_gwas1 <- modifyList(list(chr = "chr", pos38 = "pos38", eff = "eff", ref = "ref", beta = "beta", se = "se", N = "N"), .taco_parse_named_list(opt$`cols-gwas1`))
cols_gwas2 <- modifyList(list(chr = "chr", pos38 = "pos38", eff = "eff", ref = "ref", beta = "beta", se = "se", N = "N"), .taco_parse_named_list(opt$`cols-gwas2`))
cols_eqtl <- modifyList(list(gene = "gene", weight = "weight", eff = "eff", ref = "ref", pos38 = "pos38", chr = "chr"), .taco_parse_named_list(opt$`cols-eqtl`))
cols_map <- modifyList(list(id = "id", pop = "pop"), .taco_parse_named_list(opt$`cols-map`))

parse_chr <- function(x) {
  x <- gsub("\\s+", "", x)
  if (grepl("-", x, fixed = TRUE)) {
    ab <- strsplit(x, "-", fixed = TRUE)[[1]]
    return(seq.int(as.integer(ab[[1]]), as.integer(ab[[2]])))
  }
  as.integer(unlist(strsplit(x, ",", fixed = TRUE)))
}

chrs <- parse_chr(opt$chr)
.taco_log(sprintf("Chromosomes: %s", paste(chrs, collapse = ",")), file = log_file, verbose = opt$verbose)

plink_for_chr <- function(chr_i) {
  if (grepl("\\{CHR\\}", opt$`plink-prefix`)) {
    return(gsub("\\{CHR\\}", as.character(chr_i), opt$`plink-prefix`))
  }
  opt$`plink-prefix`
}

.taco_log("Loading GWAS/eQTL files once (for chr slicing)...", file = log_file, verbose = opt$verbose)
gwas1_all <- fread(opt$gwas1)
gwas2_all <- fread(opt$gwas2)
eqtl1_all <- fread(opt$eqtl1)
eqtl2_all <- fread(opt$eqtl2)

.taco_log("Loading map file...", file = log_file, verbose = opt$verbose)
map <- read.table(opt$map, header = TRUE)
samples_1 <- map[which(map[[cols_map$pop]] == opt$pop1), ][[cols_map$id]]
samples_2 <- map[which(map[[cols_map$pop]] == opt$pop2), ][[cols_map$id]]

run_one_chr <- function(chr_i, chr_idx, chr_total) {
  .taco_log(sprintf("[CHR %d/%d] Start chr %s", chr_idx, chr_total, chr_i), file = log_file, verbose = opt$verbose)
  plink_prefix_chr <- plink_for_chr(chr_i)

  # Slice GWAS/eQTL by chr
  gwas1_chr_raw <- .taco_chr_filter(gwas1_all, cols_gwas1$chr, chr_i)
  gwas2_chr_raw <- .taco_chr_filter(gwas2_all, cols_gwas2$chr, chr_i)
  eqtl1_chr_raw <- .taco_chr_filter(eqtl1_all, cols_eqtl$chr, chr_i)
  eqtl2_chr_raw <- .taco_chr_filter(eqtl2_all, cols_eqtl$chr, chr_i)

  # Now call the existing taco_ld logic by writing temp tables is overkill.
  # Instead, we re-implement a minimal in-memory equivalent (based on taco_ld.R).
  comple <- function(allele) {
    ifelse(allele == "A", "T", ifelse(allele == "T", "A", ifelse(allele == "G", "C", ifelse(allele == "C", "G", allele))))
  }

  gwas1_chr <- gwas1_chr_raw[, c(cols_gwas1$chr, cols_gwas1$pos38, cols_gwas1$eff, cols_gwas1$ref, cols_gwas1$beta, cols_gwas1$se, cols_gwas1$N), with = FALSE]
  setnames(gwas1_chr, c("chr", "pos38", "eff", "ref", "beta", "se", "N"))
  gwas1_chr <- na.omit(gwas1_chr)
  gwas1_chr_full <- gwas1_chr

  gwas2_chr <- gwas2_chr_raw[, c(cols_gwas2$chr, cols_gwas2$pos38, cols_gwas2$eff, cols_gwas2$ref, cols_gwas2$beta, cols_gwas2$se, cols_gwas2$N), with = FALSE]
  setnames(gwas2_chr, c("chr", "pos38", "eff", "ref", "beta", "se", "N"))
  gwas2_chr <- na.omit(gwas2_chr)
  gwas2_chr_full <- gwas2_chr

  eqtl1_chr <- eqtl1_chr_raw[, c(cols_eqtl$chr, cols_eqtl$pos38, cols_eqtl$gene, cols_eqtl$weight, cols_eqtl$ref, cols_eqtl$eff), with = FALSE]
  setnames(eqtl1_chr, c("chr", "pos38", "gene", "weight", "ref", "eff"))
  eqtl2_chr <- eqtl2_chr_raw[, c(cols_eqtl$chr, cols_eqtl$pos38, cols_eqtl$gene, cols_eqtl$weight, cols_eqtl$ref, cols_eqtl$eff), with = FALSE]
  setnames(eqtl2_chr, c("chr", "pos38", "gene", "weight", "ref", "eff"))

  # Reference data
  plink_obj <- read_plink(plink_prefix_chr)
  bim <- read_bim(paste0(plink_prefix_chr, ".bim"))
  setnames(bim, c("chr", "id", "posg", "pos38", "eff", "ref"))
  fam <- read_fam(paste0(plink_prefix_chr, ".fam"))
  setnames(fam, c("fam", "id", "pat", "mat", "sex", "pheno"))

  snp_chr <- union(unique(eqtl1_chr$pos38), unique(eqtl2_chr$pos38))
  snp_use <- Reduce(intersect, list(snp_chr, bim$pos38, gwas1_chr$pos38, gwas2_chr$pos38))
  bim_use <- bim[match(snp_use, bim$pos38), ]

  geno_use <- t(plink_obj$X[match(snp_use, bim$pos38), ])

  inds1 <- intersect(samples_1, fam$id)
  inds2 <- intersect(samples_2, fam$id)

  X1_chr <- geno_use[match(inds1, fam$id), ]
  X2_chr <- geno_use[match(inds2, fam$id), ]

  # Harmonize
  gwas1_chr <- gwas1_chr[match(snp_use, gwas1_chr$pos38), ]
  gwas2_chr <- gwas2_chr[match(snp_use, gwas2_chr$pos38), ]
  gwas1_chr$zscore <- gwas1_chr$beta / gwas1_chr$se
  gwas2_chr$zscore <- gwas2_chr$beta / gwas2_chr$se

  idx1_exchange <- which(gwas1_chr$ref != comple(bim_use$ref) & gwas1_chr$ref != bim_use$ref)
  if (length(idx1_exchange) != 0) gwas1_chr$zscore[idx1_exchange] <- -gwas1_chr$zscore[idx1_exchange]

  idx2_exchange <- which(gwas2_chr$ref != comple(bim_use$ref) & gwas2_chr$ref != bim_use$ref)
  if (length(idx2_exchange) != 0) gwas2_chr$zscore[idx2_exchange] <- -gwas2_chr$zscore[idx2_exchange]

  # TWAS per gene
  eqtl1_chr_full <- eqtl1_chr
  eqtl2_chr_full <- eqtl2_chr
  eqtl1_chr <- eqtl1_chr[eqtl1_chr$pos38 %in% snp_use, ]
  eqtl2_chr <- eqtl2_chr[eqtl2_chr$pos38 %in% snp_use, ]

  gene_chr <- intersect(unique(eqtl1_chr$gene), unique(eqtl2_chr$gene))

  yhat1 <- matrix(0, length(inds1), length(gene_chr))
  yhat2 <- matrix(0, length(inds2), length(gene_chr))
  ztwas1 <- rep(0, length(gene_chr))
  ztwas2 <- rep(0, length(gene_chr))
  n_gwas1 <- rep(0, length(gene_chr))
  n_gwas2 <- rep(0, length(gene_chr))
  outg <- vector()

  for (g in gene_chr) {
    # Pop1
    index1 <- which(eqtl1_chr$gene == g)
    index1_full <- which(eqtl1_chr_full$gene == g)
    eqtl1_cur <- eqtl1_chr$weight[index1]
    eqtl1_ref <- eqtl1_chr$ref[index1]
    pos1 <- eqtl1_chr$pos38[index1]
    X1 <- as.matrix(X1_chr[, match(pos1, snp_use)])
    idx_0af <- apply(X1, 2, sd) == 0
    index1 <- index1[!idx_0af]
    eqtl1_cur <- eqtl1_cur[!idx_0af]
    eqtl1_ref <- eqtl1_ref[!idx_0af]
    pos1 <- pos1[!idx_0af]
    X1 <- as.matrix(X1[, !idx_0af])

    if (length(index1) >= opt$minsnp && length(index1) > length(index1_full) / 2) {
      ref1 <- bim_use$ref[match(pos1, bim_use$pos38)]
      idx_exchange <- which(eqtl1_ref != comple(ref1) & eqtl1_ref != ref1)
      if (length(idx_exchange) != 0) eqtl1_cur[idx_exchange] <- -eqtl1_cur[idx_exchange]
      yhat1[, which(gene_chr == g)] <- X1 %*% eqtl1_cur

      gwas1_temp <- gwas1_chr$zscore[match(pos1, gwas1_chr$pos38)]
      cov_X1 <- cov(X1)
      ztwas1[which(gene_chr == g)] <- sum(eqtl1_cur * gwas1_temp * sqrt(diag(cov_X1))) / sqrt(t(eqtl1_cur %*% cov_X1 %*% eqtl1_cur))
      n_gwas1[which(gene_chr == g)] <- median(gwas1_chr$N[match(pos1, gwas1_chr$pos38)])
    } else {
      outg <- c(outg, which(gene_chr == g))
    }

    # Pop2
    index2 <- which(eqtl2_chr$gene == g)
    index2_full <- which(eqtl2_chr_full$gene == g)
    eqtl2_cur <- eqtl2_chr$weight[index2]
    eqtl2_ref <- eqtl2_chr$ref[index2]
    pos2 <- eqtl2_chr$pos38[index2]
    X2 <- as.matrix(X2_chr[, match(pos2, snp_use)])
    idx_0af <- apply(X2, 2, sd) == 0
    index2 <- index2[!idx_0af]
    eqtl2_cur <- eqtl2_cur[!idx_0af]
    eqtl2_ref <- eqtl2_ref[!idx_0af]
    pos2 <- pos2[!idx_0af]
    X2 <- as.matrix(X2[, !idx_0af])

    if (length(index2) >= opt$minsnp && length(index2) > length(index2_full) / 2) {
      ref2 <- bim_use$ref[match(pos2, bim_use$pos38)]
      idx_exchange <- which(eqtl2_ref != comple(ref2) & eqtl2_ref != ref2)
      if (length(idx_exchange) != 0) eqtl2_cur[idx_exchange] <- -eqtl2_cur[idx_exchange]
      yhat2[, which(gene_chr == g)] <- X2 %*% eqtl2_cur

      gwas2_temp <- gwas2_chr$zscore[match(pos2, gwas2_chr$pos38)]
      cov_X2 <- cov(X2)
      ztwas2[which(gene_chr == g)] <- sum(eqtl2_cur * gwas2_temp * sqrt(diag(cov_X2))) / sqrt(t(eqtl2_cur %*% cov_X2 %*% eqtl2_cur))
      n_gwas2[which(gene_chr == g)] <- median(gwas2_chr$N[match(pos2, gwas2_chr$pos38)])
    } else {
      outg <- c(outg, which(gene_chr == g))
    }
  }

  flag1 <- apply(yhat1, 2, sd) == 0
  flag2 <- apply(yhat2, 2, sd) == 0
  outg <- Reduce(union, list(outg, which(flag1 == TRUE), which(flag2 == TRUE)))

  if (length(outg) != 0) {
    yhat1 <- as.matrix(yhat1[, -outg])
    yhat2 <- as.matrix(yhat2[, -outg])
    ztwas1 <- ztwas1[-outg]
    ztwas2 <- ztwas2[-outg]
    n_gwas1 <- n_gwas1[-outg]
    n_gwas2 <- n_gwas2[-outg]
  }

  # LD matrices
  if (opt$`use-fast-cor`) {
    cor1_gene <- fast_cor(yhat1)
    cor2_gene <- fast_cor(yhat2)
  } else {
    cor1_gene <- cor(yhat1, yhat1)
    cor2_gene <- cor(yhat2, yhat2)
  }
  ld_gene <- cbind(rowSums(cor1_gene^2), rowSums(cor2_gene^2), rowSums(cor1_gene * cor2_gene))

  snp_ref <- Reduce(intersect, list(bim$pos38, gwas1_chr_full$pos38, gwas2_chr_full$pos38))
  X1_ref <- as.matrix(t(plink_obj$X[match(snp_ref, bim$pos38), match(inds1, fam$id)]))
  X2_ref <- as.matrix(t(plink_obj$X[match(snp_ref, bim$pos38), match(inds2, fam$id)]))
  idx_0af_ref <- apply(X1_ref, 2, sd) == 0 | apply(X2_ref, 2, sd) == 0
  X1_ref <- as.matrix(X1_ref[, !idx_0af_ref])
  X2_ref <- as.matrix(X2_ref[, !idx_0af_ref])

  if (opt$`use-fast-cor`) {
    cor1_snp <- fast_cor(yhat1, X1_ref)
    cor2_snp <- fast_cor(yhat2, X2_ref)
  } else {
    cor1_snp <- cor(yhat1, X1_ref)
    cor2_snp <- cor(yhat2, X2_ref)
  }
  ld_snp <- cbind(rowSums(cor1_snp^2), rowSums(cor2_snp^2), rowSums(cor1_snp * cor2_snp))

  G <- length(gene_chr) - length(unique(outg))
  p <- length(which(idx_0af_ref == FALSE))
  gene_use <- gene_chr[-unique(outg)]

  out <- list(
    chr = chr_i,
    G = G, p = p,
    ztwas1 = ztwas1, ztwas2 = ztwas2,
    n_gwas1 = n_gwas1, n_gwas2 = n_gwas2,
    ld_gene = ld_gene, ld_snp = ld_snp,
    gene_use = gene_use
  )
  if (isTRUE(opt$`keep-matrices`)) {
    out$yhat1 <- yhat1
    out$yhat2 <- yhat2
  }

  if (isTRUE(opt$`save-per-chr`)) {
    out_dir_chr <- file.path(opt$out, sprintf("%s_perchr", opt$prefix))
    dir.create(out_dir_chr, showWarnings = FALSE, recursive = TRUE)
    saveRDS(out, file.path(out_dir_chr, sprintf("chr%d.rds", chr_i)))
  }

  .taco_log(sprintf("[CHR %d/%d] Done chr %s (G=%d, p=%d)", chr_idx, chr_total, chr_i, G, p), file = log_file, verbose = opt$verbose)
  out
}

per_chr <- if (isTRUE(opt$`parallel-chr`)) {
  .taco_log(sprintf("Running chromosomes in parallel (ncores=%d)", opt$ncores), file = log_file, verbose = opt$verbose)
  parallel::mclapply(seq_along(chrs), function(ii) run_one_chr(chrs[[ii]], ii, length(chrs)), mc.cores = opt$ncores)
} else {
  lapply(seq_along(chrs), function(ii) run_one_chr(chrs[[ii]], ii, length(chrs)))
}

.taco_log("Aggregating chromosome results...", file = log_file, verbose = opt$verbose)

ztwas1 <- unlist(lapply(per_chr, `[[`, "ztwas1"))
ztwas2 <- unlist(lapply(per_chr, `[[`, "ztwas2"))
n_gwas1 <- unlist(lapply(per_chr, `[[`, "n_gwas1"))
n_gwas2 <- unlist(lapply(per_chr, `[[`, "n_gwas2"))
ld_gene <- do.call(rbind, lapply(per_chr, `[[`, "ld_gene"))
ld_snp <- do.call(rbind, lapply(per_chr, `[[`, "ld_snp"))
gene_use <- unlist(lapply(per_chr, `[[`, "gene_use"))
G <- sum(vapply(per_chr, `[[`, integer(1), "G"))
p <- sum(vapply(per_chr, `[[`, integer(1), "p"))

betas_twas <- cbind(ztwas1 / sqrt(n_gwas1), ztwas2 / sqrt(n_gwas2))
ses_twas <- cbind(1 / sqrt(n_gwas1), 1 / sqrt(n_gwas2))

.taco_log(sprintf("Total genes G=%d. Total SNP reference p=%d.", G, p), file = log_file, verbose = opt$verbose)

# Prepare null set and Omega0
Omega0_alt <- matrix(c(1e-12, 1e-20, 1e-20, 1e-12), 2, 2)
Omega0_grex <- matrix(c(1e-12, 1e-20, 1e-20, 1e-12), 2, 2)
idx_null <- which(ztwas1^2 < 10 & ztwas2^2 < 10)
.taco_log(sprintf("Null subset size=%d", length(idx_null)), file = log_file, verbose = opt$verbose)

run_joint <- function() {
  .taco_log("Parameter estimation (JOINT): step1 free intercept on null", file = log_file, verbose = opt$verbose)
  para1 <- taco_esti(
    data.frame(Z = ztwas1, N = n_gwas1)[idx_null, ],
    data.frame(Z = ztwas2, N = n_gwas2)[idx_null, ],
    cbind(ld_gene[, 1], ld_snp[, 1])[idx_null, ],
    cbind(ld_gene[, 2], ld_snp[, 2])[idx_null, ],
    cbind(ld_gene[, 3], ld_snp[, 3])[idx_null, ],
    constrain_intercept = FALSE,
    nblocks = opt$nblocks,
    jknife = opt$jknife
  )

  .taco_log("Parameter estimation (JOINT): step2 constrained intercept on full", file = log_file, verbose = opt$verbose)
  para2 <- taco_esti(
    data.frame(Z = ztwas1, N = n_gwas1),
    data.frame(Z = ztwas2, N = n_gwas2),
    cbind(ld_gene[, 1], ld_snp[, 1]),
    cbind(ld_gene[, 2], ld_snp[, 2]),
    cbind(ld_gene[, 3], ld_snp[, 3]),
    int1 = para1$tau1$coefs[1],
    int2 = para1$tau2$coefs[1],
    intx = 0,
    constrain_intercept = TRUE,
    nblocks = opt$nblocks,
    jknife = opt$jknife
  )

  Sigmahat <- matrix(c(para2$tau1$coefs[1], para2$theta$coefs[1], para2$theta$coefs[1], para2$tau2$coefs[1]), 2, 2)
  Omegahat_grex <- matrix(c(G * para2$tau1$coefs[2], G * para2$theta$coefs[2], G * para2$theta$coefs[2], G * para2$tau2$coefs[2]), 2, 2)
  Omegahat_alt <- matrix(c(p * para2$tau1$coefs[3], p * para2$theta$coefs[3], p * para2$theta$coefs[3], p * para2$tau2$coefs[3]), 2, 2)

  list(para_null = para1, para_full = para2, Sigmahat = Sigmahat, Omegahat_grex = Omegahat_grex, Omegahat_alt = Omegahat_alt)
}

run_marginal <- function() {
  .taco_log("Parameter estimation (MARGINAL): step1 free intercept (gene) on null", file = log_file, verbose = opt$verbose)
  para1_gene <- taco_esti(
    data.frame(Z = ztwas1, N = n_gwas1)[idx_null, ],
    data.frame(Z = ztwas2, N = n_gwas2)[idx_null, ],
    cbind(ld_gene[, 1])[idx_null, ],
    cbind(ld_gene[, 2])[idx_null, ],
    cbind(ld_gene[, 3])[idx_null, ],
    constrain_intercept = FALSE,
    nblocks = opt$nblocks,
    jknife = opt$jknife
  )

  .taco_log("Parameter estimation (MARGINAL): step2 constrained intercept (snp) on full", file = log_file, verbose = opt$verbose)
  para2_snp <- taco_esti(
    data.frame(Z = ztwas1, N = n_gwas1),
    data.frame(Z = ztwas2, N = n_gwas2),
    cbind(ld_snp[, 1]),
    cbind(ld_snp[, 2]),
    cbind(ld_snp[, 3]),
    int1 = para1_gene$tau1$coefs[1],
    int2 = para1_gene$tau2$coefs[1],
    intx = 0,
    constrain_intercept = TRUE,
    nblocks = opt$nblocks,
    jknife = opt$jknife
  )

  .taco_log("Parameter estimation (MARGINAL): step3 constrained intercept (gene) on full", file = log_file, verbose = opt$verbose)
  para2_gene <- taco_esti(
    data.frame(Z = ztwas1, N = n_gwas1),
    data.frame(Z = ztwas2, N = n_gwas2),
    cbind(ld_gene[, 1]),
    cbind(ld_gene[, 2]),
    cbind(ld_gene[, 3]),
    int1 = para1_gene$tau1$coefs[1],
    int2 = para1_gene$tau2$coefs[1],
    intx = 0,
    constrain_intercept = TRUE,
    nblocks = opt$nblocks,
    jknife = opt$jknife
  )

  Sigmahat <- matrix(c(para2_snp$tau1$coefs[1], para2_snp$theta$coefs[1], para2_snp$theta$coefs[1], para2_snp$tau2$coefs[1]), 2, 2)
  Omegahat_grex <- matrix(c(G * para2_gene$tau1$coefs[2], G * para2_gene$theta$coefs[2], G * para2_gene$theta$coefs[2], G * para2_gene$tau2$coefs[2]), 2, 2)
  Omegahat_alt <- matrix(c(p * para2_snp$tau1$coefs[2], p * para2_snp$theta$coefs[2], p * para2_snp$theta$coefs[2], p * para2_snp$tau2$coefs[2]), 2, 2)

  list(para_null_gene = para1_gene, para_full_gene = para2_gene, para_full_snp = para2_snp, Sigmahat = Sigmahat, Omegahat_grex = Omegahat_grex, Omegahat_alt = Omegahat_alt)
}

do_joint <- opt$method %in% c("joint", "both")
do_marg <- opt$method %in% c("marginal", "both")

est_joint <- if (do_joint) run_joint() else NULL
est_marg <- if (do_marg) run_marginal() else NULL

log_est <- function(est, tag) {
  if (is.null(est)) {
    return(invisible(NULL))
  }

  .taco_log(sprintf("===== %s ESTIMATION (raw; before constraints) =====", tag), file = log_file, verbose = opt$verbose)
  .taco_log(sprintf("Sigmahat: %s", paste(round(c(est$Sigmahat), 6), collapse = ",")), file = log_file, verbose = opt$verbose)
  .taco_log(sprintf("Omegahat_grex: %s", paste(round(c(est$Omegahat_grex), 6), collapse = ",")), file = log_file, verbose = opt$verbose)
  .taco_log(sprintf("Omegahat_alt: %s", paste(round(c(est$Omegahat_alt), 6), collapse = ",")), file = log_file, verbose = opt$verbose)

  cons <- .taco_apply_constraints(est$Sigmahat, est$Omegahat_grex, est$Omegahat_alt)
  est$constraints <- cons
  .taco_log(sprintf("===== %s ESTIMATION (after constraints) =====", tag), file = log_file, verbose = opt$verbose)
  .taco_log(sprintf("Sigmahat: %s", paste(round(c(cons$after$Sigmahat), 6), collapse = ",")), file = log_file, verbose = opt$verbose)
  .taco_log(sprintf("Omegahat_grex: %s", paste(round(c(cons$after$Omegahat_grex), 6), collapse = ",")), file = log_file, verbose = opt$verbose)
  .taco_log(sprintf("Omegahat_alt: %s", paste(round(c(cons$after$Omegahat_alt), 6), collapse = ",")), file = log_file, verbose = opt$verbose)

  est
}

est_joint <- log_est(est_joint, "JOINT")
est_marg <- log_est(est_marg, "MARGINAL")

run_gmm_block <- function(Sigmahat, Omegahat_grex, Omegahat_alt) {
  out_gmm <- taco_gmm(betas_twas, ses_twas, ld_gene, ld_snp, Omegahat_grex / G, Omegahat_alt / p, Sigmahat)
  out_grex0 <- taco_gmm(betas_twas, ses_twas, ld_gene, ld_snp, Omega0_grex, Omegahat_alt / p, Sigmahat)
  out_alt0 <- taco_gmm(betas_twas, ses_twas, ld_gene, ld_snp, Omegahat_grex / G, Omega0_alt, Sigmahat)
  ptwas1 <- 2 * pnorm(abs(ztwas1), lower.tail = FALSE)
  ptwas2 <- 2 * pnorm(abs(ztwas2), lower.tail = FALSE)
  list(out_gmm = out_gmm, out_grex0 = out_grex0, out_alt0 = out_alt0, ptwas1 = ptwas1, ptwas2 = ptwas2)
}

final_outputs <- list()
if (!is.null(est_joint)) {
  .taco_log("Running GMM (JOINT)...", file = log_file, verbose = opt$verbose)
  cons <- est_joint$constraints$after
  final_outputs$joint <- c(est_joint, run_gmm_block(cons$Sigmahat, cons$Omegahat_grex, cons$Omegahat_alt))
}
if (!is.null(est_marg)) {
  .taco_log("Running GMM (MARGINAL)...", file = log_file, verbose = opt$verbose)
  cons <- est_marg$constraints$after
  final_outputs$marginal <- c(est_marg, run_gmm_block(cons$Sigmahat, cons$Omegahat_grex, cons$Omegahat_alt))
}

final <- list(
  meta = list(
    start_time = run_start,
    args = opt,
    chrs = chrs
  ),
  inputs = list(
    gwas1 = opt$gwas1,
    gwas2 = opt$gwas2,
    eqtl1 = opt$eqtl1,
    eqtl2 = opt$eqtl2,
    plink_prefix = opt$`plink-prefix`,
    map = opt$map,
    pop1 = opt$pop1,
    pop2 = opt$pop2
  ),
  data = list(
    G = G,
    p = p,
    gene_use = gene_use,
    ztwas = cbind(ztwas1 = ztwas1, ztwas2 = ztwas2),
    ngwas = cbind(n_gwas1 = n_gwas1, n_gwas2 = n_gwas2),
    ldgene = ld_gene,
    ldsnp = ld_snp
  ),
  results = final_outputs,
  per_chr = if (isTRUE(opt$`save-per-chr`)) NULL else per_chr
)

out_rds <- file.path(opt$out, paste0(opt$prefix, "_results.rds"))
saveRDS(final, out_rds)
.taco_log(sprintf("Saved results: %s", out_rds), file = log_file, verbose = opt$verbose)

if (isTRUE(opt$`save-tsv`)) {
  # Save a wide table for easy plotting
  df <- data.frame(gene = gene_use)
  if (!is.null(final_outputs$marginal)) {
    df$taco_marg <- final_outputs$marginal$out_gmm$p[, 1]
    df$grex0_marg <- final_outputs$marginal$out_grex0$p[, 1]
    df$alt0_marg <- final_outputs$marginal$out_alt0$p[, 1]
    df$twas1 <- final_outputs$marginal$ptwas1
  }
  if (!is.null(final_outputs$joint)) {
    df$taco_joint <- final_outputs$joint$out_gmm$p[, 1]
    df$grex0_joint <- final_outputs$joint$out_grex0$p[, 1]
    df$alt0_joint <- final_outputs$joint$out_alt0$p[, 1]
  }
  out_tsv <- file.path(opt$out, paste0(opt$prefix, "_pvalues.tsv"))
  data.table::fwrite(df, out_tsv, sep = "\t")
  .taco_log(sprintf("Saved p-values table: %s", out_tsv), file = log_file, verbose = opt$verbose)
}

# Optional: render an analysis report
if (isTRUE(opt$report)) {
  fmt <- tolower(trimws(opt$`report-format`))
  if (!fmt %in% c("html", "pdf")) {
    stop("Unsupported --report-format: ", opt$`report-format`, ". Use html or pdf.")
  }
  ext <- if (fmt == "pdf") "pdf" else "html"
  default_report <- file.path(opt$out, paste0(opt$prefix, "_report.", ext))
  report_file <- if (nzchar(opt$`report-file`)) opt$`report-file` else default_report

  .taco_log(sprintf("Rendering report (%s): %s", fmt, report_file), file = log_file, verbose = opt$verbose)

  tpl <- system.file("scripts", "taco_report.Rmd", package = "taco")
  if (!nzchar(tpl) || !file.exists(tpl)) {
    # dev-mode fallback
    args_file <- sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grepl("^--file=", commandArgs(trailingOnly = FALSE))][1])
    this_file <- tryCatch(normalizePath(args_file), error = function(e) "")
    repo_root <- if (nzchar(this_file)) dirname(dirname(dirname(this_file))) else normalizePath(getwd())
    tpl <- file.path(repo_root, "inst", "scripts", "taco_report.Rmd")
  }
  if (!nzchar(tpl) || !file.exists(tpl)) {
    stop("Cannot locate report template taco_report.Rmd. Tried: ", tpl)
  }

  # Prepare params passed into Rmd
  p_thr <- opt$`report-pthr`
  if (is.na(p_thr)) {
    p_thr <- 0.05 / max(1, length(gene_use))
  }

  # Render into same directory, then rename, to guarantee a single final file path.
  if (!requireNamespace("rmarkdown", quietly = TRUE)) {
    stop("Package 'rmarkdown' is required for --report. Please install it (it is in Suggests).")
  }

  out_dir <- dirname(report_file)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # Resolve to absolute paths so Rmd can find them regardless of where it runs
  out_dir_abs <- normalizePath(out_dir)
  results_rds_abs <- normalizePath(out_rds)
  log_file_abs <- normalizePath(log_file)

  params <- list(
    results_rds = results_rds_abs,
    log_file = log_file_abs,
    method = opt$method,
    pop1 = opt$pop1,
    pop2 = opt$pop2,
    report_title = opt$`report-title`,
    p_thr = p_thr,
    topN = opt$`report-topN`
  )

  # rmarkdown will create a *_files dir for HTML; we keep the main deliverable as a single file.
  rendered <- tryCatch(
    {
      rmarkdown::render(
        input = tpl,
        output_format = if (fmt == "pdf") "pdf_document" else "html_document",
        output_file = basename(report_file),
        output_dir = out_dir,
        intermediates_dir = out_dir,
        knit_root_dir = out_dir_abs,
        params = params,
        quiet = !isTRUE(opt$verbose),
        envir = new.env(parent = globalenv())
      )
    },
    error = function(e) {
      .taco_log(sprintf("Report rendering FAILED: %s", conditionMessage(e)), file = log_file_abs, verbose = opt$verbose)
      NULL
    }
  )

  if (!is.null(rendered)) {
    .taco_log(sprintf("Report rendered: %s", rendered), file = log_file_abs, verbose = opt$verbose)

    if (isTRUE(opt$`report-open`)) {
      try(utils::browseURL(rendered), silent = TRUE)
    }
  }
}

.taco_log("TACO CLI finished.", file = log_file, verbose = opt$verbose)

run_end <- Sys.time()
.taco_log(sprintf("TACO CLI end: %s", format(run_end, "%Y-%m-%d %H:%M:%S")), file = log_file, verbose = opt$verbose)
