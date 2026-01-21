#' Compute LD Matrices and Adjusted Statistics for TACO
#'
#' This function computes the necessary LD matrices (gene-level and SNP-level) and
#' predicts TWAS statistics using reference genotype data and eQTL weights.
#'
#' @param gwas1_file Path to the Population 1 GWAS summary statistics.
#' @param gwas2_file Path to the Population 2 GWAS summary statistics.
#' @param eqtl1_file Path to the Population 1 eQTL weights.
#' @param eqtl2_file Path to the Population 2 eQTL weights.
#' @param plink_file Path to the reference PLINK file (including .bed, .bim, .fam).
#' @param map_file Path to the population map file (sample ID to population mapping).
#' @param pop1 Character string for Population 1 label (default "AFR").
#' @param pop2 Character string for Population 2 label (default "EUR").
#' @param chr_i Chromosome number/identifier. If provided, input GWAS and weights will be filtered to this chromosome.
#' @param minsnp Minimum number of SNPs required per gene (default 2).
#' @param cols_gwas1 Named list of column names for \code{gwas1}. Must include: chr, pos38, eff (effect allele), ref (ref allele), beta, se, N.
#' @param cols_gwas2 Named list of column names for \code{gwas2}. Must include: chr, pos38, eff (effect allele), ref (ref allele), beta, se, N.
#' @param cols_eqtl Named list of column names for weights. Must include: gene, weight, eff (effect allele), ref (ref allele), pos38, chr.
#' @param cols_map Named list of column names for population map. Must include: id, pop.
#'
#' @return A list containing:
#' \describe{
#'   \item{G}{Number of genes processed.}
#'   \item{p}{Number of SNPs.}
#'   \item{snp_ref}{Vector of reference SNPs used.}
#'   \item{idx_0af}{Logical vector indicating SNPs with zero allele frequency.}
#'   \item{gene_chr}{Vector of processed genes.}
#'   \item{outg}{Vector of excluded genes.}
#'   \item{yhat1}{Predicted expression matrix for Pop 1.}
#'   \item{yhat2}{Predicted expression matrix for Pop 2.}
#'   \item{ztwas1}{TWAS Z-scores for Pop 1.}
#'   \item{ztwas2}{TWAS Z-scores for Pop 2.}
#'   \item{n_gwas1}{Median GWAS sample size for Pop 1 genes.}
#'   \item{n_gwas2}{Median GWAS sample size for Pop 2 genes.}
#'   \item{ld_gene}{Matrix of gene-level LD (correlations).}
#'   \item{ld_snp}{Matrix of SNP-level LD.}
#' }
#'
#' @importFrom data.table fread
#' @importFrom genio read_plink read_bim read_fam
#' @importFrom utils read.table
#' @importFrom stats cov cor median sd na.omit
#' @export
taco_ld <- function(
    gwas1_file,
    gwas2_file,
    eqtl1_file,
    eqtl2_file,
    plink_file,
    map_file,
    pop1 = "AFR",
    pop2 = "EUR",
    chr_i = NULL,
    minsnp = 2,
    cols_gwas1 = list(chr = "chr", pos38 = "pos38", eff = "eff", ref = "ref", beta = "beta", se = "se", N = "N"),
    cols_gwas2 = list(chr = "chr", pos38 = "pos38", eff = "eff", ref = "ref", beta = "beta", se = "se", N = "N"),
    cols_eqtl = list(gene = "gene", weight = "weight", eff = "eff", ref = "ref", pos38 = "pos38", chr = "chr"),
    cols_map = list(id = "id", pop = "pop")) {
  
  # Helper function for complement
  comple <- function(allele) {
    ifelse(allele == "A", "T", ifelse(allele == "T", "A", ifelse(allele == "G", "C", ifelse(allele == "C", "G", allele))))
  }

  # Load GWAS and eQTL data
  gwas1 <- data.table::fread(gwas1_file)
  gwas2 <- data.table::fread(gwas2_file)
  eqtl1 <- data.table::fread(eqtl1_file)
  eqtl2 <- data.table::fread(eqtl2_file)

  # Filter data by chromosome if specified
  if (!is.null(chr_i)) {
    # Helper to handle both numeric '1' and string 'chr1' format
    filter_chr_helper <- function(df, col_name, c) {
      mask <- df[[col_name]] == c
      if (sum(mask) == 0) {
        mask <- df[[col_name]] == paste0("chr", c)
      }
      df[mask, ]
    }

    gwas1 <- filter_chr_helper(gwas1, cols_gwas1$chr, chr_i)
    gwas2 <- filter_chr_helper(gwas2, cols_gwas2$chr, chr_i)
    eqtl1 <- filter_chr_helper(eqtl1, cols_eqtl$chr, chr_i)
    eqtl2 <- filter_chr_helper(eqtl2, cols_eqtl$chr, chr_i)
  }

  # 1. Prepare GWAS Data
  # Map columns to internal standard names
  col_select_g1 <- c(
    cols_gwas1$chr, cols_gwas1$pos38, cols_gwas1$eff, cols_gwas1$ref,
    cols_gwas1$beta, cols_gwas1$se, cols_gwas1$N
  )
  gwas1_chr <- gwas1[, ..col_select_g1]
  colnames(gwas1_chr) <- c("chr", "pos38", "eff", "ref", "beta", "se", "N")
  gwas1_chr <- stats::na.omit(gwas1_chr)

  col_select_g2 <- c(
    cols_gwas2$chr, cols_gwas2$pos38, cols_gwas2$eff, cols_gwas2$ref,
    cols_gwas2$beta, cols_gwas2$se, cols_gwas2$N
  )
  gwas2_chr <- gwas2[, ..col_select_g2]
  colnames(gwas2_chr) <- c("chr", "pos38", "eff", "ref", "beta", "se", "N")
  gwas2_chr <- stats::na.omit(gwas2_chr)

  # Keep full chromosome summary stats for later SNP-level LD computation (match MESA_TGP_Height_AFR.R logic)
  gwas1_chr_full <- gwas1_chr
  gwas2_chr_full <- gwas2_chr

  # 2. Prepare eQTL Weights Data
  col_select_w1 <- c(
    cols_eqtl$chr, cols_eqtl$pos38, cols_eqtl$gene,
    cols_eqtl$weight, cols_eqtl$ref, cols_eqtl$eff
  )
  eqtl1_chr <- eqtl1[, ..col_select_w1]
  colnames(eqtl1_chr) <- c("chr", "pos38", "gene", "weight", "ref", "eff")
  
  col_select_w2 <- c(
    cols_eqtl$chr, cols_eqtl$pos38, cols_eqtl$gene,
    cols_eqtl$weight, cols_eqtl$ref, cols_eqtl$eff
  )
  eqtl2_chr <- eqtl2[, ..col_select_w2]
  colnames(eqtl2_chr) <- c("chr", "pos38", "gene", "weight", "ref", "eff")

  # 3. Load Reference Data
  plink_obj <- genio::read_plink(plink_file)
  bim <- genio::read_bim(paste0(plink_file, ".bim"))
  colnames(bim) <- c("chr", "id", "posg", "pos38", "eff", "ref")
  fam <- genio::read_fam(paste0(plink_file, ".fam"))
  colnames(fam) <- c("fam", "id", "pat", "mat", "sex", "pheno")
  map <- utils::read.table(map_file)

  # 4. Filter and Intersect SNPs
  snp_chr <- union(unique(eqtl1_chr$pos38), unique(eqtl2_chr$pos38))

  # Intersection
  snp_use <- Reduce(intersect, list(snp_chr, bim$pos38, gwas1_chr$pos38, gwas2_chr$pos38))
  bim_use <- bim[match(snp_use, bim$pos38), ]

  # Select genotypes
  geno_use <- t(plink_obj$X[match(snp_use, bim$pos38), ])

  # Select Samples
  # Use provided column mapping for map file
  samples_1 <- map[which(map[[cols_map$pop]] == pop1), ][[cols_map$id]]
  samples_2 <- map[which(map[[cols_map$pop]] == pop2), ][[cols_map$id]]

  inds1 <- intersect(samples_1, fam$id)
  inds2 <- intersect(samples_2, fam$id)

  X1_chr <- geno_use[match(inds1, fam$id), ]
  X2_chr <- geno_use[match(inds2, fam$id), ]

  # 5. Harmonize GWAS Statistics
  gwas1_chr <- gwas1_chr[match(snp_use, gwas1_chr$pos38), ]
  gwas2_chr <- gwas2_chr[match(snp_use, gwas2_chr$pos38), ]

  gwas1_chr$zscore <- gwas1_chr$beta / gwas1_chr$se
  gwas2_chr$zscore <- gwas2_chr$beta / gwas2_chr$se

  # Flip z-scores if reference allele mismatches (but matches complement or swapped)
  idx1_exchange <- which(gwas1_chr$ref != comple(bim_use$ref) & gwas1_chr$ref != bim_use$ref)
  if (length(idx1_exchange) != 0) {
    gwas1_chr$zscore[idx1_exchange] <- -gwas1_chr$zscore[idx1_exchange]
  }

  idx2_exchange <- which(gwas2_chr$ref != comple(bim_use$ref) & gwas2_chr$ref != bim_use$ref)
  if (length(idx2_exchange) != 0) {
    gwas2_chr$zscore[idx2_exchange] <- -gwas2_chr$zscore[idx2_exchange]
  }

  # 6. Compute TWAS Weights and LD
  # Keep full weights for coverage check
  eqtl1_chr_full <- eqtl1_chr
  eqtl2_chr_full <- eqtl2_chr

  # Filter weights to used SNPs
  eqtl1_chr <- eqtl1_chr[eqtl1_chr$pos38 %in% snp_use, ]
  eqtl2_chr <- eqtl2_chr[eqtl2_chr$pos38 %in% snp_use, ]

  gene1_chr <- eqtl1_chr$gene
  gene2_chr <- eqtl2_chr$gene
  gene_chr <- intersect(unique(gene1_chr), unique(gene2_chr))

  yhat1 <- matrix(0, length(inds1), length(gene_chr))
  yhat2 <- matrix(0, length(inds2), length(gene_chr))
  ztwas1 <- rep(0, length(gene_chr))
  ztwas2 <- rep(0, length(gene_chr))
  n_gwas1 <- rep(0, length(gene_chr))
  n_gwas2 <- rep(0, length(gene_chr))
  outg <- vector()

  for (g in gene_chr) {
    # Process Pop 1
    index1 <- which(eqtl1_chr$gene == g)
    index1_full <- which(eqtl1_chr_full$gene == g)
    
    eqtl1_cur <- eqtl1_chr$weight[index1]
    eqtl1_ref <- eqtl1_chr$ref[index1]
    pos1 <- eqtl1_chr$pos38[index1]
    X1 <- as.matrix(X1_chr[, match(pos1, snp_use)])
    
    idx_0af <- apply(X1, 2, stats::sd) == 0
    index1 <- index1[!idx_0af]
    eqtl1_cur <- eqtl1_cur[!idx_0af]
    eqtl1_ref <- eqtl1_ref[!idx_0af]
    pos1 <- pos1[!idx_0af]
    X1 <- as.matrix(X1[, !idx_0af])

    # Checking logic: sufficient SNPs and coverage > 50%
    if (length(index1) >= minsnp && length(index1) > length(index1_full) / 2) {
      ref1 <- bim_use$ref[match(pos1, bim_use$pos38)]
      idx_exchange <- which(eqtl1_ref != comple(ref1) & eqtl1_ref != ref1)
      if (length(idx_exchange) != 0) {
        eqtl1_cur[idx_exchange] <- -eqtl1_cur[idx_exchange]
      }
      yhat1[, which(gene_chr == g)] <- X1 %*% eqtl1_cur

      gwas1_temp <- gwas1_chr$zscore[match(pos1, gwas1_chr$pos38)]
      cov_X1 <- stats::cov(X1)
      ztwas1[which(gene_chr == g)] <- sum(eqtl1_cur * gwas1_temp * sqrt(diag(cov_X1))) / sqrt(t(eqtl1_cur %*% cov_X1 %*% eqtl1_cur))
      n_gwas1[which(gene_chr == g)] <- stats::median(gwas1_chr$N[match(pos1, gwas1_chr$pos38)])
    } else {
      outg <- c(outg, which(gene_chr == g))
    }

    # Process Pop 2
    index2 <- which(eqtl2_chr$gene == g)
    index2_full <- which(eqtl2_chr_full$gene == g)

    eqtl2_cur <- eqtl2_chr$weight[index2]
    eqtl2_ref <- eqtl2_chr$ref[index2]
    pos2 <- eqtl2_chr$pos38[index2]
    X2 <- as.matrix(X2_chr[, match(pos2, snp_use)])
    
    idx_0af <- apply(X2, 2, stats::sd) == 0
    index2 <- index2[!idx_0af]
    eqtl2_cur <- eqtl2_cur[!idx_0af]
    eqtl2_ref <- eqtl2_ref[!idx_0af]
    pos2 <- pos2[!idx_0af]
    X2 <- as.matrix(X2[, !idx_0af])

    if (length(index2) >= minsnp && length(index2) > length(index2_full) / 2) {
      ref2 <- bim_use$ref[match(pos2, bim_use$pos38)]
      idx_exchange <- which(eqtl2_ref != comple(ref2) & eqtl2_ref != ref2)
      if (length(idx_exchange) != 0) {
        eqtl2_cur[idx_exchange] <- -eqtl2_cur[idx_exchange]
      }
      yhat2[, which(gene_chr == g)] <- X2 %*% eqtl2_cur

      gwas2_temp <- gwas2_chr$zscore[match(pos2, gwas2_chr$pos38)]
      cov_X2 <- stats::cov(X2)
      ztwas2[which(gene_chr == g)] <- sum(eqtl2_cur * gwas2_temp * sqrt(diag(cov_X2))) / sqrt(t(eqtl2_cur %*% cov_X2 %*% eqtl2_cur))
      n_gwas2[which(gene_chr == g)] <- stats::median(gwas2_chr$N[match(pos2, gwas2_chr$pos38)])
    } else {
      outg <- c(outg, which(gene_chr == g))
    }
  }

  flag1 <- apply(yhat1, 2, stats::sd) == 0
  flag2 <- apply(yhat2, 2, stats::sd) == 0
  outg <- Reduce(union, list(outg, which(flag1 == TRUE), which(flag2 == TRUE)))

  if (length(outg) != 0) {
    yhat1 <- as.matrix(yhat1[, -outg])
    yhat2 <- as.matrix(yhat2[, -outg])
    ztwas1 <- ztwas1[-outg]
    ztwas2 <- ztwas2[-outg]
    n_gwas1 <- n_gwas1[-outg]
    n_gwas2 <- n_gwas2[-outg]
  }

  # 7. Compute LD Matrices
  cor1_gene <- stats::cor(yhat1, yhat1)
  cor2_gene <- stats::cor(yhat2, yhat2)
  ld1_gene <- rowSums(cor1_gene^2)
  ld2_gene <- rowSums(cor2_gene^2)
  ld12_gene <- rowSums(cor1_gene * cor2_gene)
  ld_gene <- cbind(ld1_gene, ld2_gene, ld12_gene)

  # For SNP LD, we reconsider reference SNPs
  # Use the full GWAS SNPs for the chromosome (not just those in snp_use)
  snp_ref <- Reduce(intersect, list(bim$pos38, gwas1_chr_full$pos38, gwas2_chr_full$pos38))
  X1_ref <- as.matrix(t(plink_obj$X[match(snp_ref, bim$pos38), match(inds1, fam$id)]))
  X2_ref <- as.matrix(t(plink_obj$X[match(snp_ref, bim$pos38), match(inds2, fam$id)]))

  idx_0af_ref <- apply(X1_ref, 2, stats::sd) == 0 | apply(X2_ref, 2, stats::sd) == 0
  X1_ref <- as.matrix(X1_ref[, !idx_0af_ref])
  X2_ref <- as.matrix(X2_ref[, !idx_0af_ref])

  cor1_snp <- stats::cor(yhat1, X1_ref)
  cor2_snp <- stats::cor(yhat2, X2_ref)
  ld1_snp <- rowSums(cor1_snp^2)
  ld2_snp <- rowSums(cor2_snp^2)
  ld12_snp <- rowSums(cor1_snp * cor2_snp)
  ld_snp <- cbind(ld1_snp, ld2_snp, ld12_snp)

  G <- length(gene_chr) - length(unique(outg))
  p <- length(which(idx_0af_ref == FALSE))

  # 8. Return List
  list(
    G = G, p = p, snp_ref = snp_ref, idx_0af = idx_0af_ref,
    gene_chr = gene_chr, outg = outg,
    yhat1 = yhat1, yhat2 = yhat2,
    ztwas1 = ztwas1, ztwas2 = ztwas2,
    n_gwas1 = n_gwas1, n_gwas2 = n_gwas2,
    ld_gene = ld_gene, ld_snp = ld_snp
  )
}
