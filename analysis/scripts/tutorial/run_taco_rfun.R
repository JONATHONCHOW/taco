# Find your own working directory
setwd(here::here("analysis"))

library(taco)

# Run taco_ld function with chromosome 22
output_taco_rfun_chr22 <- taco_ld(
  gwas1_file = "data/sumstats/afr_height_gwas.txt.gz",
  gwas2_file = "data/sumstats/eur_height_gwas.txt.gz",
  eqtl1_file = "data/eqtl/afr_eqtl.txt.gz",
  eqtl2_file = "data/eqtl/eur_eqtl.txt.gz",
  plink_file = "data/genome/tgp_chr22",
  map_file = system.file("extdata", "popmap.txt", package = "taco"),
  pop1 = "AFR",
  pop2 = "EUR",
  chr_i = 22,
  minsnp = 2,
  cols_gwas1 = list(chr = "chr", pos38 = "pos38", eff = "eff", ref = "ref", beta = "beta", se = "se", N = "N"),
  cols_gwas2 = list(chr = "chr", pos38 = "pos38", eff = "eff", ref = "ref", beta = "beta", se = "se", N = "N"),
  cols_eqtl = list(gene = "gene", weight = "weight", eff = "eff", ref = "ref", pos38 = "pos38", chr = "chr"),
  cols_map = list(id = "id", pop = "pop")
)
saveRDS(output_taco_rfun_chr22, file = "output/tutorial/output_taco_rfun_chr22.rds")
print("TACO R function tutorial for taco_ld run completed.")
