#!/bin/bash

# Find your own working directory
cd "$(dirname "$0")/../.." || exit

echo "Current working directory: $(pwd)"

# Create output directory
mkdir -p output/tutorial

# Get input file paths
GWAS1="data/sumstats/afr_height_gwas.txt.gz"
GWAS2="data/sumstats/eur_height_gwas.txt.gz"
EQTL1="data/eqtl/afr_eqtl.txt.gz"
EQTL2="data/eqtl/eur_eqtl.txt.gz"
PLINK="data/genome/tgp_chr{CHR}"
MAP=$(Rscript -e 'cat(system.file("extdata", "popmap.txt", package = "taco"))')

echo "Running TACO CLI..."

CMD=(
  taco
  --gwas1 "$GWAS1"
  --gwas2 "$GWAS2"
  --eqtl1 "$EQTL1"
  --eqtl2 "$EQTL2"
  --plink-prefix "$PLINK"
  --map "$MAP"
  --pop1 AFR --pop2 EUR
  --chr 1-22
  --minsnp 2
  --cols-gwas1 chr=chr,pos38=pos38,eff=eff,ref=ref,beta=beta,se=se,N=N
  --cols-gwas2 chr=chr,pos38=pos38,eff=eff,ref=ref,beta=beta,se=se,N=N
  --cols-eqtl gene=gene,weight=weight,eff=eff,ref=ref,pos38=pos38,chr=chr
  --cols-map id=id,pop=pop
  --method both
  --parallel-chr TRUE
  --ncores 72
  --use-fast-cor TRUE
  --out output/tutorial
  --prefix output_taco_cli
  --save-per-chr TRUE
  --save-tsv TRUE
  --verbose TRUE
  --keep-matrices FALSE
  --report TRUE
  --report-format html
)

"${CMD[@]}"

echo "TACO CLI run completed."
