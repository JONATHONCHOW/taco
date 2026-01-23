# Gene mapping information

A dataset containing gene annotation information including chromosome,
start, end, width, gene_id, and gene_name.

## Usage

``` r
genemap
```

## Format

A data frame with the following columns:

- chr:

  Chromosome identifier (numeric, 1-22)

- start:

  Start position of the gene (numeric)

- end:

  End position of the gene (numeric)

- width:

  Length of the gene (numeric)

- gene_id:

  Ensembl gene ID (version number removed)

- gene_name:

  Gene symbol

## Source

GENCODE v12 annotation (hg38)
