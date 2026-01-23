#' Gene mapping information
#'
#' A dataset containing gene annotation information including chromosome, start, end, width, gene_id, and gene_name.
#'
#' @docType data
#'
#' @format A data frame with the following columns:
#' \describe{
#'   \item{chr}{Chromosome identifier (numeric, 1-22)}
#'   \item{start}{Start position of the gene (numeric)}
#'   \item{end}{End position of the gene (numeric)}
#'   \item{width}{Length of the gene (numeric)}
#'   \item{gene_id}{Ensembl gene ID (version number removed)}
#'   \item{gene_name}{Gene symbol}
#' }
#' @source GENCODE v12 annotation (hg38)
"genemap"
