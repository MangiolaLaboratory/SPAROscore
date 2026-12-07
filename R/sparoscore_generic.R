#' Compute SPAROscores
#'
#' Computes SPAROscores for one or more gene signatures from a matrix-like
#' object, a Seurat object, or a Bioconductor `SummarizedExperiment`-derived
#' object.
#'
#' For matrix-like input it returns a matrix of signature scores. For Seurat and
#' `SummarizedExperiment`-derived objects it adds the scores to the object's
#' metadata and returns the object.
#'
#' @details
#'
#' sparoscore() is an S4 generic that dispatches on the class of data.
#' The method selected determines how SPAROscores are computed and where the
#' results are stored.
#'
#'
#' The method fits a discrete exponential model of rank to the signature genes
#' in each of the column (sample, cell, or spatial location) in the provided
#' gene expression data. The model gives rank \eqn{r} probability
#' proportional to \eqn{e^{\theta r / G}}, where \eqn{G} is the number of
#' genes and \eqn{\theta} is a skew parameter. Each signature gene's
#' likelihood is the total model probability of its tie block, so tied genes
#' (including the lowest ranks merged by `collapse_ranks`) are not treated as
#' distinct ranks. The maximum likelihood estimate of \eqn{\theta} is found
#' by root finding on the derivative of the log-likelihood, and the score is
#' the normalized expected rank under the fitted model.
#'
#' A score above 0.5 means
#' the signature genes are concentrated among the highest-expressed genes in
#' that cell, below 0.5 among the lowest, and 0.5 means no skew. 0.5 is also
#' returned when the skew cannot be estimated.
#'
#' Signature genes absent from the data trigger a warning and are dropped.
#' An error is raised if a signature has no genes in the data. Gene IDs (row
#' names) must be unique.
#'
#' If `data_has_ranks = FALSE`, genes are first ranked within each sample,
#' cell, or spatial location with [get_ranks()]: ascending, with ties at the
#' minimum rank. If `data_has_ranks = TRUE`, the supplied ranks must come
#' from [get_ranks()] and are used as given. In both cases, the
#' `collapse_ranks` lowest distinct ranks in each column are then merged
#' into one when scores are computed (see [get_scores()]).
#'
#' If `down_signatures` is supplied, each signature's down score is
#' subtracted from its up score, giving values between -1 and 1.
#' `down_signatures` must be the same type as `signatures`.
#' Signatures are paired one-to-one by name for lists and
#' `GeneSetCollection`s (even when there is only one),
#' and regardless of name for a single character vector or `GeneSet`. Gene
#' counts may differ between up and down signatures.
#'
#' For Seurat objects, computed ranks are stored in a `"ranks"` layer of the
#' assay. For `SummarizedExperiment`-derived objects, they are stored in a
#' `"ranks"` assay. Existing `"ranks"` data and existing metadata columns with
#' the same names as the scores are overwritten, with a warning. Use `prefix`
#' to avoid this.
#'
#' @param data Input data object.
#' Supported classes include:
#' \itemize{
#'   \item Dense matrices (`matrix`)
#'   \item Sparse matrices (`sparseMatrix`)
#'   \item Delayed matrices (`DelayedMatrix`)
#'   \item Data frames
#'   \item Seurat objects
#'   \item `SummarizedExperiment` (and derived objects)
#'   \item `SingleCellExperiment`
#'   \item `SpatialExperiment`
#'   \item `RangedSummarizedExperiment`
#' }
#'  Genes are in rows, with unique row names. Samples or cells or spatial
#'  locations are in columns.
#'
#'
#' @param signatures Gene signature(s) to score.
#' Supported inputs include:
#' \itemize{
#'   \item A character vector representing a single gene signature.
#'   \item A named list of character vectors representing multiple signatures.
#'   \item A `GeneSet` object.
#'   \item A `GeneSetCollection` object.
#' }
#'
#'
#' @param down_signatures Optional signature(s) to be considered for scoring
#'  the down-regulation effect. Must be the same type as `signatures`.
#'  For lists and GeneSetCollections, names must match those of signatures.
#'   Defaults to `NULL`.
#'
#'   When down_signatures is not NULL,
#'   Final Score <- Score(signatures) - Score(down_signatures)
#'
#'
#' @param data_has_ranks Logical indicating whether the supplied data already
#' contains feature ranks. If `FALSE` (default), ranks are computed from
#' expression values prior to scoring.
#'
#'
#' @param assay Character string specifying the name of
#' the assay containing the data to use.
#' When data_has_ranks = FALSE, this assay should contain expression counts.
#' When data_has_ranks = TRUE, it should contain pre-computed ranks.
#' Defaults to "RNA" for Seurat objects.
#' Defaults to "counts" for SummarizedExperiment-derived objects.
#' Ignored for matrix-like inputs.
#'
#'
#' @param layer Character string specifying the name
#' of the assay layer containing the data to use.
#' When data_has_ranks = FALSE, this layer should contain expression counts.
#' When data_has_ranks = TRUE, it should contain pre-computed ranks.
#' Defaults to "counts"
#' Used only for Seurat objects. Ignored for all other inputs.
#'
#'
#' @param collapse_ranks A positive integer giving the number of lowest distinct
#' rank values, per column, to merge into the minimum rank. Used only when
#'   `data_has_ranks = FALSE`. Defaults to 4.
#'
#'
#' @param prefix A string prepended to the names of the score columns.
#'   Defaults to `""`.
#'
#'
#' @param theta_bounds A numeric vector of length 2 giving the search range
#'   for `theta`, the skew parameter in the fitted model.
#'   Defaults to `c(-500, 500)`.
#'   Magnitudes much beyond 700 risk overflow.
#'
#' @returns
#' Method-dependent:
#' \itemize{
#'   \item Matrix-like inputs return a numeric matrix of SPAROscores.
#'   \item Seurat inputs return the Seurat object with
#'   \itemize{
#'              \item One or more metadata columns containing SPAROscores
#'              for the supplied signature(s).
#'              \item A "ranks" layer added to the selected assay
#'              when ranks are calculated from expression data.
#'          }
#'   \item SummarizedExperiment-derived inputs return the same object with
#'   \itemize{
#'           \item One or more SPAROscore columns added to colData().
#'           \item A "ranks" assay added when ranks are computed from
#'           expression data.
#'          }
#' }
#'
#' @seealso
#' [get_ranks()],
#' [get_scores()]
#'
#' @examples
#' set.seed(1)
#' counts <- matrix(
#'     sample(0:10, 500, replace = TRUE),
#'     nrow = 50,
#'     dimnames = list(paste0("gene", 1:50), paste0("cell", 1:10))
#' )
#'
#' # One signature
#' sparoscore(counts, c("gene1", "gene2", "gene3"))
#'
#' # Several signatures
#' sparoscore(counts, list(SignatureA = c("gene1", "gene2", "gene3"),
#'                         SignatureB = c("gene10", "gene11", "gene12")))
#'
#' # Up minus down
#' sparoscore(counts, c("gene1", "gene2", "gene3"),
#'            down_signatures = c("gene10", "gene11", "gene12"))
#'
#' # Reuse pre-computed ranks
#' ranks <- get_ranks(counts)
#' sparoscore(ranks, c("gene1", "gene2", "gene3"), data_has_ranks = TRUE)
#'
#' \dontrun{
#' # Seurat object
#' seurat_object <- Seurat::CreateSeuratObject(counts = counts)
#' seurat_object <- sparoscore(seurat_object, c("gene1", "gene2", "gene3"))
#'
#' # Reuse the stored ranks layer
#' seurat_object <- sparoscore(
#'     seurat_object, c("gene1", "gene2", "gene3"),
#'     data_has_ranks = TRUE, layer = "ranks", prefix = "reused_"
#' )
#'
#' # SingleCellExperiment
#' sce <- SingleCellExperiment::SingleCellExperiment(
#'     assays = list(counts = counts)
#' )
#' sce <- sparoscore(sce, c("gene1", "gene2", "gene3"))
#'
#' # Reuse the stored ranks assay
#' sce <- sparoscore(
#'     sce, c("gene1", "gene2", "gene3"),
#'     data_has_ranks = TRUE, assay = "ranks", prefix = "reused_"
#' )
#' }
#'
#' @name sparoscore
#'
#'
#' @export
#'
#'
setGeneric("sparoscore",
           function(data,
                    signatures,
                    down_signatures = NULL,
                    data_has_ranks = FALSE,
                    assay = NULL,
                    layer = NULL,
                    collapse_ranks = 4,
                    prefix = "",
                    theta_bounds = c(-500, 500))
               standardGeneric("sparoscore"))


# set the method for sparoscore() where data is a matrix
#' Compute SPAROscores for matrix objects
#' @rdname sparoscore
#' @noRd
#' @export
setMethod("sparoscore",
          signature(data = "matrix"),
          function(data,
                   signatures,
                   down_signatures = NULL,
                   data_has_ranks = FALSE,
                   assay = NULL,
                   layer = NULL,
                   collapse_ranks = 4,
                   prefix = "",
                   theta_bounds = c(-500, 500)){

              #call the helper function
              sparoscores <- augment_sparoscores_matrix(
                  matrix_object = data,
                  signatures = signatures,
                  down_signatures = down_signatures,
                  data_has_ranks = data_has_ranks,
                  collapse_ranks = collapse_ranks,
                  prefix = prefix,
                  theta_bounds = theta_bounds)

              return(sparoscores)
          }
)


# set the method for sparoscore() where data is a sparseMatrix
#' Compute SPAROscores for sparseMatrix objects
#' @rdname sparoscore
#' @noRd
#' @export
setMethod("sparoscore",
          signature(data = "sparseMatrix"),
          function(data,
                   signatures,
                   down_signatures = NULL,
                   data_has_ranks = FALSE,
                   assay = NULL,
                   layer = NULL,
                   collapse_ranks = 4,
                   prefix = "",
                   theta_bounds = c(-500, 500)){

              #call the helper function
              sparoscores <- augment_sparoscores_matrix(
                  matrix_object = data,
                  signatures = signatures,
                  down_signatures = down_signatures,
                  data_has_ranks = data_has_ranks,
                  collapse_ranks = collapse_ranks,
                  prefix = prefix,
                  theta_bounds = theta_bounds)

              return(sparoscores)
          }
)


#' @rdname sparoscore
#' @noRd
#' @export
setMethod("sparoscore",
          signature(data = "DelayedMatrix"),
          function(data,
                   signatures,
                   down_signatures = NULL,
                   data_has_ranks = FALSE,
                   assay = NULL,
                   layer = NULL,
                   collapse_ranks = 4,
                   prefix = "",
                   theta_bounds = c(-500, 500)){

              #call the helper function
              sparoscores <- augment_sparoscores_matrix(
                  matrix_object = data,
                  signatures = signatures,
                  down_signatures = down_signatures,
                  data_has_ranks = data_has_ranks,
                  collapse_ranks = collapse_ranks,
                  prefix = prefix,
                  theta_bounds = theta_bounds)

              return(sparoscores)
          }
)


#' @rdname sparoscore
#' @noRd
#' @export
setMethod("sparoscore",
          signature(data = "data.frame"),
          function(data,
                   signatures,
                   down_signatures = NULL,
                   data_has_ranks = FALSE,
                   assay = NULL,
                   layer = NULL,
                   collapse_ranks = 4,
                   prefix = "",
                   theta_bounds = c(-500, 500)){

              #call the helper function
              sparoscores <- augment_sparoscores_matrix(
                  matrix_object = data,
                  signatures = signatures,
                  down_signatures = down_signatures,
                  data_has_ranks = data_has_ranks,
                  collapse_ranks = collapse_ranks,
                  prefix = prefix,
                  theta_bounds = theta_bounds)

              return(sparoscores)
          }
)


#' @rdname sparoscore
#' @noRd
#' @export
setMethod("sparoscore",
          signature(data = "Seurat"),
          function(data,
                   signatures,
                   down_signatures = NULL,
                   data_has_ranks = FALSE,
                   assay = "RNA",
                   layer = "counts",
                   collapse_ranks = 4,
                   prefix = "",
                   theta_bounds = c(-500, 500)){

              #call the helper function
              sparoscores <- augment_sparoscores_seurat(
                  seurat_object = data,
                  signatures = signatures,
                  down_signatures = down_signatures,
                  data_has_ranks = data_has_ranks,
                  assay = assay,
                  layer = layer,
                  collapse_ranks = collapse_ranks,
                  prefix = prefix,
                  theta_bounds = theta_bounds)

              return(sparoscores)
          }
)


# Covers SingleCellExperiment, SpatialExperiment and
# RangedSummarizedExperiment, which all extend SummarizedExperiment
#' @rdname sparoscore
#' @noRd
#' @export
setMethod("sparoscore",
          signature(data = "SummarizedExperiment"),
          function(data,
                   signatures,
                   down_signatures = NULL,
                   data_has_ranks = FALSE,
                   assay = "counts",
                   layer = NULL,
                   collapse_ranks = 4,
                   prefix = "",
                   theta_bounds = c(-500, 500)){

              #call the helper function
              sparoscores <- augment_sparoscores_sce(
                  sce_object = data,
                  signatures = signatures,
                  down_signatures = down_signatures,
                  data_has_ranks = data_has_ranks,
                  assay = assay,
                  collapse_ranks = collapse_ranks,
                  prefix = prefix,
                  theta_bounds = theta_bounds)

              return(sparoscores)
          }
)
