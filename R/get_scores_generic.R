#' Compute SPAROscores from pre-computed gene ranks
#'
#' Computes SPAROscores for one or more gene signatures from the rank matrix
#' returned by [get_ranks()]. For each sample, cell, or spatial location, a
#' discrete exponential model of rank is fitted to the signature genes.
#'
#'
#' The model gives rank \eqn{r} probability
#' proportional to \eqn{e^{\theta r / G}}, where \eqn{G} is the number of
#' genes and \eqn{\theta} is a skew parameter. Each signature gene's
#' likelihood is the total model probability of its tie block, so tied genes
#' (including the lowest ranks merged by `collapse_ranks`) are not treated as
#' distinct ranks. The maximum likelihood estimate of \eqn{\theta} is found
#' by root finding on the derivative of the log-likelihood, and the score is
#' the normalized expected rank under the fitted model.
#'
#' @details
#' Scores lie between about 0 and 1. A score above 0.5 means the signature
#' genes are concentrated among the highest-expressed genes in that column,
#' below 0.5 among the lowest, and 0.5 means no skew. 0.5 is also returned
#' when the skew cannot be estimated.
#'
#' Before scores are computed, the `collapse_ranks` lowest distinct rank
#' values in each column are merged into that column's minimum rank. This
#' applies a common censoring to low-expressed genes.
#'
#' Signature genes absent from `rownames(ranks)` trigger a warning and are
#' dropped. An error is raised if a signature has no genes in `ranks`.
#'
#' If `down_signatures` is supplied, each signature's down score is subtracted
#' from its up score, giving values between -1 and 1 (0 means equal skew).
#'
#' For lists and `GeneSetCollection`s, `down_signatures` must contain one
#' signature for each signature in `signatures`, with matching names; they
#' are paired by name, not position, even when there is only one. A single
#' character vector or `GeneSet` is paired with its down signature
#' regardless of name.
#'
#' `get_scores()` is an S4 generic on `signatures`. Character vectors are
#' scored as one signature named `"SPAROscore"`.
#'
#' @param ranks A numeric matrix of gene ranks returned by [get_ranks()].
#'   Rows are genes (unique row names) and columns are samples, cells, or
#'   spatial locations.
#'
#'
#' @param signatures Gene signature(s) to score. One of:
#'   * a character vector (one signature),
#'   * a named list of character vectors,
#'   * a `GSEABase::GeneSet`,
#'   * a `GSEABase::GeneSetCollection`.
#'
#'   Gene IDs must use the same naming as `rownames(ranks)`.
#'
#'
#' @param down_signatures Optional signature(s) whose scores are subtracted
#'   from those of `signatures`. Must be the same type as `signatures`.
#'   Defaults to `NULL`.
#'
#'
#' @param prefix A string prepended to the output column names. Defaults to
#'   `""`.
#'
#'
#' @param collapse_ranks A positive integer giving the number of lowest distinct
#'   rank values, per column, to merge into the minimum rank. Defaults to 4.
#'
#'
#' @param theta_bounds A numeric vector of length 2 giving the search range
#'   for `theta`, the skew parameter.
#'   Defaults to `c(-500, 500)`. Magnitudes much beyond 700 risk overflow.
#'
#'
#' @returns A numeric matrix with one row per column of `ranks` (named by
#'   `colnames(ranks)`) and one column per signature. Columns are named
#'   `"SPAROscore"` for a character vector, the set name for a `GeneSet`,
#'   and the signature names otherwise, each preceded by `prefix`. With
#'   `down_signatures`, columns keep the names of the up signatures.
#'
#' @seealso [get_ranks()]
#'
#'
#' @examples
#' set.seed(1)
#' counts <- matrix(
#'     sample(0:10, 500, replace = TRUE),
#'     nrow = 50,
#'     dimnames = list(paste0("gene", 1:50), paste0("cell", 1:10))
#' )
#'
#' # compute ranks for the gene expression values
#' ranks <- get_ranks(counts)
#'
#' # Compute scores for a single gene signature
#' get_scores(ranks, c("gene1", "gene3"))
#'
#' # Compute scores for multiple signatures
#' get_scores(ranks, list(sigA = c("gene1", "gene3"),
#'                        sigB = c("gene2", "gene4", "gene6")))
#'
#'
#' @name get_scores
#'
#'
#' @export
#'
#'
# set the generic for get_scores() methods
setGeneric("get_scores",
           function(ranks,
                    signatures,
                    down_signatures = NULL,
                    prefix = "",
                    collapse_ranks = 4,
                    theta_bounds = c(-500, 500))
               standardGeneric("get_scores"))




# set the method for get_scores() where signatures is a character vector
#' Compute scores where signatures is a character vector
#' @rdname get_scores
#' @noRd
#' @export
setMethod("get_scores",
          signature(signatures = "character"),
          function(ranks,
                   signatures,
                   down_signatures = NULL,
                   prefix = "",
                   collapse_ranks = 4,
                   theta_bounds = c(-500, 500)){

              # call the helper function
              sparoscores <- compute_sparoscores(ranks = ranks,
                                            signature = signatures,
                                            collapse_ranks = collapse_ranks,
                                            theta_bounds = theta_bounds)

              # convert the scores to a matrix and add dimanems
              sparoscores <- matrix(sparoscores, ncol = 1,
                               dimnames = list(colnames(ranks), "SPAROscore"))

              # if down signatures are provides, work with them
              if (!is.null(down_signatures)) {
                  if (!is.character(down_signatures)) {
                      stop("SPAROscore says: down_signatures must
                           be a character vector when signatures is a
                           character vector.",
                           call. = FALSE)
                  }

                  # compute the enrichment for down signatures
                  down_scores <- compute_sparoscores(
                      ranks = ranks,
                      signature = down_signatures,
                      collapse_ranks = collapse_ranks,
                      theta_bounds = theta_bounds)

                  # final score is up_score - down_score
                  sparoscores <- sparoscores - down_scores
              }

              # add prefix to the names if user provides
              colnames(sparoscores) <- paste0(prefix, "SPAROscore")

              return(sparoscores)
          })


#' @rdname get_scores
#' @noRd
#' @export
setMethod("get_scores",
          signature(signatures = "list"),
          function(ranks,
                   signatures,
                   down_signatures = NULL,
                   prefix = "",
                   collapse_ranks = 4,
                   theta_bounds = c(-500, 500)){

              # Validate the up signatures
              if (length(signatures) == 0 || is.null(names(signatures)) ||
                  any(is.na(names(signatures)) | names(signatures) == "")) {
                  stop("SPAROscore says: signatures must be a non-empty,
                       fully named ",
                       "list.", call. = FALSE)
              }
              if (anyDuplicated(names(signatures))) {
                  stop("SPAROscore says: names of signatures must be unique.",
                       call. = FALSE)
              }
              if (!all(vapply(signatures, is.character, logical(1)))) {
                  stop("SPAROscore says: each signature must be a
                       character vector of gene IDs.", call. = FALSE)
              }

              # get scores for all the up signatures with helper function
              sparoscores <- vapply(
                  X = signatures,
                  FUN = function(geneset) {
                      compute_sparoscores(ranks = ranks,
                                          signature = geneset,
                                          collapse_ranks = collapse_ranks,
                                          theta_bounds = theta_bounds)
                  },
                  FUN.VALUE = numeric(ncol(ranks))
              )

              # Convert the scores into a matrix with explicit naming
              sparoscores <- matrix(sparoscores,
                               nrow = ncol(ranks),
                               ncol = length(signatures),
                               dimnames = list(colnames(ranks),
                                               names(signatures)))

              if (!is.null(down_signatures)) {
                  if (!is.list(down_signatures) ||
                      length(down_signatures) == 0 ||
                      is.null(names(down_signatures)) ||
                      any(is.na(names(down_signatures)) |
                          names(down_signatures) == "")){
                      stop("SPAROscore says: down_signatures must be a
                           non-empty, fully named list.", call. = FALSE)
                  }
                  if (anyDuplicated(names(down_signatures))){
                      stop("SPAROscore says: names of down_signatures
                           must be unique.", call. = FALSE)
                  }
                  if (!all(vapply(down_signatures, is.character, logical(1)))){
                      stop("SPAROscore says: each signature in down_signatures
                           must be a character vector of gene IDs.",
                           call. = FALSE)
                  }

                  # One-to-one pairing by name; gene counts may differ freely
                  if (length(signatures) != length(down_signatures) ||
                      !setequal(names(signatures), names(down_signatures))) {
                      stop("SPAROscore says: down_signatures must contain
                           one signature for each up signature,
                           with matching names.", call. = FALSE)
                  }

                  # get the matched down signatures
                  down_signatures <- down_signatures[names(signatures)]

                  # compute enrichment for down signatures with helper function
                  down_scores <- vapply(
                      X = down_signatures,
                      FUN = function(geneset) {
                          compute_sparoscores(ranks = ranks,
                                              signature = geneset,
                                              collapse_ranks = collapse_ranks,
                                              theta_bounds = theta_bounds)
                      },
                      FUN.VALUE = numeric(ncol(ranks))
                  )

                  # make the down scores a matrix with explicit naming scheme
                  down_scores <- matrix(down_scores, nrow = ncol(ranks),
                                        ncol = length(down_signatures))

                  # final score is up_score - down_score in each signature pair
                  sparoscores <- sparoscores - down_scores
              }

              colnames(sparoscores) <- paste0(prefix, names(signatures))

              return(sparoscores)
          })


# set the method for get_scores() where signatures is a GeneSet S4 class
#' Compute scores where signatures is a GeneSet S4 class
#' @rdname get_scores
#' @noRd
#' @export
setMethod("get_scores",
          signature(signatures = "GeneSet"),
          function(ranks,
                   signatures,
                   down_signatures = NULL,
                   prefix = "",
                   collapse_ranks = 4,
                   theta_bounds = c(-500, 500)){

              sparoscores <- compute_sparoscores(
                  ranks = ranks,
                  signature = GSEABase::geneIds(signatures),
                  collapse_ranks = collapse_ranks,
                  theta_bounds = theta_bounds)

              sparoscores <- matrix(sparoscores, ncol = 1,
                               dimnames = list(colnames(ranks), NULL))

              if (!is.null(down_signatures)) {
                  if (!methods::is(down_signatures, "GeneSet")) {
                      stop("SPAROscore says: down_signatures must be a GeneSet
                           when signatures is a GeneSet.", call. = FALSE)
                  }

                  down_scores <- compute_sparoscores(
                      ranks = ranks,
                      signature = GSEABase::geneIds(down_signatures),
                      collapse_ranks = collapse_ranks,
                      theta_bounds = theta_bounds
                  )

                  sparoscores <- sparoscores - down_scores
              }

              colnames(sparoscores) <- paste0(prefix,
                                              GSEABase::setName(signatures))
              return(sparoscores)
          })


# set the method for get_scores() where signatures is a GeneSetCollection
#' Compute scores where signatures is a GeneSetCollection S4 class
#' @rdname get_scores
#' @noRd
#' @export
setMethod("get_scores",
          signature(signatures = "GeneSetCollection"),
          function(ranks,
                   signatures,
                   down_signatures = NULL,
                   prefix = "",
                   collapse_ranks = 4,
                   theta_bounds = c(-500, 500)){

              # get the up signatures
              up <- GSEABase::geneIds(signatures)

              if (length(up) == 0 ||
                  is.null(names(up)) ||
                  any(is.na(names(up)) | names(up) == "")) {
                  stop("SPAROscore says: every gene set in signatures
                       must be named.", call. = FALSE)
              }

              if (anyDuplicated(names(up))) {
                  stop("SPAROscore says: gene set names in
                       signatures must be unique.", call. = FALSE)
              }

              sparoscores <- vapply(
                  X = up,
                  FUN = function(genes) {
                      compute_sparoscores(ranks = ranks,
                                          signature = genes,
                                          collapse_ranks = collapse_ranks,
                                          theta_bounds = theta_bounds)
                  },
                  FUN.VALUE = numeric(ncol(ranks))
              )

              sparoscores <- matrix(sparoscores,
                               nrow = ncol(ranks),
                               ncol = length(up),
                               dimnames = list(colnames(ranks), names(up)))

              if (!is.null(down_signatures)) {
                  if (!methods::is(down_signatures, "GeneSetCollection")) {
                      stop("SPAROscore says: down_signatures must be a
                           GeneSetCollection when signatures is
                           a GeneSetCollection.", call. = FALSE)
                  }

                  # get the don signatures
                  down <- GSEABase::geneIds(down_signatures)

                  # Make sure up and down signature are paired properly
                  if (length(up) != length(down) ||
                      !setequal(names(up), names(down))) {
                      stop("SPAROscore says: down_signatures must contain
                           one gene set for each gene set in signatures,
                           with matching names.", call. = FALSE)
                  }

                  # get the paired sown signatures
                  down <- down[names(up)]

                  down_scores <- vapply(
                      X = down,
                      FUN = function(genes) {
                          compute_sparoscores(ranks = ranks,
                                              signature = genes,
                                              collapse_ranks = collapse_ranks,
                                              theta_bounds = theta_bounds)
                      },
                      FUN.VALUE = numeric(ncol(ranks))
                  )

                  down_scores <- matrix(down_scores,
                                        nrow = ncol(ranks),
                                        ncol = length(down))

                  sparoscores <- sparoscores - down_scores
              }

              colnames(sparoscores) <- paste0(prefix, names(up))

              return(sparoscores)
          })
