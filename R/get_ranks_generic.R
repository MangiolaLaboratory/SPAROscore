#' Compute gene ranks for SPAROscore
#'
#' Computes column-wise gene ranks from expression counts for each sample,
#' cell, or spatial location, and merges the lowest-ranked genes in each
#' column into a single tied rank. The result can be passed to
#' [get_scores()].
#'
#'
#' @details
#' Ranks are computed with [MatrixGenerics::colRanks()] in ascending order, so
#' the least-expressed gene in a column receives rank 1 and the
#' most-expressed gene receives the highest rank. Tied values receive the
#' minimum rank (`ties.method = "min"`), so all zero-count genes in a column
#' share rank 1.
#'
#' The `collapse_ranks` lowest distinct rank values in each column are then merged
#' into that column's minimum rank, applying a
#' common censoring to low-expressed genes.
#'
#' `get_ranks()` is an S4 generic with methods for base matrices, sparse
#' matrices, delayed matrices, and data frames. Input must have gene IDs as
#' row names and sample or cell IDs as column names. Data frames must contain
#' only numeric columns.
#'
#'
#' @param counts A matrix-like object of expression counts with genes in rows
#'   and samples, cells, or spatial locations in columns. Supported classes
#'   are `matrix`, `Matrix::sparseMatrix`, `DelayedArray::DelayedMatrix`, and
#'   `data.frame`.
#'
#'
#' @param collapse_ranks A positive integer giving the number of lowest distinct
#'   rank values, per column, to merge into the minimum rank. Defaults to 4.
#'
#'
#' @returns An integer matrix of gene ranks with the same dimensions and
#'   dimnames as `counts`.
#'
#'
#' @seealso [get_scores()]
#'
#' @examples
#' set.seed(1)
#' counts <- matrix(
#'     sample(0:10, 500, replace = TRUE),
#'     nrow = 50,
#'     dimnames = list(paste0("gene", 1:50), paste0("cell", 1:10))
#' )
#'
#' ranks <- get_ranks(counts)
#'
#' # Merge only the two lowest distinct ranks in each cell
#' ranks_merged <- get_ranks(counts, collapse_ranks = 2)
#'
#' @name get_ranks
#' @export

# set the generic for get_ranks() methods
setGeneric("get_ranks",
           function(counts, collapse_ranks = 4)
               standardGeneric("get_ranks"))


# set the method for get_ranks() where counts is a matrix
#' Calculate gene ranking from expression data in a matrix
#' @rdname get_ranks
#' @export
setMethod("get_ranks",
          signature('matrix','ANY'),
          function(counts, collapse_ranks = 4){
              #call the helper function
              ranks <- get_ranks_from_counts(counts,
                                             collapse_ranks = collapse_ranks)
              return(ranks)
          }
)


# set the method for get_ranks() where counts is a sparseMatrix
#' Calculate gene ranking from expression data in a sparseMatrix
#' @rdname get_ranks
#' @export
setMethod("get_ranks",
          signature('sparseMatrix','ANY'),
          function(counts, collapse_ranks = 4){
              #call the helper function
              ranks <- get_ranks_from_counts(counts,
                                             collapse_ranks = collapse_ranks)
              return(ranks)
          }
)


# set the method for get_ranks() where counts is a DelayedMatrix
#' Calculate gene ranking from expression data in a DelayedMatrix
#' @rdname get_ranks
#' @export
setMethod("get_ranks",
          signature('DelayedMatrix','ANY'),
          function(counts, collapse_ranks = 4){
              #call the helper function
              ranks <- get_ranks_from_counts(counts,
                                             collapse_ranks = collapse_ranks)
              return(ranks)
          }
)


# set the method for get_ranks() where counts is a data.frame
#' Calculate gene ranking from expression data in a data.frame
#' @rdname get_ranks
#' @export
setMethod("get_ranks",
          signature('data.frame','ANY'),
          function(counts, collapse_ranks = 4){
              # check if all columns are numeric in the df
              if (!all(vapply(counts, is.numeric, logical(1)))) {
                  stop("SPAROscore says: all columns of counts must be numeric",
                       call. = FALSE)
              }

              #call the helper function
              ranks <- get_ranks_from_counts(as.matrix(counts),
                                             collapse_ranks = collapse_ranks)
              return(ranks)
          }
)
