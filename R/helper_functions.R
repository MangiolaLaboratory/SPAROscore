#' Validate a gene signature against available genes
#'
#' Checks whether the genes in a user-supplied signature are present in a
#' reference set of genes with available pre-computed ranks. The function
#' returns the subset of signature genes that can be used for scoring and the
#' subset that are missing.
#'
#' A warning is issued if one or more signature genes are not found in
#' `all_genes`. An error is raised if none of the supplied signature genes are
#' present.
#'
#' @noRd
#'
#'
#' @param signature Character vector containing the genes that define the
#'   signature to be scored.
#'
#'
#' @param all_genes Character vector of genes for which pre-computed ranks are
#'   available.
#'
#'
#' @return A named list with two elements:
#' \describe{
#'   \item{valid_genes}{Character vector of signature genes found in
#'   `all_genes` and therefore available for scoring.}
#'   \item{missing_genes}{Character vector of signature genes not found in
#'   `all_genes`.}
#' }
#'
#'
#' @details
#' The order of genes in `valid_genes` matches their order in the input
#' `signature`. Missing genes are reported in a warning message. If no
#' signature genes are found in `all_genes`, the function stops with an error.
#'
#'
#' Example of how to use the function
#' validate_signature(
#'   signature = c("CCR7", "CD62L"),
#'   all_genes = c("CCR7", "CD27", "CD28")
#' )
#'
#' validate_signature(
#'   signature = gene_signature,
#'   all_genes = rownames(ranks)
#' )
#'

validate_signature <- function(signature, all_genes){

    valid_signature <- signature[signature %in% all_genes]

    invalid_genes <- signature[!(signature %in% all_genes)]

    if(length(invalid_genes) > 0){
        warning(paste0("SPAROscore says: The following ", length(invalid_genes),
                       " signature genes are missing in the input dataset: ",
                       paste0(invalid_genes, collapse = ", ")), call. = FALSE)
    }

    if(length(valid_signature) == 0){
        stop("SPAROscore says:
             No signature genes are present in the input dataset")
    }

    return(valid_signature)
}




#' Merge the lowest-ranked genes into a single shared rank
#'
#' For each column of a rank matrix, assigns the same rank (the column
#' minimum) to all genes whose rank is among the `collapse_ranks` smallest
#' distinct rank values. This collapses the least-expressed genes in each
#' sample, cell, or spatial location into one tied group.
#'
#' `get_ranks()` uses this function to apply a combined censoring to
#' low-expressed genes, so that small differences among them, which are
#' mostly noise, do not influence the score.
#'
#'
#' @noRd
#'
#'
#' @details
#' The selection is based on distinct rank values, not on a count of genes.
#' If several genes are tied at one of the lowest ranks, all of them are
#' merged, so more than `collapse_ranks` genes may be affected in a column.
#' `NA` (if any) are ignored when determining the minimum, and are left
#' unchanged.
#'
#'
#' @param ranks A numeric matrix of gene ranks, as produced by
#'   [get_ranks()]. Rows correspond to genes and columns correspond to
#'   samples, cells, or spatial locations.
#'
#'
#' @param collapse_ranks A positive integer giving the number of lowest distinct
#'   rank values, per column, to merge into the minimum rank. Defaults to 4.
#'
#'
#' @returns A matrix with the same dimensions and dimnames as `ranks`, in
#'   which the `collapse_ranks` lowest distinct rank values in each column have
#'   been replaced by that column's minimum rank.
#'
#'
#' @seealso [get_ranks()]
#'
#'
#' @examples
#' ranks <- cbind(
#'   cell1 = c(1, 2, 3, 4, 5, 6),
#'   cell2 = c(3, 1, 2, 6, 5, 4)
#' )
#'
#' # Merge the three lowest ranks in each column into rank 1
#' merge_minimum_n(ranks, collapse_ranks = 3)
merge_minimum_n <- function(ranks, collapse_ranks = 4) {

    # Loop through each column of the ranks matrix
    for (j in seq_len(ncol(ranks))) {

        # Get the unique values in column j and sort them in ascending order
        vals <- sort(unique(ranks[, j]))

        # Select the collapse_ranks smallest unique values,
        # or fewer if the column has less than collapse_ranks unique values
        lowest <- vals[seq_len(min(collapse_ranks, length(vals)))]

        # Find every row in column j whose value is one
        # of the collapse_ranks smallest unique values, and replace
        # those values with the minimum value of that column
        ranks[ranks[, j] %in% lowest, j] <- min(ranks[, j], na.rm = TRUE)
    }

    # Return the modified matrix
    return(ranks)
}


#' Compute gene ranks from an expression count matrix
#'
#'
#' Ranks genes within each column (sample, cell, or spatial location) of a
#' count matrix, then merges the lowest-ranked genes in each column into a
#' single tied rank. Ranking uses [MatrixGenerics::colRanks()], so base,
#' sparse, and delayed matrices are all supported.
#'
#'
#' @details
#' Counts are ranked in ascending order within each column, so the
#' least-expressed gene receives rank 1 and the most-expressed gene receives
#' the highest rank. Ties are assigned the minimum rank (`ties.method =
#' "min"`). In particular, all genes with zero counts in a column share rank
#' 1.
#'
#' After ranking, [merge_minimum_n()] collapses the `collapse_ranks` lowest
#' distinct rank values in each column into that column's minimum rank.
#' This applies a common censoring to low-expressed genes, whose relative
#' order is largely noise.
#'
#' A message reports whether the input is a base matrix, sparse matrix, or
#' delayed matrix.
#'
#'
#' @param counts A matrix-like object of expression counts with genes in rows
#'   and samples, cells, or spatial locations in columns. Must have both row
#'   names (gene IDs) and column names. Supported classes are base matrices,
#'   sparse matrices (`Matrix::sparseMatrix`), and delayed matrices
#'   (`DelayedArray::DelayedMatrix`).
#'
#'
#' @returns An integer matrix of column-wise gene ranks with the same
#'   dimensions and dimnames as `counts`. Lower ranks correspond to lower
#'   expression.
#'
#'
#' @seealso [merge_minimum_n()]
#'
#'
#' @examples
#' counts <- matrix(
#'     c(0, 5, 10, 2, 8, 0,
#'       1, 0, 7, 3, 9, 4),
#'     nrow = 6,
#'     dimnames = list(paste0("gene", 1:6), c("cell1", "cell2"))
#' )
#'
#' # Rank genes, merging the two lowest distinct ranks in each cell
#' get_ranks_from_counts(counts)
#'
#' @noRd
#'
#'
get_ranks_from_counts <- function(counts){
    # Ensure rownames exist
    if(is.null(rownames(counts))){
        stop("SPAROscore says: Counts data do not have rownames.
             Please add gene ids/names as rownames")
    }

    if(anyDuplicated(rownames(counts))){
        stop("SPAROscore says: Duplicate genes present in the data.
             Kindly remove duplicate genes")
    }

    # Ensure colnames exist
    if(is.null(colnames(counts))){
        stop("SPAROscore says: counts data do not have colnames.")
    }


    # get original rownames and column names fo count_data
    count_data_rnames <- rownames(counts)
    count_data_cnames <- colnames(counts)



    # print message to user as to what object is being used
    if(inherits(counts, "DelayedMatrix")){
        message("SPAROscore says: Ranking a DelayedMatrix object")
    }
    else if(inherits(counts, "sparseMatrix")){
        message("SPAROscore says: Ranking a sparseMatrix object")
    }
    else if(is.matrix(counts)){
        message("SPAROscore says: Ranking a matrix object")
    }


    # Rank each column of gene expressions along with the expression caps
    ranks <- MatrixGenerics::colRanks(counts,
                                      ties.method = "min",
                                      preserveShape = TRUE,
                                      useNames =  FALSE)

    # # merge the n minimum values for each column of the ranks matrix
    # ranks <- merge_minimum_n(ranks = ranks, collapse_ranks = collapse_ranks)

    # port column names and rownames from count_data to full_rank_data
    rownames(ranks) <- count_data_rnames
    colnames(ranks) <- count_data_cnames

    return(ranks)
}





#' Get the tie-block rank range for signature genes
#'
#' For each signature gene present in a ranked gene vector, returns the
#' lowest and highest rank of the tie block that the gene belongs to. A tie
#' block is the set of genes sharing the same rank value.
#'
#'
#' @details
#' `rank_vector` is assumed to contain ranks computed with
#' `ties.method = "min"` (as in [get_ranks_from_counts()]), so each tie block
#' starts at its shared rank value and ends one position before the next
#' distinct rank. It is expected that the lowest few ranks are collapsed with
#' [merge_minimum_n()] before passed to this function. The last block ends at
#' `length(rank_vector)`. Because [merge_minimum_n()] also assigns the minimum
#' rank to the merged genes, its output can be used directly.
#'
#' Signature genes absent from `names(rank_vector)` are dropped, and
#' duplicate signature genes are counted once.
#'
#'
#' @param rank_vector A named numeric vector of gene ranks for one sample,
#'   cell, or spatial location. Names must be gene IDs, must be unique, and
#'   no ranks may be `NA`. Expected to be passed through [merge_minimum_n()]
#'
#'
#' @param signature A character vector of signature gene IDs.
#'
#'
#' @returns A data frame with one row per signature gene found in
#'   `rank_vector`, in the order they appear in `signature`. Row names are
#'   gene IDs. Columns are `min_rank`, the gene's rank (start of its tie
#'   block), and `max_rank`, the last rank position covered by the block. If
#'   no signature genes are found, a zero-row data frame with the same
#'   columns is returned.
#'
#'
#' @examples
#' ranks <- c(g1 = 1, g2 = 1, g3 = 3, g4 = 4, g5 = 4, g6 = 6)
#' get_gene_rank_tie_blocks(ranks, c("g2", "g4", "g6", "missing_gene"))
#' #    min_rank max_rank
#' # g2        1        2
#' # g4        4        5
#' # g6        6        6
#'
#'
#' @noRd
get_gene_rank_tie_blocks <- function(rank_vector, signature) {

    if (is.null(names(rank_vector))) {
        stop("SPAROscore says: Ranks must be named by genes.", call. = FALSE)
    }
    if (anyNA(rank_vector)) {
        stop("SPAROscore says: Ranks must not contain NA values.",
             call. = FALSE)
    }

    # Remove duplicate signature genes and keep those present in the ranks
    signature <- unique(signature)
    gene_set <- intersect(signature, names(rank_vector))

    # Return an empty result if no signature genes are found
    if (length(gene_set) == 0) {
        return(data.frame(
            min_rank = numeric(0),
            max_rank = numeric(0),
            row.names = character(0)
        ))
    }

    # Extract minimum ranks
    gene_min_ranks <- rank_vector[gene_set]

    # Find unique ranks and their next highest values
    sorted_ranks <- sort(unique(rank_vector))

    # Find the position of each gene's minimum rank
    rank_indices <- match(gene_min_ranks, sorted_ranks)

    # Identify the next highest rank
    next_gene_ranks <- sorted_ranks[rank_indices + 1]

    # Handle genes in the final tie block
    next_gene_ranks[is.na(next_gene_ranks)] <- length(rank_vector) + 1

    # Calculate maximum ranks
    gene_max_ranks <- next_gene_ranks - 1

    data.frame(
        min_rank = unname(gene_min_ranks),
        max_rank = unname(gene_max_ranks),
        row.names = gene_set
    )
}



#' Sum the discrete exponential over a block of ranks
#'
#'
#' Computes the sum of the discrete exponential model terms
#' \eqn{e^{\theta r / G}} for all integer ranks \eqn{r} from `min_rank` to
#' `max_rank`, inclusive. It uses the closed form of the geometric series
#' instead of summing term by term:
#' \deqn{\sum_{r=a}^{b} e^{kr} = e^{ak} \frac{e^{(b-a+1)k} - 1}{e^{k} - 1},
#' \quad k = \theta / G}
#' For `theta = 0` every term equals 1 and the sum is the block length.
#'
#'
#' @details
#' For large `abs(theta)` the result may overflow to `Inf`
#' or underflow to 0. So SPAROscore by default checks for `abs(theta)` < 500
#'
#'
#' @param min_rank Integer (or vector of integers) giving the first rank in
#'   the block.
#'
#'
#' @param max_rank Integer (or vector of integers) giving the last rank in
#'   the block. Must be at least `min_rank - 1`; equal to `min_rank - 1`
#'   gives an empty block with sum 0.
#'
#'
#' @param n_genes A single positive integer, the total number of genes.
#'
#'
#' @param theta A single number, the skew parameter of the model.
#'
#'
#'
#' @returns A numeric vector the same length as `min_rank` and `max_rank`
#'   containing the block sums.
#'
#'
#'
#' @examples
#' # Closed form matches the direct sum
#' sum_discrete_exponential(3, 7, n_genes = 100, theta = 2)
#' sum(exp(2 * (3:7) / 100))
#'
#' @noRd
#'
#'
sum_discrete_exponential <- function(min_rank, max_rank, n_genes, theta){

    if (length(theta) != 1 || length(n_genes) != 1) {
        stop("SPAROscore says: theta and n_genes must be single values.",
             call. = FALSE)
    }
    if (any(max_rank < min_rank - 1)) {
        stop("SPAROscore says: max_rank must not be less than min_rank - 1.",
             call. = FALSE)
    }

    # get parameters to feed in the closed form solution
    block_length <- max_rank - min_rank + 1
    rate <- theta / n_genes

    if (theta == 0) {
        # With no skew every rank contributes exp(0) = 1
        block_sum <- block_length
    }
    else{
        # Geometric series sum; expm1() keeps precision when rate is small
        block_sum <- exp(min_rank*rate)*expm1(block_length*rate)/expm1(rate)
    }

    return(block_sum)
}




#' Sum rank-weighted discrete exponential terms over a block of ranks
#'
#' Computes the sum of \eqn{r e^{\theta r / G}} for all integer ranks
#' \eqn{r} from `min_rank` to `max_rank`, inclusive, using the closed form
#' of the arithmetico-geometric series. With \eqn{k = \theta / G} and
#' \eqn{a}, \eqn{b} the first and last rank:
#' \deqn{\sum_{r=a}^{b} r e^{kr} = e^{ak}
#' \frac{b e^{(b-a+2)k} - (b+1) e^{(b-a+1)k} - (a-1) e^{k} + a}
#' {(e^{k} - 1)^2}}
#' For `theta = 0` this reduces to the arithmetic series
#' \eqn{(b - a + 1)(a + b) / 2}.
#'
#'
#' @param min_rank Integer (or vector of integers), the first rank in the
#'   block.
#'
#'
#' @param max_rank Integer (or vector of integers), the last rank in the
#'   block. Must be at least `min_rank - 1`; equal to `min_rank - 1` gives
#'   an empty block with sum 0.
#'
#'
#' @param n_genes A single positive integer, the total number of genes.
#'
#'
#' @param theta A single number, the skew parameter of the model.
#'
#'
#' @returns A numeric vector the same length as `min_rank` and `max_rank`
#'   containing the rank-weighted block sums.
#'
#'
#' @examples
#' sum_rank_weighted_discrete_exponential(3, 7, n_genes = 100, theta = 2)
#' sum((3:7) * exp(2 * (3:7) / 100))
#'
#' @noRd
#'
#'
sum_rank_weighted_discrete_exponential <- function(min_rank, max_rank,
                                                   n_genes, theta) {

    if (length(theta) != 1 || length(n_genes) != 1) {
        stop("SPAROscore says: theta and n_genes must be single values.",
             call. = FALSE)
    }
    if (any(max_rank < min_rank - 1)) {
        stop("SPAROscore says: max_rank must not be less than min_rank - 1.",
             call. = FALSE)
    }

    # get parameters to feed in the closed form solution
    block_length <- max_rank - min_rank + 1
    rate <- theta / n_genes


    if (theta == 0) {
        # With no skew this is the arithmetic series min_rank + ... + max_rank
        weighted_block_sum <- block_length*(min_rank + max_rank)/2
    }
    else{
        # Factoring out exp(min_rank * rate) term from the closed form solution
        # to keep the remaining exponents small for computation
        block_terms <- max_rank * exp((block_length + 1) * rate) -
            (max_rank + 1) * exp(block_length * rate) -
            (min_rank - 1) * exp(rate) +
            min_rank

        weighted_block_sum <- exp(min_rank*rate)*block_terms/expm1(rate)^2
    }

    return(weighted_block_sum)
}



#' Estimate the sparoscore for one cell
#'
#' Fits a discrete exponential model of rank to the signature genes in one
#' sample, cell, or spatial location. The model gives rank \eqn{r} probability
#' proportional to \eqn{e^{\theta r / G}}, where \eqn{G} is the number of
#' genes and \eqn{\theta} is a skew parameter. Each signature gene's
#' likelihood is the total model probability of its tie block, so tied genes
#' (including those merged by [merge_minimum_n()]) are not treated as having
#' distinct ranks. The maximum likelihood estimate of \eqn{\theta} is found
#' by root finding on the derivative of the log-likelihood, and the score is
#' the normalized expected rank under the fitted model.
#'
#'
#' @details
#' Ranks are assumed to be ascending with `ties.method = "min"`, as produced
#' by [get_ranks_from_counts()]. Rank 1 is the lowest-expressed gene.
#' These ranks are then expected to be collapsed for the lowest ranks.
#'
#' Scores above 0.5 mean the signature genes are concentrated among the
#' highest-expressed genes, and scores below 0.5 mean the opposite.
#'
#' The total number of genes \eqn{G} is `length(rank_vector)`.
#'
#' The score is \eqn{(E[r] - 0.5) / G}, where \eqn{E[r]} is the expected
#' rank at the estimated \eqn{\theta}. It equals 0.5 when \eqn{\theta = 0}
#' (no skew) and lies between about 0 and 1.
#'
#' The derivative of the log-likelihood is searched for a root within
#' `theta_bounds`. If it does not change sign over that interval,
#' \eqn{\theta} is set to the nearest bound, so the score is the one at
#' that bound ("at or beyond the bound"). Only signature genes present in
#' `rank_vector` are used.
#'
#'
#' @param rank_vector A named numeric vector of gene ranks for one cell. See
#'   [get_gene_rank_tie_blocks()] for the requirements.
#'
#'
#' @param signature A character vector of signature gene IDs.
#'
#'
#' @param theta_bounds A numeric vector of length 2 giving the search range
#'   for `theta`. Defaults to `c(-500, 500)`. Magnitudes much beyond 700 risk
#'   overflow.
#'
#'
#' @returns A single number, the normalized expected rank at the fitted
#'   skew (the SPAROscore). 0.5 is returned if no signature genes are
#'   present, or if all signature genes are tied in one block covering every
#'   rank (the skew is then not identifiable).
#'
#'
#' @seealso [get_gene_rank_tie_blocks()], [sum_discrete_exponential()],
#'   [sum_rank_weighted_discrete_exponential()]
#'
#' @examples
#' ranks <- setNames(1:1000, paste0("g", 1:1000))
#'
#' # Signature genes among the highest ranks: score > 0.5
#' compute_sparoscore_per_cell(ranks, paste0("g", 901:950))
#'
#' @noRd
compute_sparoscore_per_cell <- function(rank_vector,
                                        signature,
                                        theta_bounds = c(-500, 500)) {


    if (length(theta_bounds) != 2 || theta_bounds[1] >= theta_bounds[2]) {
        stop("SPAROscore says: theta_bounds must be c(lower, upper) with ",
             "lower < upper.", call. = FALSE)
    }

    # get total number of genes
    n_genes <- length(rank_vector)

    # Tie blocks of the signature genes present in the ranks
    rank_blocks <- get_gene_rank_tie_blocks(rank_vector, signature)
    min_ranks <- rank_blocks$min_rank
    max_ranks <- rank_blocks$max_rank
    n_signature <- nrow(rank_blocks)

    # No signature genes, or all tied in one block spanning every rank:
    # the likelihood is flat, so theta cannot be estimated
    if (n_signature == 0 || all(min_ranks == 1 & max_ranks == n_genes)) {
        return(0.5)
    }

    # Expected rank under the model over all ranks 1..n_genes
    mean_rank_all <- function(theta) {
        sum_rank_weighted_discrete_exponential(
            min_rank = 1, max_rank = n_genes, n_genes = n_genes, theta = theta
        ) / sum_discrete_exponential(
            min_rank = 1, max_rank = n_genes, n_genes = n_genes, theta = theta
        )
    }

    # Derivative of the log-likelihood with respect to theta:
    # (1/n_genes) * [sum of block mean ranks - n_signature * full mean rank]
    loglik_derivative <- function(theta) {

        # get the loglik_derivative term that correspond to each signature gene
        block_mean_ranks <-
            sum_rank_weighted_discrete_exponential(
                min_ranks, max_ranks, n_genes, theta
            ) / sum_discrete_exponential(
                min_ranks, max_ranks, n_genes, theta
            )

        # get the loglik_derivative term that arises from all signature ranks
        observed_term <- sum(block_mean_ranks)

        # compute the term that arises from the normalising factor
        expected_term <- n_signature*mean_rank_all(theta)

        # compute the full log likelihood function
        log_likelihood <- (observed_term - expected_term)/n_genes

        return(log_likelihood)
    }

    # get boundary values for theta and the log_likelihood_derivative
    lower <- theta_bounds[1]
    upper <- theta_bounds[2]
    derivative_lower <- loglik_derivative(lower)
    derivative_upper <- loglik_derivative(upper)

    # if theta boundary provided is narrow, let the user know
    if (!is.finite(derivative_lower) || !is.finite(derivative_upper)) {
        stop("SPAROscore says: likelihood derivative is not finite at the ",
             "theta bounds. Provide narrower theta_bounds.", call. = FALSE)
    }

    # The derivative is expected to be positive at the lower bound and
    # negative at the upper bound. Otherwise there is no interior root and
    # the estimate is censored at the nearest bound.
    if (derivative_lower <= 0) {
        theta_mle <- lower
    } else if (derivative_upper >= 0) {
        theta_mle <- upper
    } else {
        theta_mle <- stats::uniroot(
            f = loglik_derivative,
            interval = c(lower, upper),
            f.lower = derivative_lower,
            f.upper = derivative_upper,
            tol = 1e-6
        )$root
    }

    # Score: expected rank at the MLE, scaled so that theta = 0 gives 0.5
    sparoscore <- (mean_rank_all(theta_mle) - 0.5) / n_genes

    return(sparoscore)
}



#' Compute SPAROscores for a gene signature
#'
#' Computes a SPAROscore for every sample, cell, or spatial location in a
#' rank matrix. For each column, a discrete exponential model of rank is fitted
#' to the signature genes, and the score is the normalized expected rank under
#' the fitted model. See [compute_sparoscore_per_cell()] for details.
#'
#'
#' @details
#' Ranks are assumed to be ascending with `ties.method = "min"`, as produced
#' by [get_ranks_from_counts()]. Scores above 0.5 mean the signature genes are
#' concentrated among the highest-expressed genes in that column, and scores
#' below 0.5 mean the opposite. A score of 0.5 means no skew, and is also
#' returned for a column where the skew cannot be estimated.
#'
#'
#' Signature genes not found in `rownames(ranks)` trigger a warning and are
#' dropped (see [validate_signature()]). An error is raised if none remain.
#'
#'
#' @param ranks A numeric matrix of gene ranks produced by
#'   [get_ranks_from_counts()]. Rows are genes, with unique row names as gene
#'   IDs, and columns are samples, cells, or spatial locations. Must not
#'   contain non-finite values.
#'
#'
#' @param collapse_ranks A positive integer giving the number of lowest distinct
#'   rank values, per column, to merge into the minimum rank. Defaults to 4.
#'   See [merge_minimum_n()].
#'
#'
#' @param signature A character vector of gene IDs defining the signature.
#'   IDs must match the row names of `ranks`.
#'
#'
#' @param theta_bounds A numeric vector of length 2 giving the search range
#'   for the skew parameter. Defaults to `c(-500, 500)`. See
#'   [compute_sparoscore_per_cell()].
#'
#'
#' @returns A numeric vector of SPAROscores, named by `colnames(ranks)`, with
#'   one score per column.
#'
#'
#' @seealso [get_ranks_from_counts()], [compute_sparoscore_per_cell()],
#'   [validate_signature()]
#'
#'
#' @examples
#' set.seed(1)
#' counts <- matrix(
#'     rpois(200 * 3, lambda = 5),
#'     nrow = 200,
#'     dimnames = list(paste0("g", 1:200), paste0("cell", 1:3))
#' )
#' ranks <- get_ranks_from_counts(counts)
#' compute_sparoscores(ranks, signature = c("g1", "g2", "g3"))
#'
#'
#' @noRd
#'
#'
compute_sparoscores <- function(ranks,
                                signature,
                                collapse_ranks = 4,
                                theta_bounds = c(-500, 500)){

    # Validate the rank matrix
    if (!is.matrix(ranks) || !is.numeric(ranks)) {
        stop("SPAROscore says: ranks must be a numeric matrix.",
             call. = FALSE)
    }
    if (is.null(rownames(ranks))) {
        stop("SPAROscore says: ranks must have gene names/IDs as rownames.",
             call. = FALSE)
    }
    if (anyDuplicated(rownames(ranks))) {
        stop("SPAROscore says: rownames of ranks must be unique.",
             call. = FALSE)
    }
    if (!all(is.finite(ranks))) {
        stop("SPAROscore says: ranks must be finite (no NA, NaN or Inf).",
             call. = FALSE)
    }


    # Warn about missing signature genes; error if none are present
    signature_genes <- validate_signature(signature, rownames(ranks))

    # merge the n minimum values for each column of the ranks matrix
    ranks <- merge_minimum_n(ranks = ranks, collapse_ranks = collapse_ranks)


    # Double storage avoids integer overflow in the rank sums
    storage.mode(ranks) <- "double"

    # Score each column independently
    sparoscores <- vapply(
        X = seq_len(ncol(ranks)),
        FUN = function(i) {
            compute_sparoscore_per_cell(
                rank_vector = ranks[, i],
                signature = signature_genes,
                theta_bounds = theta_bounds
            )
        },
        FUN.VALUE = numeric(1)
    )

    # add cell ids to refer to their scores
    names(sparoscores) <- colnames(ranks)

    return(sparoscores)
}



#' Compute SPAROscores from a matrix-like object
#'
#' Computes SPAROscores for one or more gene signatures from a matrix-like
#' object containing either expression counts or pre-computed ranks. When
#' counts are supplied, ranks are first computed with [get_ranks()]. Scores
#' are then computed with [get_scores()].
#'
#'
#' @details
#' If `data_has_ranks = FALSE`, `matrix_object` is ranked with [get_ranks()]
#'
#'
#' If `data_has_ranks = TRUE`, `matrix_object` must already contain ranks
#' produced by [get_ranks()] and is used as given.
#'
#' After the ranks are retrieved, the lowest `collapse_ranks` number of
#' distinct ranks merged.
#'
#' @param matrix_object A matrix-like object (matrix, sparse matrix, delayed
#'   matrix, or data frame) with genes in rows, as unique row names, and
#'   samples, cells, or spatial locations in columns. Contains counts (default),
#'   or ranks if `data_has_ranks = TRUE`.
#'
#'
#' @param signatures Gene signature(s) to score: a character vector, a named
#'   list of character vectors, a `GSEABase::GeneSet`, or a
#'   `GSEABase::GeneSetCollection`. Gene IDs must match the row names of
#'   `matrix_object`.
#'
#'
#' @param down_signatures Optional signature(s) whose scores are subtracted
#'   from those of `signatures`. Must be the same type as `signatures`.
#'   Signatures are paired one-to-one (by name when there are several), and
#'   gene counts may differ. Defaults to `NULL`.
#'
#'
#' @param data_has_ranks `TRUE` if `matrix_object` already contains ranks
#'   from [get_ranks()]; `FALSE` (default) if it contains counts.
#'
#'
#' @param collapse_ranks A positive integer giving the number of lowest distinct
#'   rank values, per column, to merge into the minimum rank. Defaults to 4.
#'
#'
#' @param prefix A string prepended to the output column names. Defaults to
#'   `""`.
#'
#'
#' @param theta_bounds A numeric vector of length 2 giving the search range
#'   for the skew parameter. See [compute_sparoscore_per_cell()].
#'
#'
#' @returns A numeric matrix with one row per column of `matrix_object` and
#'   one column per signature. A single character vector or `GeneSet` gives
#'   one column.
#'
#'
#' @seealso [get_ranks()], [get_scores()]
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
#'
#' # Score directly from counts
#' augment_sparoscores_matrix(counts, c("gene1", "gene3", "gene5"))
#'
#' # Score from pre-computed ranks
#' ranks <- get_ranks(counts)
#' augment_sparoscores_matrix(ranks, c("gene1", "gene3", "gene5"),
#'                            data_has_ranks = TRUE)
#'
#' @noRd
#'
#'
augment_sparoscores_matrix <- function(matrix_object,
                                       signatures,
                                       down_signatures = NULL,
                                       data_has_ranks = FALSE,
                                       collapse_ranks = 4,
                                       prefix = "",
                                       theta_bounds = c(-500, 500)) {

    if (!is.logical(data_has_ranks) ||
        length(data_has_ranks) != 1 ||
        is.na(data_has_ranks)) {
        stop("SPAROscore says: data_has_ranks must be TRUE or FALSE.",
             call. = FALSE)
    }

    if (data_has_ranks){
        # the user gives ranks, they are used directly to make models
        ranks <- as.matrix(matrix_object)
    }
    else{
        ranks <- get_ranks(counts = matrix_object)
    }

    sparoscores <- get_scores(ranks = ranks,
                              signatures = signatures,
                              down_signatures = down_signatures,
                              prefix = prefix,
                              collapse_ranks = collapse_ranks,
                              theta_bounds = theta_bounds)

    return(sparoscores)
}




#' Add SPAROscores to a Seurat object
#'
#' Computes SPAROscores for one or more gene signatures and stores them in
#' the metadata of a Seurat object. Ranks are either computed from a counts
#' layer with [get_ranks()] or read from a previously stored layer. Scores
#' are computed with [get_scores()].
#'
#'
#' @details
#' If `data_has_ranks = FALSE`, counts are retrieved from `assay` and `layer`,
#' ranked with [get_ranks()], and the ranks are stored in a new layer named
#' `"ranks"` of the same assay. An existing `"ranks"` layer is replaced, with
#' a warning.
#'
#' If `data_has_ranks = TRUE`, ranks produced by [get_ranks()] are read from
#' `assay` and `layer` and used as given. `collapse_ranks` is ignored in this
#' case, because merging has already been applied.
#'
#' Scores are added with [SeuratObject::AddMetaData()], and are accessible
#' with `seurat_object[[]]`. Existing metadata columns with the same names
#' are overwritten, with a warning. Use `prefix` to avoid this.
#'
#' This function assumes a Seurat v5 assay, where data are stored in layers.
#'
#'
#' @param seurat_object A Seurat object containing expression/rank data.
#'
#'
#' @param signatures Gene signature(s) to score: can be a character vector,
#'   or a named list of character vectors, or a `GSEABase::GeneSet`, or a
#'   `GSEABase::GeneSetCollection`.
#'   Gene IDs must match the feature names of the assay.
#'
#'
#' @param down_signatures Optional signature(s) whose scores are subtracted
#'   from those of `signatures`. Must be the same type as `signatures`.
#'   Signatures are paired one-to-one (by name when there are several).
#'   Defaults to `NULL`.
#'
#'
#' @param data_has_ranks Logical indicating whether previously
#' calculated ranks are stored in the assay/layer.
#' If TRUE, ranks are read directly from the assay layer.
#' If FALSE (default), ranks are computed from counts data in the assay layer.
#'
#'
#' @param assay Character string specifying the name of
#' the assay containing the data to use.
#' When data_has_ranks = FALSE, this assay should contain expression counts.
#' When data_has_ranks = TRUE, it should contain pre-computed ranks.
#' Defaults to "RNA"
#'
#'
#' @param layer Character string specifying the name
#' of the assay layer containing the data to use.
#' When data_has_ranks = FALSE, this layer should contain expression counts.
#' When data_has_ranks = TRUE, it should contain pre-computed ranks.
#' Defaults to "counts"
#'
#'
#' @param collapse_ranks A positive integer giving the number of lowest distinct
#'   rank values, per cell, to merge into the minimum rank. Defaults to 4.
#'
#'
#' @param prefix A string prepended to the names of the metadata columns
#'   holding the scores. Defaults to `""`.
#'
#'
#' @param theta_bounds A numeric vector of length 2 giving the search range
#'   for the skew parameter. See [compute_sparoscore_per_cell()].
#'
#'
#' @returns A Seurat object with:
#' \itemize{
#' \item One or more metadata columns containing SPAROscores for the supplied
#' signature(s).
#' \item A metadata column named "rank_caps" containing the rank cap for
#' each cell.
#' \item A "ranks" layer added to the selected assay when ranks are
#' calculated from expression data.
#' }
#'
#' @seealso [get_ranks()], [get_scores()]
#'
#' @examples
#' \dontrun{
#' # Scores from counts
#' seurat_object <- augment_sparoscores_seurat(
#'     seurat_object,
#'     signatures = c("CCR7", "IL7R", "LTB")
#' )
#'
#' # Scores from the stored ranks layer
#' seurat_object <- augment_sparoscores_seurat(
#'     seurat_object,
#'     signatures = c("CCR7", "IL7R", "LTB"),
#'     data_has_ranks = TRUE,
#'     layer = "ranks"
#' )
#' }
#'
#' @noRd
#'
#'
augment_sparoscores_seurat <- function(seurat_object,
                                       signatures,
                                       down_signatures = NULL,
                                       data_has_ranks = FALSE,
                                       assay = "RNA",
                                       layer = "counts",
                                       collapse_ranks = 4,
                                       prefix = "",
                                       theta_bounds = c(-500, 500)) {

    if (!is.logical(data_has_ranks) ||
        length(data_has_ranks) != 1 ||
        is.na(data_has_ranks)){
        stop("SPAROscore says: data_has_ranks must be TRUE or FALSE.",
             call. = FALSE)
    }

    if (!is.character(assay) ||
        length(assay) != 1 ||
        !(assay %in% SeuratObject::Assays(seurat_object))){
        stop("SPAROscore says: assay is not in the seurat_object.",
             call. = FALSE)
    }

    if (!is.character(layer) ||
        length(layer) != 1 ||
        !(layer %in% SeuratObject::Layers(seurat_object, assay = assay))){
        stop("SPAROscore says: layer is not in the assay of the seurat_object.",
             call. = FALSE)
    }

    # Retrieve the data from the user-given assay and layer
    assay_data <- SeuratObject::GetAssayData(seurat_object,
                                             assay = assay,
                                             layer = layer)

    if (data_has_ranks){
        # if user says, assay_data is ranks, proceed directly
        ranks <- as.matrix(assay_data)
    }
    else{
        ranks <- get_ranks(counts = assay_data)
    }

    sparoscores <- get_scores(ranks = ranks,
                              signatures = signatures,
                              down_signatures = down_signatures,
                              prefix = prefix,
                              collapse_ranks = collapse_ranks,
                              theta_bounds = theta_bounds)

    # Store newly computed ranks in a layer named "ranks" in the assay
    if (!data_has_ranks) {
        if ("ranks" %in% SeuratObject::Layers(seurat_object, assay = assay)) {
            warning("SPAROscore says: the existing 'ranks' layer in assay '",
                    assay, "' was replaced.", call. = FALSE)
        }

        seurat_object <- SeuratObject::SetAssayData(object = seurat_object,
                                                    assay = assay,
                                                    layer = "ranks",
                                                    new.data = ranks)
    }

    # Warn before overwriting existing metadata columns
    overwritten <- intersect(colnames(sparoscores), colnames(seurat_object[[]]))
    if (length(overwritten) > 0) {
        warning("SPAROscore says: existing metadata column(s) overwritten: ",
                paste(overwritten, collapse = ", "), call. = FALSE)
    }

    # Scores are rowed by cell name, so AddMetaData() matches them to cells
    seurat_object <- SeuratObject::AddMetaData(object = seurat_object,
                                        metadata = as.data.frame(sparoscores))

    return(seurat_object)
}


#' Add SPAROscores to a SummarizedExperiment-derived object
#'
#' Computes SPAROscores for one or more gene signatures and stores them in
#' the colData of a SummarizedExperiment, SingleCellExperiment,
#' SpatialExperiment, or RangedSummarizedExperiment. Ranks are either
#' computed from a counts assay with [get_ranks()] or read from a
#' previously stored assay. Scores are computed with [get_scores()].
#'
#' @details
#' If `data_has_ranks = FALSE`, counts are retrieved from `assay`, ranked
#' with [get_ranks()], and the ranks are stored in a new assay named
#' `"ranks"`. An existing `"ranks"` assay is replaced, with a warning.
#'
#' If `data_has_ranks = TRUE`, ranks produced by [get_ranks()] are read from
#' `assay` and used as given. `collapse_ranks` is ignored in this case, because
#' merging has already been applied.
#'
#' Scores are added to `colData()`, one column per signature. Existing
#' columns with the same names are overwritten, with a warning. Use `prefix`
#' to avoid this. Row names of the object (gene IDs) must be unique.
#'
#' @param sce_object A SummarizedExperiment-derived object containing counts
#'   or ranks, with row names (gene IDs) and column names.
#'
#'
#' @param signatures Gene signature(s) to score: can be a character vector,
#'   or a named list of character vectors, or a `GSEABase::GeneSet`, or a
#'   `GSEABase::GeneSetCollection`.
#'   Gene IDs must match the feature names of the assay.
#'
#'
#' @param down_signatures Optional signature(s) whose scores are subtracted
#'   from those of `signatures`. Must be the same type as `signatures`.
#'   Signatures are paired one-to-one (by name when there are several), and
#'   gene counts may differ. Defaults to `NULL`.
#'
#'
#' @param data_has_ranks Logical indicating whether previously
#' calculated ranks are stored in the assay/layer.
#' If TRUE, ranks are read directly from the assay layer.
#' If FALSE (default), ranks are computed from counts data in the assay layer.
#'
#'
#' @param assay A single string, the name of the assay to use. It should holds
#'   counts when `data_has_ranks = FALSE` and ranks when `TRUE`. Defaults to
#'   `"counts"`.
#'
#'
#' @param collapse_ranks A positive integer giving the number of lowest distinct
#'   rank values, per cell, to merge into the minimum rank. Defaults to 4.
#'
#'
#' @param prefix A string prepended to the names of the colData columns
#'   holding the scores. Defaults to `""`.
#'
#'
#' @param theta_bounds A numeric vector of length 2 giving the search range
#'   for the skew parameter. See [compute_sparoscore_per_cell()].
#'
#'
#' @returns The input object with:
#' \itemize{
#' \item One or more SPAROscore columns added to colData().
#' \item A "rank_caps" column added to colData().
#' \item A "ranks" assay added when ranks are computed from expression data.
#' }
#'
#' @seealso [get_ranks()], [get_scores()]
#'
#' @examples
#'
#'
#' \dontrun{
#' library(SingleCellExperiment)
#'
#' # Scores from counts
#' sce <- augment_sparoscores_sce(sce, signatures = c("CCR7", "IL7R", "LTB"))
#'
#' # Scores from the stored ranks assay
#' sce <- augment_sparoscores_sce(
#'     sce,
#'     signatures = c("CCR7", "IL7R", "LTB"),
#'     data_has_ranks = TRUE,
#'     assay = "ranks"
#' )
#' }
#'
#' @noRd
#'
#'
augment_sparoscores_sce <- function(sce_object,
                                    signatures,
                                    down_signatures = NULL,
                                    data_has_ranks = FALSE,
                                    assay = "counts",
                                    collapse_ranks = 4,
                                    prefix = "",
                                    theta_bounds = c(-500, 500)) {

    if (!is.logical(data_has_ranks) ||
        length(data_has_ranks) != 1 ||
        is.na(data_has_ranks)){
        stop("SPAROscore says: data_has_ranks must be TRUE or FALSE.",
             call. = FALSE)
    }

    if (!is.character(assay) ||
        length(assay) != 1 ||
        !(assay %in% SummarizedExperiment::assayNames(sce_object))){
        stop("SPAROscore says: assay is not in the object.", call. = FALSE)
    }


    # Retrieve the data from the chosen assay
    assay_data <- SummarizedExperiment::assay(sce_object, assay)

    if (data_has_ranks) {
        # if user privided ranks, proceed directly
        ranks <- as.matrix(assay_data)
    } else {
        ranks <- get_ranks(counts = assay_data)
    }

    sparoscores <- get_scores(ranks = ranks,
                              signatures = signatures,
                              down_signatures = down_signatures,
                              prefix = prefix,
                              collapse_ranks = collapse_ranks,
                              theta_bounds = theta_bounds)

    # Store newly computed ranks in an assay named "ranks"
    if (!data_has_ranks) {
        if ("ranks" %in% SummarizedExperiment::assayNames(sce_object)) {
            warning("SPAROscore says: the existing 'ranks' assay was ",
                    "replaced.", call. = FALSE)
        }
        SummarizedExperiment::assay(sce_object, "ranks") <- ranks
    }

    # Warn before overwriting existing colData columns
    overwritten <- intersect(
        colnames(sparoscores),
        colnames(SummarizedExperiment::colData(sce_object))
    )

    if (length(overwritten) > 0){
        warning("SPAROscore says: existing colData column(s) overwritten: ",
                paste(overwritten, collapse = ", "), call. = FALSE)
    }


    # add the scores to the sce_object, one signature at a time
    for (score_name in colnames(sparoscores)) {
        SummarizedExperiment::colData(sce_object)[[score_name]] <-
            unname(sparoscores[, score_name])
    }

    return(sce_object)
}

