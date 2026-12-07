library(testthat)
library(Matrix)
library(DelayedArray)

# helper: small counts matrix with dimnames
make_counts <- function() {
    matrix(
        c(10, 5,
          20, 1,
          30, 0),
        nrow = 3, byrow = TRUE,
        dimnames = list(c("G1", "G2", "G3"), c("Cell1", "Cell2"))
    )
}


# ---- output structure ------------------------------------------------------

test_that("get_ranks returns an integer matrix with input dims and dimnames", {
    counts <- make_counts()
    result <- get_ranks(counts)

    expect_true(is.matrix(result))
    expect_type(result, "integer")
    expect_equal(dim(result), dim(counts))
    expect_equal(dimnames(result), dimnames(counts))
})


# ---- ranking logic ---------------------------------------------------------

test_that("genes are ranked in ascending order (lowest expression = rank 1)", {
    counts <- matrix(c(100, 50, 10), ncol = 1,
                     dimnames = list(c("G1", "G2", "G3"), "Cell1"))

    result <- get_ranks(counts)

    expect_equal(unname(result[, 1]), c(3L, 2L, 1L))
})

test_that("ranks are computed independently for each column", {
    counts <- make_counts()
    result <- get_ranks(counts)

    expect_equal(unname(result[, "Cell1"]), c(1L, 2L, 3L))
    expect_equal(unname(result[, "Cell2"]), c(3L, 2L, 1L))
})

test_that("ties receive the minimum rank", {
    counts <- matrix(c(10, 10, 5), ncol = 1,
                     dimnames = list(c("G1", "G2", "G3"), "Cell1"))

    result <- get_ranks(counts)

    # 5 -> rank 1; the two tied 10s -> both rank 2 (min), next rank would be 4
    expect_equal(unname(result[, 1]), c(2L, 2L, 1L))
})

test_that("all zero-count genes in a column share rank 1", {
    counts <- matrix(c(0, 0, 0, 7, 3), ncol = 1,
                     dimnames = list(paste0("G", 1:5), "Cell1"))

    result <- get_ranks(counts)

    expect_equal(unname(result[1:3, 1]), c(1L, 1L, 1L))
    expect_equal(unname(result[4:5, 1]), c(5L, 4L))
})

test_that("a column where all values are tied gets rank 1 everywhere", {
    counts <- matrix(rep(4, 3), ncol = 1,
                     dimnames = list(c("G1", "G2", "G3"), "Cell1"))

    expect_equal(unname(get_ranks(counts)[, 1]), c(1L, 1L, 1L))
})

test_that("get_ranks does not modify its input", {
    counts <- make_counts()
    counts_copy <- counts
    get_ranks(counts)

    expect_identical(counts, counts_copy)
})


# ---- class-specific methods ------------------------------------------------

test_that("matrix method works", {
    counts <- matrix(c(1, 2, 3, 4), nrow = 2,
                     dimnames = list(c("G1", "G2"), c("Cell1", "Cell2")))
    result <- get_ranks(counts)

    expect_true(is.matrix(result))
    expect_equal(unname(result), matrix(c(1L, 2L, 1L, 2L), nrow = 2))
})

test_that("sparseMatrix method works and keeps dimnames", {
    counts <- Matrix::Matrix(
        c(0, 1, 0,
          2, 0, 3),
        nrow = 2, byrow = TRUE, sparse = TRUE,
        dimnames = list(c("G1", "G2"), c("C1", "C2", "C3"))
    )
    expect_s4_class(counts, "sparseMatrix")

    result <- get_ranks(counts)

    expect_equal(dim(result), c(2, 3))
    expect_equal(dimnames(result), dimnames(counts))
    # C1: 0 vs 2 -> 1,2 ; C2: 1 vs 0 -> 2,1 ; C3: 0 vs 3 -> 1,2
    expect_equal(unname(as.matrix(result)),
                 matrix(c(1L, 2L, 1L, 2L, 1L, 2L), nrow = 2, byrow = TRUE))
})

test_that("DelayedMatrix method works and keeps dimnames", {
    counts <- DelayedArray(matrix(
        c(1, 2, 3, 4), nrow = 2,
        dimnames = list(c("G1", "G2"), c("Cell1", "Cell2"))
    ))
    expect_s4_class(counts, "DelayedMatrix")

    result <- get_ranks(counts)

    expect_equal(dim(result), c(2, 2))
    expect_equal(dimnames(result), dimnames(counts))
    expect_equal(unname(as.matrix(result)), matrix(c(1L, 2L, 1L, 2L), nrow = 2))
})

test_that("data.frame method works and keeps dimnames", {
    counts <- as.data.frame(make_counts())
    result <- get_ranks(counts)

    expect_true(is.matrix(result))
    expect_equal(dimnames(result), dimnames(make_counts()))
})

test_that("data.frame with non-numeric columns throws an error", {
    counts <- data.frame(Cell1 = c(1, 2), Cell2 = c("a", "b"),
                         row.names = c("G1", "G2"))

    expect_error(get_ranks(counts),
                 "all columns of counts must be numeric")
})

test_that("unsupported input classes are rejected", {
    expect_error(get_ranks(c(1, 2, 3)))
    expect_error(get_ranks("a"))
    expect_error(get_ranks(list(1, 2)))
})


# ---- consistency across methods --------------------------------------------

test_that("all methods give identical ranks for the same data", {
    set.seed(42)
    m <- matrix(
        sample(0:10, 60, replace = TRUE), nrow = 10,
        dimnames = list(paste0("G", 1:10), paste0("C", 1:6))
    )

    r_dense   <- get_ranks(m)
    r_sparse  <- get_ranks(as(m, "CsparseMatrix"))
    r_delayed <- get_ranks(DelayedArray(m))
    r_df      <- get_ranks(as.data.frame(m))

    expect_equal(as.matrix(r_sparse),  r_dense)
    expect_equal(as.matrix(r_delayed), r_dense)
    expect_equal(r_df, r_dense)
})


# ---- edge cases / shape stability ------------------------------------------

test_that("1 gene x 1 cell stays a 1x1 matrix", {
    counts <- matrix(5, nrow = 1, dimnames = list("G1", "Cell1"))
    result <- get_ranks(counts)

    expect_true(is.matrix(result))
    expect_equal(dim(result), c(1, 1))
    expect_equal(dimnames(result), dimnames(counts))
    expect_equal(unname(result[1, 1]), 1L)
})

test_that("1 gene across many cells preserves structure", {
    counts <- matrix(c(10, 5, 2), nrow = 1,
                     dimnames = list("G1", c("C1", "C2", "C3")))
    result <- get_ranks(counts)

    expect_true(is.matrix(result))
    expect_equal(dim(result), c(1, 3))
    expect_equal(dimnames(result), dimnames(counts))
    expect_true(all(result == 1L))
})

test_that("many genes in 1 cell preserves structure", {
    counts <- matrix(c(10, 5, 1), ncol = 1,
                     dimnames = list(c("G1", "G2", "G3"), "Cell1"))
    result <- get_ranks(counts)

    expect_true(is.matrix(result))
    expect_equal(dim(result), c(3, 1))
    expect_equal(dimnames(result), dimnames(counts))
})

test_that("DelayedArray 1x1 stability", {
    counts <- DelayedArray(matrix(7, 1, 1, dimnames = list("G1", "C1")))
    result <- get_ranks(counts)

    expect_true(is.matrix(result))
    expect_equal(dim(result), c(1, 1))
    expect_equal(dimnames(result), list("G1", "C1"))
})

# test_that("sparse 1x1 stability", {
#     counts <- as(Matrix::Matrix(0, 1, 1, sparse = TRUE,
#                                 dimnames = list("G1", "C1")),
#                  "CsparseMatrix")
#     result <- get_ranks(counts)
#
#     expect_equal(dim(result), c(1, 1))
#     expect_equal(dimnames(result), list("G1", "C1"))
# })
