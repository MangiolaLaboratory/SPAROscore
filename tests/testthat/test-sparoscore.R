library(testthat)
library(Matrix)

# ---- helpers ---------------------------------------------------------------

# 100 genes x 4 cells. cell1: gene N has count N; cell2: reversed order;
# cell3/cell4: random counts (with ties).
make_counts <- function() {
    set.seed(1)
    n <- 100
    counts <- cbind(
        cell1 = as.numeric(seq_len(n)),
        cell2 = as.numeric(rev(seq_len(n))),
        cell3 = as.numeric(sample(0:10, n, replace = TRUE)),
        cell4 = as.numeric(sample(0:10, n, replace = TRUE))
    )
    rownames(counts) <- paste0("gene", seq_len(n))
    counts
}

high_genes <- paste0("gene", 91:100)
low_genes  <- paste0("gene", 5:14)
mid_genes  <- paste0("gene", 41:50)

make_seurat <- function() {
    Seurat::CreateSeuratObject(counts = make_counts())
}

make_se <- function(assay_name = "counts") {
    SummarizedExperiment::SummarizedExperiment(
        assays = setNames(list(make_counts()), assay_name)
    )
}

make_geneset <- function(genes, name) {
    GSEABase::GeneSet(genes, setName = name)
}


# ---- matrix: structure -----------------------------------------------------

test_that("matrix input returns a numeric matrix with named dimensions", {
    counts <- make_counts()
    res <- sparoscore(counts, high_genes)

    expect_true(is.matrix(res))
    expect_type(res, "double")
    expect_equal(dim(res), c(ncol(counts), 1))
    expect_equal(rownames(res), colnames(counts))
    expect_equal(colnames(res), "SPAROscore")
})

test_that("matrix output equals get_scores(get_ranks(x))", {
    counts <- make_counts()

    expect_equal(sparoscore(counts, high_genes),
                 get_scores(get_ranks(counts), high_genes))
})

test_that("collapse_ranks and theta_bounds are passed through", {
    counts <- make_counts()
    sig <- paste0("gene", 1:10)

    expect_equal(
        sparoscore(counts, sig, collapse_ranks = 2, theta_bounds = c(-10, 10)),
        get_scores(get_ranks(counts), sig,
                   collapse_ranks = 2, theta_bounds = c(-10, 10))
    )
    expect_false(isTRUE(all.equal(
        sparoscore(counts, sig, collapse_ranks = 2),
        sparoscore(counts, sig, collapse_ranks = 8)
    )))
})

test_that("prefix is prepended to the output column name", {
    res <- sparoscore(make_counts(), high_genes, prefix = "p_")

    expect_equal(colnames(res), "p_SPAROscore")
})

test_that("direction of the score follows expression", {
    res <- sparoscore(make_counts(), high_genes)

    expect_gt(res["cell1", 1], 0.5)
    expect_lt(res["cell2", 1], 0.5)
})

test_that("sparoscore does not modify its input", {
    counts <- make_counts()
    counts_copy <- counts
    sparoscore(counts, high_genes)

    expect_identical(counts, counts_copy)
})


# ---- matrix-like classes agree ---------------------------------------------

test_that("sparse, delayed and data.frame inputs match the dense result", {
    skip_if_not_installed("DelayedArray")
    counts <- make_counts()
    expected <- sparoscore(counts, high_genes)

    sparse  <- as(counts, "CsparseMatrix")
    delayed <- DelayedArray::DelayedArray(counts)
    df      <- as.data.frame(counts)

    expect_s4_class(sparse, "sparseMatrix")
    expect_s4_class(delayed, "DelayedMatrix")

    expect_equal(sparoscore(sparse, high_genes), expected)
    expect_equal(sparoscore(delayed, high_genes), expected)
    expect_equal(sparoscore(df, high_genes), expected)
})

test_that("each matrix-like method returns a plain numeric matrix", {
    counts <- make_counts()

    for (x in list(as(counts, "CsparseMatrix"), as.data.frame(counts))) {
        res <- sparoscore(x, high_genes)
        expect_true(is.matrix(res))
        expect_type(res, "double")
    }
})

test_that("data.frame with non-numeric columns is an error", {
    df <- data.frame(c1 = c(1, 2), c2 = c("a", "b"),
                     row.names = c("gene1", "gene2"))

    expect_error(sparoscore(df, "gene1"), "must be numeric")
})


# ---- data_has_ranks --------------------------------------------------------

test_that("pre-computed ranks give the same scores as raw counts", {
    counts <- make_counts()
    ranks <- get_ranks(counts)

    expect_equal(
        sparoscore(ranks, high_genes, data_has_ranks = TRUE),
        sparoscore(counts, high_genes)
    )
})

test_that("data_has_ranks works for sparse rank input", {
    counts <- make_counts()
    ranks <- as(get_ranks(counts), "CsparseMatrix")

    expect_equal(
        sparoscore(ranks, high_genes, data_has_ranks = TRUE),
        sparoscore(counts, high_genes)
    )
})


# ---- signatures ------------------------------------------------------------

test_that("named list gives one column per signature", {
    counts <- make_counts()
    sigs <- list(A = high_genes, B = low_genes, C = mid_genes)
    res <- sparoscore(counts, sigs)

    expect_equal(dim(res), c(ncol(counts), 3))
    expect_equal(colnames(res), names(sigs))
    expect_equal(rownames(res), colnames(counts))
    expect_equal(res, get_scores(get_ranks(counts), sigs))
})

test_that("prefix is prepended to every list column name", {
    res <- sparoscore(make_counts(),
                      list(a = high_genes, b = low_genes), prefix = "x_")

    expect_equal(colnames(res), c("x_a", "x_b"))
})

test_that("invalid list signatures are rejected", {
    counts <- make_counts()

    expect_error(sparoscore(counts, list()), "non-empty")
    expect_error(sparoscore(counts, list(high_genes)), "non-empty")
    expect_error(
        sparoscore(counts, setNames(list(high_genes, low_genes), c("a", "a"))),
        "must be unique"
    )
})

test_that("GeneSet and GeneSetCollection inputs match list/character input", {
    skip_if_not_installed("GSEABase")
    counts <- make_counts()

    gs <- make_geneset(high_genes, "my_set")
    gsc <- GSEABase::GeneSetCollection(list(
        make_geneset(high_genes, "sig1"),
        make_geneset(low_genes, "sig2")
    ))

    gs_res <- sparoscore(counts, gs)
    expect_equal(colnames(gs_res), "my_set")
    expect_equal(as.numeric(gs_res),
                 as.numeric(sparoscore(counts, high_genes)))

    gsc_res <- sparoscore(counts, gsc)
    expect_equal(colnames(gsc_res), c("sig1", "sig2"))
    expect_equal(gsc_res,
                 sparoscore(counts, list(sig1 = high_genes, sig2 = low_genes)))
})


# ---- missing genes ---------------------------------------------------------

test_that("signature genes absent from the data warn and are dropped", {
    counts <- make_counts()

    expect_warning(
        res <- sparoscore(counts, c(high_genes, "notAGene"))
    )
    expect_equal(res, sparoscore(counts, high_genes))
})

test_that("signature with no genes in the data is an error", {
    counts <- make_counts()

    expect_error(suppressWarnings(sparoscore(counts, c("geneX", "geneY"))))
    expect_error(suppressWarnings(
        sparoscore(counts, list(sig = c("geneX", "geneY")))
    ))
})


# ---- down signatures -------------------------------------------------------

test_that("character down score is subtracted from the up score", {
    counts <- make_counts()

    combined <- sparoscore(counts, high_genes, down_signatures = low_genes)
    manual <- sparoscore(counts, high_genes) - sparoscore(counts, low_genes)

    expect_equal(combined, manual)
    expect_true(all(combined >= -1 & combined <= 1))
    expect_gt(combined["cell1", 1], 0)
    expect_lt(combined["cell2", 1], 0)
})

test_that("list down signatures are paired by name and subtracted", {
    counts <- make_counts()
    up   <- list(a = high_genes, b = mid_genes)
    down <- list(a = low_genes,  b = high_genes)

    combined <- sparoscore(counts, up, down_signatures = down)
    manual <- sparoscore(counts, up) - sparoscore(counts, down)

    expect_equal(unname(combined), unname(manual))
    expect_equal(colnames(combined), c("a", "b"))

    # order of the down list must not matter
    expect_equal(combined,
                 sparoscore(counts, up, down_signatures = down[c("b", "a")]))
})

test_that("up/down work with pre-computed ranks", {
    counts <- make_counts()
    ranks <- get_ranks(counts)

    expect_equal(
        sparoscore(ranks, high_genes, down_signatures = low_genes,
                   data_has_ranks = TRUE),
        sparoscore(counts, high_genes, down_signatures = low_genes)
    )
})

test_that("prefix applies when down_signatures is supplied", {
    res <- sparoscore(make_counts(), high_genes,
                      down_signatures = low_genes, prefix = "d_")

    expect_equal(colnames(res), "d_SPAROscore")
})

test_that("mismatched down_signatures type or names is an error", {
    counts <- make_counts()
    up <- list(a = high_genes, b = mid_genes)

    expect_error(sparoscore(counts, high_genes,
                            down_signatures = list(a = low_genes)))
    expect_error(sparoscore(counts, up, down_signatures = list(a = low_genes)),
                 "down_signatures must contain")
    expect_error(sparoscore(counts, up,
                            down_signatures = list(a = low_genes,
                                                   c = low_genes)),
                 "down_signatures must contain")
})


# ---- dispatch --------------------------------------------------------------

test_that("unsupported data classes are rejected", {
    expect_error(sparoscore(1:5, "gene1"))
    expect_error(sparoscore("a", "gene1"))
    expect_error(sparoscore(list(1, 2), "gene1"))
    expect_error(sparoscore(NULL, "gene1"))

    counts <- make_counts()
    class(counts) <- "fakeClass"
    expect_error(sparoscore(counts, "gene1"))
})


# ---- Seurat ----------------------------------------------------------------

test_that("Seurat method adds score columns to the metadata", {
    skip_if_not_installed("Seurat")
    counts <- make_counts()
    obj <- make_seurat()

    res <- sparoscore(obj, list(hi = high_genes, lo = low_genes))
    meta <- res[[]]

    expect_s4_class(res, "Seurat")
    expect_true(all(c("hi", "lo") %in% colnames(meta)))
    expect_equal(ncol(res), ncol(obj))
    expect_equal(colnames(res), colnames(obj))

    expected <- sparoscore(counts, list(hi = high_genes, lo = low_genes))
    expect_equal(unname(meta[colnames(counts), "hi"]),
                 unname(expected[, "hi"]))
    expect_equal(unname(meta[colnames(counts), "lo"]),
                 unname(expected[, "lo"]))
})

test_that("Seurat character signature is stored as SPAROscore, with prefix", {
    skip_if_not_installed("Seurat")

    res <- sparoscore(make_seurat(), high_genes, prefix = "t_")

    expect_true("t_SPAROscore" %in% colnames(res[[]]))
})

test_that("Seurat up/down scores equal the matrix result", {
    skip_if_not_installed("Seurat")
    counts <- make_counts()

    res <- sparoscore(make_seurat(), high_genes, down_signatures = low_genes)
    expected <- sparoscore(counts, high_genes, down_signatures = low_genes)

    expect_equal(unname(res[[]][colnames(counts), "SPAROscore"]),
                 unname(expected[, 1]))
})

test_that("Seurat method stores a ranks layer and keeps counts intact", {
    skip_if_not_installed("Seurat")
    skip_if_not_installed("SeuratObject")
    counts <- make_counts()

    res <- sparoscore(make_seurat(), high_genes)

    expect_true("ranks" %in% SeuratObject::Layers(res[["RNA"]]))
    ranks_layer <- as.matrix(
        SeuratObject::LayerData(res, assay = "RNA", layer = "ranks")
    )
    expect_equal(unname(ranks_layer[rownames(counts), colnames(counts)]),
                 unname(get_ranks(counts)))

    counts_layer <- as.matrix(
        SeuratObject::LayerData(res, assay = "RNA", layer = "counts")
    )
    expect_equal(unname(counts_layer[rownames(counts), colnames(counts)]),
                 unname(counts))
})

test_that("Seurat stored ranks can be reused", {
    skip_if_not_installed("Seurat")

    first <- sparoscore(make_seurat(), high_genes)
    reused <- sparoscore(first, high_genes, data_has_ranks = TRUE,
                         layer = "ranks", prefix = "reused_")

    expect_equal(unname(reused[[]][["reused_SPAROscore"]]),
                 unname(first[[]][["SPAROscore"]]))
})

test_that("Seurat existing score columns are overwritten with a warning", {
    skip_if_not_installed("Seurat")

    first <- sparoscore(make_seurat(), high_genes)

    expect_warning(second <- sparoscore(first, low_genes))
    expect_equal(sum(colnames(second[[]]) == "SPAROscore"), 1)
    expect_false(isTRUE(all.equal(unname(second[[]][["SPAROscore"]]),
                                  unname(first[[]][["SPAROscore"]]))))
})

test_that("Seurat invalid assay or layer is an error", {
    skip_if_not_installed("Seurat")
    obj <- make_seurat()

    expect_error(sparoscore(obj, high_genes, assay = "NON_EXISTENT"))
    expect_error(sparoscore(obj, high_genes, layer = "NON_EXISTENT"))
})


# ---- SummarizedExperiment and derived classes ------------------------------

test_that("SummarizedExperiment scores are added to colData", {
    skip_if_not_installed("SummarizedExperiment")
    counts <- make_counts()

    res <- sparoscore(make_se(), list(hi = high_genes, lo = low_genes))
    cd <- SummarizedExperiment::colData(res)

    expect_s4_class(res, "SummarizedExperiment")
    expect_true(all(c("hi", "lo") %in% colnames(cd)))
    expect_equal(dim(res), dim(counts))

    expected <- sparoscore(counts, list(hi = high_genes, lo = low_genes))
    expect_equal(unname(cd[colnames(counts), "hi"]), unname(expected[, "hi"]))
    expect_equal(unname(cd[colnames(counts), "lo"]), unname(expected[, "lo"]))
})

test_that("SummarizedExperiment prefix and character signature naming", {
    skip_if_not_installed("SummarizedExperiment")

    res <- sparoscore(make_se(), high_genes, prefix = "t_")

    expect_true("t_SPAROscore" %in%
                    colnames(SummarizedExperiment::colData(res)))
})

test_that("SummarizedExperiment stores a ranks assay and keeps counts", {
    skip_if_not_installed("SummarizedExperiment")
    counts <- make_counts()

    res <- sparoscore(make_se(), high_genes)

    expect_true(all(c("counts", "ranks") %in%
                        SummarizedExperiment::assayNames(res)))
    expect_equal(
        unname(as.matrix(SummarizedExperiment::assay(res, "ranks"))),
        unname(get_ranks(counts))
    )
    expect_equal(
        unname(as.matrix(SummarizedExperiment::assay(res, "counts"))),
        unname(counts)
    )
})

test_that("SummarizedExperiment up/down scores equal the matrix result", {
    skip_if_not_installed("SummarizedExperiment")
    counts <- make_counts()

    res <- sparoscore(make_se(), high_genes, down_signatures = low_genes)
    expected <- sparoscore(counts, high_genes, down_signatures = low_genes)

    expect_equal(
        unname(SummarizedExperiment::colData(res)[colnames(counts),
                                                  "SPAROscore"]),
        unname(expected[, 1])
    )
})

test_that("SummarizedExperiment honours a custom assay name", {
    skip_if_not_installed("SummarizedExperiment")
    counts <- make_counts()
    se <- make_se("raw")

    # default assay = "counts" does not exist here
    expect_error(sparoscore(se, high_genes))

    res <- sparoscore(se, high_genes, assay = "raw")
    expected <- sparoscore(counts, high_genes)
    expect_equal(
        unname(SummarizedExperiment::colData(res)[colnames(counts),
                                                  "SPAROscore"]),
        unname(expected[, 1])
    )
})

test_that("SummarizedExperiment stored ranks can be reused", {
    skip_if_not_installed("SummarizedExperiment")

    first <- sparoscore(make_se(), high_genes)
    reused <- sparoscore(first, high_genes, data_has_ranks = TRUE,
                         assay = "ranks", prefix = "reused_")
    cd <- SummarizedExperiment::colData

    expect_equal(unname(cd(reused)[["reused_SPAROscore"]]),
                 unname(cd(first)[["SPAROscore"]]))
})

test_that("SummarizedExperiment existing results are overwritten with warning",{
    skip_if_not_installed("SummarizedExperiment")

    first <- sparoscore(make_se(), high_genes)

    expect_warning(second <- sparoscore(first, low_genes))
    cd <- SummarizedExperiment::colData(second)
    expect_equal(sum(colnames(cd) == "SPAROscore"), 1)
})

test_that("SingleCellExperiment is handled and its class preserved", {
    skip_if_not_installed("SingleCellExperiment")
    counts <- make_counts()
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = list(counts = counts)
    )

    res <- sparoscore(sce, high_genes)

    expect_s4_class(res, "SingleCellExperiment")
    expect_true("SPAROscore" %in% colnames(SummarizedExperiment::colData(res)))
    expect_true("ranks" %in% SummarizedExperiment::assayNames(res))
})

test_that("SummarizedExperiment invalid assay is an error", {
    skip_if_not_installed("SummarizedExperiment")

    expect_error(sparoscore(make_se(), high_genes, assay = "NON_EXISTENT"))
})
