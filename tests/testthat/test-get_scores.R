library(testthat)
library(Matrix)

# ---- helpers ---------------------------------------------------------------

# 100 genes x 2 cells. In cell1 gene N has count N (so gene100 is highest);
# in cell2 the order is reversed. Ranks come from the real get_ranks().
make_ranks <- function(n_genes = 100) {
    counts <- cbind(cell1 = as.numeric(seq_len(n_genes)),
                    cell2 = as.numeric(rev(seq_len(n_genes))))
    rownames(counts) <- paste0("gene", seq_len(n_genes))
    get_ranks(counts)
}

high_genes <- paste0("gene", 91:100)  # top of cell1, bottom of cell2
low_genes  <- paste0("gene", 5:14)    # bottom of cell1, top of cell2
mid_genes  <- paste0("gene", 41:50)

make_geneset <- function(genes, name) {
    GSEABase::GeneSet(genes, setName = name)
}


# ---- character method: structure -------------------------------------------

test_that("character signature returns a one-column named matrix", {
    ranks <- make_ranks()
    res <- get_scores(ranks, high_genes)

    expect_true(is.matrix(res))
    expect_type(res, "double")
    expect_equal(dim(res), c(ncol(ranks), 1))
    expect_equal(rownames(res), colnames(ranks))
    expect_equal(colnames(res), "SPAROscore")
})

test_that("prefix is prepended to the character output column name", {
    ranks <- make_ranks()
    res <- get_scores(ranks, high_genes, prefix = "tumour_")

    expect_equal(colnames(res), "tumour_SPAROscore")
})

test_that("single-gene signature works", {
    ranks <- make_ranks()
    res <- get_scores(ranks, "gene100")

    expect_equal(dim(res), c(2, 1))
    expect_true(all(is.finite(res)))
})

test_that("rank matrix with a single column works", {
    ranks <- make_ranks()[, "cell1", drop = FALSE]
    res <- get_scores(ranks, high_genes)

    expect_equal(dim(res), c(1, 1))
    expect_equal(rownames(res), "cell1")
})


# ---- scoring behaviour -----------------------------------------------------

test_that("scores lie in [0, 1]", {
    ranks <- make_ranks()

    for (genes in list(high_genes, low_genes, mid_genes)) {
        res <- get_scores(ranks, genes)
        expect_true(all(res >= 0 & res <= 1))
    }
})

test_that("high-expressed signature scores above 0.5, low below", {
    ranks <- make_ranks()

    high <- get_scores(ranks, high_genes)
    low  <- get_scores(ranks, low_genes)

    expect_gt(high["cell1", 1], 0.5)
    expect_lt(low["cell1", 1], 0.5)
})

test_that("scores are computed per column", {
    ranks <- make_ranks()
    res <- get_scores(ranks, high_genes)

    # expression order is reversed in cell2, so the skew flips
    expect_gt(res["cell1", 1], 0.5)
    expect_lt(res["cell2", 1], 0.5)
})

test_that("a more extreme signature scores further from 0.5", {
    ranks <- make_ranks()

    extreme  <- get_scores(ranks, paste0("gene", 96:100))["cell1", 1]
    moderate <- get_scores(ranks, paste0("gene", 71:80))["cell1", 1]

    expect_gt(extreme, moderate)
    expect_gt(moderate, 0.5)
})

test_that("gene order within a signature does not matter", {
    ranks <- make_ranks()

    expect_equal(get_scores(ranks, high_genes),
                 get_scores(ranks, rev(high_genes)))
})

test_that("narrower theta_bounds pull scores towards 0.5", {
    ranks <- make_ranks()

    wide   <- get_scores(ranks, high_genes)["cell1", 1]
    narrow <- get_scores(ranks, high_genes,
                         theta_bounds = c(-1, 1))["cell1", 1]

    expect_lte(abs(narrow - 0.5), abs(wide - 0.5))
})

test_that("collapse_ranks changes the censoring of low ranks", {
    ranks <- make_ranks()

    a <- get_scores(ranks, paste0("gene", 1:10), collapse_ranks = 2)
    b <- get_scores(ranks, paste0("gene", 1:10), collapse_ranks = 8)

    expect_false(isTRUE(all.equal(a, b)))
})

test_that("get_scores does not modify its input", {
    ranks <- make_ranks()
    ranks_copy <- ranks
    get_scores(ranks, high_genes)

    expect_identical(ranks, ranks_copy)
})


# ---- missing genes ---------------------------------------------------------

test_that("signature genes absent from ranks warn and are dropped", {
    ranks <- make_ranks()

    expect_warning(
        res <- get_scores(ranks, c(high_genes, "notAGene"))
    )
    expect_equal(res, get_scores(ranks, high_genes))
})

test_that("missing genes warn for list signatures too", {
    ranks <- make_ranks()

    expect_warning(
        res <- get_scores(ranks, list(sig = c(high_genes, "notAGene")))
    )
    expect_equal(res, get_scores(ranks, list(sig = high_genes)))
})

test_that("signature with no genes in ranks is an error", {
    ranks <- make_ranks()

    expect_error(suppressWarnings(get_scores(ranks, c("geneX", "geneY"))))
    expect_error(suppressWarnings(
        get_scores(ranks, list(sig = c("geneX", "geneY")))
    ))
})

test_that("empty signature is an error", {
    ranks <- make_ranks()

    expect_error(get_scores(ranks, character(0)))
})

test_that("empty rank matrix is an error", {
    ranks <- matrix(numeric(0), nrow = 0, ncol = 0)

    expect_error(suppressWarnings(get_scores(ranks, "gene1")))
})


# ---- list method -----------------------------------------------------------

test_that("named list returns one column per signature", {
    ranks <- make_ranks()
    sigs <- list(sigA = high_genes, sigB = low_genes, sigC = mid_genes)

    res <- get_scores(ranks, sigs)

    expect_true(is.matrix(res))
    expect_equal(dim(res), c(ncol(ranks), 3))
    expect_equal(rownames(res), colnames(ranks))
    expect_equal(colnames(res), names(sigs))
})

test_that("list signatures are scored independently", {
    ranks <- make_ranks()
    res <- get_scores(ranks, list(hi = high_genes, lo = low_genes))

    expect_gt(res["cell1", "hi"], 0.5)
    expect_lt(res["cell1", "lo"], 0.5)
})

test_that("prefix is prepended to every list column name", {
    ranks <- make_ranks()
    res <- get_scores(ranks, list(a = high_genes, b = low_genes),
                      prefix = "x_")

    expect_equal(colnames(res), c("x_a", "x_b"))
})

test_that("single-element list returns a one-column matrix", {
    ranks <- make_ranks()
    res <- get_scores(ranks, list(only = high_genes))

    expect_equal(dim(res), c(2, 1))
    expect_equal(colnames(res), "only")
})

test_that("list scores equal character scores for the same genes", {
    ranks <- make_ranks()

    char_res <- get_scores(ranks, high_genes)
    list_res <- get_scores(ranks, list(sig = high_genes))

    expect_equal(as.numeric(char_res), as.numeric(list_res[, "sig"]))
})

test_that("list scores work when ranks has a single column", {
    ranks <- make_ranks()[, "cell1", drop = FALSE]
    res <- get_scores(ranks, list(a = high_genes, b = low_genes))

    expect_equal(dim(res), c(1, 2))
    expect_equal(colnames(res), c("a", "b"))
})

test_that("invalid list signatures are rejected", {
    ranks <- make_ranks()

    expect_error(get_scores(ranks, list()), "non-empty")
    expect_error(get_scores(ranks, list(high_genes)), "non-empty")
    expect_error(
        get_scores(ranks, setNames(list(high_genes, low_genes), c("a", ""))),
        "non-empty"
    )
    expect_error(
        get_scores(ranks, setNames(list(high_genes, low_genes), c("a", "a"))),
        "must be unique"
    )
    expect_error(
        get_scores(ranks, list(a = high_genes, b = 1:3)),
        "each signature must be a"
    )
})

test_that("unsupported signature types fail to dispatch", {
    ranks <- make_ranks()

    expect_error(get_scores(ranks, 123))
    expect_error(get_scores(ranks, NULL))
    expect_error(get_scores(ranks, TRUE))
})


# ---- down signatures: character --------------------------------------------

test_that("character down score is subtracted from up score", {
    ranks <- make_ranks()

    combined <- get_scores(ranks, high_genes, down_signatures = low_genes)
    manual   <- get_scores(ranks, high_genes) - get_scores(ranks, low_genes)

    expect_equal(combined, manual)
    expect_equal(colnames(combined), "SPAROscore")
})

test_that("up/down difference lies in [-1, 1] and has the right sign", {
    ranks <- make_ranks()
    res <- get_scores(ranks, high_genes, down_signatures = low_genes)

    expect_true(all(res >= -1 & res <= 1))
    expect_gt(res["cell1", 1], 0)
    expect_lt(res["cell2", 1], 0)
})

test_that("swapping up and down negates the score", {
    ranks <- make_ranks()

    ud <- get_scores(ranks, high_genes, down_signatures = low_genes)
    du <- get_scores(ranks, low_genes, down_signatures = high_genes)

    expect_equal(unname(ud), -unname(du))
})

test_that("identical up and down signatures give zero", {
    ranks <- make_ranks()
    res <- get_scores(ranks, high_genes, down_signatures = high_genes)

    expect_equal(as.numeric(res), c(0, 0))
})

test_that("prefix applies when down_signatures is supplied", {
    ranks <- make_ranks()
    res <- get_scores(ranks, high_genes, down_signatures = low_genes,
                      prefix = "p_")

    expect_equal(colnames(res), "p_SPAROscore")
})

test_that("character up with non-character down is an error", {
    ranks <- make_ranks()

    expect_error(
        get_scores(ranks, high_genes, down_signatures = list(a = low_genes)),
        "down_signatures must"
    )
})


# ---- down signatures: list -------------------------------------------------

test_that("list down scores are subtracted per matching name", {
    ranks <- make_ranks()
    up   <- list(a = high_genes, b = mid_genes)
    down <- list(a = low_genes,  b = high_genes)

    combined <- get_scores(ranks, up, down_signatures = down)
    manual   <- get_scores(ranks, up) - get_scores(ranks, down)

    expect_equal(unname(combined), unname(manual))
    expect_equal(colnames(combined), c("a", "b"))
    expect_equal(rownames(combined), colnames(ranks))
})

test_that("down list is matched by name, not position", {
    ranks <- make_ranks()
    up   <- list(a = high_genes, b = mid_genes)
    down <- list(a = low_genes,  b = high_genes)

    expect_equal(
        get_scores(ranks, up, down_signatures = down),
        get_scores(ranks, up, down_signatures = down[c("b", "a")])
    )
})

test_that("down gene sets may differ in size from up gene sets", {
    ranks <- make_ranks()

    expect_no_error(
        get_scores(ranks,
                   list(a = high_genes),
                   down_signatures = list(a = low_genes[1:3]))
    )
})

test_that("list prefix applies when down_signatures is supplied", {
    ranks <- make_ranks()
    res <- get_scores(ranks,
                      list(a = high_genes, b = mid_genes),
                      down_signatures = list(a = low_genes, b = low_genes),
                      prefix = "z_")

    expect_equal(colnames(res), c("z_a", "z_b"))
})

test_that("invalid list down_signatures are rejected", {
    ranks <- make_ranks()
    up <- list(a = high_genes, b = mid_genes)

    # not a list
    expect_error(get_scores(ranks, up, down_signatures = low_genes),
                 "down_signatures must be a")
    # empty / unnamed
    expect_error(get_scores(ranks, up, down_signatures = list()),
                 "down_signatures must be a")
    expect_error(get_scores(ranks, up,
                            down_signatures = list(low_genes, low_genes)),
                 "down_signatures must be a")
    # duplicate names
    expect_error(
        get_scores(ranks, up,
                   down_signatures = setNames(list(low_genes, low_genes),
                                              c("a", "a"))),
        "names of down_signatures"
    )
    # non-character element
    expect_error(
        get_scores(ranks, up,
                   down_signatures = list(a = low_genes, b = 1:3)),
        "each signature in down_signatures"
    )
})

test_that("list down_signatures must pair one-to-one by name", {
    ranks <- make_ranks()
    up <- list(a = high_genes, b = mid_genes)

    # too few
    expect_error(
        get_scores(ranks, up, down_signatures = list(a = low_genes)),
        "down_signatures must contain"
    )
    # same length, different names
    expect_error(
        get_scores(ranks, up,
                   down_signatures = list(a = low_genes, c = low_genes)),
        "down_signatures must contain"
    )
    # too many
    expect_error(
        get_scores(ranks, up,
                   down_signatures = list(a = low_genes, b = low_genes,
                                          c = low_genes)),
        "down_signatures must contain"
    )
})


# ---- GeneSet method --------------------------------------------------------

test_that("GeneSet method returns a one-column matrix named by setName", {
    skip_if_not_installed("GSEABase")
    ranks <- make_ranks()
    gs <- make_geneset(high_genes, "my_set")

    res <- get_scores(ranks, gs)

    expect_true(is.matrix(res))
    expect_equal(dim(res), c(ncol(ranks), 1))
    expect_equal(rownames(res), colnames(ranks))
    expect_equal(colnames(res), "my_set")
})

test_that("GeneSet prefix is prepended to the set name", {
    skip_if_not_installed("GSEABase")
    ranks <- make_ranks()
    res <- get_scores(ranks, make_geneset(high_genes, "my_set"),
                      prefix = "pre_")

    expect_equal(colnames(res), "pre_my_set")
})

test_that("GeneSet scores equal character scores for the same genes", {
    skip_if_not_installed("GSEABase")
    ranks <- make_ranks()

    gs_res   <- get_scores(ranks, make_geneset(high_genes, "s"))
    char_res <- get_scores(ranks, high_genes)

    expect_equal(as.numeric(gs_res), as.numeric(char_res))
})

test_that("GeneSet down signature is subtracted", {
    skip_if_not_installed("GSEABase")
    ranks <- make_ranks()
    up   <- make_geneset(high_genes, "up")
    down <- make_geneset(low_genes, "down")

    combined <- get_scores(ranks, up, down_signatures = down)
    manual   <- get_scores(ranks, up) - get_scores(ranks, down)

    expect_equal(as.numeric(combined), as.numeric(manual))
    # column keeps the up set's name regardless of the down set's name
    expect_equal(colnames(combined), "up")
})

test_that("GeneSet up with non-GeneSet down is an error", {
    skip_if_not_installed("GSEABase")
    ranks <- make_ranks()

    expect_error(
        get_scores(ranks, make_geneset(high_genes, "up"),
                   down_signatures = low_genes),
        "down_signatures must be a GeneSet"
    )
})

test_that("empty GeneSet is an error", {
    skip_if_not_installed("GSEABase")
    ranks <- make_ranks()
    gs <- make_geneset(character(0), "empty")

    expect_error(get_scores(ranks, gs))
})

test_that("GeneSet with missing genes warns and drops them", {
    skip_if_not_installed("GSEABase")
    ranks <- make_ranks()

    expect_warning(
        res <- get_scores(ranks, make_geneset(c(high_genes, "nope"), "s"))
    )
    expect_equal(as.numeric(res),
                 as.numeric(get_scores(ranks, high_genes)))
})


# ---- GeneSetCollection method ----------------------------------------------

test_that("GeneSetCollection returns one column per gene set", {
    skip_if_not_installed("GSEABase")
    ranks <- make_ranks()
    gsc <- GSEABase::GeneSetCollection(list(
        make_geneset(high_genes, "sig1"),
        make_geneset(low_genes, "sig2")
    ))

    res <- get_scores(ranks, gsc)

    expect_true(is.matrix(res))
    expect_equal(dim(res), c(ncol(ranks), 2))
    expect_equal(rownames(res), colnames(ranks))
    expect_equal(colnames(res), c("sig1", "sig2"))
})

test_that("GeneSetCollection scores equal list scores", {
    skip_if_not_installed("GSEABase")
    ranks <- make_ranks()
    gsc <- GSEABase::GeneSetCollection(list(
        make_geneset(high_genes, "sig1"),
        make_geneset(low_genes, "sig2")
    ))

    expect_equal(
        get_scores(ranks, gsc),
        get_scores(ranks, list(sig1 = high_genes, sig2 = low_genes))
    )
})

test_that("GeneSetCollection prefix is prepended to every name", {
    skip_if_not_installed("GSEABase")
    ranks <- make_ranks()
    gsc <- GSEABase::GeneSetCollection(list(
        make_geneset(high_genes, "sig1"),
        make_geneset(low_genes, "sig2")
    ))

    res <- get_scores(ranks, gsc, prefix = "k_")

    expect_equal(colnames(res), c("k_sig1", "k_sig2"))
})

test_that("GeneSetCollection down signatures are matched by name", {
    skip_if_not_installed("GSEABase")
    ranks <- make_ranks()
    up <- GSEABase::GeneSetCollection(list(
        make_geneset(high_genes, "a"),
        make_geneset(mid_genes, "b")
    ))
    down <- GSEABase::GeneSetCollection(list(
        make_geneset(low_genes, "a"),
        make_geneset(high_genes, "b")
    ))
    down_rev <- GSEABase::GeneSetCollection(list(
        make_geneset(high_genes, "b"),
        make_geneset(low_genes, "a")
    ))

    combined <- get_scores(ranks, up, down_signatures = down)
    manual <- get_scores(ranks,
                         list(a = high_genes, b = mid_genes)) -
        get_scores(ranks, list(a = low_genes, b = high_genes))

    expect_equal(unname(combined), unname(manual))
    expect_equal(combined, get_scores(ranks, up, down_signatures = down_rev))
})


test_that("GeneSetCollection down_signatures must be a collection", {
    skip_if_not_installed("GSEABase")
    ranks <- make_ranks()
    up <- GSEABase::GeneSetCollection(list(make_geneset(high_genes, "a")))

    expect_error(
        get_scores(ranks, up, down_signatures = list(a = low_genes)),
        "down_signatures must be a"
    )
})

test_that("GeneSetCollection down must pair one-to-one by name", {
    skip_if_not_installed("GSEABase")
    ranks <- make_ranks()
    up <- GSEABase::GeneSetCollection(list(
        make_geneset(high_genes, "a"),
        make_geneset(mid_genes, "b")
    ))

    too_few <- GSEABase::GeneSetCollection(list(make_geneset(low_genes, "a")))
    wrong_names <- GSEABase::GeneSetCollection(list(
        make_geneset(low_genes, "a"),
        make_geneset(low_genes, "c")
    ))

    expect_error(get_scores(ranks, up, down_signatures = too_few),
                 "down_signatures must contain")
    expect_error(get_scores(ranks, up, down_signatures = wrong_names),
                 "down_signatures must contain")
})
