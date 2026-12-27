context("twasWeights")

.sc_makeTwasWeightsRow <- function(
    p = 5L,
    weightStandardized = FALSE,
    weightsDataType = "expression"
) {
    TwasWeightsRow(
        variantIds = sprintf("chr1:%d:A:G", 100L * seq_len(p)),
        weights = rnorm(p),
        weightStandardized = weightStandardized,
        weightsDataType = weightsDataType
    )
}

# ---------------------------------------------------------------------------
# Shared synthetic data generator
# ---------------------------------------------------------------------------
makeData <- function(n = 50, p = 10, seed = 42, add_zero_var_col = FALSE) {
    set.seed(seed)
    X <- matrix(rnorm(n * p), nrow = n, ncol = p)
    colnames(X) <- sprintf("chr1:%d:A:G", 100L * seq_len(p))
    rownames(X) <- paste0("sample_", seq_len(n))

    beta <- rep(0, p)
    beta[1:3] <- c(1.5, -0.8, 0.5)
    noise <- rnorm(n, sd = 0.5)
    Y <- X %*% beta + noise
    Y <- matrix(Y, ncol = 1)
    colnames(Y) <- "outcome_1"
    rownames(Y) <- rownames(X)

    if (add_zero_var_col) {
        # Append a constant column (zero variance)
        X <- cbind(X, zero_var = rep(7, n))
        colnames(X)[p + 1] <- "chr1:9900:A:G"
    }

    list(X = X, Y = Y, beta = beta)
}

makeFakeSusieFit <- function(p = 10, maxNumSingleEffects = 3, inf = FALSE) {
    fit <- list(
        alpha = matrix(1 / p, nrow = maxNumSingleEffects, ncol = p),
        mu = matrix(0, nrow = maxNumSingleEffects, ncol = p),
        lbf_variable = matrix(0, nrow = maxNumSingleEffects, ncol = p),
        X_column_scale_factors = rep(1, p),
        pip = rep(0.1, p),
        V = rep(0.5, maxNumSingleEffects),
        sets = list(cs = NULL, purity = NULL)
    )
    if (inf) {
        fit$theta <- rep(0, p)
    }
    fit
}

mockSusie <- function(...) {
    args <- list(...)
    L <- if (is.null(args$L)) 3 else args$L
    makeFakeSusieFit(
        ncol(args$X),
        maxNumSingleEffects = L,
        inf = identical(args$unmappable_effects, "inf")
    )
}

# Test helper: fetch the weights matrix for a given method token from a
# TwasWeights collection. Accepts either the short token ("lasso") or the
# legacy suffixed name ("lassoWeights" / "lasso_weights"). Single-outcome
# entries store a bare numeric vector internally (drop()'d from the
# learnTwasWeights matrix); promote those back to a 1-column matrix here
# so test assertions on nrow/ncol/rownames keep working.
.weightsByMethod <- function(tw, method) {
    shortName <- pecotmr:::.twasMethodToken(sub("_?[Ww]eights$", "", method))
    cells <- pecotmr:::.twasCells(tw)
    idx <- which(cells$method == shortName)
    if (length(idx) == 0L) {
        return(NULL)
    }
    # One (gene, method) cell, read through the collection's accessors.
    sel <- list(
        studyName = cells$study[[idx[[1L]]]],
        context = cells$context[[idx[[1L]]]],
        trait = cells$trait[[idx[[1L]]]],
        method = shortName
    )
    w <- exec(weights, tw, !!!sel)
    vids <- exec(variantIds, tw, !!!sel)
    if (is.numeric(w) && is.null(dim(w))) {
        nm <- names(w)
        if (is.null(nm) && length(vids) == length(w)) {
            nm <- vids
        }
        w <- matrix(w, ncol = 1L, dimnames = list(nm, NULL))
    }
    w
}

# ===========================================================================
#
#  .twasMethodLookup
#
# ===========================================================================

# Simulate a small (X, Y) pair. Local to this file: it was a helper-*.R
# shared with the causal-inference tests, which never adopted it.
generateXY <- function(
    seed = 1,
    numSamples = 10,
    numFeatures = 10,
    xRownames = TRUE,
    yRownames = TRUE
) {
    set.seed(seed)
    X <- scale(
        matrix(rnorm(numSamples * numFeatures), nrow = numSamples),
        center = TRUE,
        scale = TRUE
    )

    if (xRownames) {
        rownames(X) <- paste0("sample", seq_len(numSamples))
    } else {
        rownames(X) <- NULL
    }

    beta <- rep(0, numFeatures)
    beta[1:4] <- 1
    y <- X %*% beta + rnorm(numSamples)
    y <- matrix(y, nrow = numSamples, ncol = 1)
    if (yRownames) {
        rownames(y) <- paste0("sample", seq_len(numSamples))
    } else {
        rownames(y) <- NULL
    }
    colnames(y) <- c("Outcome")

    return(list(X = X, Y = y))
}

test_that(".twasMethodLookup: 'default' (10) and 'fastDefault' (8) presets", {
    fastDefault <- c(
        "susie_weights",
        "susie_inf_weights",
        "mrash_weights",
        "enet_weights",
        "lasso_weights",
        "mcp_weights",
        "scad_weights",
        "l0learn_weights"
    )
    presets <- list(
        default = c(fastDefault, "bayes_r_weights", "bayes_c_weights"),
        fastDefault = fastDefault
    )
    for (preset in names(presets)) {
        expect_equal(
            sort(names(pecotmr:::.twasMethodLookup(preset))),
            sort(presets[[preset]]),
            info = preset
        )
    }
})

test_that(".twasMethodLookup: custom vector of short names", {
    result <- pecotmr:::.twasMethodLookup(c("susie", "enet", "dprVb"))
    expect_equal(
        sort(names(result)),
        sort(c("susie_weights", "enet_weights", "dpr_vb_weights"))
    )
})

test_that(".twasMethodLookup: unknown method produces error", {
    expect_error(
        pecotmr:::.twasMethodLookup(c("susie", "nonexistent_method")),
        "unknown method token"
    )
})

test_that(".twasMethodLookup: default args are set for mrash, not susie", {
    result <- pecotmr:::.twasMethodLookup("fastDefault")
    # susie carries NO fitting defaults: susieWeights extracts from a supplied
    # fit and never runs susie, so `refine` / `L` would have nothing to
    # configure.
    expect_length(result$susie_weights, 0L)
    # mrash keeps mr.ash's own prior grid, so only the iteration cap is set.
    expect_named(result$mrash_weights, "max.iter")
    expect_equal(result$mrash_weights$max.iter, 100)
})

test_that(".twasMethodLookup: methods with no special args get empty list", {
    result <- pecotmr:::.twasMethodLookup(c("enet", "lasso"))
    expect_equal(length(result$enet_weights), 0L)
    expect_equal(length(result$lasso_weights), 0L)
})

test_that(".twasMethodLookup: all DPR variants can coexist", {
    result <- pecotmr:::.twasMethodLookup(c(
        "dprVb",
        "dprGibbs",
        "dprAdaptiveGibbs"
    ))
    expect_equal(
        sort(names(result)),
        sort(c(
            "dpr_vb_weights",
            "dpr_gibbs_weights",
            "dpr_adaptive_gibbs_weights"
        ))
    )
})

# ===========================================================================
#
#  twasPredict
#
# ===========================================================================

test_that("twasPredict: multiple weight methods in list", {
    d <- makeData(n = 20, p = 5)
    w1 <- matrix(c(1, 0, 0, 0, 0), ncol = 1)
    w2 <- matrix(c(0, 0, 0, 0, 1), ncol = 1)
    wl <- list(method_a_weights = w1, method_b_weights = w2)

    res <- twasPredict(d$X, wl)

    expect_length(res, 2)
    expect_equal(res[["method_a_predicted"]], d$X %*% w1)
    expect_equal(res[["method_b_predicted"]], d$X %*% w2)
})

test_that("twasPredict: names without _weights suffix are kept unchanged", {
    wl <- list(custom_method = matrix(1, nrow = 2, ncol = 1))
    X <- matrix(1:4, nrow = 2, ncol = 2)
    res <- twasPredict(X, wl)

    # gsub("_weights", "_predicted", "custom_method") == "custom_method"
    expect_equal(names(res), "custom_method")
})

test_that("twasPredict: multi-column weights give multi-column predictions", {
    set.seed(42)
    n <- 15
    p <- 5
    X <- matrix(rnorm(n * p), nrow = n, ncol = p)
    W <- matrix(rnorm(p * 3), nrow = p, ncol = 3)
    wl <- list(multi_weights = W)
    res <- twasPredict(X, wl)

    expect_equal(ncol(res[["multi_predicted"]]), 3)
    expect_equal(res[["multi_predicted"]], X %*% W)
})

# ===========================================================================
#
#  learnTwasWeights  (input validation and basic behavior)
#
# ===========================================================================

test_that("learnTwasWeights: X must be a matrix", {
    d <- makeData()
    expect_error(
        learnTwasWeights(as.data.frame(d$X), d$Y, weightMethods = list()),
        "X.*Must be of type 'matrix'"
    )
})

test_that("learnTwasWeights: Y must be a matrix or vector", {
    d <- makeData()
    # In R, is.vector(list(...)) returns TRUE, so a list passes the initial
    # type check and gets converted via matrix(). The resulting matrix has
    # 1 row which mismatches X's 50 rows, triggering the row count error.
    expect_error(
        learnTwasWeights(d$X, list(d$Y), weightMethods = list()),
        "One of the following must apply"
    )
})

test_that("learnTwasWeights: Y as vector gets converted to matrix internally", {
    d <- makeData()
    y_vec <- as.numeric(d$Y)

    # Mock lassoWeights (an existing package function) to return trivial weights
    local_mocked_bindings(
        lassoWeights = function(X, y, ...) rep(0, ncol(X))
    )
    result <- learnTwasWeights(
        d$X,
        y_vec,
        weightMethods = list(lasso_weights = list())
    )
    expect_true(is(result, "TwasWeights"))
    expect_equal(length(methodNames(result)), 1)
    expect_equal(nrow(.weightsByMethod(result, "lassoWeights")), ncol(d$X))
    # Weight vector length must equal number of predictors and be numeric/finite
    w <- .weightsByMethod(result, "lassoWeights")[, 1]
    expect_equal(length(w), ncol(d$X))
    expect_true(is.numeric(w))
    expect_true(all(is.finite(w)))
})

test_that("learnTwasWeights: mismatched row counts error", {
    d <- makeData(n = 50, p = 10)
    Y_short <- d$Y[1:30, , drop = FALSE]
    expect_error(
        learnTwasWeights(d$X, Y_short, weightMethods = list()),
        "Y.*Must have exactly 50 rows"
    )
})

test_that("learnTwasWeights: character weightMethods input is accepted", {
    d <- makeData()
    local_mocked_bindings(
        lassoWeights = function(X, y, ...) rep(0, ncol(X))
    )
    # Short name should be resolved via .twasMethodLookup
    result <- learnTwasWeights(d$X, d$Y, weightMethods = c("lasso"))
    expect_true(is(result, "TwasWeights"))
    expect_equal(methodNames(result), "lasso")
})

test_that("learnTwasWeights fits sparsevb, its options from a plain list", {
    skip_if_not_installed("sparsevb")
    d <- makeData()
    result <- learnTwasWeights(
        d$X,
        d$Y,
        weightMethods = list(sparsevb_weights = list(slab = "gaussian"))
    )
    expect_equal(methodNames(result), "sparsevb")
    w <- .weightsByMethod(result, "sparsevbWeights")
    expect_equal(dim(w), c(ncol(d$X), 1L))
    expect_setequal(order(-abs(w[, 1]))[1:3], 1:3)
})

test_that("an outcome missing on some samples is fitted on the rest alone", {
    skip_if_not_installed("glmnet")
    # Two studies stacked as a group across studies: the second lacks the
    # last variant (zeros in its rows), and each outcome is observed on its
    # own study's samples.
    a <- makeData(n = 60, p = 6, seed = 1)
    b <- makeData(n = 60, p = 6, seed = 2)
    rownames(b$X) <- rownames(b$Y) <- paste0("b_", seq_len(60))
    b$X[, 6] <- 0
    X <- rbind(a$X, b$X)
    Y <- cbind(
        c(a$Y[, 1], rep(NA, 60)),
        c(rep(NA, 60), b$Y[, 1])
    )
    rownames(Y) <- rownames(X)
    fit <- function(X, Y) {
        .weightsByMethod(
            learnTwasWeights(X, Y, weightMethods = "lasso", seed = 5L),
            "lassoWeights"
        )
    }
    together <- fit(X, Y[, 1L, drop = FALSE])
    expect_equal(together[, 1L], fit(a$X, a$Y)[, 1L])
    second <- fit(X, Y[, 2L, drop = FALSE])
    expect_equal(unname(second[6L, 1L]), 0)
    expect_equal(
        unname(second[1:5, 1L]),
        unname(fit(b$X[, 1:5], b$Y)[, 1L])
    )
})

test_that("learnTwasWeights: zero-variance columns are filtered, weighted 0", {
    d <- makeData(n = 50, p = 10, add_zero_var_col = TRUE)
    p_with_extra <- ncol(d$X) # 11 columns, last is zero-var

    local_mocked_bindings(
        lassoWeights = function(X, y, ...) {
            # After filtering, the zero-var column should be removed
            # So ncol(X) should be p (10), not p+1 (11)
            rep(1, ncol(X))
        }
    )
    result <- learnTwasWeights(
        d$X,
        d$Y,
        weightMethods = list(lasso_weights = list())
    )

    # The returned weight matrix should have rows equal to total columns
    # (including zero-var)
    expect_equal(nrow(.weightsByMethod(result, "lassoWeights")), p_with_extra)
    # The zero-var column weight should be 0 (padded back)
    expect_equal(
        unname(.weightsByMethod(result, "lassoWeights")["chr1:9900:A:G", 1]),
        0
    )
})

test_that("learnTwasWeights: weights are ncol(X) x ncol(Y), rows named by X", {
    d <- makeData()
    local_mocked_bindings(
        enetWeights = function(X, y, ...) rep(0.1, ncol(X))
    )
    result <- learnTwasWeights(
        d$X,
        d$Y,
        weightMethods = list(enetWeights = list())
    )
    expect_equal(
        dim(.weightsByMethod(result, "enetWeights")),
        c(ncol(d$X), ncol(d$Y))
    )
    expect_equal(
        rownames(.weightsByMethod(result, "enetWeights")),
        colnames(d$X)
    )
})

test_that("learnTwasWeights: multiple methods return one entry per method", {
    d <- makeData()
    local_mocked_bindings(
        lassoWeights = function(X, y, ...) rep(0.1, ncol(X)),
        enetWeights = function(X, y, ...) rep(0.2, ncol(X))
    )
    result <- learnTwasWeights(
        d$X,
        d$Y,
        weightMethods = list(lasso_weights = list(), enetWeights = list())
    )
    expect_equal(length(methodNames(result)), 2)
    expect_true("lasso" %in% methodNames(result))
    expect_true("enet" %in% methodNames(result))
})

# ===========================================================================
#
#  learnTwasWeights with real glmnet (lasso/enet)
#
# ===========================================================================

test_that("learnTwasWeights: lasso and enet fit p x 1 weights with glmnet", {
    skip_if_not_installed("glmnet")
    d <- makeData(n = 50, p = 10)
    # One snake_case and one camelCase key: both spellings resolve.
    keys <- c(lasso = "lasso_weights", enet = "enetWeights")
    for (method in names(keys)) {
        result <- learnTwasWeights(
            d$X,
            d$Y,
            weightMethods = set_names(list(list()), keys[[method]])
        )
        w <- .weightsByMethod(result, method)
        expect_true(is(result, "TwasWeights"), info = method)
        expect_equal(methodNames(result), method, info = method)
        expect_equal(dim(w), c(ncol(d$X), 1L), info = method)
        # At least some weights should be non-zero for this strong signal
        expect_true(any(w != 0), info = method)
    }
})

# ===========================================================================
#
#  twasWeightsCv  (input validation)
#
# ===========================================================================

test_that("twasWeightsCv: NULL methods return only a well-formed partition", {
    d <- makeData()
    result <- twasWeightsCv(d$X, d$Y, fold = 5, weightMethods = NULL)
    expect_equal(names(result), "samplePartition")
    sp <- result$samplePartition

    expect_true(is.data.frame(sp))
    expect_true("Sample" %in% colnames(sp))
    expect_true("Fold" %in% colnames(sp))
    expect_equal(nrow(sp), nrow(d$X))
    expect_equal(length(unique(sp$Fold)), 5)
    # All sample names should appear
    expect_true(all(rownames(d$X) %in% sp$Sample))
})

test_that("twasWeightsCv: character weightMethods are accepted", {
    d <- makeData()
    local_mocked_bindings(
        lassoWeights = function(X, y, ...) rep(0, ncol(X))
    )
    set.seed(42)
    result <- twasWeightsCv(
        d$X,
        d$Y,
        fold = 2,
        weightMethods = c("lasso")
    )
    expect_true(is.list(result))
    expect_true("prediction" %in% names(result))
})

# ---------------------------------------------------------------------------
# CV with real lassoWeights (integration test)
# ---------------------------------------------------------------------------

test_that("twasWeightsCv with lassoWeights gives the metrics' structure", {
    skip_if_not_installed("glmnet")
    d <- makeData(n = 50, p = 10)

    set.seed(123)
    result <- twasWeightsCv(
        d$X,
        d$Y,
        fold = 3,
        weightMethods = list(lasso_weights = list())
    )

    # Structure checks
    expect_true(is.list(result))
    expect_true("samplePartition" %in% names(result))
    expect_true("prediction" %in% names(result))
    expect_true("performance" %in% names(result))
    expect_true("timeElapsed" %in% names(result))

    # Prediction name transformation
    expect_equal(names(result$prediction), "lasso_predicted")

    # Prediction dimensions should match Y
    pred <- result$prediction[["lasso_predicted"]]
    expect_equal(dim(pred), dim(d$Y))

    # Performance table structure
    perf <- result$performance[["lasso_performance"]]
    expect_true(is.matrix(perf))
    expect_equal(
        colnames(perf),
        c("corr", "rsq", "adj_rsq", "pval", "RMSE", "MAE")
    )
    expect_equal(nrow(perf), ncol(d$Y))

    # With strong signal, correlation should be positive
    expect_true(perf[1, "corr"] > 0)
})

test_that("twasWeightsCv: multiple real methods produce per-method metrics", {
    skip_if_not_installed("glmnet")
    d <- makeData(n = 50, p = 10)

    set.seed(99)
    result <- twasWeightsCv(
        d$X,
        d$Y,
        fold = 3,
        weightMethods = list(
            lassoWeights = list(),
            enetWeights = list()
        )
    )

    expect_equal(length(result$prediction), 2)
    expect_equal(length(result$performance), 2)
    expect_true("lasso_predicted" %in% names(result$prediction))
    expect_true("enet_predicted" %in% names(result$prediction))
    expect_true("lasso_performance" %in% names(result$performance))
    expect_true("enet_performance" %in% names(result$performance))
})

# ===========================================================================
#
#  twasWeightsCv: multivariate Y
#
# ===========================================================================

test_that("twasWeightsCv: multivariate Y with multiple columns", {
    d <- makeData(n = 50, p = 10)
    # Create multi-column Y
    set.seed(42)
    Y_multi <- cbind(
        d$Y,
        d$X %*% c(0, 0, 0, 0, 0, 1, -1, 0, 0, 0) + rnorm(50, sd = 0.5)
    )
    colnames(Y_multi) <- c("outcome_1", "outcome_2")
    rownames(Y_multi) <- rownames(d$X)

    local_mocked_bindings(
        lassoWeights = function(X, y, ...) rep(0.1, ncol(X))
    )
    set.seed(42)
    result <- twasWeightsCv(
        d$X,
        Y_multi,
        fold = 2,
        weightMethods = list(lasso_weights = list())
    )

    pred <- result$prediction[["lasso_predicted"]]
    expect_equal(ncol(pred), 2)
    expect_equal(nrow(pred), 50)

    perf <- result$performance[["lasso_performance"]]
    expect_equal(nrow(perf), 2)
    expect_equal(rownames(perf), c("outcome_1", "outcome_2"))
})

# ===========================================================================
#
#  learnTwasWeights with supplied SuSiE fits; twasWeightsCv plumbing
#
# ===========================================================================

test_that("learnTwasWeights resolves fits under camelCase method names", {
    # `susieWeights` and `susie_weights` name the same method; a fit supplied
    # for one spelling must land on the other's arguments too.
    d <- makeData(n = 50, p = 10)
    seen <- NULL
    local_mocked_bindings(
        susieWeights = function(X, y, susieFit = NULL, ...) {
            seen <<- susieFit
            rep(0, ncol(X))
        }
    )
    learnTwasWeights(
        d$X,
        as.numeric(d$Y),
        weightMethods = list(susie_weights = list()),
        fittedModels = list(
            susie = makeFakeSusieFit(p = 10, maxNumSingleEffects = 5)
        )
    )
    expect_true("susie" %in% class(seen))
})


test_that("learnTwasWeights runs susie + susieInf from supplied fits", {
    d <- makeData(n = 50, p = 10)
    local_mocked_bindings(
        susieInfWeights = function(X, y, ...) rep(0, ncol(X)),
        susieWeights = function(X, y, ...) rep(0, ncol(X))
    )
    result <- learnTwasWeights(
        d$X,
        as.numeric(d$Y),
        weightMethods = list(
            susie_weights = list(),
            susie_inf_weights = list()
        ),
        fittedModels = list(
            susie = makeFakeSusieFit(p = 10, maxNumSingleEffects = 5),
            susieInf = makeFakeSusieFit(
                p = 10,
                maxNumSingleEffects = 7,
                inf = TRUE
            )
        )
    )
    # One spelling per method: learnTwasWeights' snake_case label becomes
    # the camelCase token.
    expect_equal(methodNames(result), c("susie", "susieInf"))
})


test_that("twasWeightsCv: NA in Y drops those samples from the metrics", {
    set.seed(42)
    n <- 30
    p <- 5
    X <- matrix(rnorm(n * p), nrow = n, ncol = p)
    colnames(X) <- sprintf("chr1:%d:A:G", 100L * seq_len(p))
    rownames(X) <- paste0("s", seq_len(n))
    Y <- matrix(rnorm(n), ncol = 1)
    rownames(Y) <- rownames(X)
    colnames(Y) <- "outcome"
    Y[c(3, 11, 17), 1] <- NA # introduce NAs

    # Mock to return non-zero (so prediction has nonzero variance and lm_fit
    # runs)
    local_mocked_bindings(
        lassoWeights = function(X, y, ...) {
            w <- rep(0, ncol(X))
            w[1] <- 0.5
            w
        }
    )
    set.seed(42)
    result <- twasWeightsCv(
        X,
        Y,
        fold = 2,
        weightMethods = list(lasso_weights = list())
    )
    perf <- result$performance[["lasso_performance"]]
    # NA-removal branch ran; metrics should be finite (not all-NA)
    expect_true(is.finite(perf[1, "rsq"]))
})

test_that("twasWeightsCv: dataDrivenPriorMatricesCv is plumbed through", {
    set.seed(42)
    n <- 20
    p <- 4
    X <- matrix(rnorm(n * p), nrow = n)
    colnames(X) <- sprintf("chr1:%d:A:G", 100L * seq_len(p))
    rownames(X) <- paste0("s", seq_len(n))
    Y <- matrix(rnorm(n * 2), nrow = n)
    colnames(Y) <- c("y1", "y2")
    rownames(Y) <- rownames(X)

    local_mocked_bindings(
        mrmashWeights = function(X, Y, dataDrivenPriorMatrices, ...) {
            matrix(dataDrivenPriorMatrices[1], ncol(X), ncol(Y))
        },
        .package = "pecotmr"
    )
    labels <- rep(1:2, each = 10)
    run <- function(folds, priors) {
        cv <- twasWeightsCv(
            X, Y, samplePartitions = data.frame(Sample = rownames(X), Fold = folds),
            weightMethods = "mrmash", dataDrivenPriorMatricesCv = priors, verbose = 0
        )
        cv$prediction$mrmash_predicted[, 1]
    }
    priors <- list(diag(2), 2 * diag(2))
    expected <- labels * rowSums(X)
    expect_equal(run(labels, priors), expected)
    expect_equal(run(factor(labels, levels = 2:1), priors), expected)
    named <- set_names(rev(priors), c("B", "A"))
    expect_equal(run(LETTERS[labels], named), expected)
    expect_error(run(LETTERS[labels], priors), "Missing mr.mash prior")
})

# ===========================================================================
# learnTwasWeights: a fit with extra rows is cut back to the fitted variants
# ===========================================================================

test_that("learnTwasWeights: mr.mash rows beyond X's variants are dropped", {
    set.seed(42)
    n <- 20
    p <- 5
    X <- matrix(rnorm(n * p), nrow = n, ncol = p)
    # all columns valid (no zero variance)
    colnames(X) <- sprintf("chr1:%d:A:G", 100L * seq_len(p))
    Y <- matrix(rnorm(n * 2), nrow = n, ncol = 2)
    colnames(Y) <- c("y1", "y2")

    local_mocked_bindings(
        mrmashWeights = function(X, Y, ...) {
            # Return more rows than the p fitted variants, so the result is
            # subset back to those variants' names.
            extra_rows <- p + 2
            m <- matrix(
                seq_len(extra_rows * ncol(Y)),
                nrow = extra_rows,
                ncol = ncol(Y)
            )
            rownames(m) <- c(
                sprintf("chr1:%d:A:G", 100L * seq_len(p)),
                "extra1",
                "extra2"
            )
            colnames(m) <- colnames(Y)
            m
        }
    )
    result <- learnTwasWeights(
        X,
        Y,
        weightMethods = list(mrmashWeights = list())
    )
    # Restricted to the p fitted variants -> shape p x ncol(Y)
    expect_equal(nrow(.weightsByMethod(result, "mrmashWeights")), p)
    expect_equal(ncol(.weightsByMethod(result, "mrmashWeights")), 2)
    expect_equal(
        rownames(.weightsByMethod(result, "mrmashWeights")),
        sprintf("chr1:%d:A:G", 100L * seq_len(p))
    )
})

test_that("learnTwasWeights: a multivariate fit gives a constant variant 0", {
    # The method fits the variants that vary; a constant one takes weight 0
    # instead of failing to match the fit's rows.
    d <- makeData(n = 20, p = 4, add_zero_var_col = TRUE)
    Y <- cbind(d$Y, outcome_2 = rnorm(20))
    local_mocked_bindings(
        mrmashWeights = function(X, Y, ...) {
            matrix(
                1,
                nrow = ncol(X),
                ncol = ncol(Y),
                dimnames = list(colnames(X), colnames(Y))
            )
        }
    )
    w <- .weightsByMethod(
        learnTwasWeights(
            d$X,
            Y,
            weightMethods = list(mrmashWeights = list())
        ),
        "mrmashWeights"
    )
    expect_equal(rownames(w), colnames(d$X))
    expect_equal(unname(w), matrix(c(1, 1, 1, 1, 0), 5L, 2L))
})

test_that("learnTwasWeights: a joint fit with no varying variant says why", {
    d <- makeData(n = 20, p = 3)
    X <- matrix(7, 20L, 3L, dimnames = dimnames(d$X))
    Y <- cbind(d$Y, outcome_2 = rnorm(20))
    local_mocked_bindings(
        mrmashWeights = function(X, Y, ...) {
            matrix(0, nrow = ncol(X), ncol = ncol(Y))
        }
    )
    expect_error(
        learnTwasWeights(X, Y, weightMethods = list(mrmashWeights = list())),
        "no variant varies across the 20 sample(s)",
        fixed = TRUE
    )
})

# ===========================================================================
# Tests migrated from test_twas.R (twasWeightsCv, learnTwasWeights, twasPredict)
# ===========================================================================

test_that("twasWeightsCv is reproducible with seed", {
    sim <- generateXY(seed = 1)
    X <- sim$X
    y <- sim$Y
    local_mocked_bindings(
        enetWeights = function(X, y, ...) rnorm(ncol(X)),
        glmnetWeights = function(X, y, ...) runif(ncol(X))
    )
    # Non-SuSiE methods: this test is about the seeded fold partition, and a
    # SuSiE-family token now requires per-fold fits it has no reason to carry.
    weight_methods_test <- list(enetWeights = list(), glmnetWeights = list())
    set.seed(1)
    result_seed1 <- twasWeightsCv(
        X,
        y,
        fold = 2,
        weightMethods = weight_methods_test
    )
    set.seed(1)
    result_seed2 <- twasWeightsCv(
        X,
        y,
        fold = 2,
        weightMethods = weight_methods_test
    )
    expect_equal(result_seed1$samplePartition, result_seed2$samplePartition)
})


test_that("twasWeightsCv handles errors appropriately", {
    sim <- generateXY(seed = 1)
    X <- sim$X
    y <- sim$Y
    # fold defaults to NULL, so this is also the call that omits it.
    expect_error(twasWeightsCv(X, y, fold = NULL), "fold.*samplePartitions")
    expect_error(
        twasWeightsCv(X, y, fold = "invalid"),
        "Must be of type 'count'"
    )
    expect_error(twasWeightsCv(X, y, fold = -1), "Must be >= 1")
    expect_error(twasWeightsCv(2, y, fold = 2), "Must be of type 'matrix'")
    expect_error(twasWeightsCv(X, 2, fold = 2), "Y.*Must have exactly 10 rows")
})


test_that("learnTwasWeights handles errors appropriately", {
    sim <- generateXY(seed = 1)
    expect_error(
        learnTwasWeights(sim$X, sim$Y),
        "weightMethods.*is missing"
    )
})

# ===========================================================================
# twasPredict: vector weights
# ===========================================================================

test_that("twasPredict multiplies X by weights", {
    X <- matrix(c(1, 2, 3, 4, 5, 6), nrow = 3, ncol = 2)
    weights_list <- list(method1_weights = c(0.5, -0.5))
    result <- twasPredict(X, weights_list)
    expect_length(result, 1)
    expect_equal(names(result), "method1_predicted")
    expected <- X %*% c(0.5, -0.5)
    expect_equal(result[[1]], expected)
})


test_that("twasPredict handles multiple weight methods", {
    set.seed(42)
    X <- matrix(rnorm(30), nrow = 10, ncol = 3)
    weights_list <- list(
        lassoWeights = c(1, 0, -1),
        enetWeights = c(0.5, 0.3, 0.2),
        susieWeights = c(0, 0, 1)
    )
    result <- twasPredict(X, weights_list)
    expect_length(result, 3)
    expect_equal(
        names(result),
        c("lassoPredicted", "enetPredicted", "susiePredicted")
    )
    # Verify computation for one method
    expect_equal(result$lassoPredicted, X %*% c(1, 0, -1))
})


test_that("twasPredict with single variant", {
    X <- matrix(c(1, 2, 3), nrow = 3, ncol = 1)
    weights_list <- list(single_weights = 2.0)
    result <- twasPredict(X, weights_list)
    expect_equal(as.numeric(result$single_predicted), c(2, 4, 6))
})


# === Tests migrated from test_s4Constructors.R (TwasWeights) ===

test_that("TwasWeights: builds one row per gene, its methods an axis", {
    e1 <- .sc_makeTwasWeightsRow()
    e2 <- .sc_makeTwasWeightsRow()
    tw <- TwasWeights(
        studyName = c("s1", "s1"),
        context = c("c1", "c1"),
        trait = c("t1", "t1"),
        method = c("lasso", "enet"),
        entry = list(e1, e2)
    )
    expect_s4_class(tw, "TwasWeights")
    # One row per gene, its methods an axis.
    expect_equal(nrow(tw), 1L)
    expect_setequal(methodNames(tw), c("lasso", "enet"))
})


test_that("TwasWeights: studyName / contexts / traitNames / methodNames", {
    e <- .sc_makeTwasWeightsRow()
    tw <- TwasWeights(
        studyName = c("s1", "s2"),
        context = c("c1", "c2"),
        trait = c("t1", "t1"),
        method = c("lasso", "lasso"),
        entry = list(e, e)
    )
    expect_setequal(studyName(tw), c("s1", "s2"))
    expect_setequal(contexts(tw), c("c1", "c2"))
    expect_equal(traitNames(tw), "t1")
    expect_equal(methodNames(tw), "lasso")
})


test_that("TwasWeights: rejects two weights for one gene's method", {
    e <- .sc_makeTwasWeightsRow()
    expect_error(
        TwasWeights(
            studyName = c("s1", "s1"),
            context = c("c1", "c1"),
            trait = c("t1", "t1"),
            method = c("lasso", "lasso"),
            entry = list(e, e)
        ),
        "more than one set of weights for one method"
    )
})

test_that("TwasWeights: rejects a gene whose methods span chromosomes", {
    # A gene's row is one element; its methods are one cis fit.
    expect_error(
        TwasWeights(
            studyName = c("s1", "s1"),
            context = c("c1", "c1"),
            trait = c("t1", "t1"),
            method = c("lasso", "enet"),
            entry = list(
                TwasWeightsRow("chr1:100:A:G", 0.1),
                TwasWeightsRow("chr2:100:A:G", 0.2)
            )
        ),
        "more than one chromosome"
    )
})


test_that("TwasWeights: joint columns work the same as on the FMR class", {
    e <- .sc_makeTwasWeightsRow()
    # Univariate lasso at c1 + the c1 slice of an mr.mash joint over (c1, c2).
    tw <- TwasWeights(
        studyName = c("s1", "s1"),
        context = c("c1", "c1"),
        trait = c("t1", "t1"),
        method = c("lasso", "mrmash"),
        entry = list(e, e),
        jointContexts = c(NA_character_, "c1;c2")
    )
    expect_true("jointContexts" %in% pecotmr:::.tupleColumnNames(tw))
    expect_identical(tw$jointContexts, c(NA_character_, "c1;c2"))
    # uniqueness: same (s1, c1, t1, mrmash) tuple from two joint fits over
    # (c1, c2) and (c1, c3) -> distinct rows via jointContexts.
    tw2 <- TwasWeights(
        studyName = c("s1", "s1"),
        context = c("c1", "c1"),
        trait = c("t1", "t1"),
        method = c("mrmash", "mrmash"),
        entry = list(e, e),
        jointContexts = c("c1;c2", "c1;c3")
    )
    expect_equal(nrow(tw2), 2L)
})


test_that("TwasWeights: twasWeights extracts the entry for a tuple", {
    e1 <- .sc_makeTwasWeightsRow()
    e2 <- .sc_makeTwasWeightsRow()
    tw <- TwasWeights(
        studyName = c("s1", "s1"),
        context = c("c1", "c1"),
        trait = c("t1", "t1"),
        method = c("lasso", "enet"),
        entry = list(e1, e2)
    )
    # twasWeights() returns the single-row COLLECTION for that tuple, not a
    # detached entry object, so compare what the row carries.
    picked <- twasWeights(
        tw,
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "enet"
    )
    expect_s4_class(picked, "TwasWeights")
    expect_equal(nrow(picked), 1L)
    expect_equal(methodNames(picked), "enet")
    expect_identical(variantIds(picked), .twrPartsVariantIds(e2))
    expect_equal(unname(weights(picked)), unname(weights(e2)))
    expect_error(twasWeights(tw, "s1", "c1", "t1", "ridge"), "No entry")
})

test_that("TwasWeights: rows are picked by window through subsetting", {
    near <- TwasWeightsRow(
        variantIds = sprintf("chr1:%d:A:G", 100L * (1:4)),
        weights = c(0.1, 0.2, 0.3, 0.4)
    )
    far <- TwasWeightsRow(
        variantIds = sprintf("chr2:%d:A:G", 100L * (1:4)),
        weights = c(0.5, 0.6, 0.7, 0.8)
    )
    tw <- TwasWeights(
        studyName = c("s1", "s1"),
        context = c("c1", "c1"),
        trait = c("t1", "t2"),
        method = c("lasso", "lasso"),
        entry = list(near, far)
    )
    # A window selects rows by subsetting the collection on its rows'
    # analysis windows; the one row left needs no other selector.
    inChr2 <- tw[IRanges::overlapsAny(
        genomicRegion(tw),
        GenomicRanges::GRanges("chr2:150-250")
    )]
    expect_identical(as.character(twasWeights(inChr2)$trait), "t2")
    expect_equal(resolveWeights(inChr2)$weights, c(0.5, 0.6, 0.7, 0.8))
    inChr1 <- tw[IRanges::overlapsAny(
        genomicRegion(tw),
        GenomicRanges::GRanges("chr1:1-1000")
    )]
    expect_equal(unname(weights(inChr1)), c(0.1, 0.2, 0.3, 0.4))
    expect_identical(
        variantIds(inChr1),
        sprintf("chr1:%d:A:G", 100L * (1:4))
    )
    # A window over both rows still needs the tuple to choose between them.
    both <- tw[IRanges::overlapsAny(
        genomicRegion(tw),
        GenomicRanges::GRanges(c("chr1:1-1000", "chr2:1-1000"))
    )]
    expect_error(twasWeights(both), "has 2 entries")
})

# === Tests migrated from test_showMethods.R (TwasWeights) ===

test_that("show.TwasWeights prints entry/study/context/trait/method counts", {
    e <- .sh_makeTwEntry()
    tw <- TwasWeights(
        studyName = c("s1", "s1"),
        context = c("c1", "c2"),
        trait = c("t1", "t1"),
        method = c("lasso", "enet"),
        entry = list(e, e)
    )
    out <- capture.output(show(tw))
    # Two contexts are two genes, each with one method's weights.
    expect_true(any(grepl("TwasWeights: 2 genes, 2 entries", out)))
    expect_true(any(grepl("1 studies.*2 contexts.*1 traits.*2 methods", out)))
})


test_that("show.TwasWeights reports ldReference when present", {
    e <- .sh_makeTwEntry()
    tw <- TwasWeights(
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "lasso",
        entry = list(e),
        ldReference = .sh_makeGenotypeHandle()
    )
    out <- capture.output(show(tw))
    expect_true(any(grepl("LD reference: plink2 @ /tmp/test", out)))
})

# ===========================================================================
#
#  .normalizeCvFolds: fold-spec normalization (direct internal calls)
#
# ===========================================================================

test_that(".normalizeCvFolds: a cvFolds list excludes samplePartition", {
    expect_error(
        pecotmr:::.normalizeCvFolds(
            cvFolds = list(c("s1", "s2"), c("s3", "s4")),
            samplePartition = data.frame(Sample = "s1", Fold = 1)
        ),
        "not both"
    )
})

test_that(".normalizeCvFolds: samplePartition needs Sample and Fold", {
    expect_error(
        pecotmr:::.normalizeCvFolds(samplePartition = data.frame(a = 1, b = 2)),
        "must have columns"
    )
})

test_that(".normalizeCvFolds: a sample assigned to >1 fold errors", {
    sp <- data.frame(
        Sample = c("s1", "s1", "s2"),
        Fold = c(1, 2, 2),
        stringsAsFactors = FALSE
    )
    expect_error(
        pecotmr:::.normalizeCvFolds(samplePartition = sp),
        "more than one fold"
    )
})

test_that(".normalizeCvFolds: unknown sample (vs sampleNames) errors", {
    sp <- data.frame(
        Sample = c("s1", "s99"),
        Fold = c(1, 2),
        stringsAsFactors = FALSE
    )
    expect_error(
        pecotmr:::.normalizeCvFolds(
            samplePartition = sp,
            sampleNames = c("s1", "s2")
        ),
        "unknown sample"
    )
})

test_that(".normalizeCvFolds: uncovered samples error", {
    sp <- data.frame(Sample = "s1", Fold = 1, stringsAsFactors = FALSE)
    expect_error(
        pecotmr:::.normalizeCvFolds(
            samplePartition = sp,
            sampleNames = c("s1", "s2", "s3")
        ),
        "does not cover"
    )
})

test_that(".normalizeCvFolds: valid samplePartition returns df + nFolds", {
    sp <- data.frame(
        Sample = c("s1", "s2", "s3", "s4"),
        Fold = c(1, 1, 2, 2),
        stringsAsFactors = FALSE
    )
    res <- pecotmr:::.normalizeCvFolds(
        samplePartition = sp,
        sampleNames = c("s1", "s2", "s3", "s4")
    )
    expect_equal(res$nFolds, 2L)
    expect_equal(nrow(res$samplePartition), 4L)
    expect_setequal(unique(res$samplePartition$Fold), c(1, 2))
})

test_that(".normalizeCvFolds: list-form requires at least 2 folds", {
    expect_error(
        pecotmr:::.normalizeCvFolds(cvFolds = list(c("s1", "s2"))),
        "at least 2 folds"
    )
})

test_that(".normalizeCvFolds: numeric fold ids require sampleNames", {
    expect_error(
        pecotmr:::.normalizeCvFolds(cvFolds = list(c(1, 2), c(3, 4))),
        "Numeric fold vectors require"
    )
})

test_that(".normalizeCvFolds: numeric fold ids out of range error", {
    expect_error(
        pecotmr:::.normalizeCvFolds(
            cvFolds = list(c(1, 2), c(3, 99)),
            sampleNames = c("s1", "s2", "s3", "s4")
        ),
        "out-of-range"
    )
})

test_that(".normalizeCvFolds: numeric fold ids resolve via sampleNames", {
    res <- pecotmr:::.normalizeCvFolds(
        cvFolds = list(c(1, 2), c(3, 4)),
        sampleNames = c("s1", "s2", "s3", "s4")
    )
    expect_equal(res$nFolds, 2L)
    expect_setequal(res$samplePartition$Sample, c("s1", "s2", "s3", "s4"))
    expect_equal(
        res$samplePartition$Fold[res$samplePartition$Sample == "s1"],
        1
    )
})

test_that(".normalizeCvFolds: character fold-id vectors are used as-is", {
    res <- pecotmr:::.normalizeCvFolds(
        cvFolds = list(c("s1", "s2"), c("s3", "s4")),
        sampleNames = c("s1", "s2", "s3", "s4")
    )
    expect_equal(res$nFolds, 2L)
    expect_equal(nrow(res$samplePartition), 4L)
})

test_that(".normalizeCvFolds: integer cvFolds gives no partition, nFolds k", {
    res <- pecotmr:::.normalizeCvFolds(cvFolds = 5)
    expect_null(res$samplePartition)
    expect_equal(res$nFolds, 5L)
})

test_that(".normalizeCvFolds: a non-integer scalar cvFolds errors", {
    expect_error(
        pecotmr:::.normalizeCvFolds(cvFolds = "not_a_fold_spec"),
        "single integer, a list of fold vectors"
    )
})

# ===========================================================================
#
#  TwasWeights constructor: length-mismatch guards + accessors
#
# ===========================================================================

test_that("TwasWeights: mismatched core-vector lengths error", {
    e <- .sc_makeTwasWeightsRow()
    expect_error(
        TwasWeights(
            studyName = c("s1", "s2"),
            context = "c1",
            trait = "t1",
            method = "lasso",
            entry = list(e)
        ),
        "same length"
    )
})

test_that("TwasWeights: joint* column length must match study", {
    e <- .sc_makeTwasWeightsRow()
    expect_error(
        TwasWeights(
            studyName = "s1",
            context = "c1",
            trait = "t1",
            method = "lasso",
            entry = list(e),
            jointStudies = c("a", "b")
        ),
        "same length as"
    )
})

test_that("TwasWeights row accessors delegate to the entry", {
    e1 <- TwasWeightsRow(
        variantIds = sprintf("chr1:%d:A:G", 100L * (1:4)),
        weights = rnorm(4),
        weightStandardized = TRUE,
        weightsDataType = "expression"
    )
    e2 <- TwasWeightsRow(
        variantIds = sprintf("chr1:%d:A:G", 100L * (1:4)),
        weights = rnorm(4),
        weightStandardized = FALSE,
        weightsDataType = "splicing"
    )
    tw <- TwasWeights(
        studyName = c("s1", "s1"),
        context = c("c1", "c1"),
        trait = c("t1", "t1"),
        method = c("lasso", "enet"),
        entry = list(e1, e2)
    )

    expect_true(weightStandardized(
        tw,
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "lasso"
    ))
    expect_false(weightStandardized(
        tw,
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "enet"
    ))
    expect_equal(
        dataType(
            tw,
            studyName = "s1",
            context = "c1",
            trait = "t1",
            method = "enet"
        ),
        "splicing"
    )
    expect_equal(
        variantIds(
            tw,
            studyName = "s1",
            context = "c1",
            trait = "t1",
            method = "lasso"
        ),
        sprintf("chr1:%d:A:G", 100L * (1:4))
    )
})

test_that("TwasWeights: per-tuple weights/cvResult/methodFits/ldReference", {
    w1 <- rnorm(4)
    e1 <- TwasWeightsRow(
        variantIds = sprintf("chr1:%d:A:G", 100L * (1:4)),
        weights = w1,
        methodFits = list(tag = "fitA"),
        cvResult = list(rsq = 0.42)
    )
    e2 <- TwasWeightsRow(
        variantIds = sprintf("chr1:%d:A:G", 100L * (1:4)),
        weights = rnorm(4)
    )
    tw <- TwasWeights(
        studyName = c("s1", "s1"),
        context = c("c1", "c1"),
        trait = c("t1", "t1"),
        method = c("lasso", "enet"),
        entry = list(e1, e2),
        ldReference = .sh_makeGenotypeHandle()
    )

    expect_equal(
        weights(
            tw,
            studyName = "s1",
            context = "c1",
            trait = "t1",
            method = "lasso"
        ),
        set_names(w1, sprintf("chr1:%d:A:G", 100L * (1:4)))
    )
    expect_equal(
        cvResult(
            tw,
            studyName = "s1",
            context = "c1",
            trait = "t1",
            method = "lasso"
        )$rsq,
        0.42
    )
    expect_equal(
        methodFits(
            tw,
            studyName = "s1",
            context = "c1",
            trait = "t1",
            method = "lasso"
        )$tag,
        "fitA"
    )
    expect_length(ldReference(tw), 1L)
    expect_s4_class(ldReference(tw)[[1L]], "RangedSummarizedExperiment")
})

test_that("TwasWeights: rejects non-TwasWeightsRow rows", {
    expect_error(
        TwasWeights(
            studyName = "s1",
            context = "c1",
            trait = "t1",
            method = "lasso",
            entry = list("not_an_entry")
        ),
        "must be a TWAS-weight row"
    )
})

test_that("TwasWeights: validity does not recurse on key subset (#546)", {
    # Building the tuple-uniqueness key via `object[, keyCols]` preserves the
    # TwasWeights class while dropping the required `entry` column; older
    # S4Vectors revalidates that intermediate and fails with "missing columns".
    e <- .sc_makeTwasWeightsRow(p = 5L)
    res <- TwasWeights(
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "lasso",
        entry = list(e)
    )
    expect_s4_class(res, "TwasWeights")
    expect_true(validObject(res))
})

# ===========================================================================
#
#  .resolveMethodFunction: unresolvable-key fallback
#
# ===========================================================================

test_that(".resolveMethodFunction returns an unresolvable key as it is", {
    expect_equal(
        pecotmr:::.resolveMethodFunction("no_such_fn_xyz"),
        "no_such_fn_xyz"
    )
})

# ===========================================================================
#
#  .prepareSusieWeightMethods: seed susie from a supplied susieInf fit
#
# ===========================================================================

test_that(".prepareSusieWeightMethods puts supplied fits in the method args", {
    infFit <- makeFakeSusieFit(p = 8, maxNumSingleEffects = 3, inf = TRUE)
    susieFit <- makeFakeSusieFit(p = 8, maxNumSingleEffects = 5)

    wm <- pecotmr:::.prepareSusieWeightMethods(
        weightMethods = list(
            susie_weights = list(),
            susie_inf_weights = list(),
            mvsusie_weights = list()
        ),
        fittedModels = list(
            susie = susieFit,
            susieInf = infFit,
            mvsusie = list(coef = matrix(0, 8L, 2L))
        )
    )

    # Each supplied fit is class-tagged and lands on its own method's args.
    # susie's fitting arguments are NOT derived from the inf fit: that
    # prepares a susie fit, which belongs to fineMappingPipeline().
    expect_true("susieInf" %in% class(wm$susie_inf_weights$susieInfFit))
    expect_true("susie" %in% class(wm$susie_weights$susieFit))
    expect_null(wm$susie_weights$model_init)
    # Every token with an adapter is resolved, not susie / susieInf alone:
    # the gate accepted an mvsusie fit in fittedModels that never arrived.
    expect_true("mvsusie" %in% class(wm$mvsusie_weights$mvsusieFit))
})

# ===========================================================================
#
#  twasWeightsCv: no-seed warning + multivariate/univariate fitter branches
#
# ===========================================================================

test_that("twasWeightsCv: warns when no random seed has been set", {
    d <- makeData(n = 20, p = 5)
    # makeData() set a seed; drop it just before the call so the unset-seed
    # branch (verbose>=1) is exercised. The fold sampling creates a fresh
    # .Random.seed afterwards, so later tests are unaffected.
    if (exists(".Random.seed", envir = .GlobalEnv)) {
        rm(".Random.seed", envir = .GlobalEnv)
    }
    expect_message(
        twasWeightsCv(d$X, d$Y, fold = 2, weightMethods = NULL),
        "No seed set"
    )
})

test_that("twasWeightsCv scores a fine-mapping method with its fold weights", {
    # A SuSiE-family method never fine-maps, so each fold is scored with the
    # weights its own fine-mapping fit gave rather than by refitting.
    set.seed(42)
    n <- 24
    p <- 4
    X <- matrix(rnorm(n * p), nrow = n)
    colnames(X) <- sprintf("chr1:%d:A:G", 100L * seq_len(p))
    rownames(X) <- paste0("s", seq_len(n))
    Y <- matrix(rnorm(n), nrow = n, dimnames = list(rownames(X), "y1"))
    sp <- suppressMessages(twasWeightsCv(X, Y, fold = 2))$samplePartition
    fw <- matrix(
        c(1, 0, 0, 0, 0, 1, 0, 0),
        p,
        2L,
        dimnames = list(colnames(X), c("fold_1", "fold_2"))
    )
    attr(fw, "partitionKey") <- pecotmr:::.cvPartitionKey(sp)
    local_mocked_bindings(susieWeights = function(...) abort("refit"))
    out <- suppressMessages(twasWeightsCv(
        X,
        Y,
        samplePartitions = sp,
        weightMethods = list(susie_weights = list()),
        foldWeights = list(susie = fw),
        verbose = 0
    ))
    pred <- out$prediction[["susie_predicted"]]
    held1 <- sp$Sample[sp$Fold == 1L]
    held2 <- sp$Sample[sp$Fold == 2L]
    expect_equal(unname(pred[held1, 1L]), unname(X[held1, 1L]))
    expect_equal(unname(pred[held2, 1L]), unname(X[held2, 2L]))
})

test_that("twasWeightsCv forwards fitRetention to a fitter that takes it", {
    set.seed(42)
    n <- 24
    p <- 4
    X <- matrix(rnorm(n * p), nrow = n)
    colnames(X) <- sprintf("chr1:%d:A:G", 100L * seq_len(p))
    rownames(X) <- paste0("s", seq_len(n))
    Y <- matrix(rnorm(n * 2), nrow = n)
    colnames(Y) <- c("y1", "y2")
    rownames(Y) <- rownames(X)

    captured <- list()
    local_mocked_bindings(
        mrmashWeights = function(X, Y, fitRetention = "none", ...) {
            captured[[length(captured) + 1]] <<-
                list(fitRetention = fitRetention)
            matrix(
                0,
                nrow = ncol(X),
                ncol = ncol(Y),
                dimnames = list(colnames(X), colnames(Y))
            )
        }
    )
    set.seed(1)
    result <- suppressMessages(twasWeightsCv(
        X,
        Y,
        fold = 2,
        weightMethods = list(mrmashWeights = list()),
        fitRetention = "slim"
    ))
    expect_true("foldFits" %in% names(result))
    expect_true(all(map_lgl(
        captured,
        function(a) identical(a$fitRetention, "slim")
    )))
})

test_that("twasWeightsCv runs a univariate fitter unquieted at verbose = 2", {
    d <- makeData(n = 30, p = 6)
    local_mocked_bindings(
        lassoWeights = function(X, y, ...) {
            w <- rep(0, ncol(X))
            w[1] <- 0.3
            w
        }
    )
    set.seed(1)
    result <- suppressMessages(twasWeightsCv(
        d$X,
        d$Y,
        fold = 2,
        weightMethods = list(lasso_weights = list()),
        verbose = 2
    ))
    expect_true("prediction" %in% names(result))
    expect_equal(nrow(result$prediction[["lasso_predicted"]]), nrow(d$X))
})

# ===========================================================================
#
#  learnTwasWeights: fitRetention plumbing + verbose=2 + parallel
#
# ===========================================================================

test_that("learnTwasWeights: multivariate fitter, fitRetention + verbose=2", {
    set.seed(42)
    n <- 24
    p <- 5
    X <- matrix(rnorm(n * p), nrow = n)
    colnames(X) <- sprintf("chr1:%d:A:G", 100L * seq_len(p))
    rownames(X) <- paste0("s", seq_len(n))
    Y <- matrix(rnorm(n * 2), nrow = n)
    colnames(Y) <- c("y1", "y2")

    captured <- list()
    local_mocked_bindings(
        mrmashWeights = function(X, Y, fitRetention = "none", ...) {
            captured[[length(captured) + 1]] <<-
                list(fitRetention = fitRetention)
            matrix(
                0,
                nrow = ncol(X),
                ncol = ncol(Y),
                dimnames = list(colnames(X), colnames(Y))
            )
        }
    )
    result <- suppressMessages(learnTwasWeights(
        X,
        Y,
        weightMethods = list(mrmashWeights = list()),
        fitRetention = "slim",
        verbose = 2
    ))
    expect_true(is(result, "TwasWeights"))
    expect_equal(captured[[1]]$fitRetention, "slim")
})

test_that("a run keeping fits hands its retention to every method", {
    # Every weight method takes fitRetention, so a run that keeps fits passes
    # its level on; one that keeps none leaves the method's own default.
    d <- makeData(n = 30, p = 6)
    run <- function(keep) {
        seen <- NULL
        local_mocked_bindings(
            bayesRWeights = function(X, y, ...) {
                seen <<- list(...)$fitRetention %||% "unset"
                rep(0, ncol(X))
            },
            .env = environment()
        )
        result <- suppressMessages(learnTwasWeights(
            d$X,
            d$Y,
            weightMethods = list(bayesRWeights = list()),
            fitRetention = keep
        ))
        expect_true(is(result, "TwasWeights"))
        seen
    }
    expect_equal(run("slim"), "slim")
    expect_equal(run("none"), "unset")
})

test_that("learnTwasWeights: univariate fitter runs under verbose=2", {
    d <- makeData(n = 30, p = 6)
    local_mocked_bindings(
        lassoWeights = function(X, y, ...) rep(0.2, ncol(X))
    )
    result <- suppressMessages(learnTwasWeights(
        d$X,
        d$Y,
        weightMethods = list(lasso_weights = list()),
        verbose = 2
    ))
    expect_true(is(result, "TwasWeights"))
    expect_equal(nrow(.weightsByMethod(result, "lassoWeights")), ncol(d$X))
})

test_that("learnTwasWeights: parallel weights path (two workers)", {
    skip_on_os("windows")
    d <- makeData(n = 30, p = 6)
    local_mocked_bindings(
        lassoWeights = function(X, y, ...) rep(0.1, ncol(X)),
        enetWeights = function(X, y, ...) rep(0.2, ncol(X))
    )
    result <- suppressMessages(learnTwasWeights(
        d$X,
        d$Y,
        weightMethods = list(lasso_weights = list(), enetWeights = list()),
        BPPARAM = BiocParallel::MulticoreParam(2)
    ))
    expect_true(is(result, "TwasWeights"))
    expect_setequal(methodNames(result), c("lasso", "enet"))
})

# ===========================================================================
#
#  twasPredict: TwasWeights S4-collection path
#
# ===========================================================================

test_that("twasPredict: accepts a TwasWeights S4 collection", {
    set.seed(42)
    p <- 5
    w1 <- rnorm(p)
    w2 <- rnorm(p)
    e1 <- TwasWeightsRow(
        variantIds = sprintf("chr1:%d:A:G", 100L * seq_len(p)),
        weights = w1
    )
    e2 <- TwasWeightsRow(
        variantIds = sprintf("chr1:%d:A:G", 100L * seq_len(p)),
        weights = w2
    )
    tw <- TwasWeights(
        studyName = c("s1", "s1"),
        context = c("c1", "c1"),
        trait = c("t1", "t1"),
        method = c("lasso", "enet"),
        entry = list(e1, e2)
    )

    X <- matrix(rnorm(8 * p), nrow = 8, ncol = p)
    res <- twasPredict(X, tw)
    expect_equal(names(res), c("lasso_predicted", "enet_predicted"))
    expect_equal(res[["lasso_predicted"]], X %*% matrix(w1, ncol = 1))
    expect_equal(res[["enet_predicted"]], X %*% matrix(w2, ncol = 1))
})


# ===========================================================================
# TwasWeights validity and variant identity
# ===========================================================================

test_that("validity names the missing key and payload columns", {
    data(twasWeightsExample)
    bad <- twasWeightsExample
    S4Vectors::mcols(bad)$study <- NULL
    expect_error(
        methods::validObject(bad),
        "missing elements \\{'study'\\}"
    )
    expect_true(methods::validObject(twasWeightsExample))
    bad2 <- twasWeightsExample
    S4Vectors::mcols(bad2)$cvResult <- NULL
    expect_equal(
        pecotmr:::.twasValidateEntries(bad2),
        "missing entry payload columns: cvResult"
    )
})

test_that("an unnamed genotype matrix is refused rather than given fake ids", {
    # A synthetic "variant_<i>" label would not create identity, only defer
    # the failure to wherever the genomic range is needed.
    X <- matrix(1:4, 2L, 2L)
    expect_error(
        pecotmr:::.twasVariantIds(X),
        "the genotype matrix has no colnames"
    )
    colnames(X) <- c("chr1:1:A:G", "chr1:2:C:T")
    expect_equal(pecotmr:::.twasVariantIds(X), c("chr1:1:A:G", "chr1:2:C:T"))
})

test_that(".twasBadColMsg names the offending column and its class", {
    expect_equal(
        as.character(pecotmr:::.twasBadColMsg(
            "study",
            data.frame(study = 1:2)
        )),
        "'study' column must be character (got integer)"
    )
})

test_that("twasWeightsCv: argument guards fire", {
    d <- generateXY(seed = 1)
    base <- list(X = d$X, Y = d$Y, fold = 2, weightMethods = list())
    badPartitions <- list_modify(base, samplePartitions = 1L)
    expect_error(
        exec(twasWeightsCv, !!!badPartitions),
        "samplePartitions.*Must be of type 'data.frame'"
    )
    zeroVariants <- list_modify(base, maxNumVariants = 0)
    expect_error(
        exec(twasWeightsCv, !!!zeroVariants),
        "maxNumVariants.*is not >= 1"
    )
    badBpparam <- list_modify(base, BPPARAM = 2)
    expect_error(
        exec(twasWeightsCv, !!!badBpparam),
        "must be a BiocParallelParam"
    )
    badRetention <- list_modify(base, fitRetention = "sometimes")
    expect_error(
        exec(twasWeightsCv, !!!badRetention),
        "must be one of"
    )
    badSeed <- list_modify(base, seed = "x")
    expect_error(
        exec(twasWeightsCv, !!!badSeed),
        "seed.*Must be of type 'single integerish value'"
    )
    # Inf is the documented "no cap" sentinel and must still be accepted.
    infVariants <- list_modify(base, maxNumVariants = Inf)
    expect_no_error(
        exec(twasWeightsCv, !!!infVariants)
    )
})

test_that("learnTwasWeights: argument guards fire", {
    d <- generateXY(seed = 1)
    base <- list(X = d$X, Y = d$Y, weightMethods = list())
    badStudyName <- list_modify(base, studyName = 1L)
    expect_error(
        exec(learnTwasWeights, !!!badStudyName),
        "studyName.*Must be of type 'string'"
    )
    # Called directly, not via modifyList(): modifyList() DROPS an element
    # whose value is NULL, so the argument would fall back to its default.
    expect_error(
        learnTwasWeights(
            d$X,
            d$Y,
            weightMethods = list(),
            weightStandardized = NULL
        ),
        "weightStandardized.*Must be of type 'logical flag'"
    )
    badDataType <- list_modify(base, weightsDataType = 1L)
    expect_error(
        exec(learnTwasWeights, !!!badDataType),
        "weightsDataType.*Must be of type 'string'"
    )
    badMethods <- list_modify(base, weightMethods = 1L)
    expect_error(
        exec(learnTwasWeights, !!!badMethods),
        "weightMethods.*One of the following must apply"
    )
})

test_that("twasPredict: weightsList must be a list or TwasWeights", {
    expect_error(
        twasPredict(matrix(0, 2, 2), "nope"),
        "weightsList.*One of the following must apply"
    )
})

# ---------------------------------------------------------------------------
# Cross-validating a SuSiE-family method. Those wrappers extract from a
# supplied fit and never fine-map, so CV is only possible when
# fineMappingPipeline's own CV retained each fold's fit.
# ---------------------------------------------------------------------------

test_that("twasWeightsCv cross-validates susie from its fold weights", {
    f <- .twcvFixture
    out <- suppressMessages(twasWeightsCv(
        f$X,
        f$Y,
        samplePartitions = f$slice$samplePartition,
        weightMethods = list(susie_weights = list()),
        foldWeights = list(susie = f$foldWeights),
        verbose = 0
    ))
    # Each fold scored with the weights its own fit gave reproduces the
    # fine-mapping CV's out-of-fold predictions.
    expect_false(anyNA(f$foldWeights))
    expect_equal(
        out$prediction$susie_predicted,
        f$cv$prediction$susie_predicted
    )
    expect_null(out$foldWeights)
})

test_that(".twasFoldWeightsW reads a fold's weights, aligned to its X", {
    f <- pecotmr:::.twasFoldWeightsW
    Xtr <- matrix(0, 3L, 2L, dimnames = list(NULL, c("a", "c")))
    Ytr <- matrix(0, 3L, 2L)
    fw <- matrix(
        1:6,
        3L,
        2L,
        dimnames = list(c("a", "b", "c"), c("fold_1", "fold_2"))
    )
    # The fold's column, on the fold's variants, for every outcome.
    expect_equal(
        f("susie_weights", 2L, Xtr, Ytr, list(susie = fw)),
        matrix(c(4, 6, 4, 6), 2L, 2L, dimnames = list(c("a", "c"), NULL))
    )
    # Not a fine-mapping method, no weights, or no such fold: none given.
    expect_null(f("lasso_weights", 1L, Xtr, Ytr, list(susie = fw)))
    expect_null(f("susie_weights", 1L, Xtr, Ytr, NULL))
    expect_null(f("susie_weights", 3L, Xtr, Ytr, list(susie = fw)))
    # Weights naming no variants cannot be aligned.
    expect_error(
        f("susie_weights", 1L, Xtr, Ytr, list(susie = `rownames<-`(fw, NULL))),
        "do not name their variants"
    )
    # A method with weights of its own per outcome takes them from a third
    # axis, matched to the columns of Y by name.
    fw3 <- array(
        1:12,
        c(3L, 2L, 2L),
        dimnames = list(c("a", "b", "c"), c("fold_1", "fold_2"), c("y1", "y2"))
    )
    Ytr2 <- matrix(0, 3L, 2L, dimnames = list(NULL, c("y2", "y1")))
    expect_equal(
        f("mvsusie_weights", 1L, Xtr, Ytr2, list(mvsusie = fw3)),
        matrix(c(7, 9, 1, 3), 2L, 2L, dimnames = list(c("a", "c"), NULL))
    )
    expect_error(f("susie", 1L, unname(Xtr), Ytr, list(susie = fw)),
                 "X needs variant names")
    expect_error(f("mvsusie", 1L, Xtr, Ytr, list(mvsusie = fw3)),
                 "Y needs outcome names")
    bad <- fw3[, , c(1, 1)]
    expect_error(f("mvsusie", 1L, Xtr, Ytr2, list(mvsusie = bad)), "unique")
    Ytr3 <- matrix(0, 3L, 1L, dimnames = list(NULL, "y3"))
    expect_error(
        f("mvsusie_weights", 1L, Xtr, Ytr3, list(mvsusie = fw3)),
        "no outcome y3"
    )
})

test_that("twasWeightsCv refuses fold weights from a different partition", {
    f <- .twcvFixture
    wm <- list(susie = list())

    # (a) no partition at all: a freshly drawn one would score each fold with
    # a fit that saw its held-out samples.
    expect_error(
        suppressMessages(twasWeightsCv(
            f$X,
            f$Y,
            weightMethods = wm,
            verbose = 0,
            foldWeights = list(susie = f$foldWeights)
        )),
        "needs the fold partition"
    )

    # (b) weights with no fingerprint cannot be shown to match.
    unkeyed <- f$foldWeights
    attr(unkeyed, "partitionKey") <- NULL
    expect_error(
        suppressMessages(twasWeightsCv(
            f$X,
            f$Y,
            weightMethods = wm,
            verbose = 0,
            samplePartitions = f$slice$samplePartition,
            foldWeights = list(susie = unkeyed)
        )),
        "no partition fingerprint"
    )

    incomplete <- f$foldWeights[, -1L, drop = FALSE]
    attr(incomplete, "partitionKey") <- attr(f$foldWeights, "partitionKey")
    expect_error(twasWeightsCv(
        f$X, f$Y, weightMethods = wm, verbose = 0,
        samplePartitions = f$slice$samplePartition,
        foldWeights = list(susie = incomplete)
    ), "weights for every fold")

    # (c) a genuinely different split is caught by the fingerprint. Drawing
    # one needs no fits: with no methods, twasWeightsCv returns just the
    # partition.
    other <- suppressMessages(twasWeightsCv(f$X, f$Y, fold = 3, seed = 77))
    expect_error(
        suppressMessages(twasWeightsCv(
            f$X,
            f$Y,
            weightMethods = wm,
            verbose = 0,
            samplePartitions = other$samplePartition,
            foldWeights = list(susie = f$foldWeights)
        )),
        "trained on a different fold partition"
    )
})

# ---------------------------------------------------------------------------
# Up-front gate: a SuSiE-family method without its fit is refused before any
# fitting work, rather than surfacing from inside the per-fold map.
# ---------------------------------------------------------------------------

test_that("learnTwasWeights refuses a susie token with no fit", {
    skip_if_not_installed("susieR")
    set.seed(11)
    data(eqtlRegionExample)
    X <- eqtlRegionExample$X[, 1:40]
    Y <- matrix(
        eqtlRegionExample$yRes,
        ncol = 1,
        dimnames = list(rownames(X), "t1")
    )
    expect_error(
        suppressMessages(learnTwasWeights(
            X,
            Y,
            weightMethods = list(susie_weights = list()),
            verbose = 0
        )),
        "never run fine-mapping themselves"
    )
    # Only fineMappingPipeline() chains SuSiE-inf and SuSiE.
    expect_error(
        learnTwasWeights(
            X,
            Y,
            weightMethods = list(
                susie_weights = list(),
                susie_inf_weights = list()
            ),
            verbose = 0
        ),
        "susie, susieInf"
    )
    # supplying it through fittedModels satisfies the gate
    fit <- suppressMessages(susieR::susie(X, Y[, 1], L = 5))
    expect_no_error(suppressMessages(learnTwasWeights(
        X,
        Y,
        weightMethods = list(susie_weights = list()),
        fittedModels = list(susie = fit),
        verbose = 0
    )))
    # a method with no fine-mapping adapter is unaffected
    expect_no_error(suppressMessages(learnTwasWeights(
        X,
        Y,
        weightMethods = list(lasso_weights = list()),
        verbose = 0
    )))
})

test_that("learnTwasWeights extracts mvSuSiE weights from a supplied fit", {
    skip_if_not_installed("mvsusieR")
    # Every multivariate method is called with X and Y. The real
    # mvsusieWeights() refused them, which only mocks of it that took X and Y
    # hid, so a joint mvSuSiE fit never reached TWAS.
    set.seed(1)
    ids <- sprintf("chr1:%d:A:G", 100L * (1:3))
    X <- matrix(rbinom(60L, 2L, 0.3), 20L, 3L, dimnames = list(NULL, ids))
    Y <- matrix(rnorm(40L), 20L, 2L, dimnames = list(NULL, c("c1", "c2")))
    coefs <- matrix(
        c(0, 0.5, 0, 0, 0, 0, 0.2, 0),
        nrow = 4L,
        dimnames = list(c("(Intercept)", ids), colnames(Y))
    )
    local_mocked_bindings(
        coef.mvsusie = function(...) coefs,
        .package = "mvsusieR"
    )
    fit <- structure(
        list(pip = set_names(c(0.9, 0.1, 0.8), ids)),
        class = "mvsusie"
    )
    tw <- suppressMessages(learnTwasWeights(
        X,
        Y,
        weightMethods = list(mvsusie_weights = list()),
        fittedModels = list(mvsusie = fit),
        verbose = 0
    ))
    expect_equal(weights(tw), coefs[-1L, ])
})

test_that("twasWeightsCv refuses a susie token with no per-fold weights", {
    f <- .twcvFixture
    expect_error(
        suppressMessages(twasWeightsCv(
            f$X,
            f$Y,
            samplePartitions = f$slice$samplePartition,
            weightMethods = list(susie_weights = list()),
            verbose = 0
        )),
        "never run fine-mapping themselves.*own fit gave"
    )
})

test_that(".twasSusieTokensRequested matches both method spellings", {
    expect_equal(
        pecotmr:::.twasSusieTokensRequested(list(susie = list())),
        "susie"
    )
    expect_equal(
        pecotmr:::.twasSusieTokensRequested(c("mvsusieWeights")),
        "mvsusie"
    )
    expect_length(
        pecotmr:::.twasSusieTokensRequested(list(lasso_weights = list())),
        0L
    )
})

# --- per-token argument chains ----------------------------------------------
#
# The recorded chains in .twasMethodChains() are the basis for checking a
# method's arguments, so they must not drift silently. These tests re-derive
# them by EXECUTION -- tracing which functions a real fit enters -- which is
# how they were established in the first place; reading the sources hides the
# forwarding behind list_modify()/exec() and imported-without-:: calls.

# Traces the pecotmr functions entered while `expr` runs, restricted to the
# ones a chain could name. Returns their names.
.tw_traceChain <- function(expr) {
    ns <- asNamespace("pecotmr")
    watched <- c(
        "glmnetWeights",
        "ncvregWeights",
        "bglrWeights",
        "bayesAlphabetWeights",
        "dprWeights",
        "mrmashWrapper",
        ".penalizedRssWeights",
        ".rssShrinkGridWeights",
        "buildMrmashPriorMatrices",
        "penalizedRss",
        ".penalizedRssPath",
        "lassosumRss",
        "sdpr",
        ".sdprRun",
        "prsCs",
        ".prsCsRun"
    )
    hit <- new.env(parent = emptyenv())
    for (f in watched) {
        ob <- tryCatch(get(f, envir = ns), error = function(e) NULL)
        if (!is.function(ob)) {
            next
        }
        suppressMessages(trace(
            f,
            where = ns,
            print = FALSE,
            tracer = substitute(
                assign(NM, TRUE, envir = HIT),
                list(NM = f, HIT = hit)
            )
        ))
    }
    on.exit(
        for (f in watched) {
            try(suppressMessages(untrace(f, where = ns)), silent = TRUE)
        },
        add = TRUE
    )
    invisible(tryCatch(
        suppressWarnings(suppressMessages(force(expr))),
        error = function(e) NULL
    ))
    # all.names: the internal hops are dot-prefixed and ls() hides those.
    sort(ls(hit, all.names = TRUE))
}

.tw_rssFixture <- function(p = 6L) {
    set.seed(1)
    LD <- diag(p)
    LD[abs(row(LD) - col(LD)) == 1] <- 0.3
    ids <- sprintf("chr1:%d:A:G", 100L * seq_len(p))
    list(
        ldReference = LdMatrix(
            `dimnames<-`(LD, list(ids, ids)),
            nSamples = 500L
        ),
        stat = list(
            b = rnorm(p) * 0.1,
            seb = rep(0.05, p),
            n = rep(500L, p),
            variantNames = ids
        )
    )
}

test_that("the recorded individual-path chains match what a fit enters", {
    skip_if_not_installed("glmnet")
    skip_if_not_installed("ncvreg")
    set.seed(1)
    n <- 60L
    p <- 5L
    X <- matrix(rnorm(n * p), n, p)
    colnames(X) <- sprintf("chr1:%d:A:G", 100L * seq_len(p))
    y <- as.numeric(X %*% rnorm(p) + rnorm(n))
    recorded <- function(tk) {
        setdiff(
            pecotmr:::.twasMethodChainFor(tk, "QtlDataset"),
            c(paste0(tk, "Weights"), "lassoWeights", "enetWeights")
        )
    }
    expect_true(is_in(
        "glmnetWeights",
        .tw_traceChain(lassoWeights(X, y))
    ))
    expect_true(is_in("glmnetWeights", recorded("lasso")))
    expect_true(is_in(
        "ncvregWeights",
        .tw_traceChain(scadWeights(X, y))
    ))
    expect_true(is_in("ncvregWeights", recorded("scad")))
})

test_that("a method's fit across conditions takes its backend's options", {
    ctor <- function(impl, backend = NULL) {
        pecotmr:::.twasImplCtorName(impl, backend)
    }
    expect_equal(ctor(".lassoGroupedWeights"), "GlmnetOptions")
    expect_equal(ctor(".lassoGroupedWeights", "grpreg"), "GrpregOptions")
    expect_equal(ctor(".l0learnGroupedWeights", "abess"), "AbessOptions")
    expect_equal(ctor("mcpWeights"), "NcvregOptions")
    expect_equal(ctor("mcpWeights", "grpreg"), "GrpregOptions")
    chains <- pecotmr:::.twasMethodChainsOf("mcp", "QtlDataset")
    expect_named(chains, c("ncvreg", "grpreg"))
    expect_true(is_in("grpregWeights", chains$grpreg))
    expect_true(is_in(
        "abessWeights",
        pecotmr:::.twasMethodChainsOf("l0learn", "QtlDataset")$abess
    ))
})

test_that("the recorded RSS chains match what a fit enters", {
    fx <- .tw_rssFixture()
    recordedFor <- function(tk) {
        pecotmr:::.twasMethodChainFor(tk, "QtlSumStats")
    }
    # Every pecotmr hop a run entered must be in the recorded chain, and the
    # chain's last pecotmr hop must be one the run entered.
    seen <- .tw_traceChain(scadRssWeights(fx$stat, fx$ldReference))
    expect_true(all(is_in(seen, recordedFor("scad"))))
    expect_true(is_in(".penalizedRssPath", seen))
    expect_true(is_in(".rssShrinkGridWeights", seen))
    seen <- .tw_traceChain(lassosumRssWeights(fx$stat, fx$ldReference))
    expect_true(all(is_in(seen, recordedFor("lasso"))))
    expect_true(is_in(".penalizedRssPath", seen))
    seen <- .tw_traceChain(enetRssWeights(fx$stat, fx$ldReference))
    expect_true(all(is_in(seen, recordedFor("enet"))))
    expect_true(is_in(".penalizedRssPath", seen))
    seen <- .tw_traceChain(ridgeRssWeights(fx$stat, fx$ldReference))
    expect_true(all(is_in(seen, recordedFor("ridge"))))
    expect_true(is_in(".penalizedRssPath", seen))
    prsCsOpts <- PrsCsOptions(nIter = 20, nBurnin = 5, thin = 1)
    seen <- .tw_traceChain(
        prsCsWeights(fx$stat, fx$ldReference, methodArgs = prsCsOpts)
    )
    expect_equal(seen, ".prsCsRun")
    expect_true(is_in(".prsCsRun", recordedFor("prsCs")))
    sdprOpts <- SdprOptions(iter = 20, burn = 5, thin = 1, verbose = FALSE)
    seen <- .tw_traceChain(
        sdprWeights(fx$stat, fx$ldReference, methodArgs = sdprOpts)
    )
    expect_equal(seen, ".sdprRun")
    expect_true(is_in(".sdprRun", recordedFor("dprGibbs")))
})

test_that("an RSS method accepts its own penalty settings and no other's", {
    # The penalty reaches .penalizedRssPath() as the wrapper's record, so
    # every chain shares that hop without taking each other's settings.
    accepted <- function(tk) pecotmr:::.twasChainAccepted(tk, "QtlSumStats")
    # The path settings, the strategy that walks it among them, are every
    # penalized chain's.
    path <- c("lambda", "thr", "maxiter", "strategy")
    l0Only <- c("lambda0", "lambda2", "maxSwaps")
    expect_true(all(is_in(path, accepted("lasso"))))
    expect_false(any(is_in(
        c("alpha", "gamma", "penalty", l0Only, "spec", "label", "method"),
        accepted("lasso")
    )))
    expect_true(all(is_in(c("alpha", path), accepted("enet"))))
    expect_false(any(is_in(c("gamma", l0Only), accepted("enet"))))
    expect_false(any(is_in(c("alpha", "gamma", l0Only), accepted("ridge"))))
    expect_true(all(is_in(c("alpha", "gamma"), accepted("scad"))))
    expect_false(any(is_in(l0Only, accepted("scad"))))
    expect_true(all(is_in(
        c("penalty", "lambda", l0Only),
        accepted("l0learn")
    )))
    expect_false(any(is_in(c("alpha", "gamma"), accepted("l0learn"))))
})

test_that("dprGibbs accepts SDPR's settings across studies", {
    accepted <- pecotmr:::.twasChainAccepted("dprGibbs", "QtlSumStats")
    expect_true(all(is_in(c("sharing", "rho", "M", "iter"), accepted)))
    expect_false(any(is_in(c("bhat", "R"), accepted)))
})

test_that("mr.ash's update order is accepted on both input kinds", {
    for (kind in c("QtlDataset", "QtlSumStats")) {
        expect_true(
            is_in("updateOrder", pecotmr:::.twasChainAccepted("mrash", kind)),
            info = kind
        )
    }
})

test_that("every RSS chain yields a checkable argument set", {
    # The point of the chains: each summary-statistics path ends in one of
    # pecotmr's own solvers, which enumerate their formals, so the RSS side
    # is checkable even where the individual side is not.
    tokens <- c(
        "scad",
        "mcp",
        "l0learn",
        "lasso",
        "enet",
        "ridge",
        "prsCs",
        "dprGibbs"
    )
    for (tk in tokens) {
        expect_false(
            is.null(pecotmr:::.twasChainAccepted(tk, "QtlSumStats")),
            label = paste("accepted set for", tk)
        )
    }
})

test_that("a middle-hop argument is accepted and a typo is not", {
    skip_if_not_installed("mr.mashr")
    # canonicalPriorMatrices belongs to buildMrmashPriorMatrices, in the
    # middle of the mrmash chain -- neither the entry wrapper nor the engine.
    acc <- pecotmr:::.twasChainAccepted("mrmash", "QtlDataset")
    expect_true(is_in("canonicalPriorMatrices", acc))
    expect_true(is_in("max_iter", acc))
    expect_false(is_in("zzz", acc))
})

test_that("per-class checking rejects a name only the other path accepts", {
    skip_if_not_installed("ncvreg")
    # `s` is a formal of the RSS shrinkage grid, not of the individual path.
    sumAcc <- pecotmr:::.twasChainAccepted("scad", "QtlSumStats")
    expect_true(is_in("s", sumAcc))
    expect_error(
        pecotmr:::.twasCheckMethodArgsForInput(
            list(scad = list(zzz = 1)),
            "QtlSumStats"
        ),
        "method 'scad': unknown argument\\(s\\) zzz"
    )
    # The individual path reaches ncvreg, which takes `...`, so nothing can
    # be rejected there.
    expect_silent(
        pecotmr:::.twasCheckMethodArgsForInput(
            list(scad = list(zzz = 1)),
            "QtlDataset"
        )
    )
})

# The exported *Options constructor that method `token` resolves to on input
# path `path`, by name: NA when the method does not run on that path, "?"
# when what it resolves to is not an exported *Options constructor.
takesMethodArgs <- function(token, path) {
    impl <- pecotmr:::.twasMethodImplFor(token, path)
    fn <- get(impl, envir = asNamespace("pecotmr"))
    is_in("methodArgs", names(formals(fn)))
}

optionsCtorName <- function(token, path) {
    ctor <- pecotmr:::.twasMethodCtorFor(token, path)
    if (is.null(ctor)) {
        return(NA_character_)
    }
    exports <- getNamespaceExports("pecotmr")
    candidates <- exports[str_ends(exports, "Options")]
    isCtor <- map_lgl(
        mget(candidates, envir = asNamespace("pecotmr")),
        identical,
        ctor
    )
    if (any(isCtor)) candidates[isCtor][[1L]] else "?"
}

test_that("the TWAS Options registry is derived from each implementation", {
    # It used to be 18 hand-written token -> constructor pairs, which had to
    # restate a pairing the implementation already declares through its own
    # `methodArgs` default. The two paths of one method often reach different
    # packages, so a second table is a second thing to keep in step.
    expect_setequal(
        pecotmr:::.twasConfigurableMethods(),
        names(pecotmr:::.twasMethodCapabilities)
    )
    # Every configurable method resolves, on each path it runs on, to an
    # exported *Options constructor a caller can build its options with. The
    # pairs themselves are pinned in the next test.
    for (path in c("QtlDataset", "QtlSumStats")) {
        toks <- intersect(
            pecotmr:::.twasConfigurableMethods(),
            pecotmr:::.twasMethodsFor(path)
        )
        # An implementation without `methodArgs` takes every setting as its
        # own argument (LDpred2), so it has no constructor to resolve.
        toks <- toks[map_lgl(toks, takesMethodArgs, path = path)]
        ctorNames <- map_chr(toks, optionsCtorName, path = path)
        expect_equal(
            toks[is.na(ctorNames) | ctorNames == "?"],
            character(0),
            info = path
        )
    }
})

test_that("each method's Options constructor is resolved per input path", {
    # The two paths of one method can reach different PACKAGES, which is why
    # one constructor per method was never enough.
    expect_equal(optionsCtorName("lasso", "QtlDataset"), "GlmnetOptions")
    expect_equal(optionsCtorName("lasso", "QtlSumStats"), "LassosumOptions")
    expect_equal(optionsCtorName("mcp", "QtlDataset"), "NcvregOptions")
    expect_equal(optionsCtorName("bayesB", "QtlDataset"), "BglrOptions")
    expect_equal(optionsCtorName("dprGibbs", "QtlSumStats"), "SdprOptions")
    expect_equal(optionsCtorName("mrmash", "QtlSumStats"), "MrmashRssOptions")
    # enet and ridge run on summary statistics through the penalized solver.
    expect_equal(optionsCtorName("enet", "QtlSumStats"), "PenalizedRssOptions")
    expect_equal(optionsCtorName("ridge", "QtlDataset"), "GlmnetOptions")
    # prsCs has no individual implementation; its one constructor is the
    # summary-statistics one.
    expect_equal(optionsCtorName("prsCs", "QtlSumStats"), "PrsCsOptions")
    # The lasso's default engine on summary statistics is pecotmr's, and
    # bigsnpr's takes its own constructor; LDpred2 takes none.
    expect_equal(
        pecotmr:::.twasImplCtorName("lassosumRssWeights", "bigsnpr"),
        "BigsnprOptions"
    )
    expect_null(pecotmr:::.twasMethodCtorFor("ldpred2Auto", "QtlSumStats"))
    expect_true(is_in("ldpred2Grid", pecotmr:::.twasMethodsFor("QtlSumStats")))
    # A method that does not run on a path has no constructor there.
    expect_null(pecotmr:::.twasMethodCtorFor("dprVb", "QtlSumStats"))
    expect_null(pecotmr:::.twasMethodCtorFor("prsCs", "QtlDataset"))
    expect_null(pecotmr:::.twasMethodCtorFor("nosuch", "QtlDataset"))
})

# ===========================================================================
# Lookup and per-fold helpers: the absent-input branches
# ===========================================================================

test_that(".twasMethodListArgs answers an empty list for nothing usable", {
    f <- pecotmr:::.twasMethodListArgs
    expect_equal(f(list()), list())
    # Unnamed entries carry no method to key on.
    expect_equal(f(list(1, 2)), list())
    # Named entries are re-keyed with the _weights suffix dropped.
    expect_named(f(list(lasso_weights = list(a = 1))), "lasso")
})

test_that("name lookups answer NA / NULL when the name resolves to nothing", {
    expect_equal(
        pecotmr:::.twasChainHopFormals("noSuchFunctionAnywhere"),
        NA_character_
    )
    expect_null(pecotmr:::.twasImplCtorName("noSuchImplAnywhere"))
    expect_null(pecotmr:::.twasImplCtorName(NULL))
    # A token no weightMethods name spells has no arguments to look up.
    expect_null(pecotmr:::.twasMethodArgsFor(list(), "susie"))
})

test_that(".twasCanonicalShortName maps a function name back, else passes on", {
    f <- pecotmr:::.twasCanonicalShortName
    map <- c(lassoWeights = "lasso")
    expect_equal(f("lassoWeights", map), "lasso")
    expect_equal(f("lasso", map), "lasso")
    expect_equal(f("unknownThing", map), "unknownThing")
})

test_that(".twasFoldWeightsFor answers NULL when no spelling is present", {
    f <- pecotmr:::.twasFoldWeightsFor
    expect_null(f(NULL, "susie"))
    # A CV payload keyed by something else is not this token's weights.
    expect_null(f(list(somethingElse = list()), "susie"))
})

# ===========================================================================
# metadata, and the variants each row's fits were made on
# ===========================================================================

.tw_ids <- c("chr1:100:A:G", "chr1:200:C:T", "chr1:300:G:A")

# A TwasWeights of one row per payload in `rows`, named r1, r2, ...
.tw_collection <- function(rows, metadata = list()) {
    n <- length(rows)
    TwasWeights(
        studyName = rep("s1", n),
        context = rep("c1", n),
        trait = sprintf("g%d", seq_len(n)),
        method = rep("lasso", n),
        entry = rows,
        metadata = metadata
    )
}

test_that("TwasWeights() keeps the caller's metadata", {
    tw <- .tw_collection(
        list(TwasWeightsRow(.tw_ids, c(0.1, 0.2, 0.3))),
        metadata = list(run = "r1")
    )
    expect_equal(S4Vectors::metadata(tw), list(run = "r1"))
})

# A slim fit's shape: coefficients, and the variants they were fitted on.
.tw_fit <- list(coef = c(0.1, 0.2, 0.3), variantIds = .tw_ids)

# Two LD references over .tw_ids that differ.
.tw_ldPair <- function() {
    R <- diag(3)
    dimnames(R) <- list(.tw_ids, .tw_ids)
    list(LdMatrix(R), LdMatrix(R * 0.9 + 0.1))
}

# A gene's two methods, fitted with `...`.
.tw_twoMethods <- function(...) {
    row <- TwasWeightsRow(.tw_ids, c(0.1, 0.2, 0.3))
    TwasWeights(
        studyName = c("s1", "s1"),
        context = c("c1", "c1"),
        trait = c("g1", "g1"),
        method = c("lasso", "enet"),
        entry = list(row, row),
        ...
    )
}

.tw_dropFirst <- function(g) {
    g[-1L]
}

test_that("TwasWeights refuses per-cell ranges that are not one per cell", {
    rows <- list(TwasWeightsRow(.tw_ids, c(0.1, 0.2, 0.3)))
    one <- function(traitPos) {
        TwasWeights(
            studyName = "s1",
            context = "c1",
            trait = "g1",
            method = "lasso",
            entry = rows,
            traitPos = traitPos
        )
    }
    expect_error(one("chr1:100"), "must be a GRanges")
    two <- GenomicRanges::GRanges(
        "chr1",
        IRanges::IRanges(c(1L, 5L), width = 1L)
    )
    expect_error(one(two), "same length as `study`")
})

test_that("a gene's methods must share their LD reference and window", {
    ld <- .tw_ldPair()
    expect_error(
        .tw_twoMethods(ldReference = ld),
        "different LD references"
    )
    expect_error(
        .tw_twoMethods(
            traitPos = GenomicRanges::GRanges(
                "chr1",
                IRanges::IRanges(c(100L, 900L), width = 1L)
            )
        ),
        "different `traitPos` values"
    )
})

test_that("an empty TwasWeights has no cell to select", {
    tw <- .tw_collection(list(TwasWeightsRow(.tw_ids, c(0.1, 0.2, 0.3))))
    expect_error(
        pecotmr:::.twrSelectCell(tw[0], "s1", "c1", "g1", "lasso"),
        "has no rows"
    )
})

test_that("validity refuses a row holding a method twice", {
    bad <- .tw_twoMethods()
    md <- attr(bad, "elementMetadata")
    md$methods <- IRanges::CharacterList(c("lasso", "lasso"))
    attr(bad, "elementMetadata") <- md
    expect_identical(
        pecotmr:::.twasValidateMethods(bad),
        "a row holds one set of weights per method"
    )
})

test_that("combining TwasWeights takes a given LD reference for every row", {
    ld <- .tw_ldPair()[[1L]]
    tw <- .tw_collection(list(TwasWeightsRow(.tw_ids, c(0.1, 0.2, 0.3))))
    out <- combineTwasWeights(tw, ldReference = ld)
    expect_identical(ldReference(out), list(ld1 = ld))
})

test_that("an element operation re-aligns a sparse method's weights", {
    ids <- sprintf("chr1:%d:A:G", 100L * (1:6))
    w <- c(0, 0, 0.5, 0, 0, 0)
    tw <- .tw_collection(list(TwasWeightsRow(ids, w)))
    expect_false(is.null(S4Vectors::mcols(tw)$weightTensor[[1L]]$sparse))
    dropped <- endoapply(tw, .tw_dropFirst)
    expect_identical(
        unname(weights(pecotmr:::.twrCellParts(dropped, 1L, "lasso"))),
        w[-1L]
    )
})

test_that("flattening handles no rows and a method without weights", {
    tw <- .tw_collection(list(TwasWeightsRow(.tw_ids, c(0.1, 0.2, 0.3))))
    expect_length(flattenTupleRanges(tw[0]), 0L)
    noWeights <- .tw_collection(list(TwasWeightsRow(.tw_ids, NULL)))
    flat <- flattenTupleRanges(noWeights)
    expect_true(all(is.na(S4Vectors::mcols(flat)$weight)))
    back <- nestTupleRanges(flat, noWeights)
    expect_null(weights(pecotmr:::.twrCellParts(back, 1L, "lasso")))
})

test_that("a weights row reads the variants it was fitted on off its fit", {
    tw <- .tw_collection(list(
        TwasWeightsRow(.tw_ids, c(0.1, 0.2, 0.3), methodFits = .tw_fit),
        TwasWeightsRow(.tw_ids, c(0.1, 0.2, 0.3), cvResult = list(r2 = 0.4))
    ))
    # The collection keeps no second copy of them.
    expect_false(is_in("fitVariants", colnames(mcols(tw))))
    fitOf <- function(trait) {
        methodFits(
            tw,
            studyName = "s1",
            context = "c1",
            trait = trait,
            method = "lasso"
        )
    }
    expect_equal(pecotmr:::.twasFitVariantIds(fitOf("g1")), .tw_ids)
    # A row kept without a fit has nothing to read them from.
    expect_equal(pecotmr:::.twasFitVariantIds(fitOf("g2")), character(0))
    expect_length(pecotmr:::.twasNarrowedCellLabels(tw), 0L)
})

test_that("cvResult() and methodFits() of a narrowed row warn", {
    cv <- list(r2 = 0.4)
    tw <- .tw_collection(list(
        TwasWeightsRow(.tw_ids, c(0.1, 0.2, 0.3), .tw_fit, cv)
    ))
    narrowed <- endoapply(tw, utils::head, 2L)
    expect_warning(
        out <- cvResult(narrowed),
        "cvResult\\(\\): the stored fit was made with 3 variants, 1 of"
    )
    expect_identical(out, cv)
    expect_warning(
        outFits <- methodFits(narrowed),
        "methodFits\\(\\): .* Refit on the variants kept"
    )
    expect_identical(outFits, .tw_fit)
    expect_no_warning(cvResult(tw))
    expect_no_warning(methodFits(tw))
    # Kept without a fit, a narrowed row has nothing to compare with.
    bare <- .tw_collection(list(
        TwasWeightsRow(.tw_ids, c(0.1, 0.2, 0.3), cvResult = cv)
    ))
    expect_no_warning(cvResult(endoapply(bare, utils::head, 2L)))
})

test_that("updateObject() preserves a current TWAS collection", {
    tw <- .tw_collection(list(TwasWeightsRow(.tw_ids, c(0.1, 0.2, 0.3))))
    expect_identical(updateObject(tw), tw)
    expect_message(updateObject(tw, verbose = TRUE), "TwasWeights")
})

# ===========================================================================
# estimateSparsity
# ===========================================================================

test_that("estimateSparsity reads a TwasWeights collection's mrash entry", {
    entry <- TwasWeightsRow(
        variantIds = c("chr1:100:A:G", "chr1:200:A:G", "chr1:300:A:G"),
        weights = c(0.1, 0, 0.3),
        methodFits = list(pi = c(0.7, 0.2, 0.1)),
        weightStandardized = FALSE
    )
    tw <- TwasWeights(
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "mrash",
        entry = list(entry)
    )
    expect_equal(estimateSparsity(tw), 1 - 0.7, tolerance = 1e-12)
})

test_that("estimateSparsity: TwasWeights without mrash entry errors", {
    entry <- TwasWeightsRow(variantIds = c("chr1:100:A:G"), weights = c(0.1))
    tw <- TwasWeights(
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "lasso",
        entry = list(entry)
    )
    expect_error(
        estimateSparsity(tw),
        "mr.ash entry not found in TwasWeights"
    )
})

test_that("estimateSparsity errors on an mrash entry without fit$pi", {
    entry <- TwasWeightsRow(
        variantIds = c("chr1:100:A:G"),
        weights = c(0.1),
        methodFits = list(other = 1)
    )
    tw <- TwasWeights(
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "mrash",
        entry = list(entry)
    )
    expect_error(
        estimateSparsity(tw),
        "mr.ash fit object not found"
    )
})

# ===========================================================================
# .twasMethodMap
# ===========================================================================

test_that("ser is reachable as a TWAS method", {
    # It is fit-derived like susie/mvsusie, so it carries no learner
    # arguments and its entry is an empty stub.
    expect_true(is_in("ser", names(pecotmr:::.twasMethodMap)))
    expect_equal(pecotmr:::.twasMethodMap$ser$impl, "serWeights")
    expect_length(pecotmr:::.twasMethodMap$ser$args, 0L)
    expect_setequal(
        pecotmr:::.twasNormalizeMethods(c("ser", "lasso"))$tokens,
        c("ser", "lasso")
    )
    # Nothing to configure, same as the other fit-derived methods.
    expect_error(
        TwasWeightsMethodsParam(
            qtlSumStatsMethods = list(ser = list(nope = 1))
        ),
        "nothing to configure here"
    )
})

test_that("an alphabet method's chain is its default backend's", {
    expect_equal(
        pecotmr:::.twasMethodChainFor("bayesR", "QtlDataset"),
        c(
            "bayesRWeights",
            "bayesAlphabetWeights",
            ".alphabetQggFit",
            "qgg::gbayes"
        )
    )
    expect_equal(
        pecotmr:::.twasMethodChainFor("bayesB", "QtlSumStats")[[3L]],
        ".alphabetHibayesRssFit"
    )
    # The names a plain list may set are every backend's: BGLR's R2 and
    # hibayes' dfvg both reach bayesB, and the pipeline's own backend none.
    skip_if_not_installed("BGLR")
    skip_if_not_installed("hibayes")
    accepted <- pecotmr:::.twasChainAccepted("bayesB", "QtlDataset")
    expect_true(all(is_in(c("R2", "dfvg"), accepted)))
    expect_false(is_in("backend", accepted))
})

# ---- flat views -------------------------------------------------------------

# One gene with a two-column (fSuSiE-like) weight matrix and a weight vector
# on three of its four variants.
.tw_flatGene <- function() {
    ids <- sprintf("chr1:%d:A:G", 100L * (1:4))
    w <- matrix(
        c(0.1, 0, 0.3, 0.4, 0, 0.6, 0.7, 0),
        4L,
        2L,
        dimnames = list(NULL, c("f1", "f2"))
    )
    TwasWeights(
        studyName = c("S", "S"),
        context = c("c", "c"),
        trait = c("t", "t"),
        method = c("fsusie", "lasso"),
        entry = list(
            TwasWeightsRow(ids, w),
            TwasWeightsRow(ids[1:3], c(0.5, 0, 0.2))
        )
    )
}

.tw_flatSel <- list(studyName = "S", context = "c", trait = "t")

test_that("reordering a gene's variants keeps each method's own weights", {
    # lasso holds three of the gene's four variants; reversed, they are no
    # longer the first three of the row.
    tw <- .tw_flatGene()
    before <- weights(pecotmr:::.twrCellParts(tw, 1L, "lasso"))
    reversed <- endoapply(tw, rev)
    after <- weights(pecotmr:::.twrCellParts(reversed, 1L, "lasso"))
    expect_identical(after[names(before)], before)
})


test_that("a TwasWeights flattens to one range per variant and method", {
    data(twasWeightsExample, envir = environment())
    x <- twasWeightsExample
    flat <- flattenTupleRanges(x)
    cells <- .twasCells(x)
    expect_setequal(unique(flat$.method), cells$method)
    expect_true(all(is.na(flat$.weightColumn)))
    m <- cells$method[[1L]]
    key <- list(
        studyName = cells$study[[1L]],
        context = cells$context[[1L]],
        trait = cells$trait[[1L]],
        method = m
    )
    expect_equal(
        flat$weight[flat$.method == m],
        unname(exec(weights, x, !!!key))
    )
    expect_identical(nestTupleRanges(flat, x), x)
})

test_that("a weight matrix flattens to one block per column and back", {
    tw <- .tw_flatGene()
    flat <- flattenTupleRanges(tw)
    expect_equal(
        flat$.weightColumn[flat$.method == "fsusie"],
        rep(c("f1", "f2"), each = 4L)
    )
    expect_identical(nestTupleRanges(flat, tw), tw)
})

test_that("nesting keeps each method's surviving weights", {
    tw <- .tw_flatGene()
    flat <- flattenTupleRanges(tw)
    kept <- nestTupleRanges(flat[flat$weight != 0], tw)
    expect_equal(
        exec(weights, kept, !!!.tw_flatSel, method = "lasso"),
        c(`chr1:100:A:G` = 0.5, `chr1:300:A:G` = 0.2)
    )
    # A matrix weight dropped from one column while its variant kept the
    # other is 0, as a method's weight is wherever it has none.
    fs <- exec(weights, kept, !!!.tw_flatSel, method = "fsusie")
    expect_equal(nrow(fs), 4L)
    expect_equal(fs["chr1:200:A:G", ], c(f1 = 0, f2 = 0.6))
})

test_that("filter() and select() keep a TwasWeights' weights", {
    skip_if_not_installed("plyranges")
    tw <- .tw_flatGene()
    lasso <- dplyr::filter(tw, .method == "lasso")
    # The other method keeps its entry, with no variants.
    expect_equal(nrow(.twasCells(lasso)), 2L)
    expect_length(
        exec(variantIds, lasso, !!!.tw_flatSel, method = "fsusie"),
        0L
    )
    # A selection cannot drop the weights or the alleles naming a variant.
    picked <- dplyr::select(tw, A1)
    expect_identical(
        exec(weights, picked, !!!.tw_flatSel, method = "lasso"),
        exec(weights, tw, !!!.tw_flatSel, method = "lasso")
    )
})

# ---- fits dictionary --------------------------------------------------------

# A joint mr.mash fit's rows: one per context, every one holding the same fit
# and, with cross-validation, the same per-fold fits.
.tw_jointRows <- function(withFolds = FALSE) {
    cv <- if (withFolds) {
        list(
            predictions = c(s1 = 0.1, s2 = 0.2),
            metrics = c(rsq = 0.3),
            foldFits = list(fold_1 = list(w0 = 0.5), fold_2 = list(w0 = 0.6))
        )
    }
    row <- TwasWeightsRow(.tw_ids, c(0.1, 0.2, 0.3), .tw_fit, cv)
    TwasWeights(
        studyName = c("s1", "s1"),
        context = c("c1", "c2"),
        trait = c("g1", "g1"),
        method = c("mrmash", "mrmash"),
        entry = list(row, row),
        jointContexts = c("c1;c2", "c1;c2")
    )
}

test_that("a fit the rows of a joint fit share is stored once", {
    tw <- .tw_jointRows()
    expect_length(.fitDict(tw), 1L)
    keys <- unlist(S4Vectors::mcols(tw)$fits)
    expect_identical(keys[[1L]], keys[[2L]])
    for (ctx in c("c1", "c2")) {
        expect_identical(
            methodFits(tw, "s1", ctx, "g1", "mrmash"),
            .tw_fit
        )
    }
})

test_that("per-fold fits are stored once and read back in place", {
    tw <- .tw_jointRows(withFolds = TRUE)
    # One full-data fit and one set of per-fold fits.
    expect_length(.fitDict(tw), 2L)
    cv <- cvResult(tw, "s1", "c2", "g1", "mrmash")
    expect_identical(
        cv$foldFits,
        list(fold_1 = list(w0 = 0.5), fold_2 = list(w0 = 0.6))
    )
    expect_identical(names(cv), c("predictions", "metrics", "foldFits"))
})

test_that("combining keeps one copy of a fit the parts share", {
    tw <- .tw_jointRows()
    both <- combineTwasWeights(tw[1L], tw[2L])
    expect_length(.fitDict(both), 1L)
    expect_identical(both, tw)
})

test_that("a subset keeps only the fits its rows name", {
    other <- list(coef = c(0.4, 0.5, 0.6), variantIds = .tw_ids)
    tw <- .tw_collection(list(
        TwasWeightsRow(.tw_ids, c(0.1, 0.2, 0.3), .tw_fit),
        TwasWeightsRow(.tw_ids, c(0.4, 0.5, 0.6), other)
    ))
    expect_length(.fitDict(tw), 2L)
    second <- tw[2L]
    expect_length(.fitDict(second), 1L)
    expect_identical(methodFits(second, "s1", "c1", "g2", "lasso"), other)
})

test_that("learnTwasWeights keeps a fit's X only at full, and only if asked", {
    skip_if_not_installed("glmnet")
    set.seed(1)
    X <- matrix(
        rnorm(300),
        nrow = 30,
        dimnames = list(NULL, sprintf("chr1:%d:A:G", 1:10))
    )
    Y <- matrix(X[, 1] + rnorm(30), ncol = 1, dimnames = list(NULL, "y"))
    fitAt <- function(...) {
        tw <- suppressMessages(learnTwasWeights(
            X,
            Y,
            weightMethods = "lasso",
            studyName = "s",
            context = "c",
            trait = "y",
            ...,
            verbose = 0,
            seed = 1L
        ))
        methodFits(
            tw,
            studyName = "s",
            context = "c",
            trait = "y",
            method = "lasso"
        )
    }
    expect_identical(fitAt(fitRetention = "full")$call$x, quote(x))
    expect_true(is.matrix(fitAt(fitRetention = "full", retainX = TRUE)$call$x))
    expect_error(fitAt(retainX = TRUE), "requires `fitRetention", fixed = TRUE)
    # Nothing to keep: refused before any fit, the engine not even installed.
    expect_error(
        learnTwasWeights(
            X,
            Y,
            weightMethods = list(
                bayes_r_weights = list(),
                mrmash_weights = list()
            ),
            fitRetention = "full",
            retainX = TRUE
        ),
        "hold none"
    )
    expect_silent(pecotmr:::.twasAssertKeepsX(list(lassoWeights = list())))
    # One method with a copy is enough; the other loses nothing.
    expect_silent(pecotmr:::.twasAssertKeepsX(
        list(lasso_weights = list(), bayes_r_weights = list())
    ))
    expect_error(
        fitAt(fitRetention = "slim", retainX = TRUE),
        "requires `fitRetention",
        fixed = TRUE
    )
})

test_that(".twasCellIndex narrows to a joint group when one is named", {
    row <- function(w) TwasWeightsRow(variantIds = "chr1:100:A:G", weights = w)
    # One gene and method fitted across contexts and across studies.
    tw <- TwasWeights(
        studyName = c("s1", "s1"),
        context = c("brain", "brain"),
        trait = c("g", "g"),
        method = c("mvsusie", "mvsusie"),
        entry = list(row(0.1), row(0.2)),
        jointStudies = c(NA, "s1;s2"),
        jointContexts = c("brain;liver", NA)
    )
    cells <- pecotmr:::.twasCells(tw)
    idx <- function(joint) {
        pecotmr:::.twasCellIndex(cells, "s1", "brain", "g", "mvsusie", joint)
    }
    expect_length(idx(NULL), 2L)
    across <- list(
        jointStudies = "s2;s1",
        jointContexts = NA_character_,
        jointTraits = NA_character_
    )
    expect_equal(cells$jointStudies[[idx(across)]], "s1;s2")
    expect_length(idx(pecotmr:::.noJointKey()), 0L)
})

test_that("a weight function that takes Y is fitted on all of Y", {
    # Multivariate methods, and the univariate ones fitted across a group's
    # studies, take Y; the rest are fitted one column at a time.
    expect_true(pecotmr:::.twasFitsWholeY("mvsusieWeights"))
    expect_true(pecotmr:::.twasFitsWholeY(".lassoCoupledWeights"))
    expect_true(pecotmr:::.twasFitsWholeY(".l0learnCoupledWeights"))
    expect_false(pecotmr:::.twasFitsWholeY("lassoWeights"))
    expect_false(pecotmr:::.twasFitsWholeY("l0learnWeights"))
})

test_that("TWAS handles sample covariates before fitting any method", {
    d <- makeData()
    for (method in list(
        list(dprVbWeights = list(w = d$X)),
        list(mrashWeights = list(Z = d$X)),
        list(lassoWeights = list(offset = d$Y[, 1])),
        list(bayesNWeights = list(covs = d$X)),
        list(dprVbWeights = list(methodArgs = DprOptions(w = d$X)))
    )) {
        expect_error(learnTwasWeights(
            d$X, d$Y, weightMethods = method
        ), "Adjust covariates")
        expect_error(twasWeightsCv(
            d$X, d$Y, fold = 3, weightMethods = method
        ), "Adjust covariates")
    }
    expect_error(pecotmr:::.twasCheckMethodArgsForInput(
        list(mrash = list(Z = d$X)), "QtlDataset"
    ), "Adjust covariates")
    args <- list(dprVbWeights = list(w = NULL))
    expect_identical(pecotmr:::.twasAsMethodRecord(args), args)
})

test_that("full and fold fits use the observed samples for each outcome", {
    d <- makeData(n = 30, p = 6)
    X <- d$X
    X[1:20, 6] <- 0
    Y <- cbind(a = d$Y[, 1], b = c(d$Y[1:20, 1], rep(NA, 10)))
    rownames(Y) <- rownames(X)
    sp <- data.frame(Sample = rownames(X), Fold = rep(1:3, 10))
    local_mocked_bindings(lassoWeights = function(X, y, ...) {
        structure(colMeans(X * y), fit = list(n = length(y)))
    })
    fit <- learnTwasWeights(
        X, Y, "lasso", "s", "ctx", "g", fitRetention = "slim"
    )
    cv <- twasWeightsCv(
        X, Y, samplePartitions = sp, weightMethods = "lasso",
        fitRetention = "slim", verbose = 0
    )
    for (k in 1:2) {
        obs <- !is.na(Y[, k])
        name <- colnames(Y)[k]
        expect_equal(methodFits(fit, "s", "ctx", "g", "lasso")[[name]]$n, sum(obs))
        w <- function(i) colMeans(X[i, ] * Y[i, k])
        expect_equal(weights(fit, "s", "ctx", "g", "lasso")[, k], w(obs))
        for (j in 1:3) {
            held <- sp$Fold == j
            train <- obs & !held
            expect_equal(
                unname(cv$prediction$lasso_predicted[held, k]),
                as.numeric(X[held, ] %*% w(train))
            )
        }
    }
})

test_that("a constant training outcome has no genetic score", {
    d <- makeData(n = 30, p = 6)
    y <- rep(4, 30)
    fit <- learnTwasWeights(
        d$X, y, c("lasso", "mrash"), "s", "c", "g", fitRetention = "slim"
    )
    for (method in c("lasso", "mrash")) {
        expect_equal(as.numeric(.weightsByMethod(fit, method)), numeric(6))
        expect_equal(methodFits(fit, "s", "c", "g", method)$intercept, 4)
    }
    # Only the first fold has a varying response. Its held-out scores are zero.
    local_mocked_bindings(ridgeWeights = function(X, y, ...) {
        stopifnot(sd(y) > 0)
        colMeans(X * y)
    })
    sp <- data.frame(Sample = rownames(d$X), Fold = rep(1:3, 10))
    y[sp$Fold == 1] <- d$Y[sp$Fold == 1, 1]
    fit <- twasWeightsCv(
        d$X, y, samplePartitions = sp, weightMethods = "ridge", verbose = 0
    )
    expect_equal(as.numeric(fit$prediction$ridge_predicted[sp$Fold == 1, ]), numeric(10))
})

test_that("predictions match variants within each cell, including repeated methods", {
    X <- makeData(p = 4)$X
    ids <- colnames(X)
    tw <- TwasWeights(
        studyName = rep("s", 2), context = rep("c", 2), trait = c("x", "y"),
        method = rep("ridge", 2),
        entry = list(
            TwasWeightsRow(variantIds = ids, weights = 1:4),
            TwasWeightsRow(variantIds = ids[c(3, 1)], weights = c(3, 1))
        )
    )
    pred <- twasPredict(X[, 4:1], tw)
    expect_named(pred, c("row1_ridge_predicted", "row2_ridge_predicted"))
    expect_equal(pred[[1]], X %*% (1:4))
    expect_equal(pred[[2]], X[, c(1, 3)] %*% c(1, 3))
    w <- cbind(a = 1:4, b = 4:1)
    rownames(w) <- ids
    out <- twasPredict(as.data.frame(X[, 4:1]), list(a = w[, 1], b = w))
    expect_equal(out$a, X %*% w[, 1])
    expect_equal(out$b, X %*% w)
    expect_equal(twasPredict(X, list(w))[[1]], out$b)
    expect_error(twasPredict(X[, -1], tw), "variant names do not match")
    expect_error(twasPredict(X[, c(1, 1, 3, 4)], tw), "unique")
    expect_error(twasPredict(X, list(a = w[c(1, 1), ])), "unique")
    expect_error(twasPredict(X, list(a = 1:2)), "variant weights")
    expect_error(twasPredict(X, list(a = NULL)), "requires fitted weights")
    expect_error(twasPredict(X, list(a = 1:4, a = 4:1)), "unique prediction")
})

test_that("learnTwasWeights aligns both axes of a joint fit before embedding", {
    d <- makeData(p = 4, add_zero_var_col = TRUE)
    Y <- cbind(d$Y, second = -d$Y[, 1])
    M <- matrix(1:8, 4, dimnames = list(colnames(d$X)[1:4], colnames(Y)))
    learn <- function(coef) {
        learnTwasWeights(
            d$X, Y, "mvsusie", "s", "c", "g",
            fittedModels = list(mvsusie = list(coef = coef)), verbose = 0
        )
    }
    fit <- learn(M[4:1, 2:1])
    expect_length(fit, 1L)
    expect_equal(weights(fit), rbind(M, "chr1:9900:A:G" = c(0, 0)))
    expect_equal(weights(learn(unname(M))), weights(fit))
    expect_error(
        learnTwasWeights(
            d$X, Y, "mvsusie", verbose = 0,
            fittedModels = list(mvsusie = list(
                coef = unname(M), pip = c(unknown = 0.3)
            ))
        ),
        "one variant ID per weight row"
    )
    expect_error(learn(M[, 1, drop = FALSE]), "outcome names do not match")
    expect_error(learn(unname(M[, 1, drop = FALSE])), "outcome weights")
    expect_error(learn(M[, c(2, 2)]), "unique")
    expect_error(learn(M[c(1, 1, 3, 4), ]), "unique")
    expect_error(learn(M[-1, ]), "variant names do not match")
})

test_that("SuSiE variants follow the fit even if only the PIPs name them", {
    d <- makeData(p = 4)
    ids <- rev(colnames(d$X))
    sf <- makeFakeSusieFit(4, 1)
    sf$mu[1, ] <- 4 * (1:4)
    names(sf$pip) <- ids
    learn <- function(fit) {
        weights(learnTwasWeights(
            d$X, d$Y, "susie", fittedModels = list(susie = fit), verbose = 0
        ))
    }
    expect_equal(learn(sf), set_names(4:1, rev(ids)))
    colnames(sf$alpha) <- ids
    expect_equal(learn(sf), set_names(4:1, rev(ids)))
    colnames(sf$alpha)[1] <- "unknown"
    expect_error(learn(sf), "variant names do not match")
})

test_that("CV rejects a full-sample mr.mash fit and duplicate methods", {
    d <- makeData()
    cv <- function(methods) twasWeightsCv(d$X, d$Y, 3, weightMethods = methods)
    expect_error(cv(list(mrmashWeights = list(mrmashFit = list()))), "mrmashFit")
    expect_error(cv(c("ridge", "ridge_weights")), "each method once")
    expect_error(cv(list(lassoWeights = list(), lasso_weights = list())), "each method once")
})

test_that("malformed weight matrices cannot recycle into other outcomes", {
    d <- makeData(p = 4)
    local_mocked_bindings(
        lassoWeights = function(X, y, ...) matrix(1, 4, 2),
        enetWeights = function(X, y, ...) 1:2,
        mrmashWeights = function(X, Y, ...) 1:4
    )
    expect_error(learnTwasWeights(d$X, d$Y, "lasso"), "one weight per variant")
    expect_error(learnTwasWeights(d$X, d$Y, "enet"), "variant weights")
    expect_error(learnTwasWeights(d$X, d$Y, "mrmash"), "variants by outcomes")
})

test_that("constant outcomes still check the method and honour its retention", {
    d <- makeData(n = 30, p = 6)
    fit <- function(method) {
        learnTwasWeights(d$X, rep(4, 30), method, "s", "c", "g", fitRetention = "slim")
    }
    expect_error(fit(list(lassoWeights = list(backend = "bad"))), "backend")
    expect_error(fit(list(enetWeights = list(alpha = -1))), "alpha")
    expect_error(fit(list(ridgeWeights = list(nfold = 5))), "nfolds")
    expect_error(fit(list(mrashWeights = list(updateOrder = "bad"))), "updateOrder")
    expect_error(estimateSparsity(fit("mrash")), "mr.ash fit object")
    methods <- list(
        ncvreg = "scad", L0Learn = "l0learn",
        grpreg = list(lassoWeights = list(backend = "grpreg")),
        abess = list(l0learnWeights = list(backend = "abess"))
    )
    for (pkg in names(methods)) {
        if (requireNamespace(pkg, quietly = TRUE)) {
            expect_equal(as.numeric(weights(fit(methods[[pkg]]))), numeric(6))
        }
    }
    tw <- fit(list(ridgeWeights = list(fitRetention = "none")))
    expect_null(methodFits(tw, "s", "c", "g", "ridge"))
})

test_that("univariate fits check variation on the observed samples", {
    d <- makeData(n = 30, p = 6)
    y <- d$Y[, 1]
    y[21:30] <- NA_real_
    X <- d$X
    X[1:20, ] <- 0
    fit <- learnTwasWeights(X, y, "lasso", "s", "c", "g", fitRetention = "slim")
    expect_equal(as.numeric(.weightsByMethod(fit, "lasso")), numeric(6))
    expect_equal(methodFits(fit, "s", "c", "g", "lasso")$intercept, mean(y[1:20]))
    sp <- data.frame(Sample = rownames(X), Fold = rep(1:3, 10))
    cv <- twasWeightsCv(X, y, samplePartitions = sp, weightMethods = "lasso", verbose = 0)
    expect_equal(as.numeric(cv$prediction$lasso_predicted), numeric(30))

    X[, 1] <- d$X[, 1]
    expect_error(learnTwasWeights(X, y, "lasso"), "glmnet needs at least two varying")
    y[] <- NA_real_
    expect_error(learnTwasWeights(X, y, "ridge"), "at least two observed")
    y[1] <- 2
    expect_error(learnTwasWeights(X, y, "ridge"), "at least two observed")
})
