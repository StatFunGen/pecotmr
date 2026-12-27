context("regularized_regression - end-to-end solver verification")

# ---- end-to-end solver verification ----
# These tests mock the *external-package* solver and assert that the
# user-facing wrapper forwards the correct dispatch parameter all the way
# through the helper hop. This is the same pattern as the BGLR probIn test in
# test_rrBglr.R, applied to every method. Together with the dispatch
# verification tests in test_rrDispatch.R, this covers the parameter-passing
# chain wrapper -> helper -> solver.
#
# Two patterns are used:
#  - For solvers whose results are consumed via direct field access (BGLR,
#    qgg::gbayes, RcppDPR::fit_model), the mock returns a minimal fake list.
#  - For solvers whose results flow through S3 coef() dispatch (glmnet,
#    ncvreg, L0Learn), faking the result is awkward, so the mock captures
#    the parameter and then raises a sentinel error that the test catches.

test_that("lassoWeights / enetWeights forward alpha to glmnet::cv.glmnet", {
    skip_if_not_installed("glmnet")
    set.seed(42)
    X <- matrix(rnorm(50), nrow = 10)
    y <- rnorm(10)
    captured <- new.env(parent = emptyenv())
    local_mocked_bindings(
        cv.glmnet = function(x, y, alpha, ...) {
            captured$alpha <- alpha
            stop("STOP_AFTER_CAPTURE")
        },
        .package = "glmnet"
    )
    expect_error(lassoWeights(X, y), "STOP_AFTER_CAPTURE")
    expect_equal(captured$alpha, 1)

    expect_error(enetWeights(X, y), "STOP_AFTER_CAPTURE")
    expect_equal(captured$alpha, 0.5)
})

test_that("scadWeights / mcpWeights forward penalty and nfolds to cv.ncvreg", {
    skip_if_not_installed("ncvreg")
    set.seed(42)
    X <- matrix(rnorm(50), nrow = 10)
    y <- rnorm(10)
    captured <- new.env(parent = emptyenv())
    local_mocked_bindings(
        cv.ncvreg = function(X, y, penalty, nfolds = 5, ...) {
            captured$penalty <- penalty
            captured$nfolds <- nfolds
            stop("STOP_AFTER_CAPTURE")
        },
        .package = "ncvreg"
    )
    expect_error(scadWeights(X, y, nfolds = 7), "STOP_AFTER_CAPTURE")
    expect_equal(captured$penalty, "SCAD")
    expect_equal(captured$nfolds, 7)

    expect_error(mcpWeights(X, y, nfolds = 9), "STOP_AFTER_CAPTURE")
    expect_equal(captured$penalty, "MCP")
    expect_equal(captured$nfolds, 9)
})

test_that("L0Learn without an intercept forwards penalty and folds to cvfit", {
    skip_if_not_installed("L0Learn")
    set.seed(42)
    X <- matrix(rnorm(50), nrow = 10)
    y <- rnorm(10)
    captured <- new.env(parent = emptyenv())
    local_mocked_bindings(
        L0Learn.cvfit = function(x, y, penalty, nFolds = 5, ...) {
            captured$penalty <- penalty
            captured$nFolds <- nFolds
            stop("STOP_AFTER_CAPTURE")
        },
        .package = "L0Learn"
    )
    opts <- L0learnOptions(intercept = FALSE)
    expect_error(l0learnWeights(X, y, methodArgs = opts), "STOP_AFTER_CAPTURE")
    expect_equal(captured$penalty, "L0")

    expect_error(
        l0learnWeights(X, y, penalty = "L0L2", nFolds = 8, methodArgs = opts),
        "STOP_AFTER_CAPTURE"
    )
    expect_equal(captured$penalty, "L0L2")
    expect_equal(captured$nFolds, 8)
})

test_that("bayesLWeights on BGLR forwards model = 'BL' to BGLR::BGLR", {
    skip_if_not_installed("BGLR")
    set.seed(42)
    X <- matrix(rnorm(50), nrow = 10)
    y <- rnorm(10)
    captured <- new.env(parent = emptyenv())
    local_mocked_bindings(
        BGLR = function(y, ETA, nIter, burnIn, thin, ...) {
            captured$model <- ETA[[1]]$model
            captured$nIter <- nIter
            captured$burnIn <- burnIn
            captured$thin <- thin
            list(ETA = list(list(b = rep(0, ncol(ETA[[1]]$X)))))
        },
        .package = "BGLR"
    )
    bayesLWeights(X, y, backend = "bglr", nIter = 77, nBurnin = 11, thin = 3)
    expect_equal(captured$model, "BL")
    expect_equal(captured$nIter, 77)
    expect_equal(captured$burnIn, 11)
    expect_equal(captured$thin, 3)
})

test_that("bayesAlphabetWeights passes every alphabet method to qgg::gbayes", {
    skip_if_not_installed("qgg")
    set.seed(42)
    X <- matrix(rnorm(50), nrow = 10)
    y <- rnorm(10)
    captured <- new.env(parent = emptyenv())
    local_mocked_bindings(
        gbayes = function(y, W, X = NULL, method, nit, nburn, ...) {
            captured$method <- method
            captured$nit <- nit
            captured$nburn <- nburn
            captured$X <- X
            captured$dots <- list(...)
            list(bm = rep(0, ncol(W)))
        },
        .package = "qgg"
    )
    for (m in c("bayesN", "bayesL", "bayesA", "bayesC", "bayesR")) {
        bayesAlphabetWeights(X, y, method = m, nIter = 17, nBurnin = 4)
        expect_equal(captured$method, m, info = paste("method =", m))
        # gbayes runs nit + nburn iterations: 13 after the 4 of burn-in.
        expect_equal(captured$nit, 13)
        expect_equal(captured$nburn, 4)
        # Covariates are regressed out beforehand, so qgg gets none.
        expect_null(captured$X, info = m)
    }
    # A record whose last setting is NULL reaches the engine whole: rlang's
    # splice of the record itself would drop that NULL.
    bayesNWeights(
        X,
        y,
        nIter = 17,
        nBurnin = 4,
        methodArgs = QggOptions(nug = 4, vg = NULL)
    )
    expect_equal(captured$dots[c("nug", "vg")], list(nug = 4, vg = NULL))
})

test_that("dprWeights forwards fitting_method to RcppDPR::fit_model", {
    skip_if_not_installed("RcppDPR")
    set.seed(42)
    X <- matrix(rnorm(50), nrow = 10)
    y <- rnorm(10)
    captured <- new.env(parent = emptyenv())
    local_mocked_bindings(
        fit_model = function(y, w, x, rotate_variables, fitting_method, ...) {
            captured$fitting_method <- fitting_method
            captured$rotate_variables <- rotate_variables
            list(beta = rep(0, ncol(x)), alpha = rep(0, ncol(x)))
        },
        .package = "RcppDPR"
    )
    dprWeights(X, y, fittingMethod = "VB")
    expect_equal(captured$fitting_method, "VB")
    expect_false(captured$rotate_variables)

    dprWeights(X, y, fittingMethod = "Gibbs")
    expect_equal(captured$fitting_method, "Gibbs")
})
