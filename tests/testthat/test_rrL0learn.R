context("regularized_regression - l0learn")

# ---- l0learnWeights ----
test_that("l0learnWeights warns, zero-pads X's zero-variance columns", {
    skip_if_not_installed("L0Learn")
    set.seed(42)
    n <- 50
    p <- 10
    X <- matrix(rnorm(n * p), nrow = n)
    X[, 6] <- 4
    y <- X[, 1] * 0.5 + rnorm(n)
    expect_warning(
        result <- l0learnWeights(X, y),
        "l0learnWeights: dropping 1 zero-variance column"
    )
    expect_equal(nrow(result), p)
    expect_equal(result[6, 1], 0)
})

test_that("l0learnWeights passes nGamma through to L0Learn.fit", {
    skip_if_not_installed("L0Learn")
    set.seed(42)
    n <- 50
    p <- 10
    X <- matrix(rnorm(n * p), nrow = n)
    y <- X[, 1] * 0.5 + rnorm(n)
    # nGamma is not a formal of l0learnWeights; it reaches the engine through
    # methodArgs.
    captured <- new.env(parent = emptyenv())
    local_mocked_bindings(
        L0Learn.fit = function(...) {
            captured$args <- list(...)
            stop("STOP_AFTER_CAPTURE")
        },
        .package = "L0Learn"
    )
    expect_error(
        l0learnWeights(
            X,
            y,
            penalty = "L0L2",
            methodArgs = L0learnOptions(nGamma = 3)
        ),
        "STOP_AFTER_CAPTURE"
    )
    expect_equal(captured$args$nGamma, 3)
    expect_equal(captured$args$penalty, "L0L2")
})

test_that("L0Learn gives every fold held-out samples", {
    # Rounding 11/5 up to 3 would leave the fifth fold empty.
    folds <- .l0learnFolds(11L, 5L, seed = 1L)
    expect_equal(sort(lengths(folds)), c(2L, 2L, 2L, 2L, 3L))
    expect_equal(sort(unlist(folds)), seq_len(11L))
    expect_error(.l0learnFolds(11L, 1L, seed = 1L), "nFolds")
    expect_error(.l0learnFolds(11L, 12L, seed = 1L), "nFolds")
})

test_that("L0Learn CV adds each training intercept to its predictions", {
    skip_if_not_installed("L0Learn")
    set.seed(12)
    X <- matrix(rnorm(480), nrow = 60) + 2
    y <- 10 + X[, 1] - X[, 3] + rnorm(60)
    grid <- list(c(1, 0.05, 0.005))
    fit <- function(x, y) {
        w <- l0learnWeights(
            x,
            y,
            fitRetention = "full",
            methodArgs = L0learnOptions(lambdaGrid = grid)
        )
        attr(w, "fit")
    }
    cv <- fit(X, y)
    set.seed(1)
    folds <- matrix(order(runif(60)), 12)
    errors <- apply(folds, 2L, function(test) {
        path <- L0Learn::L0Learn.fit(X[-test, ], y[-test], lambdaGrid = grid)
        raw <- as.matrix(X[test, ] %*% path$beta[[1L]])
        pred <- sweep(raw, 2L, path$a0[[1L]], "+")
        colMeans((pred - y[test])^2)
    })
    expect_equal(as.numeric(cv$cvMeans[[1L]]), rowMeans(errors))
    expect_equal(as.numeric(cv$cvSDs[[1L]]), apply(errors, 1L, sd))
    shifted <- fit(X + 1, y + 10)
    expect_equal(shifted$cvMeans, cv$cvMeans)
    expect_equal(shifted$cvSDs, cv$cvSDs)
    # A repeated null model must never put its intercept in the first SNP.
    null <- l0learnWeights(
        X,
        y,
        fitRetention = "slim",
        methodArgs = L0learnOptions(lambdaGrid = list(c(1, 1)))
    )
    expect_equal(as.numeric(null), numeric(ncol(X)))
    expect_equal(attr(null, "fit")$intercept, mean(y))
})

test_that("a response shift preserves L0Learn weights at a CV tie", {
    skip_if_not_installed("L0Learn")
    set.seed(16)
    X <- matrix(rnorm(900), 60) + 2
    y <- 0.45 * X[, 1] + 0.25 * X[, 2] + 10 + rnorm(60)
    expect_equal(l0learnWeights(X, y), l0learnWeights(X, y + 100))
})

test_that("l0learnWeights keeps the selected fit or the whole search", {
    skip_if_not_installed("L0Learn")
    set.seed(42)
    X <- matrix(rnorm(500), nrow = 50)
    colnames(X) <- sprintf("chr1:%d:A:G", seq_len(10))
    y <- X[, 1] * 0.5 + rnorm(50)
    set.seed(1)
    none <- l0learnWeights(X, y)
    set.seed(1)
    slim <- l0learnWeights(X, y, fitRetention = "slim")
    expect_equal(as.numeric(slim), as.numeric(none))
    fit <- attr(slim, "fit")
    expect_named(
        fit,
        c(
            "coef",
            "intercept",
            "gamma",
            "lambda",
            "cvMean",
            "cvSd",
            "variantIds"
        )
    )
    expect_equal(fit$coef, as.numeric(slim))
    full <- attr(l0learnWeights(X, y, fitRetention = "full"), "fit")
    expect_s3_class(full, "L0LearnCV")
    # L0Learn names none of its variants, so the fit takes them once.
    expect_equal(full$variantIds, colnames(X))
})
