context("regularized_regression - sparsevb")

.sv_data <- function(n = 60L, p = 8L) {
    set.seed(7)
    X <- matrix(rnorm(n * p), n, p)
    colnames(X) <- sprintf("chr1:%d:A:G", 100L * seq_len(p))
    y <- as.numeric(X[, 1] * 0.6 - X[, 3] * 0.4 + rnorm(n))
    list(X = X, y = y)
}

# ---- sparsevbWeights ----
test_that("sparsevbWeights is svb.fit's posterior mean, gamma * mu", {
    skip_if_not_installed("sparsevb")
    d <- .sv_data()
    set.seed(1)
    slim <- sparsevbWeights(d$X, d$y, fitRetention = "slim")
    # With no identical columns, the noise SD estimated on the distinct
    # columns is the engine's own, drawn at the same point of the stream.
    set.seed(1)
    fit <- sparsevb::svb.fit(scale(d$X, scale = FALSE), d$y - mean(d$y))
    expect_equal(as.numeric(slim), fit$mu * fit$gamma)
    fit$intercept <- mean(d$y) - sum(colMeans(d$X) * slim)
    kept <- attr(slim, "fit")
    expect_equal(kept[c("mu", "sigma", "gamma", "intercept")], fit)
    expect_equal(kept$variantIds, colnames(d$X))
    # The posterior holds no copy of the data, so "full" keeps the same.
    set.seed(1)
    full <- sparsevbWeights(d$X, d$y, fitRetention = "full")
    expect_identical(attr(full, "fit"), kept)
    expect_null(attr(sparsevbWeights(d$X, d$y), "fit"))
    set.seed(1)
    shifted <- sparsevbWeights(
        d$X + 2,
        d$y + 10,
        methodArgs = SparsevbOptions(family = "lin", intercept = TRUE)
    )
    expect_equal(shifted, as.numeric(slim), tolerance = 1e-6)
    expect_equal(sparsevbWeights(d$X, rep(10, nrow(d$X))), numeric(ncol(d$X)))
    w <- sparsevbWeights(d$X, rep(10, nrow(d$X)), fitRetention = "slim")
    expect_equal(as.numeric(w), numeric(ncol(d$X)))
    expect_equal(attr(w, "fit"), list(intercept = 10, variantIds = colnames(d$X)))
})

test_that("sparsevbWeights preserves an explicit no-intercept or logistic fit", {
    skip_if_not_installed("sparsevb")
    d <- .sv_data()
    for (family in c("linear", "logistic")) {
        y <- if (family == "linear") d$y else as.numeric(d$y > 0)
        opts <- SparsevbOptions(family = family, intercept = FALSE)
        set.seed(12)
        w <- sparsevbWeights(d$X, y, methodArgs = opts)
        set.seed(12)
        fit <- sparsevb::svb.fit(d$X, y, family = family, intercept = FALSE)
        expect_equal(w, fit$mu * fit$gamma)
    }
})

test_that("sparsevbWeights estimates the noise SD on the distinct columns", {
    skip_if_not_installed("sparsevb")
    d <- .sv_data()
    # Variants in perfect LD give identical columns. sparsevb's own noise
    # estimate refuses them when its check sees an exact tie in a random
    # projection, which depends on the BLAS's rounding.
    X <- cbind(d$X, `chr1:900:A:G` = d$X[, 2])
    set.seed(1)
    w <- sparsevbWeights(X, d$y)
    set.seed(1)
    Xc <- scale(X, scale = FALSE)
    yc <- d$y - mean(d$y)
    distinct <- Xc[, seq_len(ncol(d$X))]
    noise <- selectiveInference::estimateSigma(distinct, yc)$sigmahat
    fit <- sparsevb::svb.fit(Xc, yc, noise_sd = noise)
    expect_equal(as.numeric(w), fit$mu * fit$gamma)
    # A noise SD the caller gives is used as it is.
    set.seed(1)
    given <- sparsevbWeights(
        X,
        d$y,
        methodArgs = SparsevbOptions(noise_sd = 0.8)
    )
    set.seed(1)
    fit <- sparsevb::svb.fit(Xc, yc, noise_sd = 0.8)
    expect_equal(as.numeric(given), fit$mu * fit$gamma)
})

test_that("sparsevbWeights refuses an invalid noise estimate", {
    skip_if_not_installed("sparsevb")
    d <- .sv_data()
    local_mocked_bindings(
        estimateSigma = function(x, y) list(sigmahat = NaN),
        .package = "selectiveInference"
    )
    expect_error(sparsevbWeights(d$X, d$y), "noise_sd")
})

test_that("sparsevbWeights warns, zero-pads X's zero-variance columns", {
    skip_if_not_installed("sparsevb")
    d <- .sv_data()
    X <- d$X
    X[, 6] <- 4
    expect_warning(
        w <- sparsevbWeights(X, d$y, fitRetention = "slim"),
        "sparsevbWeights: dropping 1 zero-variance column"
    )
    expect_length(w, ncol(X))
    expect_equal(w[[6]], 0)
    expect_equal(attr(w, "fit")$variantIds, colnames(X)[-6])
})

# ---- SparsevbOptions ----
test_that("SparsevbOptions checks its names against svb.fit", {
    skip_if_not_installed("sparsevb")
    expect_error(SparsevbOptions(X = 1), "supplied by pecotmr")
    expect_error(SparsevbOptions(Y = 1), "supplied by pecotmr")
    expect_error(SparsevbOptions(noiseSd = 1), "unknown argument")
    expect_equal(
        as.list(SparsevbOptions(slab = "gaussian")),
        list(slab = "gaussian")
    )
    d <- .sv_data()
    expect_error(
        sparsevbWeights(d$X, d$y, methodArgs = list(slab = "gaussian")),
        "SparsevbOptions"
    )
})
