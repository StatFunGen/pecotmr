context("susie_finemapping")

# =============================================================================
# lbf_to_alpha_vector (internal)
# =============================================================================

# Fixtures moved here with the tests that use them.

# Capture the args passed to susieR::susie / susie_rss by mocking each to
# stash its first invocation's args into a global. The captured args let
# us assert which code path was taken.
.fmp_capturingSusie <- function(captured) {
    function(X, y, ...) {
        captured$lastArgs <<- list(X = X, y = y, ...)
        # Return a minimal "fit" shape downstream cares about;
        # .setFinemappingFitClass only attaches an S3 class, so any list works.
        list(token = "test", V = 0.1)
    }
}

.fmp_capturingSusieRss <- function(captured) {
    function(z, R, n, ...) {
        captured$lastArgs <<- list(z = z, R = R, n = n, ...)
        list(token = "test_rss", V = 0.1)
    }
}

# An allele switch (what the flip rule targets) is an LD-CONSISTENT z with one
# entry's sign reversed -- not a magnitude outlier. Build z = R %*% b (a single
# causal SNP) then negate a strongly-tagged neighbour, so susieR's logLR fires.
.kr_switchScenario <- function() {
    m <- 10
    rho <- 0.9
    R <- outer(seq_len(m), seq_len(m), function(i, j) rho^abs(i - j))
    ids <- paste0("1:", seq_len(m) * 100, ":A:G")
    rownames(R) <- colnames(R) <- ids
    b <- numeric(m)
    b[5] <- 6
    z <- as.numeric(R %*% b)
    z[6] <- -z[6] # flip a strongly-tagged neighbour of the causal
    list(z = z, R = R, ids = ids, flipped = 6L)
}

test_that("lbf_to_alpha_vector normalizes moderate and extreme LBFs", {
    # Very large and very negative values must neither overflow nor
    # underflow to a degenerate posterior.
    cases <- list(
        moderate = c(a = -0.5, b = 1.2, c = 0.3),
        large = c(a = 500, b = 500.1, c = 499),
        negative = c(a = -1000, b = -999, c = -1001)
    )
    for (nm in names(cases)) {
        alpha <- pecotmr:::lbfToAlphaVector(cases[[nm]])
        expect_equal(length(alpha), 3L, info = nm)
        expect_true(all(is.finite(alpha)), info = nm)
        expect_equal(sum(alpha), 1, tolerance = 1e-10, info = nm)
        expect_true(alpha["b"] > alpha["a"], info = nm)
    }
})

test_that("lbf_to_alpha_vector renormalizes an all-zero lbf to the prior", {
    # BF = 1 everywhere means nothing updates the prior, so the posterior IS
    # the prior. The old guard flattened this to alpha = 0 (PIP 0).
    lbf <- c(a = 0, b = 0, c = 0)
    alpha <- pecotmr:::lbfToAlphaVector(lbf)
    expect_equal(unname(alpha), rep(1 / 3, 3))
    expect_equal(sum(alpha), 1, tolerance = 1e-10)
    prior <- c(0.5, 0.3, 0.2)
    weighted <- pecotmr:::lbfToAlphaVector(lbf, priorWeights = prior)
    expect_equal(unname(weighted), prior)
})

test_that("lbf_to_alpha_vector keeps an informative lbf with max exactly 0", {
    # Regression: the old `maxlbf == 0` guard fired on ANY vector whose best
    # variant sat at 0, zeroing a perfectly informative posterior.
    lbf <- c(a = -5, b = 0, c = -3)
    alpha <- pecotmr:::lbfToAlphaVector(lbf)
    expect_equal(sum(alpha), 1, tolerance = 1e-10)
    expect_equal(names(which.max(alpha)), "b")
    expect_gt(alpha[["b"]], 0.9)
})

test_that("lbf_to_alpha_vector returns the prior when every BF underflows", {
    lbf <- c(a = -Inf, b = -Inf)
    alpha <- pecotmr:::lbfToAlphaVector(lbf)
    expect_equal(unname(alpha), c(0.5, 0.5))
    expect_length(pecotmr:::lbfToAlphaVector(numeric(0)), 0L)
})

test_that("lbf_to_alpha_vector handles single element", {
    lbf <- c(a = 2.0)
    alpha <- pecotmr:::lbfToAlphaVector(lbf)
    expect_length(alpha, 1)
    expect_equal(alpha[["a"]], 1.0)
})

# =============================================================================
# lbfToAlpha (matrix version)
# =============================================================================

test_that("lbfToAlpha converts log BFs to posteriors", {
    lbf <- matrix(c(0, 3, 2, 1, 4, 0), nrow = 2, ncol = 3)
    alpha <- pecotmr:::lbfToAlpha(lbf)
    expect_equal(dim(alpha), c(2, 3))
    expect_equal(rowSums(alpha), c(1, 1), tolerance = 1e-10)
    expect_true(alpha[1, 3] > alpha[1, 1])
    expect_true(alpha[2, 1] > alpha[2, 3])
})

test_that("lbfToAlpha handles uniform lbf", {
    lbf <- matrix(1, nrow = 1, ncol = 5)
    alpha <- pecotmr:::lbfToAlpha(lbf)
    expect_equal(as.numeric(alpha), rep(0.2, 5), tolerance = 1e-10)
})

test_that("lbfToAlpha handles single-row matrix", {
    lbf <- matrix(c(1.0, 2.0, 0.5), nrow = 1)
    colnames(lbf) <- sprintf("chr1:%d:A:G", 100L * (1:3))
    result <- lbfToAlpha(lbf)
    expect_equal(nrow(result), 1)
    expect_equal(ncol(result), 3)
    expect_equal(sum(result), 1, tolerance = 1e-10)
})

test_that("lbfToAlpha with mixed zero and nonzero rows", {
    lbf <- matrix(c(0, 0, 0, 1, 2, 3), nrow = 2, byrow = TRUE)
    colnames(lbf) <- sprintf("chr1:%d:A:G", 100L * (1:3))
    result <- lbfToAlpha(lbf)
    # The all-zero row is uninformative, not zero-probability: it renormalizes
    # to the (uniform) prior and still sums to 1, like every other row.
    expect_equal(unname(result[1, ]), rep(1 / 3, 3))
    expect_equal(rowSums(result), rep(1, 2), tolerance = 1e-10)
})

# =============================================================================
# get_cs_index (internal)
# =============================================================================

test_that("get_cs_index finds variant in credible set", {
    susie_cs <- list(L1 = c(1, 2, 3), L2 = c(4, 5))
    idx <- pecotmr:::csIndex(2, susie_cs)
    expect_equal(unname(idx), 1)
})

test_that("get_cs_index returns NA for variant not in any CS", {
    susie_cs <- list(L1 = c(1, 2), L2 = c(4, 5))
    idx <- pecotmr:::csIndex(3, susie_cs)
    expect_true(is.na(idx))
})

test_that("get_cs_index returns all CS indices when variant in multiple", {
    susie_cs <- list(L1 = c(1, 2, 3), L2 = c(2, 4, 5))
    idx <- pecotmr:::csIndex(2, susie_cs)
    expect_equal(unname(idx), c(1, 2))
})

test_that("get_cs_index returns all matching CS regardless of size", {
    susie_cs <- list(L1 = c(1, 2, 3, 4, 5), L2 = c(2, 3))
    result <- pecotmr:::csIndex(2, susie_cs)
    expect_equal(unname(result), c(1, 2))
})

test_that("get_cs_index handles empty CS list", {
    susie_cs <- list()
    result <- pecotmr:::csIndex(1, susie_cs)
    expect_true(is.na(result))
})

test_that("get_cs_index returns correct CS assignment with real susie fit", {
    skip_if_not_installed("susieR")
    set.seed(42)
    n <- 200
    p <- 10
    X <- matrix(rnorm(n * p), n, p)
    beta <- c(2, 0, 0, 0, 0, 0, 0, 0, 0, 0)
    y <- X %*% beta + rnorm(n, sd = 0.5)
    fit <- susieR::susie(X, y, L = 5)
    # With beta[1]=2 and sd=0.5, susie should find a CS containing variant 1
    expect_false(is.null(fit$sets$cs))
    idx <- pecotmr:::csIndex(1, fit$sets$cs)
    expect_true(is.numeric(unname(idx)))
    expect_true(all(idx >= 1))
})

# =============================================================================
# get_top_variants_idx (internal)
# =============================================================================

test_that("get_top_variants_idx returns combined PIP and CS variants", {
    susie_output <- list(
        pip = c(0.01, 0.15, 0.02, 0.5, 0.01),
        sets = list(cs = list(L1 = c(1, 2)))
    )
    result <- pecotmr:::topVariantsIdx(susie_output, signalCutoff = 0.1)
    expect_true(1 %in% result)
    expect_true(2 %in% result)
    expect_true(4 %in% result)
    expect_true(all(result == sort(result)))
})

test_that("get_top_variants_idx with no CS", {
    susie_output <- list(
        pip = c(0.01, 0.5, 0.02, 0.8, 0.01),
        sets = list(cs = NULL)
    )
    result <- pecotmr:::topVariantsIdx(susie_output, signalCutoff = 0.1)
    expect_equal(result, c(2, 4))
})

test_that("get_top_variants_idx with all low PIPs", {
    susie_output <- list(
        pip = c(0.01, 0.02, 0.03),
        sets = list(cs = list(L1 = c(1, 2)))
    )
    result <- pecotmr:::topVariantsIdx(susie_output, signalCutoff = 0.5)
    expect_equal(result, c(1, 2))
})

test_that("get_top_variants_idx with high cutoff and no CS", {
    susie_output <- list(
        pip = c(0.01, 0.02, 0.03),
        sets = list(cs = NULL)
    )
    result <- pecotmr:::topVariantsIdx(susie_output, signalCutoff = 0.5)
    expect_length(result, 0)
})

# =============================================================================
# get_cs_info (internal)
# =============================================================================

test_that("get_cs_info maps variants to CS numbers", {
    susie_cs <- list(L1 = c(1, 2), L3 = c(4, 5, 6))
    top_idx <- c(1, 3, 5)
    result <- pecotmr:::csInfo(susie_cs, top_idx)
    # Now returns data.frame(variant_idx, cs_idx) with one row per (variant, CS)
    # pair
    expect_true(is.data.frame(result))
    expect_equal(result$variant_idx, c(1, 3, 5))
    expect_equal(result$cs_idx, c(1L, 0L, 3L))
})

test_that("get_cs_info handles all variants outside CS", {
    susie_cs <- list(L1 = c(1, 2))
    top_idx <- c(5, 6, 7)
    result <- pecotmr:::csInfo(susie_cs, top_idx)
    expect_true(is.data.frame(result))
    expect_true(all(result$cs_idx == 0))
})

test_that("get_cs_info reports variant in multiple CSs as multiple rows", {
    susie_cs <- list(L1 = c(1, 2, 3), L3 = c(2, 3, 4))
    top_idx <- c(1, 2, 4)
    result <- pecotmr:::csInfo(susie_cs, top_idx)
    expect_true(is.data.frame(result))
    # variant 2 is in both L1 and L3, so it gets two rows
    expect_equal(nrow(result), 4)
    expect_equal(sum(result$variant_idx == 2), 2)
    expect_equal(sort(result$cs_idx[result$variant_idx == 2]), c(1L, 3L))
})

# =============================================================================
# susieWeights
# =============================================================================

test_that("susie*Weights refuse to fine-map when no fit is supplied", {
    # These extract weights from an existing fit; twasWeightsPipeline gates
    # susie-family tokens up front, so a NULL fit here is a caller error, not
    # an invitation to run susie.
    data(eqtlRegionExample)
    X <- eqtlRegionExample$X[, 1:30]
    y <- eqtlRegionExample$yRes
    expect_error(susieWeights(X, y), "no 'susie' fit supplied")
    expect_error(susieAshWeights(X, y), "no 'susieAsh' fit supplied")
    expect_error(susieInfWeights(X, y), "no 'susieInf' fit supplied")
})

test_that("susieWeights returns zeros when fit lacks alpha/mu", {
    fake_fit <- list(pip = rep(0.01, 5))
    result <- susieWeights(susieFit = fake_fit)
    expect_equal(result, rep(0, 5))
})

test_that("susieWeights checks dimension mismatch", {
    set.seed(42)
    X <- matrix(rnorm(100), 20, 5)
    fake_fit <- list(pip = rep(0.01, 10))
    expect_error(
        susieWeights(X = X, susieFit = fake_fit),
        "susieWeights: the fit is on 10 variants, but `X` has 5 columns"
    )
})

# =============================================================================
# susieAshWeights
# =============================================================================

test_that("susieAshWeights returns zeros without proper fit structure", {
    fake_fit <- list(pip = rep(0.01, 5))
    result <- susieAshWeights(susieAshFit = fake_fit)
    expect_equal(result, rep(0, 5))
})

# =============================================================================
# susieInfWeights
# =============================================================================

test_that("susieInfWeights returns zeros without proper fit structure", {
    fake_fit <- list(pip = rep(0.01, 5))
    result <- susieInfWeights(susieInfFit = fake_fit)
    expect_equal(result, rep(0, 5))
})

# ---- susieWeights ----
test_that("susieWeights with alpha, mu and scale factors calls coef.susie", {
    p <- 5
    L <- 2
    mock_fit <- list(
        alpha = matrix(
            c(
                0.9,
                0.05,
                0.02,
                0.02,
                0.01,
                0.1,
                0.1,
                0.6,
                0.1,
                0.1
            ),
            nrow = L,
            ncol = p,
            byrow = TRUE
        ),
        mu = matrix(
            c(
                2.0,
                0.1,
                0.05,
                0.03,
                0.01,
                0.5,
                0.2,
                1.5,
                0.1,
                0.05
            ),
            nrow = L,
            ncol = p,
            byrow = TRUE
        ),
        X_column_scale_factors = rep(1.0, p),
        pip = runif(p),
        intercept = 0
    )
    result <- susieWeights(susieFit = mock_fit)
    expect_length(result, p)
    expect_true(is.numeric(result))
    expect_true(any(result != 0))
})

# ---- susieAshWeights / susieInfWeights ----
# The fit is each extractor's third argument (susieAshFit / susieInfFit).
test_that("susieAshWeights / susieInfWeights error on dimension mismatch", {
    mock_fit <- list(pip = c(0.1, 0.2))
    X <- matrix(rnorm(30), nrow = 10, ncol = 3)
    for (fn in c("susieAshWeights", "susieInfWeights")) {
        expect_error(
            exec(fn, X, NULL, mock_fit),
            "the fit is on 2 variants, but `X` has 3 columns",
            info = fn
        )
    }
})

test_that("susieAshWeights / susieInfWeights add theta to the sparse part", {
    # The weights are coef.susie() without its intercept: the mappable
    # effect colSums(alpha * mu) plus the fit's theta, on the X scale.
    p <- 4
    L <- 2
    set.seed(5)
    fit <- list(
        alpha = matrix(runif(L * p), nrow = L, ncol = p),
        mu = matrix(rnorm(L * p), nrow = L, ncol = p),
        theta = rnorm(p),
        X_column_scale_factors = c(1, 2, 0.5, 1),
        pip = runif(p),
        intercept = 0.7
    )
    want <- (colSums(fit$alpha * fit$mu) + fit$theta) /
        fit$X_column_scale_factors
    for (fn in c("susieAshWeights", "susieInfWeights")) {
        expect_equal(exec(fn, NULL, NULL, fit), want, info = fn)
    }
})

# =============================================================================
# postprocessFinemappingFits: V = NULL branch
# =============================================================================

# Helper: build a minimal synthetic SuSiE-family output for post-processing
makeFakeSusieOutput <- function(p = 5, maxNumSingleEffects = 3, has_V = TRUE) {
    vnames <- paste0("chr1:", seq_len(p), ":A:G")
    out <- list(
        pip = setNames(rep(0.01, p), vnames),
        alpha = matrix(1 / p, nrow = maxNumSingleEffects, ncol = p),
        lbf_variable = matrix(0, nrow = maxNumSingleEffects, ncol = p),
        sets = list(
            cs = NULL,
            requestedCoverage = 0.95
        ),
        niter = 10
    )
    if (has_V) {
        out$V <- rep(1, maxNumSingleEffects)
    }
    out
}

test_that("postprocessFinemappingFits keeps all effects when V is NULL", {
    skip_if_not_installed("susieR")
    p <- 5
    L <- 3
    fake_output <- makeFakeSusieOutput(
        p,
        maxNumSingleEffects = L,
        has_V = FALSE
    )
    R <- diag(p)
    colnames(R) <- rownames(R) <- names(fake_output$pip)
    post <- postprocessFinemappingFits(
        fits = list(
            susieRss = pecotmr:::.setFinemappingFitClass(
                fake_output,
                "susieRss"
            )
        ),
        dataX = R,
        dataY = list(z = rnorm(p)),
        credibleSetParam = CredibleSetParam(
            coverage = 0.95
        )
    )
    result <- formatFinemappingOutput(post, primaryMethod = "susieRss")
    trimmed <- pecotmr:::.fmrPartsSusieFit(result$finemappingEntry)
    # With V=NULL, eff_idx = 1:L, so trimmed alpha should keep all L rows
    expect_equal(nrow(trimmed$alpha), L)
    # V should be NULL in trimmed output
    expect_null(trimmed$V)
})

# =============================================================================
# postprocessFinemappingFits: mvsusie output (outcome_names, coef, clfsr)
# =============================================================================

test_that("postprocessing keeps mvsusie's outcome_names, coef and clfsr", {
    skip_if_not_installed("susieR")
    skip_if_not_installed("mvsusieR")
    p <- 5
    L <- 3
    R <- 2
    vnames <- paste0("chr1:", seq_len(p), ":A:G")
    cnames <- paste0("cond_", seq_len(R))
    fake_coef <- matrix(rnorm((p + 1) * R), nrow = p + 1, ncol = R)

    fake_output <- list(
        pip = setNames(rep(0.01, p), vnames),
        alpha = matrix(1 / p, nrow = L, ncol = p),
        lbf_variable = matrix(0, nrow = L, ncol = p),
        sets = list(cs = NULL, requestedCoverage = 0.95),
        niter = 10,
        V = rep(1, L),
        outcome_names = cnames,
        conditional_lfsr = array(0.5, dim = c(L, p, R))
    )

    n <- 20
    X <- matrix(rnorm(n * p), n, p)
    colnames(X) <- vnames

    local_mocked_bindings(
        coef.mvsusie = function(...) fake_coef,
        .package = "mvsusieR"
    )

    post <- postprocessFinemappingFits(
        fits = list(
            mvsusie = pecotmr:::.setFinemappingFitClass(fake_output, "mvsusie")
        ),
        dataX = X,
        dataY = NULL,
        xScalar = 1,
        yScalar = 1,
        credibleSetParam = CredibleSetParam(
            coverage = 0.95
        )
    )
    result <- formatFinemappingOutput(post, primaryMethod = "mvsusie")

    # outcome_names should be stored as contextNames
    expect_equal(result$contextNames, cnames)
    trimmed <- pecotmr:::.fmrPartsSusieFit(result$finemappingEntry)
    # coef should come from mvsusieR::coef.mvsusie
    expect_equal(trimmed$coef, fake_coef[-1, , drop = FALSE])
    # conditional_lfsr should be trimmed to eff_idx
    expect_equal(dim(trimmed$clfsr), c(L, p, R))
})

test_that("formatFinemappingOutput does not duplicate top loci variants", {
    top_loci <- data.frame(
        variant_id = sprintf("chr1:%d:A:G", 100L * (1:4)),
        CS_95_susie = c(0L, 1L, NA_integer_, 0L),
        pip_susie = c(0.2, 0.005, 0.001, 0),
        stringsAsFactors = FALSE
    )
    vids <- sprintf("chr1:%d:A:G", 100L * (1:4))
    fm <- FineMappingRow(
        variantIds = vids,
        susieFit = list(pip = 1:4),
        topLoci = data.frame(
            variant_id = vids,
            pip = rep(0, 4L),
            stringsAsFactors = FALSE
        )
    )
    post <- list(
        finemappingResults = list(
            susie = list(
                finemappingEntry = fm
            )
        ),
        top_loci = top_loci
    )
    out <- formatFinemappingOutput(post, "susie")
    expect_false("top_loci_variants" %in% names(out))
    expect_equal(
        unique(out$top_loci$variant_id),
        sprintf("chr1:%d:A:G", 100L * (1:4))
    )
})

.makeUnivariateData <- function(
    seed = 42,
    n = 300,
    p = 50,
    effect_idx = integer(0),
    effect_size = NULL
) {
    set.seed(seed)
    X <- matrix(rnorm(n * p), n, p)
    colnames(X) <- sprintf("chr1:%d:G:A", seq_len(p))
    beta <- rep(0, p)
    if (length(effect_idx) > 0) {
        if (is.null(effect_size)) {
            effect_size <- rep(1.5, length(effect_idx))
        }
        beta[effect_idx] <- effect_size
    }
    y <- as.numeric(X %*% beta) + rnorm(n, sd = 0.5)
    list(X = X, y = y)
}

test_that(".translate_legacy_top_loci_cs_columns renames pip_susie to pip", {
    new_format <- data.frame(
        variant_id = c("chr1:100:A:G", "chr1:200:A:G"),
        pip_susie = c(0.9, 0.1),
        CS_95_susie = c(1, 0),
        pip_susie_inf = c(0.8, 0.2),
        CS_95_susie_inf = c(1, 0),
        stringsAsFactors = FALSE
    )
    out <- pecotmr:::.translateLegacyTopLociCsColumns(new_format)
    expect_true("pip" %in% colnames(out))
    expect_false("pip_susie" %in% colnames(out))
    # The susieInf and CS columns are untouched
    expect_true("pip_susie_inf" %in% colnames(out))
    expect_true("CS_95_susie" %in% colnames(out))
    expect_true("CS_95_susie_inf" %in% colnames(out))
})

test_that(".translate_legacy_top_loci_cs_columns leaves a pip column alone", {
    legacy <- data.frame(
        variant_id = c("chr1:100:A:G", "chr1:200:A:G"),
        pip = c(0.9, 0.1),
        cs_coverage_0.95 = c(1, 0),
        stringsAsFactors = FALSE,
        check.names = FALSE
    )
    out <- pecotmr:::.translateLegacyTopLociCsColumns(legacy)
    expect_true("pip" %in% colnames(out))
    expect_true("CS_95_susie" %in% colnames(out)) # legacy cs_coverage rename
    expect_false("cs_coverage_0.95" %in% colnames(out))
    expect_false("pip_susie" %in% colnames(out)) # no double-conversion
})


# ============================================================================
# Unified top-loci (buildTopLoci): schema, CS columns and coverage handling
# ============================================================================

.UNIFIED_TOP_LOCI_COLS <- c(
    "variant_id",
    "chrom",
    "pos",
    "A1",
    "A2",
    "N",
    "af",
    "marginal_beta",
    "marginal_se",
    "marginal_z",
    # Whether the SOURCE supplied z, which is what GWAS-VCF's `EZ` means: a
    # Wald z pecotmr derived from beta/se must not be published as provided.
    "marginal_z_supplied",
    "marginal_p",
    "pip",
    "posterior_mean",
    "posterior_sd",
    # The infinitesimal half of posterior_mean (susieInf / susieAsh), which
    # coef.susie() already summed into it; 0 for methods without one.
    "posterior_theta",
    "logBF",
    # CS columns are derived from the coverages the pipeline produced; for the
    # default coverages (0.95/0.70/0.50) memberships lead, then purities.
    "cs_95",
    "cs_70",
    "cs_50",
    "cs_95_purity",
    "cs_70_purity",
    "cs_50_purity",
    # per-CS variant-level default column (alpha in the assigned CS's effect)
    "within_cs_pip",
    "method",
    "gene",
    "event",
    "grange_start",
    "grange_end"
)

# Synthesize a SuSiE-like fit + cs_tables with explicit per-coverage CS
# membership. `cs_at_cov` is a named list keyed by coverage value (e.g.
# `"0.95"`); each element is a list of integer vectors, one per CS at that
# coverage. The CS numbering is 1-based per coverage. PIP values are filled
# from `pip` (variants outside the CS get small non-zero PIP so they can be
# retained or dropped via `signal_cutoff`).
.fakeFitAndCs <- function(
    variant_ids,
    cs_at_cov,
    cs_purity_value = 0.85,
    pip = NULL,
    nSamples = 100,
    n_variants = NULL,
    gene = "ENSG00000179403"
) {
    p <- length(variant_ids)
    if (is.null(n_variants)) {
        n_variants <- p
    }
    if (is.null(pip)) {
        pip <- seq(0.6, 0.9, length.out = p)
    }
    # alpha must be L x p so colSums(alpha * mu) is well-defined. We use one
    # row whose values are normalized PIPs.
    alpha <- matrix(pip / sum(pip), nrow = 1, ncol = p)
    mu <- matrix(0.5, nrow = 1, ncol = p)
    mu2 <- mu^2 + 0.1
    fit <- list(
        pip = setNames(pip, variant_ids),
        alpha = alpha,
        mu = mu,
        mu2 = mu2
    )

    cs_tables <- map(names(cs_at_cov), function(cov_str) {
        cs_list <- cs_at_cov[[cov_str]]
        if (is.null(cs_list)) {
            cs_list <- list()
        }
        n_cs <- length(cs_list)
        if (n_cs > 0L) {
            names(cs_list) <- paste0("L", seq_len(n_cs))
        }
        purity_df <- if (n_cs > 0L) {
            data.frame(
                min.abs.corr = rep(cs_purity_value, n_cs),
                mean.abs.corr = rep(cs_purity_value, n_cs),
                median.abs.corr = rep(cs_purity_value, n_cs)
            )
        } else {
            data.frame(
                min.abs.corr = numeric(0),
                mean.abs.corr = numeric(0),
                median.abs.corr = numeric(0)
            )
        }
        list(
            sets = list(
                cs = cs_list,
                cs_index = seq_len(n_cs),
                requestedCoverage = as.numeric(cov_str),
                purity = purity_df
            ),
            cs_corr = if (n_cs > 0L) {
                map(seq_len(n_cs), function(i) {
                    matrix(c(1, cs_purity_value, cs_purity_value, 1), nrow = 2)
                })
            } else {
                NULL
            },
            pip = fit$pip
        )
    })
    attr(cs_tables, "coverage") <- as.numeric(names(cs_at_cov))

    X <- matrix(0, nrow = nSamples, ncol = n_variants)
    rownames(X) <- paste0("sample", seq_len(nSamples))
    if (n_variants == length(variant_ids)) {
        colnames(X) <- variant_ids
    }
    Y <- matrix(
        0,
        nrow = nSamples,
        ncol = 1,
        dimnames = list(paste0("sample", seq_len(nSamples)), gene)
    )
    list(
        fit = fit,
        cs_tables = cs_tables,
        variantNames = variant_ids,
        data_x = X,
        data_y = Y
    )
}

.runBuildTopLoci <- function(
    inp,
    method = "susie",
    signalCutoff = 0.05,
    af = NULL,
    sumstats = NULL,
    otherQuantities = NULL,
    region = NULL
) {
    # `signalCutoff` has to go to buildTopLoci's OWN formal: that is the one
    # the PIP filter reads, and it is what the pipeline unpacks from
    # CredibleSetParam before calling here. Setting it only on the param --
    # which this helper used to do -- left every caller's cutoff inert, so a
    # test asking for 0.5 was silently testing no filtering at all.
    buildTopLoci(
        fit = inp$fit,
        csTables = inp$cs_tables,
        variantNames = inp$variantNames,
        sumstats = sumstats,
        af = af,
        method = method,
        signalCutoff = signalCutoff,
        dataY = inp$data_y,
        otherQuantities = otherQuantities,
        region = region,
        credibleSetParam = CredibleSetParam(
            signalCutoff = signalCutoff
        )
    )
}

test_that("buildTopLoci returns the fixed schema in order with stable dtypes", {
    # `.emptyTopLoci` is a package-internal helper. Use the namespace lookup
    # so the test works both source-loaded and after R CMD INSTALL.
    empty_fn <- if (
        exists(
            ".emptyTopLoci",
            envir = asNamespace("pecotmr"),
            inherits = FALSE
        )
    ) {
        get(".emptyTopLoci", envir = asNamespace("pecotmr"))
    } else {
        get(".emptyTopLoci", envir = .GlobalEnv)
    }
    out <- empty_fn()
    expect_equal(names(out), .UNIFIED_TOP_LOCI_COLS)
    expect_equal(nrow(out), 0L)
    expect_true(is.character(out$variant_id))
    expect_true(is.character(out$chrom))
    expect_true(is.integer(out$pos))
    expect_true(is.character(out$A1))
    expect_true(is.character(out$A2))
    expect_true(is.numeric(out$N))
    expect_true(is.numeric(out$af))
    expect_true(is.numeric(out$marginal_beta))
    expect_true(is.numeric(out$marginal_se))
    expect_true(is.numeric(out$marginal_z))
    expect_true(is.numeric(out$marginal_p))
    expect_true(is.numeric(out$pip))
    expect_true(is.numeric(out$posterior_mean))
    expect_true(is.numeric(out$posterior_sd))
    expect_true(is.character(out$cs_95))
    expect_true(is.character(out$cs_70))
    expect_true(is.character(out$cs_50))
    expect_true(is.numeric(out$cs_95_purity))
    expect_true(is.character(out$method))
    expect_true(is.character(out$gene))
    expect_true(is.character(out$event))
    expect_true(is.integer(out$grange_start))
    expect_true(is.integer(out$grange_end))
})

test_that("buildTopLoci conditionIdx slices mvsusie's 3-D posterior", {
    set.seed(1)
    L <- 2L
    p <- 3L
    R <- 2L
    alpha <- matrix(c(0.7, 0.2, 0.1, 0.6, 0.2, 0.2), nrow = L, ncol = p)
    mu <- array(rnorm(L * p * R), dim = c(L, p, R))
    mu2 <- mu^2 + 0.1
    fit <- list(
        alpha = alpha,
        mu = mu,
        mu2 = mu2,
        pip = 1 - apply(1 - alpha, 2, prod)
    )
    vids <- c("1:100:A:G", "1:200:C:T", "1:300:G:A")
    cst <- list(
        list(sets = list(cs = list())),
        list(sets = list(cs = list())),
        list(sets = list(cs = list()))
    )
    attr(cst, "coverage") <- c(0.95, 0.70, 0.50)
    tl1 <- buildTopLoci(
        fit,
        cst,
        variantNames = vids,
        method = "mvsusie",
        conditionIdx = 1L
    )
    tl2 <- buildTopLoci(
        fit,
        cst,
        variantNames = vids,
        method = "mvsusie",
        conditionIdx = 2L
    )
    tl0 <- buildTopLoci(fit, cst, variantNames = vids, method = "mvsusie")
    # Each conditionIdx yields THAT condition's posterior
    # (colSums(alpha*mu[,,r])).
    expect_equal(tl1$posterior_mean, colSums(alpha * mu[,, 1]))
    expect_equal(tl2$posterior_mean, colSums(alpha * mu[,, 2]))
    expect_false(isTRUE(all.equal(tl1$posterior_mean, tl2$posterior_mean)))
    expect_true(all(is.finite(tl1$posterior_sd)))
    # PIP is shared across conditions (mvSuSiE inclusion is joint).
    expect_equal(tl1$pip, tl2$pip)
    # A 3-D fit without a conditionIdx leaves the per-variant posterior NA.
    expect_true(all(is.na(tl0$posterior_mean)))
})

test_that("buildTopLoci reads an mvsusieInf theta at its condition", {
    set.seed(1)
    alpha <- matrix(c(0.7, 0.2, 0.1, 0.6, 0.2, 0.2), nrow = 2L, ncol = 3L)
    mu <- array(rnorm(12L), dim = c(2L, 3L, 2L))
    # Variants x conditions, as mvsusieR gives the unmappable effects.
    theta <- matrix(c(0.1, -0.2, 0.05, 0.3, 0, -0.1), 3L, 2L)
    fit <- list(
        alpha = alpha,
        mu = mu,
        mu2 = mu^2 + 0.1,
        theta = theta,
        pip = 1 - apply(1 - alpha, 2, prod)
    )
    tl <- buildTopLoci(
        fit,
        NULL,
        variantNames = c("1:100:A:G", "1:200:C:T", "1:300:G:A"),
        method = "mvsusieInf",
        conditionIdx = 2L
    )
    expect_equal(tl$posterior_theta, theta[, 2L])
    expect_equal(tl$posterior_mean, colSums(alpha * mu[,, 2]) + theta[, 2L])
})

test_that("buildTopLoci: mvsusie per-condition lfsr + effect (long)", {
    L <- 2L
    p <- 4L
    R <- 2L
    vids <- c("chr1:100:A:G", "chr1:200:C:T", "chr1:300:G:A", "chr1:400:T:C")
    alpha <- matrix(0.1, L, p)
    alpha[1, 1:2] <- c(0.6, 0.3)
    mu <- array(0.3, c(L, p, R))
    mu2 <- array(1.2, c(L, p, R))
    pip <- c(0.6, 0.4, 0.05, 0.04)
    coef <- matrix(
        c(0.5, 0.4, 0.1, 0.05, 0.2, 0.1, 0.02, 0.01),
        p,
        R,
        dimnames = list(vids, c("c1", "c2"))
    )
    # conditional_lfsr is the raw-fit field name (trimmed fits rename it
    # `clfsr`).
    clfsr <- array(0.5, c(L, p, R))
    clfsr[1, 1, 1] <- 0.001
    clfsr[1, 2, 1] <- 0.02
    clfsr[1, 1, 2] <- 0.30
    clfsr[1, 2, 2] <- 0.40
    fit <- list(
        pip = pip,
        alpha = alpha,
        mu = mu,
        mu2 = mu2,
        coef = coef,
        conditional_lfsr = clfsr,
        V = rep(1, L)
    )
    class(fit) <- c("mvsusie", "susie")
    cst <- list(
        list(
            sets = list(
                cs = list(L1 = c(1L, 2L)),
                purity = data.frame(min.abs.corr = 0.9)
            )
        ),
        list(sets = list(cs = list())),
        list(sets = list(cs = list()))
    )
    attr(cst, "coverage") <- c(0.95, 0.70, 0.50)

    tl1 <- buildTopLoci(
        fit,
        cst,
        variantNames = vids,
        method = "mvsusie",
        conditionIdx = 1L
    )
    expect_true(is_in("lfsr", names(tl1)))
    expect_true(is.numeric(tl1$lfsr))
    # `conditional_effect` is gone: it was coef[, condition] / pip, and the
    # posterior mean is on coef()'s scale now, so the table already held it.
    expect_false(is_in("conditional_effect", names(tl1)))
    # lfsr populated ONLY for the 0.95 CS variants, from clfsr[L, variant,
    # condition]
    expect_equal(tl1$lfsr[1:2], c(0.001, 0.02))
    expect_true(all(is.na(tl1$lfsr[3:4])))
    # conditionIdx = 2 selects the other condition's coef + clfsr slice
    tl2 <- buildTopLoci(
        fit,
        cst,
        variantNames = vids,
        method = "mvsusie",
        conditionIdx = 2L
    )
    expect_equal(tl2$lfsr[1:2], c(0.30, 0.40))
    # univariate fit (no conditionIdx) keeps the base schema, no extra columns
    tl0 <- buildTopLoci(fit, cst, variantNames = vids, method = "susie")
    expect_false(any(c("conditional_effect", "lfsr") %in% names(tl0)))
})

test_that("theta is the posterior effect's infinitesimal part, not an extra", {
    nV <- 12
    th <- rnorm(nV, sd = 0.05)
    fit <- .thetaFit(nV, th)
    vids <- sprintf("chr1:%d:A:T", seq_len(nV) * 1000)
    tl <- buildTopLoci(
        fit = fit,
        csTables = NULL,
        variantNames = vids,
        method = "susie_inf"
    )
    sparse <- colSums(fit$alpha * fit$mu)
    # coef.susie() sums the sparse and infinitesimal terms, so the published
    # effect ALREADY contains theta -- publishing theta only exposes the split.
    expect_equal(tl$posterior_mean, sparse + th, tolerance = 1e-10)
    expect_equal(tl$posterior_theta, th, tolerance = 1e-10)
    expect_equal(
        tl$posterior_mean - tl$posterior_theta,
        sparse,
        tolerance = 1e-10
    )
})

test_that("a fit with no infinitesimal term reports theta = 0, not NA", {
    tl <- buildTopLoci(
        fit = .thetaFit(12),
        csTables = NULL,
        variantNames = sprintf("chr1:%d:A:T", seq_len(12) * 1000),
        method = "susie"
    )
    expect_true(all(tl$posterior_theta == 0))
    expect_false(anyNA(tl$posterior_theta))
})

test_that("buildTopLoci takes CS columns from the actual coverages", {
    vids <- c("chr1:100:A:G", "chr1:200:C:T", "chr1:300:G:A")
    fit <- list(
        alpha = matrix(c(0.7, 0.2, 0.1), 1, 3),
        mu = matrix(0.3, 1, 3),
        mu2 = matrix(1.2, 1, 3),
        pip = c(0.7, 0.2, 0.1)
    )
    class(fit) <- "susie"
    mkCt <- function(cs, pu) {
        list(sets = list(cs = cs, purity = data.frame(min.abs.corr = pu)))
    }
    # Non-default coverages must NOT be silently dropped or mislabeled as
    # 0.95/0.70/0.50.
    cst <- list(mkCt(list(L1 = c(1L, 2L)), 0.85), mkCt(list(), numeric()))
    attr(cst, "coverage") <- c(0.9, 0.8)
    tl <- buildTopLoci(fit, cst, variantNames = vids, method = "susie")
    expect_true(all(
        c("cs_90", "cs_80", "cs_90_purity", "cs_80_purity") %in% names(tl)
    ))
    expect_false(any(c("cs_95", "cs_70", "cs_50") %in% names(tl)))
    expect_equal(tl$cs_90, c("susie_1", "susie_1", "susie_0"))
    expect_equal(tl$cs_90_purity, c(0.85, 0.85, 0))
    # Default coverages still yield cs_95/70/50 plus a purity column per
    # coverage.
    cst2 <- list(
        mkCt(list(L1 = c(1L, 2L)), 0.9),
        mkCt(list(), numeric()),
        mkCt(list(), numeric())
    )
    attr(cst2, "coverage") <- c(0.95, 0.70, 0.50)
    tl2 <- buildTopLoci(fit, cst2, variantNames = vids, method = "susie")
    expect_true(all(
        c(
            "cs_95",
            "cs_70",
            "cs_50",
            "cs_95_purity",
            "cs_70_purity",
            "cs_50_purity"
        ) %in%
            names(tl2)
    ))
})

test_that("buildTopLoci: per-variant logBF is the max single-effect lbf", {
    vids <- c("chr1:100:A:G", "chr1:200:C:T", "chr1:300:G:A")
    # L=2 effects x p=3
    lbf <- matrix(c(2.0, 0.1, -1.0, 0.5, 3.0, 0.2), nrow = 2, byrow = TRUE)
    fit <- list(
        alpha = matrix(c(0.7, 0.2, 0.1, 0.3, 0.4, 0.3), 2, 3),
        mu = matrix(0.3, 2, 3),
        mu2 = matrix(1.2, 2, 3),
        pip = c(0.7, 0.5, 0.3),
        lbf_variable = lbf
    )
    class(fit) <- "susie"
    cst <- list(
        list(sets = list(cs = list())),
        list(sets = list(cs = list())),
        list(sets = list(cs = list()))
    )
    attr(cst, "coverage") <- c(0.95, 0.70, 0.50)
    tl <- buildTopLoci(fit, cst, variantNames = vids, method = "susie")
    expect_true("logBF" %in% names(tl))
    expect_equal(tl$logBF, apply(lbf, 2, max)) # c(2.0, 3.0, 0.2)
    # surfaced through topLoci's projection too
    e <- FineMappingRow(variantIds = vids, susieFit = fit, topLoci = tl)
    expect_true("logBF" %in% names(.fmrRowTopLoci(e, signalCutoff = 0)))
})

test_that("buildTopLoci emits the fixed columns in order on a non-empty fit", {
    variant_ids <- c("chr1:100:A:G", "chr1:200:C:T")
    inp <- .fakeFitAndCs(
        variant_ids,
        cs_at_cov = list(
            "0.95" = list(c(1L, 2L)),
            "0.7" = list(c(1L, 2L)),
            "0.5" = list(c(1L, 2L))
        ),
        nSamples = 419
    )
    other_q <- list(condition_id = "Ast_DeJager_eQTL")
    out <- .runBuildTopLoci(
        inp,
        method = "susie",
        sumstats = list(betahat = c(0.2, -0.1), sebetahat = c(0.05, 0.04)),
        af = c(0.10, 0.25),
        otherQuantities = other_q,
        region = GenomicRanges::GRanges("chr10:10823338-14348298")
    )
    expect_equal(names(out), .UNIFIED_TOP_LOCI_COLS)
    expect_equal(unique(out$gene), "ENSG00000179403")
    expect_equal(unique(out$event), "Ast_DeJager_eQTL_ENSG00000179403")
    expect_equal(unique(out$grange_start), 10823338L)
    expect_equal(unique(out$grange_end), 14348298L)
    expect_equal(unique(out$N), 419L)
    expect_equal(unique(out$method), "susie")
})

test_that("buildTopLoci: RSS per-variant N threads; list dataY isn't 1", {
    # Regression for top_loci$N == 1 on the RSS path: dataY = list(z = ...) made
    # as.matrix() collapse to a 1x1 cell, so nrow (and every N) was 1. The
    # per-variant effective N must instead be threaded into the N column.
    variant_ids <- c("chr1:100:A:G", "chr1:200:C:T", "chr1:300:A:T")
    inp <- .fakeFitAndCs(
        variant_ids,
        cs_at_cov = list(
            "0.95" = list(c(1L, 2L, 3L)),
            "0.7" = list(c(1L, 2L, 3L)),
            "0.5" = list(c(1L, 2L, 3L))
        ),
        nSamples = 5,
        n_variants = length(variant_ids)
    )
    perVarN <- c(233257L, 250000L, 283145L)

    # (3a) list dataY + a per-variant n -> N is exactly that per-variant vector.
    out <- buildTopLoci(
        fit = inp$fit,
        csTables = inp$cs_tables,
        variantNames = inp$variantNames,
        af = NULL,
        n = perVarN,
        method = "susie",
        dataY = list(z = rnorm(length(variant_ids))),
        credibleSetParam = CredibleSetParam(
            signalCutoff = 0
        )
    )
    ord <- match(variant_ids, out$variant_id)
    expect_equal(out$N[ord], perVarN)
    expect_false(any(out$N == 1L))

    # (3b) list dataY + no n -> N is NA (unknown), never the collapsed 1.
    out_na <- buildTopLoci(
        fit = inp$fit,
        csTables = inp$cs_tables,
        variantNames = inp$variantNames,
        af = NULL,
        method = "susie",
        dataY = list(z = rnorm(length(variant_ids))),
        credibleSetParam = CredibleSetParam(
            signalCutoff = 0
        )
    )
    expect_true(is.numeric(out_na$N))
    expect_true(all(is.na(out_na$N)))
})

test_that("buildTopLoci: individual-level vector dataY fills N with nSamples", {
    # Regression companion to the RSS case above. The guard that stopped a LIST
    # dataY collapsing to 1 was written as "must be a matrix", which also
    # excluded the individual-level path's bare numeric outcome vector -- so
    # every top_loci N there silently became NA instead of the sample count.
    variant_ids <- c("chr1:100:A:G", "chr1:200:C:T", "chr1:300:A:T")
    inp <- .fakeFitAndCs(
        variant_ids,
        cs_at_cov = list(
            "0.95" = list(c(1L, 2L, 3L)),
            "0.7" = list(c(1L, 2L, 3L)),
            "0.5" = list(c(1L, 2L, 3L))
        ),
        nSamples = 5,
        n_variants = length(variant_ids)
    )
    tl <- function(y) {
        buildTopLoci(
            fit = inp$fit,
            csTables = inp$cs_tables,
            variantNames = inp$variantNames,
            af = NULL,
            method = "susie",
            dataY = y,
            credibleSetParam = CredibleSetParam(
                signalCutoff = 0
            )
        )
    }
    nSamp <- 49L
    y <- rnorm(nSamp)
    # A bare numeric vector holds one value per SAMPLE: it IS the n x 1 column.
    expect_equal(unique(tl(y)$N), nSamp)
    expect_false(any(is.na(tl(y)$N)))
    # ... and must agree with the equivalent explicit one-column matrix.
    expect_equal(tl(y)$N, tl(matrix(y, ncol = 1))$N)
    # The list form still carries no sample count, so N stays NA.
    expect_true(all(is.na(tl(list(z = rnorm(length(variant_ids))))$N)))
})

test_that("buildTopLoci fullFit: within_cs_pip and wide per-CS matrices", {
    vn <- paste0("chr1:", (1:5) * 100, ":A:G")
    L <- 2L
    P <- 5L
    alpha <- matrix(0.1, L, P)
    alpha[1, 1:2] <- c(0.5, 0.4)
    alpha[2, 3:4] <- c(0.5, 0.4)
    lbf <- matrix(
        c(3, 2.5, 0.1, 0.1, 0, 0.1, 0.1, 2, 1.8, 0),
        L,
        P,
        byrow = TRUE
    )
    # NON-UNIT, per-variant scale factors so the mu/scale (and mu2/scale^2)
    # UNSCALING is actually exercised — rep(1, P) would let a multiply-vs-divide
    # or per-variant misalignment bug pass silently.
    scale <- c(2, 4, 0.5, 1, 5)
    fit <- list(
        alpha = alpha,
        mu = matrix(0.3, L, P),
        mu2 = matrix(1.2, L, P),
        pip = c(0.6, 0.5, 0.4, 0.4, 0.02),
        V = c(0.8, 0.5),
        lbf_variable = lbf,
        X_column_scale_factors = scale,
        sets = list(
            purity = data.frame(
                min.abs.corr = c(0.9, 0.3),
                mean.abs.corr = c(0.95, 0.4),
                row.names = c("L1", "L2")
            )
        )
    )
    class(fit) <- "susie"
    cst <- list(
        list(
            sets = list(
                cs = list(L1 = c(1L, 2L), L2 = c(3L, 4L)),
                purity = data.frame(min.abs.corr = c(0.9, 0.3))
            )
        ),
        list(sets = list(cs = list())),
        list(sets = list(cs = list()))
    )
    attr(cst, "coverage") <- c(0.95, 0.7, 0.5)

    # Default: within_cs_pip = alpha in the assigned CS's effect (NA for non-CS
    # row 5).
    tl0 <- buildTopLoci(fit, cst, variantNames = vn, method = "susie")
    expect_true("within_cs_pip" %in% names(tl0))
    expect_false(any(grepl("_cs[0-9]", names(tl0))))
    expect_equal(tl0$within_cs_pip, c(0.5, 0.4, 0.5, 0.4, NA_real_))

    # fullFit + all matrices: wide per-CS alpha / lbf / effect /
    # effect-variance.
    tl1 <- buildTopLoci(
        fit,
        cst,
        variantNames = vn,
        method = "susie",
        credibleSetParam = CredibleSetParam(perCsColumns = "full")
    )
    expect_equal(tl1$within_cs_pip_cs1, alpha[1, ])
    expect_equal(tl1$cs_logbf_cs1, lbf[1, ])
    expect_equal(tl1$cs_effect_cs1, 0.3 / scale) # mu / scale
    # (mu2 - mu^2) / scale^2
    expect_equal(tl1$cs_effect_var_cs1, (1.2 - 0.09) / scale^2)

    # perCsColumns = "alpha": only alpha widened, both passing CS.
    tl2 <- buildTopLoci(
        fit,
        cst,
        variantNames = vn,
        method = "susie",
        credibleSetParam = CredibleSetParam(perCsColumns = "alpha")
    )
    expect_false(any(grepl("^cs_logbf_|^cs_effect_", names(tl2))))
    expect_setequal(
        grep("^within_cs_pip_", names(tl2), value = TRUE),
        c("within_cs_pip_cs1", "within_cs_pip_cs2")
    )
})

test_that("buildTopLoci fullFit on qtlFineMappingExample's real CS", {
    # A genuine chr22 SuSiE fit shipped as a package dataset: region_1/context_1
    # carries a real 42-variant credible set. Exercises within_cs_pip + the
    # alpha-wide column on REAL data (the synthetic case above pins the exact
    # arithmetic; this pins that it flows on a real fit).
    data("qtlFineMappingExample", package = "pecotmr")
    fit <- susieFit(qtlFineMappingExample)
    vn <- colnames(fit$alpha)
    member <- fit$sets$cs$L1 # 42 real CS member indices
    expect_gt(length(member), 1L)

    csTables <- list(list(
        sets = fit$sets,
        cs_corr = fit$cs_corr,
        pip = fit$pip
    ))
    names(csTables) <- formatCsColumn(0.95, method = "susie")
    attr(csTables, "coverage") <- 0.95

    tl <- as.data.frame(buildTopLoci(
        fit,
        csTables,
        variantNames = vn,
        method = "susie",
        credibleSetParam = CredibleSetParam(
            signalCutoff = 0,
            perCsColumns = "alpha"
        )
    ))
    # within_cs_pip is populated for exactly the CS members, = their L1 alpha.
    expect_equal(sum(!is.na(tl$within_cs_pip)), length(member))
    expect_equal(
        tl$within_cs_pip[match(vn[member], tl$variant_id)],
        as.numeric(fit$alpha[1, member])
    )
    # alpha-wide column carries the full effect-1 posterior inclusion vector.
    expect_equal(tl$within_cs_pip_cs1, as.numeric(fit$alpha[1, ]))

    # The shipped fit carries the post-processor's full retained set, so asking
    # for the full matrices does produce the per-effect columns.
    tlFull <- as.data.frame(buildTopLoci(
        fit,
        csTables,
        variantNames = vn,
        method = "susie",
        credibleSetParam = CredibleSetParam(
            signalCutoff = 0,
            perCsColumns = "full"
        )
    ))
    expect_true(any(grepl("^cs_logbf_|^cs_effect_", names(tlFull))))

    # Same request against a fit trimmed to alpha/pip/V/sets is a no-op for the
    # effect columns rather than an error. Trimmed explicitly here: relying on
    # the shipped fixture to be trimmed made this assertion silently change
    # meaning when the fixture was rebuilt through the real post-processor.
    trimmed <- fit[c("alpha", "pip", "V", "sets")]
    class(trimmed) <- class(fit)
    tlF <- as.data.frame(buildTopLoci(
        trimmed,
        csTables,
        variantNames = vn,
        method = "susie",
        credibleSetParam = CredibleSetParam(
            signalCutoff = 0,
            perCsColumns = "full"
        )
    ))
    expect_false(any(grepl("^cs_logbf_|^cs_effect_", names(tlF))))
    expect_true("within_cs_pip_cs1" %in% names(tlF))
})

test_that("buildTopLoci exports af (not MAF), carrying the supplied values", {
    variant_ids <- c("chr1:100:A:G", "chr1:200:C:T")
    inp <- .fakeFitAndCs(
        variant_ids,
        cs_at_cov = list(
            "0.95" = list(c(1L, 2L)),
            "0.7" = list(c(1L, 2L)),
            "0.5" = list(c(1L, 2L))
        ),
        pip = c(0.9, 0.9)
    )
    out <- .runBuildTopLoci(inp, method = "susie", af = c(0.12, 0.87))
    expect_true("af" %in% names(out))
    expect_false("MAF" %in% names(out))
    # Directional effect-allele frequency: value passed through verbatim,
    # not folded to a minor-allele frequency (0.87 retained, not 0.13).
    expect_equal(out$af, c(0.12, 0.87))
})

test_that("buildTopLoci sets af = NA when none is supplied", {
    variant_ids <- c("chr1:100:A:G", "chr1:200:C:T")
    inp <- .fakeFitAndCs(
        variant_ids,
        cs_at_cov = list(
            "0.95" = list(c(1L, 2L)),
            "0.7" = list(c(1L, 2L)),
            "0.5" = list(c(1L, 2L))
        ),
        pip = c(0.9, 0.9)
    )
    out <- .runBuildTopLoci(inp, method = "susie", af = NULL)
    expect_true("af" %in% names(out))
    expect_true(all(is.na(out$af)))
})

.n_cs95 <- function(post) {
    length(setdiff(unique(as.character(post$top_loci$cs_95)), c(NA, "")))
}

test_that("postprocessing passes medianAbsCorr to susie_get_cs (OR logic)", {
    # medianAbsCorr is only meaningful when the installed susieR's susie_get_cs
    # accepts median_abs_corr (GitHub-HEAD susieR; the CRAN/conda-forge build
    # does not yet). Skip rather than error where it is unavailable.
    skip_if_not(
        "median_abs_corr" %in% names(formals(susieR::susie_get_cs)),
        "installed susieR has no median_abs_corr support"
    )
    d <- .makeUnivariateData(seed = 11, effect_idx = c(10, 35))
    fit <- susieR::susie(d$X, d$y, L = 5)
    # A very strict min_abs_corr alone vs the same min_abs_corr OR a lenient
    # median_abs_corr: OR-logic keeps at least as many credible sets.
    pStrict <- postprocessFinemappingFits(
        list(susie = fit),
        dataX = d$X,
        dataY = d$y,
        credibleSetParam = CredibleSetParam(
            coverage = 0.95,
            minAbsCorr = 0.999,
            medianAbsCorr = NULL
        )
    )
    pOr <- postprocessFinemappingFits(
        list(susie = fit),
        dataX = d$X,
        dataY = d$y,
        credibleSetParam = CredibleSetParam(
            coverage = 0.95,
            minAbsCorr = 0.999,
            medianAbsCorr = 0.1
        )
    )
    expect_gte(.n_cs95(pOr), .n_cs95(pStrict))
})

test_that("cs_95, cs_70 and cs_50 are strings '<method>_<idx>'", {
    variant_ids <- c("chr1:100:A:G", "chr1:200:C:T", "chr1:300:T:C")
    # Variants 1 and 2 in CS 1 (at 95), variant 3 in CS 2 (at 95). All three
    # also appear at 70/50 with the same memberships.
    cs_at_cov <- list(
        "0.95" = list(c(1L, 2L), 3L),
        "0.7" = list(c(1L, 2L), 3L),
        "0.5" = list(c(1L, 2L), 3L)
    )
    inp <- .fakeFitAndCs(variant_ids, cs_at_cov, pip = c(0.9, 0.9, 0.9))
    out <- .runBuildTopLoci(inp, method = "susie")
    expect_true(all(grepl("^susie_\\d+$", out$cs_95)))
    expect_true(all(grepl("^susie_\\d+$", out$cs_70)))
    expect_true(all(grepl("^susie_\\d+$", out$cs_50)))
    expect_true(any(out$cs_95 == "susie_1"))
    expect_true(any(out$cs_95 == "susie_2"))
})

test_that("PIP-only variants get '<method>_0' everywhere and purity 0", {
    variant_ids <- c("chr1:100:A:G", "chr1:200:C:T")
    # No CS at any coverage; variant 2 has high PIP so it is retained via
    # signal_cutoff and produces a "<method>_0" row.
    cs_at_cov <- list("0.95" = list(), "0.7" = list(), "0.5" = list())
    inp <- .fakeFitAndCs(variant_ids, cs_at_cov, pip = c(0.02, 0.95))
    out <- .runBuildTopLoci(inp, method = "susie", signalCutoff = 0.5)
    expect_gte(nrow(out), 1L)
    # Every row must have <method>_0 at every coverage and cs_95_purity = 0.
    expect_true(all(out$cs_95 == "susie_0"))
    expect_true(all(out$cs_70 == "susie_0"))
    expect_true(all(out$cs_50 == "susie_0"))
    expect_true(all(out$cs_95_purity == 0))
})

test_that("CS indices are independent across susie and susieInf", {
    d <- .makeUnivariateData(seed = 21, effect_idx = c(15, 35))
    fits <- fitSusieInfThenSusie(d$X, d$y)
    post <- postprocessFinemappingFits(
        fits,
        dataX = d$X,
        dataY = d$y,
        credibleSetParam = CredibleSetParam(
            coverage = 0.95,
            secondaryCoverage = c(0.7, 0.5)
        )
    )
    tl <- post$top_loci
    expect_setequal(unique(tl$method), c("susie", "susieInf"))
    # Each method must only ever emit "<method>_<idx>" strings, never strings
    # from the other method. This is the core safeguard against silent
    # method-mixing.
    susie_rows <- tl[tl$method == "susie", , drop = FALSE]
    susie_inf_rows <- tl[tl$method == "susieInf", , drop = FALSE]
    for (col in c("cs_95", "cs_70", "cs_50")) {
        expect_true(
            all(grepl("^susie_\\d+$", susie_rows[[col]])),
            info = paste("susie rows have wrong prefix in", col)
        )
        expect_true(
            all(grepl("^susie_inf_\\d+$", susie_inf_rows[[col]])),
            info = paste("susieInf rows have wrong prefix in", col)
        )
    }
    # CS indices are not sequenced across methods: if both methods have any
    # CS, each may independently include "<method>_1".
    has_susie_1 <- any(susie_rows$cs_95 == "susie_1")
    has_susie_inf_1 <- any(susie_inf_rows$cs_95 == "susie_inf_1")
    expect_true(has_susie_1 || nrow(susie_rows) == 0L)
    expect_true(has_susie_inf_1 || nrow(susie_inf_rows) == 0L)
    # A variant both methods report gets one row per method, never two.
    expect_equal(anyDuplicated(tl[, c("variant_id", "method")]), 0L)
})

test_that("cs_95_purity is 0 for '<method>_0', else in (0, 1]", {
    variant_ids <- c("chr1:100:A:G", "chr1:200:C:T", "chr1:300:T:C")
    # Variant 1 in CS 1 at 95-cov; variant 2 PIP-only retained; variant 3
    # PIP-only retained.
    cs_at_cov <- list("0.95" = list(1L), "0.7" = list(1L), "0.5" = list(1L))
    inp <- .fakeFitAndCs(
        variant_ids,
        cs_at_cov,
        cs_purity_value = 0.85,
        pip = c(0.9, 0.6, 0.55)
    )
    out <- .runBuildTopLoci(inp, method = "susie", signalCutoff = 0.5)
    expect_true(any(out$cs_95 == "susie_1"))
    expect_true(any(out$cs_95 == "susie_0"))
    in_cs <- out[out$cs_95 != "susie_0", , drop = FALSE]
    not_cs <- out[out$cs_95 == "susie_0", , drop = FALSE]
    expect_true(all(not_cs$cs_95_purity == 0))
    expect_true(all(in_cs$cs_95_purity > 0 & in_cs$cs_95_purity <= 1))
})

test_that("overlapping CSs of one method: a row per variant, smallest wins", {
    variant_ids <- c("chr1:100:A:G")
    # One variant belongs to CS 1 AND CS 2 at 95-cov (overlap).
    cs_at_cov <- list(
        "0.95" = list(1L, 1L),
        "0.7" = list(1L, 1L),
        "0.5" = list(1L, 1L)
    )
    inp <- .fakeFitAndCs(variant_ids, cs_at_cov, pip = 0.9)
    expect_warning(
        out <- .runBuildTopLoci(inp, method = "susie"),
        "in multiple credible sets: L1, L2"
    )
    # Canonical schema is one row per variant. When a variant is in
    # multiple CSs at a coverage, the smallest cs_idx is reported.
    expect_equal(nrow(out), 1L)
    expect_equal(out$variant_id, "chr1:100:A:G")
    expect_equal(out$method, "susie")
    expect_equal(out$cs_95, "susie_1")
})

test_that("formatFinemappingOutput exposes exactly one top_loci field", {
    d <- .makeUnivariateData(seed = 23, effect_idx = c(15, 40))
    fits <- fitSusieInfThenSusie(d$X, d$y)
    post <- postprocessFinemappingFits(
        fits,
        dataX = d$X,
        dataY = d$y,
        credibleSetParam = CredibleSetParam(
            coverage = 0.95
        )
    )
    out <- formatFinemappingOutput(post, primaryMethod = "susie")
    expect_true("top_loci" %in% names(out))
    expect_false("top_loci_long" %in% names(out))
    expect_false("top_loci_export" %in% names(out))
    # The exposed top_loci has the unified schema.
    expect_equal(names(out$top_loci), .UNIFIED_TOP_LOCI_COLS)
})

test_that("postprocessFinemappingFits does not return top_loci_long anywhere", {
    d <- .makeUnivariateData(seed = 24, effect_idx = c(25))
    fit <- susieR::susie(d$X, d$y, L = 5)
    post <- postprocessFinemappingFits(
        list(susie = fit),
        dataX = d$X,
        dataY = d$y,
        credibleSetParam = CredibleSetParam(
            coverage = 0.95
        )
    )
    expect_true("top_loci" %in% names(post))
    expect_false("top_loci_long" %in% names(post))
    expect_equal(names(post$top_loci), .UNIFIED_TOP_LOCI_COLS)
    # No per-method finemappingResults entry should carry a top_loci_long
    # either.
    for (name in names(post$finemappingResults)) {
        expect_false(
            "top_loci_long" %in% names(post$finemappingResults[[name]]),
            info = name
        )
    }
})

test_that("buildTopLoci errors on an invalid variant_id, never fills NA", {
    variant_ids <- c("not_a_valid_id")
    cs_at_cov <- list("0.95" = list(1L), "0.7" = list(1L), "0.5" = list(1L))
    inp <- .fakeFitAndCs(variant_ids, cs_at_cov, pip = 0.9)
    expect_error(.runBuildTopLoci(inp, method = "susie"), "parseVariantId")
})

test_that("buildTopLoci requires `method`", {
    variant_ids <- c("chr1:100:A:G")
    cs_at_cov <- list("0.95" = list(1L), "0.7" = list(1L), "0.5" = list(1L))
    inp <- .fakeFitAndCs(variant_ids, cs_at_cov, pip = 0.9)
    expect_error(
        buildTopLoci(
            fit = inp$fit,
            csTables = inp$cs_tables,
            variantNames = inp$variantNames
        ),
        "method"
    )
})

test_that("formatFinemappingOutput gives finemappingEntry with S4 accessors", {
    d <- .makeUnivariateData(seed = 25, effect_idx = c(20))
    fit <- susieR::susie(d$X, d$y, L = 5)
    post <- postprocessFinemappingFits(
        list(susie = fit),
        dataX = d$X,
        dataY = d$y,
        credibleSetParam = CredibleSetParam(
            coverage = 0.95
        )
    )
    out <- formatFinemappingOutput(post, primaryMethod = "susie")
    expect_true("finemappingEntry" %in% names(out))
    fm <- out$finemappingEntry
    expect_true(
        is.character(pecotmr:::.fmrPartsVariantIds(fm)) &&
            length(pecotmr:::.fmrPartsVariantIds(fm)) == ncol(d$X)
    )
    fit <- pecotmr:::.fmrPartsSusieFit(fm)
    expect_true(is.list(fit) && !is.null(fit$pip))
})

test_that("a missing region gives NA grange columns, not silent omission", {
    variant_ids <- c("chr1:100:A:G")
    cs_at_cov <- list("0.95" = list(1L), "0.7" = list(1L), "0.5" = list(1L))
    inp <- .fakeFitAndCs(variant_ids, cs_at_cov, pip = 0.9)
    out <- .runBuildTopLoci(
        inp,
        method = "susie",
        otherQuantities = list(condition_id = "ctx")
    )
    # grange_* must still be present columns of the schema, with NA values.
    expect_true(all(c("grange_start", "grange_end") %in% names(out)))
    expect_true(all(is.na(out$grange_start)))
    expect_true(all(is.na(out$grange_end)))
    # And event composition still works from gene + condition_id.
    expect_equal(unique(out$event), "ctx_ENSG00000179403")
})

test_that("posterior_mean is colSums(alpha*mu) when the fit records no scale", {
    # The no-scale-factors case: an RSS fit has no X to scale, and a fit run
    # with standardize = FALSE records all-1s, so the quotient below is the
    # identity. The division itself is pinned by the next test.
    variant_ids <- c("chr1:100:A:G", "chr1:200:C:T")
    cs_at_cov <- list(
        "0.95" = list(c(1L, 2L)),
        "0.7" = list(c(1L, 2L)),
        "0.5" = list(c(1L, 2L))
    )
    inp <- .fakeFitAndCs(variant_ids, cs_at_cov, pip = c(0.8, 0.6))
    out <- .runBuildTopLoci(inp, method = "susie")
    expected_mean <- colSums(inp$fit$alpha * inp$fit$mu)
    # The single effects' variances add (susieR's posterior SD).
    expected_se <- sqrt(colSums(
        inp$fit$alpha * inp$fit$mu2 - (inp$fit$alpha * inp$fit$mu)^2
    ))
    # Match per variant index by looking up via variant string.
    for (i in seq_along(variant_ids)) {
        row <- out[out$variant_id == variant_ids[i], , drop = FALSE]
        expect_true(nrow(row) >= 1L)
        expect_equal(
            unique(row$posterior_mean),
            expected_mean[i],
            tolerance = 1e-10
        )
        expect_equal(
            unique(row$posterior_sd),
            expected_se[i],
            tolerance = 1e-10
        )
    }
})


test_that("posterior_mean and posterior_sd are on the SUPPLIED X scale", {
    # `.btlPosterior()` reports what `susieR::coef.susie()` reports:
    # (colSums(alpha*mu) + theta) / X_column_scale_factors. Without the
    # division this column was the only quantity in the package on the
    # standardized scale, so the same fit gave two different "posterior
    # effects" depending on whether you read topLoci() or susieWeights().
    nV <- 3L
    fit <- list(
        alpha = matrix(
            c(0.6, 0.3, 0.1, 0.2, 0.7, 0.1),
            nrow = 2L,
            byrow = TRUE
        ),
        mu = matrix(c(0.5, 1.0, 2.0, 0.4, 0.8, 1.6), nrow = 2L, byrow = TRUE),
        mu2 = matrix(c(0.5, 1.2, 4.2, 0.4, 0.9, 3.0), nrow = 2L, byrow = TRUE),
        X_column_scale_factors = c(0.5, 2, 4)
    )
    meanStd <- colSums(fit$alpha * fit$mu)
    sdStd <- sqrt(colSums(fit$alpha * fit$mu2 - (fit$alpha * fit$mu)^2))
    post <- pecotmr:::.btlPosterior(fit, NULL, nV)
    expect_equal(post$postMean, meanStd / fit$X_column_scale_factors)
    # An SD rescales the way its mean does, but the mu2 identity only holds
    # in the units mu2 is stored in -- so it is computed there, then divided.
    expect_equal(post$postSd, sdStd / fit$X_column_scale_factors)
    # The single effects' variances add, as in susieR's own posterior SD.
    # Both effects weigh every variant here, so squaring the summed mean
    # instead would differ.
    expect_equal(post$postSd, susieR::susie_get_posterior_sd(fit))
    expect_false(isTRUE(all.equal(
        sdStd,
        sqrt(pmax(colSums(fit$alpha * fit$mu2) - meanStd^2, 0))
    )))

    # susieInf / susieAsh carry an infinitesimal term that coef.susie adds in;
    # dropping it would silently change what the posterior effect means.
    withTheta <- `$<-`(fit, "theta", c(0.1, -0.2, 0.05))
    expect_equal(
        pecotmr:::.btlPosterior(withTheta, NULL, nV)$postMean,
        (meanStd + withTheta$theta) / fit$X_column_scale_factors
    )

    # A zero factor can only come from a constant column, which carries no
    # effect: treated as 1 rather than dividing to Inf.
    zeroed <- `$<-`(fit, "X_column_scale_factors", c(0.5, 0, 4))
    expect_true(all(is.finite(
        pecotmr:::.btlPosterior(zeroed, NULL, nV)$postMean
    )))
})

# ---- cal_purity ----
test_that("cal_purity with min method and single element CS", {
    set.seed(42)
    X <- matrix(rnorm(100), nrow = 10, ncol = 10)
    l_cs <- list(c(1))

    result <- pecotmr:::calPurity(l_cs, X, method = "min")
    expect_equal(result[[1]], 1)
})

test_that("cal_purity with min method and multi-element CS", {
    set.seed(42)
    X <- matrix(rnorm(200), nrow = 20, ncol = 10)
    l_cs <- list(c(1, 2, 3))

    result <- pecotmr:::calPurity(l_cs, X, method = "min")
    expect_length(result, 1)
    # Manually compute expected: min off-diagonal |cor|
    cormat <- abs(cor(X[, c(1, 2, 3)]))
    diag(cormat) <- NA
    expect_equal(result[[1]], min(cormat, na.rm = TRUE))
})

test_that("cal_purity with non-min method returns three values", {
    set.seed(42)
    X <- matrix(rnorm(200), nrow = 20, ncol = 10)
    l_cs <- list(c(1, 2, 3))

    result <- pecotmr:::calPurity(l_cs, X, method = "susie")
    expect_length(result[[1]], 3) # min, mean, median
    # Manually compute expected values
    cormat <- abs(cor(X[, c(1, 2, 3)]))
    diag(cormat) <- NA
    vals <- cormat[!is.na(cormat)]
    expect_equal(result[[1]][1], min(vals))
    expect_equal(result[[1]][2], mean(vals))
    expect_equal(result[[1]][3], median(vals))
    # min <= mean and min <= median by definition
    expect_true(result[[1]][1] <= result[[1]][2])
    expect_true(result[[1]][1] <= result[[1]][3])
})

test_that("cal_purity with non-min method single element returns (1,1,1)", {
    X <- matrix(rnorm(100), nrow = 10, ncol = 10)
    l_cs <- list(c(1))

    result <- pecotmr:::calPurity(l_cs, X, method = "susie")
    expect_equal(result[[1]], c(1, 1, 1))
})

test_that("cal_purity with multiple credible sets", {
    set.seed(42)
    X <- matrix(rnorm(200), nrow = 20, ncol = 10)
    l_cs <- list(c(1, 2), c(5, 6, 7))

    result <- pecotmr:::calPurity(l_cs, X, method = "min")
    expect_length(result, 2)
})

# ---- fsusieGetCs ----

test_that("fsusieGetCs creates susie-like sets", {
    set.seed(42)
    X <- matrix(rnorm(200), nrow = 20, ncol = 10)

    fSuSiE_obj <- list(
        cs = list(c(1, 2, 3), c(5, 6)),
        alpha = list(
            c(0.4, 0.3, 0.2, 0.05, 0.02, 0.01, 0.01, 0.005, 0.003, 0.002),
            c(0.01, 0.02, 0.02, 0.05, 0.45, 0.35, 0.05, 0.02, 0.02, 0.01)
        )
    )

    result <- fsusieGetCs(fSuSiE_obj, X, requestedCoverage = 0.95)

    expect_type(result, "list")
    expect_true("cs" %in% names(result))
    expect_true("purity" %in% names(result))
    expect_true("cs_index" %in% names(result))
    expect_true("coverage" %in% names(result))
    expect_true("requested_coverage" %in% names(result))
    expect_equal(result$requested_coverage, 0.95)
    expect_equal(length(result$cs), 2)
    expect_equal(names(result$cs), c("L1", "L2"))
    # Purity: a `cs` label column + min/mean/median columns (cs was rownames)
    expect_true(is.data.frame(result$purity))
    expect_equal(nrow(result$purity), 2)
    expect_equal(result$purity$cs, c("L1", "L2"))
    expect_true(all(
        c("cs", "minAbsCorr", "meanAbsCorr", "medianAbsCorr") %in%
            names(result$purity)
    ))
    # Coverage should be numeric and positive, one per CS
    expect_length(result$coverage, 2)
    expect_true(all(result$coverage > 0 & result$coverage <= 1))
    # cs_index should identify which effects had credible sets
    expect_length(result$cs_index, 2)
})


# =============================================================================
# APPENDED COVERAGE TESTS
# Pure / mostly-pure helpers, S3 post-processing methods, two-stage fit, and
# the thin mvSuSiE / fSuSiE fit wrappers. Internal helpers are called via
# pecotmr:::; exported functions are called bare to match the file's style.
# =============================================================================
context("fineMappingWrappers coverage")

# ---- formatPipColumn / resolvePipColumn ----
test_that("formatPipColumn prefixes the method", {
    expect_equal(pecotmr:::formatPipColumn("susie"), "pip_susie")
    expect_equal(pecotmr:::formatPipColumn("susieInf"), "pip_susieInf")
})

test_that("resolvePipColumn: NULL, empty, method, pip, single, multi", {
    expect_null(pecotmr:::resolvePipColumn(NULL))
    expect_null(pecotmr:::resolvePipColumn(data.frame(pip = numeric(0))))
    # method-specific column present -> returned directly
    expect_equal(
        pecotmr:::resolvePipColumn(
            data.frame(pip_susie = 0.1, pip_x = 0.2),
            method = "susie"
        ),
        "pip_susie"
    )
    # method given but absent -> fall through to "pip"
    expect_equal(
        pecotmr:::resolvePipColumn(
            data.frame(pip = 0.1, pip_x = 0.2),
            method = "susie"
        ),
        "pip"
    )
    # plain "pip" present
    expect_equal(
        pecotmr:::resolvePipColumn(data.frame(pip = 0.1, pip_susie = 0.2)),
        "pip"
    )
    # single pip_ column, no "pip"
    expect_equal(
        pecotmr:::resolvePipColumn(data.frame(pip_susie = 0.1)),
        "pip_susie"
    )
    # multiple pip_ columns, no "pip", no method -> NULL (ambiguous)
    expect_null(pecotmr:::resolvePipColumn(data.frame(
        pip_a = 0.1,
        pip_b = 0.2
    )))
})

# ---- formatCsColumn / legacy column translation ----
test_that("formatCsColumn formats whole, fractional coverage; refuses text", {
    expect_equal(pecotmr:::formatCsColumn(0.95, "susie"), "CS_95_susie")
    expect_equal(pecotmr:::formatCsColumn(0.7, "susie"), "CS_70_susie")
    expect_equal(
        pecotmr:::formatCsColumn(0.999, "susieInf"),
        "CS_99_9_susieInf"
    )
    expect_error(
        pecotmr:::formatCsColumn(NA, "susie"),
        "coverage must be numeric"
    )
})

test_that(".translateLegacyCsColumnName converts cs_coverage_*, passes rest", {
    expect_null(pecotmr:::.translateLegacyCsColumnName(NULL))
    expect_equal(
        pecotmr:::.translateLegacyCsColumnName(c(
            "cs_coverage_0.95",
            "variant_id",
            "cs_coverage_0.7"
        )),
        c("CS_95_susie", "variant_id", "CS_70_susie")
    )
})

test_that(".translateLegacyTopLociCsColumns returns non-frames unchanged", {
    x <- list(a = 1)
    expect_identical(pecotmr:::.translateLegacyTopLociCsColumns(x), x)
    expect_null(pecotmr:::.translateLegacyTopLociCsColumns(NULL))
})

# ---- .camelToSnakeMethod ----
test_that(".camelToSnakeMethod handles NULL, empty and vectors of method ids", {
    expect_null(pecotmr:::.camelToSnakeMethod(NULL))
    expect_equal(pecotmr:::.camelToSnakeMethod(character(0)), character(0))
    expect_equal(
        pecotmr:::.camelToSnakeMethod(c(
            "susieInfRss",
            "mvsusie",
            "susie",
            "susieAsh",
            "singleEffect"
        )),
        c("susie_inf_rss", "mvsusie", "susie", "susie_ash", "single_effect")
    )
})

# ---- .setFinemappingFitClass ----
test_that(".setFinemappingFitClass sets classes; handles NULL and unknown", {
    expect_null(pecotmr:::.setFinemappingFitClass(NULL, "susie"))
    expect_true(
        "susiF" %in%
            class(pecotmr:::.setFinemappingFitClass(list(a = 1), "fsusie"))
    )
    expect_true(
        "mvsusie" %in%
            class(pecotmr:::.setFinemappingFitClass(list(a = 1), "mvsusie"))
    )
    expect_true(
        "susieRss" %in%
            class(pecotmr:::.setFinemappingFitClass(
                list(a = 1),
                "singleEffect"
            ))
    )
    expect_true(
        "susieRss" %in%
            class(pecotmr:::.setFinemappingFitClass(
                list(a = 1),
                "bayesianConditionalRegression"
            ))
    )
    # unknown method -> class unchanged
    obj <- structure(list(a = 1), class = "foo")
    expect_equal(class(pecotmr:::.setFinemappingFitClass(obj, "weird")), "foo")
})

# ---- prepareSusieFromInfArgs ----
test_that("prepareSusieFromInfArgs sets none-branch defaults", {
    fit <- list(V = rep(1, 5))
    a <- pecotmr:::prepareSusieFromInfArgs(list(), fit, refineDefault = TRUE)
    expect_true(a$refine)
    expect_equal(a$unmappable_effects, "none")
    expect_identical(a$model_init, fit)
    expect_null(a$convergence_method)
})

test_that("prepareSusieFromInfArgs ash: convergence, L_greedy cap, refine", {
    fit <- list(V = rep(1, 5))
    a <- pecotmr:::prepareSusieFromInfArgs(
        list(L = 3, L_greedy = 10),
        fit,
        refineDefault = TRUE,
        unmappableEffects = "ash"
    )
    expect_equal(a$convergence_method, "pip")
    expect_equal(a$L_greedy, 3) # min(length(V) = 5, L = 3)
    expect_equal(a$unmappable_effects, "ash")
    # a preset refine is not overwritten by refineDefault
    b <- pecotmr:::prepareSusieFromInfArgs(
        list(refine = FALSE),
        fit,
        refineDefault = TRUE
    )
    expect_false(b$refine)
})

# ---- .asEffectMatrix / .asLbfMatrix ----
test_that(".asEffectMatrix handles NULL, list, matrix, and data.frame", {
    expect_equal(dim(pecotmr:::.asEffectMatrix(NULL)), c(0L, 0L))
    expect_equal(
        pecotmr:::.asEffectMatrix(list(c(1, 2), c(3, 4))),
        matrix(c(1, 2, 3, 4), nrow = 2, byrow = TRUE)
    )
    df_out <- pecotmr:::.asEffectMatrix(data.frame(a = 1:2, b = 3:4))
    expect_true(is.matrix(df_out))
    expect_equal(dim(df_out), c(2L, 2L))
    m <- matrix(1:6, 2, 3)
    expect_equal(pecotmr:::.asEffectMatrix(m), m)
})

test_that(".asLbfMatrix prefers lbf_variable, falls back to lBF, else NULL", {
    expect_equal(
        pecotmr:::.asLbfMatrix(list(lbf_variable = matrix(1, 2, 2))),
        matrix(1, 2, 2)
    )
    expect_equal(
        pecotmr:::.asLbfMatrix(list(lBF = matrix(2, 2, 2))),
        matrix(2, 2, 2)
    )
    expect_null(pecotmr:::.asLbfMatrix(list(x = 1)))
})

# ---- .parseGrange ----
test_that(".parseGrange reads a window's bounds, NA without one", {
    expect_equal(
        pecotmr:::.parseGrange(NULL),
        c(start = NA_integer_, end = NA_integer_)
    )
    expect_equal(
        pecotmr:::.parseGrange(GenomicRanges::GRanges()),
        c(start = NA_integer_, end = NA_integer_)
    )
    expect_equal(
        pecotmr:::.parseGrange(GenomicRanges::GRanges(
            "chr10:10823338-14348298"
        )),
        c(start = 10823338L, end = 14348298L)
    )
    # A window is a GRanges; a string is refused rather than read.
    expect_error(
        pecotmr:::.parseGrange("chr10:10823338-14348298"),
        "`region` must be a GRanges"
    )
})

# ---- selectEffects ----
test_that("selectEffects: none for empty alpha, else V-filtered or all", {
    expect_equal(pecotmr:::selectEffects(list(alpha = NULL)), integer(0))
    expect_equal(
        pecotmr:::selectEffects(list(
            alpha = matrix(0.2, 3, 4),
            V = c(1, 1e-20, 2)
        )),
        c(1L, 3L)
    )
    expect_equal(pecotmr:::selectEffects(list(alpha = matrix(0.2, 3, 4))), 1:3)
})

# ---- .csPurityVec ----
test_that(".csPurityVec uses sets$purity, else NA", {
    expect_equal(
        pecotmr:::.csPurityVec(list(
            sets = list(
                purity = data.frame(min.abs.corr = c(0.8, 0.9)),
                cs = list(1, 2)
            )
        )),
        c(0.8, 0.9)
    )
    expect_equal(
        pecotmr:::.csPurityVec(list(sets = list(cs = list(1, 2)))),
        c(NA_real_, NA_real_)
    )
})

# ---- extractVariantNames ----
test_that("extractVariantNames tries pip names, alpha colnames, a fallback", {
    expect_equal(
        pecotmr:::extractVariantNames(list(
            pip = setNames(c(0.1, 0.2), c("chr1:100:A:G", "chr1:200:C:T"))
        )),
        c("chr1:100:A:G", "chr1:200:C:T")
    )
    expect_equal(
        pecotmr:::extractVariantNames(list(
            pip = c(0.1, 0.2),
            alpha = matrix(
                0,
                1,
                2,
                dimnames = list(NULL, c("chr1:100:A:G", "chr1:200:C:T"))
            )
        )),
        c("chr1:100:A:G", "chr1:200:C:T")
    )
    r <- pecotmr:::extractVariantNames(list(pip = c(0.1, 0.2, 0.3)))
    expect_length(r, 3)
    expect_true(is.character(r))
})

# ---- extractSumstats ----
test_that("extractSumstats: NULL or passthrough on non-regression branches", {
    expect_null(pecotmr:::extractSumstats(NULL, NULL))
    expect_equal(
        pecotmr:::extractSumstats(
            NULL,
            list(z = c(1, 2)),
            method = "susieRss"
        ),
        list(z = c(1, 2))
    )
    expect_equal(
        pecotmr:::extractSumstats(
            NULL,
            list(betahat = c(1, 2), sebetahat = c(0.1, 0.2))
        ),
        list(betahat = c(1, 2), sebetahat = c(0.1, 0.2))
    )
    expect_null(pecotmr:::extractSumstats(NULL, c(1, 2, 3))) # dataX NULL
    expect_null(pecotmr:::extractSumstats(
        list(),
        matrix(0, 3, 2),
        matrix(0, 3, 2)
    )) # multi-col dataY
})

test_that("extractSumstats runs univariate regression, applies x/y scalars", {
    skip_if_not_installed("susieR")
    set.seed(1)
    X <- matrix(rnorm(60), 20, 3)
    colnames(X) <- c("chr1:1:A:G", "chr1:2:A:G", "chr1:3:A:G")
    y <- X[, 1] * 2 + rnorm(20)
    s1 <- pecotmr:::extractSumstats(X, y)
    expect_named(s1, c("betahat", "sebetahat"))
    s2 <- pecotmr:::extractSumstats(X, y, yScalar = 2, xScalar = 1)
    expect_equal(s2$betahat, s1$betahat * 2)
    expect_equal(s2$sebetahat, s1$sebetahat * 2)
})

# ---- computeCsTable / computeCsTables ----
test_that("computeCsTable fsusie branch returns empty sets when no CS", {
    ct <- pecotmr:::computeCsTable(
        list(cs = list(), pip = setNames(c(0.1, 0.2), c("a", "b"))),
        matrix(0, 5, 2),
        coverage = 0.95,
        csInput = "fsusie"
    )
    # cs_corr is no longer stored -- it is derived on demand later.
    expect_equal(names(ct), c("sets", "pip"))
    expect_length(ct$sets$cs, 0)
})

test_that("computeCsTable X and Xcorr branches return sets/pip", {
    skip_if_not_installed("susieR")
    d <- .makeUnivariateData(seed = 7, n = 200, p = 8, effect_idx = c(2))
    fit <- susieR::susie(d$X, d$y, L = 4)
    ctx <- pecotmr:::computeCsTable(fit, d$X, coverage = 0.95, csInput = "X")
    expect_true(all(c("sets", "pip") %in% names(ctx)))
    ctc <- pecotmr:::computeCsTable(
        fit,
        cor(d$X),
        coverage = 0.95,
        csInput = "Xcorr"
    )
    expect_true(all(c("sets", "pip") %in% names(ctc)))
})

test_that("computeCsTables names tables; coverage attr defaults to the fit's", {
    skip_if_not_installed("susieR")
    d <- .makeUnivariateData(seed = 7, n = 200, p = 8, effect_idx = c(2))
    fit <- susieR::susie(d$X, d$y, L = 4)
    cts <- pecotmr:::computeCsTables(
        fit,
        d$X,
        coverage = 0.95,
        secondaryCoverage = c(0.7, 0.5),
        method = "susie",
        csInput = "X"
    )
    expect_equal(attr(cts, "coverage"), c(0.95, 0.7, 0.5))
    expect_equal(names(cts), c("CS_95_susie", "CS_70_susie", "CS_50_susie"))
    # coverage = NULL falls back to fit$sets$requested_coverage
    fit2 <- fit
    fit2$sets$requested_coverage <- 0.9
    cts2 <- pecotmr:::computeCsTables(
        fit2,
        d$X,
        coverage = NULL,
        secondaryCoverage = 0.5,
        method = "susie",
        csInput = "X"
    )
    expect_equal(attr(cts2, "coverage"), c(0.9, 0.5))
})

# ---- trimFinemappingFit ----
test_that("trimFinemappingFit (susie) keeps selected effects, scalar slots", {
    fit <- list(
        pip = setNames(c(0.5, 0.3), c("chr1:100:A:G", "chr1:200:C:T")),
        alpha = matrix(c(0.5, 0.5, 0.3, 0.7), nrow = 2, byrow = TRUE),
        mu = matrix(0.1, 2, 2),
        mu2 = matrix(0.02, 2, 2),
        lbf_variable = matrix(0, 2, 2),
        V = c(1, 1e-20),
        niter = 5,
        theta = c(1, 2),
        omega_weights = c(0.5, 0.5),
        X_column_scale_factors = c(1, 1)
    )
    eff <- pecotmr:::selectEffects(fit) # only effect 1 survives V filtering
    csTables <- list(
        list(
            sets = list(
                cs = list(L1 = c(1, 2)),
                purity = data.frame(min.abs.corr = 0.8)
            ),
            cs_corr = list(matrix(c(1, 0.8, 0.8, 1), 2)),
            pip = fit$pip
        ),
        list(sets = list(cs = list()), cs_corr = NULL, pip = fit$pip)
    )
    tr <- pecotmr:::trimFinemappingFit(fit, eff, "susie", csTables)
    expect_equal(nrow(tr$alpha), 1L)
    expect_equal(nrow(tr$mu), 1L)
    expect_equal(nrow(tr$mu2), 1L)
    expect_equal(nrow(tr$lbf_variable), 1L)
    expect_equal(tr$V, 1)
    expect_equal(tr$theta, c(1, 2))
    expect_equal(tr$omega_weights, c(0.5, 0.5))
    # All-1 scale factors are not stored; the readers take absent for 1s.
    expect_null(tr$X_column_scale_factors)
    expect_equal(pecotmr:::.fitScaleFactors(tr, 2L), c(1, 1))
    # Factors that rescale are kept.
    scaled <- pecotmr:::trimFinemappingFit(
        list_assign(fit, X_column_scale_factors = c(2, 0.5)),
        eff,
        "susie",
        csTables
    )
    expect_equal(scaled$X_column_scale_factors, c(2, 0.5))
    expect_equal(tr$niter, 5)
    expect_equal(tr$max_L, 2L)
    expect_equal(tr$n_effects, 2L)
    # The kept effect's own index, which its row no longer gives.
    expect_equal(tr$effect_index, 1L)
    expect_equal(class(tr), "susie")
    # secondary tables drop the pip element
    expect_length(tr$sets_secondary, 1L)
    expect_false("pip" %in% names(tr$sets_secondary[[1]]))
})

test_that("trimFinemappingFit keeps non-effect-indexed reconciliation fields", {
    # sigma2 / null_index / converged / pi / XtXr are what make a TRIMMED fit
    # sufficient for variant-subset reconciliation, so they must survive the
    # whitelist. Absent fields are simply skipped.
    fit <- list(
        pip = c(0.5, 0.3),
        alpha = matrix(c(0.5, 0.5, 0.3, 0.7), nrow = 2, byrow = TRUE),
        lbf_variable = matrix(0, 2, 2),
        V = c(1, 1),
        sigma2 = 0.75,
        null_index = 0,
        converged = TRUE,
        pi = c(0.4, 0.6),
        XtXr = c(1.5, 2.5)
    )
    csTables <- list(
        list(sets = list(cs = list(L1 = c(1, 2))), pip = fit$pip),
        list(sets = list(cs = list()), pip = fit$pip)
    )
    tr <- pecotmr:::trimFinemappingFit(
        fit,
        pecotmr:::selectEffects(fit),
        "susie",
        csTables
    )
    expect_equal(tr[["sigma2"]], 0.75)
    expect_equal(tr[["null_index"]], 0)
    expect_true(tr[["converged"]])
    expect_equal(tr[["pi"]], c(0.4, 0.6))
    expect_equal(tr[["XtXr"]], c(1.5, 2.5))
    # Uniform prior weights are not stored: absent is what every reader takes
    # for uniform.
    uniform <- pecotmr:::trimFinemappingFit(
        list_assign(fit, pi = c(0.5, 0.5)),
        pecotmr:::selectEffects(fit),
        "susie",
        csTables
    )
    expect_null(uniform[["pi"]])

    # A fit missing them trims cleanly rather than storing NULLs.
    bare <- fit[setdiff(
        names(fit),
        c("sigma2", "null_index", "converged", "pi", "XtXr")
    )]
    trBare <- pecotmr:::trimFinemappingFit(
        bare,
        pecotmr:::selectEffects(bare),
        "susie",
        csTables
    )
    expect_false(any(
        c("sigma2", "null_index", "converged", "pi", "XtXr") %in% names(trBare)
    ))
})

test_that("trimFinemappingFit (fsusie) keeps coef, sets fsusie/susie class", {
    fit <- list(
        pip = setNames(c(0.4, 0.6), c("chr1:100:A:G", "chr1:200:C:T")),
        alpha = matrix(0.5, 2, 2),
        coef = matrix(1, 2, 3)
    )
    csTables <- list(list(
        sets = list(cs = list()),
        cs_corr = NULL,
        pip = fit$pip
    ))
    tr <- pecotmr:::trimFinemappingFit(fit, c(1, 2), "fsusie", csTables)
    expect_equal(tr$coef, matrix(1, 2, 3))
    expect_equal(class(tr), c("fsusie", "susie"))
    expect_null(tr$V)
})

test_that("trimFinemappingFit slices mvsusie's 3-D arrays and stores coef", {
    skip_if_not_installed("mvsusieR")
    L <- 2L
    p <- 3L
    R <- 2L
    fit <- list(
        pip = setNames(
            seq(0.1, 0.3, length.out = p),
            c("chr1:1:A:G", "chr1:2:A:G", "chr1:3:A:G")
        ),
        alpha = matrix(1 / p, L, p),
        mu = array(rnorm(L * p * R), dim = c(L, p, R)),
        mu2 = array(0.1, dim = c(L, p, R)),
        mu2_diag = array(0.2, dim = c(L, p, R)),
        V = c(1, 1e-20),
        conditional_lfsr = array(0.5, dim = c(L, p, R)),
        niter = 3
    )
    eff <- pecotmr:::selectEffects(fit) # effect 1
    csTables <- list(list(
        sets = list(cs = list()),
        cs_corr = NULL,
        pip = fit$pip
    ))
    fake_coef <- matrix(rnorm((p + 1) * R), nrow = p + 1, ncol = R)
    local_mocked_bindings(
        coef.mvsusie = function(...) fake_coef,
        .package = "mvsusieR"
    )
    tr <- pecotmr:::trimFinemappingFit(fit, eff, "mvsusie", csTables)
    expect_equal(dim(tr$mu), c(1L, p, R))
    expect_equal(dim(tr$mu2), c(1L, p, R))
    # mu2_diag has no reader once topLoci is built.
    expect_null(tr$mu2_diag)
    expect_equal(dim(tr$clfsr), c(1L, p, R))
    expect_equal(tr$coef, fake_coef[-1, , drop = FALSE])
    expect_equal(class(tr), c("mvsusie", "susie"))
})

test_that("trimFinemappingFit keeps an mvsusie fit with only null effects", {
    skip_if_not_installed("mvsusieR")
    # With no effect to report, mvsusieR leaves NA where the lfsr arrays go;
    # slicing that as an L x p x R array failed the whole fine-mapping run.
    L <- 2L
    p <- 3L
    R <- 2L
    fit <- list(
        pip = setNames(
            rep(0, p),
            c("chr1:1:A:G", "chr1:2:A:G", "chr1:3:A:G")
        ),
        alpha = matrix(1 / p, L, p),
        mu = array(0, dim = c(L, p, R)),
        mu2 = array(0, dim = c(L, p, R)),
        mu2_diag = array(0, dim = c(L, p, R)),
        V = c(0, 0),
        conditional_lfsr = NA_real_,
        single_effect_lfsr = NA_real_,
        lbf_outcome = NA_real_,
        niter = 3
    )
    eff <- pecotmr:::selectEffects(fit)
    expect_length(eff, 0L)
    csTables <- list(list(
        sets = list(cs = list()),
        cs_corr = NULL,
        pip = fit$pip
    ))
    local_mocked_bindings(
        coef.mvsusie = function(...) matrix(0, p + 1L, R),
        .package = "mvsusieR"
    )
    tr <- pecotmr:::trimFinemappingFit(fit, eff, "mvsusie", csTables)
    expect_null(tr$clfsr)
    expect_null(tr$single_effect_lfsr)
    expect_null(tr$lbf_outcome)
    expect_equal(nrow(tr$alpha), 0L)
    expect_equal(tr$coef, matrix(0, p, R))
})

test_that("trimFinemappingFit keeps the kept effects' per-condition evidence", {
    skip_if_not_installed("mvsusieR")
    L <- 3L
    p <- 4L
    R <- 2L
    fit <- list(
        pip = setNames(rep(0.2, p), paste0("chr1:", seq_len(p), ":A:G")),
        alpha = matrix(1 / p, L, p),
        mu = array(0, dim = c(L, p, R)),
        V = c(1, 0, 1),
        conditional_lfsr = array(0.5, dim = c(L, p, R)),
        single_effect_lfsr = matrix(seq_len(L * R) / 10, L, R),
        lbf_outcome = matrix(seq_len(L * R), L, R),
        lbf_variable_outcome = array(seq_len(L * p * R), dim = c(L, p, R)),
        niter = 3
    )
    eff <- pecotmr:::selectEffects(fit)
    expect_equal(eff, c(1L, 3L))
    csTables <- list(list(
        sets = list(cs = list()),
        cs_corr = NULL,
        pip = fit$pip
    ))
    local_mocked_bindings(
        coef.mvsusie = function(...) matrix(0, p + 1L, R),
        .package = "mvsusieR"
    )
    tr <- pecotmr:::trimFinemappingFit(fit, eff, "mvsusie", csTables)
    expect_equal(
        tr$single_effect_lfsr,
        fit$single_effect_lfsr[eff, , drop = FALSE]
    )
    expect_equal(tr$lbf_outcome, fit$lbf_outcome[eff, , drop = FALSE])
    expect_equal(
        tr$lbf_variable_outcome,
        fit$lbf_variable_outcome[eff, , , drop = FALSE]
    )

    # mvsusieR fills the per-condition log Bayes factors with 0 when it keeps
    # no per-(variant, condition) ones to weight, so none are stored then.
    bare <- fit[setdiff(names(fit), "lbf_variable_outcome")]
    trBare <- pecotmr:::trimFinemappingFit(bare, eff, "mvsusie", csTables)
    expect_null(trBare$lbf_outcome)
    expect_null(trBare$lbf_variable_outcome)
    expect_equal(trBare$single_effect_lfsr, tr$single_effect_lfsr)
})

# ---- SuSiEx sharing patterns of a joint fit ----

test_that(".susiexTakes reads susieR's explicit formals, not its dots", {
    takes <- pecotmr:::.susiexTakes(
        c("config_probability", "max_traits", "not_an_argument")
    )
    expect_false(takes[[3L]])
    # The two came together.
    expect_identical(takes[[1L]], takes[[2L]])
})

test_that(".fitConditionNames reads the names a joint fit records", {
    named <- list(
        single_effect_lfsr = matrix(0, 1, 2, dimnames = list(NULL, c("a", "b")))
    )
    expect_equal(pecotmr:::.fitConditionNames(named, 2L), c("a", "b"))
    # Names that cannot tell the conditions apart are passed over.
    duplicated <- list(
        coef = matrix(0, 3, 2, dimnames = list(NULL, c("a", "a"))),
        outcome_names = c("x", "y")
    )
    expect_equal(pecotmr:::.fitConditionNames(duplicated, 2L), c("x", "y"))
    expect_equal(
        pecotmr:::.fitConditionNames(list(), 3L),
        paste0("condition_", 1:3)
    )
})

test_that(".susiexFitView points the sets at a trimmed fit's rows", {
    J <- 4L
    R <- 2L
    vars <- paste0("v", seq_len(J))
    fit <- list(
        alpha = matrix(0.25, 2, J, dimnames = list(NULL, vars)),
        effect_index = c(2L, 4L),
        lbf_variable_outcome = array(
            0,
            c(2, J, R),
            dimnames = list(NULL, vars, c("a", "b"))
        )
    )
    sets <- list(cs = list(L4 = 1:2, L3 = 3L))
    view <- pecotmr:::.susiexFitView(fit, sets)
    expect_s3_class(view, "mvsusie")
    # Effect 3 is not among those the trimmed fit kept.
    expect_equal(names(view$sets$cs), "L4")
    expect_equal(attr(view$sets$cs, "cs_idx"), 2L)
    expect_null(colnames(view$alpha))
    expect_equal(dimnames(view$lbf_variable_outcome)[[3L]], c("a", "b"))

    expect_null(pecotmr:::.susiexFitView(fit, list(cs = list(L3 = 3L))))
    expect_null(pecotmr:::.susiexFitView(fit, list(cs = list())))
    expect_null(pecotmr:::.susiexFitView(fit, NULL))
    noLbf <- fit[c("alpha", "effect_index")]
    expect_null(pecotmr:::.susiexFitView(noLbf, sets))
    oneCondition <- fit
    oneCondition$lbf_variable_outcome <- array(0, c(2, J, 1))
    expect_null(pecotmr:::.susiexFitView(oneCondition, sets))
})

test_that(".susiexActivation is each set's marginal of its pattern table", {
    skip_if_not_installed("mvsusieR")
    .skipIfSusiexPredates()
    slim <- susieFit(.spJointFixture$entry)
    view <- pecotmr:::.susiexFitView(slim, slim$sets)
    tables <- pecotmr:::.susiexPatternTables(view, 20L)
    for (r in 1:3) {
        activation <- pecotmr:::.susiexActivation(slim, slim$sets, r)
        expect_named(activation, names(tables))
        marginal <- vapply(
            tables,
            function(cp) sum(cp$config_prob[cp[[r]] == 1L]),
            numeric(1)
        )
        expect_equal(activation, marginal, tolerance = 1e-10)
    }
    expect_null(pecotmr:::.susiexActivation(slim, slim$sets, NA_integer_))
    expect_null(pecotmr:::.susiexActivation(slim, slim$sets, 4L))
})

test_that("cs_activation_prob is NA, saying why, where susieR enumerates", {
    skip_if_not_installed("mvsusieR")
    skip_if(
        pecotmr:::.susiexTakes("config_probability"),
        "susieR computes the marginals directly"
    )
    withr::local_options(rlib_message_verbosity = "verbose")
    slim <- susieFit(.spJointFixture$entry)
    expect_message(
        activation <- pecotmr:::.susiexActivation(slim, slim$sets, 1L),
        "cs_activation_prob is NA"
    )
    expect_null(activation)
})

# ---- postprocessFinemappingFit S3 methods ----
test_that("postprocessFinemappingFit.susiF handles an fsusie fit with no CS", {
    fit <- pecotmr:::.setFinemappingFitClass(
        list(
            pip = setNames(c(0.5, 0.3), c("chr1:100:A:G", "chr1:200:C:T")),
            alpha = matrix(0.5, 1, 2),
            mu = matrix(0.1, 1, 2),
            mu2 = matrix(0.02, 1, 2),
            cs = list()
        ),
        "fsusie"
    )
    expect_true("susiF" %in% class(fit))
    res <- pecotmr:::postprocessFinemappingFit(
        fit,
        method = "fsusie",
        dataX = matrix(
            0,
            5,
            2,
            dimnames = list(NULL, c("chr1:100:A:G", "chr1:200:C:T"))
        ),
        dataY = NULL,
        otherQuantities = list(condition_id = "ctx"),
        credibleSetParam = CredibleSetParam(
            coverage = 0.95
        )
    )
    expect_equal(res$method, "fsusie")
    expect_equal(unique(res$top_loci$method), "fsusie")
    expect_equal(res$otherQuantities, list(condition_id = "ctx"))
    expect_equal(
        class(pecotmr:::.fmrPartsSusieFit(res$finemappingEntry)),
        c("fsusie", "susie")
    )
})

test_that("postprocessFinemappingFit.susieInf labels CSs with susie_inf_", {
    skip_if_not_installed("susieR")
    d <- .makeUnivariateData(seed = 7, n = 200, p = 8, effect_idx = c(2))
    fits <- fitSusieInfThenSusie(d$X, d$y)
    res <- pecotmr:::postprocessFinemappingFit(
        fits$susieInf,
        method = "susieInf",
        dataX = d$X,
        dataY = d$y,
        credibleSetParam = CredibleSetParam(
            coverage = 0.95
        )
    )
    expect_equal(res$method, "susieInf")
    expect_gt(nrow(res$top_loci), 0L)
    expect_equal(unique(res$top_loci$method), "susieInf")
    expect_true(all(grepl("^susie_inf_\\d+$", res$top_loci$cs_95)))
})

test_that(".postprocessFinemappingFitCommon(trim = FALSE) keeps the full fit", {
    fit <- pecotmr:::.setFinemappingFitClass(
        list(
            pip = setNames(c(0.5, 0.3), c("chr1:100:A:G", "chr1:200:C:T")),
            alpha = matrix(0.5, 1, 2),
            mu = matrix(0.1, 1, 2),
            mu2 = matrix(0.02, 1, 2),
            cs = list(),
            extra_slot = "kept"
        ),
        "fsusie"
    )
    res <- pecotmr:::postprocessFinemappingFit(
        fit,
        method = "fsusie",
        dataX = matrix(
            0,
            5,
            2,
            dimnames = list(NULL, c("chr1:100:A:G", "chr1:200:C:T"))
        ),
        dataY = NULL,
        credibleSetParam = CredibleSetParam(
            coverage = 0.95
        ),
        fitRetention = "full"
    )
    expect_equal(
        pecotmr:::.fmrPartsSusieFit(res$finemappingEntry)$extra_slot,
        "kept"
    )
})

# ---- postprocessFinemappingFits / formatFinemappingOutput error branches ----
test_that("postprocessFinemappingFits errors on empty or unnamed fit lists", {
    expect_error(
        postprocessFinemappingFits(list(), dataX = matrix(0, 2, 2)),
        "At least one fine-mapping fit"
    )
    expect_error(
        postprocessFinemappingFits(list(NULL), dataX = matrix(0, 2, 2)),
        "At least one fine-mapping fit"
    )
    expect_error(
        postprocessFinemappingFits(
            list(matrix(0, 1, 1)),
            dataX = matrix(0, 2, 2)
        ),
        "named list"
    )
})

test_that("formatFinemappingOutput errors when primaryMethod is absent", {
    post <- list(
        finemappingResults = list(susie = list(method = "susie")),
        top_loci = pecotmr:::.emptyTopLoci()
    )
    expect_error(
        formatFinemappingOutput(post, "nonexistent"),
        "primaryMethod was not found"
    )
})

# ---- buildTopLoci: marginal z/p passthrough ----
test_that("buildTopLoci passes through marginal z and p supplied in sumstats", {
    variant_ids <- c("chr1:100:A:G", "chr1:200:C:T")
    inp <- .fakeFitAndCs(
        variant_ids,
        cs_at_cov = list(
            "0.95" = list(c(1L, 2L)),
            "0.7" = list(c(1L, 2L)),
            "0.5" = list(c(1L, 2L))
        ),
        pip = c(0.9, 0.9)
    )
    out <- .runBuildTopLoci(
        inp,
        method = "susie",
        sumstats = list(z = c(2.5, -1.5), p = c(0.01, 0.13))
    )
    expect_equal(out$marginal_z, c(2.5, -1.5))
    expect_equal(out$marginal_p, c(0.01, 0.13))
})

# ---- lbfToAlpha single-column matrix branch ----
test_that("lbfToAlpha handles a single-column matrix", {
    lbf <- matrix(c(1, 2, 3), ncol = 1)
    colnames(lbf) <- "chr1:100:A:G"
    res <- pecotmr:::lbfToAlpha(lbf)
    expect_equal(dim(res), c(3L, 1L))
    # single column -> the only entry carries all weight
    expect_true(all(res == 1))
})

# ---- fitSusieInfThenSusie ----
test_that("fitSusieInfThenSusie returns classed susie and susieInf fits", {
    skip_if_not_installed("susieR")
    d <- .makeUnivariateData(seed = 3, n = 200, p = 8, effect_idx = c(4))
    fits <- fitSusieInfThenSusie(d$X, d$y)
    expect_named(fits, c("susie", "susieInf"))
    expect_true("susie" %in% class(fits$susie))
    expect_true("susieInf" %in% class(fits$susieInf))
    expect_length(fits$susie$pip, ncol(d$X))
})

test_that("fitSusieInfThenSusie reuses fittedModels without refitting", {
    skip_if_not_installed("susieR")
    d <- .makeUnivariateData(seed = 3, n = 200, p = 8, effect_idx = c(4))
    fits <- fitSusieInfThenSusie(d$X, d$y)
    again <- fitSusieInfThenSusie(
        d$X,
        d$y,
        fittedModels = list(susie = fits$susie, susieInf = fits$susieInf)
    )
    expect_equal(unname(again$susie$pip), unname(fits$susie$pip))
    expect_equal(unname(again$susieInf$pip), unname(fits$susieInf$pip))
})

# ---- thin fit wrappers (mvSuSiE / fSuSiE) ----
test_that("fitMvsusie forwards arguments to mvsusieR::mvsusie", {
    skip_if_not_installed("mvsusieR")
    local_mocked_bindings(
        mvsusie = function(X, Y, prior_variance, coverage, ...) {
            list(tag = "mv", coverage = coverage, dots = list(...))
        },
        .package = "mvsusieR"
    )
    r <- fitMvsusie(
        matrix(0, 4, 2),
        matrix(0, 4, 2),
        prior_variance = 1,
        coverage = 0.9
    )
    expect_equal(r$tag, "mv")
    expect_equal(r$coverage, 0.9)
    # L is pecotmr's to set (MvsusieOptions refuses it), so it always
    # reaches the engine; L_greedy only when one is given. The fit is quiet
    # unless the options ask.
    expect_equal(r$dots, list(L = 10L, verbose = FALSE))
    r <- fitMvsusie(
        matrix(0, 4, 2),
        matrix(0, 4, 2),
        prior_variance = 1,
        L = 3L,
        L_greedy = 2L
    )
    expect_equal(r$dots, list(L = 3L, verbose = FALSE, L_greedy = 2L))
    # A record whose last setting is NULL reaches the engine whole: rlang's
    # splice of the record itself would drop that NULL.
    r <- fitMvsusie(
        matrix(0, 4, 2),
        matrix(0, 4, 2),
        prior_variance = 1,
        methodArgs = MvsusieOptions(max_iter = 50, residual_variance = NULL)
    )
    expect_equal(
        r$dots,
        list(L = 10L, verbose = FALSE, max_iter = 50, residual_variance = NULL)
    )
    r <- fitMvsusie(
        matrix(0, 4, 2),
        matrix(0, 4, 2),
        prior_variance = 1,
        methodArgs = MvsusieOptions(verbose = TRUE)
    )
    expect_equal(r$dots, list(L = 10L, verbose = TRUE))
})

test_that("fitMvsusie fits missing Y with susieR left unattached", {
    # mvsusieR 0.3.0's missing-Y fit calls susieR's block_coordinate_ascent()
    # without importing it; fitMvsusie() attaches susieR for that call alone.
    skip_if_not_installed("mvsusieR")
    skip_if("package:susieR" %in% search(), "susieR is attached already")
    data(multiTraitData, envir = environment())
    Y <- multiTraitData$Y
    expect_true(anyNA(Y))
    fit <- fitMvsusie(
        multiTraitData$X[, 1:30],
        Y,
        prior_variance = buildMvsusieMixturePrior(conditionNames = colnames(Y)),
        L = 2L,
        methodArgs = MvsusieOptions(verbose = FALSE)
    )
    expect_length(fit$pip, 30L)
    expect_false("package:susieR" %in% search())
})

test_that(".fmFitSusieRss rejects a non-named-list rssControl", {
    z <- c(0.5, -1.2, 2.0)
    R <- diag(3)
    expect_error(
        pecotmr:::.fmFitSusieRss(
            z,
            R,
            n = 1000,
            token = "susie",
            rssControl = "nope"
        ),
        "named list",
        fixed = TRUE
    )
    expect_error(
        pecotmr:::.fmFitSusieRss(
            z,
            R,
            n = 1000,
            token = "susie",
            rssControl = list(1, 2)
        ),
        "named list",
        fixed = TRUE
    )
    expect_error(
        # partially named
        pecotmr:::.fmFitSusieRss(
            z,
            R,
            n = 1000,
            token = "susie",
            rssControl = list(check_prior = TRUE, 2)
        ),
        "named list",
        fixed = TRUE
    )
})

test_that(".fmFitSusieRss forwards rssControl to susie_rss as control", {
    # susie_rss_control() only exists in susieR >= 0.16.6; on older susieR the
    # mock binding can't resolve. rssControl is a 0.16.6-only feature anyway.
    skip_if_not(
        "susie_rss_control" %in% getNamespaceExports("susieR"),
        "susieR < 0.16.6 has no susie_rss_control"
    )
    cap <- new.env(parent = emptyenv())
    local_mocked_bindings(
        susie_rss_control = function(...) list(.tag = "ctrl", ...),
        susie_rss = function(...) {
            args <- list(...)
            cap$control <- args$control
            list(sets = list(), pip = numeric())
        },
        .package = "susieR"
    )
    z <- c(0.5, -1.2, 2.0)
    R <- diag(3)
    pecotmr:::.fmFitSusieRss(
        z,
        R,
        n = 1000,
        token = "susie",
        rssControl = list(check_prior = TRUE, mismatch_estimator = "map")
    )
    expect_equal(cap$control$.tag, "ctrl")
    expect_true(cap$control$check_prior)
    expect_equal(cap$control$mismatch_estimator, "map")
})

test_that("fitMvsusieRss forwards arguments to mvsusieR::mvsusie_rss", {
    skip_if_not_installed("mvsusieR")
    local_mocked_bindings(
        mvsusie_rss = function(Z, R, N, prior_variance, coverage, ...) {
            list(tag = "rss", N = N, dots = list(...))
        },
        .package = "mvsusieR"
    )
    r <- fitMvsusieRss(matrix(0, 2, 1), diag(2), N = 100, prior_variance = 1)
    expect_equal(r$tag, "rss")
    expect_equal(r$N, 100)
    expect_equal(r$dots, list(L = 10L, verbose = FALSE))
    r <- fitMvsusieRss(
        matrix(0, 2, 1),
        diag(2),
        N = 100,
        prior_variance = 1,
        L = 3L,
        L_greedy = 2L
    )
    expect_equal(r$dots, list(L = 3L, verbose = FALSE, L_greedy = 2L))
    r <- fitMvsusieRss(
        matrix(0, 2, 1),
        diag(2),
        N = 100,
        prior_variance = 1,
        methodArgs = MvsusieRssOptions(verbose = TRUE)
    )
    expect_equal(r$dots, list(L = 10L, verbose = TRUE))
    # Supplied by pecotmr, so the options bag refuses it, as MvsusieOptions
    # does.
    expect_error(MvsusieRssOptions(L = 3), "maxNumSingleEffects")
    # So are the LD-reference settings, which SusieRssParam carries, and
    # which reach mvsusie_rss as `rssArgs`
    expect_error(MvsusieRssOptions(R_finite = 100), "rFinite")
    expect_error(MvsusieRssOptions(R_mismatch = "eb"), "rMismatch")
    expect_error(MvsusieRssOptions(control = list()), "control")
    .skipIfMvsusieCannotFitStudies()
    r <- pecotmr:::.fitMvsusieRss(
        matrix(0, 2, 1),
        diag(2),
        N = 100,
        prior_variance = 1,
        rssArgs = list(R_finite = 500, R_mismatch = "eb", control = NULL)
    )
    expect_equal(
        r$dots,
        list(L = 10L, verbose = FALSE, R_finite = 500, R_mismatch = "eb")
    )
})

test_that("fitMvsusieRss takes one LD matrix and sample size per condition", {
    .skipIfMvsusieCannotFitStudies()
    skip_if_not_installed("mvsusieR")
    local_mocked_bindings(
        mvsusie_rss = function(Z, R, N, prior_variance, coverage, ...) {
            list(R = R, N = N, mu = array(1, c(2L, 3L, 2L)))
        },
        .package = "mvsusieR"
    )
    # The second condition's matrix lacks the third variant.
    lacking <- diag(c(1, 1, 0))
    fit <- fitMvsusieRss(
        matrix(0, 3L, 2L),
        list(diag(3), lacking),
        N = c(100, 80),
        prior_variance = diag(2)
    )
    expect_equal(fit$N, c(100, 80))
    expect_identical(fit$R[[2L]], lacking)
    # Its posterior mean there is 0; the rest is as mvsusieR gave it.
    expect_equal(fit$mu[, 3L, 2L], c(0, 0))
    expect_equal(sum(fit$mu == 0), 2L)
    # So it is for a condition given a mixture's panels, which all hold the
    # same variants
    panels <- pecotmr:::.fitMvsusieRss(
        matrix(0, 3L, 2L),
        list(list(diag(3), diag(3)), list(lacking, lacking)),
        N = c(100, 80),
        prior_variance = diag(2)
    )
    expect_equal(panels$mu[, 3L, 2L], c(0, 0))
    expect_equal(sum(panels$mu == 0), 2L)
    expect_error(
        fitMvsusieRss(
            matrix(0, 3L, 2L),
            diag(3),
            N = c(100, NA),
            prior_variance = diag(2)
        ),
        "N"
    )
})

test_that("a variant a condition has no data on has posterior mean 0", {
    X <- cbind(v1 = c(1, 2, 3, 4), v2 = c(1, 2, 5, 5))
    Y <- cbind(A = c(1, 2, NA, NA), B = c(NA, NA, 3, 4))
    # v2 is constant in the samples observing B.
    lacked <- pecotmr:::.mvsusieLackedIndividual(X, Y)
    expect_equal(lacked, cbind(c(FALSE, FALSE), c(FALSE, TRUE)))
    # So it is when residualizing left it constant only up to rounding.
    rounded <- replace(X, cbind(3:4, 2L), 0.8902 * (1 + c(0, 2e-16)))
    expect_gt(stats::sd(rounded[3:4, 2L]), 0)
    expect_equal(pecotmr:::.mvsusieLackedIndividual(rounded, Y), lacked)
    fit <- list(
        mu = array(1, c(2L, 2L, 2L)),
        mu2_diag = array(2, c(2L, 2L, 2L)),
        conditional_lfsr = array(0.1, c(2L, 2L, 2L)),
        lfsr = matrix(0.1, 2L, 2L)
    )
    zeroed <- pecotmr:::.mvsusieZeroLackedFit(fit, lacked)
    expect_equal(zeroed$mu[, 2L, 2L], c(0, 0))
    expect_equal(sum(zeroed$mu == 0), 2L)
    # Its second moment is 0 too, and it has no lfsr there.
    expect_equal(zeroed$mu2_diag[, 2L, 2L], c(0, 0))
    expect_equal(sum(zeroed$mu2_diag == 0), 2L)
    expect_equal(which(is.na(zeroed$conditional_lfsr)), c(7L, 8L))
    expect_equal(zeroed$lfsr, replace(fit$lfsr, lacked, NA))
    # In an mvsusieInf fit, its unmappable effect there is 0 too.
    infFit <- list_assign(fit, theta = matrix(1, 2L, 2L))
    expect_equal(
        pecotmr:::.mvsusieZeroLackedFit(infFit, lacked)$theta,
        replace(infFit$theta, lacked, 0)
    )
    # A fit of no effect holds NA where the lfsr arrays would be.
    none <- list_assign(fit, conditional_lfsr = NA)
    expect_identical(
        pecotmr:::.mvsusieZeroLackedFit(none, lacked)$conditional_lfsr,
        NA
    )
    # Nothing lacked, or a fit of one condition, is left as it is.
    expect_identical(pecotmr:::.mvsusieZeroLackedFit(fit, lacked & FALSE), fit)
    flat <- list(mu = matrix(1, 2L, 2L))
    expect_identical(pecotmr:::.mvsusieZeroLackedFit(flat, lacked), flat)
})

test_that("a credible set's purity is read over the members with data", {
    set.seed(2)
    X <- matrix(rnorm(400L), 100L, 4L)
    X[, 2L] <- X[, 1L] + rnorm(100L, sd = 0.2)
    # Variant 4 has no data in these samples.
    X[, 4L] <- 1
    # Effect 1's set takes variants 1, 2 and 4; effect 2's, variant 4 alone.
    fit <- list(
        alpha = rbind(c(0.5, 0.2, 0, 0.3), c(0, 0, 0.02, 0.98)),
        V = c(1, 1),
        pip = c(0.5, 0.2, 0.02, 0.99)
    )
    want <- abs(stats::cor(X[, 1L], X[, 2L]))
    viaX <- pecotmr:::.csTableSusie(fit, X, 0.95, "X", 0.5, NULL)$sets
    expect_equal(unname(viaX$cs), list(c(1L, 2L, 4L)))
    expect_equal(viaX$purity$min.abs.corr, want)
    expect_equal(viaX$cs_index, 1L)
    expect_equal(viaX$coverage, 1)
    # The same on the LD matrix, where the variant has a zero diagonal.
    R <- `diag<-`(suppressWarnings(stats::cor(X)), c(1, 1, 1, 0))
    R[is.na(R)] <- 0
    viaR <- pecotmr:::.csTableSusie(fit, R, 0.95, "Xcorr", 0.5, NULL)$sets
    expect_equal(
        viaR[c("cs", "purity", "cs_index")],
        viaX[c("cs", "purity", "cs_index")]
    )
    # Purity over the members with data still has to clear the threshold.
    weak <- `[<-`(X, , 2L, rnorm(100L))
    expect_null(
        pecotmr:::.csTableSusie(fit, weak, 0.95, "X", 0.5, NULL)$sets$cs
    )
    # Without such a variant the sets are susie_get_cs()'s own.
    full <- `[<-`(X, , 4L, rnorm(100L))
    expect_identical(
        pecotmr:::.csTableSusie(fit, full, 0.95, "X", 0.5, NULL)$sets,
        susieR::susie_get_cs(fit, X = full, coverage = 0.95, min_abs_corr = 0.5)
    )
    # Only a base matrix is read for variants without data: a sparse design,
    # which susieR fits as well, gives susie_get_cs()'s own sets directly.
    sparse <- Matrix::Matrix(full, sparse = TRUE)
    expect_identical(
        pecotmr:::.csTableSusie(fit, sparse, 0.95, "X", 0.5, NULL)$sets,
        susieR::susie_get_cs(
            fit,
            X = sparse,
            coverage = 0.95,
            min_abs_corr = 0.5
        )
    )
})

test_that("an unmappable-effects fit refuses missing phenotypes in a study", {
    .fm_skipIfNoMvsusieInf()
    data(multiTraitData, envir = environment())
    Y <- multiTraitData$Y[, 1:2]
    # Two conditions on the same samples, one of them missing a few.
    Y[1:5, 2L] <- NA
    expect_error(
        fitMvsusie(
            X = multiTraitData$X[, 1:20],
            Y = Y,
            prior_variance = buildMvsusieMixturePrior(R = 2L),
            methodArgs = MvsusieInfOptions(max_iter = 5)
        ),
        "missing values within outcomes measured on the same samples"
    )
})

test_that("fitFsusie forwards arguments to fsusieR::susiF", {
    skip_if_not_installed("fsusieR")
    local_mocked_bindings(
        susiF = function(X, Y, pos, verbose = TRUE, ...) {
            list(tag = "fs", npos = length(pos), verbose = verbose)
        },
        .package = "fsusieR"
    )
    r <- fitFsusie(matrix(0, 4, 3), matrix(0, 4, 2), pos = 1:2)
    expect_equal(r$tag, "fs")
    expect_equal(r$npos, 2)
    # Quiet unless the options ask.
    expect_false(r$verbose)
    r <- fitFsusie(
        matrix(0, 4, 3),
        matrix(0, 4, 2),
        pos = 1:2,
        methodArgs = FsusieOptions(verbose = TRUE)
    )
    expect_true(r$verbose)
})

# ===========================================================================
# SuSiE / mvSuSiE / fSuSiE weight-extractor tests (relocated to match the source
# move)
# ===========================================================================

test_that(".susie_rss_extract_weights returns correct-length vector", {
    skip_if_not_installed("susieR")
    set.seed(42)
    p <- 20
    n <- 500
    R <- diag(p)
    z <- rnorm(p)
    fit <- susieR::susie_rss(z = z, R = R, n = n, L = 5)
    w <- pecotmr:::.susieRssExtractWeights(
        fit = fit,
        nVariants = p,
        requiredFields = c("alpha", "mu", "X_column_scale_factors")
    )
    expect_equal(length(w), p)
    expect_true(all(is.finite(w)))
})

test_that("susieRssWeights checks the fit against the statistics' variants", {
    skip_if_not_installed("susieR")
    set.seed(42)
    p <- 20
    n <- 500
    R <- diag(p)
    z <- rnorm(p)
    stat <- list(z = z, n = rep(n, p), variantNames = .rrwIds(p))
    fit <- susieR::susie_rss(z = z, R = R, n = n, L = 5)
    w <- susieRssWeights(stat, .rrwLdMatrix(R), susieRssFit = fit)
    expect_equal(length(w), p)
    expect_true(all(is.finite(w)))
    # No LD is read, so the reference is optional: without one the
    # statistics' own variants are the block.
    expect_equal(susieRssWeights(stat, susieRssFit = fit), w)
    # With one, every variant must be in it.
    stranger <- list_modify(
        stat,
        variantNames = replace(stat$variantNames, 1L, "chr2:1:A:G")
    )
    expect_error(
        susieRssWeights(stranger, .rrwLdMatrix(R), susieRssFit = fit),
        "1 variant id\\(s\\) not present in the LD reference"
    )
})

test_that("susieRssWeights retains fit unless fitRetention is none", {
    skip_if_not_installed("susieR")
    set.seed(42)
    p <- 20
    n <- 500
    R <- diag(p)
    z <- rnorm(p)
    stat <- list(z = z, n = rep(n, p), variantNames = .rrwIds(p))
    fit <- susieR::susie_rss(z = z, R = R, n = n, L = 5)
    w <- susieRssWeights(stat, susieRssFit = fit, fitRetention = "slim")
    expect_false(is.null(attr(w, "fit")))
})

test_that("susieInfRssWeights adds the fit's infinitesimal theta", {
    skip_if_not_installed("susieR")
    set.seed(42)
    p <- 20
    n <- 500
    R <- diag(p)
    z <- rnorm(p)
    stat <- list(z = z, n = rep(n, p), variantNames = .rrwIds(p))
    # The fit fineMappingPipeline() makes for susieInf: it carries theta, the
    # infinitesimal effects. A plain susie_rss() fit has no theta, and the
    # extractor returns all-zero weights for it.
    fit <- suppressMessages(susieR::susie_rss(
        z = z,
        R = R,
        n = n,
        L = 5,
        unmappable_effects = "inf"
    ))
    expect_true(any(fit$theta != 0))
    w <- susieInfRssWeights(
        stat,
        .rrwLdMatrix(R),
        susieInfRssFit = fit,
        fitRetention = "none"
    )
    # coef.susie(): the sparse alpha * mu effects plus theta, divided by the
    # scale factors. theta is a one-column matrix; the weights are a vector.
    expect_equal(
        w,
        (colSums(fit$alpha * fit$mu) + drop(fit$theta)) /
            fit$X_column_scale_factors
    )
})

test_that("susieAshRssWeights adds the fit's ash theta", {
    skip_if_not_installed("susieR")
    .skipIfSusieRPredates("compute_theta_fitted", "the ash theta's scale fix")
    f <- .rrwStatLd()
    # The fit fineMappingPipeline() makes for susieAsh: it carries theta, the
    # ash-shrunk unmappable effects. A plain susie_rss() fit has no theta,
    # and the extractor returns all-zero weights for it.
    fit <- suppressMessages(susieR::susie_rss(
        z = f$stat$z,
        R = f$LD,
        n = median(f$stat$n),
        L = 5,
        unmappable_effects = "ash"
    ))
    expect_true(any(fit$theta != 0))
    w <- susieAshRssWeights(
        f$stat,
        f$ldReference,
        susieAshRssFit = fit,
        fitRetention = "none"
    )
    # coef.susie(): the sparse alpha * mu effects, each weighted by its slot
    # weight (the slot prior ash runs with), plus theta, divided by the scale
    # factors.
    slotWeights <- fit$slot_weights %||% rep(1, nrow(fit$alpha))
    expect_equal(
        w,
        (colSums(slotWeights * fit$alpha * fit$mu) + fit$theta) /
            fit$X_column_scale_factors
    )
})

test_that("mvsusieRssWeights returns p x K weights from a supplied fit", {
    skip_if_not_installed("mvsusieR")
    m <- .rrwMulti(n = 80, p = 8, K = 2)
    fakeCoef <- matrix(rnorm((m$p + 1) * m$K), nrow = m$p + 1, ncol = m$K)
    local_mocked_bindings(
        coef.mvsusie = function(...) fakeCoef,
        .package = "mvsusieR"
    )
    w <- mvsusieRssWeights(
        m$stat,
        m$ldReference,
        mvsusieRssFit = "precomputed_fit"
    )
    expect_equal(dim(w), c(m$p, m$K))
    expect_true(all(is.finite(w)))
})

test_that("mvsusieRssWeights takes one LD reference per condition", {
    skip_if_not_installed("mvsusieR")
    m <- .rrwMulti(n = 80, p = 8, K = 2)
    fakeCoef <- matrix(rnorm((m$p + 1) * m$K), nrow = m$p + 1, ncol = m$K)
    local_mocked_bindings(
        coef.mvsusie = function(...) fakeCoef,
        .package = "mvsusieR"
    )
    refs <- rep(list(m$ldReference), m$K)
    w <- mvsusieRssWeights(m$stat, refs, mvsusieRssFit = "precomputed_fit")
    expect_equal(dim(w), c(m$p, m$K))
    expect_error(
        mvsusieRssWeights(
            m$stat,
            refs[1L],
            mvsusieRssFit = "precomputed_fit"
        ),
        "one LD reference per column of stat\\$z \\(2\\); got 1"
    )
    expect_error(
        mvsusieRssWeights(
            m$stat,
            list(m$ldReference, "not-a-reference"),
            mvsusieRssFit = "precomputed_fit"
        ),
        "ldReference must be a GenotypeFile, a genotype panel"
    )
})

test_that("mvsusieRssWeights checks the fit against the statistics' block", {
    skip_if_not_installed("mvsusieR")
    # It used to read neither `stat` nor the LD -- a fit from a different
    # block was extracted without complaint. The susie siblings have always
    # checked this.
    m <- .rrwMulti(n = 80, p = 8, K = 2)
    fakeCoef <- matrix(rnorm((m$p + 1) * m$K), nrow = m$p + 1, ncol = m$K)
    local_mocked_bindings(
        coef.mvsusie = function(...) fakeCoef,
        .package = "mvsusieR"
    )
    # Statistics over fewer variants cannot belong to this fit, with or
    # without a reference.
    fewer <- list(
        z = m$stat$z[-m$p, , drop = FALSE],
        n = m$stat$n,
        variantNames = m$stat$variantNames[-m$p]
    )
    msg <- "mvsusieRss fit has 8 variants but the statistics describe 7"
    expect_error(
        mvsusieRssWeights(
            fewer,
            m$ldReference,
            mvsusieRssFit = "precomputed_fit"
        ),
        msg
    )
    expect_error(
        mvsusieRssWeights(fewer, mvsusieRssFit = "precomputed_fit"),
        msg
    )
    # A variant the reference does not hold cannot be in its block.
    stranger <- list_modify(
        m$stat,
        variantNames = replace(m$stat$variantNames, 1L, "chr2:1:A:G")
    )
    expect_error(
        mvsusieRssWeights(
            stranger,
            m$ldReference,
            mvsusieRssFit = "precomputed_fit"
        ),
        "1 variant id\\(s\\) not present in the LD reference"
    )
    # `stat` is validated as the list the contract says it is.
    expect_error(
        mvsusieRssWeights("not-a-list", m$ldReference, mvsusieRssFit = "f"),
        "stat"
    )
})

test_that("mvsusieRssWeights demands a fit before anything else", {
    skip_if_not_installed("mvsusieR")
    f <- .rrwStatLd()
    oneCol <- list(z = matrix(f$stat$z, ncol = 1), n = f$n)
    # The old ">= 2 columns" guard validated *fitting* inputs and left with
    # the fitting branch; with no fit supplied, the missing fit is the
    # fundamental problem and `stat` is not read at all.
    expect_error(
        mvsusieRssWeights(oneCol, f$ldReference),
        "`mvsusieRssFit` is required"
    )
})

test_that("the mvSuSiE RSS weights read a stored fit's coefficients", {
    m <- .rrwMulti(n = 60, p = 6, K = 2)
    # A fit as a fine-mapping result stores it, without the intercept and
    # the effects coef.mvsusie() sums over: its precomputed coefficients.
    stored <- list(coef = matrix(seq_len(12L) / 10, 6L, 2L))
    expect_equal(
        mvsusieRssWeights(m$stat, mvsusieRssFit = stored),
        stored$coef
    )
    expect_equal(
        mvsusieInfRssWeights(m$stat, mvsusieInfRssFit = stored),
        stored$coef
    )
    expect_error(
        mvsusieInfRssWeights(m$stat),
        "`mvsusieInfRssFit` is required"
    )
    fewer <- list_assign(
        m$stat,
        z = m$stat$z[-1L, ],
        variantNames = m$stat$variantNames[-1L]
    )
    expect_error(
        mvsusieInfRssWeights(fewer, mvsusieInfRssFit = stored),
        "mvsusieInfRss fit has 6 variants but the statistics describe 5"
    )
})

test_that("fitMvsusieRss fits unmappable effects on an LD factor", {
    .fm_skipIfNoMvsusieInf()
    d <- .rrwPanelStat()
    ids <- d$stat$variantNames
    ldFactor <- pecotmr:::.ldFactorFromRef(d$panel, ids, "test")
    k <- nrow(ldFactor)
    # Statistics consistent with the LD, z = R b + e with e ~ N(0, R) drawn
    # through the factor: on this rank-deficient LD, susie-inf fails on
    # statistics outside its column space, in susieR as in mvsusieR.
    withr::local_seed(4L)
    draw <- function(b) {
        effects <- replace(numeric(length(ids)), c(3L, 20L), b)
        signal <- ldFactor %*% effects + sqrt(k - 1) * stats::rnorm(k)
        as.vector(crossprod(ldFactor, signal)) / (k - 1)
    }
    Z <- cbind(a = draw(c(8, -6)), b = draw(c(6, -6)))
    fitOn <- function(...) {
        suppressMessages(fitMvsusieRss(
            Z,
            N = 500,
            prior_variance = buildMvsusieMixturePrior(R = 2L),
            methodArgs = MvsusieInfRssOptions(verbose = FALSE),
            ...
        ))
    }
    # The panel's genotypes as the factor of its LD fit as its matrix does.
    viaFactor <- fitOn(X = ldFactor)
    viaMatrix <- fitOn(R = pecotmr:::.ldFromRef(d$panel, ids, "test"))
    expect_gt(viaFactor$pip[[20L]], 0.9)
    expect_equal(viaFactor$pip, viaMatrix$pip, tolerance = 1e-6)
    expect_equal(viaFactor$theta, viaMatrix$theta, tolerance = 1e-6)
    expect_equal(viaFactor$tau2, viaMatrix$tau2, tolerance = 1e-6)
    expect_equal(dim(viaFactor$tau2), c(2L, 2L))
})

test_that("fitMvsusieRss reads exactly one LD form", {
    skip_if_not_installed("mvsusieR")
    Z <- cbind(a = c(1, -2, 0.5), b = c(0.3, 1, -1))
    oneForm <- "give exactly one of `R` \\(the LD matrix\\) and `X`"
    # Both the matrix and a factor of it, or neither
    expect_error(
        fitMvsusieRss(Z, R = diag(3), N = 500, prior_variance = 1, X = diag(3)),
        oneForm
    )
    expect_error(fitMvsusieRss(Z, N = 500, prior_variance = 1), oneForm)
})

test_that("an mvsusieR that predates fits across studies refuses them", {
    skip_if_not_installed("mvsusieR")
    skip_if(pecotmr:::.mvsusieFitsStudies(), "mvsusieR fits across studies")
    Z <- cbind(a = c(1, -2, 0.5), b = c(0.3, 1, -1))
    newer <- "needs a newer mvsusieR than the installed mvsusieR"
    # An LD matrix per study, or a sample size per outcome
    expect_error(
        fitMvsusieRss(
            Z,
            R = list(diag(3), diag(3)),
            N = 500,
            prior_variance = 1
        ),
        newer
    )
    expect_error(
        fitMvsusieRss(Z, R = diag(3), N = c(500, 800), prior_variance = 1),
        newer
    )
})

# ---- mvsusieWeights ----
test_that("mvsusieWeights errors when mvsusieR package is not available", {
    skip_if(
        requireNamespace("mvsusieR", quietly = TRUE),
        "mvsusieR is installed; skipping missing-package test"
    )

    expect_error(mvsusieWeights(mvsusieFit = list(alpha = 1)), "mvsusieR")
})

test_that("mvsusieInfWeights reads the fit, its unmappable effects included", {
    skip_if_not_installed("mvsusieR")
    stored <- list(coef = matrix(1:6 / 10, 3L, 2L))
    expect_equal(mvsusieInfWeights(mvsusieInfFit = stored), stored$coef)
    kept <- mvsusieInfWeights(mvsusieInfFit = stored, fitRetention = "slim")
    expect_identical(attr(kept, "fit")$coef, stored$coef)
    expect_error(mvsusieInfWeights(), "`mvsusieInfFit` is required")
    .fm_skipIfNoMvsusieInf()
    data(multiTraitData, envir = environment())
    fit <- fitMvsusie(
        X = multiTraitData$X[, 1:60],
        Y = multiTraitData$Y[, 1:2],
        prior_variance = buildMvsusieMixturePrior(R = 2L),
        methodArgs = MvsusieInfOptions(max_iter = 50)
    )
    expect_equal(dim(fit$theta), c(60L, 2L))
    effects <- map(seq_len(nrow(fit$alpha)), function(l) {
        fit$alpha[l, ] * fit$mu[l, , ]
    })
    expect_equal(
        unname(mvsusieInfWeights(mvsusieInfFit = fit)),
        unname((reduce(effects, `+`) + fit$theta) / fit$X_column_scale_factors)
    )
})

test_that("unmappable effects belong to the mvsusieInf method", {
    expect_error(
        MvsusieOptions(unmappable_effects = "inf"),
        "`unmappable_effects` -> the method: `mvsusieInf`"
    )
    expect_error(
        MvsusieRssOptions(unmappable_effects = "inf"),
        "`unmappable_effects` -> the method: `mvsusieInf`"
    )
    expect_error(
        MvsusieInfOptions(unmappable_effects = "none"),
        "unmappable_effects"
    )
    # Its own value again sets nothing, as a record read back from YAML
    # gives it
    expect_identical(
        MvsusieInfOptions(unmappable_effects = "inf", max_iter = 5L),
        MvsusieInfOptions(max_iter = 5L)
    )
    expect_identical(
        MvsusieInfRssOptions(unmappable_effects = "inf"),
        MvsusieInfRssOptions()
    )
    .fm_skipIfNoMvsusieInf()
    expect_identical(as.list(MvsusieInfOptions())$unmappable_effects, "inf")
    rssArgs <- as.list(MvsusieInfRssOptions(max_iter = 5L))
    expect_identical(rssArgs$unmappable_effects, "inf")
    expect_identical(rssArgs$max_iter, 5L)
})

test_that("mvsusieAshWeights reads the fit, theta and slot weights included", {
    skip_if_not_installed("mvsusieR")
    stored <- list(coef = matrix(1:6 / 10, 3L, 2L))
    expect_equal(mvsusieAshWeights(mvsusieAshFit = stored), stored$coef)
    expect_error(mvsusieAshWeights(), "`mvsusieAshFit` is required")
    m <- .rrwMulti(n = 60, p = 6, K = 2)
    stored6 <- list(coef = matrix(seq_len(12L) / 10, 6L, 2L))
    expect_equal(
        mvsusieAshRssWeights(m$stat, mvsusieAshRssFit = stored6),
        stored6$coef
    )
    expect_error(
        mvsusieAshRssWeights(m$stat),
        "`mvsusieAshRssFit` is required"
    )
    .fm_skipIfNoMvsusieAsh()
    data(multiTraitData, envir = environment())
    observed <- stats::complete.cases(multiTraitData$Y)
    fit <- suppressMessages(fitMvsusie(
        X = multiTraitData$X[observed, 1:40],
        Y = multiTraitData$Y[observed, 1:2],
        prior_variance = buildMvsusieMixturePrior(R = 2L),
        methodArgs = MvsusieAshOptions(max_iter = 10)
    ))
    expect_equal(dim(fit$theta), c(40L, 2L))
    expect_length(fit$c_hat, nrow(fit$alpha))
    effects <- map(seq_len(nrow(fit$alpha)), function(l) {
        fit$c_hat[l] * fit$alpha[l, ] * fit$mu[l, , ]
    })
    expect_equal(
        unname(mvsusieAshWeights(mvsusieAshFit = fit)),
        unname((reduce(effects, `+`) + fit$theta) / fit$X_column_scale_factors)
    )
})

test_that("unmappable effects by adaptive shrinkage belong to mvsusieAsh", {
    expect_error(
        MvsusieOptions(unmappable_effects = "ash"),
        "`mvsusieAsh` for unmappable"
    )
    expect_error(
        MvsusieAshOptions(unmappable_effects = "none"),
        "unmappable_effects"
    )
    expect_error(
        MvsusieAshOptions(unmappable_effects = "inf"),
        "unmappable_effects"
    )
    expect_identical(
        MvsusieAshRssOptions(unmappable_effects = "ash"),
        MvsusieAshRssOptions()
    )
    .fm_skipIfNoMvsusieAsh()
    expect_identical(as.list(MvsusieAshOptions())$unmappable_effects, "ash")
    rssArgs <- as.list(MvsusieAshRssOptions(max_iter = 5L))
    expect_identical(rssArgs$unmappable_effects, "ash")
    expect_identical(rssArgs$max_iter, 5L)
})

test_that("mvsusieAsh's unmappable effects take the run's mr.mash prior", {
    .fm_skipIfNoMvsusieAsh()
    conditions <- c("a", "b")
    U <- list(
        tPCA = matrix(
            c(1, 0.5, 0.5, 1),
            2L,
            dimnames = list(conditions, conditions)
        )
    )
    mvPrior <- list(
        dataDrivenPriorMatrices = list(U = U),
        canonicalPriorMatrices = TRUE
    )
    ss <- list(
        Bhat = matrix(c(0.1, -0.2, 0.05, 0.3, 0.1, -0.1), 3L),
        Shat = matrix(0.05, 3L, 2L)
    )
    S0 <- pecotmr:::.fmAshThetaPrior(
        "mvsusieAsh",
        mvPrior,
        conditions,
        ss,
        NULL
    )
    expect_equal(
        S0,
        buildMrmashPriorMatrices(
            Bhat = ss$Bhat,
            Shat = ss$Shat,
            dataDrivenPriorMatrices = list(U = U),
            canonicalPriorMatrices = TRUE
        )$S0
    )
    # The run's matrices on the group's conditions only
    wider <- c(conditions, "c")
    U3 <- list(
        tPCA = matrix(0.2, 3L, 3L, dimnames = list(wider, wider)) +
            diag(0.8, 3L)
    )
    S3 <- pecotmr:::.fmAshThetaPrior(
        "mvsusieAsh",
        list(dataDrivenPriorMatrices = list(U = U3)),
        conditions,
        ss,
        NULL
    )
    expect_true(all(map_lgl(S3, function(S) all(dim(S) == 2L))))
    # None for the other methods, without an mr.mash fit, or when the
    # options give one; the statistics are then never computed
    expect_null(pecotmr:::.fmAshThetaPrior(
        "mvsusieInf",
        mvPrior,
        conditions,
        stop("unused"),
        NULL
    ))
    expect_null(pecotmr:::.fmAshThetaPrior(
        "mvsusieAsh",
        list(),
        conditions,
        stop("unused"),
        NULL
    ))
    expect_null(pecotmr:::.fmAshThetaPrior(
        "mvsusieAsh",
        mvPrior,
        conditions,
        stop("unused"),
        MvsusieAshOptions(unmappable_prior = S0)
    ))
    # With a single scale, mvsusieR builds the prior from the shape
    expect_null(pecotmr:::.fmAshThetaPrior(
        "mvsusieAsh",
        mvPrior,
        conditions,
        stop("unused"),
        list(unmappable_scale = "single")
    ))
})

test_that("posterior summaries weight each effect by its slot weight", {
    alpha <- matrix(c(0.9, 0.1, 0.5, 0.5), 2L, byrow = TRUE)
    mu <- matrix(c(1, 2, 3, 4), 2L, byrow = TRUE)
    mu2 <- mu^2 + 0.1
    slotWeights <- c(1, 0.4)
    fit <- list(alpha = alpha, mu = mu, mu2 = mu2, slot_weights = slotWeights)
    post <- pecotmr:::.btlPosterior(fit, NULL, 2L)
    weighted <- slotWeights * alpha
    expect_equal(post$postMean, colSums(weighted * mu))
    expect_equal(
        post$postSd,
        sqrt(colSums(weighted * mu2 - (weighted * mu)^2))
    )
    # Without a slot prior every effect counts fully
    unweighted <- pecotmr:::.btlPosterior(
        fit[c("alpha", "mu", "mu2")],
        NULL,
        2L
    )
    expect_equal(unweighted$postMean, colSums(alpha * mu))
    # A trimmed fit keeps the slot weights of the effects it keeps
    trimmed <- pecotmr:::.trimAddCommon(list(), fit, 2L)
    expect_equal(trimmed$slot_weights, 0.4)
})

test_that("mvsusieWeights refuses to fine-map when no fit is supplied", {
    skip_if_not(
        requireNamespace("mvsusieR", quietly = TRUE),
        "mvsusieR not installed"
    )
    # mvSuSiE fitting belongs to fineMappingPipeline(); this extractor must
    # not silently refit when the caller forgets the fit.
    expect_error(
        mvsusieWeights(mvsusieFit = NULL),
        "`mvsusieFit` is required"
    )
})

test_that("mvsusieWeights returns coefficients from provided fit", {
    skip_if_not(
        requireNamespace("mvsusieR", quietly = TRUE),
        "mvsusieR not installed"
    )
    p <- 5
    R <- 3
    fake_coef <- matrix(rnorm((p + 1) * R), nrow = p + 1, ncol = R)

    local_mocked_bindings(
        coef.mvsusie = function(...) fake_coef,
        .package = "mvsusieR"
    )

    result <- mvsusieWeights(mvsusieFit = "precomputed_fit")
    expect_equal(dim(result), c(p, R))
    expect_equal(result, fake_coef[-1, ])
})

test_that("mvsusieWeights keeps the fit, naming its variants once", {
    skip_if_not(
        requireNamespace("mvsusieR", quietly = TRUE),
        "mvsusieR not installed"
    )
    ids <- sprintf("chr1:%d:A:G", 100L * (1:3))
    coefs <- matrix(
        rnorm(8),
        nrow = 4L,
        dimnames = list(c("(Intercept)", ids), c("c1", "c2"))
    )
    local_mocked_bindings(
        coef.mvsusie = function(...) coefs,
        .package = "mvsusieR"
    )
    # A fit naming none of its variants takes the weights' row names.
    kept <- mvsusieWeights(
        mvsusieFit = list(alpha = matrix(0.5, 1L, 3L)),
        fitRetention = "slim"
    )
    expect_equal(attr(kept, "fit")$variantIds, ids)
    # One that names them keeps its own names alone.
    named <- list(pip = set_names(c(0.1, 0.2, 0.3), ids))
    expect_identical(
        attr(mvsusieWeights(mvsusieFit = named, fitRetention = "full"), "fit"),
        named
    )
    expect_null(attr(mvsusieWeights(mvsusieFit = named), "fit"))
})

test_that("mvsusieWeights accepts the X and Y learnTwasWeights passes", {
    skip_if_not(
        requireNamespace("mvsusieR", quietly = TRUE),
        "mvsusieR not installed"
    )
    # learnTwasWeights() calls every multivariate method with X and Y. As a
    # pure extractor mvsusieWeights() had dropped them, so a real fit never
    # reached TWAS.
    coefs <- matrix(rnorm(8), nrow = 4L)
    local_mocked_bindings(
        coef.mvsusie = function(...) coefs,
        .package = "mvsusieR"
    )
    X <- matrix(0, 5L, 3L)
    Y <- matrix(0, 5L, 2L)
    expect_identical(
        mvsusieWeights(X = X, Y = Y, mvsusieFit = "precomputed_fit"),
        mvsusieWeights(mvsusieFit = "precomputed_fit")
    )
})

test_that("mvsusieWeights reads a trimmed fit's precomputed weights", {
    # Trimming drops the intercept and all but the kept effects, so
    # coef.mvsusie() cannot run on the fit a fine-mapping result stores; the
    # trim records the full fit's weights as `coef` instead.
    ids <- sprintf("chr1:%d:A:G", 100L * (1:3))
    coefs <- matrix(c(0.5, 0, 0, 0, 0.2, 0), 3L, dimnames = list(ids, NULL))
    trimmed <- structure(
        list(alpha = matrix(1 / 3, 1L, 3L), coef = coefs),
        class = c("mvsusie", "susie")
    )
    expect_identical(mvsusieWeights(mvsusieFit = trimmed), coefs)
})

.fw_makeFsusieFit <- function(
    seed = 1,
    n = 150L,
    p = 24L,
    J = 16L,
    prior = "mixture_normal_per_scale"
) {
    set.seed(seed)
    X <- matrix(
        rnorm(n * p),
        n,
        p,
        dimnames = list(
            paste0("s", seq_len(n)),
            sprintf("chr1:%d:A:G", 100L * seq_len(p))
        )
    )
    b1 <- sin(seq(0, 2 * pi, length.out = J))
    b2 <- cos(seq(0, pi, length.out = J))
    Y <- X[, 3] %o% b1 + X[, 10] %o% b2 + matrix(rnorm(n * J, sd = 0.3), n, J)
    colnames(Y) <- paste0("f", seq_len(J))
    list(
        X = X,
        Y = Y,
        fit = suppressWarnings(fsusieR::susiF(
            X = X,
            Y = Y,
            pos = seq_len(J),
            L = 5,
            prior = prior,
            post_processing = "none",
            verbose = FALSE
        ))
    )
}

# One fit at the default prior serves every test below that uses it: each
# susiF() fit takes about a second.
.fw_fsusieDefault <- if (
    requireNamespace("fsusieR", quietly = TRUE) &&
        requireNamespace("wavethresh", quietly = TRUE)
) {
    .fw_makeFsusieFit()
}

test_that("fsusieWeights gives a variants x features matrix, rows named", {
    skip_if_not_installed("fsusieR")
    skip_if_not_installed("wavethresh")
    obj <- .fw_fsusieDefault
    W <- fsusieWeights(fsusieFit = obj$fit, variantIds = colnames(obj$X))
    expect_true(is.matrix(W))
    expect_equal(nrow(W), ncol(obj$X))
    expect_equal(ncol(W), ncol(obj$Y))
    expect_equal(rownames(W), colnames(obj$X))
})

test_that("computeCsTable (fsusie): within-CS purity, not cal_cor_cs", {
    skip_if_not_installed("fsusieR")
    skip_if_not_installed("wavethresh")
    obj <- .fw_fsusieDefault
    ct <- computeCsTable(obj$fit, obj$X, coverage = 0.95, csInput = "fsusie")
    # purity is recorded as min.abs.corr, the susieR-path shape that
    # .csPurityVec reads
    expect_true(
        !is.null(ct$sets$purity) && "min.abs.corr" %in% names(ct$sets$purity)
    )
    calP <- as.numeric(unlist(fsusieR::cal_purity(ct$sets$cs, obj$X)))
    pv <- .csPurityVec(ct)
    # exactly one purity per CS (bug: previously iterated the fit's ~36 slots),
    # and equal to fsusieR's own cal_purity (min |corr| within each CS)
    expect_equal(length(pv), length(ct$sets$cs))
    expect_equal(pv, calP, tolerance = 1e-6)
})

test_that("fsusieWeights matches fsusieR's out_prep reconstruction", {
    skip_if_not_installed("fsusieR")
    skip_if_not_installed("wavethresh")
    obj <- .fw_fsusieDefault
    fit <- obj$fit
    # The alpha-weighted sum over SNPs of the per-SNP feature-domain curves that
    # fsusieWeights reconstructs must equal fSuSiE's own fitted_func[[l]] (built
    # by out_prep.susiF) for every effect l.
    csdX <- as.numeric(fit$csd_X)
    perScale <- "mixture_normal_per_scale" %in% class(fsusieR::get_G_prior(fit))
    indxLst <- fsusieR::gen_wavelet_indx(log2(length(fit$outing_grid)))
    scaleCols <- if (perScale) {
        indxLst[[length(indxLst)]]
    } else {
        ncol(as.matrix(fit$fitted_wc[[1L]]))
    }
    S <- pecotmr:::.fsusieSynthesisMatrix(fit$n_wac, scaleCols)
    maxErr <- 0
    for (l in seq_along(fit$fitted_wc)) {
        al <- as.numeric(fit$alpha[[l]])
        contrib <- colSums(
            (al * (1 / csdX) * as.matrix(fit$fitted_wc[[l]])) %*% S
        )
        maxErr <- max(
            maxErr,
            max(abs(contrib - as.numeric(fit$fitted_func[[l]])))
        )
    }
    expect_lt(maxErr, 1e-8)
})

test_that("fsusieWeights undoes the response scaling fsusieR records", {
    skip_if_not_installed("fsusieR")
    skip_if_not_installed("wavethresh")
    fit <- .fw_fsusieDefault$fit
    nWac <- fit$n_wac
    # What an fsusieR that standardizes the response keeps on the fit: a
    # factor per wavelet coefficient and one per position.
    set.seed(5)
    scaled <- fit
    scaled$csd_Yf <- runif(nWac, 0.5, 2)
    scaled$csd_Y_pos <- runif(nWac, 0.5, 2)
    W <- fsusieWeights(fsusieFit = scaled)
    # fsusieR's own fitted_func (post_processing = "none", its
    # operation_on_susiF_obj.R): collapse over SNPs, scale each coefficient
    # by csd_Yf, invert the wavelet transform, scale each position by
    # csd_Y_pos. Summed over effects, that is the weights' column sums.
    perScale <- "mixture_normal_per_scale" %in%
        class(fsusieR::get_G_prior(fit))
    indxLst <- fsusieR::gen_wavelet_indx(log2(length(fit$outing_grid)))
    cIdx <- if (perScale) indxLst[[length(indxLst)]] else nWac
    temp <- wavethresh::wd(rep(0, nWac))
    curve <- numeric(nWac)
    for (l in seq_along(fit$fitted_wc)) {
        wc <- as.numeric((fit$alpha[[l]] / fit$csd_X) %*% fit$fitted_wc[[l]])
        wc <- wc * scaled$csd_Yf
        temp$D <- wc[-cIdx]
        temp$C[length(temp$C)] <- wc[cIdx]
        curve <- curve + wavethresh::wr(temp) * scaled$csd_Y_pos
    }
    expect_equal(unname(colSums(W)), curve, tolerance = 1e-8)
    # A fit without the factors was never scaled.
    expect_false(isTRUE(all.equal(W, fsusieWeights(fsusieFit = fit))))
    # A factor that does not fit the basis is refused, not recycled.
    expect_error(
        fsusieWeights(fsusieFit = `$<-`(scaled, "csd_Yf", scaled$csd_Yf[-1])),
        "`csd_Yf` has"
    )
})

test_that("fsusieWeights concentrates weight on the causal SNPs", {
    skip_if_not_installed("fsusieR")
    skip_if_not_installed("wavethresh")
    obj <- .fw_fsusieDefault
    W <- fsusieWeights(fsusieFit = obj$fit, variantIds = colnames(obj$X))
    rowNorm <- sqrt(rowSums(W^2))
    top2 <- names(sort(rowNorm, decreasing = TRUE))[1:2]
    expect_setequal(top2, c("chr1:300:A:G", "chr1:1000:A:G"))
})

test_that("fsusieWeights returns a trimmed fit's precomputed $coef", {
    # A trimmed fSuSiE fit drops fitted_wc but keeps the precomputed weight
    # matrix in $coef; fsusieWeights returns it without touching wavelet slots.
    W0 <- matrix(
        c(1, 0, 2, 0, 0, 3),
        nrow = 3,
        dimnames = list(
            c("chr1:100:A:G", "chr1:200:A:G", "chr1:300:A:G"),
            c("f1", "f2")
        )
    )
    trimmed <- list(coef = W0, pip = c(0.1, 0.2, 0.7))
    class(trimmed) <- c("fsusie", "susie")
    W <- fsusieWeights(fsusieFit = trimmed)
    expect_identical(W, W0)
})

test_that("fsusieWeights errors with no fit or a trimmed fit lacking coef", {
    expect_error(fsusieWeights(fsusieFit = NULL), "is required")
    bad <- list(pip = c(0.1, 0.9)) # no coef, no fitted_wc
    class(bad) <- c("fsusie", "susie")
    expect_error(fsusieWeights(fsusieFit = bad), "missing required slot")
})

# ===========================================================================
# mergeSusieCs — cross-condition credible-set merging on a QtlFineMappingResult
# (relocated from mashWrapper.R and adapted to consume the S4 result type)
# ===========================================================================

.msc_entry <- function(vid, pip, cs, csName = "cs_95") {
    tl <- data.frame(variant_id = vid, pip = pip, stringsAsFactors = FALSE)
    tl[[csName]] <- cs
    FineMappingRow(variantIds = vid, susieFit = list(), topLoci = tl)
}
.msc_fmr <- function(entries, method = "susie") {
    n <- length(entries)
    QtlFineMappingResult(
        studyName = rep("S", n),
        context = paste0("c", seq_len(n)),
        trait = rep("t", n),
        method = rep(method, n),
        entry = entries
    )
}

test_that("mergeSusieCs: disjoint CSs keep distinct per-condition labels", {
    fmr <- .msc_fmr(list(
        .msc_entry(
            c("chr1:100:A:G", "chr1:200:A:G"),
            c(0.8, 0.6),
            c("susie_1", "susie_1")
        ),
        .msc_entry(
            c("chr1:300:A:G", "chr1:400:A:G"),
            c(0.9, 0.7),
            c("susie_1", "susie_2")
        )
    ))
    res <- mergeSusieCs(fmr)
    expect_equal(
        res$variant_id,
        c("chr1:100:A:G", "chr1:200:A:G", "chr1:300:A:G", "chr1:400:A:G")
    )
    expect_equal(
        res$credibleSetNames,
        c("cs_1_1", "cs_1_1", "cs_2_1", "cs_2_2")
    )
    expect_equal(res$maxPip, c(0.8, 0.6, 0.9, 0.7))
})

test_that("mergeSusieCs: a variant two conditions share merges their CSs", {
    fmr <- .msc_fmr(list(
        .msc_entry(
            c("chr1:100:A:G", "chr1:200:A:G", "chr1:300:A:G"),
            c(0.9, 0.5, 0.8),
            c("susie_1", "susie_0", "susie_2")
        ),
        .msc_entry(
            c("chr1:300:A:G", "chr1:400:A:G"),
            c(0.7, 0.6),
            c("susie_1", "susie_1")
        )
    ))
    res <- mergeSusieCs(fmr)
    expect_false("chr1:200:A:G" %in% res$variant_id) # susie_0 -> not in a CS
    expect_equal(
        res$credibleSetNames[res$variant_id == "chr1:300:A:G"],
        "cs_1_2,cs_2_1"
    )
    expect_equal(
        res$credibleSetNames[res$variant_id == "chr1:400:A:G"],
        "cs_1_2,cs_2_1"
    ) # via shared v3
    expect_equal(res$maxPip[res$variant_id == "chr1:300:A:G"], 0.8)
    # median(0.8, 0.7)
    expect_equal(res$medianPip[res$variant_id == "chr1:300:A:G"], 0.75)
})

test_that("mergeSusieCs: coverage selects the cs_<coverage*100> column", {
    fmr <- .msc_fmr(list(
        .msc_entry(
            c("chr1:100:A:G", "chr1:200:A:G"),
            c(0.8, 0.6),
            c("susie_1", "susie_1"),
            csName = "cs_70"
        )
    ))
    res <- mergeSusieCs(fmr, coverage = 0.70)
    expect_equal(res$variant_id, c("chr1:100:A:G", "chr1:200:A:G"))
    expect_equal(res$credibleSetNames, c("cs_1_1", "cs_1_1"))
})

test_that("mergeSusieCs skips a condition with no usable CS, keeps the rest", {
    valid <- .msc_entry(
        c("chr1:100:A:G", "chr1:200:A:G"),
        c(0.9, 0.8),
        c("susie_1", "susie_1")
    )
    noCs <- FineMappingRow(
        variantIds = "chr1:300:A:G",
        susieFit = list(),
        topLoci = data.frame(variant_id = "chr1:300:A:G", pip = 0.9)
    )
    res <- mergeSusieCs(.msc_fmr(list(valid, noCs)))
    # noCs condition skipped
    expect_setequal(res$variant_id, c("chr1:100:A:G", "chr1:200:A:G"))
})

test_that("mergeSusieCs: NULL when no condition contributes a credible set", {
    expect_null(mergeSusieCs(.msc_fmr(list(.msc_entry(
        "chr1:100:A:G",
        0.9,
        "susie_0"
    ))))) # all _0
    noCs <- FineMappingRow(
        variantIds = "chr1:100:A:G",
        susieFit = list(),
        topLoci = data.frame(variant_id = "chr1:100:A:G", pip = 0.9)
    )
    expect_null(mergeSusieCs(.msc_fmr(list(noCs)))) # no cs col
})

test_that("mergeSusieCs: single condition with one credible set", {
    res <- mergeSusieCs(.msc_fmr(list(
        .msc_entry(
            c("chr1:100:A:G", "chr1:200:A:G"),
            c(0.9, 0.8),
            c("susie_1", "susie_1")
        )
    )))
    expect_equal(res$credibleSetNames, c("cs_1_1", "cs_1_1"))
})

test_that("mergeSusieCs: input that is not a fine-mapping result errors", {
    expect_error(mergeSusieCs(list(1, 2)), "QtlFineMappingResult")
})

# ===========================================================================
# computeCsCorrelation (on-demand between-CS correlation from an LD source)
# ===========================================================================

# The example fine-mapping fixtures (chr22:32.1Mb) and the LD-source fixtures
# (chr22:14.5Mb) cover disjoint regions, so we build a self-consistent case: a
# hand-made multi-CS fit over the SumStats sketch's own 200 variants.
# A single-row QtlFineMappingResult, which is what fineMappingResult() now
# returns and what computeCsCorrelation() dispatches on. topLoci carries one
# row per variant: the old fixture paired a non-empty variant list with an
# EMPTY topLoci, which the row-payload builder rejects as misaligned.
.ccMakeEntry <- function(vids, cs) {
    pip <- stats::runif(length(vids))
    QtlFineMappingResult(
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "susie",
        entry = list(FineMappingRow(
            variantIds = vids,
            susieFit = list(sets = list(cs = cs), pip = pip),
            topLoci = data.frame(
                variant_id = vids,
                pip = pip,
                stringsAsFactors = FALSE
            )
        ))
    )
}

test_that(".csGenotypesForFit finds a fit's ids however a panel names them", {
    skip_if_not_installed("pgenlibr")
    window <- .fitSamplesWindow()
    for (data in list(.fitSamplesDataset(), .fitSamplesDataset(.rsIdPanel()))) {
        ids <- pecotmr:::.qtlExtractBlock(data, window = window)$variantIds[
            c(4L, 2L, 7L)
        ]
        expect_equal(colnames(pecotmr:::.csGenotypesForFit(data, ids)), ids)
    }
    expect_error(
        pecotmr:::.csGenotypesForFit(
            .fitSamplesDataset(),
            "chr21:17513228:A:A"
        ),
        "absent from the QtlDataset"
    )
})

test_that("computeCsCorrelation (SumStats) matches get_cs_correlation", {
    skip_if_not_installed("PlinkMatrix")
    data(qtlSumStatsExample)
    ss <- qtlSumStatsExample
    vids <- rownames(ldReference(ss)[[1L]])
    set.seed(1)
    fe <- .ccMakeEntry(vids, list(L1 = c(1L, 2L, 3L), L2 = c(90L, 91L)))
    cc <- computeCsCorrelation(fe, ss)
    # Reference: the same LD (from the sketch, aligned to the fit variables)
    # fed to the same fit. Equality proves the on-demand path + alignment.
    xcorr <- pecotmr:::.ldFromRef(
        ldReference(ss)[[1L]],
        vids,
        onMissing = "error"
    )
    ref <- susieR::get_cs_correlation(
        list(sets = susieFit(fe)$sets, pip = susieFit(fe)$pip),
        Xcorr = xcorr
    )
    expect_equal(dim(cc), c(2L, 2L))
    expect_equal(unname(cc), unname(ref))
})

test_that("computeCsCorrelation reads a panel's factor or an LdMatrix alike", {
    # A genotype reference gives its factor and an LdMatrix its matrix; the
    # same LD gives the same between-CS correlation.
    skip_if_not_installed("PlinkMatrix")
    data(gwasSumStatsS4Example)
    gss <- gwasSumStatsS4Example
    panel <- ldReference(gss)[[1L]]
    withLd <- GwasSumStats(
        studyName = studyName(gss),
        entry = list(pecotmr:::.collectionEntry(gss, 1L)),
        genome = "hg19",
        ldReference = LdMatrix(
            unname(computeLd(panel)),
            variants = SummarizedExperiment::rowRanges(panel)
        ),
        qcOptions = qcOptions(gss)
    )
    vids <- names(SummarizedExperiment::rowRanges(panel))[1:40]
    set.seed(3)
    fe <- .ccMakeEntry(vids, list(L1 = c(1L, 2L, 3L), L2 = c(30L, 31L)))
    expect_equal(
        computeCsCorrelation(fe, gss),
        computeCsCorrelation(fe, withLd)
    )
})

# A single-row fSuSiE result over `vids`, in fsusieR's own layout: class
# "susiF", credible sets (indices into vids) in $cs rather than $sets$cs.
.ccMakeFsusieEntry <- function(vids, cs) {
    pip <- stats::runif(length(vids))
    QtlFineMappingResult(
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "fsusie",
        entry = list(FineMappingRow(
            variantIds = vids,
            susieFit = structure(list(cs = cs, pip = pip), class = "susiF"),
            topLoci = data.frame(
                variant_id = vids,
                pip = pip,
                stringsAsFactors = FALSE
            )
        ))
    )
}

# The between-set correlation fsusieR::cal_cor_cs() defines: the largest
# correlation between a member of one set and a member of the other.
.ccMaxCorrelation <- function(R, cs) {
    pairMax <- function(l, k) max(R[cs[[l]], cs[[k]]])
    outer(seq_along(cs), seq_along(cs), Vectorize(pairMax))
}

test_that("computeCsCorrelation reads an fSuSiE fit's sets, from LD", {
    # fSuSiE keeps its credible sets in $cs, not $sets$cs; reading only the
    # latter made every fSuSiE fit look set-less, so this came back NULL.
    skip_if_not_installed("PlinkMatrix")
    data(qtlSumStatsExample)
    ss <- qtlSumStatsExample
    vids <- rownames(ldReference(ss)[[1L]])
    cs <- list(c(1L, 2L, 3L), c(90L, 91L))
    set.seed(1)
    cc <- computeCsCorrelation(.ccMakeFsusieEntry(vids, cs), ss)
    R <- pecotmr:::.ldFromRef(ldReference(ss)[[1L]], vids, onMissing = "error")
    expect_equal(cc, .ccMaxCorrelation(R, cs))
    expect_equal(diag(cc), c(1, 1))
})

test_that("computeCsCorrelation reads an fSuSiE fit's sets, from genotypes", {
    # The genotype route hands the sets to fsusieR::cal_cor_cs() itself, a
    # branch the count bug above kept from ever running.
    skip_if_not_installed("PlinkMatrix")
    skip_if_not_installed("fsusieR")
    data(qtlDatasetExample)
    geno <- genotypes(qtlDatasetExample)
    vids <- colnames(geno)[1:6]
    cs <- list(c(1L, 2L), c(4L, 5L, 6L))
    set.seed(2)
    cc <- computeCsCorrelation(.ccMakeFsusieEntry(vids, cs), qtlDatasetExample)
    expect_equal(cc, .ccMaxCorrelation(stats::cor(geno[, vids]), cs))
})

test_that("computeCsCorrelation is NULL for fewer than two credible sets", {
    data(qtlSumStatsExample)
    ss <- qtlSumStatsExample
    vids <- rownames(ldReference(ss)[[1L]])
    set.seed(1)
    expect_null(computeCsCorrelation(.ccMakeEntry(vids, list()), ss))
    expect_null(
        computeCsCorrelation(.ccMakeEntry(vids, list(L1 = c(1L, 2L))), ss)
    )
})

test_that("computeCsCorrelation requires a QtlDataset / SumStats ldSource", {
    data(qtlSumStatsExample)
    vids <- rownames(ldReference(qtlSumStatsExample)[[1L]])
    set.seed(1)
    fe <- .ccMakeEntry(vids, list(L1 = c(1L, 2L, 3L), L2 = c(90L, 91L)))
    expect_error(computeCsCorrelation(fe, 42), "requires a QtlDataset")
    expect_error(
        computeCsCorrelation(fe, data.frame()),
        "requires a QtlDataset"
    )
})

test_that("computeCsCorrelation errors when a fit variant is off-panel", {
    data(qtlSumStatsExample)
    ss <- qtlSumStatsExample
    vids <- rownames(ldReference(ss)[[1L]])
    vids[1] <- "chr22:99999999:A:G"
    set.seed(1)
    fe <- .ccMakeEntry(vids, list(L1 = c(1L, 2L, 3L), L2 = c(90L, 91L)))
    expect_error(
        computeCsCorrelation(fe, ss),
        "not present in the LD reference"
    )
})

test_that("computeCsCorrelation resolves on the paired fixture", {
    skip_if_not_installed("PlinkMatrix")
    data(qtlFineMappingPairedExample)
    data(qtlSumStatsExample)
    fe <- fineMappingResult(qtlFineMappingPairedExample)
    cc <- computeCsCorrelation(fe, qtlSumStatsExample)
    expect_true(is.matrix(cc))
    expect_equal(nrow(cc), length(susieFit(fe)$sets$cs))
    expect_equal(unname(diag(cc)), rep(1, nrow(cc)))
    expect_equal(cc, t(cc))
})

test_that("computeCsCorrelation (QtlDataset) matches the sumstat path", {
    skip_if_not_installed("PlinkMatrix")
    data(qtlFineMappingPairedExample)
    data(qtlDatasetExample)
    data(qtlSumStatsExample)
    fe <- fineMappingResult(qtlFineMappingPairedExample)
    ccGeno <- computeCsCorrelation(fe, qtlDatasetExample)
    ccSketch <- computeCsCorrelation(fe, qtlSumStatsExample)
    # qtlDatasetExample genotypes are the same panel as qtlSumStatsExample's
    # sketch, so the individual-level (X) and summary (Xcorr) paths must agree.
    expect_equal(dim(ccGeno), c(2L, 2L))
    expect_equal(unname(ccGeno), unname(ccSketch), tolerance = 1e-6)
})

# ===========================================================================
# Credible-set labelling (ported from PR #577)
#
# A variant in several sets goes to the SMALLEST containing set, and the
# cs_<cov> label carries the fit's TRUE effect index rather than a position
# renumbered from 1 -- so a gapped index (L1, L2, L4) survives.
# ===========================================================================

test_that("a multi-CS variant takes the smallest set and is warned about", {
    # v2 is in L1 (size 5) and L4 (size 1); L2 = {6,7}. Gapped: no L3.
    sets <- list(L1 = 1:5, L2 = 6:7, L4 = 2L)
    csTables <- list(list(sets = list(cs = sets)))
    nV <- 10L
    vn <- str_c("v", seq_len(nV))
    expect_warning(
        pos <- .fmCsIdxAtCoverage(0.95, 0.95, csTables, nV, vn),
        "multiple credible sets"
    )
    eff <- .fmEffectIdxAtCoverage(0.95, pos, 0.95, csTables)
    # Smallest-set tie-break: v2 keeps L4 (size 1), whose POSITION is 3 ...
    expect_equal(pos[2], 3L)
    # ... but the label is the TRUE effect index 4, not the position 3.
    expect_equal(eff[2], 4L)
    expect_equal(eff[1], 1L)
    expect_equal(eff[6], 2L)
    expect_equal(eff[8], 0L)
})

test_that("disjoint sets neither warn nor relabel", {
    sets <- list(L1 = 1:3, L2 = 4:5)
    csTables <- list(list(sets = list(cs = sets)))
    vn <- str_c("v", 1:6)
    expect_silent(pos <- .fmCsIdxAtCoverage(0.95, 0.95, csTables, 6L, vn))
    eff <- .fmEffectIdxAtCoverage(0.95, pos, 0.95, csTables)
    expect_equal(eff, c(1L, 1L, 1L, 2L, 2L, 0L))
})


context("post_finemapping_cs_extraction")

# A single-row QtlFineMappingResult wrapping one FineMappingRow. topLoci
# defaults to one row per variant: the row-payload builder requires the two
# to be aligned.
.testFineMappingRow <- function(
    variantIds,
    susieFit = list(),
    topLoci = NULL
) {
    if (is.null(topLoci)) {
        topLoci <- data.frame(
            variant_id = variantIds,
            pip = rep(0, length(variantIds)),
            stringsAsFactors = FALSE
        )
    }
    QtlFineMappingResult(
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "susie",
        entry = list(FineMappingRow(
            variantIds = variantIds,
            susieFit = susieFit,
            topLoci = topLoci
        ))
    )
}

# ===========================================================================
# susieResult
# ===========================================================================

test_that("susieResult reads a bare FineMappingRow, its documented input", {
    # The guard used to require a FineMappingResultBase, so the documented
    # input -- a row -- came back NULL without a word.
    fit <- list(pip = c(0.2, 0.8), sets = list(cs = list()))
    ids <- c("chr1:100:A:G", "chr1:200:C:T")
    row <- FineMappingRow(
        variantIds = ids,
        susieFit = fit,
        topLoci = data.frame(variant_id = ids, pip = c(0.2, 0.8))
    )
    expect_equal(susieResult(list(finemappingEntry = row)), fit)
})

test_that("susieResult returns trimmed result when present", {
    mock_result <- list(pip = c(0.1, 0.5, 0.3), sets = list(cs = list()))
    con_data <- list(
        finemappingEntry = .testFineMappingRow(
            variantIds = c("chr1:100:A:G", "chr1:200:C:T", "chr1:300:G:A"),
            susieFit = mock_result
        )
    )
    result <- susieResult(con_data)
    expect_equal(result, mock_result)
})

test_that("susieResult warns about a narrowed entry and returns its fit", {
    fit <- list(pip = c(0.1, 0.5, 0.3), sets = list(cs = list()))
    fe <- .testFineMappingRow(
        variantIds = c("chr1:100:A:G", "chr1:200:C:T", "chr1:300:G:A"),
        susieFit = fit
    )
    expect_warning(
        out <- susieResult(list(
            finemappingEntry = endoapply(fe, utils::head, 2L)
        )),
        "susieResult\\(\\): the stored fit was made with 3 variants"
    )
    expect_equal(out, fit)
})

# ===========================================================================
# extractTopPipInfo
# ===========================================================================

test_that("extractTopPipInfo finds top PIP variant", {
    con_data <- list(
        finemappingEntry = .testFineMappingRow(
            variantIds = c("chr1:100:A:G", "chr1:200:C:T", "chr1:300:G:A"),
            susieFit = list(pip = c(0.1, 0.7, 0.2))
        ),
        sumstats = list(z = c(1.0, 3.5, -0.5))
    )
    result <- extractTopPipInfo(con_data$finemappingEntry, con_data$sumstats)
    expect_equal(result$top_variant, "chr1:200:C:T")
    expect_equal(result$top_pip, 0.7)
    expect_equal(result$top_z, 3.5)
    expect_equal(result$p_value, pecotmr:::.zToPvalue(3.5))
    expect_equal(result$top_variant_index, 2)
    expect_true(is.na(result$cs_name))
    expect_true(is.na(result$variants_per_cs))
})

test_that("extractTopPipInfo handles ties by taking first max", {
    con_data <- list(
        finemappingEntry = .testFineMappingRow(
            variantIds = c("chr1:100:A:G", "chr1:200:C:T", "chr1:300:G:A"),
            susieFit = list(pip = c(0.5, 0.5, 0.5))
        ),
        sumstats = list(z = c(1.0, 2.0, 3.0))
    )
    result <- extractTopPipInfo(con_data$finemappingEntry, con_data$sumstats)
    expect_equal(result$top_variant_index, 1)
    expect_equal(result$top_pip, 0.5)
})

# ===========================================================================
# extractCsInfo
# ===========================================================================

test_that("extractCsInfo extracts single CS correctly", {
    data(qtlSumStatsExample)
    fe <- .testFineMappingRow(
        variantIds = c("chr1:100:A:G", "chr1:200:C:T", "chr1:300:G:A"),
        susieFit = list(sets = list(cs = list(L_1 = c(1, 2))))
    )
    top_loci_table <- data.frame(
        variant_id = c("chr1:100:A:G", "chr1:200:C:T"),
        pip = c(0.3, 0.8),
        z = c(2.0, 4.5),
        stringsAsFactors = FALSE
    )
    # A single CS short-circuits (no between-CS correlation), so the unrelated
    # ldSource is not consulted.
    result <- extractCsInfo(
        fe,
        csNames = "L_1",
        topLociTable = top_loci_table,
        ldSource = qtlSumStatsExample
    )
    expect_equal(nrow(result), 1)
    expect_equal(result$cs_name, "L_1")
    expect_equal(result$top_variant, "chr1:200:C:T")
    expect_equal(result$top_pip, 0.8)
    expect_equal(result$variants_per_cs, 2)
    expect_equal(result$p_value, pecotmr:::.zToPvalue(4.5), tolerance = 1e-10)
    expect_true(is.na(result$cs_corr_max))
    expect_true(is.na(result$cs_corr_min))
    expect_false("cs_corr_1" %in% colnames(result))
})

test_that("extractCsInfo builds correlation columns from the ldSource", {
    skip_if_not_installed("PlinkMatrix")
    data(qtlSumStatsExample)
    ss <- qtlSumStatsExample
    vids <- rownames(ldReference(ss)[[1L]])
    set.seed(1)
    fit <- list(
        sets = list(cs = list(L_1 = c(1L, 2L, 3L), L_2 = c(90L, 91L))),
        pip = runif(length(vids))
    )
    tl <- data.frame(
        variant_id = vids,
        pip = fit$pip,
        z = rnorm(length(vids)),
        stringsAsFactors = FALSE
    )
    fe <- .testFineMappingRow(
        variantIds = vids,
        susieFit = fit,
        topLoci = tl
    )
    result <- extractCsInfo(
        fe,
        csNames = c("L_1", "L_2"),
        topLociTable = tl,
        ldSource = ss
    )
    expect_equal(nrow(result), 2)
    expect_true(all(
        c("cs_corr_1", "cs_corr_2", "cs_corr_max", "cs_corr_min") %in%
            colnames(result)
    ))
    # The cs_corr_j columns are the columns of the computed between-CS matrix
    # (symmetric; diagonal == 1), reduced on demand from the ldSource.
    cc <- computeCsCorrelation(fe, ss)
    expect_equal(result$cs_corr_1, unname(cc[, 1]))
    expect_equal(result$cs_corr_2, unname(cc[, 2]))
    expect_equal(result$cs_corr_max, rep(abs(cc[1, 2]), 2))
    expect_equal(result$cs_corr_min, rep(abs(cc[1, 2]), 2))
})

test_that("extractCsInfo names a narrowed row's sets by the fit's variants", {
    # The set indices point into the variables the fit was made with. Named
    # by the variants the narrowed row holds instead, they would land one
    # variant off.
    data(qtlSumStatsExample)
    vids <- c("chr1:100:A:G", "chr1:200:C:T", "chr1:300:G:A", "chr1:400:T:C")
    pip <- c(0.1, 0.6, 0.2, 0.1)
    tl <- data.frame(variant_id = vids, pip = pip, z = c(1, 4, 2, 0.5))
    fe <- .testFineMappingRow(
        variantIds = vids,
        susieFit = list(
            pip = set_names(pip, vids),
            sets = list(cs = list(L_1 = c(2L, 3L)))
        ),
        topLoci = tl
    )
    narrowed <- endoapply(fe, utils::tail, 3L)
    expect_warning(
        out <- extractCsInfo(
            narrowed,
            csNames = "L_1",
            topLociTable = tl,
            ldSource = qtlSumStatsExample
        ),
        "extractCsInfo\\(\\): the stored fit was made with 4 variants"
    )
    expect_equal(out$top_variant, "chr1:200:C:T")
    expect_equal(out$variants_per_cs, 2L)
    expect_equal(out$top_variant_index, 2L)
    expect_warning(
        top <- extractTopPipInfo(narrowed, sumstats = list(z = tl$z)),
        "extractTopPipInfo\\(\\)"
    )
    expect_equal(top$top_variant, "chr1:200:C:T")
    expect_equal(top$top_z, 4)
})

test_that("computeCsCorrelation of a narrowed row warns, on the fit's sets", {
    skip_if_not_installed("PlinkMatrix")
    data(qtlSumStatsExample)
    ss <- qtlSumStatsExample
    vids <- rownames(ldReference(ss)[[1L]])
    fe <- .testFineMappingRow(
        variantIds = vids,
        susieFit = list(
            sets = list(cs = list(L_1 = 1:3, L_2 = 90:91)),
            pip = set_names(rep(0.01, length(vids)), vids)
        )
    )
    full <- computeCsCorrelation(fe, ss)
    # Narrowed past both of L_2's variants: the correlation is still the
    # fit's, read off its own variants.
    narrowed <- endoapply(fe, utils::head, 50L)
    expect_warning(
        cc <- computeCsCorrelation(narrowed, ss),
        "computeCsCorrelation\\(\\): the stored fit was made with"
    )
    expect_equal(cc, full)
})

# ===========================================================================
# susieResult: trimmed fit is empty
# ===========================================================================

test_that("susieResult returns NULL when the trimmed susie fit is empty", {
    conData <- list(
        # An empty fit with variants present: topLoci must still be aligned
        # row-for-row, which the entry did not enforce.
        finemappingEntry = FineMappingRow(
            variantIds = c("chr1:100:A:G", "chr1:200:C:T"),
            susieFit = list(),
            topLoci = data.frame(
                variant_id = c("chr1:100:A:G", "chr1:200:C:T"),
                pip = c(0, 0),
                stringsAsFactors = FALSE
            )
        )
    )
    expect_null(susieResult(conData))
})


# ===========================================================================
# Weight extraction and variant parsing guards
# ===========================================================================

test_that("susieRss weight extraction rejects a fit of another block", {
    # A pip vector of a different length than the statistics means the fit
    # and the statistics describe different variant sets; the weights would
    # be silently mis-assigned rather than wrong-looking.
    expect_error(
        pecotmr:::.susieRssExtractWeights(
            fit = list(pip = c(0.1, 0.2)),
            nVariants = 3L,
            requiredFields = c("alpha", "mu")
        ),
        "susieRss fit has 2 variants but the statistics describe 3"
    )
    # With nothing to compare against, the fit is taken as it is.
    expect_equal(
        pecotmr:::.susieRssExtractWeights(
            fit = list(pip = c(0.1, 0.2)),
            nVariants = NA_integer_,
            requiredFields = c("alpha", "mu")
        ),
        c(0, 0)
    )
})

test_that("susieRss weights are zero when the fit lacks coefficient fields", {
    # Without alpha/mu there is nothing to form coefficients from, so the
    # contribution is zero rather than an error or a partial answer.
    w <- pecotmr:::.susieRssExtractWeights(
        fit = list(pip = c(0.1, 0.2, 0.3)),
        nVariants = 3L,
        requiredFields = c("alpha", "mu", "X_column_scale_factors")
    )
    expect_equal(w, c(0, 0, 0))
})

test_that("susieRss weights carry the fit when asked to retain it", {
    w <- pecotmr:::.susieRssExtractWeights(
        fit = list(pip = c(0.1, 0.2, 0.3)),
        nVariants = 3L,
        requiredFields = "absentField",
        fitRetention = "slim"
    )
    expect_false(is.null(attr(w, "fit")))
    expect_equal(attr(w, "fit")$pip, c(0.1, 0.2, 0.3))
})

test_that("buildTopLoci rejects variant ids it cannot place", {
    # Coordinates are required to build the ranges; an unparseable id is an
    # error rather than an NA row that looks like a real locus.
    expect_error(
        pecotmr:::.btlParseVariants(c("rsX", "rsY")),
        "buildTopLoci: parseVariantId produced invalid coordinates"
    )
    # ...and well-formed ids parse to their chrom/pos.
    ok <- pecotmr:::.btlParseVariants(c("chr1:100:A:G", "1:200:C:T"))
    expect_equal(ok$chrom, c("chr1", "chr1"))
    expect_equal(ok$pos, c(100L, 200L))
})


# ===========================================================================
# Empty-input paths in the credible-set merge chain
# ===========================================================================

test_that("merging overlapping sets with nothing to merge yields nothing", {
    expect_equal(
        pecotmr:::.mergeAndUpdateOverlapSets(list(), list()),
        list()
    )
    expect_null(pecotmr:::.combineTopLoci(list()))
})

test_that("correlation extraction drops only each set's own entry", {
    # By position, not by value: a genuine |r| = 1 between two sets counts,
    # magnitudes are used, and a diagonal a few ulps short of 1 (as a
    # factor's correlation gives) is still the set with itself.
    csCorr <- rbind(c(1 - 2e-16, 0.5, -1), c(0.5, 1, -0.9), c(-1, -0.9, 1))
    expect_equal(
        pecotmr:::.extractCorrelations(1L, csCorr),
        list(max_corr = 1, min_corr = 0.5)
    )
    expect_equal(
        pecotmr:::.extractCorrelations(2L, csCorr),
        list(max_corr = 0.9, min_corr = 0.5)
    )
    out <- pecotmr:::.csAppendCorrelationCols(tibble(cs = 1:3), csCorr)
    expect_equal(out$cs_corr_max, c(1, 0.9, 1))
    expect_equal(out$cs_corr_min, c(0.5, 0.5, 0.9))
    single <- pecotmr:::.csAppendCorrelationCols(tibble(cs = 1L), NULL)
    expect_true(is.na(single$cs_corr_max))
})

test_that("susieResult returns NULL when there is no fine-mapping entry", {
    expect_null(susieResult(list(finemappingEntry = NULL)))
    expect_null(susieResult(list(finemappingEntry = 42)))
})


# ===========================================================================
# Small credible-set helpers
# ===========================================================================

test_that("purity lookup answers 0 for a missing or out-of-range set", {
    # 0 rather than NA: these feed a comparison against minAbsCorr, and NA
    # would make an unmeasurable set silently pass the filter.
    expect_equal(pecotmr:::.csPurityAt(1L, c(0.5)), 0.5)
    expect_equal(pecotmr:::.csPurityAt(2L, c(0.5, NA)), 0)
    expect_equal(pecotmr:::.csPurityAt(9L, c(0.5)), 0)
    expect_equal(pecotmr:::.csPurityAt(0L, c(0.5)), 0)
})

test_that("cs labels parse to their trailing index", {
    expect_identical(
        pecotmr:::.csLabelIndex(c("susie_3", "susie_inf_12", "susie_0")),
        c(3L, 12L, 0L)
    )
    # 0 marks "in no credible set", which is what an empty or NA label means.
    expect_identical(pecotmr:::.csLabelIndex(c(NA, "")), c(0L, 0L))
})

test_that("the alpha row helper returns a plain numeric row", {
    am <- matrix(1:6, 2L, 3L)
    expect_equal(pecotmr:::.amRow(2L, am), c(2, 4, 6))
    expect_type(pecotmr:::.amRow(1L, am), "double")
    expect_equal(length(pecotmr:::.fsusieAlphaList(am)), 2L)
})

test_that("between-CS correlation refuses an ldSource it cannot read LD from", {
    # The correlation is derived from the source's LD and never stored on the
    # fit, so an object that carries none cannot be silently accepted.
    expect_error(
        pecotmr:::.rowCsCorrelation(list(), 42),
        "requires a QtlDataset, QtlSumStats, or GwasSumStats"
    )
})


# ===========================================================================
# Coverage-indexed lookups and the buildTopLoci column builders
# ===========================================================================

test_that("a coverage level the tables do not carry yields no credible sets", {
    # Asking for 50% when only 95% was computed is not an error: the variant
    # simply belongs to no set at that level.
    tbl <- list(list(sets = list(cs = list(L1 = 1:2))))
    expect_equal(
        pecotmr:::.fmCsIdxAtCoverage(0.5, c(0.95), tbl, nV = 3L),
        integer(3)
    )
    # ...and the effect-index mapping passes its input through unchanged.
    expect_equal(
        pecotmr:::.fmEffectIdxAtCoverage(0.5, c(7L, 8L), c(0.95), tbl),
        c(7L, 8L)
    )
})

test_that("effect indices come from the L-names, falling back to position", {
    # susie names its sets L<k>; anything else is positional so the mapping
    # never silently collapses two effects onto one index.
    expect_equal(pecotmr:::.fmEffectIndices(list(1, 2)), 1:2)
    expect_equal(
        pecotmr:::.fmEffectIndices(set_names(list(1, 2), c("L3", "L5"))),
        c(3L, 5L)
    )
    # A name that is not L<int> falls back to its own position, not to NA.
    expect_equal(
        pecotmr:::.fmEffectIndices(set_names(list(1, 2), c("L3", "junk"))),
        c(3L, 2L)
    )
})

test_that("coverage levels are NA when the tables carry no attribute", {
    expect_equal(pecotmr:::.btlCoverage(list(1, 2)), c(NA_real_, NA_real_))
    ct <- list(1, 2)
    attr(ct, "coverage") <- c(0.95, 0.5)
    expect_equal(pecotmr:::.btlCoverage(ct), c(0.95, 0.5))
})

test_that("the N column falls back to the fit N and recycles a scalar", {
    # Numeric throughout, so a fractional effective N is not truncated.
    expect_equal(pecotmr:::.btlNColumn(NULL, 500L, 3L), rep(500L, 3L))
    expect_equal(pecotmr:::.btlNColumn(250, 500L, 3L), rep(250, 3L))
    expect_equal(pecotmr:::.btlNColumn(c(1, 2, 3), 500L, 3L), c(1, 2, 3))
    expect_type(pecotmr:::.btlNColumn(250.5, 500L, 2L), "double")
})


# ===========================================================================
# buildTopLoci per-condition blocks
# ===========================================================================

test_that("conditional lfsr is all-NA when the fit carries no clfsr", {
    clf <- array(0.1, dim = c(2L, 3L, 1L))
    out <- pecotmr:::.btlCondLfsr(
        list(lfsr = clf),
        conditionIdx = 1L,
        coverageValues = c(0.95),
        covSorted = c(0.5),
        csTables = list(list(sets = list(cs = list(L1 = 1:2)))),
        nV = 3L
    )
    expect_length(out, 3L)
    expect_true(all(is.na(out)))
})

test_that("an empty credible-set spec still yields a correctly sized block", {
    # tibble(.rows = nV): zero columns but the right number of rows, so it
    # binds against the other blocks instead of collapsing the frame.
    out <- pecotmr:::.btlCsBlock(
        "susie",
        list(
            csEffectByCov = list(),
            csColNames = character(0),
            csPurityByCov = list()
        ),
        nV = 4L
    )
    expect_equal(nrow(out), 4L)
    expect_equal(ncol(out), 0L)
})


# ===========================================================================
# computeCsCorrelation guards and the empty top_loci assembly
# ===========================================================================

test_that("combining fits with no top_loci yields the empty table, not NULL", {
    # The empty table keeps its full column set, so downstream binds and
    # column selections still work on a result that found nothing.
    out <- pecotmr:::.ppFitsCombine(list(list(a = 1), list(b = 2)))
    expect_s3_class(out$top_loci, "tbl_df")
    expect_equal(nrow(out$top_loci), 0L)
    expect_gt(ncol(out$top_loci), 0L)
})

test_that("the fit region spans one chromosome or is refused", {
    r <- pecotmr:::.csVariantRegion(c("chr1:100:A:G", "chr1:200:C:T"))
    expect_s4_class(r, "GRanges")
    expect_equal(as.character(GenomicRanges::seqnames(r)), "chr1")
    # Variants on two chromosomes have no single region to pull LD for.
    expect_error(
        pecotmr:::.csVariantRegion(c("chr1:100:A:G", "chr2:200:C:T")),
        "fit variants span multiple chromosomes"
    )
})

test_that("the fit region reads a variant id however a panel spells it", {
    region <- function(ids) as.character(pecotmr:::.csVariantRegion(ids))
    expect_equal(region(c("chr1:100:A:G", "chr1:200:C:T")), "chr1:100-200")
    expect_equal(region(c("chr1_100_A_G", "chr1_200_C_T")), "chr1:100-200")
    expect_equal(region(c("1:100:A:G", "1:200:C:T")), "chr1:100-200")
})

test_that("credible-set genotypes must cover every fit variant", {
    # Silently correlating a subset would report a purity for a set the
    # genotypes cannot actually measure.
    data(qtlDatasetExample)
    expect_error(
        pecotmr:::.csGenotypesForFit(
            qtlDatasetExample,
            c("chr22:1:A:G", "chr22:2:C:T")
        ),
        "fit variant\\(s\\) absent from the QtlDataset genotypes"
    )
})


test_that("buildTopLoci on no variants returns the empty table", {
    out <- buildTopLoci(
        fit = list(),
        csTables = list(),
        variantNames = character(0),
        method = "susie"
    )
    expect_s3_class(out, "tbl_df")
    expect_equal(nrow(out), 0L)
    expect_gt(ncol(out), 0L)
})

test_that("the multi-CS warning falls back to a positional variant label", {
    # With no variant names the warning still has to identify which variant,
    # so it reports #<index> rather than an empty or NA name.
    expect_warning(
        pecotmr:::.fmWarnMultiCs(
            memb = list(integer(0), c(1L, 2L)),
            out = c(0L, 1L),
            bestSize = c(0L, 2L),
            sets = set_names(list(1:2, 3:4), c("L1", "L2")),
            variantNames = NULL
        ),
        "Variant #2 is in multiple credible sets: L1, L2"
    )
    # With names it uses the name.
    expect_warning(
        pecotmr:::.fmWarnMultiCs(
            memb = list(integer(0), c(1L, 2L)),
            out = c(0L, 1L),
            bestSize = c(0L, 2L),
            sets = set_names(list(1:2, 3:4), c("L1", "L2")),
            variantNames = c("chr1:100:A:G", "chr1:200:C:T")
        ),
        "Variant chr1:200:C:T is in multiple credible sets"
    )
})


# ===========================================================================
# fSuSiE weight shaping
# ===========================================================================

test_that("fsusie weight rownames fall back through the fit's own names", {
    # Three sources in priority order, because a trimmed fit may have dropped
    # whichever one the caller expected. Unnamed weights would silently
    # misalign against the variant set downstream.
    W <- matrix(0, 3L, 2L)
    expect_equal(
        rownames(pecotmr:::.fsusieWeightsNames(
            W,
            list(),
            c("v1", "v2", "v3"),
            NULL,
            3L,
            2L
        )),
        c("v1", "v2", "v3")
    )
    expect_equal(
        rownames(pecotmr:::.fsusieWeightsNames(
            W,
            list(csd_X = set_names(1:3, c("c1", "c2", "c3"))),
            NULL,
            NULL,
            3L,
            2L
        )),
        c("c1", "c2", "c3")
    )
    expect_equal(
        rownames(pecotmr:::.fsusieWeightsNames(
            W,
            list(pip = set_names(c(0.1, 0.2, 0.3), c("p1", "p2", "p3"))),
            NULL,
            NULL,
            3L,
            2L
        )),
        c("p1", "p2", "p3")
    )
    # No source at all: left unnamed rather than given made-up names.
    expect_null(
        rownames(pecotmr:::.fsusieWeightsNames(W, list(), NULL, NULL, 3L, 2L))
    )
})

test_that("the fsusie fast path uses a trimmed fit's precomputed coef", {
    # fineMappingPipeline computes coef eagerly before trimming drops
    # fitted_wc, so a trimmed fit needs no wavelet reconstruction at all.
    cf <- matrix(1:6, 3L, 2L)
    W <- pecotmr:::.fsusieWeightsFastPath(
        list(coef = cf, fitted_wc = NULL),
        c("a", "b", "c"),
        fitRetention = "slim"
    )
    expect_equal(rownames(W), c("a", "b", "c"))
    expect_false(is.null(attr(W, "fit")))
    # A fit that still carries fitted_wc is NOT the fast path.
    expect_null(pecotmr:::.fsusieWeightsFastPath(
        list(coef = cf, fitted_wc = list(1)),
        c("a", "b", "c"),
        fitRetention = "none"
    ))
})


# ===========================================================================
# Per-token fit dispatch
#
# susieInf is fitted whenever another token chains from it, but it is only
# EMITTED as its own result when the caller asked for it. These are the two
# arms of that distinction.
# ===========================================================================

test_that("susieInf is skipped as a result when it was only a chain input", {
    # Requesting susie alone with initializeWithSusieInf still fits an inf
    # model to chain from, but keepInf is FALSE so it must not surface as
    # its own method.
    chainOnly <- pecotmr:::.fmResolveSusieChain("susie", TRUE)
    expect_false(chainOnly$keepInf)
    expect_null(pecotmr:::.fmXFitOne(
        "susieInf",
        chainOnly,
        "INFFIT",
        X = NULL,
        y = NULL,
        coverage = 0.95,
        methodArgs = list(),
        verbose = 0,
        ctx = "c1",
        tid = "t1"
    ))
    expect_null(pecotmr:::.fmRssFitOne(
        "susieInf",
        chainOnly,
        "INFFIT",
        z = NULL,
        ld = list(),
        n = 100L,
        coverage = 0.95,
        methodArgs = list(),
        verbose = 0,
        label = "lab",
        susieRssParam = SusieRssParam(
            rFinite = NULL,
            rMismatch = NULL,
            control = NULL,
            serFallback = FALSE
        )
    ))
})

test_that("susieInf is returned as its own fit when it was requested", {
    asked <- pecotmr:::.fmResolveSusieChain(c("susie", "susieInf"), TRUE)
    expect_true(asked$keepInf)
    expect_equal(
        pecotmr:::.fmXFitOne(
            "susieInf",
            asked,
            "INFFIT",
            X = NULL,
            y = NULL,
            coverage = 0.95,
            methodArgs = list(),
            verbose = 0,
            ctx = "c1",
            tid = "t1"
        ),
        "INFFIT"
    )
    res <- pecotmr:::.fmRssFitOne(
        "susieInf",
        asked,
        "INFFIT",
        z = NULL,
        ld = list(),
        n = 100L,
        coverage = 0.95,
        methodArgs = list(),
        verbose = 0,
        label = "lab",
        susieRssParam = SusieRssParam(
            rFinite = NULL,
            rMismatch = NULL,
            control = NULL,
            serFallback = FALSE
        )
    )
    expect_equal(res$fit, "INFFIT")
    expect_false(res$isStd)
})


# ===========================================================================
# Full-fit column assembly
# ===========================================================================

test_that("variant count falls back to the CS vector when alpha is unusable", {
    # A NULL or 1-D alpha carries no variant axis, so the row count has to
    # come from the per-variant CS positions instead -- otherwise the block
    # would be the wrong length and misalign against its siblings.
    f <- pecotmr:::.fullFitColumns
    expect_equal(
        nrow(f(
            alpha = NULL,
            mu = NULL,
            scale = NULL,
            primaryCsPos = c(0L, 1L, 0L),
            effectOf = 1L
        )),
        3L
    )
    expect_equal(
        nrow(f(
            alpha = c(0.5, 0.5),
            mu = NULL,
            scale = NULL,
            primaryCsPos = c(0L, 1L),
            effectOf = 1L
        )),
        2L
    )
})

test_that("includeAllCs widens to every effect rather than the kept ones", {
    # Without it only effects that survived CS filtering get columns; with it
    # every row of alpha does, labelled L1..Lk.
    a <- matrix(c(0.3, 0.7, 0.6, 0.4), nrow = 2L, byrow = TRUE)
    out <- pecotmr:::.fullFitColumns(
        alpha = a,
        mu = a,
        scale = c(1, 1),
        primaryCsPos = c(0L, 1L),
        effectOf = c(1L, 2L),
        credibleSetParam = CredibleSetParam(
            includeAllCs = TRUE,
            perCsColumns = "alpha"
        )
    )
    expect_equal(nrow(out), 2L)
    expect_gt(ncol(out), 1L)
})

test_that("susie weight extraction can carry the fit alongside the weights", {
    w <- pecotmr:::.susieExtractWeights(
        fit = list(pip = c(0.1, 0.2)),
        X = NULL,
        requiredFields = "absentField",
        fitRetention = "slim"
    )
    expect_equal(attr(w, "fit")$pip, c(0.1, 0.2))
    # Without the required fields the weights are zero, not an error.
    expect_equal(as.numeric(w), c(0, 0))
})


# ===========================================================================
# Conditional lfsr fill
# ===========================================================================

test_that("conditional lfsr is filled from the primary credible set", {
    # Each variant takes the lfsr of the effect its primary-coverage CS
    # belongs to; variants in no set stay NA rather than borrowing one.
    clf <- array(0.05, dim = c(2L, 3L, 1L))
    tbl <- list(list(sets = list(cs = set_names(list(c(1L, 2L)), "L1"))))
    out <- pecotmr:::.btlCondLfsr(
        list(clfsr = clf),
        conditionIdx = 1L,
        coverageValues = 0.95,
        covSorted = 0.95,
        csTables = tbl,
        nV = 3L
    )
    expect_equal(out[1:2], c(0.05, 0.05))
    expect_true(is.na(out[[3L]]))
})

test_that("a credible set naming an out-of-range effect is skipped", {
    # L9 against a 2-effect lfsr array would index out of bounds; the set is
    # skipped so the remaining sets still fill, rather than erroring.
    clf <- array(0.05, dim = c(2L, 3L, 1L))
    tbl <- list(list(sets = list(cs = set_names(list(c(1L, 2L)), "L9"))))
    out <- pecotmr:::.btlCondLfsr(
        list(clfsr = clf),
        conditionIdx = 1L,
        coverageValues = 0.95,
        covSorted = 0.95,
        csTables = tbl,
        nV = 3L
    )
    expect_true(all(is.na(out)))
})

# ---------------------------------------------------------------------------
# susieInf chaining and per-token skips: a chained token reuses the shared
# susieInf fit, and a token that produces no fit drops out of the block.
# ---------------------------------------------------------------------------

test_that(".fmXFitOne threads the shared susieInf fit into chained tokens", {
    local_mocked_bindings(
        .fmFitSusieIndiv = function(
            X,
            y,
            tk,
            chainFromInf,
            coverage,
            userArgs
        ) {
            list(tk = tk, chained = !is.null(chainFromInf))
        },
        .package = "pecotmr"
    )
    chain <- pecotmr:::.fmResolveSusieChain(c("susie", "susieInf"), TRUE)
    expect_true(chain$chainSusie)
    expect_true(
        pecotmr:::.fmXFitOne(
            "susie",
            chain,
            list(S = TRUE),
            X = NULL,
            y = NULL,
            coverage = 0.95,
            methodArgs = list(),
            verbose = 0,
            ctx = "c1",
            tid = "t1"
        )$chained
    )
    # susieAsh is not in this chain, so it fits from scratch.
    expect_false(
        pecotmr:::.fmXFitOne(
            "susieAsh",
            chain,
            list(S = TRUE),
            X = NULL,
            y = NULL,
            coverage = 0.95,
            methodArgs = list(),
            verbose = 0,
            ctx = "c1",
            tid = "t1"
        )$chained
    )
    chainAsh <- pecotmr:::.fmResolveSusieChain(c("susieAsh", "susieInf"), TRUE)
    expect_true(
        pecotmr:::.fmXFitOne(
            "susieAsh",
            chainAsh,
            list(S = TRUE),
            X = NULL,
            y = NULL,
            coverage = 0.95,
            methodArgs = list(),
            verbose = 0,
            ctx = "c1",
            tid = "t1"
        )$chained
    )
})

test_that(".fmFitXBlock skips a token that produced no fit", {
    local_mocked_bindings(
        .fmXInfFit = function(chainLocal, ...) NULL,
        .fmXFitOne = function(tk, chainLocal, infFit, ...) {
            if (tk == "susie") NULL else list(tk = tk)
        },
        .fmXPostprocess = function(fit, tk, ...) list(done = tk),
        .fmXCrossValidate = function(out, ...) out,
        .package = "pecotmr"
    )
    out <- pecotmr:::.fmFitXBlock(
        X = NULL,
        y = NULL,
        toRun = c("susie", "lasso"),
        initializeWithSusieInf = FALSE
    )
    # The NULL-fit token contributes no entry rather than an empty one.
    expect_equal(names(out), "lasso")
})

test_that(".fmRssFitStd threads the shared susieInf fit when chained", {
    local_mocked_bindings(
        .fmFitSusieRss = function(
            z,
            R,
            n,
            tk,
            chainFromInf,
            coverage,
            userArgs,
            rFinite,
            rMismatch,
            rssControl,
            ...
        ) {
            list(tk = tk, chained = !is.null(chainFromInf))
        },
        .package = "pecotmr"
    )
    chain <- pecotmr:::.fmResolveSusieChain(c("susie", "susieInf"), TRUE)
    out <- pecotmr:::.fmRssFitStd(
        "susie",
        chain,
        list(S = TRUE),
        z = NULL,
        ld = list(),
        n = 100L,
        coverage = 0.95,
        methodArgs = list(),
        verbose = 0,
        label = "lab",
        susieRssParam = SusieRssParam(
            rFinite = NULL,
            rMismatch = NULL,
            control = NULL,
            serFallback = FALSE
        )
    )
    expect_true(out$fit$chained)
})

test_that(".fmFitRssBlock skips a token that produced no fit", {
    local_mocked_bindings(
        .fmRssInfFit = function(chainLocal, ...) NULL,
        .fmRssFitOne = function(tk, chainLocal, infFit, ...) {
            if (tk == "susie") {
                NULL
            } else {
                list(fit = list(tk = tk), isStd = FALSE)
            }
        },
        .fmRssPostprocess = function(fit, ...) list(done = fit$tk),
        .package = "pecotmr"
    )
    out <- pecotmr:::.fmFitRssBlock(
        z = NULL,
        ld = list(),
        n = 100L,
        toRun = c("susie", "susieAsh"),
        initializeWithSusieInf = FALSE
    )
    expect_equal(names(out), "susieAsh")
})

test_that("computeCsTables falls back to 0.95 when nothing supplies coverage", {
    skip_if_not_installed("susieR")
    d <- .makeUnivariateData(seed = 7, n = 200, p = 8, effect_idx = c(2))
    fit <- susieR::susie(d$X, d$y, L = 4)
    # Neither the argument nor the fit names a coverage.
    fit$sets$requested_coverage <- NULL
    cts <- pecotmr:::computeCsTables(
        fit,
        d$X,
        coverage = NULL,
        secondaryCoverage = 0.5,
        method = "susie",
        csInput = "X"
    )
    expect_equal(attr(cts, "coverage"), c(0.95, 0.5))
    expect_equal(names(cts), c("CS_95_susie", "CS_50_susie"))
})

test_that(".ppAssembleRes records sample names from a matrix dataY", {
    Y <- matrix(
        1:6,
        nrow = 3L,
        dimnames = list(c("s1", "s2", "s3"), c("a", "b"))
    )
    topLoci <- data.frame(
        variant_id = "chr1:1:A:G",
        pip = 0.9,
        stringsAsFactors = FALSE
    )
    res <- pecotmr:::.ppAssembleRes(
        topLoci,
        NULL,
        NULL,
        fit = list(),
        method = "susie",
        dataY = Y,
        otherQuantities = NULL,
        signalCutoff = 0
    )
    expect_equal(res$sampleNames, c("s1", "s2", "s3"))
    # A list dataY (multi-context) has no single sample vector to record.
    expect_null(pecotmr:::.sampleNamesFromDataY(list(Y)))
})

test_that(".btlParseVariants surfaces a parse failure as a chained error", {
    local_mocked_bindings(
        parseVariantId = function(...) stop("boom"),
        .package = "pecotmr"
    )
    cnd <- expect_error(
        pecotmr:::.btlParseVariants("chr1:1:A:G"),
        "buildTopLoci: parseVariantId failed"
    )
    # try_fetch(parent = cnd) keeps the cause as a real condition rather than
    # flattening it into the message, so the original is still reachable.
    expect_s3_class(cnd$parent, "condition")
    expect_match(conditionMessage(cnd$parent), "boom")
})

test_that(".btlParseVariants requires one parsed row per variant", {
    local_mocked_bindings(
        parseVariantId = function(v) {
            data.frame(chrom = "chr1", pos = 1L, A1 = "A", A2 = "G")
        },
        .package = "pecotmr"
    )
    expect_error(
        pecotmr:::.btlParseVariants(c("chr1:1:A:G", "chr1:2:C:T")),
        "did not return one row per variant"
    )
})

test_that(".btlCondLfsr yields all-NA when the primary CS is empty", {
    clf <- array(0.05, dim = c(1L, 3L, 1L))
    tables <- list(list(sets = list(cs = list())))
    out <- pecotmr:::.btlCondLfsr(
        list(clfsr = clf),
        conditionIdx = 1L,
        coverageValues = 0.95,
        covSorted = 0.95,
        csTables = tables,
        nV = 3L
    )
    expect_length(out, 3L)
    expect_true(all(is.na(out)))
})

.fmw_pipRow <- function() {
    FineMappingRow(
        variantIds = c("chr1:100:A:G", "chr1:200:C:T"),
        susieFit = list(pip = c(0.8, 0.2)),
        topLoci = data.frame(
            variant_id = c("chr1:100:A:G", "chr1:200:C:T"),
            pip = c(0.8, 0.2),
            stringsAsFactors = FALSE
        )
    )
}

test_that(".extractCsEntryRows needs a resolvable pip column", {
    topLoci <- data.frame(
        variant_id = c("v1", "v2"),
        cs_95 = c(1L, 1L),
        beta = c(1, 2),
        stringsAsFactors = FALSE
    )
    local_mocked_bindings(
        .fmrRowTopLoci = function(e) topLoci,
        .package = "pecotmr"
    )
    # The credible-set column is present, but there is no pip to rank by.
    expect_null(pecotmr:::.extractCsEntryRows(1L, list("dummy"), "cs_95"))
})

test_that("susieResult returns NULL for an empty susie fit", {
    expect_null(susieResult(list()))
    expect_null(susieResult(list(a = 1)))
    row <- FineMappingRow(
        variantIds = "chr1:1:A:G",
        susieFit = list(),
        topLoci = data.frame(
            variant_id = "chr1:1:A:G",
            pip = 0.5,
            stringsAsFactors = FALSE
        )
    )
    res <- GwasFineMappingResult(
        studyName = "G1",
        method = "susie",
        entry = list(row)
    )
    # A fine-mapping result is present, but it carries no fit to return.
    expect_null(susieResult(list(finemappingEntry = res)))
})

test_that(".btlFullFitBlock defaults the primary CS position to zeros", {
    cs <- list(csIdxByCov = list(), covSorted = numeric(0))
    out <- pecotmr:::.btlFullFitBlock(
        fit = list(),
        post = list(),
        coverageValues = numeric(0),
        cs = cs,
        csTables = list(),
        nV = 4L,
        opts = list()
    )
    # No credible sets at any coverage: every variant gets CS position 0.
    expect_equal(nrow(out), 4L)
})

test_that(".fsusieScaleCols reads the wavelet columns off a flat prior", {
    skip_if_not_installed("fsusieR")
    skip_if_not_installed("wavethresh")
    obj <- .fw_makeFsusieFit(prior = "mixture_normal")
    expect_false(
        is_in(
            "mixture_normal_per_scale",
            class(fsusieR::get_G_prior(obj$fit))
        )
    )
    # A flat prior has no per-scale index to read, so the column count comes
    # from the fitted wavelet coefficients themselves.
    expect_equal(
        pecotmr:::.fsusieScaleCols(obj$fit),
        ncol(as.matrix(obj$fit$fitted_wc[[1L]]))
    )
    W <- fsusieWeights(fsusieFit = obj$fit, variantIds = colnames(obj$X))
    expect_equal(dim(W), c(ncol(obj$X), ncol(obj$Y)))
})

test_that("the fSuSiE credible band stops where fsusieR lacks its method", {
    skip_if_not_installed("fsusieR")
    # The band is fsusieR's unexported update_cal_credible_band.susiF(): an
    # fsusieR without it (renamed upstream) is an error naming it, not a fit
    # without a band. The fit here has no band yet.
    local_mocked_bindings(
        update_cal_credible_band.susiF = NULL,
        .package = "fsusieR"
    )
    expect_error(
        pecotmr:::.fsusiePopulateCredibleBand(list()),
        "update_cal_credible_band.susiF not found"
    )
})

test_that("fsusieWeights attaches the fit only when asked", {
    skip_if_not_installed("fsusieR")
    skip_if_not_installed("wavethresh")
    obj <- .fw_fsusieDefault
    kept <- fsusieWeights(
        fsusieFit = obj$fit,
        variantIds = colnames(obj$X),
        fitRetention = "slim"
    )
    expect_false(is.null(attr(kept, "fit")))
    plain <- fsusieWeights(fsusieFit = obj$fit, variantIds = colnames(obj$X))
    expect_null(attr(plain, "fit"))
})

test_that("mvsusieRssWeights attaches the fit only when asked", {
    skip_if_not_installed("mvsusieR")
    m <- .rrwMulti(n = 80, p = 8, K = 2)
    fakeCoef <- matrix(rnorm((m$p + 1) * m$K), nrow = m$p + 1, ncol = m$K)
    local_mocked_bindings(
        coef.mvsusie = function(...) fakeCoef,
        .package = "mvsusieR"
    )
    kept <- mvsusieRssWeights(
        m$stat,
        m$ldReference,
        mvsusieRssFit = "precomputed_fit",
        fitRetention = "slim"
    )
    expect_false(is.null(attr(kept, "fit")))
    expect_equal(dim(kept), c(m$p, m$K))
})

test_that(".rowCsCorrelation dispatches a QtlDataset to the genotype path", {
    data(qtlDatasetExample)
    local_mocked_bindings(
        .rowCsCorrelationGeno = function(parts, ldSource) "GENO_PATH",
        .package = "pecotmr"
    )
    # Individual-level data reads LD from dosage, not from summary stats.
    expect_equal(
        pecotmr:::.rowCsCorrelation(list(), qtlDatasetExample),
        "GENO_PATH"
    )
})

test_that(".btlCondLfsr is all-NA when no table matches the primary coverage", {
    clf <- array(0.05, dim = c(1L, 3L, 1L))
    tables <- list(list(sets = list(cs = list(L1 = 1:2))))
    # covSorted names 0.70 but the only computed table is at 0.95, so there
    # is no primary table to read the conditional lfsr out of.
    out <- pecotmr:::.btlCondLfsr(
        list(clfsr = clf),
        conditionIdx = 1L,
        coverageValues = 0.95,
        covSorted = 0.70,
        csTables = tables,
        nV = 3L
    )
    expect_true(all(is.na(out)))
    # Control: when the coverages line up, the CS members are filled.
    filled <- pecotmr:::.btlCondLfsr(
        list(clfsr = clf),
        conditionIdx = 1L,
        coverageValues = 0.95,
        covSorted = 0.95,
        csTables = tables,
        nV = 3L
    )
    expect_equal(filled[1:2], c(0.05, 0.05))
    expect_true(is.na(filled[[3L]]))
})

test_that("mergeSusieCs returns NULL when the combined table is empty", {
    local_mocked_bindings(
        .fmExtractTopLoci = function(fineMappingResult, csCol) list(a = 1),
        .combineTopLoci = function(x) NULL,
        .package = "pecotmr"
    )
    res <- GwasFineMappingResult(
        studyName = "G1",
        method = "susie",
        entry = list(.fmw_pipRow())
    )
    # Rows were extracted, but combining them produced nothing to merge.
    expect_null(mergeSusieCs(res, coverage = 0.95))
})

test_that("susie*Weights: fitRetention / stat / methodArgs guards fire", {
    # Each guard is the first statement, so the remaining arguments stay
    # unforced and can be left as placeholders.
    expect_error(
        susieWeights(fitRetention = NA),
        "must be a character vector"
    )
    expect_error(
        susieAshWeights(fitRetention = 1L),
        "must be a character vector"
    )
    expect_error(
        susieInfWeights(fitRetention = "sometimes"),
        "must be one of"
    )
    expect_error(
        susieRssWeights(stat = "nope"),
        "stat.*Must be of type 'list'"
    )
    expect_error(
        susieInfRssWeights(stat = "nope"),
        "stat.*Must be of type 'list'"
    )
    expect_error(
        susieAshRssWeights(stat = "nope"),
        "stat.*Must be of type 'list'"
    )
})

test_that("mvsusie / fsusie wrappers: numeric guards fire", {
    expect_error(
        fitMvsusie(NULL, NULL, NULL, coverage = 2),
        "coverage.*is not <= 1"
    )
    expect_error(
        fitMvsusieRss(NULL, NULL, N = -1, NULL),
        "N.*is not >= 0"
    )
    expect_error(
        fitMvsusieRss(NULL, NULL, N = 100, NULL, coverage = -1),
        "coverage.*is not >= 0"
    )
    expect_error(
        fsusieGetCs(NULL, NULL, requestedCoverage = 2),
        "requestedCoverage.*is not <= 1"
    )
})


test_that(".fmwConcat answers an empty list for no pieces", {
    expect_identical(pecotmr:::.fmwConcat(list()), list())
})

test_that(".ufOverlapPairs needs at least two sets to form a pair", {
    expect_identical(pecotmr:::.ufOverlapPairs(list()), list())
    expect_identical(pecotmr:::.ufOverlapPairs(list(1L)), list())
})

test_that(".btlPrimaryEffects answers integer(0) with no primary CS", {
    # No coverage values at all, and a coverage that matches no CS: both mean
    # there is no primary set whose effects could be named.
    expect_identical(
        pecotmr:::.btlPrimaryEffects(
            c(0.95),
            list(covSorted = numeric(0)),
            list()
        ),
        integer(0)
    )
    expect_identical(
        pecotmr:::.btlPrimaryEffects(c(0.95), list(covSorted = 0.5), list()),
        integer(0)
    )
})

test_that(".btlCondLfsrForSet answers NULL for an unusable effect index", {
    clf <- array(0, dim = c(1L, 2L, 1L))
    # effect index out of range for clf's first dimension
    expect_null(
        pecotmr:::.btlCondLfsrForSet(1L, list(1L), c(99L), clf, 1L, 2L)
    )
    # in range, but the set names no variant inside 1..nV
    expect_null(
        pecotmr:::.btlCondLfsrForSet(1L, list(integer(0)), c(1L), clf, 1L, 2L)
    )
})

test_that("serWeights extracts weights from a single-effect fit", {
    skip_if_not_installed("susieR")
    # `ser` was listed in .twasFineMappingTokens() but had no implementation
    # and no .twasMethodMap entry, so requesting it produced a stub that
    # dispatch could not satisfy. The SER model carries the same
    # alpha/mu/X_column_scale_factors structure as a SuSiE fit -- with one
    # row of alpha -- so extraction is the same operation.
    set.seed(1)
    nObs <- 200L
    nVar <- 20L
    X <- matrix(rnorm(nObs * nVar), nObs, nVar)
    y <- X[, 3] * 0.5 + rnorm(nObs)
    z <- map_dbl(
        seq_len(nVar),
        function(j) summary(stats::lm(y ~ X[, j]))$coefficients[2, 3]
    )
    fit <- suppressWarnings(susieR::susie_ser(z = z, n = nObs))
    expect_true(all(
        is_in(c("alpha", "mu", "X_column_scale_factors"), names(fit))
    ))
    expect_equal(nrow(fit$alpha), 1L)

    w <- serWeights(serFit = fit)
    expect_length(w, nVar)
    expect_false(all(w == 0))
    expect_equal(which.max(abs(w)), 3L)

    # X is only a dimension cross-check, and optional.
    expect_equal(serWeights(X = X, serFit = fit), w)
    expect_error(
        serWeights(X = X[, 1:5], serFit = fit),
        "serWeights: the fit is on [0-9]+ variants, but `X` has 5 columns"
    )
    # Shares the fit-derived extractors' message, naming its own token.
    expect_error(serWeights(), "no 'ser' fit supplied")
})

test_that(".fmSerScreen: off at 0, skips no signal, keeps signal, adaptive", {
    skip_if_not_installed("susieR")
    set.seed(1)
    n <- 150L
    p <- 25L
    X <- matrix(rnorm(n * p), n, p)
    colnames(X) <- sprintf("chr1:%d:A:G", 100L * seq_len(p))
    yNull <- rnorm(n) # no association
    ySig <- X[, 1] * 2 + rnorm(n, sd = 0.3) # strong single effect at v1
    fn <- function(...) suppressMessages(pecotmr:::.fmSerScreen(...))
    expect_true(fn(X, yNull, 0)) # cutoff 0 disables -> always keep
    expect_false(fn(X, yNull, 0.5)) # no PIP that high -> skip
    expect_true(fn(X, ySig, 0.5)) # strong signal clears 0.5 -> keep
    expect_true(fn(X, ySig, -1)) # adaptive 3/p: signal keeps
    expect_false(fn(X, yNull, -1)) # adaptive 3/p: null skips
    expect_true(fn(X, yNull, NA)) # malformed cutoff -> advisory keep
})

# Capture what buildMvsusieMixturePrior() hands the engine, which is the only
# thing the wrapper is responsible for: the engine itself is mvsusieR's.
.fmw_captureMixturePrior <- function(expr) {
    captured <- NULL
    local_mocked_bindings(
        create_mixture_prior = function(...) {
            captured <<- list(...)
            "PRIOR"
        },
        .package = "mvsusieR"
    )
    force(expr)
    captured
}

test_that("buildMvsusieMixturePrior: canonical arm names only R", {
    args <- .fmw_captureMixturePrior(
        buildMvsusieMixturePrior(conditionNames = c("c1", "c2"))
    )
    # create_mixture_prior() tests the two with missing(), so the unused name
    # must be ABSENT, not NULL -- supplying both trips its own stop().
    expect_false("mixture_prior" %in% names(args))
    expect_equal(args$R, 2L)
    expect_equal(args$include_indices, c("c1", "c2"))
    expect_equal(args$weights_tol, 1e-10)
})

test_that("buildMvsusieMixturePrior: data-driven arm omits R", {
    U <- list(compA = diag(2), compB = diag(2) * 2)
    args <- .fmw_captureMixturePrior(buildMvsusieMixturePrior(
        conditionNames = c("c1", "c2"),
        mixtureMatrices = U,
        mixtureWeights = c(compA = 0.25, compB = 0.75),
        weightsTol = 1e-8
    ))
    expect_false("R" %in% names(args))
    expect_equal(names(args$mixture_prior$matrices), c("compA", "compB"))
    expect_equal(args$mixture_prior$weights, c(compA = 0.25, compB = 0.75))
    expect_equal(args$include_indices, c("c1", "c2"))
    expect_equal(args$weights_tol, 1e-8)
})

test_that("buildMvsusieMixturePrior: NULL mixtureWeights stay uniform", {
    args <- .fmw_captureMixturePrior(
        buildMvsusieMixturePrior(mixtureMatrices = list(compA = diag(2)))
    )
    # Absent rather than NULL: create_mixture_prior() fills uniform weights
    # when `weights` is missing from the mixture.
    expect_false("weights" %in% names(args$mixture_prior))
    expect_equal(names(args$mixture_prior$matrices), "compA")
})

test_that("buildMvsusieMixturePrior: unnamed conditions need an explicit R", {
    # length(NULL) is 0, which create_cov_canonical() turns into a 0 x 0
    # subscript error deep in the engine. Caught here instead.
    expect_error(buildMvsusieMixturePrior(), "Must be >= 1")
    args <- .fmw_captureMixturePrior(buildMvsusieMixturePrior(R = 3))
    expect_equal(args$R, 3)
    expect_false("include_indices" %in% names(args))
})

test_that("buildMvsusieMixturePrior: conditionNames must agree with R", {
    expect_error(
        buildMvsusieMixturePrior(conditionNames = c("c1", "c2"), R = 3),
        "names 2 conditions but `R` is 3"
    )
})

test_that("buildMvsusieMixturePrior: methodArgs forwarded, list refused", {
    args <- .fmw_captureMixturePrior(buildMvsusieMixturePrior(
        conditionNames = c("c1", "c2"),
        methodArgs = MvsusieMixturePriorOptions(singletons = FALSE)
    ))
    expect_false(args$singletons)
    expect_error(
        buildMvsusieMixturePrior(R = 2, methodArgs = list(singletons = FALSE)),
        "MvsusieMixturePriorOptions"
    )
})

test_that("MvsusieMixturePriorOptions refuses the arguments the builder owns", {
    for (owned in c("mixture_prior", "R", "include_indices", "weights_tol")) {
        ownedArg <- set_names(list(1), owned)
        expect_error(
            exec(MvsusieMixturePriorOptions, !!!ownedArg),
            "supplied by pecotmr"
        )
    }
})

test_that(".fmFoldWeightsMv: NULL mvPrior uses buildMvsusieMixturePrior", {
    # Regression: the fold path used to inline its own
    # create_mixture_prior(R = ncol(Ytr)) -- the last fragment of the legacy
    # hardcoded canonical prior -- so its prior came back unlabelled while
    # the full-data path's did not.
    Xtr <- matrix(rnorm(20), 10, 2, dimnames = list(NULL, c("v1", "v2")))
    Ytr <- matrix(rnorm(20), 10, 2, dimnames = list(NULL, c("c1", "c2")))
    args <- .fmw_captureMixturePrior({
        local_mocked_bindings(
            fitMvsusie = function(...) "FIT",
            mvsusieWeights = function(mvsusieFit) {
                matrix(0, 2, 2, dimnames = list(c("v1", "v2"), NULL))
            },
            .package = "pecotmr"
        )
        pecotmr:::.fmFoldWeightsMv("mvsusie", Xtr, Ytr, 0.95, NULL, NULL)
    })
    expect_equal(args$R, 2L)
    expect_equal(args$include_indices, c("c1", "c2"))
})

test_that(".buildMvsusieReweightedPrior falls back to canonical with no fit", {
    bp <- function(...) pecotmr:::.buildMvsusieReweightedPrior(...)
    # No fit at all -> canonical prior, residualVariance NULL.
    p1 <- bp(NULL, c("c1", "c2"))
    expect_false(is.null(p1$priorVariance))
    expect_null(p1$residualVariance)
    # Fit with no data-driven matrices -> canonical prior, but V carried
    # through.
    p2 <- bp(list(dataDrivenPriorMatrices = NULL, V = diag(2)), c("c1", "c2"))
    expect_equal(p2$residualVariance, diag(2))
})

test_that(".buildMvsusieReweightedPrior reweights by rescaleCovW0(w0)", {
    ddpm <- list(
        U = list(compA = diag(2), compB = diag(2) * 2),
        w = c(compA = 0.5, compB = 0.5)
    )
    fit <- list(
        dataDrivenPriorMatrices = ddpm,
        w0 = c(compA_grid1 = 0.3, compB_grid1 = 0.7),
        V = diag(2) * 3
    )
    captured <- NULL
    # rescaleCovW0 collapses expanded w0 onto the original matrix names; mock it
    # so the test asserts the wiring, not rescaleCovW0's internals.
    local_mocked_bindings(
        rescaleCovW0 = function(w0) c(compA = 0.4, compB = 0.6),
        .package = "pecotmr"
    )
    local_mocked_bindings(
        create_mixture_prior = function(...) {
            captured <<- list(...)
            "PRIOR"
        },
        .package = "mvsusieR"
    )
    res <- pecotmr:::.buildMvsusieReweightedPrior(
        fit,
        c("c1", "c2"),
        weightsTol = 1e-8
    )
    expect_identical(res$priorVariance, "PRIOR")
    expect_equal(res$residualVariance, diag(2) * 3)
    expect_equal(captured$mixture_prior$weights, c(compA = 0.4, compB = 0.6))
    expect_equal(names(captured$mixture_prior$matrices), c("compA", "compB"))
    expect_equal(captured$include_indices, c("c1", "c2"))
    expect_equal(captured$weights_tol, 1e-8)
})

test_that(".buildMvsusieReweightedPrior: overrideU swaps U, keeps w0 and V", {
    fit <- list(
        dataDrivenPriorMatrices = list(U = list(K = diag(2)), w = c(K = 1)),
        w0 = c(K_grid1 = 1),
        V = diag(2) * 7
    )
    override <- list(U = list(K = diag(2) * 5))
    captured <- NULL
    local_mocked_bindings(
        rescaleCovW0 = function(w0) c(K = 1),
        .package = "pecotmr"
    )
    local_mocked_bindings(
        create_mixture_prior = function(...) {
            captured <<- list(...)
            "PRIOR"
        },
        .package = "mvsusieR"
    )
    res <- pecotmr:::.buildMvsusieReweightedPrior(
        fit,
        c("c1", "c2"),
        overrideU = override
    )
    # the override U
    expect_equal(captured$mixture_prior$matrices$K, diag(2) * 5)
    expect_equal(res$residualVariance, diag(2) * 7) # the fit's own V
})

test_that(".fmSerScreen takes absZ, bf, logBf metrics and the pip scalar", {
    skip_if_not_installed("susieR")
    set.seed(11)
    n <- 200L
    p <- 6L
    X <- matrix(stats::rnorm(n * p), n, p)
    yStrong <- X[, 2] * 0.6 + stats::rnorm(n) # column 2 strongly associated
    yNull <- stats::rnorm(n) # no association

    # absZ: max marginal |z| (no susie fit).
    expect_true(pecotmr:::.fmSerScreen(
        X,
        yStrong,
        list(metric = "absZ", cutoff = 3)
    ))
    expect_false(pecotmr:::.fmSerScreen(
        X,
        yNull,
        list(metric = "absZ", cutoff = 3)
    ))
    # bf / logBf from the L = 1 susie lbf_variable.
    expect_true(pecotmr:::.fmSerScreen(
        X,
        yStrong,
        list(metric = "logBf", cutoff = 2)
    ))
    expect_false(pecotmr:::.fmSerScreen(
        X,
        yNull,
        list(metric = "logBf", cutoff = 5)
    ))
    expect_true(pecotmr:::.fmSerScreen(
        X,
        yStrong,
        list(metric = "bf", cutoff = 10)
    ))
    # Legacy scalar spec still screens on PIP; 0 disables (always keep).
    expect_true(pecotmr:::.fmSerScreen(X, yStrong, 0.5))
    expect_true(pecotmr:::.fmSerScreen(X, yNull, 0))
    # Too few samples -> advisory fallback (keep by default).
    expect_true(pecotmr:::.fmSerScreen(
        X[1, , drop = FALSE],
        yStrong[1],
        list(metric = "absZ", cutoff = 3)
    ))
})

test_that(".fmFitSusieSer calls susieR::susie_ser with z + n and no R / L", {
    captured <- new.env(parent = emptyenv())
    local_mocked_bindings(
        susie_ser = function(z, n, coverage = 0.95, ...) {
            captured$args <- list(
                z = z,
                n = n,
                coverage = coverage,
                dots = list(...)
            )
            list(pip = rep(0.1, length(z)))
        },
        .package = "susieR"
    )
    fit <- pecotmr:::.fmFitSusieSer(z = rnorm(5), n = 1000)
    expect_equal(captured$args$n, 1000)
    expect_length(captured$args$z, 5)
    expect_null(captured$args$dots$R)
    expect_null(captured$args$dots$L)
    expect_true("susieRss" %in% class(fit))
})

test_that(".fmFitSusieIndiv susieInf: pip convergence, no refine, no init", {
    captured <- new.env(parent = emptyenv())
    X <- matrix(rnorm(20), 10, 2)
    y <- rnorm(10)
    local_mocked_bindings(
        susie = .fmp_capturingSusie(captured),
        .package = "susieR"
    )
    pecotmr:::.fmFitSusieIndiv(X, y, "susieInf")
    expect_equal(captured$lastArgs$convergence_method, "pip")
    expect_false(captured$lastArgs$refine)
    expect_null(captured$lastArgs$model_init)
    expect_equal(captured$lastArgs$unmappable_effects, "inf")
})

test_that(".fmFitSusieIndiv: a chained token starts from the susieInf fit", {
    captured <- new.env(parent = emptyenv())
    X <- matrix(rnorm(20), 10, 2)
    y <- rnorm(10)
    # Build a stub susieInf fit with a V slot so prepareSusieFromInfArgs can
    # read L.
    infFit <- list(V = c(0.1, 0.2))
    local_mocked_bindings(
        susie = .fmp_capturingSusie(captured),
        .package = "susieR"
    )
    # prepareSusieFromInfArgs writes the susieInf fit into model_init and sets
    # each token's unmappable_effects.
    unmappable <- c(susie = "none", susieAsh = "ash")
    for (token in names(unmappable)) {
        pecotmr:::.fmFitSusieIndiv(X, y, token, chainFromInf = infFit)
        expect_identical(captured$lastArgs$model_init, infFit, info = token)
        expect_equal(
            captured$lastArgs$unmappable_effects,
            unmappable[[token]],
            info = token
        )
    }
})

test_that(".fmFitSusieIndiv unchained susieAsh: pip convergence", {
    captured <- new.env(parent = emptyenv())
    X <- matrix(rnorm(20), 10, 2)
    y <- rnorm(10)
    local_mocked_bindings(
        susie = .fmp_capturingSusie(captured),
        .package = "susieR"
    )
    pecotmr:::.fmFitSusieIndiv(X, y, "susieAsh")
    expect_equal(captured$lastArgs$convergence_method, "pip")
    expect_equal(captured$lastArgs$unmappable_effects, "ash")
})

test_that(".fmFitSusieIndiv: rejects non-SuSiE-family token", {
    expect_error(
        pecotmr:::.fmFitSusieIndiv(matrix(0, 2, 2), c(0, 0), "mvsusie"),
        "not a SuSiE-family method"
    )
    expect_error(
        pecotmr:::.fmFitSusieIndiv(matrix(0, 2, 2), c(0, 0), "ghost"),
        "not a SuSiE-family method"
    )
})

test_that(".fmFitSusieRss susieInf: pip convergence, no refine, no init", {
    captured <- new.env(parent = emptyenv())
    z <- rnorm(3)
    R <- diag(3)
    n <- 1000
    local_mocked_bindings(
        susie_rss = .fmp_capturingSusieRss(captured),
        .package = "susieR"
    )
    pecotmr:::.fmFitSusieRss(z, R, n, "susieInf")
    expect_equal(captured$lastArgs$convergence_method, "pip")
    expect_false(captured$lastArgs$refine)
    expect_null(captured$lastArgs$model_init)
    expect_equal(captured$lastArgs$unmappable_effects, "inf")
})

test_that(".fmFitSusieRss: a chained token starts from the susieInf fit", {
    captured <- new.env(parent = emptyenv())
    z <- rnorm(3)
    R <- diag(3)
    n <- 1000
    infFit <- list(V = c(0.1, 0.2))
    local_mocked_bindings(
        susie_rss = .fmp_capturingSusieRss(captured),
        .package = "susieR"
    )
    unmappable <- c(susie = "none", susieAsh = "ash")
    for (token in names(unmappable)) {
        pecotmr:::.fmFitSusieRss(z, R, n, token, chainFromInf = infFit)
        expect_identical(captured$lastArgs$model_init, infFit, info = token)
        expect_equal(
            captured$lastArgs$unmappable_effects,
            unmappable[[token]],
            info = token
        )
    }
})

test_that(".fmFitSusieRss unchained susieAsh: pip convergence", {
    captured <- new.env(parent = emptyenv())
    z <- rnorm(3)
    R <- diag(3)
    n <- 1000
    local_mocked_bindings(
        susie_rss = .fmp_capturingSusieRss(captured),
        .package = "susieR"
    )
    pecotmr:::.fmFitSusieRss(z, R, n, "susieAsh")
    expect_equal(captured$lastArgs$convergence_method, "pip")
    expect_equal(captured$lastArgs$unmappable_effects, "ash")
})

test_that(".fmFitSusieRss: rejects non-SuSiE-family token", {
    expect_error(
        pecotmr:::.fmFitSusieRss(c(0, 0), diag(2), 1000, "mvsusie"),
        "not a SuSiE-family method"
    )
})

test_that(".buildMvsusieReweightedPrior: empty reweighted w0 -> canonical(V)", {
    local_mocked_bindings(
        rescaleCovW0 = function(w0) c(zzz = 1),
        .package = "pecotmr"
    )
    local_mocked_bindings(
        create_mixture_prior = function(...) "PV",
        .package = "mvsusieR"
    )
    fp <- list(
        dataDrivenPriorMatrices = list(U = list(compA = diag(2))),
        w0 = c(compA_grid1 = 1),
        V = diag(2)
    )
    res <- pecotmr:::.buildMvsusieReweightedPrior(fp, c("c1", "c2"))
    expect_equal(res$residualVariance, diag(2)) # w0 names disjoint from U
})

test_that(".fmFitXBlock fits and cross-validates the susieInf chain (mocked)", {
    local_mocked_bindings(
        .fmFitSusieIndiv = function(...) list(),
        .fmPostprocessOne = function(fit, method, dataX, dataY, ...) {
            FineMappingRow(
                colnames(dataX),
                list(),
                data.frame(variant_id = colnames(dataX), pip = 0.5)
            )
        },
        .fmFoldWeights = function(token, Xtr, Ytr, ...) {
            matrix(0.01, ncol(Xtr), 1L, dimnames = list(colnames(Xtr), NULL))
        },
        .package = "pecotmr"
    )
    set.seed(1)
    X <- matrix(
        rbinom(60, 2, 0.4),
        20,
        3,
        dimnames = list(
            paste0("s", 1:20),
            c("chr1:100:A:G", "chr1:200:A:G", "chr1:300:A:G")
        )
    )
    y <- rnorm(20)
    out <- pecotmr:::.fmFitXBlock(
        X,
        y,
        toRun = "susieInf",
        initializeWithSusieInf = FALSE,
        methodArgs = list(susieInf = list()),
        verbose = 1,
        ctx = "brain",
        tid = "ENSG_A",
        cvFolds = 3L,
        credibleSetParam = CredibleSetParam(
            coverage = 0.95,
            secondaryCoverage = 0.7,
            signalCutoff = 0.1,
            minAbsCorr = 0.5
        )
    )
    expect_named(out, "susieInf")
    expect_s4_class(out$susieInf, "FineMappingRow")
})

test_that("each fine-mapping constructor checks ONE engine entry point", {
    skip_if_not_installed("susieR")
    # susie runs susieR::susie on individual data and susieR::susie_rss on
    # summary statistics. One constructor each, so a name valid only for the
    # other path is rejected where it would have been dropped in silence.
    # The probe has to be path-specific AND not pecotmr-owned: `L` and `z`
    # are both refused now (they are seeded / supplied by the pipeline), so
    # `intercept` (susie only) and `bhat` (susie_rss only) stand in.
    expect_s4_class(SusieOptions(intercept = FALSE), "MethodOptions")
    expect_false(SusieOptions(intercept = FALSE)$intercept)
    expect_error(SusieOptions(LL = 5), "unknown argument\\(s\\) LL")
    expect_output(show(SusieOptions()), "susieR::susie")
    expect_output(show(SusieRssOptions()), "susieR::susie_rss")
    # `bhat` belongs to susie_rss alone.
    expect_error(SusieOptions(bhat = 1), "unknown argument\\(s\\) bhat")
    expect_s4_class(SusieRssOptions(bhat = 1), "MethodOptions")
})

test_that("splitting the paths makes the individual mvsusie engine checkable", {
    skip_if_not_installed("mvsusieR")
    # mvsusieR::mvsusie enumerates its arguments; mvsusieR::mvsusie_rss still
    # takes `...`, so only the RSS side goes unchecked. Checking the union of
    # the two -- as one MvsusieOptions() used to -- left BOTH unchecked.
    expect_error(
        MvsusieOptions(nosuchopt = 1),
        "unknown argument\\(s\\) nosuchopt"
    )
    expect_failure(expect_output(show(MvsusieOptions()), "NOT checked"))
    expect_output(show(MvsusieRssOptions()), "NOT checked")
    expect_true(is_in("anything", names(MvsusieRssOptions(anything = 1))))
})

test_that("krigingOutlierQc flags an allele switch and spares the rest", {
    skip_if_not(
        "kriging_rss" %in% getNamespaceExports("susieR"),
        "installed susieR has no kriging_rss"
    )
    s <- .kr_switchScenario()
    kr <- krigingOutlierQc(s$z, s$R, n = 1000, variantIds = s$ids)
    expect_true(kr$flip[s$flipped])
    expect_equal(sum(kr$flip), 1L)
    expect_equal(nrow(kr$diagnostics), length(s$z))
    expect_true(all(
        c("z", "condmean", "z_std_diff", "logLR", "flipped") %in%
            colnames(kr$diagnostics)
    ))
    expect_identical(kr$diagnostics$flipped, kr$flip)
})

test_that("krigingOutlierQc flip == susieR's logLR>2 & |z|>2 selection", {
    skip_if_not(
        "kriging_rss" %in% getNamespaceExports("susieR"),
        "installed susieR has no kriging_rss"
    )
    set.seed(7)
    m <- 10
    R <- cov2cor(crossprod(matrix(rnorm(m * m), m)))
    ids <- paste0("1:", seq_len(m) * 100, ":A:G")
    rownames(R) <- colnames(R) <- ids
    z <- as.numeric(R %*% rnorm(m))
    z[4] <- 9
    kr <- krigingOutlierQc(z, R, n = 5000, variantIds = ids)
    ref <- susieR::kriging_rss(z = z, R = R, n = 5000)$conditional_dist
    # susieR's own allele-switch rule (susie_rss_utils.R): logLR > 2 & |z| > 2.
    expected <- as.numeric(ref$logLR) > 2 & abs(z) > 2
    expect_identical(kr$flip, expected)
    expect_equal(kr$diagnostics$logLR, as.numeric(ref$logLR), tolerance = 1e-8)
    expect_equal(
        kr$diagnostics$z_std_diff,
        as.numeric(ref$z_std_diff),
        tolerance = 1e-8
    )
    expect_equal(
        kr$diagnostics$condmean,
        as.numeric(ref$condmean),
        tolerance = 1e-8
    )
})

test_that("krigingOutlierQc thresholds are configurable", {
    skip_if_not(
        "kriging_rss" %in% getNamespaceExports("susieR"),
        "installed susieR has no kriging_rss"
    )
    s <- .kr_switchScenario()
    # The switch fires at the default logLRThreshold = 2 ...
    expect_true(krigingOutlierQc(s$z, s$R, n = 1000, variantIds = s$ids)$flip[
        s$flipped
    ])
    # ... and an impossibly high logLR threshold suppresses every flip.
    expect_false(any(
        krigingOutlierQc(
            s$z,
            s$R,
            n = 1000,
            variantIds = s$ids,
            logLRThreshold = 1e6
        )$flip
    ))
    # A |z| threshold above the switched z also suppresses it.
    expect_false(any(
        krigingOutlierQc(
            s$z,
            s$R,
            n = 1000,
            variantIds = s$ids,
            zThreshold = 1e6
        )$flip
    ))
})

test_that("krigingOutlierQc requires a positive sample size n", {
    expect_error(krigingOutlierQc(c(1, 2, 3), diag(3)), "positive sample size")
})

test_that("krigingOutlierQc requires a square LD matrix aligned to zScore", {
    expect_error(
        krigingOutlierQc(c(1, 2, 3), diag(2), n = 100),
        "R \\(LD matrix\\).*Must have exactly 3 rows"
    )
})

test_that("krigingOutlierQc defaults variantIds to rownames(R)", {
    skip_if_not(
        "kriging_rss" %in% getNamespaceExports("susieR"),
        "installed susieR has no kriging_rss"
    )
    m <- 6
    R <- matrix(0.6, m, m)
    diag(R) <- 1
    ids <- paste0("1:", seq_len(m) * 100, ":A:G")
    rownames(R) <- colnames(R) <- ids
    z <- rep(2, m)
    kr <- krigingOutlierQc(z, R, n = 1000) # no variantIds passed
    expect_equal(kr$diagnostics$variant_id, ids)
})

test_that("KrigingOptions refuses the inputs pecotmr supplies", {
    expect_error(KrigingOptions(z = 1), "the caller's `zScore`")
    expect_error(KrigingOptions(R = diag(2)), "the caller's `R`")
    expect_error(KrigingOptions(n = 100), "the caller's `n`")
    expect_error(KrigingOptions(nosuch = 1), "unknown argument")
    expect_setequal(names(KrigingOptions(r_tol = 1e-06)), "r_tol")
})

test_that("krigingOutlierQc forwards methodArgs to susieR::kriging_rss", {
    skip_if_not_installed("susieR")
    seen <- NULL
    real <- susieR::kriging_rss
    set.seed(1)
    X <- matrix(rnorm(200), 40, 5)
    R <- cor(X)
    with_mocked_bindings(
        krigingOutlierQc(
            zScore = rnorm(5),
            R = R,
            n = 40,
            methodArgs = KrigingOptions(r_tol = 1e-04)
        ),
        kriging_rss = function(...) {
            seen <<- list(...)
            real(...)
        },
        .package = "susieR"
    )
    expect_equal(seen$r_tol, 1e-04)
    expect_equal(seen$n, 40)
    expect_error(
        krigingOutlierQc(rnorm(5), R, 40, methodArgs = list(r_tol = 1)),
        "KrigingOptions"
    )
})

# ---------------------------------------------------------------------------
# buildTopLoci: the PIP filter and the z-only source
# ---------------------------------------------------------------------------

test_that("signalCutoff drops rows at or below the cutoff", {
    vids <- c("chr1:100:A:G", "chr1:200:C:T", "chr1:300:G:T")
    noCs <- list("0.95" = list(), "0.7" = list(), "0.5" = list())
    inp <- .fakeFitAndCs(vids, noCs, pip = c(0.02, 0.4, 0.95))
    # 0 (and NULL) keeps everything: the cutoff is a publication filter, not
    # part of the fit.
    expect_equal(nrow(.runBuildTopLoci(inp, signalCutoff = 0)), 3L)
    # Strictly greater than the cutoff survives, so 0.4 goes at 0.5 and
    # stays at 0.3.
    expect_equal(
        .runBuildTopLoci(inp, signalCutoff = 0.3)$variant_id,
        vids[2:3]
    )
    expect_equal(
        .runBuildTopLoci(inp, signalCutoff = 0.5)$variant_id,
        vids[[3L]]
    )
})

test_that("a z-only source still reports an effect size", {
    vids <- c("chr1:100:A:G", "chr1:200:C:T")
    noCs <- list("0.95" = list(), "0.7" = list(), "0.5" = list())
    inp <- .fakeFitAndCs(vids, noCs, pip = c(0.9, 0.8))
    af <- c(0.2, 0.35)
    n <- 1000
    z <- c(3.5, -2.1)
    out <- buildTopLoci(
        fit = inp$fit,
        csTables = inp$cs_tables,
        variantNames = inp$variantNames,
        # A GWAS that published only z, which is routine: with af and N the
        # model inverts to an effect size, and leaving the columns NA would
        # lose the study for every effect-size consumer downstream.
        sumstats = list(z = z),
        af = af,
        n = n,
        method = "susie",
        dataY = inp$data_y
    )
    se <- 1 / sqrt(2 * af * (1 - af) * (n + z^2))
    expect_equal(out$marginal_se, se)
    expect_equal(out$marginal_beta, z * se)
    # The z was the source's own, which is what the published EZ field means.
    expect_true(all(out$marginal_z_supplied))
})

test_that("a z-only source with no af or N leaves the effect unfilled", {
    vids <- c("chr1:100:A:G", "chr1:200:C:T")
    noCs <- list("0.95" = list(), "0.7" = list(), "0.5" = list())
    inp <- .fakeFitAndCs(vids, noCs, pip = c(0.9, 0.8))
    out <- buildTopLoci(
        fit = inp$fit,
        csTables = inp$cs_tables,
        variantNames = inp$variantNames,
        sumstats = list(z = c(3.5, -2.1)),
        method = "susie",
        dataY = inp$data_y
    )
    # Without the frequency and sample size the model cannot be inverted, so
    # the columns stay empty rather than being filled with a guess.
    expect_true(all(is.na(out$marginal_beta)))
    expect_true(all(is.na(out$marginal_se)))
    expect_equal(out$marginal_z, c(3.5, -2.1))
})

test_that("the RSS weight extractors refuse to fine-map themselves", {
    # These read weights off an existing fit; without one there is nothing to
    # extract, and the message says where the fit comes from.
    expect_error(
        susieRssWeights(stat = list(z = 1)),
        "susieRssWeights: no 'susie' fit supplied"
    )
    expect_error(
        susieInfRssWeights(stat = list(z = 1)),
        "susieInfRssWeights: no 'susieInf' fit supplied"
    )
    expect_error(
        susieAshRssWeights(stat = list(z = 1)),
        "susieAshRssWeights: no 'susieAsh' fit supplied"
    )
})

# ---------------------------------------------------------------------------
# Degenerate inputs the fine-mapping helpers have to absorb
# ---------------------------------------------------------------------------

test_that("an out-of-range credible-set position yields no within-CS PIP", {
    # The primary CS position points at effect 5 of a one-effect fit, so
    # there is no row of alpha to read the within-CS share from.
    expect_equal(
        .ffcWithinPip(
            alpha = matrix(0.5, nrow = 1L, ncol = 3L),
            primaryCsPos = c(1L, 1L, 1L),
            effectOf = 5L,
            nV = 3L,
            hasAlpha = TRUE
        ),
        rep(NA_real_, 3L)
    )
})

test_that("a credible set with no members assigns no variant", {
    # The coverage matches and the set list is non-empty, but the set itself
    # holds no variant, so every variant stays unassigned (0).
    expect_equal(
        .fmCsIdxAtCoverage(
            targetCov = 0.95,
            coverageValues = 0.95,
            csTables = list(list(sets = list(cs = list(L1 = integer(0))))),
            nV = 3L
        ),
        integer(3L)
    )
})

test_that("mu and mu2 of different shapes yield no conditional lfsr", {
    # mu2 is the second moment of mu, so a shape disagreement means the two
    # describe different fits -- no lfsr rather than a recycled one.
    expect_null(.btlUnivariateClfsr(list(
        mu = matrix(0, 2L, 3L),
        mu2 = matrix(1, 2L, 4L)
    )))
})

test_that("merging two already-merged blocks changes nothing", {
    parent <- list(a = "a", b = "b")
    once <- .ufUnion("a", "b", parent)
    expect_equal(once[["b"]], "a")
    # Both now have the same root, so the second merge is a no-op rather than
    # re-pointing a root at itself.
    expect_identical(.ufUnion("a", "b", once), once)
    expect_identical(.ufUnion("b", "a", once), once)
})

test_that("a purity calculation that fails leaves the sets untouched", {
    skip_if_not_installed("fsusieR")
    sets <- list(cs = list(L1 = 1:2))
    # cal_purity needs the genotype matrix the sets index into; given
    # something else it errors, and purity is simply absent rather than the
    # credible sets being lost with it.
    expect_identical(.fsusieSetsWithPurity(sets, "not-a-matrix"), sets)
})

test_that("a frequency vector that does not match the variants is not used", {
    # af has one value for two variants. Recycling it would attach one
    # variant's frequency to the other and derive an effect size from it, so
    # the fill-in declines instead and the columns stay empty.
    out <- .btlFillFromZ(
        beta = rep(NA_real_, 2L),
        se = rep(NA_real_, 2L),
        z = c(1.5, -2.5),
        af = 0.2,
        n = 1000,
        nV = 2L
    )
    expect_true(all(is.na(out$beta)))
    expect_true(all(is.na(out$se)))
    # A single N for every variant IS allowed -- one sample size can describe
    # the whole study, where one frequency cannot.
    ok <- .btlFillFromZ(
        beta = rep(NA_real_, 2L),
        se = rep(NA_real_, 2L),
        z = c(1.5, -2.5),
        af = c(0.2, 0.3),
        n = 1000,
        nV = 2L
    )
    expect_false(anyNA(ok$beta))
})

test_that("an unnormalisable id set is returned as given", {
    # `normalizeVariantId()` leaves an id it cannot parse alone rather than
    # emitting "chrNA:..." garbage, so a fit named by rsID keeps its names
    # and only the parseable ones are rewritten.
    out <- extractVariantNames(list(
        pip = set_names(
            c(0.1, 0.2, 0.3),
            c(
                "rs12345",
                "chr1_200_C_T",
                "not an id"
            )
        )
    ))
    expect_equal(out, c("rs12345", "chr1:200:C:T", "not an id"))
})

test_that("a screen whose marginal z cannot be computed falls back", {
    # univariate_regression refuses a non-finite X, and the screen is
    # advisory: a block it cannot score is kept (the fineMapping default)
    # rather than silently discarded.
    X <- matrix(c(Inf, stats::rnorm(49L)), nrow = 10L, ncol = 5L)
    y <- stats::rnorm(10L)
    scr <- list(metric = "absZ", cutoff = 2)
    expect_true(.fmSerScreen(X, y, scr, fallback = TRUE))
    # colocboost passes FALSE: it drops an outcome it cannot screen.
    expect_false(.fmSerScreen(X, y, scr, fallback = FALSE))
})

test_that("a screen whose fit has no finite log Bayes factor falls back", {
    # A stand-in fit: susieR stops on the inputs that might give one (a
    # constant y, a non-finite X), and a fit that stops falls back too.
    local_mocked_bindings(
        susie = function(...) {
            list(pip = rep(0.2, 5L), lbf_variable = matrix(NA_real_, 1L, 5L))
        },
        .package = "susieR"
    )
    X <- matrix(as.double(1:50), nrow = 10L, ncol = 5L)
    y <- as.double(1:10)
    scr <- list(metric = "logBf", cutoff = 2)
    expect_true(.fmSerScreen(X, y, scr, fallback = TRUE))
    expect_false(.fmSerScreen(X, y, scr, fallback = FALSE))
})

test_that("computeCsCorrelation refuses an ldSource on several references", {
    # Nothing in the fit says which of the rows' references it was computed
    # against, so a source with several is refused rather than guessed at.
    data(qtlSumStatsMulticontextExample)
    mc <- qtlSumStatsMulticontextExample
    panel <- ldReference(mc)[[1L]]
    ids <- c("chr1:100:A:G", "chr1:200:C:T")
    refs <- rep(list(panel), nrow(mc))
    refs[[2L]] <- LdMatrix(`dimnames<-`(diag(2), list(ids, ids)))
    two <- pecotmr:::.withRowLdRefs(mc, refs)
    vids <- rownames(panel)
    fe <- .ccMakeEntry(vids, list(L1 = c(1L, 2L, 3L), L2 = c(4L, 5L)))
    expect_error(
        computeCsCorrelation(fe, two),
        "rows use 2 different LD references"
    )
})

test_that("computeCsCorrelation refuses an LD-free summary-statistics source", {
    data(qtlSumStatsMulticontextExample)
    mc <- qtlSumStatsMulticontextExample
    vids <- rownames(ldReference(mc)[[1L]])
    fe <- .ccMakeEntry(vids, list(L1 = c(1L, 2L, 3L), L2 = c(4L, 5L)))
    expect_error(
        computeCsCorrelation(fe, pecotmr:::.withRowLdRefs(mc, NULL)),
        "carries no LD reference"
    )
})

test_that(".fmUnmappableShape collapses the mash prior by its weights", {
    U <- list(
        a = matrix(c(1, 0.5, 0.5, 1), 2, dimnames = rep(list(c("x", "y")), 2)),
        b = matrix(c(2, 0, 0, 1), 2, dimnames = rep(list(c("x", "y")), 2))
    )
    mvPrior <- list(
        dataDrivenPriorMatrices = list(U = U, w = c(a = 0.75, b = 0.25))
    )
    U0 <- .fmUnmappableShape("mvsusieInf", mvPrior, c("x", "y"), list())
    expect_equal(U0, 0.75 * U$a + 0.25 * U$b)
    # Without weights, equal ones; a given one wins
    noW <- list(dataDrivenPriorMatrices = list(U = U))
    expect_equal(
        .fmUnmappableShape("mvsusieInf", noW, c("x", "y"), list()),
        0.5 * U$a + 0.5 * U$b
    )
    expect_null(.fmUnmappableShape(
        "mvsusieInf",
        mvPrior,
        c("x", "y"),
        list(unmappable_variance = diag(2))
    ))
    # mvsusieAsh takes it as the shape whose scale is pooled
    # (unmappable_scale "single" or "shrink"), not otherwise; nor does
    # plain mvsusie
    expect_null(.fmUnmappableShape("mvsusieAsh", mvPrior, c("x", "y"), list()))
    for (scale in c("single", "shrink")) {
        expect_equal(
            .fmUnmappableShape(
                "mvsusieAsh",
                mvPrior,
                c("x", "y"),
                list(unmappable_scale = scale)
            ),
            U0
        )
    }
    expect_null(.fmUnmappableShape(
        "mvsusie",
        mvPrior,
        c("x", "y"),
        list(unmappable_scale = "single")
    ))
    # Matrices without a weight (canonical ones added after the fit) get 0
    expect_equal(.mashCollapseWeights(list(U = U, w = c(a = 1))), c(1, 0))
})

test_that(".fmAshThetaPrior follows the canonical setting and residual scale", {
    U <- list(
        a = matrix(c(1, 0.5, 0.5, 1), 2, dimnames = rep(list(c("x", "y")), 2))
    )
    sumstats <- list(
        Bhat = matrix(c(0.2, 0.1, -0.3, 0.05), 2),
        Shat = matrix(0.05, 2, 2)
    )
    prior <- function(canonical, args = list(), sd = c(1, 1)) {
        .fmAshThetaPrior(
            "mvsusieAsh",
            list(
                dataDrivenPriorMatrices = list(U = U),
                canonicalPriorMatrices = canonical
            ),
            c("x", "y"),
            sumstats,
            args,
            sd
        )
    }
    expect_gt(length(prior(TRUE)), length(prior(FALSE)))
    # In units of the residual standard deviations: the grid of the scaled
    # statistics
    S0 <- prior(FALSE, sd = c(2, 2))
    expect_equal(
        S0,
        buildMrmashPriorMatrices(
            Bhat = sumstats$Bhat / 2,
            Shat = sumstats$Shat / 2,
            dataDrivenPriorMatrices = list(U = U),
            canonicalPriorMatrices = FALSE
        )$S0
    )
    expect_equal(
        prior(FALSE, list(relative_unmappable_prior = FALSE), c(2, 2)),
        prior(FALSE)
    )
})
