# Tests for R/jointEngine.R — the unified joint-analysis engine. A joint fit
# over N conditions is SLICED into N per-context rows (real study/context/trait)
# that carry the ";"-joined co-fit members in
# jointStudies/jointContexts/jointTraits as provenance — exactly like running
# the univariate method per context, except the per-context rows share PIP/CS
# (fm) / the joint fit (twas). The fits are mocked so these assert the engine
# wiring (per-context expansion), not the fit.

.je_mkGroup <- function(tid, n = 10L) {
    X <- matrix(
        rnorm(n * 2),
        n,
        2,
        dimnames = list(
            paste0("s", seq_len(n)),
            c("chr1:100:A:G", "chr1:200:A:G")
        )
    )
    Y <- matrix(
        rnorm(n * 2),
        n,
        2,
        dimnames = list(paste0("s", seq_len(n)), c("c1", "c2"))
    )
    new(
        "IndividualJointGroup",
        conditions = data.frame(
            study = "S",
            context = c("c1", "c2"),
            trait = tid,
            stringsAsFactors = FALSE
        ),
        X = X,
        Y = Y
    )
}

.je_synthCell <- function(groups) {
    new(
        "JointDispatchCell",
        pattern = "context",
        dataForm = "individual",
        enumerate = function(data, scope, args) groups,
        minGroup = 2L
    )
}

# Mock postprocess: called once per condition (the fitter passes conditionIdx);
# returns one FineMappingRow, so the fitter yields one entry per condition.
.je_mockPostprocess <- function(
    fit,
    method,
    dataX,
    dataY,
    coverage,
    secondaryCoverage,
    signalCutoff,
    minAbsCorr,
    csInput = NULL,
    af = NULL,
    region = NULL,
    conditionIdx = NULL,
    ...
) {
    vids <- colnames(dataX)
    FineMappingRow(
        variantIds = vids,
        susieFit = list(method = method, cond = conditionIdx),
        topLoci = data.frame(
            variant_id = vids,
            pip = seq(0.9, by = -0.1, length.out = length(vids)),
            stringsAsFactors = FALSE
        )
    )
}

test_that(".runJointCell: cross-context FM expands to per-context rows", {
    set.seed(1)
    cell <- .je_synthCell(list(.je_mkGroup("G1"), .je_mkGroup("G2")))
    pipe <- new(
        "FmJointPipeline",
        config = list(
            coverage = 0.95,
            crossValidationParam = list(
                folds = 0,
                threads = 1,
                maxVariants = -1
            )
        )
    )
    local_mocked_bindings(
        create_mixture_prior = function(...) "PRIOR",
        .package = "mvsusieR"
    )
    local_mocked_bindings(
        fitMvsusie = function(...) list(),
        .fmPostprocessOne = .je_mockPostprocess,
        .package = "pecotmr"
    )

    res <- pecotmr:::.runJointCell(
        cell,
        pipe,
        data = NULL,
        scope = NULL,
        tokens = "mvsusie"
    )
    expect_s4_class(res, "QtlFineMappingResult")
    expect_equal(nrow(res), 4L) # 2 genes x 2 ctx
    expect_equal(as.character(res$context), c("c1", "c2", "c1", "c2")) # REAL
    expect_equal(as.character(res$trait), c("G1", "G1", "G2", "G2"))
    expect_equal(as.character(res$method), rep("mvsusie", 4L))
    expect_equal(as.character(res$jointContexts), rep("c1;c2", 4L)) # provenance
})

test_that(".runJointCell (mvsusie): fullFit config threads to postprocess", {
    # The joint engine's fitJointGroup frame does not lexically see the pipeline
    # method's fullFit params, so they must ride the FmJointPipeline config.
    # Assert the three flags reach .fmPostprocessOne verbatim (buildTopLoci's
    # own fullFit column construction is covered in test_fineMappingWrappers.R).
    set.seed(1)
    cell <- .je_synthCell(list(.je_mkGroup("G1")))
    pipe <- new(
        "FmJointPipeline",
        config = list(
            credibleSetParam = CredibleSetParam(
                includeAllCs = TRUE,
                perCsColumns = "full"
            ),
            crossValidationParam = list(
                folds = 0,
                threads = 1,
                maxVariants = -1
            ),
            fitRetention = "slim"
        )
    )
    local_mocked_bindings(
        create_mixture_prior = function(...) "PRIOR",
        .package = "mvsusieR"
    )
    captured <- new.env(parent = emptyenv())
    capturingPostprocess <- function(
        fit,
        method,
        dataX,
        dataY,
        credibleSetParam,
        fitRetention,
        csInput = NULL,
        af = NULL,
        region = NULL,
        conditionIdx = NULL,
        ...
    ) {
        captured$perCsColumns <- credibleSetParam$perCsColumns
        captured$includeAllCs <- credibleSetParam$includeAllCs
        .je_mockPostprocess(
            fit,
            method,
            dataX,
            dataY,
            credibleSetParam$coverage,
            credibleSetParam$secondaryCoverage,
            credibleSetParam$signalCutoff,
            credibleSetParam$minAbsCorr,
            csInput = csInput,
            af = af,
            region = region,
            conditionIdx = conditionIdx
        )
    }
    local_mocked_bindings(
        fitMvsusie = function(...) list(),
        .fmPostprocessOne = capturingPostprocess,
        .package = "pecotmr"
    )
    pecotmr:::.runJointCell(
        cell,
        pipe,
        data = NULL,
        scope = NULL,
        tokens = "mvsusie"
    )
    # "full" widens all four matrices; threaded, not the "none" default.
    expect_equal(captured$perCsColumns, "full")
    expect_true(isTRUE(captured$includeAllCs)) # keep filtered-out CS
})

test_that(".runJointCell: cross-context FM uses the per-fold mr.mash prior", {
    set.seed(2)
    cell <- .je_synthCell(list(.je_mkGroup("G1")))
    pipe <- new(
        "FmJointPipeline",
        config = list(
            coverage = 0.95,
            crossValidationParam = list(
                folds = 2,
                threads = 1,
                maxVariants = -1
            )
        )
    )

    # Prior mr.mash CV payload. Looked up by the FIXED axes (study=S, trait=G1)
    # with context match-any, so a per-context OR a legacy "joint" row both
    # match.
    U <- list(K = diag(2))
    fp <- list(
        dataDrivenPriorMatrices = list(U = U, w = c(K = 1)),
        w0 = c(K_grid1 = 1),
        V = diag(2)
    )
    sp <- data.frame(
        Sample = paste0("s", 1:10),
        Fold = rep(1:2, each = 5),
        stringsAsFactors = FALSE
    )
    cvPayload <- list(
        samplePartition = sp,
        foldFits = list(fold_1 = fp, fold_2 = fp)
    )
    twEntry <- TwasWeightsRow(
        variantIds = c("chr1:100:A:G", "chr1:200:A:G"),
        weights = c(0.1, 0.2),
        methodFits = fp,
        cvResult = cvPayload
    )
    tw <- TwasWeights(
        studyName = "S",
        context = "c1",
        trait = "G1",
        method = "mrmash",
        entry = list(twEntry)
    )

    captured <- NULL
    local_mocked_bindings(
        create_mixture_prior = function(...) "PRIOR",
        .package = "mvsusieR"
    )
    local_mocked_bindings(
        rescaleCovW0 = function(w0) c(K = 1),
        fitMvsusie = function(...) list(),
        .fmPostprocessOne = .je_mockPostprocess,
        .fmWeightsCv = function(
            X,
            Y,
            tokens,
            methodArgs,
            fold,
            samplePartition = NULL,
            coverage = 0.95,
            pos = NULL,
            verbose = 1,
            mvPrior = NULL,
            mvPriorCv = NULL,
            BPPARAM = BiocParallel::SerialParam(),
            seed = NULL,
            nestedData = NULL
        ) {
            captured <<- list(
                mvPriorCv = mvPriorCv,
                samplePartition = samplePartition
            )
            list(
                samplePartition = samplePartition,
                prediction = list(),
                performance = list()
            )
        },
        .fmSliceCv = function(cv, token) cv,
        .package = "pecotmr"
    )

    res <- pecotmr:::.runJointCell(
        cell,
        pipe,
        data = NULL,
        scope = NULL,
        tokens = "mvsusie",
        args = list(mrmashPrior = tw)
    )
    expect_s4_class(res, "QtlFineMappingResult")
    expect_equal(nrow(res), 2L) # per-context rows
    # Per-fold priors built (one per fold) + threaded into CV, sharing the
    # folds.
    expect_false(is.null(captured$mvPriorCv))
    expect_equal(names(captured$mvPriorCv), c("1", "2"))
    expect_identical(captured$samplePartition, sp)
})

# ---- twas column (mr.mash) --------------------------------------------------

.je_fakeMrmashFit <- function() {
    list(
        dataDrivenPriorMatrices = list(U = list(K = diag(2)), w = c(K = 1)),
        w0 = c(K_grid1 = 1),
        V = diag(2)
    )
}

.je_mockLearnTwas <- function(
    X,
    Y,
    weightMethods,
    studyName,
    context,
    trait,
    fitRetention,
    weightStandardized,
    verbose,
    ...
) {
    W <- matrix(
        0.1,
        ncol(X),
        ncol(Y),
        dimnames = list(colnames(X), colnames(Y))
    )
    e <- TwasWeightsRow(
        variantIds = colnames(X),
        weights = W,
        methodFits = .je_fakeMrmashFit()
    )
    TwasWeights(
        studyName = studyName,
        context = context,
        trait = trait,
        method = "mrmash",
        entry = list(e)
    )
}

.je_mockTwasCv <- function(
    X,
    Y,
    fold,
    samplePartitions = NULL,
    weightMethods,
    fitRetention,
    ...,
    verbose
) {
    sp <- data.frame(
        Sample = rownames(X),
        Fold = rep(1:2, length.out = nrow(X)),
        stringsAsFactors = FALSE
    )
    metric6 <- c("corr", "rsq", "adj_rsq", "pval", "RMSE", "MAE")
    list(
        samplePartition = sp,
        prediction = list(
            mrmash_predicted = matrix(
                0,
                nrow(X),
                ncol(Y),
                dimnames = list(rownames(X), colnames(Y))
            )
        ),
        performance = list(
            mrmash_performance = matrix(
                0,
                ncol(Y),
                6,
                dimnames = list(colnames(Y), metric6)
            )
        ),
        foldFits = list(
            fold_1 = list(mrmash_weights = .je_fakeMrmashFit()),
            fold_2 = list(mrmash_weights = .je_fakeMrmashFit())
        )
    )
}

test_that(".runJointCell: cross-context TWAS gives per-context weights", {
    set.seed(3)
    cell <- .je_synthCell(list(.je_mkGroup("G1")))
    pipe <- new(
        "TwasJointPipeline",
        config = list(
            crossValidationParam = list(
                folds = 0,
                threads = 1,
                maxVariants = -1
            )
        )
    )
    local_mocked_bindings(
        learnTwasWeights = .je_mockLearnTwas,
        .package = "pecotmr"
    )

    res <- pecotmr:::.runJointCell(
        cell,
        pipe,
        data = NULL,
        scope = NULL,
        tokens = "mrmash"
    )
    expect_s4_class(res, "TwasWeights")
    expect_equal(nrow(res), 2L)
    expect_equal(as.character(res$context), c("c1", "c2"))
    expect_equal(as.character(res$trait), c("G1", "G1"))
    expect_equal(as.character(res$jointContexts), c("c1;c2", "c1;c2"))
    # Each row carries that context's weight VECTOR (the matrix column).
    w1 <- weights(pecotmr:::.collectionEntry(res, 1L))
    expect_false(is.matrix(w1))
    expect_length(w1, 2L)
    # shared joint fit on each
    expect_false(is.null(methodFits(pecotmr:::.collectionEntry(res, 1L))))
})

test_that(".runJointCell: cross-context TWAS attaches per-condition CV", {
    set.seed(4)
    g <- .je_mkGroup("G1")
    cell <- .je_synthCell(list(g))
    pipe <- new(
        "TwasJointPipeline",
        config = list(
            crossValidationParam = list(
                folds = 2,
                threads = 1,
                maxVariants = -1
            )
        )
    )
    local_mocked_bindings(
        learnTwasWeights = .je_mockLearnTwas,
        twasWeightsCv = .je_mockTwasCv,
        .package = "pecotmr"
    )

    res <- pecotmr:::.runJointCell(
        cell,
        pipe,
        data = NULL,
        scope = NULL,
        tokens = "mrmash",
        args = list(dataDrivenPriorMatricesCv = list(1, 2))
    )
    expect_equal(nrow(res), 2L)
    cv <- cvResult(pecotmr:::.collectionEntry(res, 1L))
    # shared per-fold fits
    expect_equal(names(cv$foldFits), c("fold_1", "fold_2"))
    expect_false(is.null(cv$predictions)) # this context's slice
    expect_false(is.null(cv$samplePartition))
    # per-context vector
    expect_false(is.matrix(weights(pecotmr:::.collectionEntry(res, 1L))))

    # Resuming for nested CV requires inner predictions as well.
    lookup <- function(p) {
        pecotmr:::.jointTokenCacheLookup(p, "mrmash", .jgConditions(g), res)
    }
    expect_length(lookup(pipe), 2L)
    nested <- CrossValidationParam(folds = 3L, nested = TRUE)
    expect_null(lookup(new("TwasJointPipeline", config = list(
        crossValidationParam = nested
    ))))
})

test_that(".runJointCell: cross-context TWAS CV-only rows (no full fit)", {
    set.seed(5)
    cell <- .je_synthCell(list(.je_mkGroup("G1")))
    pipe <- new(
        "TwasJointPipeline",
        config = list(
            crossValidationParam = list(
                folds = 2,
                threads = 1,
                maxVariants = -1,
                fitFullData = FALSE
            )
        )
    )
    local_mocked_bindings(twasWeightsCv = .je_mockTwasCv, .package = "pecotmr")

    res <- pecotmr:::.runJointCell(
        cell,
        pipe,
        data = NULL,
        scope = NULL,
        tokens = "mrmash"
    )
    expect_equal(nrow(res), 2L)
    e <- pecotmr:::.collectionEntry(res, 1L)
    expect_length(.twrPartsVariantIds(e), 0L) # placeholder weights
    expect_null(weights(e))
    expect_equal(names(cvResult(e)$foldFits), c("fold_1", "fold_2"))
})

# ---- sumstats column (RSS; no sample folds) ---------------------------------

.je_mkSsGroup <- function(tid, p = 3L, k = 2L) {
    Z <- matrix(
        rnorm(p * k),
        p,
        k,
        dimnames = list(
            sprintf("chr1:%d:A:G", 100L * seq_len(p)),
            paste0("c", seq_len(k))
        )
    )
    new(
        "SumStatsJointGroup",
        conditions = data.frame(
            study = "S",
            context = paste0("c", seq_len(k)),
            trait = tid,
            stringsAsFactors = FALSE
        ),
        Z = Z,
        # The group carries the LD REFERENCE now; tests that fit mock
        # .ldFromRef to supply the matrix (see .je_mockSsLd).
        ldReference = NULL,
        N = c(100, 120)
    )
}

# Identity LD over whatever variants are asked for -- the shape .je_ssGroup
# used to hard-code into its R slot.
.je_mockSsLd <- function(sketch, vids, ...) {
    diag(length(vids)) |>
        `dimnames<-`(list(vids, vids))
}

.je_ssCell <- function(groups) {
    new(
        "JointDispatchCell",
        pattern = "context",
        dataForm = "sumstats",
        enumerate = function(data, scope, args) groups,
        minGroup = 2L
    )
}

test_that(".runJointCell: cross-context FM sumstats -> per-context rows", {
    # The group carries the LD reference; supply the matrix it derives.
    local_mocked_bindings(
        .ldFromRef = .je_mockSsLd,
        .package = "pecotmr"
    )
    set.seed(6)
    cell <- .je_ssCell(list(.je_mkSsGroup("G1")))
    pipe <- new("FmJointPipeline", config = list(coverage = 0.95))
    captured <- NULL
    local_mocked_bindings(
        create_mixture_prior = function(...) "PRIOR",
        .package = "mvsusieR"
    )
    local_mocked_bindings(
        .fitMvsusieRss = function(Z, R, N, prior_variance, coverage, ...) {
            captured <<- list(N = N)
            list()
        },
        .fmPostprocessOne = .je_mockPostprocess,
        .package = "pecotmr"
    )

    res <- pecotmr:::.runJointCell(
        cell,
        pipe,
        data = NULL,
        scope = NULL,
        tokens = "mvsusie"
    )
    expect_s4_class(res, "QtlFineMappingResult")
    expect_equal(nrow(res), 2L)
    expect_equal(as.character(res$context), c("c1", "c2"))
    expect_equal(as.character(res$jointContexts), c("c1;c2", "c1;c2"))
    # median(c(100, 120)) passed once to mvsusie_rss
    expect_equal(captured$N, 110)
})

# Two studies, each on its own LD reference (of `nSamples` samples, unknown
# by default); study B lacks the last variant.
.je_xsSsGroup <- function(nSamples = c(NA_integer_, NA_integer_)) {
    ids <- sprintf("chr1:%d:A:G", 100L * (1:3))
    ldm <- function(rho, n) {
        LdMatrix(
            `dimnames<-`(rho^abs(outer(1:3, 1:3, "-")), list(ids, ids)),
            nSamples = n
        )
    }
    new(
        "SumStatsJointGroup",
        conditions = data.frame(
            study = c("A", "B"),
            context = "c1",
            trait = "G",
            stringsAsFactors = FALSE
        ),
        Z = matrix(
            c(4, 2, 1, 3, 1, NA),
            3L,
            2L,
            dimnames = list(ids, c("A", "B"))
        ),
        ldReference = list(ldm(0.5, nSamples[[1L]]), ldm(0.2, nSamples[[2L]])),
        N = c(100, 120)
    )
}

test_that(".runJointCell: mvsusie across studies reads each study's own LD", {
    group <- .je_xsSsGroup()
    cell <- new(
        "JointDispatchCell",
        pattern = "study",
        dataForm = "sumstats",
        enumerate = function(data, scope, args) list(group),
        minGroup = 2L
    )
    pipe <- new("FmJointPipeline", config = list(coverage = 0.95))
    captured <- NULL
    entryLd <- list()
    local_mocked_bindings(
        create_mixture_prior = function(...) "PRIOR",
        .package = "mvsusieR"
    )
    local_mocked_bindings(
        .fitMvsusieRss = function(Z, R, N, prior_variance, coverage, ...) {
            captured <<- list(Z = Z, R = R, N = N)
            list()
        },
        .fmPostprocessOne = function(fit, method, dataX, ..., conditionIdx) {
            entryLd[[conditionIdx]] <<- dataX
            .je_mockPostprocess(
                fit,
                method,
                dataX,
                ...,
                conditionIdx = conditionIdx
            )
        },
        .package = "pecotmr"
    )
    res <- pecotmr:::.runJointCell(
        cell,
        pipe,
        data = NULL,
        scope = NULL,
        tokens = "mvsusie"
    )
    expect_equal(nrow(res), 2L)
    # One LD matrix per study, with zero row and column at the variant B
    # lacks; each study its own sample size; B's missing z-score 0.
    expect_length(captured$R, 2L)
    expect_equal(unname(captured$R[[1L]]), 0.5^abs(outer(1:3, 1:3, "-")))
    expect_equal(unname(captured$R[[2L]][3L, ]), rep(0, 3L))
    expect_equal(
        unname(captured$R[[2L]][1:2, 1:2]),
        0.2^abs(outer(1:2, 1:2, "-"))
    )
    expect_equal(captured$N, c(100, 120))
    expect_equal(unname(captured$Z[3L, 2L]), 0)
    # Each study's credible sets are read on its own LD.
    expect_identical(entryLd, captured$R)
})

test_that("mvsusie's weights across studies keep each study's LD reference", {
    group <- .je_xsSsGroup()
    captured <- NULL
    local_mocked_bindings(
        mvsusieRssWeights = function(stat, ldReference, mvsusieRssFit, ...) {
            captured <<- ldReference
            matrix(0, nrow(stat$z), ncol(stat$z))
        },
        .package = "pecotmr"
    )
    args <- list(fittedModels = list(mvsusie = list()))
    pecotmr:::.jointTwasRssWeights(group, list(), args, "mvsusie")
    expect_identical(captured, pecotmr:::.jgLdRef(group))
    # A method fitted on one LD matrix is still refused them.
    expect_error(
        pecotmr:::.jointTwasRssWeights(group, list(), args, "susie"),
        "susie: a joint fit uses one LD matrix"
    )
})

test_that(".runJointCell: cross-context TWAS sumstats -> per-context rows", {
    # The group carries the LD reference; supply the matrix it derives.
    local_mocked_bindings(
        .ldFromRef = .je_mockSsLd,
        .package = "pecotmr"
    )
    set.seed(7)
    cell <- .je_ssCell(list(.je_mkSsGroup("G1")))
    pipe <- new("TwasJointPipeline", config = list())
    local_mocked_bindings(
        mrmashRssWeights = function(stat, ldReference, fitRetention) {
            ids <- stat$variantNames
            W <- matrix(
                0.2,
                length(ids),
                ncol(stat$z),
                dimnames = list(ids, colnames(stat$z))
            )
            attr(W, "fit") <- .je_fakeMrmashFit()
            W
        },
        .package = "pecotmr"
    )

    res <- pecotmr:::.runJointCell(
        cell,
        pipe,
        data = NULL,
        scope = NULL,
        tokens = "mrmash"
    )
    expect_s4_class(res, "TwasWeights")
    expect_equal(nrow(res), 2L)
    expect_equal(as.character(res$context), c("c1", "c2"))
    expect_equal(as.character(res$jointContexts), c("c1;c2", "c1;c2"))
    expect_false(is.matrix(weights(pecotmr:::.collectionEntry(res, 1L))))
    expect_false(is.null(methodFits(pecotmr:::.collectionEntry(res, 1L))))
})

test_that("fitJointGroup(SumStats, Twas): real mr.mash.rss reads stat$n", {
    skip_if_not_installed("mr.mashr")
    # The sibling tests above mock mrmashRssWeights, so the real reader
    # (.mrmashRssStats, which keys on stat$n) was never exercised. The method
    # passed stat$N; `list(N = )$n` is NULL in R (no case-fold), so the fit
    # errored in sqrt(nVec) on genuine summary-statistic input. This drives the
    # unmocked fitter end to end.
    set.seed(1)
    # Small enough that the real mr.mash.rss fit stays quick.
    p <- 10L
    K <- 2L
    nObs <- 100L
    X <- matrix(rnorm(nObs * p), nObs, p)
    colnames(X) <- sprintf("chr1:%d:A:G", 100L * seq_len(p))
    R <- cor(X)
    Z <- matrix(
        rnorm(p * K),
        nrow = p,
        dimnames = list(colnames(X), c("c1", "c2"))
    )
    group <- new(
        "SumStatsJointGroup",
        conditions = data.frame(
            study = "s1",
            context = c("c1", "c2"),
            trait = "t1",
            stringsAsFactors = FALSE
        ),
        Z = Z,
        ldReference = LdMatrix(R),
        N = rep(nObs, K)
    )
    pipe <- new(
        "TwasJointPipeline",
        config = list(
            crossValidationParam = list(
                folds = 0L,
                threads = 1,
                maxVariants = -1
            )
        )
    )
    entries <- suppressWarnings(suppressMessages(
        fitJointGroup(group, pipe, "mrmash", list())
    ))
    expect_length(entries, K)
    w <- weights(entries[[1L]])
    expect_length(w, p)
    expect_true(all(is.finite(w)))
})

test_that(".lookupJointCell: present cells resolve, absent cells error", {
    for (df in c("individual", "sumstats")) {
        for (pattern in c("context", "trait", "study")) {
            expect_s4_class(
                pecotmr:::.lookupJointCell(pattern, df),
                "JointDispatchCell"
            )
        }
    }
    expect_error(
        pecotmr:::.lookupJointCell("topPc", "sumstats"),
        "No joint dispatch cell"
    )
})

# ---- cross-study pattern (study jointed; sumstats-only) ---------------------

test_that(".runJointCell: cross-study TWAS -> per-study rows, jointStudies", {
    # The group carries the LD reference; supply the matrix it derives.
    local_mocked_bindings(
        .ldFromRef = .je_mockSsLd,
        .package = "pecotmr"
    )
    set.seed(10)
    Z <- matrix(
        rnorm(6),
        3,
        2,
        dimnames = list(sprintf("chr1:%d:A:G", 100L * (1:3)), c("S1", "S2"))
    )
    R <- diag(3)
    dimnames(R) <- list(
        sprintf("chr1:%d:A:G", 100L * (1:3)),
        sprintf("chr1:%d:A:G", 100L * (1:3))
    )
    grp <- new(
        "SumStatsJointGroup",
        conditions = data.frame(
            study = c("S1", "S2"),
            context = "brain",
            trait = "G1",
            stringsAsFactors = FALSE
        ),
        Z = Z,
        ldReference = NULL,
        N = c(100, 120)
    )
    cell <- new(
        "JointDispatchCell",
        pattern = "study",
        dataForm = "sumstats",
        enumerate = function(data, scope, args) list(grp),
        minGroup = 2L
    )
    pipe <- new("TwasJointPipeline", config = list())
    local_mocked_bindings(
        mrmashRssWeights = function(stat, ldReference, fitRetention) {
            ids <- stat$variantNames
            W <- matrix(
                0.2,
                length(ids),
                ncol(stat$z),
                dimnames = list(ids, colnames(stat$z))
            )
            attr(W, "fit") <- .je_fakeMrmashFit()
            W
        },
        .package = "pecotmr"
    )

    res <- pecotmr:::.runJointCell(
        cell,
        pipe,
        data = NULL,
        scope = NULL,
        tokens = "mrmash"
    )
    expect_s4_class(res, "TwasWeights")
    expect_equal(nrow(res), 2L)
    # study is the jointed axis
    expect_equal(as.character(res$study), c("S1", "S2"))
    expect_equal(as.character(res$context), c("brain", "brain"))
    expect_equal(as.character(res$trait), c("G1", "G1"))
    expect_equal(as.character(res$jointStudies), c("S1;S2", "S1;S2"))
})

# ---- composed pattern (>1 axis varies) --------------------------------------

test_that(".runJointCell: composed (context + trait vary) -> per-tuple rows", {
    set.seed(11)
    n <- 10L
    X <- matrix(
        rnorm(n * 2),
        n,
        2,
        dimnames = list(
            paste0("s", seq_len(n)),
            c("chr1:100:A:G", "chr1:200:A:G")
        )
    )
    Y <- matrix(
        rnorm(n * 3),
        n,
        3,
        dimnames = list(paste0("s", seq_len(n)), c("c1:gA", "c1:gB", "c2:gA"))
    )
    conds <- data.frame(
        study = "S",
        context = c("c1", "c1", "c2"),
        trait = c("gA", "gB", "gA"),
        stringsAsFactors = FALSE
    )
    grp <- new("IndividualJointGroup", conditions = conds, X = X, Y = Y)
    cell <- new(
        "JointDispatchCell",
        pattern = "composed",
        dataForm = "individual",
        enumerate = function(data, scope, args) list(grp),
        minGroup = 2L
    )
    pipe <- new(
        "FmJointPipeline",
        config = list(
            coverage = 0.95,
            crossValidationParam = list(
                folds = 0,
                threads = 1,
                maxVariants = -1
            )
        )
    )
    local_mocked_bindings(
        create_mixture_prior = function(...) "PRIOR",
        .package = "mvsusieR"
    )
    local_mocked_bindings(
        fitMvsusie = function(...) list(),
        .fmPostprocessOne = .je_mockPostprocess,
        .package = "pecotmr"
    )

    res <- pecotmr:::.runJointCell(
        cell,
        pipe,
        data = NULL,
        scope = NULL,
        tokens = "mvsusie"
    )
    expect_s4_class(res, "QtlFineMappingResult")
    expect_equal(nrow(res), 3L) # one row per tuple
    expect_equal(as.character(res$study), rep("S", 3L)) # constant -> fixed
    # real per-tuple
    expect_equal(as.character(res$context), c("c1", "c1", "c2"))
    expect_equal(as.character(res$trait), c("gA", "gB", "gA"))
    # Both varying axes carry their provenance member list on every row.
    expect_equal(as.character(res$jointContexts), rep("c1;c2", 3L))
    expect_equal(as.character(res$jointTraits), rep("gA;gB", 3L))
})

# ---- cross-trait pattern (trait jointed, context fixed) ---------------------

.je_mkTraitGroup <- function(cx, n = 10L) {
    X <- matrix(
        rnorm(n * 2),
        n,
        2,
        dimnames = list(
            paste0("s", seq_len(n)),
            c("chr1:100:A:G", "chr1:200:A:G")
        )
    )
    Y <- matrix(
        rnorm(n * 2),
        n,
        2, # conditions are traits here
        dimnames = list(paste0("s", seq_len(n)), c("G1", "G2"))
    )
    new(
        "IndividualJointGroup",
        conditions = data.frame(
            study = "S",
            context = cx,
            trait = c("G1", "G2"),
            stringsAsFactors = FALSE
        ),
        X = X,
        Y = Y
    )
}

.je_traitCell <- function(groups) {
    new(
        "JointDispatchCell",
        pattern = "trait",
        dataForm = "individual",
        enumerate = function(data, scope, args) groups,
        minGroup = 2L
    )
}

test_that(".runJointCell: cross-trait FM -> per-trait rows (context fixed)", {
    set.seed(8)
    cell <- .je_traitCell(list(.je_mkTraitGroup("brain")))
    pipe <- new(
        "FmJointPipeline",
        config = list(
            coverage = 0.95,
            crossValidationParam = list(
                folds = 0,
                threads = 1,
                maxVariants = -1
            )
        )
    )
    local_mocked_bindings(
        create_mixture_prior = function(...) "PRIOR",
        .package = "mvsusieR"
    )
    local_mocked_bindings(
        fitMvsusie = function(...) list(),
        .fmPostprocessOne = .je_mockPostprocess,
        .package = "pecotmr"
    )

    res <- pecotmr:::.runJointCell(
        cell,
        pipe,
        data = NULL,
        scope = NULL,
        tokens = "mvsusie"
    )
    expect_s4_class(res, "QtlFineMappingResult")
    expect_equal(nrow(res), 2L)
    expect_equal(as.character(res$context), c("brain", "brain")) # fixed
    expect_equal(as.character(res$trait), c("G1", "G2")) # real per-trait
    expect_equal(as.character(res$jointTraits), c("G1;G2", "G1;G2"))
})

test_that(".runJointCell: cross-trait twas -> per-trait weight vectors", {
    set.seed(9)
    cell <- .je_traitCell(list(.je_mkTraitGroup("brain")))
    pipe <- new(
        "TwasJointPipeline",
        config = list(
            crossValidationParam = list(
                folds = 0,
                threads = 1,
                maxVariants = -1
            )
        )
    )
    local_mocked_bindings(
        learnTwasWeights = .je_mockLearnTwas,
        .package = "pecotmr"
    )

    res <- pecotmr:::.runJointCell(
        cell,
        pipe,
        data = NULL,
        scope = NULL,
        tokens = "mrmash"
    )
    expect_s4_class(res, "TwasWeights")
    expect_equal(nrow(res), 2L)
    expect_equal(as.character(res$context), c("brain", "brain"))
    expect_equal(as.character(res$trait), c("G1", "G2"))
    expect_equal(as.character(res$jointTraits), c("G1;G2", "G1;G2"))
    expect_false(is.matrix(weights(pecotmr:::.collectionEntry(res, 1L))))
})

test_that("fitJointGroup(Individual, Fm): fsusie keeps one entry", {
    set.seed(12)
    n <- 10L
    X <- matrix(
        rnorm(n * 2),
        n,
        2,
        dimnames = list(
            paste0("s", seq_len(n)),
            c("chr1:100:A:G", "chr1:200:A:G")
        )
    )
    Y <- matrix(
        rnorm(n * 2),
        n,
        2,
        dimnames = list(paste0("s", seq_len(n)), c("G1", "G2"))
    )
    grp <- new(
        "IndividualJointGroup",
        conditions = data.frame(
            study = "S",
            context = "brain",
            trait = c("G1", "G2"),
            stringsAsFactors = FALSE
        ),
        X = X,
        Y = Y,
        traitPos = c(100, 200)
    )
    pipe <- new("FmJointPipeline", config = list(coverage = 0.95))
    captured <- NULL
    local_mocked_bindings(
        fitFsusie = function(...) {
            captured <<- list(...)
            list()
        },
        .fmPostprocessOne = .je_mockPostprocess,
        .package = "pecotmr"
    )

    entries <- pecotmr:::fitJointGroup(grp, pipe, "fsusie", list())
    expect_type(entries, "list")
    expect_length(entries, 1L)
    expect_s4_class(entries[[1L]], "FineMappingRow")
    expect_identical(captured$Y, Y)
    expect_equal(captured$pos, c(100, 200)) # functional domain threaded
    # The trait list lives in the collection's `jointTraits` column, so the
    # fit carries only the grid POSITIONS -- the one piece that column
    # cannot express.
    expect_null(entries[[1L]]@susieFit$trait_names)
    expect_equal(entries[[1L]]@susieFit$trait_positions, c(100, 200))
})

test_that("joint FM refuses fsusie without pos and an unknown token", {
    X <- matrix(
        0,
        6,
        2,
        dimnames = list(paste0("s", 1:6), c("chr1:100:A:G", "chr1:200:A:G"))
    )
    Y <- matrix(0, 6, 2, dimnames = list(paste0("s", 1:6), c("G1", "G2")))
    grp <- new(
        "IndividualJointGroup",
        conditions = data.frame(
            study = "S",
            context = "brain",
            trait = c("G1", "G2"),
            stringsAsFactors = FALSE
        ),
        X = X,
        Y = Y
    ) # no pos
    pipe <- new("FmJointPipeline", config = list(coverage = 0.95))
    expect_error(pecotmr:::fitJointGroup(grp, pipe, "fsusie", list()), "pos")
    expect_error(
        pecotmr:::fitJointGroup(grp, pipe, "bogus", list()),
        "unsupported token"
    )
})

test_that(".runJointCell: composed sumstats -> per-tuple rows", {
    # The group carries the LD reference; supply the matrix it derives.
    local_mocked_bindings(
        .ldFromRef = .je_mockSsLd,
        .package = "pecotmr"
    )
    set.seed(13)
    Z <- matrix(
        rnorm(9),
        3,
        3,
        dimnames = list(
            sprintf("chr1:%d:A:G", 100L * (1:3)),
            c("c1:gA", "c1:gB", "c2:gA")
        )
    )
    R <- diag(3)
    dimnames(R) <- list(
        sprintf("chr1:%d:A:G", 100L * (1:3)),
        sprintf("chr1:%d:A:G", 100L * (1:3))
    )
    conds <- data.frame(
        study = "S",
        context = c("c1", "c1", "c2"),
        trait = c("gA", "gB", "gA"),
        stringsAsFactors = FALSE
    )
    grp <- new(
        "SumStatsJointGroup",
        conditions = conds,
        Z = Z,
        ldReference = NULL,
        N = c(100, 100, 120)
    )
    cell <- new(
        "JointDispatchCell",
        pattern = "composed",
        dataForm = "sumstats",
        enumerate = function(data, scope, args) list(grp),
        minGroup = 2L
    )
    pipe <- new("TwasJointPipeline", config = list())
    local_mocked_bindings(
        mrmashRssWeights = function(stat, ldReference, fitRetention) {
            ids <- stat$variantNames
            W <- matrix(
                0.2,
                length(ids),
                ncol(stat$z),
                dimnames = list(ids, colnames(stat$z))
            )
            attr(W, "fit") <- .je_fakeMrmashFit()
            W
        },
        .package = "pecotmr"
    )

    res <- pecotmr:::.runJointCell(
        cell,
        pipe,
        data = NULL,
        scope = NULL,
        tokens = "mrmash"
    )
    expect_equal(nrow(res), 3L)
    expect_equal(as.character(res$context), c("c1", "c1", "c2"))
    expect_equal(as.character(res$trait), c("gA", "gB", "gA"))
    expect_equal(as.character(res$jointContexts), rep("c1;c2", 3L))
    expect_equal(as.character(res$jointTraits), rep("gA;gB", 3L))
    expect_false(is.matrix(weights(pecotmr:::.collectionEntry(res, 1L))))
})

# ---- SR-TWAS ensemble layer (.twasEnsembleLayer) ----------------------------
# The ensemble is a LAYER ON TOP of per-method fitting: per condition, read each
# method's retained out-of-fold CV predictions + weights + R^2, drop methods
# below the cutoff (needs >= 2), and stack via `ensembleWeights` per context.

.je_ensGroup <- function(n = 40L, nCond = 2L) {
    samp <- paste0("s", seq_len(n))
    new(
        "IndividualJointGroup",
        conditions = data.frame(
            study = "S",
            context = paste0("c", seq_len(nCond)),
            trait = "g",
            stringsAsFactors = FALSE
        ),
        X = matrix(
            0,
            n,
            3,
            dimnames = list(samp, sprintf("chr1:%d:A:G", 100L * (1:3)))
        ),
        Y = matrix(
            rnorm(n * nCond),
            n,
            nCond,
            dimnames = list(samp, paste0("c", seq_len(nCond)))
        )
    )
}
# One method's per-condition entries; CV predictions correlate with Y by predCor
# so the R^2 the layer reads is controllable. `partition`, when given, is the
# folds the predictions were made over.
.je_ensEntries <- function(group, predCor, partition = NULL) {
    Y <- .jgY(group)
    vars <- colnames(.jgX(group))
    map(seq_len(ncol(Y)), function(r) {
        pr <- predCor * Y[, r] + rnorm(nrow(Y), sd = 0.3)
        names(pr) <- rownames(Y)
        rsq <- stats::cor(Y[, r], pr)^2
        TwasWeightsRow(
            variantIds = vars,
            weights = rnorm(length(vars)),
            cvResult = list(
                samplePartition = partition,
                predictions = pr,
                metrics = c(
                    corr = sqrt(rsq),
                    rsq = rsq,
                    adj_rsq = rsq,
                    pval = 0.01,
                    RMSE = 1,
                    MAE = 1
                ),
                foldFits = NULL
            )
        )
    })
}

test_that(".twasEnsembleLayer: 2+ passing methods -> per-condition ensembles", {
    set.seed(1)
    g <- .je_ensGroup()
    pte <- list(
        lasso_weights = .je_ensEntries(g, 0.85),
        enet = .je_ensEntries(g, 0.70)
    )
    ens <- pecotmr:::.twasEnsembleLayer(
        g,
        pte,
        list(
            ensembleParam = list(
                enabled = TRUE,
                r2Threshold = 0.01,
                solver = "quadprog",
                alpha = 1
            ),
            standardized = FALSE
        )
    )
    expect_length(ens, 2L)
    expect_s4_class(ens[[1L]], "TwasWeightsRow")
    expect_length(weights(ens[[1L]]), 3L)
    coef <- cvResult(ens[[1L]])$methodCoef
    expect_true(all(coef >= -1e-8))
    expect_equal(sum(coef), 1, tolerance = 1e-6)
})

test_that("the final glmnet stack also respects the pipeline seed", {
    g <- .je_ensGroup(n = 100L, nCond = 1L)
    rows <- list(a = .je_ensEntries(g, 0.8), b = .je_ensEntries(g, 0.7))
    cfg <- list(ensembleParam = EnsembleParam(solver = "glmnet"), seed = 18L)
    fit <- function() pecotmr:::.twasEnsembleLayer(g, rows, cfg)[[1L]]
    before <- .GlobalEnv$.Random.seed
    w <- weights(fit())
    expect_length(w, 3L)
    expect_identical(.GlobalEnv$.Random.seed, before)
    expect_identical(weights(fit()), w)
})

test_that("seeded group folds agree with CV after variant subsampling", {
    g <- .je_ensGroup(nCond = 1L)
    cv <- CrossValidationParam(folds = 4, maxVariants = 2)
    cfg <- list(crossValidationParam = cv, seed = 11L)
    expected <- twasWeightsCv(
        .jgX(g), .jgY(g), fold = 4L, maxNumVariants = 2L,
        seed = cfg$seed, verbose = 0
    )
    expect_identical(
        pecotmr:::.twasGroupPartition(g, cfg, list()),
        expected$samplePartition
    )
})

test_that("single-fold predictions train the ensemble without scoring it", {
    set.seed(4)
    g <- .je_ensGroup()
    folds <- data.frame(
        Sample = rownames(.jgY(g)),
        Fold = rep(1:4, length.out = nrow(.jgY(g)))
    )
    pte <- list(
        lasso_weights = .je_ensEntries(g, 0.85, folds),
        enet = .je_ensEntries(g, 0.70, folds)
    )
    ens <- pecotmr:::.twasEnsembleLayer(
        g,
        pte,
        list(
            ensembleParam = list(
                enabled = TRUE,
                r2Threshold = 0.01,
                solver = "quadprog",
                alpha = 1
            ),
            standardized = FALSE
        )
    )
    cv <- cvResult(ens[[1L]])
    expect_null(cv$metrics)
    expect_null(cv$predictions)
    expect_identical(cv$samplePartition, folds)
    expect_equal(sum(cv$methodCoef), 1)
})

test_that(".twasEnsembleLayer: under 2 methods past the R^2 cutoff -> NULL", {
    set.seed(2)
    g <- .je_ensGroup()
    pte <- list(
        lasso_weights = .je_ensEntries(g, 0.85),
        enet = .je_ensEntries(g, 0.70)
    )
    ens <- pecotmr:::.twasEnsembleLayer(
        g,
        pte,
        list(
            ensembleParam = list(
                enabled = TRUE,
                r2Threshold = 0.999,
                solver = "quadprog",
                alpha = 1
            ),
            standardized = FALSE
        )
    )
    expect_true(all(map_lgl(ens, is.null)))
})

# ---- engine twas fitter (fitJointGroup on a TwasJointPipeline) --------------

test_that("joint TWAS warns of leakage reusing a full-data mr.mash prior", {
    set.seed(3)
    g <- .je_mkGroup("G1")
    pipe <- new(
        "TwasJointPipeline",
        config = list(
            crossValidationParam = list(
                folds = 2L,
                threads = 1,
                maxVariants = -1
            ),
            ensembleParam = list(enabled = FALSE)
        )
    )
    local_mocked_bindings(
        learnTwasWeights = .je_mockLearnTwas,
        twasWeightsCv = .je_mockTwasCv,
        .package = "pecotmr"
    )
    expect_warning(
        pecotmr:::fitJointGroup(
            g,
            pipe,
            "mrmash",
            list(
                methodList = list(
                    mrmash_weights = list(
                        dataDrivenPriorMatrices = list(U = diag(2))
                    )
                )
            )
        ),
        "information leakage"
    )
})

test_that("nested TWAS refuses priors and estimates learned on the full data", {
    g <- .je_ensGroup(nCond = 1L)
    pipe <- new("TwasJointPipeline", config = list(
        crossValidationParam = CrossValidationParam(
            folds = 3L, nested = TRUE, fitFullData = FALSE
        ),
        estimatePi = TRUE,
        h2 = list(param = H2EstimateParam())
    ))
    expect_error(pecotmr:::.jointGroupH2(g, pipe, "bayesC"), "heritability")
    expect_error(pecotmr:::fitJointGroup(g, pipe, "bayesC", list()), "fixed pi")
    prior <- list(dataDrivenPriorMatrices = list(U = diag(2)))
    expect_error(
        pecotmr:::fitJointGroup(
            .je_mkGroup("G1"), pipe, "mrmash",
            list(methodList = list(mrmash_weights = prior))
        ),
        "cannot reuse learned priors"
    )
})

test_that("joint TWAS estimates spike-and-slab pi from an internal mr.ash", {
    set.seed(4)
    n <- 30L
    X <- matrix(
        rnorm(n * 3),
        n,
        3,
        dimnames = list(
            paste0("s", seq_len(n)),
            sprintf("chr1:%d:A:G", 100L * (1:3))
        )
    )
    Y <- matrix(rnorm(n), n, 1, dimnames = list(paste0("s", seq_len(n)), "c1"))
    g <- new(
        "IndividualJointGroup",
        conditions = data.frame(
            study = "S",
            context = "c1",
            trait = "g",
            stringsAsFactors = FALSE
        ),
        X = X,
        Y = Y
    )
    pipe <- new(
        "TwasJointPipeline",
        config = list(
            crossValidationParam = list(
                folds = 0L,
                threads = 1,
                maxVariants = -1
            ),
            ensembleParam = list(enabled = FALSE),
            estimatePi = TRUE
        )
    )
    capturedPi <- NULL
    local_mocked_bindings(
        mrashWeights = function(X, y, ...) {
            out <- matrix(0.05, ncol(X), 1L, dimnames = list(colnames(X), NULL))
            attr(out, "fit") <- list(pi = c(0.8, 0.1, 0.1))
            out
        },
        bayesCWeights = function(X, y, pi, ...) {
            capturedPi <<- pi
            matrix(0, ncol(X), 1L, dimnames = list(colnames(X), NULL))
        },
        .package = "pecotmr"
    )
    pecotmr:::fitJointGroup(
        g,
        pipe,
        "bayesC",
        list(methodList = list(bayes_c_weights = list()))
    )
    expect_false(is.null(capturedPi))
    expect_equal(as.numeric(capturedPi), 1 - 0.8, tolerance = 1e-8)
})

test_that("joint TWAS: an FM-derived method reuses fine-mapping's CV", {
    set.seed(5)
    g <- .je_mkGroup("G1") # 2 conditions (c1, c2)
    pipe <- new(
        "TwasJointPipeline",
        config = list(
            crossValidationParam = list(
                folds = 2L,
                threads = 1,
                maxVariants = -1
            ),
            ensembleParam = list(enabled = FALSE)
        )
    )
    samp <- rownames(.jgX(g))
    fmCv <- list(
        samplePartition = data.frame(
            Sample = samp,
            Fold = rep(1:2, length.out = length(samp))
        ),
        prediction = list(
            mvsusie_predicted = matrix(
                rnorm(length(samp) * 2),
                length(samp),
                2,
                dimnames = list(samp, c("c1", "c2"))
            )
        ),
        performance = list(
            mvsusie_performance = matrix(
                0.5,
                2,
                6,
                dimnames = list(
                    c("c1", "c2"),
                    c("corr", "rsq", "adj_rsq", "pval", "RMSE", "MAE")
                )
            )
        )
    )
    cvCalled <- FALSE
    local_mocked_bindings(
        twasWeightsCv = function(...) {
            cvCalled <<- TRUE
            .je_mockTwasCv(...)
        },
        .package = "pecotmr"
    )
    local_mocked_bindings(
        mvsusieWeights = function(X, Y, mvsusieFit = NULL, ...) {
            matrix(
                0.1,
                ncol(X),
                ncol(Y),
                dimnames = list(colnames(X), colnames(Y))
            )
        },
        .package = "pecotmr"
    )
    entries <- pecotmr:::fitJointGroup(
        g,
        pipe,
        "mvsusie",
        list(
            methodList = list(mvsusie = list()),
            fittedModels = list(mvsusie = list(dummy = TRUE)),
            fineMappingCv = fmCv
        )
    )
    expect_false(cvCalled) # handoff used, no re-CV
    expect_false(is.null(cvResult(entries[[1L]])$predictions))
})

# =============================================================================
# Enumerators (pattern x dataForm -> list<JointGroup>)
# -----------------------------------------------------------------------------
# The dispatch table stores each enumerator in a JointDispatchCell@enumerate
# slot; the pipeline reaches them via `cell@enumerate(...)`. covr cannot trace a
# function invoked through such a stored reference, so these call the
# enumerators DIRECTLY (pecotmr:::.enum*) with the per-group X/Y/Z builders
# mocked, asserting the enumeration wiring (scope gating + per-group
# conditions).
# =============================================================================

# A QtlSumStats-shaped data.frame: the sumstat enumerators only touch
# data$study / data$context / data$trait and nrow(data).
.je_ssDf <- function(studies = "S", contexts = c("c1", "c2"), traits = "t1") {
    expand.grid(
        study = studies,
        context = contexts,
        trait = traits,
        stringsAsFactors = FALSE
    )
}
# Mock .buildJointSumstatZMatrix: a (p x k) Z plus n vector, keyed by colLabels.
.je_mockJointZ <- function(
    data,
    tupleRows,
    colLabels,
    errorLabel,
    ldReference = NULL,
    cutoffs = NULL
) {
    p <- 3L
    list(
        Z = matrix(
            seq_len(p * length(colLabels)),
            p,
            length(colLabels),
            dimnames = list(
                sprintf("chr1:%d:A:G", 100L * seq_len(p)),
                colLabels
            )
        ),
        nVec = rep(100, length(colLabels)),
        variantIds = sprintf("chr1:%d:A:G", 100L * seq_len(p))
    )
}
.je_mockLd <- function(sketch, vids, ...) {
    matrix(0, length(vids), length(vids), dimnames = list(vids, vids))
}

# A real SE (rowRanges carry the trait coordinates fsusie's `pos` needs).
.je_mkSe <- function(traits = c("G1", "G2"), n = 6L) {
    rng <- GenomicRanges::GRanges(
        "chr1",
        IRanges::IRanges(
            start = seq(100L, by = 100L, length.out = length(traits)),
            width = 1L
        )
    )
    names(rng) <- traits
    SummarizedExperiment::SummarizedExperiment(
        assays = list(
            e = matrix(
                0,
                length(traits),
                n,
                dimnames = list(traits, paste0("s", seq_len(n)))
            )
        ),
        rowRanges = rng
    )
}

# An individual-level enumerator's units built into the groups the engine
# fits, as .runJointCell() builds them one unit at a time.
.je_build <- function(units, data = NULL, args = list()) {
    pecotmr:::.jeConcat(map(units, .je_buildUnit, data = data, args = args))
}

.je_buildUnit <- function(unit, data, args) {
    if (is(unit, "JointGroup")) {
        return(pecotmr:::.unitGroups(unit))
    }
    hasWindow <- !is.null(args$region) || !is.null(args$cisWindow)
    spec <- if (hasWindow) {
        pecotmr:::.unitSpec(unit, data, args)
    } else {
        pecotmr:::.qtlFitSpec(NULL, unit$xContexts, unit$samples)
    }
    run <- list(
        dataset = data,
        filter = args$genotypeFilter,
        residualizationParam = args$residualizationParam,
        withAf = FALSE
    )
    pecotmr:::.unitGroups(unit, pecotmr:::.qtlFitBlock(spec, run, NULL))
}

# Stands in for a window's residualized genotypes.
.je_X <- function(...) {
    matrix(
        0,
        4,
        2,
        dimnames = list(
            paste0("s", 1:4),
            c("chr1:100:A:G", "chr1:200:A:G")
        )
    )
}

test_that(".enumCrossContextIndividual: one group per trait in >= 2 contexts", {
    scope <- list(
        studies = "S",
        contexts = list(S = c("c1", "c2")),
        traits = list(S = c("G1", "G2"))
    )
    local_mocked_bindings(
        studyName = function(data) "S",
        .crossContextPlan = function(data, tid, ...) {
            if (tid == "G2") {
                return(NULL)
            } # skip branch
            list(
                perTraitContexts = c("c1", "c2"),
                Yres = list(),
                fitSamples = paste0("s", 1:4),
                report = list()
            )
        },
        .fmResidGeno = .je_X,
        .crossContextAssemble = function(X, ...) {
            Y <- matrix(
                0,
                4,
                2,
                dimnames = list(paste0("s", 1:4), c("c1", "c2"))
            )
            list(X = X, Y = Y, perTraitContexts = c("c1", "c2"))
        },
        .package = "pecotmr"
    )
    g <- .je_build(pecotmr:::.enumCrossContextIndividual(NULL, scope))
    expect_length(g, 1L) # only G1 survives
    expect_s4_class(g[[1L]], "IndividualJointGroup")
    expect_equal(as.character(.jgConditions(g[[1L]])$context), c("c1", "c2"))
    expect_equal(as.character(.jgConditions(g[[1L]])$trait), c("G1", "G1"))
})

test_that(".enumCrossContextIndividual: out-of-scope, under 2 contexts: none", {
    local_mocked_bindings(studyName = function(data) "S", .package = "pecotmr")
    expect_length(
        pecotmr:::.enumCrossContextIndividual(
            NULL,
            list(studies = "OTHER", contexts = list(), traits = list())
        ),
        0L
    )
    expect_length(
        pecotmr:::.enumCrossContextIndividual(
            NULL,
            list(
                studies = "S",
                contexts = list(S = "c1"),
                traits = list(S = "G1")
            )
        ),
        0L
    )
})

test_that(".enumCrossContextSumstats groups study, trait with 2+ contexts", {
    df <- .je_ssDf(studies = "S", contexts = c("c1", "c2"), traits = "t1")
    scope <- list(
        studies = "S",
        contexts = list(S = c("c1", "c2")),
        traits = list(S = "t1")
    )
    local_mocked_bindings(
        .jointRowsLdRef = function(data, rows, label) NULL,
        .buildJointSumstatZMatrix = .je_mockJointZ,
        .ldFromRef = .je_mockLd,
        .package = "pecotmr"
    )
    g <- pecotmr:::.enumCrossContextSumstats(df, scope)
    expect_length(g, 1L)
    expect_s4_class(g[[1L]], "SumStatsJointGroup")
    expect_equal(as.character(.jgConditions(g[[1L]])$context), c("c1", "c2"))
})

test_that(".enumCrossContextSumstats: < 2 contexts and < 2 tuple rows skip", {
    local_mocked_bindings(
        .jointRowsLdRef = function(data, rows, label) NULL,
        .buildJointSumstatZMatrix = .je_mockJointZ,
        .ldFromRef = .je_mockLd,
        .package = "pecotmr"
    )
    # study scoped to two contexts but only one row present -> < 2 tupleRows
    # skip
    df <- .je_ssDf(studies = "S", contexts = "c1", traits = "t1")
    scope <- list(
        studies = "S",
        contexts = list(S = c("c1", "c2")),
        traits = list(S = "t1")
    )
    expect_length(pecotmr:::.enumCrossContextSumstats(df, scope), 0L)
    # < 2 scoped contexts -> skip
    scope2 <- list(
        studies = "S",
        contexts = list(S = "c1"),
        traits = list(S = "t1")
    )
    expect_length(pecotmr:::.enumCrossContextSumstats(df, scope2), 0L)
})

test_that(".enumCrossTraitIndividual: a group per context with 2+ traits", {
    scope <- list(
        studies = "S",
        contexts = list(S = c("c1", "c2")),
        traits = list(S = c("G1", "G2"))
    )
    local_mocked_bindings(
        studyName = function(data) "S",
        .crossTraitPlan = function(data, cx, ...) {
            if (cx == "c2") {
                return(NULL)
            } # skip branch
            list(
                se = .je_mkSe(),
                traitsHere = c("G1", "G2"),
                allY = NULL,
                fitSamples = paste0("s", 1:4)
            )
        },
        .fmResidGeno = .je_X,
        .crossTraitAssemble = function(
            X,
            allY,
            traitsHere,
            se,
            completeSamples
        ) {
            Y <- matrix(
                0,
                4,
                2,
                dimnames = list(paste0("s", 1:4), c("G1", "G2"))
            )
            list(X = X, Y = Y, traitsHere = traitsHere, se = se)
        },
        .package = "pecotmr"
    )
    g <- .je_build(pecotmr:::.enumCrossTraitIndividual(NULL, scope))
    expect_length(g, 1L)
    expect_equal(as.character(.jgConditions(g[[1L]])$context), c("c1", "c1"))
    expect_equal(as.character(.jgConditions(g[[1L]])$trait), c("G1", "G2"))
    # one per TRAIT (rowRanges midpoints), not per variant
    expect_equal(.jgTraitPos(g[[1L]]), c(100, 200))
})

test_that(".enumCrossTraitIndividual: study not in scope -> empty", {
    local_mocked_bindings(studyName = function(data) "S", .package = "pecotmr")
    expect_length(
        pecotmr:::.enumCrossTraitIndividual(
            NULL,
            list(studies = "X", contexts = list(), traits = list())
        ),
        0L
    )
})

test_that("a context's or trait's group with no usable (X, Y) is none", {
    local_mocked_bindings(
        .crossContextAssemble = function(...) NULL,
        .crossTraitAssemble = function(...) NULL,
        .package = "pecotmr"
    )
    expect_null(pecotmr:::.enumCrossContextGroupFor("G1", "S", list(), .je_X()))
    expect_null(pecotmr:::.enumCrossTraitGroupFor("c1", "S", list(), .je_X()))
    # Nor are top PCs on fewer than two samples the genotypes share.
    scores <- matrix(1, 2L, 1L, dimnames = list(c("s1", "x"), "PC1"))
    expect_identical(
        pecotmr:::.enumTopPcForContext("c1", "S", scores, .je_X()),
        list()
    )
})

test_that(".enumCrossStudyIndividual fits two or more studies in scope", {
    data <- list(s1 = NULL, s2 = NULL)
    expect_identical(
        pecotmr:::.enumCrossStudyIndividual(data, list(studies = "s1")),
        list()
    )
    local_mocked_bindings(
        .enumCrossStudyIndividualForContext = function(cx, ...) list(cx),
        .package = "pecotmr"
    )
    scope <- list(
        studies = c("s1", "s2"),
        contexts = list(s1 = c("a", "b"), s2 = "b")
    )
    expect_identical(
        pecotmr:::.enumCrossStudyIndividual(data, scope),
        list("a", "b")
    )
})

test_that(".enumCrossTraitSumstats groups study, context with 2+ traits", {
    df <- .je_ssDf(studies = "S", contexts = "c1", traits = c("t1", "t2"))
    scope <- list(
        studies = "S",
        contexts = list(S = "c1"),
        traits = list(S = c("t1", "t2"))
    )
    local_mocked_bindings(
        .jointRowsLdRef = function(data, rows, label) NULL,
        .buildJointSumstatZMatrix = .je_mockJointZ,
        .ldFromRef = .je_mockLd,
        .package = "pecotmr"
    )
    g <- pecotmr:::.enumCrossTraitSumstats(df, scope)
    expect_length(g, 1L)
    expect_equal(as.character(.jgConditions(g[[1L]])$trait), c("t1", "t2"))
    # < 2 traits present -> skip
    df1 <- .je_ssDf(studies = "S", contexts = "c1", traits = "t1")
    expect_length(pecotmr:::.enumCrossTraitSumstats(df1, scope), 0L)
})

test_that(".enumCrossStudySumstats groups context, trait in 2+ studies", {
    df <- .je_ssDf(studies = c("S1", "S2"), contexts = "c1", traits = "t1")
    scope <- list(
        studies = c("S1", "S2"),
        contexts = list(S1 = "c1", S2 = "c1"),
        traits = list(S1 = "t1", S2 = "t1")
    )
    # The rows' LD and z-scores are .crossStudyGroupZ()'s, tested on real
    # references in test_twasWeightsPipeline.R.
    local_mocked_bindings(
        .crossStudyGroupZ = function(data, tupleRows, cols, cutoffs) {
            .je_mockJointZ(data, tupleRows, cols$study[tupleRows])
        },
        .ldFromRef = .je_mockLd,
        .package = "pecotmr"
    )
    g <- pecotmr:::.enumCrossStudySumstats(df, scope)
    expect_length(g, 1L)
    expect_equal(as.character(.jgConditions(g[[1L]])$study), c("S1", "S2"))
    # only one study in scope for the tuple -> filtered to < 2 -> skip
    scope1 <- list(
        studies = c("S1", "S2"),
        contexts = list(S1 = "c1", S2 = "other"),
        traits = list(S1 = "t1", S2 = "t1")
    )
    expect_length(pecotmr:::.enumCrossStudySumstats(df, scope1), 0L)
})

test_that(".enumComposedIndividual: one group of every (context, trait)", {
    scope <- list(
        studies = "S",
        contexts = list(S = c("c1", "c2")),
        traits = list(S = c("gA", "gB"))
    )
    local_mocked_bindings(
        studyName = function(data) "S",
        .composedPlan = function(...) {
            list(
                tuples = list(),
                allContexts = c("c1", "c2"),
                allTraits = c("gA", "gB"),
                YresList = list(),
                fitSamples = paste0("s", 1:4)
            )
        },
        .fmResidGeno = .je_X,
        .composedAlignXy = function(sides, tuples, completeSamples) {
            Y <- matrix(
                0,
                4,
                3,
                dimnames = list(paste0("s", 1:4), c("c1:gA", "c1:gB", "c2:gA"))
            )
            list(X = sides$X, Y = Y, tuples = list())
        },
        .package = "pecotmr"
    )
    g <- .je_build(pecotmr:::.enumComposedIndividual(NULL, scope))
    expect_length(g, 1L)
    expect_equal(
        as.character(.jgConditions(g[[1L]])$context),
        c("c1", "c1", "c2")
    )
    expect_equal(
        as.character(.jgConditions(g[[1L]])$trait),
        c("gA", "gB", "gA")
    )
})

test_that(".enumComposedIndividual: study not in scope / NULL xy -> empty", {
    local_mocked_bindings(
        studyName = function(data) "S",
        .composedPlan = function(...) NULL,
        .package = "pecotmr"
    )
    expect_length(
        pecotmr:::.enumComposedIndividual(
            NULL,
            list(studies = "X")
        ),
        0L
    ) # study not in scope
    expect_length(
        pecotmr:::.enumComposedIndividual(
            NULL,
            list(
                studies = "S",
                contexts = list(S = "c1"),
                traits = list(S = "gA")
            )
        ),
        0L
    ) # xy NULL
})

test_that(".enumTopPcIndividual enumerates only the studies in scope", {
    # Reached through .jointDispatchTable, which covr cannot see, so called
    # directly here.
    data(qtlDatasetExample)
    qd <- qtlDatasetExample
    expect_identical(
        pecotmr:::.enumTopPcIndividual(qd, list(studies = "other")),
        list()
    )
    seen <- list()
    samp <- paste0("s", 1:5)
    local_mocked_bindings(
        .enumContextTraits = function(...) c("g1", "g2"),
        .fmResidPheno = function(
            data,
            contexts,
            traitId,
            phenotypeFilter,
            ...
        ) {
            seen[[contexts]] <<- phenotypeFilter
            matrix(
                as.numeric(1:10),
                5,
                2,
                dimnames = list(samp, traitId)
            )
        },
        .fmTopPcScores = function(Y, nPCs) {
            matrix(as.numeric(1:5), 5, 1, dimnames = list(samp, "topPC1"))
        },
        .fmResidGeno = function(...) {
            abort("built a top-PC unit's X when enumerating")
        },
        .package = "pecotmr"
    )
    scope <- list(studies = "study1", contexts = list(study1 = c("a", "b")))
    # One unit per context, its phenotypes in hand and its X not built yet.
    units <- pecotmr:::.enumTopPcIndividual(qd, scope)
    expect_length(units, 2L)
    expect_equal(units[[1L]]$samples, samp)
    expect_equal(units[[1L]]$xTraits, c("g1", "g2"))
    # The joint engine's own phenotype QC when the run supplied none.
    expect_identical(seen$a$naAction, "drop")
    X <- matrix(0, 5, 2, dimnames = list(samp, c("chr1:1:A:G", "chr1:2:A:G")))
    built <- pecotmr:::.unitGroups(units[[1L]], list(X = X))
    expect_length(built, 1L)
    expect_identical(.jgConditions(built[[1L]])$trait, "topPC1")
    # A single trait, or no usable components, leaves no unit.
    local_mocked_bindings(
        .enumContextTraits = function(...) "g1",
        .package = "pecotmr"
    )
    expect_length(pecotmr:::.enumTopPcIndividual(qd, scope), 0L)
})

test_that(".enumUnivariateIndividual: a 1-condition group per context, trait", {
    scope <- list(
        studies = "S",
        contexts = list(S = c("c1", "c2")),
        traits = list(S = c("G1", "G2"))
    )
    samp <- paste0("s", 1:5)
    local_mocked_bindings(
        studyName = function(data) "S",
        .qtlContextSe = function(data, context) .je_mkSe(c("G1", "G2")),
        .fmResidPheno = function(
            data,
            contexts,
            traitId,
            phenotypeFilter = NULL,
            ...
        ) {
            matrix(0, 5, 1, dimnames = list(samp, traitId))
        },
        .fmResidGeno = function(
            data,
            contexts,
            traitId = NULL,
            cisWindow = NULL,
            region = NULL,
            ...
        ) {
            matrix(
                0,
                5,
                2,
                dimnames = list(samp, c("chr1:100:A:G", "chr1:200:A:G"))
            )
        },
        .package = "pecotmr"
    )
    g <- .je_build(pecotmr:::.enumUnivariateIndividual(NULL, scope))
    expect_length(g, 4L) # 2 ctx x 2 traits
    expect_true(all(
        map_int(g, function(x) nrow(.jgConditions(x))) == 1L
    ))
})

test_that(".enumUnivariateIndividual: too few shared samples skips the tuple", {
    scope <- list(
        studies = "S",
        contexts = list(S = "c1"),
        traits = list(S = "G1")
    )
    local_mocked_bindings(
        studyName = function(data) "S",
        .qtlContextSe = function(data, context) .je_mkSe("G1"),
        .fmResidPheno = function(
            data,
            contexts,
            traitId,
            phenotypeFilter = NULL,
            ...
        ) {
            matrix(0, 1, 1, dimnames = list("s1", traitId))
        }, # one sample
        .fmResidGeno = function(
            data,
            contexts,
            traitId = NULL,
            cisWindow = NULL,
            region = NULL,
            ...
        ) {
            matrix(
                0,
                1,
                2,
                dimnames = list("s1", c("chr1:100:A:G", "chr1:200:A:G"))
            )
        },
        .package = "pecotmr"
    )
    expect_length(
        .je_build(pecotmr:::.enumUnivariateIndividual(NULL, scope)),
        0L
    )
})

test_that("a univariate group's genotypes are filtered on the samples fit", {
    skip_if_not_installed("pgenlibr")
    qd <- .fitSamplesDataset()
    filter <- pecotmr:::.qtlResolveFilter(GenotypeFilterParam(mafCutoff = 0.05))
    args <- list(
        region = .fitSamplesWindow(),
        residualizationParam = ResidualizationParam(),
        genotypeFilter = filter
    )
    scope <- list(
        studies = "s",
        contexts = list(s = "brain"),
        traits = list(s = c("g1", "g2", "g3"))
    )
    units <- pecotmr:::.enumUnivariateIndividual(qd, scope, args)
    g2 <- .je_build(units[2L], qd, args)[[1L]]
    fitSamples <- rownames(pecotmr:::.jgY(g2))
    expect_length(fitSamples, 25L)
    .expectFitOn(
        pecotmr:::.jgX(g2),
        fitSamples,
        pecotmr:::.fmResidGeno(
            qd,
            args$residualizationParam,
            filter,
            contexts = "brain",
            region = args$region,
            samples = fitSamples
        )
    )
})

test_that("joint fits share one read, allele frequencies included", {
    skip_if_not_installed("pgenlibr")
    skip_if_not_installed("mvsusieR")
    data <- .fitSamplesDataset()
    run <- .countBlocks(fineMappingPipeline(
        data,
        methods = "mvsusie",
        jointSpecification = "trait",
        region = .fitSamplesWindow(),
        seed = 1L
    ))
    expect_s4_class(run$result, "QtlFineMappingResult")
    expect_equal(run$reads, 1L)
    # g2 is missing the first five of the 30 samples observed, so a fit has 25.
    # Results name a variant by its range and alleles, not the file's label.
    top <- S4Vectors::mcols(topLoci(run$result))
    geno <- as.matrix(genotypes(data))
    onFit <- colMeans(geno[6:30, , drop = FALSE], na.rm = TRUE) / 2
    ids <- pecotmr:::.ldRefMatchIds(
        pecotmr:::.qtlGenotypeSe(data),
        seq_len(ncol(geno))
    )
    expect_equal(top$af, unname(onFit[match(top$variant_id, ids)]))
})

test_that("a joint unit plans its genotypes on the samples it fits", {
    skip_if_not_installed("pgenlibr")
    qd <- .fitSamplesDataset()
    args <- list(
        region = .fitSamplesWindow(),
        residualizationParam = ResidualizationParam(),
        genotypeFilter = pecotmr:::.qtlResolveFilter(),
        phenotypeFilter = pecotmr:::.jointPhenotypeFilter(list()),
        verbose = 0
    )
    scope <- list(
        studies = "s",
        contexts = list(s = c("brain", "liver")),
        traits = list(s = c("g1", "g2", "g3"))
    )
    # g2 misses the first five of the 30 samples observed. No genotypes yet.
    local_mocked_bindings(
        .handleDosage = function(...) abort("read genotypes when planning"),
        .package = "pecotmr"
    )
    samples <- colnames(qd[["brain"]])
    onFit <- samples[6:30]
    crossContext <- pecotmr:::.enumCrossContextIndividual(qd, scope, args)
    expect_equal(
        map(crossContext, "samples"),
        list(samples, onFit, samples)
    )
    expect_equal(crossContext[[2L]]$xContexts, c("brain", "liver"))
    expect_equal(crossContext[[2L]]$xTraits, "g2")
    crossTrait <- pecotmr:::.enumCrossTraitIndividual(qd, scope, args)
    expect_equal(map(crossTrait, "samples"), list(onFit, onFit))
    expect_equal(crossTrait[[1L]]$xContexts, "brain")
    expect_equal(crossTrait[[1L]]$xTraits, c("g1", "g2", "g3"))
    composed <- pecotmr:::.enumComposedIndividual(qd, scope, args)
    expect_length(composed, 1L)
    expect_equal(composed[[1L]]$samples, onFit)
    expect_equal(composed[[1L]]$xContexts, c("brain", "liver"))
    # Its spec names that: the window the run asked for, on those contexts.
    spec <- pecotmr:::.unitSpec(composed[[1L]], qd, args)
    expect_equal(spec$window, args$region)
    expect_equal(spec$contexts, c("brain", "liver"))
    # What cannot be fit is no unit at all, so it asks for no genotypes.
    tooFew <- list_assign(scope, traits = list(s = "g1"))
    expect_length(pecotmr:::.enumCrossTraitIndividual(qd, tooFew, args), 0L)
    # A group already built has its own genotypes.
    g <- .je_mkGroup("G1")
    expect_null(pecotmr:::.unitSpec(g, qd, args))
})

test_that(".enumUnivariateIndividual: study not in scope -> empty", {
    local_mocked_bindings(studyName = function(data) "S", .package = "pecotmr")
    expect_length(
        pecotmr:::.enumUnivariateIndividual(
            NULL,
            list(studies = "OTHER")
        ),
        0L
    )
})

test_that(".enumComposedSumstats: one group per fixed-axis row block", {
    df <- .je_ssDf(studies = "S", contexts = c("c1", "c2"), traits = "t1")
    scope <- list(
        studies = "S",
        contexts = list(S = c("c1", "c2")),
        traits = list(S = "t1")
    )
    local_mocked_bindings(
        .jointRowsLdRef = function(data, rows, label) NULL,
        .enumerateComposedSumstatGroups = function(spec, data, scope) {
            list(
                groups = list(c(1L, 2L)),
                studyCol = c("S", "S"),
                contextCol = c("c1", "c2"),
                traitCol = c("t1", "t1")
            )
        },
        .buildJointSumstatZMatrix = .je_mockJointZ,
        .ldFromRef = .je_mockLd,
        .package = "pecotmr"
    )
    g <- pecotmr:::.enumComposedSumstats(
        df,
        scope,
        args = list(axes = c("context", "trait"))
    )
    expect_length(g, 1L)
    expect_equal(as.character(.jgConditions(g[[1L]])$context), c("c1", "c2"))
})

test_that(".enumComposedSumstats: NULL group index and singleton blocks skip", {
    local_mocked_bindings(
        .jointRowsLdRef = function(data, rows, label) NULL,
        .enumerateComposedSumstatGroups = function(spec, data, scope) NULL,
        .package = "pecotmr"
    )
    expect_length(
        pecotmr:::.enumComposedSumstats(
            .je_ssDf(),
            list(studies = "S")
        ),
        0L
    ) # gi NULL
    local_mocked_bindings(
        .jointRowsLdRef = function(data, rows, label) NULL,
        .enumerateComposedSumstatGroups = function(spec, data, scope) {
            list(
                groups = list(1L),
                studyCol = "S",
                contextCol = "c1",
                traitCol = "t1"
            )
        },
        .buildJointSumstatZMatrix = .je_mockJointZ,
        .ldFromRef = .je_mockLd,
        .package = "pecotmr"
    )
    expect_length(
        pecotmr:::.enumComposedSumstats(
            .je_ssDf(),
            list(studies = "S"),
            args = list(axes = c("context", "trait"))
        ),
        0L
    ) # < 2 gIdx
})

# =============================================================================
# fitJointGroup branches not covered by the happy-path tests above
# =============================================================================

test_that("fitJointGroup(Individual, Fm) attaches fsusie's per-fold CV", {
    set.seed(20)
    n <- 8L
    X <- matrix(
        rnorm(n * 2),
        n,
        2,
        dimnames = list(
            paste0("s", seq_len(n)),
            c("chr1:100:A:G", "chr1:200:A:G")
        )
    )
    Y <- matrix(
        rnorm(n * 2),
        n,
        2,
        dimnames = list(paste0("s", seq_len(n)), c("G1", "G2"))
    )
    grp <- new(
        "IndividualJointGroup",
        conditions = data.frame(
            study = "S",
            context = "brain",
            trait = c("G1", "G2"),
            stringsAsFactors = FALSE
        ),
        X = X,
        Y = Y,
        traitPos = c(100, 200)
    )
    pipe <- new(
        "FmJointPipeline",
        config = list(
            coverage = 0.95,
            crossValidationParam = list(
                folds = 3,
                threads = 1,
                maxVariants = -1
            )
        )
    )
    cvCalled <- FALSE
    local_mocked_bindings(
        fitFsusie = function(...) list(),
        fsusieWeights = function(fsusieFit, variantIds) NULL,
        .fmPostprocessOne = .je_mockPostprocess,
        .fmWeightsCv = function(X, Y, token, methodArgs, fold, ...) {
            cvCalled <<- TRUE
            list(samplePartition = NULL)
        },
        .fmSliceCv = function(cv, token) list(prediction = NULL),
        .fmAttachCv = function(e, cv) e,
        .package = "pecotmr"
    )
    entries <- pecotmr:::fitJointGroup(grp, pipe, "fsusie", list())
    expect_true(cvCalled) # CV path exercised
    expect_length(entries, 1L)
})

test_that("fitJointGroup(Individual, Fm): SER screen skips under 2 survivors", {
    g <- .je_mkGroup("G1")
    pipe <- new("FmJointPipeline", config = list(coverage = 0.95, verbose = 1))
    local_mocked_bindings(
        .fmScreenActive = function(cut) TRUE,
        .fmSerScreenColumns = function(X, Y, cut) c(TRUE, FALSE), # 1 survivor
        .package = "pecotmr"
    )
    entries <- suppressMessages(
        pecotmr:::fitJointGroup(g, pipe, "mvsusie", list(pipCutoffToSkip = 0.8))
    )
    expect_length(entries, 2L) # one per ORIGINAL cond
    expect_true(all(map_lgl(entries, is.null))) # all-NULL (skipped)
})

test_that("fitJointGroup(Individual, Fm): SER screen keeps some conditions", {
    set.seed(21)
    n <- 10L
    X <- matrix(
        rnorm(n * 2),
        n,
        2,
        dimnames = list(
            paste0("s", seq_len(n)),
            c("chr1:100:A:G", "chr1:200:A:G")
        )
    )
    Y <- matrix(
        rnorm(n * 3),
        n,
        3,
        dimnames = list(paste0("s", seq_len(n)), c("c1", "c2", "c3"))
    )
    g <- new(
        "IndividualJointGroup",
        conditions = data.frame(
            study = "S",
            context = c("c1", "c2", "c3"),
            trait = "G1",
            stringsAsFactors = FALSE
        ),
        X = X,
        Y = Y
    )
    pipe <- new("FmJointPipeline", config = list(coverage = 0.95, verbose = 1))
    local_mocked_bindings(
        create_mixture_prior = function(...) "PRIOR",
        .package = "mvsusieR"
    )
    local_mocked_bindings(
        .fmScreenActive = function(cut) TRUE,
        # drop c2
        .fmSerScreenColumns = function(X, Y, cut) c(TRUE, FALSE, TRUE),
        fitMvsusie = function(...) list(),
        .fmPostprocessOne = .je_mockPostprocess,
        .package = "pecotmr"
    )
    entries <- suppressMessages(
        pecotmr:::fitJointGroup(g, pipe, "mvsusie", list(pipCutoffToSkip = 0.8))
    )
    expect_length(entries, 3L)
    expect_null(entries[[2L]]) # screened-out condition
    expect_s4_class(entries[[1L]], "FineMappingRow")
    expect_s4_class(entries[[3L]], "FineMappingRow")
})

test_that("fitJointGroup(SumStats, Fm): fsusie and unknown tokens error", {
    grp <- .je_mkSsGroup("G1")
    pipe <- new("FmJointPipeline", config = list(coverage = 0.95))
    expect_error(
        pecotmr:::fitJointGroup(grp, pipe, "fsusie", list()),
        "no RSS variant"
    )
    expect_error(
        pecotmr:::fitJointGroup(grp, pipe, "bogus", list()),
        "unsupported"
    )
})

test_that("fitJointGroup(SumStats, Fm) passes a reweighted residual variance", {
    # The group carries the LD reference; supply the matrix it derives.
    local_mocked_bindings(
        .ldFromRef = .je_mockSsLd,
        .package = "pecotmr"
    )
    grp <- .je_mkSsGroup("G1")
    pipe <- new("FmJointPipeline", config = list(coverage = 0.95))
    captured <- NULL
    local_mocked_bindings(
        .buildMvsusieReweightedPrior = function(fitParts, conditions, ddCut) {
            list(priorVariance = "PV", residualVariance = diag(2))
        },
        # Not fitMvsusieRss() formals, so they reach it in its `methodArgs`
        .fitMvsusieRss = function(
            Z,
            R,
            N,
            prior_variance,
            coverage,
            ...,
            methodArgs
        ) {
            user <- as.list(methodArgs)
            captured <<- list(
                residual = user$residual_variance,
                varY = user$varY
            )
            list()
        },
        .fmPostprocessOne = .je_mockPostprocess,
        .package = "pecotmr"
    )
    pecotmr:::fitJointGroup(grp, pipe, "mvsusie", list())
    # The mr.mash fit's residual covariance is Y's covariance, so mvsusie_rss
    # does not estimate one of its own from the region's z-scores; without
    # the run's h2, the residual variance is left to its default, varY.
    expect_equal(captured$varY, diag(2))
    expect_null(captured$residual)
})

test_that("fitJointGroup(SumStats, Fm) gives mvsusie_rss a missing z-score", {
    local_mocked_bindings(
        .ldFromRef = .je_mockSsLd,
        .package = "pecotmr"
    )
    grp <- .je_mkSsGroup("G1")
    grp@Z[2L, 2L] <- NA
    pipe <- new("FmJointPipeline", config = list(coverage = 0.95))
    captured <- NULL
    local_mocked_bindings(
        .buildMvsusieReweightedPrior = function(fitParts, conditions, ddCut) {
            list(priorVariance = "PV", residualVariance = NULL)
        },
        .fitMvsusieRss = function(Z, R, N, prior_variance, coverage, ...) {
            captured <<- Z
            list()
        },
        .fmPostprocessOne = .je_mockPostprocess,
        .package = "pecotmr"
    )
    pecotmr:::fitJointGroup(grp, pipe, "mvsusie", list())
    # mvsusie_rss fits it as 0 but leaves it out of its estimate of the
    # conditions' residual correlation, which a 0 would pull toward 0
    expect_true(is.na(captured[2L, 2L]))
    expect_equal(sum(is.na(captured)), 1L)
})

test_that("the joint RSS fit takes SusieRssParam's LD-reference settings", {
    captured <- NULL
    local_mocked_bindings(
        create_mixture_prior = function(...) "PRIOR",
        .package = "mvsusieR"
    )
    local_mocked_bindings(
        .fitMvsusieRss = function(
            Z,
            R,
            N,
            prior_variance,
            coverage,
            ...,
            rssArgs = list()
        ) {
            captured <<- rssArgs
            list()
        },
        .fmPostprocessOne = .je_mockPostprocess,
        .package = "pecotmr"
    )
    fit <- function(group, rssParam) {
        pipe <- new(
            "FmJointPipeline",
            config = list(coverage = 0.95, susieRssParam = rssParam)
        )
        pecotmr:::fitJointGroup(group, pipe, "mvsusie", list())
        captured
    }
    # Each study's reference size, for the correction rMismatch turns on
    eb <- SusieRssParam(
        rMismatch = "eb",
        control = SusieRssControlOptions(r_tol = 1e-6)
    )
    sized <- fit(.je_xsSsGroup(nSamples = c(300L, 200L)), eb)
    expect_equal(sized$R_finite, c(300, 200))
    expect_identical(sized$R_mismatch, "eb")
    expect_equal(sized$control, list(r_tol = 1e-6))
    given <- SusieRssParam(rFinite = 500, rMismatch = "eb")
    expect_equal(fit(.je_xsSsGroup(), given)$R_finite, c(500, 500))
    expect_error(
        fit(.je_xsSsGroup(), eb),
        "needs the LD reference's size"
    )
    # By default, no correction, and none of the settings is given
    plain <- fit(.je_xsSsGroup(), SusieRssParam())
    expect_null(plain$R_finite)
    expect_null(plain$R_mismatch)
    expect_null(plain$control)
})

# Two studies on the two halves of the bundled GWAS example's panel as a
# GenotypeMixture, each study's z-scores simulated on one half's LD: study A
# on the first's, B on the second's.
.je_mixtureSsGroup <- function(p = 60L) {
    data(gwasSumStatsS4Example, envir = environment())
    panel <- ldReference(gwasSumStatsS4Example)[[1L]]
    halves <- list(a = panel[, 1:80], b = panel[, 81:165])
    ids <- names(SummarizedExperiment::rowRanges(panel))[seq_len(p)]
    lds <- map(halves, .ldFromRef, variantIds = ids, label = "t")
    b <- replace(numeric(p), c(20L, 45L), c(0.25, -0.2))
    set.seed(11)
    Z <- `dimnames<-`(
        exec(cbind, !!!map(lds, .je_simulateZ, n = 2000, b = b)),
        list(ids, c("A", "B"))
    )
    list(
        group = new(
            "SumStatsJointGroup",
            conditions = data.frame(
                study = c("A", "B"),
                context = "c1",
                trait = "G",
                stringsAsFactors = FALSE
            ),
            Z = Z,
            ldReference = GenotypeMixture(halves, mixtureWeights = c(0.5, 0.5)),
            N = c(2000, 2000)
        ),
        lds = lds,
        halves = halves
    )
}

# z-scores of effects `b` (per SD) in `n` samples with LD `R`.
.je_simulateZ <- function(R, n, b) {
    noise <- t(chol(R + diag(1e-6, nrow(R)))) %*% rnorm(nrow(R))
    drop(sqrt(n) * R %*% b + noise)
}

test_that("the joint RSS fit estimates each study's mixture weights", {
    .skipIfMvsusieCannotFitStudies()
    fx <- .je_mixtureSsGroup()
    captured <- list(fit = NULL, dataX = list())
    local_mocked_bindings(
        .fmPostprocessOne = function(fit, method, dataX, ..., conditionIdx) {
            captured$fit <<- fit
            captured$dataX[[conditionIdx]] <<- dataX
            .je_mockPostprocess(
                fit,
                method,
                dataX,
                ...,
                conditionIdx = conditionIdx
            )
        },
        .package = "pecotmr"
    )
    pipe <- new(
        "FmJointPipeline",
        config = list(
            credibleSetParam = CredibleSetParam(maxNumSingleEffects = 3L),
            susieRssParam = SusieRssParam(estimateMixtureWeights = TRUE)
        )
    )
    rows <- suppressWarnings(suppressMessages(
        pecotmr:::fitJointGroup(fx$group, pipe, "mvsusie", list())
    ))
    expect_length(rows, 2L)
    # One set of weights per study, each on the half its z-scores came from
    omega <- captured$fit$omega_weights
    expect_length(omega, 2L)
    expect_gt(omega[[1L]][[1L]], 0.9)
    expect_gt(omega[[2L]][[2L]], 0.9)
    # Each study's credible sets read the halves mixed with its weights
    for (r in 1:2) {
        purity <- captured$dataX[[r]]
        expect_equal(
            unname(crossprod(purity) / (nrow(purity) - 1)),
            unname(omega[[r]][[1L]] * fx$lds$a + omega[[r]][[2L]] * fx$lds$b),
            tolerance = 1e-8
        )
    }
})

test_that("the joint RSS fit estimates the weights of each study's mixture", {
    .skipIfMvsusieCannotFitStudies()
    fx <- .je_mixtureSsGroup()
    # Each study on a reference of its own: B's lists the halves the other
    # way round.
    group <- methods::initialize(
        fx$group,
        ldReference = list(
            GenotypeMixture(fx$halves, mixtureWeights = c(0.5, 0.5)),
            GenotypeMixture(rev(fx$halves), mixtureWeights = c(0.5, 0.5))
        )
    )
    captured <- list(fit = NULL)
    local_mocked_bindings(
        .fmPostprocessOne = function(fit, method, dataX, ..., conditionIdx) {
            captured$fit <<- fit
            .je_mockPostprocess(
                fit,
                method,
                dataX,
                ...,
                conditionIdx = conditionIdx
            )
        },
        .package = "pecotmr"
    )
    pipe <- new(
        "FmJointPipeline",
        config = list(
            credibleSetParam = CredibleSetParam(maxNumSingleEffects = 3L),
            susieRssParam = SusieRssParam(estimateMixtureWeights = TRUE)
        )
    )
    rows <- suppressWarnings(suppressMessages(
        pecotmr:::fitJointGroup(group, pipe, "mvsusie", list())
    ))
    expect_length(rows, 2L)
    # Each study's weight is on the half its z-scores came from: the first of
    # A's reference, the first of B's.
    omega <- captured$fit$omega_weights
    expect_length(omega, 2L)
    expect_gt(omega[[1L]][[1L]], 0.9)
    expect_gt(omega[[2L]][[1L]], 0.9)
})

test_that("the joint RSS fit estimates one mixture's weights for a study", {
    .skipIfMvsusieCannotFitStudies()
    fx <- .je_mixtureSsGroup()
    # One study's two contexts: one set of weights, on the LD of the one
    # reference, each panel with its own size in the mismatch model.
    group <- methods::initialize(
        fx$group,
        conditions = data.frame(
            study = "A",
            context = c("c1", "c2"),
            trait = "G",
            stringsAsFactors = FALSE
        )
    )
    captured <- list(fit = NULL)
    local_mocked_bindings(
        .fmPostprocessOne = function(fit, method, dataX, ..., conditionIdx) {
            captured$fit <<- fit
            .je_mockPostprocess(
                fit,
                method,
                dataX,
                ...,
                conditionIdx = conditionIdx
            )
        },
        .package = "pecotmr"
    )
    pipe <- new(
        "FmJointPipeline",
        config = list(
            credibleSetParam = CredibleSetParam(maxNumSingleEffects = 3L),
            susieRssParam = SusieRssParam(
                estimateMixtureWeights = TRUE,
                rMismatch = "eb"
            )
        )
    )
    rows <- suppressWarnings(suppressMessages(
        pecotmr:::fitJointGroup(group, pipe, "mvsusie", list())
    ))
    expect_length(rows, 2L)
    omega <- captured$fit$omega_weights
    expect_length(omega, 1L)
    expect_equal(sum(omega[[1L]]), 1)
})

test_that("the joint RSS fit falls back to its single-effect fit", {
    .skipIfMvsusieCannotFitStudies()
    fx <- .je_mixtureSsGroup()
    # A zero threshold on the credible sets' BF attenuation flags every fit
    # with one, so the fallback is taken
    rssParam <- SusieRssParam(
        serFallback = TRUE,
        keepFullFit = "all",
        rMismatch = "eb",
        control = SusieRssControlOptions(sensitivity_threshold = 0)
    )
    pipe <- new(
        "FmJointPipeline",
        config = list(
            credibleSetParam = CredibleSetParam(maxNumSingleEffects = 3L),
            fitRetention = "full",
            susieRssParam = rssParam
        )
    )
    rows <- suppressWarnings(suppressMessages(
        pecotmr:::fitJointGroup(fx$group, pipe, "mvsusie", list())
    ))
    expect_length(rows, 2L)
    for (row in rows) {
        sf <- pecotmr:::.fmrPartsSusieFit(row)
        expect_true(sf$R_reliability_flag)
        expect_true(sf$serFallbackUsed)
        # The reported fit is the one-effect model; the multi-effect fit it
        # replaced is kept alongside
        expect_equal(nrow(sf$alpha), 1L)
        expect_gt(nrow(sf$multiEffectFit$alpha), 1L)
        expect_s3_class(sf$multiEffectFit, "mvsusie")
    }
})

test_that("fitJointGroup(twas): spike-and-slab pi feeds bayes_b pi", {
    set.seed(22)
    n <- 30L
    X <- matrix(
        rnorm(n * 3),
        n,
        3,
        dimnames = list(
            paste0("s", seq_len(n)),
            sprintf("chr1:%d:A:G", 100L * (1:3))
        )
    )
    Y <- matrix(rnorm(n), n, 1, dimnames = list(paste0("s", seq_len(n)), "c1"))
    g <- new(
        "IndividualJointGroup",
        conditions = data.frame(
            study = "S",
            context = "c1",
            trait = "g",
            stringsAsFactors = FALSE
        ),
        X = X,
        Y = Y
    )
    pipe <- new(
        "TwasJointPipeline",
        config = list(
            crossValidationParam = list(
                folds = 0L,
                threads = 1,
                maxVariants = -1
            ),
            ensembleParam = list(enabled = FALSE),
            estimatePi = TRUE
        )
    )
    capturedPi <- NULL
    local_mocked_bindings(
        mrashWeights = function(X, y, ...) {
            out <- matrix(0.05, ncol(X), 1L, dimnames = list(colnames(X), NULL))
            attr(out, "fit") <- list(pi = c(0.7, 0.2, 0.1))
            out
        },
        bayesBWeights = function(X, y, pi, ...) {
            capturedPi <<- pi
            matrix(0, ncol(X), 1L, dimnames = list(colnames(X), NULL))
        },
        .package = "pecotmr"
    )
    pecotmr:::fitJointGroup(
        g,
        pipe,
        "bayesB",
        list(methodList = list(bayes_b_weights = list()))
    )
    expect_equal(as.numeric(capturedPi), 1 - 0.7, tolerance = 1e-8)
})

test_that("fitJointGroup(twas): a method's own arguments reach its fit", {
    # They sit under the method's list key (bayes_b_weights), not its
    # engine key (bayesB_weights), and were looked up only under the latter,
    # so every multi-word method silently lost them. A pi the caller set
    # also wins over the estimate, which then needs no mr.ash fit.
    set.seed(22)
    n <- 30L
    X <- matrix(
        rnorm(n * 3),
        n,
        3,
        dimnames = list(
            paste0("s", seq_len(n)),
            sprintf("chr1:%d:A:G", 100L * (1:3))
        )
    )
    Y <- matrix(rnorm(n), n, 1, dimnames = list(paste0("s", seq_len(n)), "c1"))
    g <- new(
        "IndividualJointGroup",
        conditions = data.frame(
            study = "S",
            context = "c1",
            trait = "g",
            stringsAsFactors = FALSE
        ),
        X = X,
        Y = Y
    )
    pipe <- new(
        "TwasJointPipeline",
        config = list(
            crossValidationParam = list(
                folds = 0L,
                threads = 1,
                maxVariants = -1
            ),
            ensembleParam = list(enabled = FALSE),
            estimatePi = TRUE
        )
    )
    capturedPi <- NULL
    local_mocked_bindings(
        mrashWeights = function(X, y, ...) {
            stop("no mr.ash fit is needed for a caller's pi")
            out <- matrix(0.05, ncol(X), 1L, dimnames = list(colnames(X), NULL))
            attr(out, "fit") <- list(pi = c(0.7, 0.2, 0.1))
            out
        },
        bayesBWeights = function(X, y, pi, ...) {
            capturedPi <<- pi
            matrix(0, ncol(X), 1L, dimnames = list(colnames(X), NULL))
        },
        .package = "pecotmr"
    )
    pecotmr:::fitJointGroup(
        g,
        pipe,
        "bayesB",
        list(methodList = list(bayes_b_weights = list(pi = 0.3)))
    )
    expect_equal(capturedPi, 0.3)
})

test_that("joint sumstat TWAS: an unnamed weight vector takes Z's rows", {
    # The group carries the LD reference; supply the matrix it derives.
    local_mocked_bindings(
        .ldFromRef = .je_mockSsLd,
        .package = "pecotmr"
    )
    grp <- .je_mkSsGroup("G1", p = 3L, k = 2L)
    pipe <- new("TwasJointPipeline", config = list())
    local_mocked_bindings(
        mrmashRssWeights = function(stat, ldReference, fitRetention) {
            # Return a bare numeric vector (one column collapsed) with no names.
            w <- as.numeric(rep(0.2, length(stat$variantNames) * ncol(stat$z)))
            attr(w, "fit") <- .je_fakeMrmashFit()
            w
        },
        .package = "pecotmr"
    )
    res <- pecotmr:::.runJointCell(
        .je_ssCell(list(grp)),
        pipe,
        data = NULL,
        scope = NULL,
        tokens = "mrmash"
    )
    expect_s4_class(res, "TwasWeights")
    expect_equal(
        variantIds(pecotmr:::.collectionEntry(res, 1L)),
        rownames(.jgZ(grp))
    ) # fallback vids
})

# =============================================================================
# .runJointCell + ensemble-layer branches
# =============================================================================

test_that(".runJointCell: empty enumeration -> NULL", {
    emptyCell <- new(
        "JointDispatchCell",
        pattern = "context",
        dataForm = "individual",
        enumerate = function(data, scope, args) list(),
        minGroup = 2L
    )
    pipe <- new("FmJointPipeline", config = list(coverage = 0.95))
    expect_null(pecotmr:::.runJointCell(emptyCell, pipe, NULL, NULL, "mvsusie"))
})

test_that(".runJointCell: a fitter's all-NULL entries give no rows: NULL", {
    cell <- .je_synthCell(list(.je_mkGroup("G1")))
    pipe <- new("FmJointPipeline", config = list(coverage = 0.95))
    local_mocked_bindings(
        create_mixture_prior = function(...) "PRIOR",
        .package = "mvsusieR"
    )
    # fitJointGroup returns a list of NULLs (every condition screened out).
    local_mocked_bindings(
        fitJointGroup = function(group, pipeline, token, args) {
            vector("list", nrow(.jgConditions(group)))
        },
        .package = "pecotmr"
    )
    expect_null(pecotmr:::.runJointCell(cell, pipe, NULL, NULL, "mvsusie"))
})

test_that(".runJointCell adds 'ensemble' rows on top of 2+ TWAS methods", {
    set.seed(30)
    cell <- .je_synthCell(list(.je_ensGroup(n = 40L, nCond = 2L)))
    pipe <- new(
        "TwasJointPipeline",
        config = list(
            crossValidationParam = list(
                folds = 2L,
                threads = 1,
                maxVariants = -1
            ),
            ensembleParam = list(
                enabled = TRUE,
                r2Threshold = 0.01,
                solver = "quadprog",
                alpha = 1
            ),
            standardized = FALSE
        )
    )
    # Two methods, each returning per-condition entries with CV predictions.
    local_mocked_bindings(
        fitJointGroup = function(group, pipeline, token, args) {
            .je_ensEntries(group, if (token == "lasso") 0.85 else 0.7)
        },
        .package = "pecotmr"
    )
    res <- pecotmr:::.runJointCell(
        cell,
        pipe,
        NULL,
        NULL,
        tokens = c("lasso", "enet")
    )
    expect_s4_class(res, "TwasWeights")
    expect_true("ensemble" %in% methodNames(res))
})

test_that(".twasEnsembleLayer: entries lacking CV predictions are skipped", {
    set.seed(31)
    g <- .je_ensGroup(nCond = 1L)
    good <- .je_ensEntries(g, 0.85)
    # A method whose entry carries no CV predictions -> contributes nothing.
    noCv <- list(TwasWeightsRow(
        variantIds = colnames(.jgX(g)),
        weights = rnorm(ncol(.jgX(g))),
        cvResult = NULL
    ))
    ens <- pecotmr:::.twasEnsembleLayer(
        g,
        list(a = good, b = noCv, c = NULL),
        list(
            ensembleParam = list(
                enabled = TRUE,
                r2Threshold = 0.01,
                solver = "quadprog",
                alpha = 1
            ),
            standardized = FALSE
        )
    )
    expect_true(all(map_lgl(ens, is.null))) # < 2 usable -> NULL
})

test_that(".twasEnsembleLayer: ensembleWeights returning NULL -> NULL entry", {
    set.seed(32)
    g <- .je_ensGroup(nCond = 1L)
    pte <- list(
        lasso_weights = .je_ensEntries(g, 0.85),
        enet = .je_ensEntries(g, 0.70)
    )
    local_mocked_bindings(
        ensembleWeights = function(...) NULL,
        .package = "pecotmr"
    )
    ens <- pecotmr:::.twasEnsembleLayer(
        g,
        pte,
        list(
            ensembleParam = list(
                enabled = TRUE,
                r2Threshold = 0.01,
                solver = "quadprog",
                alpha = 1
            ),
            standardized = FALSE
        )
    )
    expect_true(all(map_lgl(ens, is.null)))
})

test_that(".twasEnsembleLayer names unnamed weights by a method's variants", {
    set.seed(33)
    g <- .je_ensGroup(nCond = 1L)
    pte <- list(
        lasso_weights = .je_ensEntries(g, 0.85),
        enet = .je_ensEntries(g, 0.70)
    )
    local_mocked_bindings(
        ensembleWeights = function(
            cvResults,
            Y,
            twasWeightList,
            contextIndex,
            solver,
            alpha
        ) {
            list(
                # no names
                ensembleTwasWeights = as.numeric(rep(0.1, ncol(.jgX(g)))),
                methodCoef = c(0.5, 0.5),
                methodPerformance = c(0.8, 0.7)
            )
        },
        .package = "pecotmr"
    )
    ens <- pecotmr:::.twasEnsembleLayer(
        g,
        pte,
        list(
            ensembleParam = list(
                enabled = TRUE,
                r2Threshold = 0.01,
                solver = "quadprog",
                alpha = 1
            ),
            standardized = FALSE
        )
    )
    expect_s4_class(ens[[1L]], "TwasWeightsRow")
    expect_equal(variantIds(ens[[1L]]), colnames(.jgX(g))) # fallback ids
})

# =============================================================================
# Small slicers, .jointTwasCvResult, .twasFmHandoffCv, construct, .runJointSpecs
# =============================================================================

test_that(".fmSliceCvCondition, .sliceTwasCvResultToCondition pass NULL", {
    expect_null(pecotmr:::.fmSliceCvCondition(NULL, 1L))
    expect_null(pecotmr:::.sliceTwasCvResultToCondition(NULL, 1L))
})

test_that(".jointTwasCvResult copes with NULL CV and empty payloads", {
    expect_null(pecotmr:::.jointTwasCvResult(NULL, "mrmash"))
    # Empty prediction/performance lists and all-NULL foldFits -> NULL
    # components.
    cv <- list(
        samplePartition = data.frame(Sample = "s1", Fold = 1L),
        prediction = list(),
        performance = list(),
        foldFits = list(fold_1 = list(other = 1))
    )
    out <- pecotmr:::.jointTwasCvResult(cv, "mrmash")
    expect_null(out$predictions) # pickByBase empty
    expect_null(out$foldFits) # all-NULL ffKey
    # A method token absent from a non-empty prediction list -> NULL.
    cv2 <- list(
        samplePartition = NULL,
        prediction = list(lasso_predicted = matrix(0, 1, 1)),
        performance = list()
    )
    expect_null(pecotmr:::.jointTwasCvResult(cv2, "mrmash")$predictions)
})

test_that(".jointTwasCvResult keeps fold fits for mr.mash only", {
    # mr.mash's fold fits seed each fold's mvSuSiE prior; no other method's
    # fold fit is ever read, so none is kept.
    cv <- list(
        samplePartition = data.frame(Sample = "s1", Fold = 1L),
        prediction = list(),
        performance = list(),
        foldFits = list(
            fold_1 = list(
                lasso_weights = list(a = 1),
                mrmash_weights = list(b = 2)
            )
        )
    )
    expect_null(pecotmr:::.jointTwasCvResult(cv, "lasso")$foldFits)
    expect_equal(
        pecotmr:::.jointTwasCvResult(cv, "mrmash")$foldFits,
        list(fold_1 = list(b = 2))
    )
})

test_that(".twasFmHandoffCv: NULL for a token the FM CV did not predict", {
    fmCv <- list(
        samplePartition = data.frame(Sample = "s1", Fold = 1L),
        prediction = list(susie_predicted = matrix(0, 1, 1)),
        performance = list()
    )
    expect_null(pecotmr:::.twasFmHandoffCv(fmCv, "mvsusie"))
    expect_null(pecotmr:::.twasFmHandoffCv(NULL, "mvsusie"))
})

test_that("construct: empty records -> NULL for both pipelines", {
    empty <- list()
    expect_null(pecotmr:::construct(
        new("FmJointPipeline", config = list()),
        empty
    ))
    expect_null(pecotmr:::construct(
        new("TwasJointPipeline", config = list()),
        empty
    ))
})

test_that(".runJointSpecs: no methods or no specs -> NULL", {
    pipe <- new("FmJointPipeline", config = list(ldReference = NULL))
    expect_null(pecotmr:::.runJointSpecs(
        list(),
        NULL,
        "individual",
        pipe,
        jointMethods = "mvsusie",
        contexts = NULL,
        traitIds = NULL
    ))
    expect_null(pecotmr:::.runJointSpecs(
        list(list(axes = "context")),
        NULL,
        "individual",
        pipe,
        jointMethods = character(0),
        contexts = NULL,
        traitIds = NULL
    ))
})

# =============================================================================
# Remaining branches: .twasGroupArgs CV-partition handoff, a token whose fit
# is NULL, and .runJointSpecs' region-mode trait restriction.
# =============================================================================

test_that(".twasGroupArgs takes fine-mapping's CV partition when none is set", {
    g <- .je_mkGroup("G1") # IndividualJointGroup
    pipe <- new(
        "TwasJointPipeline",
        config = list(
            crossValidationParam = list(
                folds = 2L,
                threads = 1,
                maxVariants = -1
            )
        )
    )
    sp <- data.frame(
        Sample = rownames(.jgX(g)),
        Fold = rep(1:2, length.out = nrow(.jgX(g))),
        stringsAsFactors = FALSE
    )
    local_mocked_bindings(
        .twasFineMappingFits = function(
            fineMappingResult,
            studyName,
            context,
            trait,
            joint
        ) {
            list()
        },
        .twasCvResultFor = function(
            fineMappingResult,
            studyName,
            context,
            trait,
            joint
        ) {
            list(samplePartition = sp)
        },
        .package = "pecotmr"
    )
    out <- pecotmr:::.twasGroupArgs(
        g,
        pipe,
        list(fineMappingResult = "FMR"),
        "mrmash"
    )
    expect_identical(out$samplePartition, sp)
})

test_that(".runJointCell: a token whose fitter returns NULL is skipped", {
    cell <- .je_synthCell(list(.je_mkGroup("G1")))
    pipe <- new("FmJointPipeline", config = list(coverage = 0.95))
    local_mocked_bindings(
        fitJointGroup = function(...) NULL,
        .package = "pecotmr"
    )
    expect_null(pecotmr:::.runJointCell(cell, pipe, NULL, NULL, "mvsusie"))
})

test_that(".jointAfForGroup reads a group's frequencies off its block", {
    g <- .je_mkGroup("G1")
    ids <- colnames(pecotmr:::.jgX(g))
    block <- list(
        X = pecotmr:::.jgX(g)[, rev(ids), drop = FALSE],
        af = rev(seq_along(ids)) / 10
    )
    expect_equal(pecotmr:::.jointAfForGroup(g, block), seq_along(ids) / 10)
    # TWAS has none on its blocks, and a group already built has no block.
    expect_null(pecotmr:::.jointAfForGroup(
        g,
        list(X = pecotmr:::.jgX(g), af = NULL)
    ))
    expect_null(pecotmr:::.jointAfForGroup(g, NULL))
    expect_null(pecotmr:::.jointAfForGroup("not a group", block))
})

test_that(".runJointSpecs: region mode without traitId keeps locus traits", {
    pipe <- new("FmJointPipeline", config = list(ldReference = NULL))
    region <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 100))
    captured <- NULL
    local_mocked_bindings(
        # S2 has no scoped contexts -> the region-restriction loop skips it.
        .fmResolveSpecScope = function(spec, data, contexts, traitIds) {
            list(
                studies = c("S", "S2"),
                contexts = list(S = c("c1", "c2"), S2 = character(0)),
                traits = list(S = c("g1", "g2"), S2 = "g9")
            )
        },
        .qtlContextSe = function(data, context) .je_mkSe(c("g1", "g2")),
        .fmTraitsInRegion = function(se, traits, region) {
            captured <<- traits
            "g1"
        },
        .lookupJointCell = function(pattern, dataForm) .je_synthCell(list()),
        .package = "pecotmr"
    )
    res <- pecotmr:::.runJointSpecs(
        list(list(axes = "context", scope = NULL)),
        data = NULL,
        dataForm = "individual",
        pipeline = pipe,
        jointMethods = "mvsusie",
        contexts = NULL,
        traitIds = NULL,
        args = list(region = region)
    )
    expect_null(res) # empty cell -> NULL
    expect_equal(captured, c("g1", "g2")) # the restriction ran
})


# ===========================================================================
# Per-row anchors: .traitPosFor() / .fitRegionFor()
#
# traitPos and region are DISTINCT anchors and diverge by input type, but
# nothing exercised either helper. The QtlSumStats traitPos branch was in fact
# unreachable: its guard read names(data) -- a collection's GRangesList
# element names, always empty -- rather than colnames(), so every
# sumstats-derived row silently fell back to the chrUn sentinel.
# ===========================================================================

.je_mkSsEntry <- function(chr, pos) {
    gr <- GenomicRanges::GRanges(chr, IRanges::IRanges(pos, width = 1L))
    S4Vectors::mcols(gr) <- S4Vectors::DataFrame(
        variant_id = str_c(chr, ":", pos, ":C:T"),
        A1 = rep("T", length(pos)),
        A2 = rep("C", length(pos)),
        z = rep(1.5, length(pos)),
        n = rep(100L, length(pos))
    )
    gr
}

# A QtlSumStats carrying a traitPos column, which no bundled fixture has.
.je_ssWithTraitPos <- function() {
    QtlSumStats(
        studyName = c("S", "S"),
        context = c("brain", "brain"),
        trait = c("G1", "G2"),
        entry = list(
            .je_mkSsEntry("chr1", c(100L, 200L)),
            .je_mkSsEntry("chr1", c(300L, 400L))
        ),
        genome = "hg38",
        traitPos = GenomicRanges::GRanges(
            "chr1",
            IRanges::IRanges(c(500L, 900L), width = 1L)
        )
    )
}

test_that("traitPos comes from the QtlSumStats traitPos column", {
    ss <- .je_ssWithTraitPos()
    g1 <- pecotmr:::.traitPosFor(ss, "S", "brain", "G1")
    g2 <- pecotmr:::.traitPosFor(ss, "S", "brain", "G2")
    expect_s4_class(g1, "GRanges")
    expect_equal(GenomicRanges::start(g1), 500L)
    expect_equal(GenomicRanges::start(g2), 900L)
    # The anchor is the supplied position, NOT the variant span (100-200).
    expect_equal(as.character(GenomicRanges::seqnames(g1)), "chr1")
})

test_that("traitPos is NULL when the sumstats cannot supply one", {
    ss <- .je_ssWithTraitPos()
    expect_null(pecotmr:::.traitPosFor(ss, "S", "brain", "absentTrait"))
    expect_null(pecotmr:::.traitPosFor(ss, "S", "absentContext", "G1"))
    expect_null(pecotmr:::.traitPosFor(ss, "absentStudy", "brain", "G1"))
    # A collection with no traitPos column at all.
    data(qtlSumStatsExample)
    expect_false(is_in("traitPos", colnames(qtlSumStatsExample)))
    expect_null(pecotmr:::.traitPosFor(
        qtlSumStatsExample,
        as.character(qtlSumStatsExample$study)[[1L]],
        as.character(qtlSumStatsExample$context)[[1L]],
        as.character(qtlSumStatsExample$trait)[[1L]]
    ))
})

test_that("each study keeps its own anchors for a shared (context, trait)", {
    # Two studies carry brain:G1 at different positions and spans; a row
    # named by its study gets that study's, not the first study's.
    ss <- QtlSumStats(
        studyName = c("S1", "S2"),
        context = c("brain", "brain"),
        trait = c("G1", "G1"),
        entry = list(
            .je_mkSsEntry("chr1", c(100L, 200L)),
            .je_mkSsEntry("chr1", c(300L, 400L))
        ),
        genome = "hg38",
        traitPos = GenomicRanges::GRanges(
            "chr1",
            IRanges::IRanges(c(500L, 900L), width = 1L)
        )
    )
    tp <- pecotmr:::.anchorVector(
        ss,
        c("S2", "S1"),
        c("brain", "brain"),
        c("G1", "G1"),
        kind = "traitPos"
    )
    expect_equal(GenomicRanges::start(tp), c(900L, 500L))
    rg <- pecotmr:::.fitRegionFor(ss, "S2", "brain", "G1")
    expect_equal(
        c(GenomicRanges::start(rg), GenomicRanges::end(rg)),
        c(300L, 400L)
    )
})

test_that("the fit region of a QtlSumStats row is its variant span", {
    # Sumstats carry no cis-window, so the fitted span IS the region --
    # deliberately different from traitPos (500) above.
    ss <- .je_ssWithTraitPos()
    r <- pecotmr:::.fitRegionFor(ss, "S", "brain", "G1")
    expect_s4_class(r, "GRanges")
    expect_equal(GenomicRanges::start(r), 100L)
    expect_equal(GenomicRanges::end(r), 200L)
    expect_null(pecotmr:::.fitRegionFor(ss, "S", "brain", "absentTrait"))
})

test_that("the fit region of a QtlDataset row is traitPos +/- the cis window", {
    data(qtlDatasetExample)
    qd <- qtlDatasetExample
    cx <- contexts(qd)[[1L]]
    tr <- rownames(molecularTraits(qd, context = cx)[[cx]])[[1L]]
    st <- studyName(qd)
    tp <- pecotmr:::.traitPosFor(qd, st, cx, tr)
    bare <- pecotmr:::.fitRegionFor(qd, st, cx, tr)
    wide <- pecotmr:::.fitRegionFor(qd, st, cx, tr, cisWindow = 1e5)
    # With no window the region collapses onto the trait position.
    expect_equal(GenomicRanges::start(bare), GenomicRanges::start(tp))
    # With one it is symmetric about it.
    expect_equal(
        GenomicRanges::start(wide),
        GenomicRanges::start(tp) - 1e5L
    )
    expect_equal(GenomicRanges::end(wide), GenomicRanges::end(tp) + 1e5L)
})

test_that("the anchors are NULL for a trait the dataset does not carry", {
    data(qtlDatasetExample)
    qd <- qtlDatasetExample
    cx <- contexts(qd)[[1L]]
    st <- studyName(qd)
    expect_null(pecotmr:::.traitPosFor(qd, st, cx, "absentTrait"))
    expect_null(pecotmr:::.traitPosFor(qd, st, "absentContext", "anything"))
    expect_null(pecotmr:::.fitRegionFor(qd, st, cx, "absentTrait"))
})

test_that("the anchors are NULL for an unsupported input class", {
    expect_null(pecotmr:::.traitPosFor(42, "s", "a", "b"))
    expect_null(pecotmr:::.fitRegionFor(42, "s", "a", "b"))
})


test_that("a sumstats entry with no variants has no fit region", {
    # A fitted tuple can still carry zero variants; there is then no span to
    # report, which is distinct from the trait being absent.
    emptyEntry <- GenomicRanges::GRanges()
    S4Vectors::mcols(emptyEntry) <- S4Vectors::DataFrame(
        variant_id = character(0),
        A1 = character(0),
        A2 = character(0),
        z = numeric(0),
        n = integer(0)
    )
    ss <- QtlSumStats(
        studyName = "S",
        context = "brain",
        trait = "G0",
        entry = list(emptyEntry),
        genome = "hg38"
    )
    expect_null(pecotmr:::.fitRegionFor(ss, "S", "brain", "G0"))
})

test_that("slicing a CV result to one condition tolerates absent payloads", {
    # predictions / metrics are optional; their absence must not be mistaken
    # for a condition with no result.
    expect_null(pecotmr:::.sliceTwasCvResultToCondition(NULL, 1L))
    sliced <- pecotmr:::.sliceTwasCvResultToCondition(
        list(
            samplePartition = "sp",
            predictions = NULL,
            metrics = NULL,
            foldFits = "ff"
        ),
        1L
    )
    expect_null(sliced$predictions)
    expect_null(sliced$metrics)
    expect_equal(sliced$samplePartition, "sp")
    expect_equal(sliced$foldFits, "ff")
})

test_that("the CV slicers keep their result two-dimensional", {
    # drop = FALSE throughout: a one-condition slice must stay a matrix so the
    # downstream per-method assembly keeps working.
    m <- matrix(1:6, 2L, 3L, dimnames = list(c("a", "b"), c("x", "y", "z")))
    col <- pecotmr:::.fmCvSliceCol(m, 2L)
    row <- pecotmr:::.fmCvSliceRow(m, 1L)
    expect_equal(dim(col), c(2L, 1L))
    expect_equal(dim(row), c(1L, 3L))
    expect_equal(as.vector(col), c(3L, 4L))
    expect_equal(as.vector(row), c(1L, 3L, 5L))
})


test_that("nested TWAS needs each condition's inner fine-mapping predictions", {
    g <- .je_mkGroup("G1", n = 6L)
    pipe <- new("TwasJointPipeline", config = list(
        crossValidationParam = CrossValidationParam(
            folds = 3L, nested = TRUE, fitFullData = FALSE
        )
    ))
    fm <- list(
        samplePartition = data.frame(Sample = rownames(.jgY(g)), Fold = rep(1:3, 2)),
        prediction = list(mvsusie_predicted = .jgY(g))
    )
    handoff <- function(cv) {
        pecotmr:::fitJointGroup(g, pipe, "mvsusie", list(fineMappingCv = cv))
    }
    expect_error(handoff(fm), "same CV folds and nested setting")
    inner <- matrix(seq_len(36L), ncol = 2L)
    fm$inner <- list(mvsusie_predicted = inner)
    second <- pecotmr:::.fmSliceCvCondition(fm, 2L)
    expect_identical(second$inner$mvsusie_predicted, inner[, 2L, drop = FALSE])
    expect_identical(cvResult(handoff(fm)[[2L]])$inner, inner[, 2L])
})

test_that("the anchor vector keeps traitPos and region distinct", {
    # Same rows, two anchors that genuinely differ: the supplied trait
    # positions (500 / 900) versus the fitted variant spans (100-200 /
    # 300-400). Nothing exercised the region kind before.
    ss <- .je_ssWithTraitPos()
    region <- pecotmr:::.anchorVector(
        ss,
        c("S", "S"),
        c("brain", "brain"),
        c("G1", "G2"),
        kind = "region"
    )
    anchors <- pecotmr:::.anchorVector(
        ss,
        c("S", "S"),
        c("brain", "brain"),
        c("G1", "G2"),
        kind = "traitPos"
    )
    expect_equal(length(region), 2L)
    expect_equal(GenomicRanges::start(region), c(100L, 300L))
    expect_equal(GenomicRanges::end(region), c(200L, 400L))
    expect_equal(GenomicRanges::start(anchors), c(500L, 900L))
})


test_that("a fine-mapping CV handoff tolerates missing performance", {
    # prediction and performance are separate slots keyed by token; a fit
    # that recorded predictions but no performance still hands over its
    # predictions, with metrics NULL rather than erroring.
    f <- pecotmr:::.twasFmHandoffCv
    expect_null(f(NULL, "susie"))
    expect_null(f(list(a = 1), "susie"))
    cv <- list(
        samplePartition = "SP",
        prediction = set_names(list("PRED"), "susie_predicted"),
        performance = list()
    )
    out <- f(cv, "susie")
    expect_equal(out$predictions, "PRED")
    expect_null(out$metrics)
    expect_equal(out$samplePartition, "SP")
    # The token suffix is stripped when matching, so performance is found.
    cv$performance <- set_names(list("PERF"), "susie")
    expect_equal(f(cv, "susie")$metrics, "PERF")
})

test_that("a fine-mapping CV handoff finds methods whose key differs", {
    # fineMappingPipeline names its CV tables by the method key (susie_inf),
    # not the twas token (susieInf); the handoff matches on the key.
    cv <- list(
        samplePartition = "SP",
        prediction = list(susie_predicted = "PRED", susie_inf_predicted = "INF"),
        performance = list(
            susie_performance = "PERF",
            susie_inf_performance = "INF_PERF"
        )
    )
    inf <- pecotmr:::.twasFmHandoffCv(cv, "susieInf")
    expect_equal(inf$predictions, "INF")
    expect_equal(inf$metrics, "INF_PERF")
})

# A joint mvSuSiE fine-mapping row for context `ctx`, carrying that context's
# slice of the joint CV (one prediction column, one performance row).
.je_fmCvRow <- function(ctx, sp, pred, perf, withCv = TRUE) {
    ids <- c("chr1:100:A:G", "chr1:200:A:G")
    cv <- list(
        samplePartition = sp,
        prediction = list(
            mvsusie_predicted = matrix(
                as.numeric(pred),
                ncol = 1L,
                dimnames = list(sp$Sample, ctx)
            )
        ),
        performance = list(
            mvsusie_performance = matrix(
                as.numeric(perf),
                nrow = 1L,
                dimnames = list(
                    ctx,
                    c("corr", "rsq", "adj_rsq", "pval", "RMSE", "MAE")
                )
            )
        )
    )
    FineMappingRow(
        variantIds = ids,
        susieFit = list(),
        topLoci = data.frame(variant_id = ids, pip = c(0.9, 0.1)),
        cvResult = if (withCv) cv else NULL
    )
}

.je_fmCvResult <- function(rows) {
    QtlFineMappingResult(
        studyName = rep("S", 2L),
        context = c("brain", "liver"),
        trait = rep("G", 2L),
        method = rep("mvsusie", 2L),
        entry = rows,
        jointContexts = rep("brain;liver", 2L)
    )
}

.je_fmCvSp <- data.frame(Sample = paste0("s", 1:4), Fold = c(1L, 1L, 2L, 2L))

test_that("a joint group's fine-mapping CV covers each of its conditions", {
    sp <- .je_fmCvSp
    fmr <- .je_fmCvResult(list(
        .je_fmCvRow("brain", sp, 1:4, 1:6),
        .je_fmCvRow("liver", sp, 5:8, 7:12)
    ))
    # The group's order, not the result's, sets the column order.
    cond <- tibble(
        study = c("S", "S"),
        context = c("liver", "brain"),
        trait = c("G", "G")
    )
    cv <- pecotmr:::.twasGroupFmCv(
        fmr,
        cond,
        pecotmr:::.jointKeyOfConditions(cond)
    )
    pred <- cv$prediction$mvsusie_predicted
    expect_equal(colnames(pred), c("liver", "brain"))
    expect_equal(unname(pred[, "liver"]), as.numeric(5:8))
    expect_equal(
        rownames(cv$performance$mvsusie_performance),
        c("liver", "brain")
    )
    # The first condition's row alone held one column, so the engine's
    # per-condition slice ran out of bounds at the second condition.
    second <- pecotmr:::.sliceTwasCvResultToCondition(
        pecotmr:::.twasFmHandoffCv(cv, "mvsusie"),
        2L
    )
    expect_equal(unname(second$predictions), as.numeric(1:4))
    expect_equal(unname(second$metrics), as.numeric(1:6))
})

test_that("a joint group's fine-mapping CV needs one partition throughout", {
    sp <- .je_fmCvSp
    cond <- tibble(
        study = c("S", "S"),
        context = c("brain", "liver"),
        trait = c("G", "G")
    )
    # A condition with no CV hands off nothing.
    partial <- .je_fmCvResult(list(
        .je_fmCvRow("brain", sp, 1:4, 1:6),
        .je_fmCvRow("liver", sp, 5:8, 7:12, withCv = FALSE)
    ))
    expect_null(pecotmr:::.twasGroupFmCv(
        partial,
        cond,
        pecotmr:::.jointKeyOfConditions(cond)
    ))
    # Rows from separate runs pair predictions made on different folds.
    sp2 <- mutate(sp, Fold = c(2L, 1L, 2L, 1L))
    mixed <- .je_fmCvResult(list(
        .je_fmCvRow("brain", sp, 1:4, 1:6),
        .je_fmCvRow("liver", sp2, 5:8, 7:12)
    ))
    expect_error(
        pecotmr:::.twasGroupFmCv(
            mixed,
            cond,
            pecotmr:::.jointKeyOfConditions(cond)
        ),
        "S:brain:G, S:liver:G used different fold partitions"
    )
})


test_that("joint specs accumulate by rbinding distinct tuples", {
    # runJointSpecs folds each spec's result into the accumulator; the tuple
    # key must stay unique, so two results describing the SAME tuple are
    # refused rather than silently duplicating a row.
    data(qtlFineMappingExample)
    a <- qtlFineMappingExample
    b <- qtlFineMappingExample
    S4Vectors::mcols(b)$study <- "otherStudy"
    out <- pecotmr:::.rbindFineMappingResult(a, b)
    expect_equal(length(out), 2L)
    expect_setequal(
        unique(as.character(out$study)),
        c(as.character(a$study)[[1L]], "otherStudy")
    )
    expect_error(
        pecotmr:::.rbindFineMappingResult(a, a),
        "tuple uniqueness"
    )
})

test_that("rbinding an empty collection leaves the other unchanged", {
    data(qtlFineMappingExample)
    expect_equal(
        length(pecotmr:::.rbindFineMappingResult(
            qtlFineMappingExample,
            qtlFineMappingExample[0]
        )),
        length(qtlFineMappingExample)
    )
})

# ---------------------------------------------------------------------------
# Spec accumulation and config defaults: several specs fold into one result by
# collection kind, and an unset ensemble config falls back to its documented
# defaults rather than to NULL.
# ---------------------------------------------------------------------------

test_that(".runJointSpecs row-binds TWAS results across specs", {
    calls <- 0L
    local_mocked_bindings(
        .jpConfig = function(pipeline) list(ldReference = NULL),
        .jointSpecWork = function(...) {
            calls <<- calls + 1L
            pecotmr:::.qtlWorkValue(str_c("R", calls))
        },
        .rbindTwasWeights = function(out, res, ldReference) {
            str_c(out, "+", res)
        },
        .package = "pecotmr"
    )
    out <- pecotmr:::.runJointSpecs(
        list("s1", "s2", "s3"),
        NULL,
        "individual",
        NULL,
        "lasso",
        NULL,
        NULL,
        list()
    )
    # The first spec seeds `out`; later ones are bound onto it.
    expect_equal(out, "R1+R2+R3")
})

test_that(".runJointSpecs row-binds fine-mapping results across specs", {
    calls <- 0L
    local_mocked_bindings(
        .jpConfig = function(pipeline) list(ldReference = NULL),
        .jointSpecWork = function(...) {
            calls <<- calls + 1L
            pecotmr:::.qtlWorkValue(str_c("F", calls))
        },
        .rbindFineMappingResult = function(out, res, ldReference) {
            str_c(out, "&", res)
        },
        .package = "pecotmr"
    )
    # The pipeline class, not the data, picks which rbind is used.
    out <- pecotmr:::.runJointSpecs(
        list("s1", "s2"),
        NULL,
        "individual",
        new("FmJointPipeline"),
        "susie",
        NULL,
        NULL,
        list()
    )
    expect_equal(out, "F1&F2")
})

test_that(".runJointSpecs skips a spec that produced nothing", {
    local_mocked_bindings(
        .jpConfig = function(pipeline) list(ldReference = NULL),
        .jointSpecWork = function(spec, ...) {
            pecotmr:::.qtlWorkValue(if (spec != "s1") "KEPT")
        },
        .rbindTwasWeights = function(out, res, ldReference) {
            str_c(out, "+", res)
        },
        .package = "pecotmr"
    )
    # A NULL spec must not seed `out`, or the bind would carry a NULL.
    expect_equal(
        pecotmr:::.runJointSpecs(
            list("s1", "s2"),
            NULL,
            "individual",
            NULL,
            "lasso",
            NULL,
            NULL,
            list()
        ),
        "KEPT"
    )
})

test_that(".twasGroupArgs yields no fitted models when the fit is absent", {
    local_mocked_bindings(
        .jpConfig = function(p) list(),
        .jgConditions = function(g) {
            tibble(study = "s", context = "c", trait = "t")
        },
        .twasFineMappingFits = function(...) list(),
        .twasCvResultFor = function(...) NULL,
        .package = "pecotmr"
    )
    out <- pecotmr:::.twasGroupArgs(
        "g",
        new("TwasJointPipeline"),
        list(fineMappingResult = "notNull"),
        "susie"
    )
    # An empty list, not NULL: downstream indexes it per region.
    expect_identical(out$fittedModels, list())
})

test_that(".twasEnsembleLayer falls back to its documented config defaults", {
    local_mocked_bindings(
        .jgY = function(g) matrix(0, 2L, 1L),
        .jgConditions = function(g) data.frame(),
        .package = "pecotmr"
    )
    # An empty cfg must still resolve r2Cut = 0.01 and solver = "quadprog";
    # with no conditions the layer maps over nothing and returns a list.
    out <- pecotmr:::.twasEnsembleLayer("grp", list(), list())
    expect_type(out, "list")
    expect_length(out, 0L)
    explicit <- pecotmr:::.twasEnsembleLayer(
        "grp",
        list(),
        list(
            ensembleParam = list(
                enabled = TRUE,
                r2Threshold = 0.2,
                solver = "nnls",
                alpha = 0.5
            )
        )
    )
    expect_length(explicit, 0L)
})

test_that(".jointTwasCv prefers per-call CV settings over the config", {
    seen <- NULL
    local_mocked_bindings(
        .twasFmHandoffCv = function(...) NULL,
        .jointTwasLeakageWarn = function(...) invisible(NULL),
        twasWeightsCv = function(
            X,
            Y,
            fold,
            samplePartitions,
            weightMethods,
            fitRetention,
            maxNumVariants,
            BPPARAM,
            dataDrivenPriorMatricesCv,
            verbose,
            seed
        ) {
            seen <<- list(sp = samplePartitions, mcv = maxNumVariants)
            "CV"
        },
        .jointTwasCvResult = function(cv, token) cv,
        .package = "pecotmr"
    )
    args <- list(
        fineMappingCv = NULL,
        samplePartition = "ARGS_SP",
        dataDrivenPriorMatricesCv = NULL
    )
    cfg <- list(
        crossValidationParam = list(
            folds = 5L,
            samplePartition = "CFG_SP",
            maxVariants = 77L,
            threads = 1
        ),
        seed = 1L,
        verbose = 0
    )
    pecotmr:::.jointTwasCv(
        NULL,
        NULL,
        "lasso",
        NULL,
        c(1, 2),
        args,
        cfg,
        "lasso"
    )
    expect_equal(seen$sp, "ARGS_SP")
    expect_equal(seen$mcv, 77L)
    # With no per-call partition the config supplies it, and a non-positive
    # maxCvVariants means "no cap" rather than "cap at zero".
    argsBare <- args
    argsBare$samplePartition <- NULL
    cfgUncapped <- cfg
    cfgUncapped$crossValidationParam$maxVariants <- 0
    pecotmr:::.jointTwasCv(
        NULL,
        NULL,
        "lasso",
        NULL,
        c(1, 2),
        argsBare,
        cfgUncapped,
        "lasso"
    )
    expect_equal(seen$sp, "CFG_SP")
    expect_equal(seen$mcv, Inf)
})

test_that(".enumUnivariateIndividual reads a region instead of a cis window", {
    seen <- NULL
    phenotypes <- matrix(
        0,
        nrow = 1L,
        ncol = 2L,
        dimnames = list("t1", c("s1", "s2"))
    )
    local_mocked_bindings(
        studyName = function(data) "S1",
        .qtlContextSe = function(data, context) phenotypes,
        .fmResidPheno = function(
            data,
            contexts,
            traitId,
            phenotypeFilter,
            ...
        ) {
            matrix(1, 2L, 1L, dimnames = list(c("s1", "s2"), "t1"))
        },
        .fmResidGeno = function(
            data,
            contexts,
            traitId = NULL,
            cisWindow = NULL,
            region = NULL,
            ...
        ) {
            seen <<- list(
                traitId = traitId,
                cisWindow = cisWindow,
                region = region
            )
            matrix(0, 2L, 2L, dimnames = list(c("s1", "s2"), c("v1", "v2")))
        },
        .package = "pecotmr"
    )
    scope <- list(
        studies = "S1",
        contexts = list(S1 = "cA"),
        traits = list(S1 = "t1")
    )
    args <- list(region = GenomicRanges::GRanges("chr1:1-1000"))
    .je_build(
        pecotmr:::.enumUnivariateIndividual(NULL, scope, args),
        NULL,
        args
    )
    # An explicit region replaces the trait-anchored cis window entirely --
    # neither traitId nor cisWindow is passed down.
    expect_equal(seen$region, GenomicRanges::GRanges("chr1:1-1000"))
    expect_null(seen$cisWindow)
    expect_null(seen$traitId)
})

# ---------------------------------------------------------------------------
# cvWeightMethods: the override and the all-zero notice. Both were amputated
# by 693e6d63 (the parameter stayed, its read path did not), so they are
# covered here to stop the same silent loss happening twice.
# ---------------------------------------------------------------------------

test_that(".jointTwasCvRequested: NULL means every method", {
    expect_true(pecotmr:::.jointTwasCvRequested(NULL, "susie"))
    expect_true(pecotmr:::.jointTwasCvRequested(NULL, "lasso"))
})

test_that(".jointTwasCvRequested accepts tokens and method keys alike", {
    expect_true(pecotmr:::.jointTwasCvRequested(c("susie", "lasso"), "susie"))
    expect_false(pecotmr:::.jointTwasCvRequested(c("susie", "lasso"), "mrash"))
    # the `<token>_weights` spelling used by weightMethods lists
    expect_true(
        pecotmr:::.jointTwasCvRequested(c("susie_weights"), "susie")
    )
    # and a named method list, not just a character vector
    expect_true(
        pecotmr:::.jointTwasCvRequested(list(lasso = list()), "lasso")
    )
    expect_false(
        pecotmr:::.jointTwasCvRequested(list(lasso = list()), "susie")
    )
    # a multi-word token: `susie_inf_weights` strips to `susie_inf`, which is
    # not the canonical `susieInf`, so suffix-stripping alone misses it
    expect_true(
        pecotmr:::.jointTwasCvRequested(c("susie_inf_weights"), "susieInf")
    )
    expect_true(
        pecotmr:::.jointTwasCvRequested(
            list(susieInfWeights = list()),
            "susieInf"
        )
    )
    expect_false(
        pecotmr:::.jointTwasCvRequested(c("susie_inf_weights"), "susie")
    )
})

test_that(".jointTwasCv skips a method excluded by cvWeightMethods", {
    cfg <- list(
        crossValidationParam = list(
            folds = 5L,
            threads = 1,
            maxVariants = -1,
            weightMethods = c("lasso")
        )
    )
    out <- pecotmr:::.jointTwasCv(
        Xc = NULL,
        Yc = NULL,
        wm = NULL,
        ma = NULL,
        W = matrix(1, 2, 1),
        args = list(),
        cfg = cfg,
        token = "susie"
    )
    expect_null(out)
})

test_that(".jointTwasCv warns when a method is all-zero, not silently", {
    cfg <- list(
        crossValidationParam = list(
            folds = 5L,
            threads = 1,
            maxVariants = -1,
            weightMethods = NULL
        )
    )
    expect_warning(
        out <- pecotmr:::.jointTwasCv(
            Xc = NULL,
            Yc = NULL,
            wm = NULL,
            ma = NULL,
            W = matrix(0, 3, 1),
            args = list(),
            cfg = cfg,
            token = "susie"
        ),
        "all of its weights are zero"
    )
    expect_null(out)
})

test_that(".jointTwasCv refuses a fine-mapping method with no per-fold fits", {
    # Without a CV handoff from the fine-mapping result there is no fold fit,
    # and this layer never fine-maps -- so it refuses rather than re-fitting.
    cfg <- list(
        crossValidationParam = list(
            folds = 5L,
            threads = 1,
            maxVariants = -1,
            weightMethods = NULL
        )
    )
    expect_error(
        pecotmr:::.jointTwasCv(
            Xc = NULL,
            Yc = NULL,
            wm = NULL,
            ma = NULL,
            W = matrix(1, 3, 1),
            args = list(),
            cfg = cfg,
            token = "susie"
        ),
        "needs each fold's own fine-mapping fit"
    )
})

test_that(".jointCvPartition lets the fine-mapping folds govern the group", {
    sp <- data.frame(
        Sample = c("s1", "s2", "s3", "s4"),
        Fold = c(1L, 1L, 2L, 2L)
    )
    ids <- c("s1", "s2", "s3", "s4")
    # the fine-mapping CV's own partition is what every method is scored on
    expect_equal(
        pecotmr:::.jointCvPartition(
            fmCv = list(samplePartition = sp),
            userSp = NULL,
            sampleIds = ids,
            cvFolds = 2L
        ),
        sp
    )
    # an identical explicit partition is no conflict
    expect_equal(
        pecotmr:::.jointCvPartition(
            fmCv = list(samplePartition = sp),
            userSp = sp,
            sampleIds = ids,
            cvFolds = 2L
        ),
        sp
    )
    # with no fine-mapping CV the explicit partition still wins
    expect_equal(
        pecotmr:::.jointCvPartition(
            fmCv = NULL,
            userSp = sp,
            sampleIds = ids,
            cvFolds = 2L
        ),
        sp
    )
    # and with neither, no partition is fixed here: an integer `cvFolds` only
    # validates, leaving twasWeightsCv() to draw the folds downstream
    expect_null(
        pecotmr:::.jointCvPartition(
            fmCv = NULL,
            userSp = NULL,
            sampleIds = ids,
            cvFolds = 2L
        )
    )
})

test_that(".jointCvPartition rejects fold samples absent from the dataset", {
    sp <- data.frame(
        Sample = c("s1", "s2", "ghost1", "ghost2"),
        Fold = c(1L, 1L, 2L, 2L)
    )
    expect_error(
        pecotmr:::.jointCvPartition(
            fmCv = list(samplePartition = sp),
            userSp = NULL,
            sampleIds = c("s1", "s2", "s3"),
            cvFolds = 2L
        ),
        "ghost1, ghost2"
    )
})

test_that(".jointCvPartition rejects a partition conflicting with the CV's", {
    sp <- data.frame(
        Sample = c("s1", "s2", "s3", "s4"),
        Fold = c(1L, 1L, 2L, 2L)
    )
    other <- data.frame(
        Sample = c("s1", "s2", "s3", "s4"),
        Fold = c(2L, 2L, 1L, 1L)
    )
    expect_error(
        pecotmr:::.jointCvPartition(
            fmCv = list(samplePartition = sp),
            userSp = other,
            sampleIds = c("s1", "s2", "s3", "s4"),
            cvFolds = 2L
        ),
        "differs from the fine-mapping"
    )
})

test_that(".twasEnsembleCollect gives empty parts when no token contributes", {
    # No tokens means nothing to gather, which is empty containers of the
    # right shape rather than NULL.
    out <- pecotmr:::.twasEnsembleCollect(NULL, list())
    expect_identical(out$preds, list())
    expect_identical(out$wts, list())
    expect_identical(out$rsq, c())
})

test_that(".jointMrmashRssWeights passes the caller's mr.mash options", {
    # The summary-statistics joint fit called mrmashRssWeights() with the data
    # alone, so options given for mr.mash never reached an explicit joint fit.
    # They are split exactly as the per-tuple path splits them: the wrapper's
    # own formals by name, the engine's arguments into `methodArgs`.
    Z <- matrix(
        c(1.2, -0.4, 0.3, 0.8, 0.1, -1.1),
        nrow = 3,
        dimnames = list(
            sprintf("chr1:%d:A:G", c(100L, 200L, 300L)),
            c("c1", "c2")
        )
    )
    group <- new(
        "SumStatsJointGroup",
        conditions = data.frame(
            study = "s1",
            context = c("c1", "c2"),
            trait = "t1",
            stringsAsFactors = FALSE
        ),
        Z = Z,
        ldReference = NULL,
        N = c(100, 100)
    )
    seen <- NULL
    # The split reads the fitter's formals, so the stand-in keeps them.
    fitter <- function() NULL
    formals(fitter) <- formals(pecotmr::mrmashRssWeights)
    body(fitter) <- quote({
        seen <<- list(
            fitRetention = fitRetention,
            canonicalPriorMatrices = canonicalPriorMatrices,
            methodArgs = methodArgs
        )
        NULL
    })
    local_mocked_bindings(
        mrmashRssWeights = fitter,
        .package = "pecotmr"
    )
    pecotmr:::.jointMrmashRssWeights(
        group,
        list(fitRetention = "full"),
        list(
            methodArgs = list(
                mrmash = list(max_iter = 5, canonicalPriorMatrices = FALSE)
            )
        )
    )
    expect_equal(seen$fitRetention, "full")
    expect_false(seen$canonicalPriorMatrices)
    expect_equal(seen$methodArgs$max_iter, 5)
})


# ---- cross-validation-only joint fits ---------------------------------------

.je_cvOnlyPipe <- function() {
    new(
        "FmJointPipeline",
        config = list(
            coverage = 0.95,
            crossValidationParam = list(
                folds = 2,
                fitFullData = FALSE
            )
        )
    )
}

# A .fmWeightsCv() stand-in returning one prediction column and one
# performance row per condition, in the shape the per-condition slicer reads.
.je_cannedCv <- function(token, nCond) {
    force(token)
    force(nCond)
    function(X, Y, tokens, ...) {
        list(
            samplePartition = data.frame(
                Sample = rownames(X),
                Fold = rep(1:2, length.out = nrow(X))
            ),
            prediction = set_names(
                list(matrix(0, nrow(X), nCond)),
                str_c(token, "_predicted")
            ),
            performance = set_names(
                list(matrix(0, nCond, 2L)),
                str_c(token, "_performance")
            ),
            foldFits = NULL
        )
    }
}

.je_isCvOnly <- function(e) {
    length(pecotmr:::.fmrPartsVariantIds(e)) == 0L &&
        is.null(pecotmr:::.fmrPartsSusieFit(e)) &&
        !is.null(cvResult(e))
}

test_that("fitJointGroup(Individual, Fm): CV-only mvsusie fits no full data", {
    set.seed(30)
    local_mocked_bindings(
        create_mixture_prior = function(...) "PRIOR",
        .package = "mvsusieR"
    )
    local_mocked_bindings(
        fitMvsusie = function(...) stop("the full-data fit ran"),
        .fmPostprocessOne = function(...) stop("the full-data fit ran"),
        .fmWeightsCv = .je_cannedCv("mvsusie", 2L),
        .package = "pecotmr"
    )
    entries <- pecotmr:::fitJointGroup(
        .je_mkGroup("G1"),
        .je_cvOnlyPipe(),
        "mvsusie",
        list()
    )
    expect_length(entries, 2L)
    expect_true(all(map_lgl(entries, .je_isCvOnly)))
})

test_that("fitJointGroup(Individual, Fm): CV-only fsusie fits no full data", {
    set.seed(31)
    n <- 8L
    grp <- new(
        "IndividualJointGroup",
        conditions = data.frame(
            study = "S",
            context = "brain",
            trait = c("G1", "G2"),
            stringsAsFactors = FALSE
        ),
        X = matrix(
            rnorm(n * 2),
            n,
            2,
            dimnames = list(
                paste0("s", seq_len(n)),
                c("chr1:100:A:G", "chr1:200:A:G")
            )
        ),
        Y = matrix(
            rnorm(n * 2),
            n,
            2,
            dimnames = list(paste0("s", seq_len(n)), c("G1", "G2"))
        ),
        traitPos = c(100, 200)
    )
    local_mocked_bindings(
        fitFsusie = function(...) stop("the full-data fit ran"),
        .fmPostprocessOne = function(...) stop("the full-data fit ran"),
        .fmWeightsCv = .je_cannedCv("fsusie", 1L),
        .package = "pecotmr"
    )
    entries <- pecotmr:::fitJointGroup(grp, .je_cvOnlyPipe(), "fsusie", list())
    expect_length(entries, 1L)
    # Without a fit there is no trait-position record to hang on it either.
    expect_true(.je_isCvOnly(entries[[1L]]))
})

test_that(".jointGroupSelect drops pairs a per-context traitId leaves out", {
    cond <- data.frame(study = "A", context = c("brain", "liver"), trait = "g1")
    X <- matrix(0, 4, 1, dimnames = list(paste0("s", 1:4), "chr1:100:A:G"))
    Y <- matrix(0, 4, 2, dimnames = list(paste0("s", 1:4), NULL))
    g <- new("IndividualJointGroup", conditions = cond, X = X, Y = Y)
    # g1 is chosen for brain; liver is named too, with another trait.
    kept <- pecotmr:::.jointGroupSelect(
        g,
        list(A = list(brain = "g1", liver = "g2"))
    )
    expect_equal(pecotmr:::.jgConditions(kept)$context, "brain")
    # A context the selection does not name keeps all of its traits.
    expect_identical(
        pecotmr:::.jointGroupSelect(g, list(A = list(brain = "g1"))),
        g
    )
    expect_identical(pecotmr:::.jointGroupSelect(g, NULL), g)
    expect_null(pecotmr:::.jointGroupSelect(
        g,
        list(A = list(brain = "g2", liver = "g2"))
    ))
})

# ===========================================================================
# A summary-statistics joint group reads one LD matrix
# ===========================================================================

# Two QtlSumStats rows (contexts c1, c2 of one study and trait) over the same
# five variants, each on the LD reference given for it.
.je_twoRowSs <- function(refs) {
    gr <- GenomicRanges::GRanges(
        "chr1",
        IRanges::IRanges(100L * (1:5), width = 1L)
    )
    S4Vectors::mcols(gr) <- S4Vectors::DataFrame(
        SNP = sprintf("chr1:%d:A:G", 100L * (1:5)),
        A1 = "A",
        A2 = "G",
        Z = seq_len(5) / 10,
        N = 100L
    )
    QtlSumStats(
        studyName = c("S", "S"),
        context = c("c1", "c2"),
        trait = c("t1", "t1"),
        entry = list(gr, gr),
        genome = "hg19",
        ldReference = refs,
        qcOptions = list(step1 = "ok")
    )
}

# An LdMatrix over those five variants.
.je_ldm <- function(rho) {
    ids <- sprintf("chr1:%d:A:G", 100L * (1:5))
    LdMatrix(`dimnames<-`(rho^abs(outer(1:5, 1:5, "-")), list(ids, ids)))
}

test_that(".jointRowsLdRef returns the reference a group's rows share", {
    ldm <- .je_ldm(0.2)
    expect_identical(
        pecotmr:::.jointRowsLdRef(.je_twoRowSs(ldm), 1:2, "probe"),
        ldm
    )
})

test_that(".jointRowsLdRef refuses rows on different references", {
    # A joint fit reads one LD matrix for every condition, so fitting these
    # together would put one row against LD it was never harmonized to.
    ss <- .je_twoRowSs(list(.je_ldm(0.2), .je_ldm(0.6)))
    expect_error(
        pecotmr:::.jointRowsLdRef(ss, 1:2, "probe"),
        "probe: a joint fit uses one LD matrix"
    )
    expect_error(
        pecotmr:::.jointRowsLdRef(ss, 1:2, "probe"),
        "S:c1:t1 -> ld1; S:c2:t1 -> ld2"
    )
})

test_that("a cross-context sumstats group refuses rows on two references", {
    ss <- .je_twoRowSs(list(.je_ldm(0.2), .je_ldm(0.6)))
    scope <- list(
        studies = "S",
        contexts = list(S = c("c1", "c2")),
        traits = list(S = "t1")
    )
    expect_error(
        pecotmr:::.enumCrossContextSumstats(ss, scope),
        "jointCrossContext \\(QtlSumStats\\): a joint fit uses one LD"
    )
})

# ---- joint-fit positions ----------------------------------------------------

test_that(".jointIndexOf numbers a joint group's fitted conditions", {
    entries <- list(NULL, "a", "b")
    joint <- list(js = NA_character_, jc = "c1;c2;c3", jt = NA_character_)
    expect_identical(pecotmr:::.jointIndexOf(entries, joint), c(NA, 1L, 2L))
    single <- list(js = NA_character_, jc = NA_character_, jt = NA_character_)
    expect_identical(
        pecotmr:::.jointIndexOf(entries, single),
        rep(NA_integer_, 3L)
    )
})

# One engine record for context `ctx` of a cross-context group.
.je_record <- function(ctx, entry, jointIndex, joint = "c1;c2") {
    list(
        study = "S",
        context = ctx,
        trait = "t1",
        method = "m",
        entry = entry,
        jointStudies = NA_character_,
        jointContexts = joint,
        jointTraits = NA_character_,
        traitPos = NULL,
        region = NULL,
        ldReference = NULL,
        jointIndex = jointIndex
    )
}

test_that("a joint fit's rows record their position in it", {
    fm <- .sc_makeFineMappingRow(3)
    res <- pecotmr:::.buildJointResult(
        QtlFineMappingResult,
        list(.je_record("c1", fm, 1L), .je_record("c2", fm, 2L))
    )
    expect_identical(S4Vectors::mcols(res)$jointIndex, c(1L, 2L))
    tw <- TwasWeightsRow("chr1:100:A:G", 0.1)
    res <- pecotmr:::.buildJointResult(
        TwasWeights,
        list(.je_record("c1", tw, 1L), .je_record("c2", tw, 2L))
    )
    expect_identical(
        as.list(S4Vectors::mcols(res)$jointIndex),
        list(1L, 2L)
    )
    # Rows from no joint fit record none.
    plain <- pecotmr:::.buildJointResult(
        QtlFineMappingResult,
        list(.je_record("c1", fm, NA_integer_, joint = NA_character_))
    )
    expect_false(is_in("jointIndex", colnames(S4Vectors::mcols(plain))))
})

test_that(".enumComposedIndividualGroup needs two samples both sides share", {
    X <- matrix(1, 1L, 1L, dimnames = list("s1", "v1"))
    planned <- list(
        YresList = list(c1 = matrix(1, 1L, 1L, dimnames = list("s1", "t1"))),
        tuples = NULL
    )
    expect_null(pecotmr:::.enumComposedIndividualGroup("study", planned, X))
})

test_that(".deferTopPc plans nothing when the traits give no scores", {
    local_mocked_bindings(
        .enumContextTraits = function(cx, data, scope, studyName) c("a", "b"),
        .fmResidPheno = function(...) NULL,
        .package = "pecotmr"
    )
    expect_null(
        pecotmr:::.deferTopPc("brain", NULL, NULL, list(), "study", NULL)
    )
})

test_that(".jointRetainX asks only a method that can hold X", {
    retain <- pecotmr:::.jointRetainX
    expect_true(retain(list(retainX = TRUE), "lasso"))
    expect_false(retain(list(retainX = FALSE), "lasso"))
    # The sumstats joint record carries no such setting.
    expect_false(retain(list(), "lasso"))
    # A fine-mapping token's rows keep no fit.
    expect_false(retain(list(retainX = TRUE), "susie"))
    # Beside a method that holds X, one that has none is not asked.
    expect_false(retain(list(retainX = TRUE), "bayesR"))
})

# ---- cross-study pattern on individual-level studies (block-missing Y) -----

# One study's piece of a cross-study group: residualized genotypes on `ids`,
# its phenotype, and its allele frequencies.
.je_xsPiece <- function(study, samples, ids, af, seed) {
    withr::local_seed(seed)
    X <- matrix(
        rnorm(length(samples) * length(ids)),
        length(samples),
        length(ids),
        dimnames = list(samples, ids)
    )
    list(
        study = study,
        X = X,
        af = af,
        Y = matrix(
            rnorm(length(samples)),
            ncol = 1L,
            dimnames = list(samples, "t1")
        )
    )
}

test_that(".xsStack matches the studies' variants by allele", {
    # B spells chr1:100 with its alleles the other way round, lacks chr1:200,
    # and adds chr1:150, which lands in genomic order.
    a <- .je_xsPiece(
        "A",
        c("a1", "a2", "a3"),
        c("chr1:100:A:G", "chr1:200:C:T"),
        c(0.1, 0.2),
        1L
    )
    b <- .je_xsPiece(
        "B",
        c("b1", "b2"),
        c("chr1:100:G:A", "chr1:150:A:C"),
        c(0.3, 0.4),
        2L
    )
    s <- pecotmr:::.xsStack(list(a, b))
    ids <- c("chr1:100:A:G", "chr1:150:A:C", "chr1:200:C:T")
    expect_equal(colnames(s$X), ids)
    expect_equal(rownames(s$X), c("a1", "a2", "a3", "b1", "b2"))
    expect_equal(unname(s$X[c("a1", "a2", "a3"), ids[c(1L, 3L)]]), unname(a$X))
    expect_equal(unname(s$X[c("a1", "a2", "a3"), ids[[2L]]]), rep(0, 3L))
    # B's swapped spelling is negated into A's frame; what it lacks is zero.
    expect_equal(unname(s$X[c("b1", "b2"), ids[[1L]]]), -unname(b$X[, 1L]))
    expect_equal(unname(s$X[c("b1", "b2"), ids[[2L]]]), unname(b$X[, 2L]))
    expect_equal(unname(s$X[c("b1", "b2"), ids[[3L]]]), rep(0, 2L))
    # Each study's phenotype on its own rows only.
    expect_equal(colnames(s$Y), c("A", "B"))
    expect_equal(unname(s$Y[c("a1", "a2", "a3"), "A"]), unname(a$Y[, 1L]))
    expect_true(all(is.na(s$Y[c("a1", "a2", "a3"), "B"])))
    expect_true(all(is.na(s$Y[c("b1", "b2"), "A"])))
    # Frequencies complemented where flipped, NA where absent.
    expect_equal(dimnames(s$af), list(ids, c("A", "B")))
    expect_equal(unname(s$af[, "A"]), c(0.1, NA, 0.2))
    expect_equal(unname(s$af[, "B"]), c(0.7, 0.4, NA))
})

test_that(".xsRequireDisjointSamples refuses studies sharing samples", {
    plan <- function(study, samples) {
        list(
            study = study,
            Y = matrix(0, length(samples), 1L, dimnames = list(samples, "t1"))
        )
    }
    expect_null(pecotmr:::.xsRequireDisjointSamples(
        list(plan("A", c("s1", "s2")), plan("B", c("s3", "s4"))),
        "context 'brain', trait 'g1'"
    ))
    expect_error(
        pecotmr:::.xsRequireDisjointSamples(
            list(plan("A", c("s1", "s2")), plan("B", c("s2", "s3"))),
            "context 'brain', trait 'g1'"
        ),
        "fitted for context 'brain', trait 'g1' share 1 sample"
    )
})

test_that(".xsStack stacks each study's conditions on its own rows", {
    a <- .je_xsPiece(
        "A",
        c("a1", "a2", "a3"),
        c("chr1:100:A:G", "chr1:200:C:T"),
        c(0.1, 0.2),
        1L
    )
    b <- .je_xsPiece("B", c("b1", "b2"), "chr1:100:A:G", 0.3, 2L)
    # A holds two conditions, B one.
    a$Y <- cbind(a$Y, a$Y[, 1L] + 1)
    a$labels <- c("A:brain", "A:liver")
    b$labels <- "B:brain"
    s <- pecotmr:::.xsStack(list(a, b))
    labels <- c("A:brain", "A:liver", "B:brain")
    expect_equal(colnames(s$Y), labels)
    expect_equal(
        unname(s$Y[c("a1", "a2", "a3"), labels[1:2]]),
        unname(a$Y)
    )
    expect_true(all(is.na(s$Y[c("a1", "a2", "a3"), "B:brain"])))
    expect_true(all(is.na(s$Y[c("b1", "b2"), labels[1:2]])))
    expect_equal(unname(s$Y[c("b1", "b2"), "B:brain"]), unname(b$Y[, 1L]))
    # Each condition carries its study's frequencies.
    expect_equal(colnames(s$af), labels)
    expect_equal(s$af[, "A:brain"], s$af[, "A:liver"])
    expect_equal(unname(s$af[, "B:brain"]), c(0.3, NA))
})

test_that("a composed spec with the study groups by the axes it leaves out", {
    expect_equal(pecotmr:::.jointSpecPattern("study"), "study")
    expect_equal(
        pecotmr:::.jointSpecPattern(c("context", "trait")),
        "composed"
    )
    expect_equal(
        pecotmr:::.jointSpecPattern(c("study", "context")),
        "composedStudy"
    )
    # Summary statistics take a composed spec with the study as any other
    # composed spec. The cells are compared with each other: each holds the
    # function it was built with, which covr's instrumented namespace copy is
    # not.
    expect_identical(
        pecotmr:::.jcEnumerate(
            pecotmr:::.lookupJointCell("composedStudy", "sumstats")
        ),
        pecotmr:::.jcEnumerate(
            pecotmr:::.lookupJointCell("composed", "sumstats")
        )
    )
    tuples <- tibble::tibble(
        study = c("A", "A", "B"),
        context = c("brain", "liver", "brain"),
        trait = "g"
    )
    # Conditions are labelled by the joined axes, in study, context, trait
    # order.
    expect_equal(
        pecotmr:::.xsConditionLabels(tuples, c("context", "study")),
        c("A:brain", "A:liver", "B:brain")
    )
    expect_equal(
        pecotmr:::.xsConditionLabels(tuples, c("study", "context", "trait")),
        c("A:brain:g", "A:liver:g", "B:brain:g")
    )
    expect_equal(
        pecotmr:::.xsGroupDescription(tuples, c("study", "context")),
        "trait 'g'"
    )
    expect_equal(
        pecotmr:::.xsGroupDescription(tuples, c("study", "context", "trait")),
        "every (context, trait)"
    )
})

test_that("a composed spec with the study defers one self-reading group", {
    data <- .fm_disjointTwoContextStudies()
    spec <- list(axes = c("study", "context"), scope = NULL)
    scope <- pecotmr:::.jointSpecScope(
        spec,
        data,
        "individual",
        NULL,
        NULL,
        NULL
    )
    # Called directly: reached through the dispatch table, covr cannot see it.
    enumerate <- function(axes, scope) {
        pecotmr:::.enumComposedCrossStudyIndividual(
            data,
            scope,
            list(axes = axes, cisWindow = 50000L)
        )
    }
    units <- enumerate(spec$axes, scope)
    expect_length(units, 1L)
    expect_true(units[[1L]]$readsOwn)
    conds <- pecotmr:::.xsUnitConditions(units[[1L]])
    expect_equal(conds$study, c("study1", "study1", "study2", "study2"))
    expect_equal(conds$context, c("brain", "liver", "brain", "liver"))
    # Joining every axis leaves one group of every condition.
    expect_length(enumerate(c("study", "context", "trait"), scope), 1L)
    # A scope with no tuples has no group.
    expect_identical(
        enumerate(spec$axes, list_assign(scope, studies = character(0))),
        list()
    )
})

test_that("a composed spec with the study takes each study's own reference", {
    ids <- sprintf("chr1:%d:A:G", 100L * (1:5))
    gr <- GenomicRanges::GRanges(
        "chr1",
        IRanges::IRanges(100L * (1:5), width = 1L)
    )
    S4Vectors::mcols(gr) <- S4Vectors::DataFrame(
        SNP = ids,
        A1 = "A",
        A2 = "G",
        Z = c(6, 5.5, 1, 0.5, 0.2),
        N = 1000L
    )
    ldm <- function(rho) {
        LdMatrix(`dimnames<-`(rho^abs(outer(1:5, 1:5, "-")), list(ids, ids)))
    }
    # Two studies with two contexts each; the second lacks the last variant.
    sumStats <- function(refs) {
        QtlSumStats(
            studyName = c("S1", "S1", "S2", "S2"),
            context = c("c1", "c2", "c1", "c2"),
            trait = rep("t1", 4L),
            entry = list(gr, gr, gr[1:4], gr[1:4]),
            genome = "hg19",
            ldReference = refs,
            qcOptions = list(step1 = "ok")
        )
    }
    spec <- list(axes = c("study", "context"), scope = NULL)
    enumerate <- function(data) {
        pecotmr:::.enumComposedSumstats(
            data,
            pecotmr:::.jointSpecScope(spec, data, "sumstats", NULL, NULL, NULL),
            list(axes = spec$axes)
        )
    }
    groups <- enumerate(sumStats(list(ldm(0.1), ldm(0.1), ldm(0.6), ldm(0.6))))
    expect_length(groups, 1L)
    refs <- pecotmr:::.jgLdRef(groups[[1L]])
    expect_length(refs, 4L)
    expect_identical(refs[[1L]], refs[[2L]])
    expect_false(identical(refs[[1L]], refs[[3L]]))
    z <- pecotmr:::.jgZ(groups[[1L]])
    expect_equal(dim(z), c(5L, 4L))
    expect_true(all(is.na(z[5L, 3:4])))
    # A study's own contexts on two references share no sample frame.
    expect_error(
        enumerate(sumStats(list(ldm(0.1), ldm(0.3), ldm(0.6), ldm(0.6)))),
        "a joint fit uses one LD matrix"
    )
})

test_that("a composed cross-study group needs two conditions with data", {
    tuples <- tibble::tibble(study = "A", context = "brain", trait = "g")
    # A study whose samples observe its tuples fewer than twice gives no plan,
    # nor, under completeSamples, one whose samples observe them all together
    # fewer than twice.
    expect_null(pecotmr:::.xsComposedPlanOf(
        "A",
        NULL,
        tuples,
        matrix(c(1, NA, NA, NA), 2L, 2L),
        list(axes = c("study", "context"))
    ))
    expect_null(pecotmr:::.xsComposedPlanOf(
        "A",
        NULL,
        tuples,
        matrix(c(1, NA, 2, 3), 2L, 2L),
        list(axes = c("study", "context"), completeSamples = TRUE)
    ))
    # A study whose tuples have no phenotype gives no plan.
    local_mocked_bindings(
        .fmResidPheno = function(...) {
            matrix(1, 2L, 1L, dimnames = list(c("a1", "a2"), "other"))
        }
    )
    expect_null(pecotmr:::.xsComposedStudyPlan(
        "A",
        tuples,
        list(A = NULL),
        list(axes = c("study", "context")),
        NULL
    ))
    # One condition, planned or read, is no group.
    one <- list(Y = matrix(1, 2L, 1L, dimnames = list(c("a1", "a2"), "x")))
    local_mocked_bindings(.xsComposedStudyPlan = function(...) one)
    expect_null(pecotmr:::.deferComposedCrossStudy(
        "g",
        tuples,
        "g",
        list(),
        list(axes = c("study", "context")),
        NULL
    ))
    local_mocked_bindings(.xsStudyPiece = function(plan, args) one)
    expect_null(pecotmr:::.enumComposedCrossStudyGroupFor(
        "g",
        list(one),
        list()
    ))
})

test_that("a cross-study group carries one frequency column per condition", {
    X <- matrix(0, 2L, 3L, dimnames = list(c("s1", "s2"), c("v1", "v2", "v3")))
    Y <- cbind(A = c(1, NA), B = c(NA, 1))
    cond <- tibble::tibble(study = c("A", "B"), context = "c", trait = "t")
    af <- matrix(0.5, 3L, 2L)
    g <- new("IndividualJointGroup", conditions = cond, X = X, Y = Y, af = af)
    expect_identical(pecotmr:::.jointAfForGroup(g, NULL), af)
    expect_error(
        new(
            "IndividualJointGroup",
            conditions = cond,
            X = X,
            Y = Y,
            af = matrix(0.5, 2L, 2L)
        ),
        "one row per variant"
    )
})

test_that("a joint fit reads each condition on the samples observing it", {
    X <- matrix(
        seq_len(8),
        4L,
        2L,
        dimnames = list(c("a1", "a2", "b1", "b2"), c("v1", "v2"))
    )
    Y <- `rownames<-`(
        cbind(A = c(1, 2, NA, NA), B = c(NA, NA, 3, 4)),
        rownames(X)
    )
    expect_equal(rownames(pecotmr:::.jointConditionX(X, Y, 2L)), c("b1", "b2"))
    full <- cbind(A = 1:4, B = 4:1)
    expect_identical(pecotmr:::.jointConditionX(X, full, 1L), X)
    # A study the screen dropped leaves rows observing nothing, which go.
    kept <- pecotmr:::.jointMvFitRows(X, Y[, "A", drop = FALSE])
    expect_equal(rownames(kept$X), c("a1", "a2"))
    expect_equal(rownames(kept$Y), c("a1", "a2"))
    expect_identical(pecotmr:::.jointMvFitRows(X, full)$X, X)
})

test_that("joint mvsusie fits per-SD effects on residualizer-scaled data", {
    seeded <- list(mvsusie = list(L = 10L, L_greedy = NULL))
    out <- pecotmr:::.jointMvMethodArgs(list(methodArgs = seeded), "mvsusie")
    expect_false(out$mvsusie$standardize)
    expect_equal(out$mvsusie$L, 10L)
    # The user's own choice wins, and unscaled residuals keep mvsusieR's.
    own <- list(mvsusie = list(standardize = TRUE))
    expect_identical(
        pecotmr:::.jointMvMethodArgs(list(methodArgs = own), "mvsusie"),
        own
    )
    raw <- list(
        methodArgs = seeded,
        residualizationParam = ResidualizationParam(scaleResiduals = FALSE)
    )
    expect_identical(pecotmr:::.jointMvMethodArgs(raw, "mvsusie"), seeded)
})

test_that("a mr.mash prior is taken only when it covers the conditions", {
    U <- matrix(1, 2L, 2L, dimnames = list(c("brain", "liver"), NULL))
    overContexts <- list(dataDrivenPriorMatrices = list(U = list(u = U)))
    expect_true(pecotmr:::.fmMrmashFitCovers(overContexts, "brain"))
    expect_false(pecotmr:::.fmMrmashFitCovers(overContexts, c("A", "B")))
    # Unnamed conditions, or none asked for, are taken as they are.
    expect_true(pecotmr:::.fmMrmashFitCovers(overContexts, NULL))
    expect_true(pecotmr:::.fmMrmashFitCovers(list(V = diag(2)), c("A", "B")))
    expect_false(pecotmr:::.fmMrmashCvCovers(NULL, "brain"))
    cv <- list(foldFits = list(fold_1 = overContexts))
    expect_true(pecotmr:::.fmMrmashCvCovers(cv, "brain"))
    expect_false(pecotmr:::.fmMrmashCvCovers(cv, c("A", "B")))
})

test_that("a variant a study lacks carries no evidence for that study", {
    # Two studies on disjoint samples; the effect variant v1 is in both, v3
    # only in A. B's per-outcome evidence for v3 must be nil.
    withr::local_seed(11L)
    ids <- sprintf("chr1:%d:A:G", c(100L, 200L, 300L))
    nA <- 150L
    nB <- 120L
    XA <- scale(matrix(rbinom(nA * 3L, 2L, 0.4), nA, 3L))
    XB <- scale(matrix(rbinom(nB * 2L, 2L, 0.4), nB, 2L))
    yA <- scale(XA[, 1L] * 0.6 + rnorm(nA))
    yB <- scale(XB[, 1L] * 0.6 + rnorm(nB))
    piece <- function(study, X, y, vids) {
        samples <- str_c(study, seq_len(nrow(X)))
        list(
            study = study,
            X = `dimnames<-`(X, list(samples, vids)),
            af = rep(0.4, length(vids)),
            Y = matrix(y, ncol = 1L, dimnames = list(samples, "t1"))
        )
    }
    s <- pecotmr:::.xsStack(list(
        piece("A", XA, yA, ids),
        piece("B", XB, yB, ids[1:2])
    ))
    # The variant B lacks has a singular per-variant matrix there, which
    # mvsusieR 0.3.0 inverts by SVD, warning that it does.
    fit <- suppressWarnings(fitMvsusie(
        s$X,
        s$Y,
        prior_variance = buildMvsusieMixturePrior(conditionNames = c("A", "B")),
        L = 2L,
        methodArgs = MvsusieOptions(standardize = FALSE, verbose = FALSE)
    ))
    expect_gt(fit$pip[[1L]], 0.9)
    # B has no data at v3, so no effect finds evidence for it there:
    # mvsusieR reports its per-outcome log Bayes factor as 0 up to the very
    # large variance standing in for no data (0.3.0: NaN, 0 / 0, where the
    # column is all zero in B's rows).
    lbfB <- fit$lbf_variable_outcome[, 3L, 2L]
    expect_true(all(is.nan(lbfB) | abs(lbfB) < 1e-4))
    expect_false(anyNA(fit$pip))
    # The per-study effect of the variant B lacks is nil in B: fitMvsusie()
    # sets it to 0 where mvsusieR gives the prior's prediction from A.
    expect_equal(unname(coef(fit)[4L, 2L]), 0, tolerance = 1e-8)
    expect_false("package:susieR" %in% search())
})

test_that("a univariate method on a group across studies is fitted coupled", {
    across <- tibble(study = c("s1", "s2"), context = "brain", trait = "g")
    within <- tibble(study = "s1", context = c("brain", "liver"), trait = "g")
    cfg <- list(coupling = list(study = c(0.1, 1)))
    mode <- function(token, cond, cfg, path = "individual") {
        pecotmr:::.jointTwasGroupMode(token, cond, cfg, path)
    }
    expect_equal(mode("enet", across, cfg), "coupled")
    ma <- pecotmr:::.jointTwasCoupled(list(alpha = 0.3), "enet", cfg, across)
    expect_equal(attr(ma, "impl"), ".enetCoupledWeights")
    expect_equal(ma$alpha, 0.3)
    expect_equal(ma$coupling$grids, list(study = c(0.1, 1)))
    expect_equal(ma$coupling$pairs[1L, 2L], "study")
    # One condition, a group along no coupled axis, or a run coupling
    # nothing: its own fit.
    expect_null(mode("lasso", across[1L, ], cfg))
    expect_null(mode("lasso", within, cfg))
    expect_null(mode("lasso", across, list()))
    # MCP is coupled on either path, and contexts when the run couples them.
    expect_equal(mode("mcp", across, cfg), "coupled")
    expect_equal(mode("mcp", across, cfg, "sumstat"), "coupled")
    byContext <- list(coupling = list(context = 1))
    expect_equal(mode("lasso", within, byContext), "coupled")
    expect_equal(mode("lasso", within, byContext, "sumstat"), "coupled")
})

test_that("a group's layout is how its conditions share samples", {
    layout <- function(study) {
        pecotmr:::.jointLayout(tibble(study = study, context = "c"))
    }
    expect_equal(layout("s1"), "single")
    expect_equal(layout(c("s1", "s1")), "shared")
    expect_equal(layout(c("s1", "s2")), "disjoint")
    expect_equal(layout(c("s1", "s1", "s2")), "mixed")
    expect_equal(pecotmr:::.jointSpecLayout(c("context", "trait")), "shared")
    expect_equal(pecotmr:::.jointSpecLayout("study"), "disjoint")
    expect_equal(pecotmr:::.jointSpecLayout(c("study", "context")), "mixed")
})

test_that("every input class routes its joint methods by group layout", {
    marker <- new(
        "TwasJointPipeline",
        config = list(
            coupling = list(study = c(0.1, 1)),
            multitraitTokens = "bayesC",
            ensembleParam = list(stackTokens = c("lasso", "bayesA"))
        )
    )
    cfg <- pecotmr:::.jpConfig(marker)
    tokens <- c("lasso", "mrmash", "bayesC", "mvsusie", "bayesA", "mcp")
    route <- function(path, axes, dataForm = "individual") {
        pecotmr:::.jointSpecTokens(
            pecotmr:::.twasJointCandidates(tokens, path, cfg),
            axes,
            marker,
            dataForm
        )
    }
    expect_setequal(
        pecotmr:::.twasJointCandidates(tokens, "individual", cfg),
        tokens
    )
    # Within a study: the joint methods and BGLR's Multitrait().
    expect_setequal(
        route("individual", "context"),
        c("mrmash", "bayesC", "mvsusie")
    )
    # Across studies: mvsusie is read off its fits elsewhere; the coupled,
    # stacked and BGLR fits join mr.mash.
    expect_setequal(
        route("individual", "study"),
        c("lasso", "mrmash", "bayesC", "bayesA", "mcp")
    )
    # Several conditions per study: mr.mash, BGLR's Multitrait() and the
    # coupled fits.
    expect_setequal(
        route("individual", c("study", "context")),
        c("mrmash", "bayesC", "lasso", "mcp")
    )
    # Summary statistics: no BGLR; mcp coupled; mvsusie on every layout.
    expect_setequal(
        route("sumstat", "study", "sumstats"),
        c("lasso", "mrmash", "mvsusie", "bayesA", "mcp")
    )
    expect_setequal(
        route("sumstat", c("study", "context"), "sumstats"),
        c("mrmash", "mvsusie", "lasso", "mcp")
    )
    # Fine-mapping fits every method it is handed.
    fm <- new("FmJointPipeline", config = list())
    expect_identical(
        pecotmr:::.jointSpecTokens(tokens, "study", fm, "individual"),
        tokens
    )
})

test_that("a method with a group penalty fits the layouts its engine takes", {
    tokens <- c("lasso", "enet", "mcp", "scad", "l0learn", "ridge", "bayesC")
    engines <- pecotmr:::.twasRunEngines(
        tokens,
        c(mcp = "grpreg", l0learn = "abess")
    )
    # Only the engines `backend` names; the rest take their defaults.
    expect_named(engines, c("mcp", "l0learn"))
    expect_equal(engines$mcp, "grpreg")
    expect_equal(engines$l0learn, "abess")
    # A choice for the summary-statistics path alone leaves the default.
    expect_null(
        pecotmr:::.twasRunEngines("lasso", c(lasso = "bigsnpr"))$lasso
    )
    # With no engine named, a group fit takes the first engine with a group
    # penalty: glmnet for the lasso, grpreg for SCAD.
    expect_equal(pecotmr:::.twasGroupEngine("lasso", list()), "glmnet")
    expect_equal(pecotmr:::.twasGroupEngine("scad", list()), "grpreg")
    expect_equal(
        pecotmr:::.twasGroupEngine(
            "scad",
            list(engines = list(scad = "ncvreg"))
        ),
        "ncvreg"
    )
    cfg <- list(engines = engines, coupling = list(study = c(0.1, 1)))
    expect_equal(pecotmr:::.twasGroupedLayouts("lasso", cfg), "shared")
    expect_setequal(
        pecotmr:::.twasGroupedLayouts("mcp", cfg),
        c("shared", "disjoint", "mixed")
    )
    expect_setequal(
        pecotmr:::.twasGroupedLayouts("scad", cfg),
        c("shared", "disjoint", "mixed")
    )
    onNcvreg <- list(engines = list(scad = "ncvreg"))
    expect_null(pecotmr:::.twasGroupedLayouts("scad", onNcvreg))
    # Ridge fits each condition at one lambda, on any layout.
    expect_setequal(
        pecotmr:::.twasGroupedLayouts("ridge", cfg),
        c("shared", "disjoint", "mixed")
    )
    expect_null(pecotmr:::.twasGroupedLayouts("bayesC", cfg))
    expect_setequal(
        pecotmr:::.twasGroupedTokens(tokens, c(l0learn = "abess")),
        c("lasso", "enet", "mcp", "scad", "l0learn", "ridge")
    )
    mode <- function(token, cond, settings = cfg) {
        pecotmr:::.jointTwasGroupMode(token, cond, settings, "individual")
    }
    shared <- data.frame(study = "s", context = c("a", "b"), trait = "t")
    disjoint <- data.frame(study = c("s1", "s2"), context = "a", trait = "t")
    mixed <- data.frame(
        study = c("s1", "s1", "s2"),
        context = c("a", "b", "a"),
        trait = "t"
    )
    # Within a study, every method whose engine has a group penalty.
    expect_equal(mode("lasso", shared), "grouped")
    expect_equal(mode("mcp", shared), "grouped")
    expect_equal(mode("scad", shared), "grouped")
    expect_null(mode("scad", shared, onNcvreg))
    # Across coupled studies every method is coupled, on any engine...
    expect_equal(mode("lasso", disjoint), "coupled")
    expect_equal(mode("l0learn", disjoint), "coupled")
    expect_equal(mode("mcp", disjoint), "coupled")
    expect_equal(mode("scad", mixed), "coupled")
    expect_equal(mode("lasso", mixed), "coupled")
    # ...and uncoupled, those whose engine has a group penalty there.
    uncoupled <- list(engines = engines)
    expect_equal(mode("mcp", disjoint, uncoupled), "grouped")
    expect_equal(mode("l0learn", mixed, uncoupled), "grouped")
    expect_equal(mode("ridge", disjoint, uncoupled), "grouped")
    expect_null(mode("lasso", disjoint, uncoupled))
    expect_equal(mode("scad", disjoint, uncoupled), "grouped")
    expect_null(mode("scad", disjoint, onNcvreg))
    # Nor do summary statistics take a group penalty.
    expect_false(is_in(
        "grouped",
        pecotmr:::.twasJointModes("mcp", "sumstat", cfg)
    ))
    # A group's arguments name the method's implementation of the fit and
    # the engine it runs on; a method with one engine names none.
    grouped <- pecotmr:::.jointTwasGrouped(
        list(),
        "mcp",
        list(engines = list())
    )
    expect_equal(attr(grouped, "impl"), ".mcpGroupedWeights")
    expect_equal(grouped$backend, "grpreg")
    ridge <- pecotmr:::.jointTwasGrouped(
        list(),
        "ridge",
        list(engines = list())
    )
    expect_equal(attr(ridge, "impl"), ".ridgeGroupedWeights")
    expect_null(ridge$backend)
})

test_that("a group across studies makes rows of its fits, not its stacking", {
    across <- new(
        "SumStatsJointGroup",
        Z = matrix(0, 2L, 2L, dimnames = list(c("v1", "v2"), c("a", "b"))),
        ldReference = NULL,
        N = c(100, 100),
        conditions = data.frame(
            study = c("s1", "s2"),
            context = "c",
            trait = "t"
        )
    )
    marker <- new(
        "TwasJointPipeline",
        config = list(
            coupling = list(study = 1),
            ensembleParam = list(stackTokens = c("lasso", "bayesA"))
        )
    )
    tokens <- c("lasso", "bayesA", "mrmash")
    expect_setequal(
        pecotmr:::.jointRowTokens(tokens, marker, across),
        c("lasso", "mrmash")
    )
    expect_true(pecotmr:::.twasStacksGroup(marker, across, tokens))
    expect_false(pecotmr:::.twasStacksGroup(marker, across, "mrmash"))
    # The ensemble across summary-statistics studies refits the coupled fits.
    entries <- list(lasso = list(), mrmash = list())
    expect_named(
        pecotmr:::.twasCoupledEntries(
            entries,
            across,
            pecotmr:::.jpConfig(marker)
        ),
        "lasso"
    )
})

test_that("joint helpers give nothing where a group has nothing", {
    expect_null(pecotmr:::.jointTwasEntry(1L, NA_integer_, list(), NULL, TRUE))
    expect_null(
        pecotmr:::.jointColEntry(1L, NA_integer_, "v", matrix(1), NULL, list())
    )
    # A fine-mapping method with no fit of the group has no weights.
    expect_null(pecotmr:::.jointTwasRssFit(
        NULL,
        list(),
        list(fittedModels = list()),
        "susie"
    ))
    expect_equal(
        pecotmr:::.twasJointKeyLabel(list(jointStudies = NA_character_)),
        "no joint group"
    )
    cond <- tibble(study = letters[1:5], context = "c", trait = "t")
    expect_match(pecotmr:::.twasConditionsLabel(cond), " and 2 more$")
})

test_that("a fine-mapping fit not over the group's conditions is refused", {
    cond <- tibble(study = c("A", "B"), context = "c", trait = "t")
    local_mocked_bindings(.twasFmConditionRows = function(...) integer(0))
    expect_error(
        pecotmr:::.twasRequireFmGroupFor(
            "mvsusie",
            NULL,
            cond,
            list(jointStudies = "A;B")
        ),
        "it holds none of these conditions"
    )
    local_mocked_bindings(.twasFmTokenRows = function(...) integer(0))
    expect_true(is.na(
        pecotmr:::.twasFmColumnAt(1L, "mvsusie", NULL, cond, NULL)
    ))
})

test_that("a sampler across studies is the one its capabilities name", {
    g <- new(
        "SumStatsJointGroup",
        Z = matrix(0, 2L, 2L, dimnames = list(c("v1", "v2"), c("a", "b"))),
        ldReference = NULL,
        N = c(100, 100),
        conditions = data.frame(
            study = c("s1", "s2"),
            context = "c",
            trait = "t"
        )
    )
    local_mocked_bindings(
        .prsCsCoupledWeights = function(
            stats,
            refs,
            ids,
            user,
            keep,
            label,
            shared
        ) {
            "JointPRS"
        },
        .sdprCoupledWeights = function(
            stats,
            refs,
            ids,
            user,
            keep,
            label,
            shared
        ) {
            "SDPRX"
        },
        .package = "pecotmr"
    )
    fit <- function(token) {
        pecotmr:::.jointCoupledFit(list(), g, list(), list(), token, "none")
    }
    expect_equal(fit("prsCs"), "JointPRS")
    expect_equal(fit("dprGibbs"), "SDPRX")
})

test_that("a MashPrior seeds the samplers and draws their held-out noise", {
    g <- new(
        "SumStatsJointGroup",
        Z = matrix(0, 2L, 2L, dimnames = list(c("v1", "v2"), c("a", "b"))),
        ldReference = NULL,
        N = c(100, 100),
        conditions = data.frame(
            study = c("s1", "s2"),
            context = "c",
            trait = "t"
        )
    )
    U <- matrix(c(1, 0.2, 0.3, 0.2, 1, 0.4, 0.3, 0.4, 1), 3L)
    E <- matrix(c(1, 0.5, 0.6, 0.5, 1, 0.7, 0.6, 0.7, 1), 3L)
    # The prior's conditions in another order, with one the group lacks.
    prior <- list(
        axes = "study",
        scope = list(),
        conditions = data.frame(
            study = c("s3", "s2", "s1"),
            context = "c",
            trait = "t"
        ),
        U = list(all = U),
        w = c(all = 1),
        residualCorrelation = E
    )
    local_mocked_bindings(
        .sdprCoupledWeights = function(
            stats,
            refs,
            ids,
            user,
            keep,
            label,
            shared
        ) {
            shared
        },
        .package = "pecotmr"
    )
    fit <- function(priors) {
        cfg <- list(samplerPriors = priors, residualPriors = priors)
        pecotmr:::.jointCoupledFit(
            list(),
            g,
            cfg,
            list(axes = "study"),
            "dprGibbs",
            "none"
        )
    }
    shared <- fit(list(study = prior))
    expect_equal(shared$seed, list(U = list(all = U[3:2, 3:2]), w = c(all = 1)))
    expect_equal(shared$residual, E[3:2, 3:2])
    # Two priors holding the group give neither; a prior with no residual
    # correlation gives no noise.
    expect_null(fit(list(study = prior, again = prior))$seed)
    expect_null(fit(list(study = prior, again = prior))$residual)
    bare <- list(study = list_assign(prior, residualCorrelation = zap()))
    expect_null(fit(bare)$residual)
})

test_that("fine-mapping folds on samples the data lacks are refused", {
    folds <- data.frame(Sample = str_c("x", 1:7), Fold = 1L)
    expect_error(
        pecotmr:::.jointCheckFmCvSamples(folds, "s1"),
        "7 sample\\(s\\).*x1, x2, x3, x4, x5 \\(and 2 more\\)"
    )
})

test_that("summary statistics fitted across studies take their penalties", {
    expect_identical(
        pecotmr:::.coupledRssSpec("ridge", list()),
        pecotmr:::.rssPenalty("lasso", alpha = 0)
    )
    expect_error(
        pecotmr:::.coupledRssSpec("l0learn", list(penalty = "L0L2")),
        "fits penalty = \"L0\" only"
    )
    expect_identical(
        pecotmr:::.coupledRssSpec("l0learn", list()),
        pecotmr:::.rssPenalty("L0")
    )
    # mcp and scad keep their own gamma and alpha.
    expect_identical(
        pecotmr:::.coupledRssSpec("mcp", list(gamma = 3)),
        pecotmr:::.rssPenalty("MCP", alpha = 1, gamma = 3)
    )
    expect_error(
        pecotmr:::.coupledRssRefuseSelection("ldQuadratic", "x"),
        "does not apply"
    )
})

test_that("a study without the trait or the samples joins no group", {
    data <- .fm_disjointStudies()
    scope <- list(contexts = list(study1 = "brain", study2 = "brain"))
    expect_identical(
        pecotmr:::.xsStudyTraits("study1", "liver", data, scope),
        character(0)
    )
    # Fewer than two samples with the phenotype give no plan.
    local_mocked_bindings(.fmResidPheno = function(...) matrix(1, 1L, 1L))
    expect_null(pecotmr:::.xsStudyPlan(
        "study1",
        "t",
        "brain",
        data,
        list(),
        NULL
    ))
    # One study's plan, or one study's piece, is no group.
    local_mocked_bindings(.xsStudyPlan = function(...) NULL)
    expect_null(pecotmr:::.deferCrossStudy(
        "t",
        "brain",
        list(study1 = "t", study2 = "t"),
        data,
        list(),
        NULL
    ))
    local_mocked_bindings(.xsStudyPiece = function(plan, args) NULL)
    expect_null(pecotmr:::.enumCrossStudyIndividualGroupFor(
        "t",
        "brain",
        list(list(), list()),
        list()
    ))
    expect_null(pecotmr:::.xsPieceOf(
        list(Y = matrix(1, 1L, 1L, dimnames = list("a", NULL))),
        list(X = matrix(1, 2L, 1L, dimnames = list(c("b", "c"), "v")))
    ))
})

test_that("transfers across studies preserve the requested genotype units", {
    ids <- c("chr1:100:A:G", "chr1:200:A:G")
    X <- cbind(rep(c(-1, 0, 1), 2L), rep(c(1, -1, 0), 2L))
    dimnames(X) <- list(paste0("s", seq_len(6L)), ids)
    group <- new(
        "IndividualJointGroup",
        conditions = data.frame(
            study = c("a", "b"),
            context = "c",
            trait = "t"
        ),
        X = X,
        Y = cbind(c(1:3, rep(NA, 3)), c(rep(NA, 3), 1:3)),
        af = matrix(c(0.1, 0.5, 0.5, 0.1), 2L, dimnames = list(ids, NULL))
    )
    transfer <- function(standardized, scale) {
        e <- TwasWeightsRow(
            variantIds = ids,
            weights = c(1, 2),
            weightStandardized = standardized
        )
        ext <- pecotmr:::.twasStackExternalPart(
            "ridge",
            1L,
            2L,
            list(ridge = list(e, NULL)),
            group,
            scale
        )
        as.numeric(ext$weights)
    }
    # The genotype SDs at frequencies 0.1 and 0.5 have ratio 3/5.
    expect_equal(transfer(TRUE, "perSd"), c(1, 2))
    expect_equal(transfer(TRUE, "perAllele"), c(5 / 3, 6 / 5))
    expect_equal(transfer(FALSE, "perAllele"), c(1, 2))
    expect_equal(transfer(FALSE, "perSd"), c(3 / 5, 10 / 3))
})

test_that("the ensemble across studies leaves out what it cannot stack", {
    expect_null(pecotmr:::.twasRenamePart(NULL, "A/lasso"))
    expect_null(pecotmr:::.twasStackExternalPart(
        "lasso",
        2L,
        1L,
        list(lasso = list(NULL, NULL)),
        NULL,
        "perSd"
    ))
    expect_null(pecotmr:::.twasCoupledStackMethod(
        "lasso",
        1L,
        NULL,
        list(lasso = list(NULL)),
        list(),
        list()
    ))
    alone <- list(list(fitCtx = list(variantIds = c("a", "b")), rows = list()))
    expect_equal(
        dim(pecotmr:::.twasSumstatExternal(1L, NULL, alone, "perSd")),
        c(2L, 0L)
    )
    # A summary-statistics group not stacked across studies has no ensemble
    # here: each study's methods are stacked one tuple at a time.
    expect_identical(
        pecotmr:::.jointEnsembleEntries(
            methods::new("SumStatsJointGroup"),
            list(),
            methods::new("TwasJointPipeline", config = list()),
            list(),
            NULL,
            FALSE
        ),
        list()
    )
    local_mocked_bindings(
        .twasSumstatOwnMethods = function(...) list(),
        .twasSumstatExternal = function(...) matrix(0, 2L, 0L)
    )
    expect_null(pecotmr:::.twasSumstatStackCondition(
        1L,
        NULL,
        list(),
        list(list(fitCtx = list())),
        list(ensembleParam = list()),
        list()
    ))
})

test_that("a study's own fit that fails leaves the stack, with a warning", {
    local_mocked_bindings(fitJointGroup = function(...) stop("boom"))
    res <- tryCatch(
        pecotmr:::.twasStackFit("lasso", NULL, NULL, list()),
        warning = function(w) w
    )
    expect_true(inherits(res, "warning"))
    expect_match(conditionMessage(res), "failed on a study")
    # Past the warning, the study's fit is left out.
    expect_null(suppressWarnings(
        pecotmr:::.twasStackFit("lasso", NULL, NULL, list())
    ))
    local_mocked_bindings(fitJointGroup = function(...) list())
    expect_null(pecotmr:::.twasStackFit("lasso", NULL, NULL, list()))
})

test_that("a summary-statistics stack that weighs nothing gives no entry", {
    local_mocked_bindings(
        .twasSumstatOwnMethods = function(...) list(a = 1, b = 2),
        .twasSumstatExternal = function(...) matrix(0, 2L, 0L),
        .rssLdSource = function(...) list(),
        .ldSourceSize = function(...) 2L,
        .rssMarginalCor = function(...) c(0.1, 0.2),
        .sumstatEnsemble = function(...) NULL
    )
    expect_null(pecotmr:::.twasSumstatStackCondition(
        1L,
        NULL,
        list(),
        list(list(fitCtx = list(stat = list(n = 100)))),
        list(ensembleParam = list()),
        list()
    ))
})

test_that("bayesC and bayesN on BGLR swap in the joint fit on a group", {
    cfg <- list(multitraitTokens = c("bayesC", "bayesN"))
    one <- data.frame(study = "s", context = "brain", trait = "g")
    two <- data.frame(
        study = c("s", "s"),
        context = c("brain", "liver"),
        trait = "g"
    )
    across <- data.frame(study = c("s1", "s2"), context = "brain", trait = "g")
    mixed <- data.frame(
        study = c("s1", "s1", "s2"),
        context = c("brain", "liver", "brain"),
        trait = "g"
    )
    mode <- function(token, cond, cfg) {
        pecotmr:::.jointTwasGroupMode(token, cond, cfg, "individual")
    }
    ma <- list(nIter = 10)
    # One condition, a method not fitted jointly, or a run fitting none so:
    # its own fit.
    expect_null(mode("bayesC", one, cfg))
    expect_null(mode("lasso", two, cfg))
    expect_null(mode("bayesC", two, list()))
    expect_equal(mode("bayesN", two, cfg), "multitrait")
    within <- pecotmr:::.jointTwasMultitrait(ma, "bayesN", two)
    expect_equal(attr(within, "impl"), ".bglrJointWeights")
    expect_equal(within$method, "bayesN")
    expect_equal(within$studies, c("s", "s"))
    # Across studies, and within and across them at once.
    expect_equal(mode("bayesC", across, cfg), "multitrait")
    expect_equal(mode("bayesC", mixed, cfg), "multitrait")
    expect_equal(
        pecotmr:::.jointTwasMultitrait(ma, "bayesC", mixed)$studies,
        c("s1", "s1", "s2")
    )
})

test_that("BGLR's residuals are free within a study and zero across", {
    residuals <- function(studies) {
        as.list(pecotmr:::.bglrStudyResiduals(BglrOptions(), studies))$resCov
    }
    expect_null(residuals(c("s", "s")))
    expect_equal(residuals(c("s1", "s2")), list(type = "DIAG"))
    mixed <- residuals(c("s1", "s1", "s2", "s2"))
    expect_equal(mixed$type, "REC")
    expect_equal(
        mixed$M,
        matrix(
            c(
                FALSE,
                FALSE,
                FALSE,
                FALSE,
                TRUE,
                FALSE,
                FALSE,
                FALSE,
                FALSE,
                FALSE,
                FALSE,
                FALSE,
                FALSE,
                FALSE,
                TRUE,
                FALSE
            ),
            4L,
            byrow = TRUE
        )
    )
    # A diagonal residual asked for stays.
    expect_equal(
        as.list(pecotmr:::.bglrStudyResiduals(
            BglrOptions(resCov = list(type = "DIAG")),
            c("s1", "s1", "s2")
        ))$resCov,
        list(type = "DIAG")
    )
    skip_if_not_installed("BGLR")
    d <- .rrwMulti(n = 60, p = 6, K = 4)
    # Two studies on their own samples, each with two contexts.
    Y <- d$Y
    Y[31:60, 1:2] <- NA
    Y[1:30, 3:4] <- NA
    W <- suppressMessages(suppressWarnings(pecotmr:::.bglrJointWeights(
        d$X,
        Y,
        "bayesN",
        studies = c("s1", "s1", "s2", "s2"),
        nIter = 200,
        nBurnin = 50,
        fitRetention = "full",
        methodArgs = BglrOptions(saveAt = tempfile())
    )))
    expect_equal(dim(W), c(6L, 4L))
    R <- attr(W, "fit")$resCov$R
    expect_equal(R[1:2, 3:4], matrix(0, 2L, 2L))
    expect_true(R[1L, 2L] != 0)
})

test_that("summary statistics' weights carried per allele scale by the SDs", {
    ids <- c("chr22:100:A:G", "chr22:200:C:T", "chr22:300:G:A")
    vars <- data.frame(
        chrom = "chr22",
        pos = c(100L, 200L, 300L),
        SNP = ids,
        A1 = c("G", "T", "A"),
        A2 = c("A", "C", "G")
    )
    ref <- function(af) {
        LdMatrix(diag(3), variants = transform(vars, AF = af), nSamples = 100)
    }
    from <- ref(c(0.1, 0.3, 0.5))
    to <- ref(c(0.2, 0.3, 0.4))
    w <- c(1, 0, 2)
    sdOf <- function(p) sqrt(2 * p * (1 - p))
    expect_equal(
        pecotmr:::.twasSumstatTransfer(w, ids, list(from, to), "perAllele"),
        c(sdOf(0.2) / sdOf(0.1), 0, 2 * sdOf(0.4) / sdOf(0.5))
    )
    expect_identical(
        pecotmr:::.twasSumstatTransfer(w, ids, list(from, to), "perSd"),
        w
    )
    bare <- LdMatrix(diag(3), variants = vars, nSamples = 100)
    expect_error(
        pecotmr:::.twasSumstatTransfer(w, ids, list(bare, to), "perAllele"),
        "needs each study's allele frequencies"
    )
})

test_that("mr.mash's priors are the group's own, in full and per fold", {
    lb <- c("liver", "brain")
    priors <- list(
        context = mashPriorPayload(
            c("brain", "liver"),
            U = list(a = diag(c(1, 2)))
        )
    )
    args <- list(
        axes = "context",
        methodList = list(mrmash_weights = list(), lasso_weights = list()),
        mashPriors = list(full = priors, folds = list(priors, priors))
    )
    cond <- data.frame(study = "s", context = lb, trait = "g")
    out <- pecotmr:::.jointTwasGroupPriors(args, "mrmash", cond, lb)
    want <- list(
        U = list(a = `dimnames<-`(diag(c(2, 1)), list(lb, lb))),
        w = priors$context$w
    )
    expect_equal(out$methodList$mrmash_weights$dataDrivenPriorMatrices, want)
    expect_equal(out$dataDrivenPriorMatricesCv, list(want, want))
    expect_identical(out$methodList$lasso_weights, list())
    # Another method's arguments, or a run's with no MashPrior, stay as they
    # are.
    expect_identical(
        pecotmr:::.jointTwasGroupPriors(args, "lasso", cond, lb),
        args
    )
    noPrior <- list_assign(args, mashPriors = zap())
    expect_identical(
        pecotmr:::.jointTwasGroupPriors(noPrior, "mrmash", cond, lb),
        noPrior
    )
    # Per-fold priors alone leave the full-data arguments without one.
    foldsOnly <- list_assign(args, mashPriors = list(folds = list(priors)))
    out2 <- pecotmr:::.jointTwasGroupPriors(foldsOnly, "mrmash", cond, lb)
    expect_null(out2$methodList$mrmash_weights$dataDrivenPriorMatrices)
    expect_length(out2$dataDrivenPriorMatricesCv, 1L)
})

test_that("a joint group's heritability is each condition's own fit", {
    data(eqtlRegionExample, envir = environment())
    G <- eqtlRegionExample$X
    af <- colMeans(G) / 2
    G <- G[, pmin(af, 1 - af) > 0.05][, 1:100]
    X <- scale(G)
    n <- nrow(X)
    set.seed(3L)
    y <- X %*% matrix(rnorm(200L, sd = 0.1), 100L) + matrix(rnorm(2L * n), n)
    r <- stats::cor(X, y)
    z <- r * sqrt((n - 2) / (1 - r^2))
    ids <- colnames(G)
    R <- stats::cor(G)
    ref <- LdMatrix(`dimnames<-`(R, list(ids, ids)), nSamples = n)
    stat <- list(z = z, n = n, variantNames = ids)
    cond <- list(
        study = c("s", "s"),
        context = c("a", "b"),
        trait = c("g", "g")
    )
    hdl <- pecotmr:::.h2LocalSettings("hdlL")
    h2 <- map_dbl(
        1:2,
        pecotmr:::.jointConditionH2,
        stat = stat,
        cond = cond,
        ld = list(R = R),
        refs = ref,
        spec = list(param = hdl),
        label = "test"
    )
    own <- map_dbl(
        1:2,
        function(k) {
            pecotmr:::.h2SumStatsFit(
                hdl,
                z = z[, k],
                n = rep(n, 100L),
                ld = list(R = R, nSamples = n),
                label = "test",
                ldReference = ref,
                ids = ids
            )$h2
        }
    )
    expect_equal(h2, pmin(pmax(own, 0.001), 0.99))
})

test_that("BayesB and BayesC estimate pi on each training fold", {
    set.seed(4)
    g <- .je_ensGroup(nCond = 1L)
    X <- .jgX(g)
    X[] <- rnorm(length(X))
    y <- .jgY(g)
    folds <- data.frame(Sample = rownames(X), Fold = rep(1:3, length.out = nrow(X)))
    pipe <- new("TwasJointPipeline", config = list(
        crossValidationParam = CrossValidationParam(
            folds = 3, samplePartition = folds, fitFullData = FALSE
        ),
        estimatePi = TRUE, verbose = 0
    ))
    fit <- function(X, y, pi, ...) rep(pi, ncol(X))
    local_mocked_bindings(
        mrashWeights = function(X, y, ...) {
            w <- numeric(ncol(X))
            attr(w, "fit") <- list(pi = stats::plogis(mean(y)))
            w
        },
        bayesBWeights = fit, bayesCWeights = fit, .package = "pecotmr"
    )
    held <- folds$Fold == 1
    for (token in c("bayesB", "bayesC")) {
        predictHeld <- function(Y) {
            group <- new("IndividualJointGroup", conditions = .jgConditions(g), X = X, Y = Y)
            row <- pecotmr:::fitJointGroup(group, pipe, token, list())[[1]]
            cvResult(row)$predictions[rownames(X)[held]]
        }
        expected <- rowSums(X)[held] * (1 - stats::plogis(mean(y[!held, ])))
        expect_equal(predictHeld(y), expected)
        expect_equal(predictHeld(y + 100 * held), expected)
    }
})
