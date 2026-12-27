context("twasWeightsPipeline (S4 dispatch) with mocked weight methods")

# ===========================================================================
# Strategy
# ----------------------------------------------------------------------------
# twasWeightsPipeline on a QtlDataset or a QtlSumStats spends almost all its
# uncovered lines orchestrating: variant/sample selection, residualization,
# CV bookkeeping, ensemble fan-in, and packaging results into a TwasWeights
# collection. The actual weight learners are external and slow. We mock the
# weight functions (lassoWeights / enetWeights / susieWeights, plus the
# RSS-side susieRssWeights / lassosumRssWeights / mrashRssWeights) to return
# zero-valued vectors / matrices so the orchestration runs end-to-end on a
# small fixture.
# ===========================================================================

# ===========================================================================
# Small in-memory QtlDataset fixture (no file IO).
# A custom extractBlockGenotypes mock returns synthetic dosages so we can
# build a QtlDataset whose handle never gets opened.
# ===========================================================================

.tp_makeHandle <- function(snp_n = 20L, n_samples = 40L) {
    new(
        "GenotypeHandle",
        path = "/tmp/tp",
        format = "plink2",
        snpInfo = data.frame(
            SNP = sprintf("chr1:%d:A:G", 100L * seq_len(snp_n)),
            CHR = rep("chr1", snp_n),
            BP = seq(100L, by = 100L, length.out = snp_n),
            A1 = rep("A", snp_n),
            A2 = rep("G", snp_n),
            stringsAsFactors = FALSE
        ),
        nSamples = n_samples,
        sampleIds = paste0("s", seq_len(n_samples)),
        pgenPtr = NULL
    )
}

.tp_makeSe <- function(
    traits = c("ENSG_A", "ENSG_B"),
    n_samples = 40L,
    chr = "chr1",
    starts = NULL
) {
    if (is.null(starts)) {
        starts <- seq(1000L, by = 1000L, length.out = length(traits))
    }
    rng <- GenomicRanges::GRanges(
        seqnames = rep(chr, length(traits)),
        ranges = IRanges::IRanges(start = starts, width = 500L)
    )
    names(rng) <- traits
    set.seed(0)
    expr <- matrix(
        rnorm(length(traits) * n_samples),
        nrow = length(traits),
        ncol = n_samples,
        dimnames = list(traits, paste0("s", seq_len(n_samples)))
    )
    cd <- S4Vectors::DataFrame(
        sex = rep(c(0, 1), length.out = n_samples),
        age = seq_len(n_samples),
        row.names = paste0("s", seq_len(n_samples))
    )
    SummarizedExperiment::SummarizedExperiment(
        assays = list(expression = expr),
        rowRanges = rng,
        colData = cd
    )
}

.tp_makeQtlDataset <- function(
    contexts = "brain",
    traits = c("ENSG_A", "ENSG_B"),
    n_samples = 40L
) {
    gh <- .tp_makeHandle(snp_n = 20L, n_samples = n_samples)
    phen <- setNames(
        map(contexts, function(.) {
            .tp_makeSe(traits = traits, n_samples = n_samples)
        }),
        contexts
    )
    QtlDataset(
        studyName = "study1",
        genotypes = gh,
        phenotypes = phen
    )
}

.tp_mockExtractor <- function(seed = 1, n_samples = 40L) {
    function(handle, snpIdx, sampleIdx = NULL) {
        set.seed(seed)
        panel <- matrix(
            rbinom(n_samples * nrow(snpInfo(handle)), 2, 0.3),
            nrow = n_samples,
            ncol = nrow(snpInfo(handle))
        )
        panel[sampleIdx %||% seq_len(nrow(panel)), snpIdx, drop = FALSE]
    }
}

# A minimal QtlFineMappingResult that satisfies .twasCheckFineMappingMethods.
# Each entry stores a stub fit list under the susieFit slot; the per-tuple
# loop pulls these via .twasFineMappingFits() and threads them into the
# corresponding *Weights wrapper as susieFit / susieInfFit / mvsusieFit / etc.
.tp_makeStubFineMappingResult <- function(
    studyName = "study1",
    contexts = "brain",
    traits = "ENSG_A",
    method = "susie",
    fitPayload = NULL
) {
    rows <- expand.grid(
        study = studyName,
        context = contexts,
        trait = traits,
        method = method,
        stringsAsFactors = FALSE
    )
    entries <- map(seq_len(nrow(rows)), function(i) {
        if (is.null(fitPayload)) {
            fitPayload <- list(
                method = rows$method[[i]],
                context = rows$context[[i]],
                trait = rows$trait[[i]]
            )
        }
        tl <- data.frame(
            variant_id = sprintf("chr1:%d:A:G", 100L * seq_len(3L)),
            pip = c(0.9, 0.5, 0.1),
            stringsAsFactors = FALSE
        )
        FineMappingRow(
            variantIds = tl$variant_id,
            susieFit = fitPayload,
            topLoci = tl
        )
    })
    if ("brain" %in% rows$context || any(rows$context != "")) {
        # A joint method's rows record the group its fit joined, grouped as
        # fineMappingPipeline() groups them by default.
        exec(
            QtlFineMappingResult,
            studyName = rows$study,
            context = rows$context,
            trait = rows$trait,
            method = rows$method,
            entry = entries,
            !!!.tp_stubJointCols(rows)
        )
    } else {
        GwasFineMappingResult(
            studyName = rows$study,
            method = rows$method,
            entry = entries
        )
    }
}

# The joint columns stub rows carry: a joint method's rows record the group
# its fit joined -- across traits when there are several, else across
# contexts -- and a method fitted per tuple records none.
.tp_stubJointCols <- function(rows) {
    joint <- rows$method %in% c("mvsusie", "fsusie")
    if (!any(joint)) {
        return(list())
    }
    axis <- if (length(unique(rows$trait)) > 1L) "trait" else "context"
    if (length(unique(rows[[axis]])) < 2L) {
        return(list())
    }
    members <- str_flatten(unique(rows[[axis]]), ";")
    column <- if (axis == "trait") "jointTraits" else "jointContexts"
    set_names(
        list(ifelse(joint, members, NA_character_)),
        column
    )
}

# Mock individual-level weight methods to return zero vectors quickly.
.tp_mockIndividualWeights <- function() {
    list(
        # A column per condition, as the wrappers fit a matrix y.
        lassoWeights = function(X, y, ...) matrix(0, ncol(X), NCOL(y)),
        enetWeights = function(X, y, ...) matrix(0, ncol(X), NCOL(y)),
        susieWeights = function(
            X = NULL,
            y = NULL,
            susieFit = NULL,
            fitRetention = "none",
            ...
        ) {
            rep(0, ncol(X))
        },
        mrashWeights = function(X, y, ...) {
            out <- rep(0, ncol(X))
            attr(out, "fit") <- list(pi = c(0.9, 0.1))
            out
        }
    )
}

# The rest of the individual-level methods, zero too, mr.mash's a column per
# condition named as Y's.
.tp_mockMoreWeights <- function() {
    zero <- function(X, y, ...) matrix(0, ncol(X), NCOL(y))
    list(
        mcpWeights = zero,
        scadWeights = zero,
        l0learnWeights = zero,
        mrmashWeights = function(mrmashFit = NULL, X = NULL, Y = NULL, ...) {
            matrix(
                0,
                ncol(X),
                ncol(Y),
                dimnames = list(colnames(X), colnames(Y))
            )
        }
    )
}

# For the calling test: every individual-level fit mocked to zero weights. A
# test of which methods run, how often a window is read, or how many rows
# come back needs no engine's fit, and those fits made such tests slow.
.tp_mockFits <- function(env = parent.frame()) {
    exec(
        local_mocked_bindings,
        !!!c(
            .tp_mockIndividualWeights(),
            .tp_mockMoreWeights(),
            list(.package = "pecotmr", .env = env)
        )
    )
}

# Y with its missing values at zero, for a closed-form stand-in fit.
.tp_observed <- function(Y) {
    replace(Y, is.na(Y), 0)
}

# For the calling test: lasso and mr.mash fitted in closed form, X'y / n on
# the samples each is given, so their weights still tell apart the X and Y a
# fit was handed.
.tp_mockClosedForm <- function(env = parent.frame()) {
    local_mocked_bindings(
        lassoWeights = function(X, y, ...) {
            crossprod(X, .tp_observed(as.matrix(y))) / nrow(X)
        },
        mrmashWeights = function(mrmashFit = NULL, X = NULL, Y = NULL, ...) {
            `dimnames<-`(
                crossprod(X, .tp_observed(Y)) / nrow(X),
                list(colnames(X), colnames(Y))
            )
        },
        .package = "pecotmr",
        .env = env
    )
}

# ===========================================================================
# twasWeightsPipeline(QtlDataset)
# ===========================================================================

test_that("twasWeightsPipeline reads each window once and shares its X", {
    skip_if_not_installed("pgenlibr")
    qd <- .fitSamplesDataset()
    run <- .countBlocks(twasWeightsPipeline(
        qd,
        methods = "lasso",
        jointSpecification = "trait",
        region = .fitSamplesWindow(),
        seed = 1L
    ))
    expect_s4_class(run$result, "TwasWeights")
    # Each tuple alone, and each context's traits together, as the lasso fits
    # the groups a jointSpecification makes.
    joint <- !is.na(run$result$jointTraits)
    expect_equal(sum(!joint), 6L)
    expect_equal(sum(joint), 6L)
    expect_equal(
        unique(as.character(run$result$jointTraits[joint])),
        "g1;g2;g3"
    )
    # One read across 2 contexts and 3 traits, of only the samples they observe.
    expect_equal(run$reads, 1L)
    expect_equal(run$samples[[1L]], 1:30)
    # In each context: one X for g1 and g3, and one for g2's different samples.
    expect_equal(run$builds, 4L)
    # Row order does not depend on how the fits were grouped.
    expect_equal(
        as.character(S4Vectors::mcols(run$result)$trait[!joint]),
        rep(c("g1", "g2", "g3"), times = 2L)
    )
})

test_that("twasWeightsPipeline reads a window once across its paths", {
    .tp_mockFits()
    skip_if_not_installed("pgenlibr")
    window <- .fitSamplesWindow()
    pca <- .countBlocks(twasWeightsPipeline(
        .fitSamplesDataset(),
        methods = "lasso",
        region = window,
        usePCA = TRUE,
        nPCs = 1L,
        phenotypeFilterParam = PhenotypeFilterParam(naAction = "impute"),
        seed = 1L
    ))
    expect_equal(pca$reads, 1L)
    skip_if_not_installed("mr.mashr")
    # cv.glmnet warns that 30 samples are few per fold.
    bySpec <- .countBlocks(suppressWarnings(twasWeightsPipeline(
        .fitSamplesDataset(),
        methods = c("lasso", "mrmash"),
        jointSpecification = "context",
        region = window,
        seed = 1L
    )))
    expect_equal(bySpec$reads, 1L)
    expect_setequal(methodNames(bySpec$result), c("lasso", "mrmash"))
})

test_that("a multi-study TWAS run reads a window once per component", {
    .tp_mockFits()
    skip_if_not_installed("pgenlibr")
    skip_if_not_installed("mr.mashr")
    # One trait's fits read the window as all three would.
    run <- .countBlocks(suppressWarnings(twasWeightsPipeline(
        .fitSamplesTwoStudies(),
        methods = c("lasso", "mrmash"),
        jointSpecification = "context",
        region = .fitSamplesWindow(),
        traitId = "g1",
        seed = 1L
    )))
    expect_equal(run$reads, 2L)
    expect_setequal(methodNames(run$result), c("lasso", "mrmash"))
    expect_setequal(
        as.character(S4Vectors::mcols(run$result)$study),
        c("s", "s2")
    )
})

test_that("a panel of rsIDs gives the weights of one labelled by position", {
    .tp_mockFits()
    skip_if_not_installed("pgenlibr")
    window <- .fitSamplesWindow()
    byId <- suppressMessages(twasWeightsPipeline(
        .fitSamplesDataset(),
        methods = "lasso",
        region = window,
        seed = 1L
    ))
    byRs <- suppressMessages(twasWeightsPipeline(
        .fitSamplesDataset(.rsIdPanel()),
        methods = "lasso",
        region = window,
        seed = 1L
    ))
    expect_equal(nrow(byRs), nrow(byId))
    expect_equal(variantIds(byRs[1L, ]), variantIds(byId[1L, ]))
    expect_true(all(startsWith(variantIds(byRs[1L, ]), "chr21:")))
})

test_that("twasWeightsPipeline(QtlDataset) runs end to end, mocked solvers", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = c("ENSG_A", "ENSG_B"))
    mocks <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockIndividualWeights()
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(
        twasWeightsPipeline(
            qd,
            methods = list(
                lasso = list(),
                enet = list()
            ),
            jointSpecification = "trait",
            cisWindow = 1000L,
            estimatePi = FALSE,
            verbose = 0,
            crossValidationParam = CrossValidationParam(folds = 0),
            ensembleParam = EnsembleParam()
        )
    )
    expect_s4_class(res, "TwasWeights")
    # 1 context x 2 traits = 2 genes, each with 2 methods; and each method's
    # fit of the two traits together, which the lasso and elastic net make
    # of the specification's group, in two more rows.
    joint <- !is.na(res$jointTraits)
    expect_equal(sum(!joint), 2L)
    expect_equal(sum(joint), 2L)
    expect_equal(nrow(.twasCells(res)), 8L)
    expect_setequal(methodNames(res), c("lasso", "enet"))
    expect_setequal(traitNames(res), c("ENSG_A", "ENSG_B"))
    # Provenance, aligned per row (.tp_makeSe: ENSG_A -> chr1:1000-1499,
    # ENSG_B -> chr1:2000-2499). traitPos = the bare trait position (no
    # cis-window).
    reg <- genomicRegion(res)[!joint]
    tp <- traitPosition(res)[!joint]
    trait <- res$trait[!joint]
    expect_s4_class(reg, "GRanges")
    expect_s4_class(tp, "GRanges")
    expect_equal(length(reg), 2L)
    expect_equal(length(tp), 2L)
    # traitPos: the trait's own coordinates.
    expect_true(all(GenomicRanges::start(tp)[trait == "ENSG_A"] == 1000L))
    expect_true(all(GenomicRanges::end(tp)[trait == "ENSG_A"] == 1499L))
    expect_true(all(GenomicRanges::start(tp)[trait == "ENSG_B"] == 2000L))
    # region: the REALIZED variant span now, not traitPos +/- cisWindow. The
    # nominal window is gone (no correct update rule under subsetting); the
    # span is in sync with the variants and still sits inside that window.
    expect_true(all(GenomicRanges::start(reg)[trait == "ENSG_A"] >= 1L))
    expect_true(all(GenomicRanges::end(reg)[trait == "ENSG_A"] <= 2499L))
    expect_true(all(GenomicRanges::start(reg)[trait == "ENSG_B"] >= 1000L))
    expect_true(all(GenomicRanges::end(reg)[trait == "ENSG_B"] <= 3499L))
    # Without a specification each method fits each gene alone, and nothing
    # else.
    alone <- suppressMessages(twasWeightsPipeline(
        qd,
        methods = list(lasso = list(), enet = list()),
        cisWindow = 1000L,
        estimatePi = FALSE,
        verbose = 0,
        crossValidationParam = CrossValidationParam(folds = 0),
        ensembleParam = EnsembleParam()
    ))
    expect_equal(nrow(.twasCells(alone)), 4L)
    expect_false("jointTraits" %in% pecotmr:::.tupleColumnNames(alone))
})

test_that("twasWeightsPipeline hands each method the backend it names", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    seen <- list()
    mocks <- list(
        .handleDosage = .tp_mockExtractor(),
        bayesRWeights = function(X, y, backend = c("qgg", "hibayes"), ...) {
            seen$bayesR <<- backend
            rep(0, ncol(X))
        },
        bayesCWeights = function(X, y, backend = c("qgg", "hibayes"), ...) {
            seen$bayesC <<- backend
            rep(0, ncol(X))
        }
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    suppressMessages(twasWeightsPipeline(
        qd,
        methods = c("bayesR", "bayesC"),
        backend = c(bayesR = "hibayes"),
        cisWindow = 1000L,
        estimatePi = FALSE,
        verbose = 0,
        crossValidationParam = CrossValidationParam(folds = 0)
    ))
    expect_equal(seen$bayesR, "hibayes")
    # A method the vector leaves out stays on its own default.
    expect_equal(seen$bayesC, c("qgg", "hibayes"))
})

test_that("twasWeightsPipeline refuses a backend it cannot honour", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        .package = "pecotmr"
    )
    run <- function(...) {
        twasWeightsPipeline(
            qd,
            ...,
            cisWindow = 1000L,
            verbose = 0,
            crossValidationParam = CrossValidationParam(folds = 0)
        )
    }
    expect_error(
        run(methods = "bayesR", backend = "hibayes"),
        "named character vector keyed by method"
    )
    expect_error(
        run(methods = "bayesR", backend = c(bayesC = "hibayes")),
        "not being run: bayesC"
    )
    expect_error(
        run(methods = "ridge", backend = c(ridge = "glmnet")),
        "ridge has one implementation"
    )
    expect_error(
        run(methods = "bayesR", backend = c(bayesR = "bglr")),
        "`backend` for bayesR must be one of qgg, hibayes"
    )
    # `backend` is pipeline plumbing, never a method option, so the
    # methods' own name check refuses it and says where it goes.
    expect_error(
        run(methods = list(bayesR = list(backend = "hibayes"))),
        str_c(
            "unknown argument\\(s\\) backend for bayesR on QtlDataset\\. ",
            "Choose it with twasWeightsPipeline\\(\\)'s own `backend` ",
            "argument, keyed by method: ",
            "backend = c\\(bayesR = \"hibayes\"\\)\\. ",
            "bayesR on QtlDataset offers qgg, hibayes\\."
        )
    )
    # A choice that is not one of the method's backends falls back to the
    # first as the example.
    expect_error(
        run(methods = list(bayesR = list(backend = "bglr"))),
        "backend = c\\(bayesR = \"qgg\"\\)"
    )
    # Refused even though glmnet's `...` leaves ridge's other names
    # unchecked.
    expect_error(
        run(methods = list(ridge = list(backend = "glmnet"))),
        str_c(
            "unknown argument\\(s\\) backend for ridge on QtlDataset\\. ",
            "`backend` is twasWeightsPipeline\\(\\)'s own argument, and ridge ",
            "has one implementation on QtlDataset"
        )
    )
})

test_that("mafCutoff and xvarCutoff overrides tighten the TWAS variant set", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    mockArgs <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockIndividualWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    call <- function(...) {
        suppressMessages(twasWeightsPipeline(
            qd,
            methods = list(lasso = list()),
            traitId = "ENSG_A",
            cisWindow = 1000L,
            estimatePi = FALSE,
            verbose = 0,
            ...,
            crossValidationParam = CrossValidationParam(folds = 0),
            ensembleParam = EnsembleParam()
        ))
    }
    vcount <- function(res) {
        length(weights(
            res,
            studyName = "study1",
            context = "brain",
            trait = "ENSG_A",
            method = "lasso"
        ))
    }
    # Baseline: all 20 mock variants are retained.
    expect_equal(vcount(call()), 20L)
    # Mock MAF spans 0.225..0.388; a 0.25 cutoff drops the 3 lowest-MAF variants
    # while leaving the rest, so the variant set strictly shrinks. The filter is
    # the same one fine-mapping uses (unified QtlDataset QC), not TWAS-specific.
    tight <- vcount(call(
        genotypeFilterParam = GenotypeFilterParam(mafCutoff = 0.25)
    ))
    expect_lt(tight, 20L)
    expect_gt(tight, 0L)
    # xvarCutoff overrides the per-variant variance slot; a no-op value is
    # accepted.
    expect_s4_class(
        call(genotypeFilterParam = GenotypeFilterParam(xvarCutoff = 0)),
        "TwasWeights"
    )
})

test_that("twasWeightsPipeline(QtlDataset): context narrows the context loop", {
    qd <- .tp_makeQtlDataset(contexts = c("brain", "liver"), traits = "ENSG_A")
    mocks <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockIndividualWeights()
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(
        twasWeightsPipeline(
            qd,
            methods = list(lasso = list()),
            contexts = "brain",
            cisWindow = 1000L,
            estimatePi = FALSE,
            verbose = 0,
            crossValidationParam = CrossValidationParam(folds = 0),
            ensembleParam = EnsembleParam()
        )
    )
    expect_setequal(contexts(res), "brain")
    expect_equal(nrow(res), 1L)
})

# A study measured in brain and liver, on the synthetic genotypes.
.tp_twoContextStudy <- function(studyName) {
    QtlDataset(
        studyName = studyName,
        genotypes = .tp_makeHandle(snp_n = 20L, n_samples = 40L),
        phenotypes = list(
            brain = .tp_makeSe(traits = c("ENSG_A", "ENSG_B"), n_samples = 40L),
            liver = .tp_makeSe(traits = c("ENSG_A", "ENSG_B"), n_samples = 40L)
        )
    )
}

test_that("twasWeightsPipeline(QtlDataset): trait chosen per context", {
    mocks <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockIndividualWeights()
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(twasWeightsPipeline(
        .tp_twoContextStudy("A"),
        methods = list(lasso = list()),
        traitId = list(A = list(brain = "ENSG_B")),
        cisWindow = 1000L,
        estimatePi = FALSE,
        verbose = 0,
        crossValidationParam = CrossValidationParam(folds = 0),
        ensembleParam = EnsembleParam()
    ))
    # The grid spans every (context, trait) pair; the selection keeps
    # ENSG_B alone in brain and both traits in liver, which it does not name.
    expect_setequal(
        paste(res$context, res$trait),
        c("brain ENSG_B", "liver ENSG_A", "liver ENSG_B")
    )
})

test_that("twasWeightsPipeline(MultiStudy): list selections stay per study", {
    mocks <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockIndividualWeights()
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    mt <- MultiStudyQtlDataset(
        qtlDatasets = list(
            A = .tp_twoContextStudy("A"),
            B = .tp_twoContextStudy("B")
        )
    )
    res <- suppressMessages(twasWeightsPipeline(
        mt,
        methods = "lasso",
        traitId = list(A = "ENSG_B"),
        contexts = list(B = "brain"),
        cisWindow = 1000L,
        estimatePi = FALSE,
        verbose = 0,
        crossValidationParam = CrossValidationParam(folds = 0),
        ensembleParam = EnsembleParam()
    ))
    expect_setequal(
        paste(res$study, res$context, res$trait),
        c(
            "A brain ENSG_B",
            "A liver ENSG_B",
            "B brain ENSG_A",
            "B brain ENSG_B"
        )
    )
})

test_that("twasWeightsPipeline(QtlDataset): unknown context errors", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    expect_error(
        twasWeightsPipeline(
            qd,
            contexts = "ghost",
            methods = list(lasso = list())
        ),
        "no study has: ghost"
    )
})

test_that("twasWeightsPipeline(QtlDataset): no traits selected errors", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    expect_error(
        twasWeightsPipeline(
            qd,
            traitId = "ENSG_Z",
            methods = list(lasso = list())
        ),
        "no traits selected"
    )
})

test_that("twasWeightsPipeline(QtlDataset): RSS-only method rejected", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    expect_error(
        twasWeightsPipeline(
            qd,
            methods = list(prsCs = list())
        ),
        "prsCs is not a method this pipeline runs on QtlDataset"
    )
})

# ===========================================================================
# twasWeightsPipeline(QtlSumStats)
# ===========================================================================

.tp_makeSumstatsEntry <- function(
    snp_ids = sprintf("chr1:%d:A:G", 100L * (1:8)),
    positions = seq(100L, by = 100L, length.out = 8L)
) {
    gr <- GenomicRanges::GRanges(
        seqnames = rep("chr1", length(snp_ids)),
        ranges = IRanges::IRanges(start = positions, width = 1L)
    )
    S4Vectors::mcols(gr) <- S4Vectors::DataFrame(
        SNP = snp_ids,
        A1 = rep("A", length(snp_ids)),
        A2 = rep("G", length(snp_ids)),
        Z = rnorm(length(snp_ids)),
        N = rep(1000L, length(snp_ids))
    )
    gr
}

.tp_makeQtlSumStats <- function(n_entries = 1L, qc = TRUE, traitPos = NULL) {
    studies <- rep("s1", n_entries)
    contexts <- if (n_entries == 1L) "c1" else paste0("c", seq_len(n_entries))
    traits <- rep("t1", n_entries)
    entries <- map(seq_len(n_entries), function(.) .tp_makeSumstatsEntry())
    QtlSumStats(
        studyName = studies,
        context = contexts,
        trait = traits,
        entry = entries,
        genome = "hg19",
        ldReference = .tp_makeHandle(snp_n = 20L),
        qcOptions = if (qc) list(step1 = "ok") else list(),
        traitPos = traitPos
    )
}

test_that("twasWeightsPipeline(QtlSumStats) runs each row on its engine", {
    ss <- .tp_makeQtlSumStats()
    seen <- NULL
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        bayesRRssWeights = function(stat, ldReference, backend = NULL, ...) {
            seen <<- c(seen, backend %||% "default")
            rep(0, length(stat$variantNames))
        },
        .package = "pecotmr"
    )
    # Unchosen, a row leaves the engine to the method's own default.
    suppressMessages(suppressWarnings(
        twasWeightsPipeline(ss, methods = "bayesR", verbose = 0)
    ))
    expect_true(length(seen) > 0L && all(seen == "default"))
    seen <- NULL
    suppressMessages(suppressWarnings(twasWeightsPipeline(
        ss,
        methods = "bayesR",
        backend = c(bayesR = "hibayes"),
        verbose = 0
    )))
    expect_true(length(seen) > 0L && all(seen == "hibayes"))
    # bayesB has hibayes alone on summary statistics.
    expect_error(
        twasWeightsPipeline(
            ss,
            methods = "bayesB",
            backend = c(bayesB = "hibayes"),
            verbose = 0
        ),
        "bayesB has one implementation on this input"
    )
})

test_that("twasWeightsPipeline(QtlSumStats) can turn the projection off", {
    ss <- .tp_makeQtlSumStats()
    seen <- list()
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        bayesRRssWeights = function(stat, ldReference, ...) {
            seen <<- c(seen, list(list(...)))
            rep(0, length(stat$variantNames))
        },
        .package = "pecotmr"
    )
    suppressMessages(suppressWarnings(twasWeightsPipeline(
        ss,
        methods = list(bayesR = list(ldProjection = NULL)),
        verbose = 0
    )))
    expect_true(length(seen) > 0L)
    for (args in seen) {
        expect_true(is_in("ldProjection", names(args)))
        expect_null(args$ldProjection)
    }
})

test_that("twasWeightsPipeline(QtlSumStats) runs LDpred2 and lasso", {
    ss <- .tp_makeQtlSumStats()
    seen <- list()
    record <- function(method) {
        function(stat, ldReference, backend = NULL, ...) {
            seen[[method]] <<- c(seen[[method]], backend %||% "default")
            rep(0, length(stat$variantNames))
        }
    }
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        ldpred2AutoWeights = record("ldpred2Auto"),
        lassosumRssWeights = record("lasso"),
        .package = "pecotmr"
    )
    run <- function(...) {
        suppressMessages(suppressWarnings(twasWeightsPipeline(
            ss,
            methods = c("ldpred2Auto", "lasso"),
            verbose = 0,
            ...
        )))
    }
    run()
    expect_true(
        length(seen$ldpred2Auto) > 0L && all(seen$ldpred2Auto == "default")
    )
    expect_true(length(seen$lasso) > 0L && all(seen$lasso == "default"))
    seen <- list()
    run(backend = c(lasso = "bigsnpr"))
    expect_true(all(seen$lasso == "bigsnpr"))
    # LDpred2 runs on bigsnpr alone.
    expect_error(
        run(backend = c(ldpred2Auto = "bigsnpr")),
        "ldpred2Auto has one implementation on this input"
    )
})

test_that("twasWeightsPipeline(QtlSumStats) fits LDpred2-grid weights", {
    skip_if_not_installed("bigsnpr")
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        .package = "pecotmr"
    )
    set.seed(1)
    res <- suppressMessages(suppressWarnings(twasWeightsPipeline(
        .tp_makeQtlSumStats(),
        methods = list(ldpred2Grid = list(p = c(0.1, 1), h2Grid = 0.1)),
        verbose = 0
    )))
    expect_setequal(methodNames(res), "ldpred2Grid")
    w <- weights(
        res,
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "ldpred2Grid"
    )
    expect_true(all(is.finite(w)))
})

test_that("twasWeightsPipeline(QtlSumStats) checks backend too", {
    ss <- .tp_makeQtlSumStats()
    expect_error(
        twasWeightsPipeline(
            ss,
            methods = "enet",
            backend = c(enet = "bigsnpr"),
            verbose = 0
        ),
        "enet has one implementation"
    )
    # On summary statistics the lasso runs on pecotmr or bigsnpr.
    expect_error(
        twasWeightsPipeline(
            ss,
            methods = "lasso",
            backend = c(lasso = "glmnet"),
            verbose = 0
        ),
        "`backend` for lasso must be one of pecotmr, bigsnpr"
    )
})

# Mock sumstat weight methods to return zero vectors of the LD dim.
.tp_mockSumstatWeights <- function() {
    list(
        susieRssWeights = function(stat, ldReference, ...) {
            rep(0, length(stat$variantNames))
        },
        lassosumRssWeights = function(stat, ldReference, ...) {
            rep(0, length(stat$variantNames))
        },
        mrashRssWeights = function(stat, ldReference, ...) {
            rep(0, length(stat$variantNames))
        },
        susieInfRssWeights = function(stat, ldReference, ...) {
            rep(0, length(stat$variantNames))
        },
        sdprWeights = function(stat, ldReference, ...) {
            rep(0, length(stat$variantNames))
        }
    )
}

test_that("twasWeightsPipeline(QtlSumStats) runs end to end, mocked solvers", {
    ss <- .tp_makeQtlSumStats()
    mocks <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockSumstatWeights()
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    # Method tokens are the bare short names; the QtlSumStats dispatch
    # resolves them to the *Rss impl via the .twasMethodCapabilities table.
    # Fine-mapping methods (susie / susieInf / etc.) require a
    # fine-mapping result and are covered by separate tests.
    res <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(ss, methods = c("mrash", "lasso"), verbose = 0)
    ))
    expect_s4_class(res, "TwasWeights")
    expect_equal(nrow(res), 1L)
    expect_setequal(methodNames(res), c("mrash", "lasso"))
})

test_that("twasWeightsPipeline(QtlSumStats): un-QCd input is rejected", {
    ss <- .tp_makeQtlSumStats(qc = FALSE)
    expect_error(
        twasWeightsPipeline(ss, methods = "lasso"),
        "has no QC record"
    )
})

test_that("twasWeightsPipeline(QtlSumStats): individual-only method rejected", {
    ss <- .tp_makeQtlSumStats()
    expect_error(
        twasWeightsPipeline(ss, methods = "dprVb"),
        "not available for input class 'QtlSumStats'"
    )
})

test_that("twasWeightsPipeline(QtlSumStats) errors on an empty filter", {
    ss <- .tp_makeQtlSumStats()
    expect_error(
        twasWeightsPipeline(ss, methods = "lasso", traitId = "ghost"),
        "no entries matched"
    )
    # A context no study has is caught earlier, when the selection is parsed.
    expect_error(
        twasWeightsPipeline(ss, methods = "lasso", contexts = "ghost"),
        "no study has: ghost"
    )
})

test_that("sumstat TWAS: a method's failure warns and is skipped", {
    ss <- .tp_makeQtlSumStats()
    mocks <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockSumstatWeights()
    )
    # Override lassosumRssWeights with the failure-producing version.
    mocks$lassosumRssWeights <- function(stat, ldReference, ...) {
        stop("synthetic test failure")
    }
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    # All entries fail -> the per-method-warning fires *and* the pipeline
    # then errors out (no rows produced). Capture both.
    expect_error(
        suppressWarnings(suppressMessages(
            twasWeightsPipeline(ss, methods = "lasso", verbose = 0)
        )),
        "no entries produced weights"
    )
})

test_that("twasWeightsPipeline(QtlSumStats): mvsusie needs a specification", {
    ss <- .tp_makeQtlSumStats(n_entries = 1L) # 1 context per (study, trait)
    # Provide a stub fine-mapping result so the gate passes; the multivariate
    # guard is what we want to exercise here.
    fmr <- .tp_makeStubFineMappingResult(
        studyName = "s1",
        contexts = "c1",
        traits = "t1",
        method = "mvsusie"
    )
    expect_error(
        twasWeightsPipeline(ss, methods = "mvsusie", fineMappingResult = fmr),
        "twasWeightsPipeline(QtlSumStats): mvsusie fit conditions jointly",
        fixed = TRUE
    )
})

# ===========================================================================
# Fine-mapping method gate: every fine-mapping method (susie / susieInf /
# mvsusie / fsusie) must be paired with a fine-mapping result.
# twasWeightsPipeline is not allowed to re-fit them from scratch. Input-
# class compatibility is delegated to .fmCheckMethodCapabilities so the
# rule set stays in sync with fineMappingPipeline.
# ===========================================================================

test_that("gate: each fine-mapping method without fineMappingResult errors", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    # Each case: the input it runs on and the methods it asks for.
    cases <- list(
        "QtlDataset + susie" = list(qd, "susie"),
        "QtlSumStats + susieInf" = list(.tp_makeQtlSumStats(), "susieInf"),
        # Mixed: lasso is allowed, but susie/susieInf must still be gated.
        "QtlDataset + susie, susieInf, lasso" = list(
            qd,
            c("susie", "susieInf", "lasso")
        ),
        "QtlDataset (two contexts) + mvsusie" = list(
            .tp_makeQtlDataset(
                contexts = c("brain", "liver"),
                traits = "ENSG_A"
            ),
            "mvsusie"
        )
    )
    for (label in names(cases)) {
        expect_error(
            twasWeightsPipeline(
                cases[[label]][[1L]],
                methods = cases[[label]][[2L]]
            ),
            "are fine-mapping methods and may not be re-fit",
            info = label
        )
    }
})

test_that("gate: fsusie now has a TWAS-weight extractor (accepted with FMR)", {
    fmr <- .tp_makeStubFineMappingResult(
        studyName = "study1",
        contexts = c("brain", "liver"),
        traits = "ENSG_A",
        method = "fsusie"
    )
    # fsusie is registered in .twasFineMappingMethodAdapters (fsusieWeights), so
    # the gate accepts it when a fine-mapping result is supplied ...
    expect_silent(
        pecotmr:::.twasCheckFineMappingMethods("fsusie", fmr, "QtlDataset")
    )
    # ... but still requires a fine-mapping result (it is a fine-mapping
    # method and is not re-fit by twasWeightsPipeline).
    expect_error(
        pecotmr:::.twasCheckFineMappingMethods("fsusie", NULL, "QtlDataset"),
        "may not be re-fit"
    )
})

test_that("gate: fsusie on QtlSumStats goes to .fmCheckMethodCapabilities", {
    ss <- .tp_makeQtlSumStats()
    fmr <- .tp_makeStubFineMappingResult(
        studyName = "s1",
        contexts = "c1",
        traits = "t1",
        method = "fsusie"
    )
    # fineMappingPipeline rejects fsusie on QtlSumStats ("sumstat-only on this
    # pipeline" / no sumstat impl); twasWeightsPipeline reuses that check.
    expect_error(
        twasWeightsPipeline(ss, methods = "fsusie", fineMappingResult = fmr),
        "individual-only|sumstat-only|not supported"
    )
})

test_that("gate: an object that is not a fine-mapping result errors", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    expect_error(
        twasWeightsPipeline(qd, methods = "susie", fineMappingResult = list()),
        "Must inherit from class 'FineMappingResultBase'"
    )
})

test_that("gate: unknown method tokens still error with full menu", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    expect_error(
        twasWeightsPipeline(qd, methods = "totallyMadeUpMethod"),
        "unknown method token"
    )
})

# ---------------------------------------------------------------------------
# Success: when a fine-mapping result is supplied, the fit is threaded into
# the corresponding *Weights wrapper via its *Fit argument. The wrappers
# are mocked to verify the fit arrives and the underlying fitter is NOT
# re-invoked.
# ---------------------------------------------------------------------------

test_that("gate: QtlDataset + susie + fineMappingResult threads the susieFit", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    fmr <- .tp_makeStubFineMappingResult(
        studyName = "study1",
        contexts = "brain",
        traits = "ENSG_A",
        method = "susie"
    )
    sawFit <- FALSE
    mocks <- list(
        .handleDosage = .tp_mockExtractor(),
        susieWeights = function(X = NULL, y = NULL, susieFit = NULL, ...) {
            sawFit <<- !is.null(susieFit)
            rep(0, ncol(X))
        }
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(
            qd,
            methods = "susie",
            fineMappingResult = fmr,
            cisWindow = 1000L,
            estimatePi = FALSE,
            verbose = 0,
            crossValidationParam = CrossValidationParam(folds = 0),
            ensembleParam = EnsembleParam()
        )
    ))
    expect_s4_class(res, "TwasWeights")
    expect_equal(nrow(res), 1L)
    expect_setequal(methodNames(res), "susie")
    expect_true(sawFit)
})

test_that("gate: susie with a fineMappingResult passes susieRssFit", {
    ss <- .tp_makeQtlSumStats()
    fmr <- .tp_makeStubFineMappingResult(
        studyName = "s1",
        contexts = "c1",
        traits = "t1",
        method = "susie"
    )
    fitsSeen <- 0L
    mocks <- list(
        .handleDosage = .tp_mockExtractor(),
        susieRssWeights = function(
            stat,
            ldReference,
            susieRssFit = NULL,
            ...
        ) {
            if (!is.null(susieRssFit)) {
                fitsSeen <<- fitsSeen + 1L
            }
            rep(0, length(stat$variantNames))
        }
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(
            ss,
            methods = "susie",
            fineMappingResult = fmr,
            verbose = 0
        )
    ))
    expect_s4_class(res, "TwasWeights")
    expect_equal(nrow(res), 1L)
    expect_setequal(methodNames(res), "susie")
    expect_equal(fitsSeen, 1L)
})

test_that("gate: susieInf with a fineMappingResult passes susieInfRssFit", {
    ss <- .tp_makeQtlSumStats()
    fmr <- .tp_makeStubFineMappingResult(
        studyName = "s1",
        contexts = "c1",
        traits = "t1",
        method = "susieInf"
    )
    sawFit <- FALSE
    mocks <- list(
        .handleDosage = .tp_mockExtractor(),
        susieInfRssWeights = function(
            stat,
            ldReference,
            susieInfRssFit = NULL,
            ...
        ) {
            sawFit <<- !is.null(susieInfRssFit)
            rep(0, length(stat$variantNames))
        }
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(
            ss,
            methods = "susieInf",
            fineMappingResult = fmr,
            verbose = 0
        )
    ))
    expect_s4_class(res, "TwasWeights")
    expect_equal(nrow(res), 1L)
    expect_setequal(methodNames(res), "susieInf")
    expect_true(sawFit)
})

test_that("gate: missing matching tuple in fineMappingResult warns and skips", {
    ss <- .tp_makeQtlSumStats()
    # The fine-mapping result has a row for a DIFFERENT (study, context, trait):
    # the gate passes (any fine-mapping fit present satisfies the object
    # check), but the per-tuple lookup finds nothing and warns.
    fmr <- .tp_makeStubFineMappingResult(
        studyName = "other_study",
        contexts = "other_ctx",
        traits = "other_trait",
        method = "susie"
    )
    mocks <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockSumstatWeights()
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    expect_error(
        suppressWarnings(suppressMessages(
            twasWeightsPipeline(
                ss,
                methods = "susie",
                fineMappingResult = fmr,
                verbose = 0
            )
        )),
        "no entries produced weights"
    )
})

# ===========================================================================
# Multivariate dispatch paths (mvsusie / mr.mash) on individual-level data
# (QtlDataset.runMultivariate) and on summary-statistics input (QtlSumStats
# multivariate-Z dispatch). Both paths build a multi-column Y / Z and invoke
# a single multivariate solver that returns a (variants x conditions) weight
# matrix; we mock that solver to return a zero matrix of the expected shape.
# ===========================================================================

test_that("twasWeightsPipeline(QtlDataset): mvsusie gives a row per context", {
    qd <- .tp_makeQtlDataset(contexts = c("brain", "liver"), traits = "ENSG_A")
    fmr <- .tp_makeStubFineMappingResult(
        studyName = "study1",
        contexts = c("brain", "liver"),
        traits = "ENSG_A",
        method = "mvsusie"
    )
    mvCalls <- 0L
    mocks <- list(
        .handleDosage = .tp_mockExtractor(),
        mvsusieWeights = function(X, Y, mvsusieFit = NULL, ...) {
            mvCalls <<- mvCalls + 1L
            # Verify the gate threaded the precomputed fit through.
            stopifnot(!is.null(mvsusieFit))
            matrix(
                0,
                nrow = ncol(X),
                ncol = ncol(Y),
                dimnames = list(colnames(X), colnames(Y))
            )
        }
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(
            qd,
            methods = "mvsusie",
            jointSpecification = "context",
            fineMappingResult = fmr,
            cisWindow = 1000L,
            estimatePi = FALSE,
            verbose = 0,
            crossValidationParam = CrossValidationParam(folds = 0),
            ensembleParam = EnsembleParam()
        )
    ))
    expect_s4_class(res, "TwasWeights")
    # Joint fit on 2 contexts x 1 trait -> 2 rows back, one per (context,
    # trait).
    expect_equal(nrow(res), 2L)
    expect_setequal(contexts(res), c("brain", "liver"))
    expect_setequal(traitNames(res), "ENSG_A")
    expect_setequal(methodNames(res), "mvsusie")
    # One joint fit serves both contexts.
    expect_equal(mvCalls, 1L)
})

# twasWeightsPipeline() of mvsusie on `qd` across `jointSpecification`,
# reading `fmr`, no CV.
.tp_mvsusieRun <- function(qd, fmr, jointSpecification = "context") {
    suppressMessages(suppressWarnings(twasWeightsPipeline(
        qd,
        methods = "mvsusie",
        jointSpecification = jointSpecification,
        fineMappingResult = fmr,
        cisWindow = 1000L,
        estimatePi = FALSE,
        verbose = 0,
        crossValidationParam = CrossValidationParam(folds = 0),
        ensembleParam = EnsembleParam()
    )))
}

test_that("each condition reads its own column of the fine-mapping fit", {
    qd <- .tp_makeQtlDataset(contexts = c("brain", "liver"), traits = "ENSG_A")
    fmr <- .tp_makeStubFineMappingResult(
        studyName = "study1",
        contexts = c("brain", "liver"),
        traits = "ENSG_A",
        method = "mvsusie"
    )
    # The fit holds the conditions liver first: its rows say where.
    fmr$jointIndex <- c(2L, 1L)
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        mvsusieWeights = function(X, Y, mvsusieFit = NULL, ...) {
            matrix(
                rep(c(1, 2), each = ncol(X)),
                ncol = 2L,
                dimnames = list(colnames(X), if (named) c("liver", "brain"))
            )
        },
        .package = "pecotmr"
    )
    weightOf <- function(cx) {
        cell <- pecotmr:::.twrCellParts(
            res,
            which(res$context == cx),
            "mvsusie"
        )
        unique(unname(weights(cell)))
    }
    for (named in c(TRUE, FALSE)) {
        res <- .tp_mvsusieRun(qd, fmr)
        expect_equal(weightOf("brain"), 2)
        expect_equal(weightOf("liver"), 1)
    }
})

test_that("a group no fine-mapping fit covers exactly stops the run", {
    qd <- .tp_makeQtlDataset(contexts = c("brain", "liver"), traits = "ENSG_A")
    # Fine-mapped across three contexts; this run groups two.
    fmr <- .tp_makeStubFineMappingResult(
        studyName = "study1",
        contexts = c("brain", "liver", "muscle"),
        traits = "ENSG_A",
        method = "mvsusie"
    )
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        .package = "pecotmr"
    )
    expect_error(
        .tp_mvsusieRun(qd, fmr),
        str_c(
            "no mvsusie fit over exactly jointContexts = brain;liver .*",
            "over jointContexts = brain;liver;muscle"
        )
    )
})

test_that("a jointSpecification groups mvsusie as fine-mapping grouped it", {
    qd <- .tp_makeQtlDataset(
        contexts = c("brain", "liver"),
        traits = c("ENSG_A", "ENSG_B")
    )
    # Fine-mapped across contexts, one fit per trait.
    fmr <- .tp_makeStubFineMappingResult(
        studyName = "study1",
        contexts = c("brain", "liver"),
        traits = c("ENSG_A", "ENSG_B"),
        method = "mvsusie"
    )
    fmr$jointTraits <- NULL
    fmr$jointContexts <- "brain;liver"
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        mvsusieWeights = function(X, Y, mvsusieFit = NULL, ...) {
            matrix(0, ncol(X), 2L, dimnames = list(colnames(X), NULL))
        },
        .package = "pecotmr"
    )
    # Grouped across traits, which is not how they were fine-mapped.
    expect_error(
        .tp_mvsusieRun(qd, fmr, jointSpecification = "trait"),
        "no mvsusie fit over exactly jointTraits = ENSG_A;ENSG_B"
    )
    res <- .tp_mvsusieRun(qd, fmr, jointSpecification = "context")
    expect_equal(nrow(res), 4L)
    expect_setequal(unique(as.character(res$jointContexts)), "brain;liver")
})

test_that("mr.mash multivariate TWAS with 2 traits x 2 contexts", {
    qd <- .tp_makeQtlDataset(
        contexts = c("brain", "liver"),
        traits = c("ENSG_A", "ENSG_B")
    )
    mocks <- list(
        .handleDosage = .tp_mockExtractor(),
        mrmashWeights = function(X, Y, ...) {
            matrix(
                0,
                nrow = ncol(X),
                ncol = ncol(Y),
                dimnames = list(colnames(X), colnames(Y))
            )
        }
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(
            qd,
            methods = "mrmash",
            jointSpecification = "trait",
            cisWindow = 1000L,
            estimatePi = FALSE,
            verbose = 0,
            crossValidationParam = CrossValidationParam(folds = 0),
            ensembleParam = EnsembleParam()
        )
    ))
    expect_s4_class(res, "TwasWeights")
    # 2 contexts x 2 traits = 4 output rows.
    expect_equal(nrow(res), 4L)
    expect_setequal(contexts(res), c("brain", "liver"))
    expect_setequal(traitNames(res), c("ENSG_A", "ENSG_B"))
    expect_setequal(methodNames(res), "mrmash")
    # Grouped as fine-mapping groups two traits by default: across them, one
    # fit per context.
    expect_length(unique(as.character(res$jointTraits)), 1L)
    expect_setequal(
        str_split_1(as.character(res$jointTraits)[[1L]], fixed(";")),
        c("ENSG_A", "ENSG_B")
    )
    expect_null(res$jointContexts)
})

test_that("mr.mash TWAS keeps its fit parts in the fits slot", {
    # The multivariate dispatch retains fits so the mr.mash fit
    # parts (the shared fit fineMappingPipeline consumes to build the mvSuSiE
    # prior) land on the entry's `fits` slot.
    qd <- .tp_makeQtlDataset(contexts = c("brain", "liver"), traits = "ENSG_A")
    ddpm <- list(U = list(comp = diag(2)))
    mocks <- list(
        .handleDosage = .tp_mockExtractor(),
        # The mock must carry the formals the production code reads off the
        # implementation: `methodArgs` (whose default names the per-path
        # Options constructor) and `dataDrivenPriorMatrices` (a wrapper-level
        # argument). .splitMethodArgs routes any name that is NOT a wrapper
        # formal to the engine, so a double that drops one sends a
        # wrapper argument to mr.mash and it is rejected there.
        mrmashWeights = function(
            X,
            Y,
            fitRetention = "none",
            dataDrivenPriorMatrices = NULL,
            methodArgs = MrmashOptions(),
            ...
        ) {
            w <- matrix(
                0,
                nrow = ncol(X),
                ncol = ncol(Y),
                dimnames = list(colnames(X), colnames(Y))
            )
            if (!identical(fitRetention, "none")) {
                # Read the formal, not `...`: now that the mock declares
                # `dataDrivenPriorMatrices` (as the real one does) the value
                # arrives there rather than in the dots.
                attr(w, "fit") <- list(
                    dataDrivenPriorMatrices = dataDrivenPriorMatrices,
                    w0 = c(null = 0.5, comp = 0.5),
                    V = diag(ncol(Y))
                )
            }
            w
        }
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(
            qd,
            methods = list(
                mrmash = list(dataDrivenPriorMatrices = ddpm)
            ),
            jointSpecification = "context",
            cisWindow = 1000L,
            estimatePi = FALSE,
            verbose = 0,
            crossValidationParam = CrossValidationParam(folds = 0),
            ensembleParam = EnsembleParam()
        )
    ))
    fit <- methodFits(
        res,
        studyName = "study1",
        context = "brain",
        trait = "ENSG_A",
        method = "mrmash"
    )
    expect_true(is.list(fit))
    expect_identical(fit$dataDrivenPriorMatrices, ddpm)
    expect_false(is.null(fit$w0))
    expect_false(is.null(fit$V))
})

# ---------------------------------------------------------------------------
# QtlSumStats: multivariate dispatch builds a (variants x contexts) Z matrix
# and invokes the *Rss solver once per (study, trait) group.
# ---------------------------------------------------------------------------

.tp_makeMultiCtxQtlSumStats <- function(
    contexts = c("c1", "c2"),
    snp_ids = sprintf("chr1:%d:A:G", 100L * (1:8)),
    positions = seq(100L, by = 100L, length.out = 8L)
) {
    n <- length(contexts)
    entries <- map(seq_len(n), function(i) {
        # Same SNP order across contexts -- required by the multivariate path
        # (it errors on any divergence after summaryStatsQc).
        .tp_makeSumstatsEntry(snp_ids = snp_ids, positions = positions)
    })
    QtlSumStats(
        studyName = rep("s1", n),
        context = contexts,
        trait = rep("t1", n),
        entry = entries,
        genome = "hg19",
        ldReference = .tp_makeHandle(snp_n = 20L),
        qcOptions = list(step1 = "ok")
    )
}

test_that("summary statistics fit a study's contexts with the group penalty", {
    ss <- .tp_makeMultiCtxQtlSumStats(contexts = c("c1", "c2"))
    local_mocked_bindings(.handleDosage = .tp_mockExtractor())
    tw <- withr::with_seed(
        1L,
        suppressWarnings(suppressMessages(
            twasWeightsPipeline(
                ss,
                methods = c("lasso", "mcp"),
                jointSpecification = "context",
                verbose = 0
            )
        ))
    )
    joint <- !is.na(tw$jointContexts)
    # Each context alone and the two together, each row holding
    # both methods.
    expect_equal(sum(joint), 2L)
    expect_equal(sum(!joint), 2L)
    for (method in c("lasso", "mcp")) {
        expect_true(is_in(
            method,
            as.character(S4Vectors::mcols(tw)$methods[[which(joint)[[1L]]]])
        ))
    }
    expect_equal(unique(as.character(tw$jointContexts[joint])), "c1;c2")
    # Every context takes the one grid point the group scores best on.
    chosen <- methodFits(
        pecotmr:::.twrCellParts(tw, which(joint)[[1L]], "lasso")
    )$selection
    expect_equal(chosen$lambda[[1L]], chosen$lambda[[2L]])
})

test_that("summary statistics fit a context's genes over their windows", {
    local_mocked_bindings(.handleDosage = .tp_mockExtractor())
    ids <- sprintf("chr1:%d:A:G", 100L * (1:12))
    entry <- function(at) {
        .tp_makeSumstatsEntry(snp_ids = ids[at], positions = 100L * at)
    }
    sumStats <- function(atA, atB) {
        QtlSumStats(
            studyName = c("s1", "s1"),
            context = c("c1", "c1"),
            trait = c("t1", "t2"),
            entry = list(entry(atA), entry(atB)),
            genome = "hg19",
            ldReference = .tp_makeHandle(snp_n = 20L),
            qcOptions = list(step1 = "ok"),
            traitPos = GenomicRanges::GRanges(
                "chr1",
                IRanges::IRanges(c(300L, 900L), width = 1L)
            )
        )
    }
    run <- function(ss, cisWindow) {
        withr::with_seed(
            1L,
            suppressWarnings(suppressMessages(
                twasWeightsPipeline(
                    ss,
                    methods = "lasso",
                    jointSpecification = "trait",
                    cisWindow = cisWindow,
                    verbose = 0
                )
            ))
        )
    }
    # Each gene's window holds variants 1-5 or 7-11; with statistics at all
    # twelve, the group spans both windows, every gene over all of it.
    tw <- run(sumStats(1:12, 1:12), 250L)
    joint <- which(!is.na(tw$jointTraits))
    expect_length(joint, 2L)
    for (r in joint) {
        expect_setequal(
            variantIds(pecotmr:::.twrCellParts(tw, r, "lasso")),
            ids[1:11]
        )
    }
    # A gene with no statistics at some of the span stops the group: a
    # missing statistic is not read as a null effect.
    expect_error(
        run(sumStats(1:12, 5:12), 250L),
        "must hold statistics at the same variants"
    )
})

test_that("a residual correlation draws coupled contexts' splits together", {
    local_mocked_bindings(.handleDosage = .tp_mockExtractor())
    ss <- .tp_makeMultiCtxQtlSumStats(contexts = c("c1", "c2"))
    keys <- c("s1:c1:t1", "s1:c2:t1")
    residual <- matrix(c(1, 0.5, 0.5, 1), 2L, dimnames = list(keys, keys))
    run <- function(residualCorrelation) {
        withr::with_seed(
            1L,
            suppressWarnings(suppressMessages(
                twasWeightsPipeline(
                    ss,
                    methods = "lasso",
                    jointSpecification = "context",
                    coupling = list(context = c(0.1, 1)),
                    residualCorrelation = residualCorrelation,
                    verbose = 0
                )
            ))
        )
    }
    tw <- run(residual)
    expect_equal(sum(!is.na(tw$jointContexts)), 2L)
    # A matrix lacking a condition, or not a correlation, is refused.
    expect_error(
        run(residual[1L, 1L, drop = FALSE]),
        "has no row for s1:c2:t1"
    )
    expect_error(run(2 * residual), "must be a correlation matrix")
    expect_warning(
        pecotmr:::.twasWarnResidualOverride(list(), residual),
        "overrides the `mashPrior`"
    )
})

test_that("sumstat mvsusie TWAS returns one row per context", {
    ss <- .tp_makeMultiCtxQtlSumStats(contexts = c("c1", "c2"))
    fmr <- .tp_makeStubFineMappingResult(
        studyName = "s1",
        contexts = c("c1", "c2"),
        traits = "t1",
        method = "mvsusie"
    )
    shapesSeen <- list()
    mocks <- list(
        .handleDosage = .tp_mockExtractor(),
        mvsusieRssWeights = function(
            stat,
            ldReference,
            mvsusieRssFit = NULL,
            ...
        ) {
            shapesSeen[[length(shapesSeen) + 1L]] <<- list(
                Zdim = dim(stat$z),
                nVariants = length(stat$variantNames),
                ctxNames = colnames(stat$z),
                sawFit = !is.null(mvsusieRssFit)
            )
            matrix(
                0,
                nrow = length(stat$variantNames),
                ncol = ncol(stat$z),
                dimnames = list(stat$variantNames, colnames(stat$z))
            )
        }
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(
            ss,
            methods = "mvsusie",
            jointSpecification = "context",
            fineMappingResult = fmr,
            verbose = 0
        )
    ))
    expect_s4_class(res, "TwasWeights")
    # 1 (study, trait) group with 2 contexts -> 2 output rows.
    expect_equal(nrow(res), 2L)
    expect_setequal(contexts(res), c("c1", "c2"))
    expect_setequal(traitNames(res), "t1")
    expect_setequal(methodNames(res), "mvsusie")
    # The solver was called once with a (variants x 2) Z matrix and was
    # handed the precomputed fit from fineMappingResult.
    expect_length(shapesSeen, 1L)
    expect_equal(shapesSeen[[1L]]$Zdim[[2L]], 2L)
    expect_setequal(shapesSeen[[1L]]$ctxNames, c("c1", "c2"))
    expect_true(shapesSeen[[1L]]$sawFit)
})

test_that("sumstat mr.mash TWAS: a solver failure warns, result empty", {
    ss <- .tp_makeMultiCtxQtlSumStats(contexts = c("c1", "c2"))
    mocks <- list(
        .handleDosage = .tp_mockExtractor(),
        mrmashRssWeights = function(stat, ldReference, ...) {
            stop("synthetic multivariate failure")
        }
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    # All multivariate fits fail -> no rows -> the pipeline errors out at the
    # end, surfacing the per-group warning along the way.
    expect_warning(
        expect_error(
            suppressMessages(
                twasWeightsPipeline(
                    ss,
                    methods = "mrmash",
                    jointSpecification = "context",
                    verbose = 0
                )
            ),
            "no joint fits produced"
        ),
        "mrmash failed for"
    )
})

# ===========================================================================
# Resume cache (twasWeights = <existing TwasWeights>)
# ===========================================================================

.tp_makeCachedEntry <- function(
    variant_ids = sprintf("chr1:%d:A:G", 100L * (1:8)),
    weights = rep(0.5, 8)
) {
    TwasWeightsRow(
        variantIds = variant_ids,
        weights = weights,
        weightStandardized = TRUE
    )
}

test_that("twasWeightsPipeline: a full cache hit fits no weights", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    cached <- TwasWeights(
        studyName = "study1",
        context = "brain",
        trait = "ENSG_A",
        method = "lasso",
        entry = list(.tp_makeCachedEntry())
    )
    fits <- 0L
    mocks <- c(
        list(.handleDosage = .tp_mockExtractor()),
        list(lassoWeights = function(X, y, ...) {
            fits <<- fits + 1L
            rep(0, ncol(X))
        })
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(
        twasWeightsPipeline(
            qd,
            methods = list(lasso = list()),
            cisWindow = 1000L,
            estimatePi = FALSE,
            twasWeights = cached,
            verbose = 0,
            crossValidationParam = CrossValidationParam(folds = 0),
            ensembleParam = EnsembleParam()
        )
    )
    expect_s4_class(res, "TwasWeights")
    expect_equal(nrow(res), 1L)
    expect_equal(fits, 0L)
    suppressMessages(twasWeightsPipeline(
        qd,
        methods = "lasso",
        cisWindow = 1000L,
        estimatePi = FALSE,
        twasWeights = cached,
        residualizationParam = ResidualizationParam(scaleResiduals = FALSE),
        verbose = 0
    ))
    expect_equal(fits, 1L)
})

test_that("twasWeightsPipeline: a partial cache hit fits only the rest", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    # Cache covers `lasso` but `enet` is missing -> only enetWeights is called.
    cached <- TwasWeights(
        studyName = "study1",
        context = "brain",
        trait = "ENSG_A",
        method = "lasso",
        entry = list(.tp_makeCachedEntry())
    )
    enetCalls <- 0L
    lassoCalls <- 0L
    mocks <- c(
        list(.handleDosage = .tp_mockExtractor()),
        list(
            lassoWeights = function(X, y, ...) {
                lassoCalls <<- lassoCalls + 1L
                rep(0, ncol(X))
            },
            enetWeights = function(X, y, ...) {
                enetCalls <<- enetCalls + 1L
                rep(0, ncol(X))
            }
        )
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(
        twasWeightsPipeline(
            qd,
            methods = list(
                lasso = list(),
                enet = list()
            ),
            cisWindow = 1000L,
            estimatePi = FALSE,
            twasWeights = cached,
            verbose = 0,
            crossValidationParam = CrossValidationParam(folds = 0),
            ensembleParam = EnsembleParam()
        )
    )
    expect_setequal(methodNames(res), c("lasso", "enet"))
    expect_equal(nrow(.twasCells(res)), 2L)
    expect_equal(lassoCalls, 0L) # cache hit
    expect_equal(enetCalls, 1L) # cache miss -> fit
})

.tp_lassoCv <- function(qd, cached = NULL, ...) {
    twasWeightsPipeline(
        qd, methods = "lasso", twasWeights = cached,
        crossValidationParam = CrossValidationParam(...),
        cisWindow = 1000L, verbose = 0
    )
}

test_that("a nested CV-only cache still needs a full-data fit", {
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(), .package = "pecotmr"
    )
    .tp_mockClosedForm()
    qd <- .tp_makeQtlDataset(traits = "ENSG_A")
    only <- .tp_lassoCv(qd, folds = 3, nested = TRUE, fitFullData = FALSE)
    expect_length(weights(only), 0L)
    full <- .tp_lassoCv(
        qd, only, folds = 3, nested = TRUE,
        samplePartition = cvResult(only)$samplePartition
    )
    expect_length(weights(full), 20L)
    expect_length(cvResult(full)$inner, 3 * 40)
    expect_null(cvResult(.tp_lassoCv(qd, full, folds = 0)))
})

test_that("ordinary CV replaces cached predictions when the folds change", {
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(), .package = "pecotmr"
    )
    .tp_mockClosedForm()
    qd <- .tp_makeQtlDataset(traits = "ENSG_A")
    three <- .tp_lassoCv(qd, folds = 3)
    four <- .tp_lassoCv(qd, three, folds = 4)
    expect_length(unique(cvResult(four)$samplePartition$Fold), 4L)
    moved <- cvResult(four)$samplePartition
    moved$Fold <- c(moved$Fold[-1L], moved$Fold[1L])
    fresh <- .tp_lassoCv(qd, folds = 4, samplePartition = moved)
    resumed <- .tp_lassoCv(qd, four, folds = 4, samplePartition = moved)
    expect_identical(cvResult(resumed), cvResult(fresh))
    expect_false(identical(
        cvResult(four)$predictions, cvResult(resumed)$predictions
    ))
})

test_that("twasWeightsPipeline(QtlSumStats): cache hit on a per-tuple basis", {
    ss <- .tp_makeQtlSumStats()
    cached <- TwasWeights(
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "lasso",
        entry = list(.tp_makeCachedEntry())
    )
    rssCalls <- 0L
    mocks <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockSumstatWeights()
    )
    mocks$lassosumRssWeights <- function(stat, ldReference, ...) {
        rssCalls <<- rssCalls + 1L
        rep(0, length(stat$variantNames))
    }
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(
            ss,
            methods = "lasso",
            twasWeights = cached,
            verbose = 0
        )
    ))
    expect_s4_class(res, "TwasWeights")
    expect_equal(nrow(res), 1L)
    expect_equal(rssCalls, 0L)
})

test_that(".twasCacheLookup: NULL twasWeights returns NULL", {
    expect_null(pecotmr:::.twasCacheLookup(NULL, "s1", "c1", "t1", "lasso"))
})

test_that(".twasCacheLookup: non-TwasWeights input returns NULL", {
    expect_null(pecotmr:::.twasCacheLookup(
        "not_a_tw",
        "s1",
        "c1",
        "t1",
        "lasso"
    ))
})

test_that(".twasCacheLookup: returns matching entry by 4-tuple", {
    e <- TwasWeightsRow(variantIds = "chr1:100:A:G", weights = 0.5)
    tw <- TwasWeights(
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "lasso",
        entry = list(e)
    )
    expect_identical(
        pecotmr:::.twasCacheLookup(tw, "s1", "c1", "t1", "lasso"),
        e
    )
    expect_null(pecotmr:::.twasCacheLookup(tw, "ghost", "c1", "t1", "lasso"))
})

# ===========================================================================
# twasWeightsPipeline ANY-method dispatch (unsupported input class)
# ===========================================================================

test_that("twasWeightsPipeline(ANY): unsupported input class errors", {
    expect_error(
        twasWeightsPipeline(matrix(0, 5, 5)),
        "does not accept inputs of class 'matrix'"
    )
})

# ===========================================================================
# Both multivariate methods in one run
# ===========================================================================

# twasWeightsPipeline() with both multivariate tokens passed together: the two
# solvers must fit side by side and partition their output by (study, context,
# trait, method) rather than collide.

test_that("twasWeightsPipeline: mr.mash and mvSuSiE fit side by side", {
    # One trait over two contexts is a multivariate group for both methods.
    qd <- .tp_makeQtlDataset(contexts = c("brain", "liver"), traits = "ENSG_A")
    fmr <- .tp_makeStubFineMappingResult(
        studyName = "study1",
        contexts = c("brain", "liver"),
        traits = "ENSG_A",
        method = "mvsusie"
    )
    mvCalls <- 0L
    mrCalls <- 0L
    mkW <- function(X, Y) {
        matrix(
            0,
            nrow = ncol(X),
            ncol = ncol(Y),
            dimnames = list(colnames(X), colnames(Y))
        )
    }
    mocks <- list(
        .handleDosage = .tp_mockExtractor(),
        mvsusieWeights = function(X, Y, mvsusieFit = NULL, ...) {
            mvCalls <<- mvCalls + 1L
            mkW(X, Y)
        },
        mrmashWeights = function(X, Y, ...) {
            mrCalls <<- mrCalls + 1L
            mkW(X, Y)
        }
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(
            qd,
            methods = c("mrmash", "mvsusie"),
            jointSpecification = "context",
            fineMappingResult = fmr,
            cisWindow = 1000L,
            estimatePi = FALSE,
            verbose = 0,
            crossValidationParam = CrossValidationParam(folds = 0),
            ensembleParam = EnsembleParam()
        )
    ))
    expect_s4_class(res, "TwasWeights")
    # Both solvers ran, and each contributes its own rows.
    expect_gte(mvCalls, 1L)
    expect_gte(mrCalls, 1L)
    expect_setequal(methodNames(res), c("mrmash", "mvsusie"))
    expect_setequal(contexts(res), c("brain", "liver"))
    expect_setequal(traitNames(res), "ENSG_A")
    # 2 contexts x 1 trait, each holding both methods: no method overwrote
    # the other.
    expect_equal(nrow(res), 2L)
    expect_equal(nrow(.twasCells(res)), 4L)
})

context("ensembleWeights")

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------
# Build a synthetic twasWeightsCv() output with K methods. Each method's
# prediction is a convex combination of the truth + noise, letting us control
# per-method accuracy. Returns a list shaped exactly like twasWeightsCv()'s
# output (with $prediction, $performance, $samplePartition).
makeCvResult <- function(n = 100, K = 4, seed = 1, method_quality = NULL) {
    set.seed(seed)
    y <- rnorm(n)
    sampleNames <- paste0("sample_", seq_len(n))

    if (is.null(method_quality)) {
        # Methods with decreasing quality (noise amounts)
        method_quality <- seq(0.1, 0.9, length.out = K)
    }
    stopifnot(length(method_quality) == K)

    method_names <- paste0("method", seq_len(K))
    pred_names <- paste0(method_names, "_predicted")

    prediction <- setNames(
        map(seq_len(K), function(k) {
            noise_sd <- method_quality[k]
            pred <- y + rnorm(n, sd = noise_sd)
            mat <- matrix(pred, ncol = 1)
            rownames(mat) <- sampleNames
            colnames(mat) <- "outcome_1"
            mat
        }),
        pred_names
    )

    # Dummy performance (not used by ensembleWeights)
    performance <- setNames(
        map(seq_len(K), function(k) {
            m <- matrix(NA, nrow = 1, ncol = 6)
            colnames(m) <- c("corr", "rsq", "adj_rsq", "pval", "RMSE", "MAE")
            m
        }),
        paste0(method_names, "_performance")
    )

    list(
        samplePartition = data.frame(
            Sample = sampleNames,
            Fold = rep(1:5, length.out = n),
            stringsAsFactors = FALSE
        ),
        prediction = prediction,
        performance = performance,
        timeElapsed = 0,
        .y = y,
        .method_names = method_names
    )
}

# Build synthetic learnTwasWeights() output
makeWeightList <- function(p = 20, method_names, seed = 2) {
    set.seed(seed)
    setNames(
        map(method_names, function(m) {
            w <- matrix(rnorm(p), ncol = 1)
            rownames(w) <- sprintf("chr1:%d:A:G", 100L * seq_len(p))
            colnames(w) <- "outcome_1"
            w
        }),
        paste0(method_names, "_weights")
    )
}

# ===========================================================================
#  Input validation
# ===========================================================================

test_that("ensembleWeights: NULL cv_results errors", {
    expect_error(ensembleWeights(NULL, Y = rnorm(10)), "cvResults")
})

test_that("ensembleWeights: NULL Y errors", {
    cv <- makeCvResult(n = 20, K = 3)
    expect_error(ensembleWeights(cv, Y = NULL), "'Y' is required")
})

test_that("ensembleWeights: single method errors (need >= 2 for ensemble)", {
    cv <- makeCvResult(n = 20, K = 1)
    expect_error(ensembleWeights(cv, Y = cv$.y), "at least 2 methods")
})

test_that("ensembleWeights: invalid context_index errors", {
    cv <- makeCvResult(n = 20, K = 3)
    expect_error(
        ensembleWeights(cv, Y = cv$.y, contextIndex = 0),
        "contextIndex"
    )
    expect_error(
        ensembleWeights(cv, Y = cv$.y, contextIndex = "a"),
        "contextIndex"
    )
})

test_that("ensembleWeights: context_index beyond Y columns errors", {
    cv <- makeCvResult(n = 20, K = 3)
    Y_mat <- matrix(cv$.y, ncol = 1)
    expect_error(
        ensembleWeights(cv, Y = Y_mat, contextIndex = 5),
        "contextIndex"
    )
})

test_that("ensembleWeights: multi-dataset with mismatched lengths errors", {
    cv1 <- makeCvResult(n = 20, K = 3, seed = 1)
    cv2 <- makeCvResult(n = 20, K = 3, seed = 2)
    expect_error(
        ensembleWeights(list(cv1, cv2), Y = list(cv1$.y)),
        "same length"
    )
})

test_that("ensembleWeights: multi-dataset with different methods errors", {
    cv1 <- makeCvResult(n = 20, K = 3, seed = 1)
    cv2 <- makeCvResult(n = 20, K = 4, seed = 2)
    expect_error(
        ensembleWeights(list(cv1, cv2), Y = list(cv1$.y, cv2$.y)),
        "same method names"
    )
})

# ===========================================================================
#  Core algorithm correctness
#
# Coefficient validity, the best method's share and the weight combination
# are asserted per solver, the default (quadprog) included, under "Solver
# alternatives" below.
# ===========================================================================

test_that("ensembleWeights omits ensemble_performance (in-sample R^2)", {
    cv <- makeCvResult(n = 300, K = 5, seed = 13)
    res <- ensembleWeights(cv, Y = cv$.y)

    expect_null(res$ensemble_performance)
    expect_false("ensemble_performance" %in% names(res))
})

test_that("nested CV requires raw genotypes and complete expression", {
    se <- .tp_makeSe("ENSG_A")
    X <- matrix(0, ncol(se), 1L, dimnames = list(colnames(se), "snp"))
    inputs <- function(dosage) {
        qd <- QtlDataset("study1", .tp_makeHandle(), list(brain = se))
        cv <- list(data = qd, nested = TRUE)
        pecotmr:::.cvNestedData(cv, X, "brain", "ENSG_A", dosage)
    }
    expect_error(inputs(NULL), "unadjusted genotypes")
    SummarizedExperiment::assay(se)[1, 1] <- NA_real_
    expect_error(inputs(X), "complete expression")
})

test_that("nested TWAS fits a method without a fine-mapping handoff", {
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(), .package = "pecotmr"
    )
    .tp_mockClosedForm()
    tw <- twasWeightsPipeline(
        .tp_makeQtlDataset(traits = "ENSG_A"), methods = "lasso",
        crossValidationParam = CrossValidationParam(folds = 3, nested = TRUE),
        cisWindow = 1000L, seed = 1L, verbose = 0
    )
    cv <- cvResult(twasWeights(
        tw, "lasso", studyName = "study1", context = "brain", trait = "ENSG_A"
    ))
    expect_length(cv$inner, 3 * 40)
    expect_true(all(is.finite(cv$predictions)))
})

test_that("nested TWAS shares random folds without a seed or partition", {
    .tp_mockClosedForm()
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        enetWeights = function(X, y, ...) matrix(1, ncol(X), NCOL(y)),
        .package = "pecotmr"
    )
    qd <- .tp_makeQtlDataset(traits = "ENSG_A")
    run <- function(cache = NULL) {
        twasWeightsPipeline(
            qd, methods = c("enet", "lasso"), twasWeights = cache,
            crossValidationParam = CrossValidationParam(
                folds = 3, nested = TRUE
            ),
            ensembleParam = EnsembleParam(enabled = TRUE, r2Threshold = 0),
            cisWindow = 1000L, verbose = 0
        )
    }
    tw <- run()
    cv <- function(m) cvResult(tw, "study1", "brain", "ENSG_A", m)
    folds <- cv("lasso")$samplePartition
    expect_identical(cv("enet")$samplePartition, folds)
    ensemble <- cv("ensemble")
    expect_identical(ensemble$samplePartition, folds)
    expect_length(ensemble$predictions, 40L)
    expect_true(all(is.finite(ensemble$predictions)))

    # The cached method comes second. Both methods must use its folds.
    folds$Fold <- c(folds$Fold[-1L], folds$Fold[1L])
    old <- .tp_lassoCv(qd, folds = 3, nested = TRUE, samplePartition = folds)
    tw <- run(old)
    expect_identical(cv("enet")$samplePartition, folds)
    expect_identical(cv("lasso")$inner, cvResult(old)$inner)
})

test_that("TWAS reuses nested SuSiE predictions, including the inner folds", {
    local_mocked_bindings(.handleDosage = .tp_mockExtractor(), .package = "pecotmr")
    qd <- .tp_makeQtlDataset(traits = "ENSG_A")
    cv <- CrossValidationParam(folds = 3, nested = TRUE, fitFullData = FALSE)
    methods <- c("susie", "susieInf")
    fm <- fineMappingPipeline(
        qd, methods = methods, crossValidationParam = cv,
        cisWindow = 1000L, seed = 1L, verbose = 0
    )
    local_mocked_bindings(
        .cvRunFold = function(...) stop("unexpected refit"),
        .package = "pecotmr"
    )
    tw <- twasWeightsPipeline(
        qd, methods = methods, fineMappingResult = fm,
        crossValidationParam = cv, cisWindow = 1000L,
        ensembleParam = EnsembleParam(enabled = TRUE, r2Threshold = 0),
        seed = 1L, verbose = 0
    )
    get_cv <- function(m) {
        cvResult(twasWeights(
            tw, m, studyName = "study1", context = "brain", trait = "ENSG_A"
        ))
    }
    for (m in methods) expect_length(get_cv(m)$inner, 3 * 40)
    pred <- get_cv("ensemble")$predictions
    expect_length(pred, 40L)
    expect_true(all(is.finite(pred)))
})

test_that("ensembleWeights trains on OOF scores without reporting a CV score", {
    cv <- makeCvResult(n = 200, K = 3, seed = 5)
    fit <- ensembleWeights(cv, cv$.y)
    expect_equal(sum(fit$methodCoef), 1)
    expect_null(fit$predictions)
    expect_null(fit$metrics)
    shifted <- ensembleWeights(cv, cv$.y + 100)
    expect_equal(shifted$methodCoef, fit$methodCoef)
})

test_that("ensembleWeights: per-method R^2 values lie between 0 and 1", {
    cv <- makeCvResult(n = 200, K = 4, seed = 21)
    res <- ensembleWeights(cv, Y = cv$.y)

    expect_true(all(res$methodPerformance >= 0, na.rm = TRUE))
    expect_true(all(res$methodPerformance <= 1, na.rm = TRUE))
    expect_equal(length(res$methodPerformance), 4)
})

test_that("ensembleWeights: method names are stripped of _predicted suffix", {
    cv <- makeCvResult(n = 50, K = 3, seed = 1)
    res <- ensembleWeights(cv, Y = cv$.y)

    expect_equal(names(res$methodCoef), c("method1", "method2", "method3"))
    expect_equal(
        names(res$methodPerformance),
        c("method1", "method2", "method3")
    )
})

# ===========================================================================
#  Sample name alignment
# ===========================================================================

test_that("ensembleWeights: aligns a Y vector or matrix by sample name", {
    cv <- makeCvResult(n = 50, K = 3, seed = 10)
    res_original <- ensembleWeights(cv, Y = cv$.y)

    # Shuffle Y order relative to predictions
    shuffled_order <- sample(50)
    sampleIds <- paste0("sample_", shuffled_order)
    shapes <- list(
        vector = setNames(cv$.y[shuffled_order], sampleIds),
        matrix = matrix(
            cv$.y[shuffled_order],
            ncol = 1,
            dimnames = list(sampleIds, NULL)
        )
    )
    for (shape in names(shapes)) {
        res_aligned <- ensembleWeights(cv, Y = shapes[[shape]])
        # Results should be identical regardless of Y order
        expect_equal(
            res_aligned$methodCoef,
            res_original$methodCoef,
            tolerance = 1e-10,
            info = shape
        )
    }
})

test_that("ensembleWeights keeps data frame row names and checks matrix rows", {
    y <- data.frame(y = c(3, 5, 1, 4, 2))
    ids <- rev(rownames(y))
    a <- matrix(y[ids, 1], dimnames = list(ids, NULL))
    cv <- list(prediction = list(a = a, b = a + seq_along(ids)))
    expect_equal(ensembleWeights(cv, y)$methodPerformance[["a"]], 1)
    cv$prediction$b <- a[-1L, , drop = FALSE]
    expect_error(ensembleWeights(cv, y), "sample names do not match")
})

test_that("ensembleWeights: errors when no common sample names", {
    cv <- makeCvResult(n = 20, K = 3, seed = 1)
    y_bad <- setNames(rnorm(20), paste0("other_", seq_len(20)))

    expect_error(ensembleWeights(cv, Y = y_bad), "No common sample names")
})

# ===========================================================================
#  Zero-variance / edge cases
# ===========================================================================

test_that("ensembleWeights: zero-variance method gets coefficient 0", {
    cv <- makeCvResult(n = 100, K = 3, seed = 5)
    # Force method 2 to have constant predictions
    cv$prediction$method2_predicted[, 1] <- 0.5
    res <- ensembleWeights(cv, Y = cv$.y)

    expect_equal(res$methodCoef["method2"], c(method2 = 0))
    expect_equal(sum(res$methodCoef), 1, tolerance = 1e-6)
})

test_that("ensembleWeights: NA predictions in some samples are dropped", {
    cv <- makeCvResult(n = 100, K = 3, seed = 5)
    cv$prediction$method1_predicted[1:5, 1] <- NA
    expect_message(
        res <- ensembleWeights(cv, Y = cv$.y),
        "Dropping"
    )
    expect_equal(sum(res$methodCoef), 1, tolerance = 1e-6)
})

test_that("ensembleWeights: all zero-variance methods errors", {
    cv <- makeCvResult(n = 50, K = 2, seed = 5)
    cv$prediction$method1_predicted[, 1] <- 0
    cv$prediction$method2_predicted[, 1] <- 0
    expect_error(ensembleWeights(cv, Y = cv$.y), "zero-variance predictions")
})

# ===========================================================================
#  Weight combination (sum of zeta_k * w_k: see "Solver alternatives")
# ===========================================================================

test_that("ensembleWeights: a NULL weight list gives NULL ensemble weights", {
    cv <- makeCvResult(n = 50, K = 3, seed = 1)
    res <- ensembleWeights(cv, Y = cv$.y, twasWeightList = NULL)
    expect_null(res$ensembleTwasWeights)
})

test_that("ensembleWeights: weights with no matching keys warns and skips", {
    cv <- makeCvResult(n = 50, K = 2, seed = 1)
    wt <- list(unknown_weights = matrix(1, nrow = 10, ncol = 1))

    expect_warning(
        res <- ensembleWeights(cv, Y = cv$.y, twasWeightList = wt),
        "No matching weight keys"
    )
    expect_null(res$ensembleTwasWeights)
})

# ===========================================================================
#  Multi-dataset ensemble
# ===========================================================================

test_that("ensembleWeights: multi-dataset combines predictions correctly", {
    cv1 <- makeCvResult(n = 80, K = 3, seed = 1)
    cv2 <- makeCvResult(n = 80, K = 3, seed = 2)

    res <- ensembleWeights(
        cvResults = list(cv1, cv2),
        Y = list(cv1$.y, cv2$.y)
    )

    expect_true(all(res$methodCoef >= 0))
    expect_equal(sum(res$methodCoef), 1, tolerance = 1e-6)
    expect_equal(length(res$methodPerformance), 3)
})

test_that("ensembleWeights: Y as matrix with context_index works", {
    cv <- makeCvResult(n = 50, K = 3, seed = 1)
    Y_mat <- matrix(cv$.y, ncol = 1)
    colnames(Y_mat) <- "ctx1"

    res <- ensembleWeights(cv, Y = Y_mat, contextIndex = 1)
    expect_equal(sum(res$methodCoef), 1, tolerance = 1e-6)
})

# ===========================================================================
#  End-to-end with twasWeightsCv (integration)
# ===========================================================================

test_that("ensembleWeights: end-to-end with twasWeightsCv output", {
    skip_if_not_installed("glmnet")

    set.seed(42)
    n <- 100
    p <- 20
    X <- matrix(rnorm(n * p), nrow = n, ncol = p)
    colnames(X) <- sprintf("chr1:%d:A:G", 100L * seq_len(p))
    rownames(X) <- paste0("sample_", seq_len(n))

    beta <- c(1.5, -1.0, 0.8, rep(0, p - 3))
    y <- as.numeric(X %*% beta + rnorm(n, sd = 0.5))

    cv <- suppressMessages(twasWeightsCv(
        X,
        y,
        fold = 3,
        weightMethods = list(
            lassoWeights = list(),
            enetWeights = list()
        )
    ))

    res <- ensembleWeights(cv, Y = y)

    expect_equal(sum(res$methodCoef), 1, tolerance = 1e-6)
    expect_true(all(res$methodCoef >= 0))
    expect_equal(names(res$methodCoef), c("lasso", "enet"))
    expect_null(res$ensemble_performance)
})

# ===========================================================================
#  Solver alternatives
# ===========================================================================

for (slv in c("quadprog", "nnls", "lbfgsb", "glmnet")) {
    test_that(
        paste0(
            "ensembleWeights: solver='",
            slv,
            "' produces valid coefficients"
        ),
        {
            if (slv == "quadprog") {
                skip_if_not_installed("quadprog")
            }
            if (slv == "nnls") {
                skip_if_not_installed("nnls")
            }
            if (slv == "glmnet") {
                skip_if_not_installed("glmnet")
            }

            cv <- makeCvResult(n = 100, K = 4, seed = 42)
            res <- ensembleWeights(cv, Y = cv$.y, solver = slv)

            expect_true(all(res$methodCoef >= 0))
            expect_equal(sum(res$methodCoef), 1, tolerance = 1e-6)
            expect_equal(length(res$methodCoef), 4)
        }
    )

    test_that(
        paste0(
            "ensembleWeights: solver='",
            slv,
            "' assigns best method largest coef"
        ),
        {
            if (slv == "quadprog") {
                skip_if_not_installed("quadprog")
            }
            if (slv == "nnls") {
                skip_if_not_installed("nnls")
            }
            if (slv == "glmnet") {
                skip_if_not_installed("glmnet")
            }

            cv <- makeCvResult(
                n = 200,
                K = 4,
                seed = 7,
                method_quality = c(0.1, 0.5, 0.8, 1.2)
            )
            res <- ensembleWeights(cv, Y = cv$.y, solver = slv)

            expect_equal(names(which.max(res$methodCoef)), "method1")
        }
    )

    test_that(
        paste0(
            "ensembleWeights: solver='",
            slv,
            "' combines weights correctly"
        ),
        {
            if (slv == "quadprog") {
                skip_if_not_installed("quadprog")
            }
            if (slv == "nnls") {
                skip_if_not_installed("nnls")
            }
            if (slv == "glmnet") {
                skip_if_not_installed("glmnet")
            }

            cv <- makeCvResult(n = 100, K = 3, seed = 42)
            wt <- makeWeightList(p = 10, method_names = cv$.method_names)
            res <- ensembleWeights(
                cv,
                Y = cv$.y,
                twasWeightList = wt,
                solver = slv
            )

            expect_false(is.null(res$ensembleTwasWeights))

            expected <- matrix(0, nrow = 10, ncol = 1)
            for (k in seq_along(cv$.method_names)) {
                m <- cv$.method_names[k]
                expected <- expected +
                    res$methodCoef[m] * wt[[paste0(m, "_weights")]]
            }
            expect_equal(
                as.numeric(res$ensembleTwasWeights),
                as.numeric(expected),
                tolerance = 1e-10
            )
        }
    )
}

test_that("ensembleWeights: invalid solver errors", {
    cv <- makeCvResult(n = 50, K = 3, seed = 1)
    expect_error(
        ensembleWeights(cv, Y = cv$.y, solver = "bogus"),
        "must be one of"
    )
})

test_that("ensembleWeights: solver='glmnet' respects alpha parameter", {
    skip_if_not_installed("glmnet")

    cv <- makeCvResult(n = 200, K = 4, seed = 42)

    res_lasso <- ensembleWeights(cv, Y = cv$.y, solver = "glmnet", alpha = 1)
    res_ridge <- ensembleWeights(cv, Y = cv$.y, solver = "glmnet", alpha = 0)

    # Both should be valid
    expect_true(all(res_lasso$methodCoef >= 0))
    expect_equal(sum(res_lasso$methodCoef), 1, tolerance = 1e-6)
    expect_true(all(res_ridge$methodCoef >= 0))
    expect_equal(sum(res_ridge$methodCoef), 1, tolerance = 1e-6)

    # Lasso should be at least as sparse as ridge (fewer or equal non-zero
    # coefs)
    n_nonzero_lasso <- sum(res_lasso$methodCoef > 1e-8)
    n_nonzero_ridge <- sum(res_ridge$methodCoef > 1e-8)
    expect_true(n_nonzero_lasso <= n_nonzero_ridge)
})

context("twasWeights internal helpers")

# ===========================================================================
# .twasNormalizeMethods
# ===========================================================================

test_that(".twasNormalizeMethods: NULL falls through to the 'default' preset", {
    res <- pecotmr:::.twasNormalizeMethods(NULL)
    default_names <- names(pecotmr:::.twasMethodLookup("default"))
    expect_equal(sort(names(res$methodList)), sort(default_names))
})

test_that("a preset string names its methods, however they are read", {
    fast <- c(
        "susie",
        "susieInf",
        "mrash",
        "enet",
        "lasso",
        "mcp",
        "scad",
        "l0learn"
    )
    full <- c(fast, "bayesR", "bayesC")
    for (preset in list(list("fastDefault", fast), list("default", full))) {
        norm <- pecotmr:::.twasNormalizeMethods(preset[[1L]])
        expect_equal(norm$tokens, preset[[2L]])
        expect_setequal(
            pecotmr:::.twasTokensFromMethodList(norm$methodList),
            preset[[2L]]
        )
        expect_equal(
            pecotmr:::.twasMethodTokensFromArg(preset[[1L]]),
            preset[[2L]]
        )
    }
    # Named methods are not presets, even one at a time.
    expect_equal(pecotmr:::.twasMethodTokensFromArg("lasso"), "lasso")
    expect_equal(pecotmr:::.twasNormalizeMethods("lasso")$tokens, "lasso")
})

test_that("a preset skips the fine-mapping methods no result holds", {
    runs <- pecotmr:::.twasRunMethods
    fast <- pecotmr:::.twasExpandPresets("fastDefault")
    both <- c("susie", "susieInf")
    expect_warning(
        out <- runs("fastDefault", NULL),
        paste(
            "the \"fastDefault\" preset is skipping susie, susieInf,",
            "because no `fineMappingResult` holds their fits"
        ),
        fixed = TRUE
    )
    expect_equal(out, setdiff(fast, both))
    # No `methods` is the default preset.
    expect_warning(out <- runs(NULL, NULL), "\"default\" preset is skipping")
    expect_equal(
        out,
        setdiff(pecotmr:::.twasExpandPresets("default"), both)
    )
    # A result holding one leaves only the other to skip.
    onlySusie <- .tp_makeStubFineMappingResult(method = "susie")
    expect_warning(
        out <- runs("fastDefault", onlySusie),
        "skipping susieInf, because"
    )
    expect_equal(out, setdiff(fast, "susieInf"))
    # A result holding them both, or methods named outside a preset: no skip.
    expect_no_warning(
        out <- runs("fastDefault", .tp_makeStubFineMappingResult(method = both))
    )
    expect_equal(out, fast)
    expect_no_warning(out <- runs(both, NULL))
    expect_equal(out, both)
})

test_that("naming a fine-mapping method without its fits still stops", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    expect_error(
        twasWeightsPipeline(qd, methods = c("susie", "lasso")),
        "susie are fine-mapping methods",
        fixed = TRUE
    )
})

test_that("a preset over a collection gives each kind of input its own list", {
    preset <- pecotmr:::.twasMsPreset
    fmr <- .tp_makeStubFineMappingResult(method = c("susie", "susieInf"))
    expect_equal(preset("lasso", TRUE, NULL), "lasso")
    expect_equal(
        preset("fastDefault", FALSE, fmr),
        pecotmr:::.twasExpandPresets("fastDefault")
    )
    expect_warning(
        withoutFits <- preset("fastDefault", FALSE, NULL),
        "preset is skipping susie, susieInf"
    )
    expect_equal(
        withoutFits,
        setdiff(
            pecotmr:::.twasExpandPresets("fastDefault"),
            c("susie", "susieInf")
        )
    )
    both <- preset("default", TRUE, fmr)
    expect_setequal(
        pecotmr:::.methodsParamResolve(both, "QtlDataset")$tokens,
        pecotmr:::.twasExpandPresets("default")
    )
    expect_setequal(
        pecotmr:::.methodsParamResolve(both, "QtlSumStats")$tokens,
        c("lasso", "prsCs", "dprGibbs")
    )
})

test_that("a preset fits every method it names", {
    .tp_mockFits()
    skip_if_not_installed("pgenlibr")
    skip_if_not_installed("L0Learn")
    data <- .fitSamplesDataset()
    window <- .fitSamplesWindow()
    # One context's trait shows the methods; each fits it on its own.
    fineMapped <- suppressWarnings(suppressMessages(fineMappingPipeline(
        data,
        methods = c("susie", "susieInf"),
        region = window,
        contexts = "brain",
        traitId = "g1",
        seed = 1L
    )))
    res <- suppressWarnings(suppressMessages(twasWeightsPipeline(
        data,
        methods = "fastDefault",
        fineMappingResult = fineMapped,
        region = window,
        contexts = "brain",
        traitId = "g1",
        seed = 1L
    )))
    expect_setequal(
        methodNames(res),
        c(
            "susie",
            "susieInf",
            "mrash",
            "enet",
            "lasso",
            "mcp",
            "scad",
            "l0learn"
        )
    )
    # Over a collection, on each of its studies.
    studies <- .fitSamplesTwoStudies()
    fineMappedBoth <- suppressWarnings(suppressMessages(fineMappingPipeline(
        studies,
        methods = c("susie", "susieInf"),
        region = window,
        contexts = "brain",
        traitId = "g1",
        seed = 1L
    )))
    across <- suppressWarnings(suppressMessages(twasWeightsPipeline(
        studies,
        methods = "fastDefault",
        fineMappingResult = fineMappedBoth,
        region = window,
        contexts = "brain",
        traitId = "g1",
        seed = 1L
    )))
    expect_setequal(methodNames(across), methodNames(res))
    expect_setequal(
        as.character(S4Vectors::mcols(across)$study),
        c("s", "s2")
    )
})

test_that("a preset runs without the fine-mapping methods it cannot read", {
    .tp_mockFits()
    skip_if_not_installed("pgenlibr")
    skip_if_not_installed("L0Learn")
    window <- .fitSamplesWindow()
    # One context's trait shows the methods; each fits it on its own.
    res <- expect_warning(
        suppressMessages(twasWeightsPipeline(
            .fitSamplesDataset(),
            methods = "fastDefault",
            region = window,
            contexts = "brain",
            traitId = "g1",
            seed = 1L
        )),
        "preset is skipping susie, susieInf"
    )
    expect_setequal(
        methodNames(res),
        c("mrash", "enet", "lasso", "mcp", "scad", "l0learn")
    )
    # Over a collection, once.
    warnings <- character()
    across <- withCallingHandlers(
        suppressMessages(twasWeightsPipeline(
            .fitSamplesTwoStudies(),
            methods = "fastDefault",
            region = window,
            contexts = "brain",
            traitId = "g1",
            seed = 1L
        )),
        warning = function(cnd) {
            warnings <<- c(warnings, conditionMessage(cnd))
            invokeRestart("muffleWarning")
        }
    )
    expect_equal(sum(str_detect(warnings, "preset is skipping")), 1L)
    expect_setequal(methodNames(across), methodNames(res))
})

test_that("on summary statistics a preset names the input's own defaults", {
    preset <- pecotmr:::.twasSumStatsPreset
    expect_null(preset("default"))
    expect_null(preset("fastDefault"))
    expect_null(preset(NULL))
    expect_equal(preset("lasso"), "lasso")
    expect_equal(preset(c("lasso", "prsCs")), c("lasso", "prsCs"))
    expect_equal(preset(list(lasso = list())), list(lasso = list()))
    seen <- list()
    local_mocked_bindings(
        .twasPipelineQtlSumStats = function(data, methods, ...) {
            seen <<- list(methods = methods)
            abort("reached the worker")
        },
        .package = "pecotmr"
    )
    # No warning that a preset's own methods keep too little: it names these.
    expect_error(
        twasWeightsPipeline(
            .tp_makeQtlSumStats(),
            methods = "fastDefault",
            fitRetention = "full"
        ),
        "reached the worker"
    )
    expect_null(seen$methods)
})

test_that(".twasNormalizeMethods: character methods go to .twasMethodLookup", {
    # Each case: a character `methods` (a preset or short names) and the
    # method list it expands to.
    cases <- list(
        preset = list(
            "fastDefault",
            names(pecotmr:::.twasMethodLookup("fastDefault"))
        ),
        shortNames = list(
            c("lasso", "enet"),
            c("lasso_weights", "enet_weights")
        )
    )
    for (label in names(cases)) {
        res <- pecotmr:::.twasNormalizeMethods(cases[[label]][[1L]])
        expect_equal(
            sort(names(res$methodList)),
            sort(cases[[label]][[2L]]),
            info = label
        )
    }
})

test_that(".twasNormalizeMethods: a methods record passes its kwargs through", {
    res <- pecotmr:::.twasNormalizeMethods(
        TwasWeightsMethodsParam(
            qtlDatasetMethods = list(lasso = list(), enet = list())
        ),
        inputKind = "QtlDataset"
    )
    expect_setequal(res$tokens, c("lasso", "enet"))
})

test_that(".twasNormalizeMethods: a bare named list is routed by path", {
    # It used to be refused so that options reached the engine checked.
    # They still do -- this call knows its input class, so the overrides go
    # into that path's slot and are checked there.
    ind <- pecotmr:::.twasNormalizeMethods(
        list(lasso = list(alpha = 0.5)),
        inputKind = "QtlDataset"
    )
    expect_equal(ind$tokens, "lasso")
    # The two paths of lasso reach different packages, so an argument for
    # one is refused on the other: `alpha` is glmnet's, not lassosum's.
    expect_error(
        pecotmr:::.twasNormalizeMethods(
            list(lasso = list(alpha = 0.5)),
            inputKind = "QtlSumStats"
        ),
        "unknown argument"
    )
})

test_that(".twasNormalizeMethods: unrecognised input type errors", {
    expect_error(
        pecotmr:::.twasNormalizeMethods(42L),
        "must be a character vector, a preset string, a named list"
    )
})

# ===========================================================================
# .twasCheckMethodCapabilities
# ===========================================================================

test_that(".twasCheckMethodCapabilities: empty token list is a no-op", {
    expect_silent(pecotmr:::.twasCheckMethodCapabilities(
        character(0),
        "QtlDataset"
    ))
})

test_that("capability check: an individual-only token on QtlDataset is fine", {
    expect_silent(pecotmr:::.twasCheckMethodCapabilities(
        c("lasso", "enet"),
        "QtlDataset"
    ))
    expect_silent(pecotmr:::.twasCheckMethodCapabilities(
        c("lasso", "enet"),
        "MultiStudyQtlDataset"
    ))
})

test_that("capability check: a sumstat-only token on QtlDataset errors", {
    # prsCs has sumstatImpl only -- not legal for QtlDataset.
    expect_error(
        pecotmr:::.twasCheckMethodCapabilities("prsCs", "QtlDataset"),
        "is sumstat-only"
    )
})

test_that("capability check: an individual-only token on QtlSumStats errors", {
    # dprVb has individualImpl only -- not legal for QtlSumStats.
    expect_error(
        pecotmr:::.twasCheckMethodCapabilities("dprVb", "QtlSumStats"),
        "is individual-only"
    )
})

test_that("capability check: an unknown token errors with the full menu", {
    expect_error(
        pecotmr:::.twasCheckMethodCapabilities("bogus", "QtlDataset"),
        "unknown method token"
    )
})

# ===========================================================================
# .twasAssertQcd
# ===========================================================================

.tw_makeSumStatsBare <- function(qcOptions = list()) {
    gr <- GenomicRanges::GRanges(
        "chr1",
        IRanges::IRanges(start = c(100L, 200L), width = 1L)
    )
    S4Vectors::mcols(gr) <- S4Vectors::DataFrame(
        SNP = c("rs1", "rs2"),
        A1 = c("A", "A"),
        A2 = c("G", "G"),
        Z = c(1, 2),
        N = c(100L, 100L)
    )
    gh <- new(
        "GenotypeHandle",
        path = "/tmp/x",
        format = "plink2",
        snpInfo = data.frame(),
        nSamples = 0L,
        sampleIds = character(),
        pgenPtr = NULL
    )
    GwasSumStats(
        studyName = "g1",
        entry = list(gr),
        genome = "hg19",
        ldReference = gh,
        qcOptions = qcOptions
    )
}

test_that(".twasAssertQcd: errors when qcOptions is empty", {
    ss <- .tw_makeSumStatsBare()
    expect_error(
        pecotmr:::.twasAssertQcd(ss),
        "has no QC record"
    )
})

test_that(".twasAssertQcd: passes when qcOptions is populated", {
    ss <- .tw_makeSumStatsBare(qcOptions = list(step1 = "ok"))
    expect_silent(pecotmr:::.twasAssertQcd(ss))
})

# ===========================================================================
# estimateSparsity
# ===========================================================================

context("twasWeights internal helpers (extra)")

# ===========================================================================
# .twasFineMappingFits
# ===========================================================================

.tw_makeFmEntry <- function(method_tag = "susie", n = 3) {
    FineMappingRow(
        variantIds = sprintf("chr1:%d:A:G", 100L * seq_len(n)),
        susieFit = list(payload = method_tag),
        topLoci = data.frame(
            variant_id = sprintf("chr1:%d:A:G", 100L * seq_len(n)),
            pip = seq(0.9, by = -0.1, length.out = n),
            stringsAsFactors = FALSE
        )
    )
}

test_that(".twasFineMappingFits: NULL input returns an empty list", {
    out <- pecotmr:::.twasFineMappingFits(
        NULL,
        studyName = "s1",
        context = "c1",
        trait = "t1"
    )
    expect_equal(out, list())
})

test_that(".twasFineMappingFits: refuses a non-result input", {
    expect_error(
        pecotmr:::.twasFineMappingFits(
            "not_a_result",
            studyName = "s1",
            context = "c1",
            trait = "t1"
        ),
        "Must inherit from class 'FineMappingResultBase'"
    )
})

test_that(".twasFineMappingFits pulls the matching tuple's susie fit", {
    e_susie <- .tw_makeFmEntry("susie")
    e_susieInf <- .tw_makeFmEntry("susieInf")
    res <- QtlFineMappingResult(
        studyName = c("s1", "s1"),
        context = c("c1", "c1"),
        trait = c("t1", "t1"),
        method = c("susie", "susieInf"),
        entry = list(e_susie, e_susieInf)
    )
    out <- pecotmr:::.twasFineMappingFits(
        res,
        studyName = "s1",
        context = "c1",
        trait = "t1"
    )
    expect_true("susie" %in% names(out))
    expect_true("susieInf" %in% names(out))
    expect_equal(out$susie$payload, "susie")
    expect_equal(out$susieInf$payload, "susieInf")
})

test_that(".twasFineMappingFits: returns empty list when no tuple matches", {
    res <- QtlFineMappingResult(
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "susie",
        entry = list(.tw_makeFmEntry("susie"))
    )
    out <- pecotmr:::.twasFineMappingFits(
        res,
        studyName = "ghost",
        context = "c1",
        trait = "t1"
    )
    expect_equal(out, list())
})

test_that(".twasFineMappingFits: ignores non-susie methods (e.g. lasso)", {
    e <- .tw_makeFmEntry("susie")
    e_lasso <- .tw_makeFmEntry("lasso")
    res <- QtlFineMappingResult(
        studyName = c("s1", "s1"),
        context = c("c1", "c1"),
        trait = c("t1", "t1"),
        method = c("susie", "lasso"),
        entry = list(e, e_lasso)
    )
    out <- pecotmr:::.twasFineMappingFits(
        res,
        studyName = "s1",
        context = "c1",
        trait = "t1"
    )
    # Only susie is a fine-mapping method.
    expect_equal(names(out), "susie")
})

# ===========================================================================
# Multi-region / jointRegions (P3)
# ===========================================================================

test_that(".twasRegionLabel / .twasFitsForRegion select per-region fits", {
    rg <- GenomicRanges::GRanges("chr1", IRanges::IRanges(100, 350))
    expect_equal(pecotmr:::.twasRegionLabel(rg), "chr1:100-350")
    expect_equal(pecotmr:::.twasRegionLabel(NULL), "cis")
    fits <- list(susie = list(region1 = "f1", region2 = "f2"))
    expect_equal(pecotmr:::.twasFitsForRegion(fits, 2L, 2L), list(susie = "f2"))
    # single block returns the fits unchanged
    expect_identical(pecotmr:::.twasFitsForRegion(fits, 1L, 1L), fits)
    # a non-region-list fit cannot align to a block and is dropped
    expect_length(
        pecotmr:::.twasFitsForRegion(
            list(susie = list(alpha = 1, pip = 2)),
            1L,
            2L
        ),
        0L
    )
})

test_that(".twasMergeRegionEntries stacks weights, builds a per-region CV", {
    mk <- function(vids, w, rsq) {
        TwasWeightsRow(
            variantIds = vids,
            weights = w,
            cvResult = list(
                samplePartition = NULL,
                predictions = NULL,
                metrics = c(rsq = rsq, pval = 0.01)
            )
        )
    }
    e1 <- mk(c("chr1:100:A:G", "chr1:200:A:G"), c(0.1, 0.2), 0.3)
    e2 <- mk(c("chr1:300:A:G", "chr1:400:A:G"), c(0.3, 0.4), 0.5)
    m <- pecotmr:::.twasMergeRegionEntries(
        list(e1, e2),
        c("chr1:1-100", "chr1:200-300")
    )
    # The merge yields a TwasWeightsRow.
    expect_s4_class(m, "TwasWeightsRow")
    expect_equal(
        pecotmr:::.twrPartsVariantIds(m),
        c("chr1:100:A:G", "chr1:200:A:G", "chr1:300:A:G", "chr1:400:A:G")
    )
    expect_equal(unname(weights(m)), c(0.1, 0.2, 0.3, 0.4))
    cv <- cvResult(m)
    expect_s3_class(cv, "data.frame")
    expect_equal(cv$region, c("chr1:1-100", "chr1:200-300"))
    expect_equal(cv$rsq, c(0.3, 0.5))
    expect_equal(names(methodFits(m)), c("chr1:1-100", "chr1:200-300"))
})

test_that(".twasMergeRegionEntries returns a single entry unchanged", {
    e <- TwasWeightsRow(variantIds = "chr1:100:A:G", weights = 0.5)
    expect_identical(
        pecotmr:::.twasMergeRegionEntries(list(e), "chr1:1-100"),
        e
    )
})

test_that(".twasMergeRegionEntries rbinds matrix weights across regions", {
    mk <- function(vids, w) {
        TwasWeightsRow(variantIds = vids, weights = w)
    }
    m1 <- matrix(
        c(0.1, 0.2, 0.3, 0.4),
        nrow = 2L,
        dimnames = list(c("chr1:100:A:G", "chr1:200:A:G"), c("cA", "cB"))
    )
    m2 <- matrix(
        c(0.5, 0.6, 0.7, 0.8),
        nrow = 2L,
        dimnames = list(c("chr1:300:A:G", "chr1:400:A:G"), c("cA", "cB"))
    )
    m <- pecotmr:::.twasMergeRegionEntries(
        list(mk(rownames(m1), m1), mk(rownames(m2), m2)),
        c("r1", "r2")
    )
    w <- weights(m)
    # Matrix weights stack by ROW -- one row per variant, contexts preserved
    # as columns. The vector branch would have flattened this to length 8.
    expect_true(is.matrix(w))
    expect_equal(dim(w), c(4L, 2L))
    expect_equal(colnames(w), c("cA", "cB"))
    expect_equal(
        rownames(w),
        c(
            "chr1:100:A:G",
            "chr1:200:A:G",
            "chr1:300:A:G",
            "chr1:400:A:G"
        )
    )
    expect_equal(unname(w[, "cA"]), c(0.1, 0.2, 0.5, 0.6))
    expect_equal(unname(w[, "cB"]), c(0.3, 0.4, 0.7, 0.8))
    expect_equal(names(methodFits(m)), c("r1", "r2"))
})

test_that("ser and fsusie resolve to their registered weight extractors", {
    res <- pecotmr:::.twasNormalizeCharMethods(c("ser", "fsusie"))
    expect_equal(res$tokens, c("ser", "fsusie"))
    expect_equal(attr(res$methodList$ser_weights, "impl"), "serWeights")
    expect_equal(attr(res$methodList$fsusie_weights, "impl"), "fsusieWeights")
})

test_that("twasWeightsPipeline(QtlDataset): region is a GRanges", {
    # Given in R, a window is a GRanges; a string or a table is refused rather
    # than read, so its base is never in doubt.
    expect_error(
        twasWeightsPipeline(
            .tp_makeQtlDataset(traits = "ENSG_A"),
            methods = list(lasso = list()),
            region = "chr1:1-2000"
        ),
        "`region` must be a GRanges (got character)",
        fixed = TRUE
    )
})

test_that("twasWeightsPipeline(QtlDataset): region + cisWindow is rejected", {
    qd <- .tp_makeQtlDataset(traits = "ENSG_A")
    expect_error(
        twasWeightsPipeline(
            qd,
            methods = list(lasso = list()),
            region = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 2000)),
            cisWindow = 1000L
        ),
        "either `region` or `cisWindow`"
    )
})

test_that("twasWeightsPipeline: per-region and joint fits span both regions", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    mockArgs <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockIndividualWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    regions <- GenomicRanges::GRanges(
        "chr1",
        IRanges::IRanges(c(50L, 1050L), c(1050L, 2050L))
    )
    # jointRegions = FALSE concatenates per-region weights; TRUE fits one
    # concatenated block.
    for (jointRegions in c(FALSE, TRUE)) {
        info <- str_c("jointRegions = ", jointRegions)
        res <- suppressMessages(twasWeightsPipeline(
            qd,
            methods = list(lasso = list()),
            traitId = "ENSG_A",
            region = regions,
            jointRegions = jointRegions,
            estimatePi = FALSE,
            verbose = 0,
            crossValidationParam = CrossValidationParam(folds = 0),
            ensembleParam = EnsembleParam()
        ))
        expect_true(is(res, "TwasWeights"), info = info)
        # 1 ctx x 1 trait x 1 method -> a single row.
        expect_equal(nrow(res), 1L, info = info)
        w <- weights(
            res,
            studyName = "study1",
            context = "brain",
            trait = "ENSG_A",
            method = "lasso"
        )
        # union of both sub-ranges (v1..v10 + v11..v20).
        expect_equal(length(w), 20L, info = info)
    }
})

test_that("mr.mash with jointRegions = FALSE joins per-region weights", {
    # One trait over two contexts is the multivariate group mr.mash fits.
    qd <- .tp_makeQtlDataset(contexts = c("brain", "liver"), traits = "ENSG_A")
    mockArgs <- c(
        list(
            .handleDosage = .tp_mockExtractor(),
            mrmashWeights = function(X, Y, ...) {
                matrix(
                    0,
                    nrow = ncol(X),
                    ncol = ncol(Y),
                    dimnames = list(colnames(X), colnames(Y))
                )
            }
        ),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    regions <- GenomicRanges::GRanges(
        "chr1",
        IRanges::IRanges(c(50L, 1050L), c(1050L, 2050L))
    )
    res <- suppressMessages(suppressWarnings(twasWeightsPipeline(
        qd,
        methods = "mrmash",
        jointSpecification = "context",
        traitId = "ENSG_A",
        region = regions,
        jointRegions = FALSE,
        estimatePi = FALSE,
        verbose = 0,
        crossValidationParam = CrossValidationParam(folds = 0),
        ensembleParam = EnsembleParam()
    )))
    expect_s4_class(res, "TwasWeights")
    # 2 contexts x 1 trait = 2 rows, each concatenated over the regions.
    expect_equal(nrow(res), 2L)
    w <- weights(
        res,
        studyName = "study1",
        context = "brain",
        trait = "ENSG_A",
        method = "mrmash"
    )
    expect_equal(NROW(w), 20L)
})

# ===========================================================================
# fineMapping -> TWAS cross-validation handoff: .twasCvResultFor merges the
# per-method cvResult stashed on a fine-mapping tuple's entries, so the TWAS
# run adopts that partition + predictions instead of refitting the
# handed-over methods.
# ===========================================================================

test_that(".twasCvResultFor merges each method's cvResult over a tuple", {
    tl <- data.frame(
        variant_id = "chr1:100:A:G",
        pip = 0.5,
        stringsAsFactors = FALSE
    )
    part <- data.frame(Sample = c("s1", "s2"), Fold = c(1L, 2L))
    mkCv <- function(key) {
        list(
            samplePartition = part,
            prediction = setNames(
                list(matrix(0, 2, 1)),
                paste0(key, "_predicted")
            ),
            performance = setNames(
                list(matrix(0, 1, 6)),
                paste0(key, "_performance")
            )
        )
    }
    eSusie <- FineMappingRow(
        "chr1:100:A:G",
        list(),
        tl,
        cvResult = mkCv("susie")
    )
    eInf <- FineMappingRow(
        "chr1:100:A:G",
        list(),
        tl,
        cvResult = mkCv("susie_inf")
    )
    fmr <- QtlFineMappingResult(
        studyName = c("S", "S"),
        context = c("C", "C"),
        trait = c("T", "T"),
        method = c("susie", "susieInf"),
        entry = list(eSusie, eInf)
    )
    merged <- pecotmr:::.twasCvResultFor(fmr, "S", "C", "T")
    expect_setequal(
        names(merged$prediction),
        c("susie_predicted", "susie_inf_predicted")
    )
    expect_setequal(
        names(merged$performance),
        c("susie_performance", "susie_inf_performance")
    )
    expect_identical(merged$samplePartition, part)
})

test_that(".twasCvResultFor returns NULL when no entry carries CV", {
    tl <- data.frame(
        variant_id = "chr1:100:A:G",
        pip = 0.5,
        stringsAsFactors = FALSE
    )
    e <- FineMappingRow("chr1:100:A:G", list(), tl)
    fmr <- QtlFineMappingResult(
        studyName = "S",
        context = "C",
        trait = "T",
        method = "susie",
        entry = list(e)
    )
    expect_null(pecotmr:::.twasCvResultFor(fmr, "S", "C", "T"))
})

test_that(".unpackMashPrior routes a MashPrior into the CV arguments", {
    unpack <- pecotmr:::.unpackMashPrior
    priors <- list(context = mashPriorPayload())
    sp <- data.frame(
        Sample = paste0("s", 1:6),
        Fold = rep(1:3, each = 2),
        stringsAsFactors = FALSE
    )
    spX <- data.frame(
        Sample = paste0("s", 1:6),
        Fold = rep(c(1, 2), 3),
        stringsAsFactors = FALSE
    )
    pf <- list(priors, priors, priors)

    # NULL -> no priors, but the explicitly supplied partition is preserved.
    r1 <- unpack(NULL, sp)
    expect_null(r1$priors)
    expect_identical(r1$samplePartition, sp)

    # full-only.
    r2 <- unpack(MashPrior(fullFit = priors), NULL)
    expect_identical(r2$priors$full, priors)
    expect_null(r2$priors$folds)

    # cv -> per-fold priors + the partition the priors were computed on.
    mpC <- MashPrior(cvFits = list(samplePartition = sp, perFoldFits = pf))
    r3 <- unpack(mpC, NULL)
    expect_null(r3$priors$full)
    expect_length(r3$priors$folds, 3L)
    expect_identical(r3$samplePartition, sp)

    expect_identical(unpack(mpC, sp[6:1, ])$samplePartition, sp[6:1, ])
    expect_error(unpack(mpC, spX), "same fold partition")

    # A non-MashPrior is rejected.
    expect_error(unpack(priors), "MashPrior")
})

test_that("a group takes the prior over its axes, on its own conditions", {
    U <- matrix(c(4, 1, 2, 1, 5, 3, 2, 3, 6), 3L, 3L)
    priors <- list(
        context = mashPriorPayload(
            c("brain", "liver", "lung"),
            U = list(a = U)
        ),
        trait = list_assign(
            mashPriorPayload(c("brain", "liver", "lung"), U = list(a = U)),
            axes = "trait"
        )
    )
    cond <- data.frame(study = "s1", context = c("lung", "brain"), trait = "g")
    out <- pecotmr:::.mashPriorForGroup(
        priors,
        cond,
        "context",
        c("Y_lung", "Y_brain")
    )
    expect_equal(
        out$U$a,
        matrix(
            c(6, 2, 2, 4),
            2L,
            2L,
            dimnames = list(c("Y_lung", "Y_brain"), c("Y_lung", "Y_brain"))
        )
    )
})

test_that("a group takes the residual correlation on its conditions", {
    V <- matrix(c(1, 0.2, 0.3, 0.2, 1, 0.4, 0.3, 0.4, 1), 3L, 3L)
    # On the z scale U is divided by sqrt(n_k n_l); the residual correlation,
    # a correlation, is taken as it is.
    prior <- list_assign(
        mashPriorPayload(
            c("brain", "liver", "lung"),
            U = list(a = diag(3)),
            alpha = 1,
            n = c(100, 400, 900)
        ),
        residualCorrelation = V
    )
    cond <- data.frame(study = "s1", context = c("lung", "brain"), trait = "g")
    labels <- c("Y_lung", "Y_brain")
    out <- pecotmr:::.mashPriorForGroup(
        list(context = prior),
        cond,
        "context",
        labels
    )
    expect_equal(
        out$residualCorrelation,
        matrix(c(1, 0.3, 0.3, 1), 2L, 2L, dimnames = list(labels, labels))
    )
    # A prior from an earlier mashPipeline() has none, and passes none on.
    earlier <- pecotmr:::.mashPriorForGroup(
        list(context = discard_at(prior, "residualCorrelation")),
        cond,
        "context",
        labels
    )
    expect_named(earlier, c("U", "w"))
})

test_that("a prior fitted on the z scale is put on the per-SD scale", {
    U <- list(a = matrix(c(4, 2, 2, 9), 2L, 2L))
    cond <- data.frame(study = "s1", context = c("brain", "liver"), trait = "g")
    n <- c(100, 400)
    expected <- U$a / sqrt(outer(n, n))
    onZ <- mashPriorPayload(U = U, alpha = 1, n = n)
    expect_equal(
        unname(
            pecotmr:::.mashPriorForGroup(
                list(context = onZ),
                cond,
                "context",
                NULL
            )$U$a
        ),
        expected
    )
    # The z scale is divided by sqrt(n) whatever alpha was: Shat is 1 there.
    zScale <- mashPriorPayload(U = U, inputScale = "z", n = n)
    expect_equal(
        unname(
            pecotmr:::.mashPriorForGroup(
                list(context = zScale),
                cond,
                "context",
                NULL
            )$U$a
        ),
        expected
    )
    # A per-SD prior (standardized, alpha = 0) is taken as it is, no N needed.
    perSd <- mashPriorPayload(U = U, n = NA)
    expect_equal(
        unname(
            pecotmr:::.mashPriorForGroup(
                list(context = perSd),
                cond,
                "context",
                NULL
            )$U$a
        ),
        U$a
    )
    expect_error(
        pecotmr:::.mashPriorForGroup(
            list(context = list_assign(onZ, conditions = perSd$conditions)),
            cond,
            "context",
            NULL
        ),
        "carried no N"
    )
})

test_that("a group no prior covers, or several do, is an error", {
    prior <- mashPriorPayload()
    cond <- data.frame(study = "s1", context = c("brain", "heart"), trait = "g")
    expect_error(
        pecotmr:::.mashPriorForGroup(
            list(context = prior),
            cond,
            "context",
            NULL
        ),
        str_c(
            "none of its priors \\(context\\) is over the axes context and ",
            "the conditions brain, heart"
        )
    )
    covered <- data.frame(
        study = "s1",
        context = c("brain", "liver"),
        trait = "g"
    )
    expect_error(
        pecotmr:::.mashPriorForGroup(
            list(context = prior, again = prior),
            covered,
            "context",
            NULL
        ),
        "more than one of its priors"
    )
    # A prior over other axes is not a candidate.
    expect_error(
        pecotmr:::.mashPriorForGroup(
            list(context = prior),
            covered,
            "trait",
            NULL
        ),
        "none of its priors"
    )
    # Nor is one whose scope, on an axis it pools, leaves the group out.
    scoped <- list_assign(prior, scope = list(study = "s2"))
    expect_error(
        pecotmr:::.mashPriorForGroup(
            list(context = scoped),
            covered,
            "context",
            NULL
        ),
        "none of its priors"
    )
    expect_length(
        pecotmr:::.mashPriorForGroup(
            list(context = list_assign(prior, scope = list(study = "s1"))),
            covered,
            "context",
            NULL
        )$U,
        1L
    )
})

# ===========================================================================
# Additional coverage: rbind/region-merge helpers, normalize/capability
# helpers, FM-fit lookups, solver fallbacks, ensembleWeights error branches,
# QtlDataset/QtlSumStats method branches, and the MultiStudyQtlDataset method.
# ===========================================================================

.tp_tw <- function(
    studyName = "S",
    context = "c1",
    trait = "t1",
    method = "lasso",
    vid = "chr1:100:A:G",
    w = 0.5,
    jointContexts = NULL
) {
    TwasWeights(
        studyName = studyName,
        context = context,
        trait = trait,
        method = method,
        entry = list(TwasWeightsRow(variantIds = vid, weights = w)),
        jointContexts = jointContexts
    )
}

# -----------------------------------------------------------------------------
# .rbindTwasWeights
# -----------------------------------------------------------------------------

test_that(".rbindTwasWeights joins two collections, refuses other classes", {
    out <- pecotmr:::.rbindTwasWeights(
        .tp_tw(method = "lasso"),
        .tp_tw(method = "enet")
    )
    expect_s4_class(out, "TwasWeights")
    # One gene: its two methods share a row.
    expect_equal(nrow(out), 1L)
    expect_setequal(methodNames(out), c("lasso", "enet"))
    expect_error(
        pecotmr:::.rbindTwasWeights(list(), .tp_tw()),
        "Must inherit from class 'TwasWeights'"
    )
})

test_that("combineTwasWeights binds variadic and list forms; guards inputs", {
    tw1 <- .tp_tw(trait = "g1")
    tw2 <- .tp_tw(trait = "g2")
    tw3 <- .tp_tw(trait = "g3")
    expect_equal(nrow(combineTwasWeights(tw1, tw2)), 2L) # variadic
    # single list
    expect_equal(nrow(combineTwasWeights(list(tw1, tw2, tw3))), 3L)
    expect_equal(nrow(combineTwasWeights(tw1)), 1L) # single -> as-is
    expect_s4_class(combineTwasWeights(tw1, tw2), "TwasWeights")
    expect_error(combineTwasWeights(), "nothing to combine")
    expect_error(combineTwasWeights(tw1, "nope"), "must be a TwasWeights")
})

# -----------------------------------------------------------------------------
# .twasMergeRegionEntries / .twasFitsForRegion (multi-region entry merge and
# per-region fit selection)
# -----------------------------------------------------------------------------

test_that(".twasMergeRegionEntries: all-NULL entries -> NULL", {
    expect_null(pecotmr:::.twasMergeRegionEntries(
        list(NULL, NULL),
        c("a", "b")
    ))
})
# (.twasFitsForRegion per-region selection is covered by the existing
#  ".twasRegionLabel / .twasFitsForRegion select per-region fits" test.)

# -----------------------------------------------------------------------------
# .twasNormalizeMethods / .twasTokensFromMethodList / .twasIsMultivariateToken
# -----------------------------------------------------------------------------

test_that(".twasTokensFromMethodList: an unknown snake key stays bare", {
    toks <- pecotmr:::.twasTokensFromMethodList(
        list(susie_inf_weights = list(), totally_made_up_weights = list())
    )
    expect_true("susieInf" %in% toks) # known mapping
    expect_true("totally_made_up" %in% toks) # unknown -> fallback
})

test_that(".twasIsMultivariateToken: TWAS, FM and unknown tokens", {
    expect_true(pecotmr:::.twasIsMultivariateToken("mrmash")) # TWAS table
    expect_true(pecotmr:::.twasIsMultivariateToken("mvsusie")) # FM table
    expect_false(pecotmr:::.twasIsMultivariateToken("lasso"))
    expect_false(pecotmr:::.twasIsMultivariateToken("nonexistent"))
})

# -----------------------------------------------------------------------------
# .twasFineMappingFitFor / .twasCvResultFor
# -----------------------------------------------------------------------------

test_that(".twasFineMappingFitFor: NULL fineMappingResult -> NULL", {
    expect_null(pecotmr:::.twasFineMappingFitFor(
        NULL,
        "S",
        "c1",
        "t1",
        "susie"
    ))
})

test_that(".twasCvResultFor: NULL / non-FMR / no-match all return NULL", {
    expect_null(pecotmr:::.twasCvResultFor(NULL, "S", "c1", "t1"))
    expect_null(pecotmr:::.twasCvResultFor(list(a = 1), "S", "c1", "t1"))
    fmr <- .tp_makeStubFineMappingResult(
        studyName = "study1",
        contexts = "brain",
        traits = "ENSG_A",
        method = "susie"
    )
    expect_null(pecotmr:::.twasCvResultFor(fmr, "study1", "brain", "OTHER"))
})

test_that(".twasCvResultFor unwraps a per-region cvResult list", {
    sp <- data.frame(
        Sample = paste0("s", 1:4),
        Fold = rep(1:2, 2),
        stringsAsFactors = FALSE
    )
    nested <- list(
        region1 = list(
            samplePartition = sp,
            prediction = list(
                susie_predicted = matrix(
                    0,
                    4,
                    1,
                    dimnames = list(paste0("s", 1:4), NULL)
                )
            ),
            performance = list(susie_performance = matrix(0, 1, 6))
        )
    )
    entry <- FineMappingRow(
        variantIds = "chr1:100:A:G",
        susieFit = list(),
        topLoci = data.frame(variant_id = "chr1:100:A:G", pip = 0.9),
        cvResult = nested
    )
    fmr <- QtlFineMappingResult(
        studyName = "S",
        context = "c1",
        trait = "t1",
        method = "susie",
        entry = list(entry)
    )
    out <- pecotmr:::.twasCvResultFor(fmr, "S", "c1", "t1")
    expect_false(is.null(out))
    expect_identical(out$samplePartition, sp)
    expect_true("susie_predicted" %in% names(out$prediction))
})

# -----------------------------------------------------------------------------
# Ensemble stacking solver fallbacks (quadprog + lbfgsb: failure & all-zero)
# -----------------------------------------------------------------------------

test_that(".solveEnsembleQuadprog: failure or all-zero gives equal weights", {
    P <- matrix(rnorm(20), 10, 2)
    y <- rnorm(10)
    local_mocked_bindings(
        solve.QP = function(...) stop("boom"),
        .package = "pecotmr"
    )
    expect_warning(
        z <- pecotmr:::.solveEnsembleQuadprog(P, y, 2L),
        "QP solver failed"
    )
    expect_equal(z, c(0.5, 0.5))
    local_mocked_bindings(
        solve.QP = function(...) list(solution = c(0, 0)),
        .package = "pecotmr"
    )
    expect_warning(z2 <- pecotmr:::.solveEnsembleQuadprog(P, y, 2L), "all-zero")
    expect_equal(z2, c(0.5, 0.5))
})

test_that(".solveEnsembleLbfgsb: failure or all-zero gives equal weights", {
    P <- matrix(rnorm(20), 10, 2)
    y <- rnorm(10)
    local_mocked_bindings(
        optim = function(...) stop("boom"),
        .package = "pecotmr"
    )
    expect_warning(
        z <- pecotmr:::.solveEnsembleLbfgsb(P, y, 2L),
        "L-BFGS-B solver failed"
    )
    expect_equal(z, c(0.5, 0.5))
    local_mocked_bindings(
        optim = function(...) list(par = c(0, 0)),
        .package = "pecotmr"
    )
    expect_warning(z2 <- pecotmr:::.solveEnsembleLbfgsb(P, y, 2L), "all-zero")
    expect_equal(z2, c(0.5, 0.5))
})

# -----------------------------------------------------------------------------
# ensembleWeights: error branches and the single-valid-method path
# -----------------------------------------------------------------------------

.tp_predBlock <- function(n = 30L, methods = c("a", "b")) {
    samp <- paste0("s", seq_len(n))
    setNames(
        map(methods, function(.) {
            matrix(rnorm(n), n, 1, dimnames = list(samp, NULL))
        }),
        paste0(methods, "_predicted")
    )
}

test_that("ensembleWeights: multi-dataset input validation errors", {
    pb <- .tp_predBlock()
    y <- rnorm(30)
    expect_error(
        ensembleWeights(cvResults = list(), Y = list(y)),
        "non-empty list"
    )
    expect_error(
        ensembleWeights(
            cvResults = list(list(prediction = pb), list(prediction = pb)),
            Y = list(y, y),
            twasWeightList = list(list())
        ), # wrong length
        "must be a list of the same length"
    )
    expect_error(
        ensembleWeights(
            cvResults = list(list(prediction = pb), list(foo = 1)),
            Y = list(y, y)
        ),
        "does not contain"
    )
})

test_that("ensembleWeights: unnamed prediction list errors", {
    pb <- .tp_predBlock()
    names(pb) <- NULL
    expect_error(
        ensembleWeights(cvResults = list(prediction = pb), Y = rnorm(30)),
        "must be a named list"
    )
})

test_that("ensembleWeights: too few complete observations errors", {
    samp <- paste0("s", 1:2) # 2 obs < K + 1 = 3
    pb <- list(
        a_predicted = matrix(rnorm(2), 2, 1, dimnames = list(samp, NULL)),
        b_predicted = matrix(rnorm(2), 2, 1, dimnames = list(samp, NULL))
    )
    expect_error(
        ensembleWeights(
            cvResults = list(prediction = pb),
            Y = setNames(rnorm(2), samp)
        ),
        "Too few complete observations"
    )
})

test_that("ensembleWeights: the one method with signal gets full weight", {
    samp <- paste0("s", 1:30)
    y <- rnorm(30)
    names(y) <- samp
    pb <- list(
        a_predicted = matrix(
            y + rnorm(30, sd = 0.1),
            30,
            1,
            dimnames = list(samp, NULL)
        ),
        b_predicted = matrix(0, 30, 1, dimnames = list(samp, NULL))
    ) # flat
    res <- suppressMessages(ensembleWeights(
        cvResults = list(prediction = pb),
        Y = y
    ))
    expect_equal(unname(res$methodCoef[["a"]]), 1)
    expect_equal(unname(res$methodCoef[["b"]]), 0)
})

test_that("ensembleWeights warns on a non-list or mismatched twasWeightList", {
    samp <- paste0("s", 1:30)
    y <- rnorm(30)
    names(y) <- samp
    pb <- list(
        a_predicted = matrix(
            y + rnorm(30, sd = .3),
            30,
            1,
            dimnames = list(samp, NULL)
        ),
        b_predicted = matrix(
            y + rnorm(30, sd = .5),
            30,
            1,
            dimnames = list(samp, NULL)
        )
    )
    # twasWeightList[[1]] empty -> warns and skips the weight combination.
    expect_warning(
        r1 <- ensembleWeights(
            cvResults = list(prediction = pb),
            Y = y,
            twasWeightList = list()
        ),
        "empty or not a list"
    )
    expect_null(r1$ensembleTwasWeights)
    # Unnamed weights of another shape cannot be aligned: warn + skip.
    wl <- list(
        a_weights = matrix(0.1, 3, 1),
        b_weights = matrix(0.1, 2, 1)
    )
    expect_warning(
        ensembleWeights(
            cvResults = list(prediction = pb),
            Y = y,
            twasWeightList = wl
        ),
        "inconsistent dimensions"
    )
    # Named weights on other variants are refused.
    ids <- sprintf("chr1:%d:A:G", 100L * (1:3))
    named <- list(
        a_weights = matrix(0.1, 3, 1, dimnames = list(ids, NULL)),
        b_weights = matrix(0.1, 2, 1, dimnames = list(ids[1:2], NULL))
    )
    expect_error(
        ensembleWeights(
            cvResults = list(prediction = pb),
            Y = y,
            twasWeightList = named
        ),
        "variant names do not match"
    )
})

test_that("ensembleWeights adds methods' weights by variant, not position", {
    samp <- paste0("s", 1:30)
    set.seed(4)
    y <- set_names(rnorm(30), samp)
    pb <- list(
        a_predicted = matrix(
            y + rnorm(30, sd = .3),
            30,
            1,
            dimnames = list(samp, NULL)
        ),
        b_predicted = matrix(
            y + rnorm(30, sd = .5),
            30,
            1,
            dimnames = list(samp, NULL)
        )
    )
    ids <- sprintf("chr1:%d:A:G", 100L * (1:3))
    wa <- set_names(c(1, 2, 3), ids)
    wb <- set_names(c(10, 20, 30), ids)
    inOrder <- ensembleWeights(
        cvResults = list(prediction = pb),
        Y = y,
        twasWeightList = list(a_weights = wa, b_weights = wb)
    )
    reordered <- ensembleWeights(
        cvResults = list(prediction = pb),
        Y = y,
        twasWeightList = list(a_weights = wa, b_weights = rev(wb))
    )
    expect_identical(
        reordered$ensembleTwasWeights,
        inOrder$ensembleTwasWeights
    )
    expect_named(inOrder$ensembleTwasWeights, ids)
    zeta <- inOrder$methodCoef
    expect_equal(
        unname(inOrder$ensembleTwasWeights),
        unname(zeta[["a"]] * wa + zeta[["b"]] * wb)
    )
})

# -----------------------------------------------------------------------------
# twasWeightsPipeline(QtlDataset): remaining branches
# -----------------------------------------------------------------------------

test_that("QtlDataset: CrossValidationParam(fitFullData) reaches the engine", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    cap <- new.env(parent = emptyenv())
    local_mocked_bindings(
        .twasQdsUnivariateWork = function(grid, marker, ...) {
            cap$marker <- marker
            abort("captured")
        },
        .package = "pecotmr"
    )
    expect_error(
        twasWeightsPipeline(
            qd,
            methods = list(lasso = list()),
            cisWindow = 1000L,
            verbose = 0,
            crossValidationParam = CrossValidationParam(
                folds = 2,
                fitFullData = FALSE
            )
        ),
        "captured"
    )
    cfg <- pecotmr:::.jpConfig(cap$marker)
    expect_false(cfg$crossValidationParam$fitFullData)
    # One home for the setting: the marker no longer carries a second copy.
    expect_null(cfg$fitFullData)
})

test_that("a mashPrior without mrmash warns and is ignored", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    mockArgs <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockIndividualWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    expect_warning(
        suppressMessages(twasWeightsPipeline(
            qd,
            methods = list(lasso = list()),
            mashPrior = MashPrior(fullFit = list(context = mashPriorPayload())),
            cisWindow = 1000L,
            estimatePi = FALSE,
            verbose = 0,
            crossValidationParam = CrossValidationParam(folds = 0),
            ensembleParam = EnsembleParam()
        )),
        "not among `methods`"
    )
})

test_that("a full mashPrior reaches mr.mash's arguments", {
    qd <- .tp_makeQtlDataset(contexts = c("brain", "liver"), traits = "ENSG_A")
    # The prior's rows run liver, brain; the group's columns brain, liver.
    prior <- mashPriorPayload(
        c("liver", "brain"),
        U = list(comp = diag(c(1, 2)))
    )
    captured <- NULL
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        mrmashWeights = function(X, Y, ...) {
            dots <- list(...)
            captured <<- dots$dataDrivenPriorMatrices
            matrix(
                0,
                ncol(X),
                ncol(Y),
                dimnames = list(colnames(X), colnames(Y))
            )
        },
        .package = "pecotmr"
    )
    suppressMessages(suppressWarnings(twasWeightsPipeline(
        qd,
        methods = list(mrmash = list()),
        jointSpecification = "context",
        mashPrior = MashPrior(fullFit = list(context = prior)),
        cisWindow = 1000L,
        estimatePi = FALSE,
        verbose = 0,
        crossValidationParam = CrossValidationParam(folds = 0),
        ensembleParam = EnsembleParam()
    )))
    cx <- c("brain", "liver")
    expect_equal(
        captured,
        list(
            U = list(comp = diag(c(2, 1)) |> `dimnames<-`(list(cx, cx))),
            w = prior$w
        )
    )
})

test_that("a summary-statistics mr.mash group takes its own prior", {
    ss <- .tp_makeQtlSumStats(n_entries = 2L)
    # The prior's rows run c2, c1, and it was fitted on the z scale
    # (alpha = 1), so the group takes them reordered and divided by
    # sqrt(n_k n_l); the trait prior is over other axes and is passed by.
    U <- matrix(c(4, 1, 1, 9), 2L, 2L)
    n <- c(400, 100)
    priors <- list(
        context = mashPriorPayload(
            c("c2", "c1"),
            U = list(comp = U),
            alpha = 1,
            n = n
        ),
        trait = list_assign(mashPriorPayload(c("c1", "c2")), axes = "trait")
    )
    captured <- NULL
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        mrmashRssWeights = function(stat, ldReference, ...) {
            captured <<- list(
                prior = list(...)$dataDrivenPriorMatrices,
                labels = colnames(stat$z)
            )
            matrix(
                0,
                length(stat$variantNames),
                ncol(stat$z),
                dimnames = list(stat$variantNames, colnames(stat$z))
            )
        },
        .package = "pecotmr"
    )
    suppressMessages(suppressWarnings(twasWeightsPipeline(
        ss,
        methods = "mrmash",
        jointSpecification = "context",
        mashPrior = MashPrior(fullFit = priors),
        verbose = 0
    )))
    labels <- captured$labels
    expect_equal(
        captured$prior,
        list(
            U = list(
                comp = `dimnames<-`(
                    U[2:1, 2:1] / sqrt(outer(n[2:1], n[2:1])),
                    list(labels, labels)
                )
            ),
            w = priors$context$w
        )
    )
})

test_that("summary statistics take a mashPrior's full-data priors alone", {
    ss <- .tp_makeQtlSumStats(n_entries = 2L)
    prior <- mashPriorPayload(c("c1", "c2"))
    # Not cross-validated, they have no use for per-fold priors.
    expect_error(
        twasWeightsPipeline(
            ss,
            methods = "mrmash",
            jointSpecification = "context",
            mashPrior = MashPrior(
                cvFits = list(perFoldFits = list(list(context = prior)))
            ),
            verbose = 0
        ),
        "holds per-fold priors only"
    )
    # A prior no requested method takes is ignored, and said to be.
    mockArgs <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockSumstatWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    expect_warning(
        suppressMessages(twasWeightsPipeline(
            ss,
            methods = "lasso",
            mashPrior = MashPrior(fullFit = list(context = prior)),
            verbose = 0
        )),
        "not among `methods`"
    )
})

test_that("a MultiStudyQtlDataset's summary statistics take its mashPrior", {
    seen <- NULL
    local_mocked_bindings(
        twasWeightsPipeline = function(data, ..., mashPrior = NULL) {
            seen <<- mashPrior
            NULL
        },
        .package = "pecotmr"
    )
    mp <- MashPrior(fullFit = list(context = mashPriorPayload()))
    pecotmr:::.twasSumStats(
        .tp_makeQtlSumStats(n_entries = 2L),
        list(mashPrior = mp)
    )
    expect_identical(seen, mp)
})

test_that("jointSpec mr.mash and univariate lasso both run", {
    qd <- .tp_makeQtlDataset(contexts = c("brain", "liver"), traits = "ENSG_A")
    jointRes <- .tp_tw(
        studyName = "study1",
        context = "brain",
        trait = "ENSG_A",
        method = "mrmash",
        jointContexts = "brain,liver"
    )
    mockArgs <- c(
        list(
            .handleDosage = .tp_mockExtractor(),
            .twasDispatchJointSpecsQtlDataset = function(...) jointRes
        ),
        .tp_mockIndividualWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(twasWeightsPipeline(
        qd,
        methods = c("mrmash", "lasso"),
        jointSpecification = "context",
        cisWindow = 1000L,
        estimatePi = FALSE,
        verbose = 0,
        crossValidationParam = CrossValidationParam(folds = 0),
        ensembleParam = EnsembleParam()
    )))
    expect_s4_class(res, "TwasWeights")
    expect_true("mrmash" %in% methodNames(res)) # from jointResult
    expect_true("lasso" %in% methodNames(res)) # from per-tuple loop
})

test_that("twasWeightsPipeline's region selects overlapping traits", {
    # @1000, @2000
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = c("ENSG_A", "ENSG_B"))
    mockArgs <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockIndividualWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    region <- GenomicRanges::GRanges("chr1", IRanges::IRanges(900, 1600))
    res <- suppressMessages(suppressWarnings(twasWeightsPipeline(
        qd,
        methods = list(lasso = list()),
        region = region,
        estimatePi = FALSE,
        verbose = 0,
        crossValidationParam = CrossValidationParam(folds = 0),
        ensembleParam = EnsembleParam()
    )))
    expect_setequal(traitNames(res), "ENSG_A") # only the overlapping gene
})

# -----------------------------------------------------------------------------
# twasWeightsPipeline(QtlSumStats): remaining branches
# -----------------------------------------------------------------------------

test_that("sumstat TWAS: NULL methods uses the default RSS preset", {
    ss <- .tp_makeQtlSumStats()
    mockArgs <- c(
        list(
            .handleDosage = .tp_mockExtractor(),
            prsCsWeights = function(stat, ldReference, ...) {
                rep(0, length(stat$variantNames))
            }
        ),
        # .tp_mockSumstatWeights() already mocks sdprWeights. Passing a
        # binding to local_mocked_bindings() twice makes it record the
        # first mock as the "original", so unwinding restores the mock
        # instead of the real function and it leaks for the session.
        .tp_mockSumstatWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(ss, methods = NULL, verbose = 0)
    ))
    expect_s4_class(res, "TwasWeights")
    expect_setequal(methodNames(res), c("lasso", "prsCs", "dprGibbs"))
})

test_that("sumstat TWAS: named-list methods, and an invalid type", {
    ss <- .tp_makeQtlSumStats()
    mockArgs <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockSumstatWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(
            ss,
            methods = list(lasso = list()),
            verbose = 0
        )
    ))
    expect_setequal(methodNames(res), "lasso")
    expect_error(
        twasWeightsPipeline(ss, methods = 42),
        "must be NULL, a character vector, a named list"
    )
})

test_that("twasWeightsPipeline(QtlSumStats): trait selects matching rows", {
    # Two traits in one context, so selecting the second must drop the
    # first. A trait that matches no row is pinned by "empty contexts/trait
    # filter errors" above.
    ss <- QtlSumStats(
        studyName = c("s1", "s1"),
        context = c("c1", "c1"),
        trait = c("t1", "t2"),
        entry = list(.tp_makeSumstatsEntry(), .tp_makeSumstatsEntry()),
        genome = "hg19",
        ldReference = .tp_makeHandle(snp_n = 20L),
        qcOptions = list(step1 = "ok")
    )
    mockArgs <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockSumstatWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(ss, methods = "lasso", traitId = "t2", verbose = 0)
    ))
    expect_equal(as.character(res$trait), "t2")
    expect_equal(as.character(res$context), "c1")
    expect_equal(methodNames(res), "lasso")
})

test_that("sumstat multivariate mr.mash returns a column per context", {
    ss <- .tp_makeQtlSumStats(n_entries = 2L) # 2 contexts of (s1, t1)
    mockArgs <- c(
        list(
            .handleDosage = .tp_mockExtractor(),
            mrmashRssWeights = function(stat, ldReference, ...) {
                k <- if (is.matrix(stat$z)) ncol(stat$z) else 1L
                ids <- stat$variantNames
                matrix(0, length(ids), k, dimnames = list(ids, NULL))
            }
        ),
        .tp_mockSumstatWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(
            ss,
            methods = "mrmash",
            jointSpecification = "context",
            verbose = 0
        )
    ))
    expect_s4_class(res, "TwasWeights")
    expect_equal(nrow(res), 2L) # one row per context
})

test_that("sumstat joint mr.mash starts from the run's h2", {
    # The joint fits' settings were built apart from the coupled ones', and
    # left the run's h2 out, so mr.mash never saw it.
    ss <- .tp_makeQtlSumStats(n_entries = 2L)
    seen <- list()
    mockArgs <- c(
        list(
            .handleDosage = .tp_mockExtractor(),
            mrmashRssWeights = function(stat, ldReference, ...) {
                seen <<- c(seen, list(stat$h2))
                ids <- stat$variantNames
                matrix(0, length(ids), ncol(stat$z), dimnames = list(ids, NULL))
            }
        ),
        .tp_mockSumstatWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    suppressMessages(suppressWarnings(twasWeightsPipeline(
        ss,
        methods = "mrmash",
        jointSpecification = "context",
        h2Estimate = 0.3,
        verbose = 0
    )))
    expect_length(seen, 1L)
    expect_equal(seen[[1L]], c(0.3, 0.3))
})

test_that("sumstat TWAS errors on an FM method absent from the FM result", {
    ss <- .tp_makeQtlSumStats(n_entries = 2L)
    # A fine-mapping result that does NOT contain an mvsusie fit (only susie).
    fmr <- .tp_makeStubFineMappingResult(
        studyName = "s1",
        contexts = "c1",
        traits = "t1",
        method = "susie"
    )
    # The gate rejects the request before any fitting: a requested fine-mapping
    # method must be present in the supplied fineMappingResult.
    expect_error(
        twasWeightsPipeline(
            ss,
            methods = "mvsusie",
            fineMappingResult = fmr,
            verbose = 0
        ),
        "contains no such fine-mapping fit"
    )
})

# -----------------------------------------------------------------------------
# twasWeightsPipeline(MultiStudyQtlDataset)
# -----------------------------------------------------------------------------

.tp_makeMultiStudy <- function() {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A") # study1
    # s1, with a trait position: the collection lays its `cisWindow` there
    # too, and 1000 bp around it keeps every variant.
    ss <- .tp_makeQtlSumStats(traitPos = GenomicRanges::GRanges("chr1:400"))
    MultiStudyQtlDataset(qtlDatasets = list(study1 = qd), sumStats = ss)
}

test_that("multi-study TWAS keeps per-study options", {
    # residualization and fit retention were declared on the multi-study
    # method and never reached the record its components run with, and the
    # QtlDataset-only options rode `...` into the embedded QtlSumStats call.
    cap <- new.env(parent = emptyenv())
    local_mocked_bindings(
        .twasPerStudy = function(qd, cfg) {
            cap$cfg <- cfg
            NULL
        },
        .twasSumStats = function(ss, cfg) NULL,
        .package = "pecotmr"
    )
    # Both workers are stubbed out, so the driver finds nothing to rbind --
    # the config it handed them is what this test is about.
    expect_error(
        suppressMessages(suppressWarnings(twasWeightsPipeline(
            .tp_makeMultiStudy(),
            methods = "lasso",
            cisWindow = 1000L,
            verbose = 0,
            estimatePi = FALSE,
            usePCA = TRUE,
            nPCs = 3L,
            fitRetention = "none",
            residualizationParam = ResidualizationParam(
                residualizeGenotype = FALSE
            ),
            crossValidationParam = CrossValidationParam(
                folds = 2,
                fitFullData = FALSE
            )
        ))),
        "no entries produced weights"
    )
    expect_false(cap$cfg$estimatePi)
    expect_true(cap$cfg$usePCA)
    expect_equal(cap$cfg$nPCs, 3L)
    expect_false(cap$cfg$crossValidationParam$fitFullData)
    # "none" is provably not the default, and lasso can honour it.
    expect_equal(cap$cfg$fitRetention, "none")
    expect_false(cap$cfg$residualizationParam$residualizeGenotype)
})

test_that("a MultiStudyQtlDataset's joint fits start from the run's h2", {
    # The joint fits across studies read the run's heritability from the
    # joint record, settled against every study's selected tuples as each
    # study's own run settles its own.
    mt <- MultiStudyQtlDataset(
        qtlDatasets = list(
            A = .tp_twoContextStudy("A"),
            B = .tp_twoContextStudy("B")
        )
    )
    cfg <- list(
        contexts = NULL,
        traitId = NULL,
        region = NULL,
        h2Estimate = 0.25
    )
    expect_identical(pecotmr:::.twasMsH2Spec(cfg, mt), list(value = 0.25))
    lava <- .h2LocalSettings("lava")
    expect_identical(
        pecotmr:::.twasMsH2Spec(
            list_assign(cfg, h2Estimate = NULL, h2EstimateParam = lava),
            mt
        )$param,
        lava
    )
    expect_null(pecotmr:::.twasMsH2Spec(
        list_assign(cfg, h2Estimate = NULL),
        mt
    ))
    seen <- new.env(parent = emptyenv())
    local_mocked_bindings(
        .twasJointCfg = function(..., h2 = NULL) {
            seen$h2 <- h2
            list()
        },
        .package = "pecotmr"
    )
    pecotmr:::.twasMsJointCfg(cfg, mt, NULL)
    expect_identical(seen$h2, list(value = 0.25))
})

test_that("MultiStudyQtlDataset: components get fitRetention as asked", {
    # .twasRetentionEnum() once tested isTRUE() on this enum, so every
    # component ran with "none" whatever the caller asked for. The test above
    # could not see it: it inspects the record, and it asks for "none".
    cap <- new.env(parent = emptyenv())
    local_mocked_bindings(
        twasWeightsPipeline = function(data, ...) {
            cap$args <- list(...)
            NULL
        },
        .package = "pecotmr"
    )
    # Real components: each worker first takes its own share of the
    # selection, which needs the study it is working on.
    qd <- .tp_makeQtlDataset()
    ss <- .tp_makeQtlSumStats()
    for (level in c("slim", "none", "full")) {
        cfg <- list(
            methods = "lasso",
            fitRetention = level,
            retainX = identical(level, "full"),
            usePCA = TRUE,
            nPCs = 3L
        )
        pecotmr:::.twasPerStudy(qd, cfg)
        expect_equal(cap$args$fitRetention, level)
        expect_equal(cap$args$retainX, identical(level, "full"))
        expect_true(cap$args$usePCA)
        expect_equal(cap$args$nPCs, 3L)
        pecotmr:::.twasSumStats(ss, cfg)
        expect_equal(cap$args$fitRetention, level)
        # Summary statistics have no X to keep.
        expect_false("retainX" %in% names(cap$args))
    }
})

test_that("MultiStudyQtlDataset takes every component argument", {
    # The MultiStudy method recurses into its QtlDataset and QtlSumStats
    # components, so an argument either takes but the MultiStudy method lacks
    # cannot reach them at all -- usePCA / nPCs went missing exactly this way.
    # The record handed to the components must carry each of them too; the
    # cfg-forwarding test in test_fineMappingPipeline.R checks the last leg,
    # record -> component.
    ms <- .methodFormalNames("twasWeightsPipeline", "MultiStudyQtlDataset")
    comp <- union(
        .methodFormalNames("twasWeightsPipeline", "QtlDataset"),
        .methodFormalNames("twasWeightsPipeline", "QtlSumStats")
    )
    expect_equal(setdiff(comp, ms), character(0))
    expect_equal(setdiff(ms, comp), character(0))
    expect_equal(
        setdiff(
            ms,
            c(.cfgFieldNames(".twasPipelineMultiStudy"), "jointSpecification")
        ),
        character(0)
    )
})

test_that("multi-study TWAS errors on a misspelled option", {
    # The method no longer takes `...`, so a typo cannot be swallowed.
    expect_error(
        twasWeightsPipeline(
            .tp_makeMultiStudy(),
            methods = "lasso",
            fitRetentoin = "full"
        ),
        "unused argument"
    )
})

test_that("twasWeightsPipeline(MSQD) rbinds both, lays cisWindow on sumstats", {
    mockArgs <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockIndividualWeights(),
        .tp_mockSumstatWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(twasWeightsPipeline(
        .tp_makeMultiStudy(),
        methods = "lasso",
        cisWindow = 100L,
        estimatePi = FALSE,
        verbose = 0,
        crossValidationParam = CrossValidationParam(folds = 0),
        ensembleParam = EnsembleParam()
    )))
    # It recurses into both components and rbinds what each phase fitted.
    expect_s4_class(res, "TwasWeights")
    expect_setequal(as.character(res$study), c("study1", "s1"))
    fromSumStats <- which(res$study == "s1")
    expect_identical(
        as.character(genomicRegion(res)[fromSumStats]),
        "chr1:300-500"
    )
    # A summary-statistics study without a trait position is an error, as it
    # is on its own.
    bare <- MultiStudyQtlDataset(
        qtlDatasets = list(
            study1 = .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
        ),
        sumStats = .tp_makeQtlSumStats()
    )
    expect_error(
        twasWeightsPipeline(bare, methods = "lasso", cisWindow = 100L),
        "twasWeightsPipeline: `cisWindow` is laid around each tuple's trait",
        fixed = TRUE
    )
})

test_that("multi-study TWAS refuses region with cisWindow", {
    mt <- .tp_makeMultiStudy()
    expect_error(
        twasWeightsPipeline(
            mt,
            methods = "lasso",
            region = GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 100)),
            cisWindow = 1000L
        ),
        "specify either"
    )
})

test_that("twasWeightsPipeline(MultiStudy): trait selection skips a study", {
    # A trait vector applies to every component: one carrying none of the
    # traits sits out, and the run is refused only when none carries any.
    mockArgs <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockIndividualWeights(),
        .tp_mockSumstatWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    mt <- .tp_makeMultiStudy()
    fit <- function(traitId) {
        suppressMessages(twasWeightsPipeline(
            mt,
            methods = "lasso",
            traitId = traitId,
            cisWindow = 1000L,
            estimatePi = FALSE,
            verbose = 0,
            crossValidationParam = CrossValidationParam(folds = 0),
            ensembleParam = EnsembleParam()
        ))
    }
    expect_setequal(as.character(fit("t1")$study), "s1")
    expect_setequal(as.character(fit("ENSG_A")$study), "study1")
    expect_error(
        fit("absent"),
        "twasWeightsPipeline(MultiStudyQtlDataset): no traits selected.",
        fixed = TRUE
    )
})

test_that("multi-study jointSpec-only mr.mash returns the joint result", {
    mt <- .tp_makeMultiStudy()
    jointRes <- .tp_tw(
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "mrmash",
        jointContexts = "c1,c2"
    )
    local_mocked_bindings(
        .twasDispatchJointSpecsMultiStudy = function(...) jointRes,
        .package = "pecotmr"
    )
    # `methods` naming mr.mash alone, in either accepted shape.
    for (methods in list("mrmash", list(mrmash = list()))) {
        info <- if (is.list(methods)) "list form" else "character form"
        res <- suppressMessages(suppressWarnings(twasWeightsPipeline(
            mt,
            methods = methods,
            jointSpecification = "context",
            cisWindow = 1000L,
            verbose = 0
        )))
        expect_true(is(res, "TwasWeights"), info = info)
        expect_equal(methodNames(res), "mrmash", info = info)
    }
})

test_that("multi-study TWAS combines jointSpec mr.mash and univariate lasso", {
    mt <- .tp_makeMultiStudy()
    jointRes <- .tp_tw(
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "mrmash",
        jointContexts = "c1,c2"
    )
    mockArgs <- c(
        list(
            .handleDosage = .tp_mockExtractor(),
            .twasDispatchJointSpecsMultiStudy = function(...) jointRes
        ),
        .tp_mockIndividualWeights(),
        .tp_mockSumstatWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(twasWeightsPipeline(
        mt,
        methods = c("mrmash", "lasso"),
        jointSpecification = "context",
        cisWindow = 1000L,
        estimatePi = FALSE,
        verbose = 0,
        crossValidationParam = CrossValidationParam(folds = 0),
        ensembleParam = EnsembleParam()
    )))
    expect_s4_class(res, "TwasWeights")
    expect_true("mrmash" %in% methodNames(res))
    expect_true("lasso" %in% methodNames(res))
})

# ---------------------------------------------------------------------------
# Weights read off fine-mapping fits across studies
# ---------------------------------------------------------------------------

# One fine-mapping run over .fm_disjointStudies(): susie per study and mvsusie
# across the two, cross-validated on three folds. mvsusieR warns when a
# variant has no variation in one study's training rows.
delayedAssign(
    ".tp_xsFm",
    suppressWarnings(suppressMessages(fineMappingPipeline(
        .fm_disjointStudies(),
        methods = FineMappingMethodsParam(
            qtlDatasetMethods = list(
                susie = list(),
                mvsusie = list(verbose = FALSE)
            )
        ),
        jointSpecification = "study",
        cisWindow = 50000L,
        initializeWithSusieInf = FALSE,
        credibleSetParam = CredibleSetParam(maxNumSingleEffects = 2L),
        crossValidationParam = CrossValidationParam(folds = 3),
        verbose = 0
    )))
)

# twasWeightsPipeline() on .fm_disjointStudies(), reading `fineMappingResult`,
# its studies grouped as the fine-mapping run grouped them.
.tp_xsTwas <- function(
    methods,
    fineMappingResult = .tp_xsFm,
    jointSpecification = "study",
    ...
) {
    skip_if_not_installed("PlinkMatrix")
    suppressMessages(twasWeightsPipeline(
        .fm_disjointStudies(),
        methods = methods,
        fineMappingResult = fineMappingResult,
        jointSpecification = jointSpecification,
        verbose = 0,
        ...
    ))
}

# Study `s`'s row of `tw` holding `method`, as a TwasWeightsRow.
.tp_xsCell <- function(tw, s, method) {
    held <- map_lgl(as.list(S4Vectors::mcols(tw)$methods), is_in, x = method)
    pecotmr:::.twrCellParts(tw, which(tw$study == s & held), method)
}

# Study `s`'s row of fine-mapping result `fm` for `method`.
.tp_xsFmRow <- function(fm, s, method) {
    pecotmr:::.fmrRowParts(fm, which(fm$study == s & fm$method == method))
}

# Study `s`'s column of the weights of mvSuSiE fit `fit`.
.tp_xsColumn <- function(fit, s) {
    mvsusieWeights(mvsusieFit = fit)[, s]
}

test_that("mvsusie weights are read off a fit across studies", {
    tw <- .tp_xsTwas("mvsusie", cisWindow = 50000L)
    expect_s4_class(tw, "TwasWeights")
    expect_equal(as.character(tw$study), c("study1", "study2"))
    expect_equal(as.character(tw$jointStudies), rep("study1;study2", 2L))
    # Each study's weights are its own column of the stored fit, over all of
    # the fit's variants: the studies' two univariate datasets are not asked
    # for a multivariate fit, and nothing is refitted.
    fit <- susieFit(.tp_xsFmRow(.tp_xsFm, "study1", "mvsusie"))
    for (s in c("study1", "study2")) {
        cell <- .tp_xsCell(tw, s, "mvsusie")
        expect_equal(
            pecotmr:::.twrPartsVariantIds(cell),
            rownames(mvsusieWeights(mvsusieFit = fit))
        )
        expect_equal(unname(weights(cell)), unname(.tp_xsColumn(fit, s)))
        expect_true(weightStandardized(cell))
    }
})

test_that("weights across studies sit beside each study's own", {
    tw <- .tp_xsTwas(
        c("susie", "mvsusie"),
        cisWindow = 50000L,
        crossValidationParam = CrossValidationParam(folds = 3)
    )
    expect_equal(
        as.character(tw$jointStudies),
        c(NA, NA, "study1;study2", "study1;study2")
    )
    msd <- .fm_disjointStudies()
    for (s in c("study1", "study2")) {
        # susie keeps its per-study rows, scored on the study's own folds:
        # the folds of the fit across studies hold both studies' samples.
        own <- colnames(pecotmr:::.qtlContextSe(msd[[s]], "brain"))
        susieCv <- cvResult(.tp_xsCell(tw, s, "susie"))
        expect_setequal(as.character(susieCv$samplePartition$Sample), own)
        # The fit across studies keeps its row's own scores.
        mvCv <- cvResult(.tp_xsCell(tw, s, "mvsusie"))
        fmCv <- cvResult(.tp_xsFmRow(.tp_xsFm, s, "mvsusie"))
        expect_equal(
            unname(mvCv$metrics),
            unname(fmCv$performance$mvsusie_performance[1L, ])
        )
        expect_equal(
            nrow(mvCv$samplePartition),
            nrow(fmCv$samplePartition)
        )
    }
})

test_that("the fine-mapping lookups read the fits of the group they name", {
    skip_if_not_installed("PlinkMatrix")
    fm <- .tp_xsFm
    tr <- as.character(fm$trait)[[1L]]
    # A tuple's own fits by default; a joint group's members in any order.
    expect_named(
        pecotmr:::.twasFineMappingFits(fm, "study1", "brain", tr),
        "susie"
    )
    across <- list(
        jointStudies = "study2;study1",
        jointContexts = NA_character_,
        jointTraits = NA_character_
    )
    expect_named(
        pecotmr:::.twasFineMappingFits(fm, "study1", "brain", tr, across),
        "mvsusie"
    )
    expect_named(
        pecotmr:::.twasCvResultFor(
            fm,
            "study1",
            "brain",
            tr,
            across
        )$prediction,
        "mvsusie_predicted"
    )
    cv <- pecotmr:::.twasCvResultFor(fm, "study1", "brain", tr)
    expect_named(cv$prediction, "susie_predicted")
    msd <- .fm_disjointStudies()
    expect_setequal(
        as.character(cv$samplePartition$Sample),
        colnames(pecotmr:::.qtlContextSe(msd[["study1"]], "brain"))
    )
})

test_that("a cross-validation-only run keeps the scores, not the weights", {
    tw <- .tp_xsTwas(
        "mvsusie",
        cisWindow = 50000L,
        crossValidationParam = CrossValidationParam(
            folds = 3,
            fitFullData = FALSE
        )
    )
    cell <- .tp_xsCell(tw, "study2", "mvsusie")
    expect_length(pecotmr:::.twrPartsVariantIds(cell), 0L)
    expect_length(cvResult(cell)$metrics, 6L)
})

test_that("weights across studies are cross-validated on the fit's folds", {
    skip_if_not_installed("PlinkMatrix")
    cv <- cvResult(.tp_xsFmRow(.tp_xsFm, "study1", "mvsusie"))
    W <- matrix(1, 2L, 1L, dimnames = list(c("v1", "v2"), "study1"))
    folds <- list(crossValidationParam = list(folds = 3))
    expect_null(pecotmr:::.twasAcrossStudyCv(cv, "mvsusie", W, list()))
    # No fold fits of its own: refused rather than refitted.
    expect_error(
        pecotmr:::.twasAcrossStudyCv(NULL, "mvsusie", W, folds),
        "needs each fold's own fine-mapping fit"
    )
    # A partition given for the run must be the one the fold fits used.
    other <- dplyr::mutate(cv$samplePartition, Fold = rev(.data$Fold))
    expect_error(
        pecotmr:::.twasAcrossStudyCv(
            cv,
            "mvsusie",
            W,
            list(
                crossValidationParam = list(folds = 3, samplePartition = other)
            )
        ),
        "differs from the fine-mapping cross-validation"
    )
})

test_that("a fit across studies over two ranges is read range by range", {
    skip_if_not_installed("PlinkMatrix")
    msd <- .fm_disjointStudies()
    # Two ranges that both overlap the trait, so each fits it.
    tp <- SummarizedExperiment::rowRanges(
        pecotmr:::.qtlContextSe(msd[["study1"]], "brain")
    )[1L]
    cut <- GenomicRanges::start(tp) + 100L
    rg <- GenomicRanges::GRanges(
        GenomicRanges::seqnames(tp),
        IRanges::IRanges(
            c(GenomicRanges::start(tp) - 50000L, cut + 1L),
            c(cut, GenomicRanges::end(tp) + 50000L)
        )
    )
    folds <- CrossValidationParam(folds = 3)
    fm <- suppressWarnings(suppressMessages(fineMappingPipeline(
        msd,
        methods = FineMappingMethodsParam(
            qtlDatasetMethods = list(mvsusie = list(verbose = FALSE))
        ),
        jointSpecification = "study",
        region = rg,
        initializeWithSusieInf = FALSE,
        credibleSetParam = CredibleSetParam(maxNumSingleEffects = 2L),
        crossValidationParam = folds,
        verbose = 0
    )))
    fits <- susieFit(.tp_xsFmRow(fm, "study2", "mvsusie"))
    expect_named(fits, c("region1", "region2"))
    tw <- .tp_xsTwas(
        "mvsusie",
        fineMappingResult = fm,
        region = rg,
        crossValidationParam = folds
    )
    cell <- .tp_xsCell(tw, "study2", "mvsusie")
    expect_equal(
        unname(weights(cell)),
        unname(list_c(map(fits, .tp_xsColumn, s = "study2")))
    )
    expect_equal(cvResult(cell)$region, c("region1", "region2"))
})

test_that("fits across studies are read only for the study axis", {
    # Without a specification mvsusie has no groups to read fits for.
    expect_error(
        .tp_xsTwas("mvsusie", jointSpecification = NULL, cisWindow = 50000L),
        "mvsusie fit conditions jointly"
    )
})

test_that("a fit across other studies than the run's group stops the run", {
    skip_if_not_installed("PlinkMatrix")
    wider <- .tp_xsFm
    S4Vectors::mcols(wider)$jointStudies <- ifelse(
        is.na(wider$jointStudies),
        NA_character_,
        "study1;study2;study3"
    )
    expect_error(
        .tp_xsTwas("mvsusie", fineMappingResult = wider, cisWindow = 50000L),
        "no mvsusie fit over exactly jointStudies = study1;study2"
    )
})

test_that("a study-axis spec fits lasso across the studies and in each", {
    skip_if_not_installed("PlinkMatrix")
    skip_if_not_installed("glmnet")
    run <- function(strengths) {
        suppressWarnings(suppressMessages(twasWeightsPipeline(
            .fm_disjointStudies(),
            methods = "lasso",
            jointSpecification = "study",
            cisWindow = 50000L,
            crossValidationParam = CrossValidationParam(folds = 3),
            coupling = if (!is.null(strengths)) list(study = strengths),
            verbose = 0,
            seed = 1L
        )))
    }
    tw <- run(c(0.1, 1))
    joint <- !is.na(tw$jointStudies)
    expect_equal(sum(joint), 2L)
    expect_equal(as.character(tw$study[joint]), c("study1", "study2"))
    expect_equal(unique(as.character(tw$jointStudies[joint])), "study1;study2")
    expect_equal(sum(!joint), 2L)
    for (s in c("study1", "study2")) {
        cell <- pecotmr:::.twrCellParts(
            tw,
            which(tw$study == s & joint),
            "lasso"
        )
        own <- pecotmr:::.twrCellParts(
            tw,
            which(tw$study == s & !joint),
            "lasso"
        )
        # Each study's coupled weights are scored on its own samples.
        expect_true(is.finite(cvResult(cell)$metrics[["rsq"]]))
        expect_false(isTRUE(all.equal(weights(cell), weights(own))))
    }
    # The coupled rows are the "study" kind of joint fit.
    choice <- WeightSelectionParam(
        methods = "all",
        jointAxes = "study",
        cutoff = 0,
        pvalCutoff = Inf
    )
    kept <- pecotmr:::.selectWeightCells(
        pecotmr:::.weightCells(tw, choice),
        choice,
        "f()"
    )
    expect_equal(kept$jointStudies, rep("study1;study2", 2L))
    # Without coupling strengths only the per-study fits run.
    alone <- run(NULL)
    expect_equal(nrow(alone), 2L)
    expect_false("jointStudies" %in% pecotmr:::.tupleColumnNames(alone))
})

# A run of one BGLR-backed alphabet method, few iterations, with the method's
# further options `methodArgs`.
.tp_bglrRun <- function(
    data,
    method,
    jointSpecification,
    ...,
    methodArgs = list()
) {
    suppressWarnings(suppressMessages(twasWeightsPipeline(
        data,
        methods = TwasWeightsMethodsParam(
            qtlDatasetMethods = set_names(
                list(c(list(nIter = 200, nBurnin = 50, thin = 1), methodArgs)),
                method
            )
        ),
        backend = set_names("bglr", method),
        jointSpecification = jointSpecification,
        verbose = 0,
        seed = 1L,
        ...
    )))
}

test_that("bayesC on BGLR also fits each context group jointly", {
    skip_if_not_installed("BGLR")
    skip_if_not_installed("pgenlibr")
    # Cross-validated only where its metrics are checked.
    run <- function(data, jointSpecification, folds = 0L) {
        .tp_bglrRun(
            data,
            "bayesC",
            jointSpecification,
            region = .fitSamplesWindow(),
            traitId = "g1",
            crossValidationParam = CrossValidationParam(folds = folds)
        )
    }
    tw <- run(.fitSamplesDataset(), "context", folds = 2L)
    joint <- !is.na(tw$jointContexts)
    # The trait's two contexts one at a time, and the two together.
    expect_equal(sum(joint), 2L)
    expect_equal(sum(!joint), 2L)
    expect_equal(unique(as.character(tw$jointContexts[joint])), "brain;liver")
    for (r in which(joint)) {
        cell <- pecotmr:::.twrCellParts(tw, r, "bayesC")
        expect_equal(ncol(methodFits(cell)$coef), 2L)
        expect_true(is.finite(cvResult(cell)$metrics[["rsq"]]))
    }
    # Without a specification it runs one tuple at a time only.
    alone <- run(.fitSamplesDataset(), NULL)
    expect_equal(nrow(alone), 2L)
    expect_false("jointContexts" %in% pecotmr:::.tupleColumnNames(alone))
    # Each study of a collection fits its own context groups.
    both <- run(.fitSamplesTwoStudies(), "context")
    jointBoth <- !is.na(both$jointContexts)
    expect_setequal(as.character(both$study[jointBoth]), c("s", "s2"))
    expect_equal(sum(jointBoth), sum(!jointBoth))
})

test_that("bayesN on BGLR fits the individual-level studies jointly", {
    skip_if_not_installed("PlinkMatrix")
    skip_if_not_installed("BGLR")
    tw <- .tp_bglrRun(
        .fm_disjointStudies(),
        "bayesN",
        "study",
        cisWindow = 50000L,
        crossValidationParam = CrossValidationParam(folds = 3),
        fitRetention = "full",
        methodArgs = list(Cov = list(type = "DIAG"))
    )
    joint <- !is.na(tw$jointStudies)
    expect_equal(sum(joint), 2L)
    expect_equal(sum(!joint), 2L)
    expect_equal(unique(as.character(tw$jointStudies[joint])), "study1;study2")
    for (s in c("study1", "study2")) {
        cell <- pecotmr:::.twrCellParts(
            tw,
            which(tw$study == s & joint),
            "bayesN"
        )
        fit <- methodFits(cell)
        # The studies' samples are disjoint, so their residuals are
        # independent.
        expect_equal(fit$resCov$type, "DIAG")
        expect_equal(fit$ETA[[1L]]$model, "BRR")
        # The effects' covariance as the run's options give it.
        expect_equal(fit$ETA[[1L]]$Cov$type, "DIAG")
        expect_true(is.finite(cvResult(cell)$metrics[["rsq"]]))
    }
    # The joint rows are the "study" kind of joint fit.
    choice <- WeightSelectionParam(
        methods = "all",
        jointAxes = "study",
        cutoff = 0,
        pvalCutoff = Inf
    )
    kept <- pecotmr:::.selectWeightCells(
        pecotmr:::.weightCells(tw, choice),
        choice,
        "f()"
    )
    expect_equal(kept$jointStudies, rep("study1;study2", 2L))
})

test_that("lasso fits each group of a study's contexts with a group penalty", {
    skip_if_not_installed("pgenlibr")
    skip_if_not_installed("glmnet")
    run <- function(jointSpecification) {
        suppressWarnings(suppressMessages(twasWeightsPipeline(
            .fitSamplesDataset(),
            methods = "lasso",
            jointSpecification = jointSpecification,
            region = .fitSamplesWindow(),
            traitId = "g1",
            crossValidationParam = CrossValidationParam(folds = 2),
            fitRetention = "slim",
            seed = 1L
        )))
    }
    tw <- run("context")
    joint <- !is.na(tw$jointContexts)
    # The trait's two contexts one at a time, and the two together.
    expect_equal(sum(joint), 2L)
    expect_equal(sum(!joint), 2L)
    expect_equal(
        unique(as.character(tw$jointContexts[joint])),
        "brain;liver"
    )
    cells <- map(
        which(joint),
        function(r) pecotmr:::.twrCellParts(tw, r, "lasso")
    )
    # glmnet's mgaussian fit, one column per context; a variant is in both
    # contexts' weights or in neither.
    expect_equal(ncol(methodFits(cells[[1L]])$coef), 2L)
    expect_identical(
        weights(cells[[1L]]) != 0,
        weights(cells[[2L]]) != 0
    )
    # Without a specification each context is fitted alone, and only so.
    alone <- run(NULL)
    expect_equal(nrow(alone), 2L)
    expect_false("jointContexts" %in% pecotmr:::.tupleColumnNames(alone))
})

test_that("mcp fits a study's contexts coupled, or grouped on grpreg", {
    skip_if_not_installed("pgenlibr")
    skip_if_not_installed("ncvreg")
    run <- function(jointSpecification, coupling, backend = NULL) {
        suppressWarnings(suppressMessages(twasWeightsPipeline(
            .fitSamplesDataset(),
            methods = "mcp",
            backend = backend,
            jointSpecification = jointSpecification,
            region = .fitSamplesWindow(),
            traitId = "g1",
            coupling = coupling,
            fitRetention = "slim",
            seed = 1L
        )))
    }
    byContext <- list(context = c(0.1, 1))
    tw <- run("context", byContext)
    joint <- !is.na(tw$jointContexts)
    expect_equal(sum(joint), 2L)
    expect_equal(sum(!joint), 2L)
    fit <- methodFits(pecotmr:::.twrCellParts(
        tw,
        which(joint)[[1L]],
        "mcp"
    ))
    expect_equal(dimnames(fit$strength)[[2L]], "context")
    # Uncoupled and with no backend named, the group fit runs on grpreg.
    grouped <- run("context", NULL)
    joint <- which(!is.na(grouped$jointContexts))
    expect_length(joint, 2L)
    expect_equal(
        ncol(
            methodFits(pecotmr:::.twrCellParts(
                grouped,
                joint[[1L]],
                "mcp"
            ))$coef
        ),
        2L
    )
    # On ncvreg, named, there is no group fit, so a specification naming mcp
    # stops.
    onNcvreg <- c(mcp = "ncvreg")
    expect_error(
        run("context", NULL, onNcvreg),
        "which mcp cannot fit on the engine the run puts it on"
    )
})

test_that("contexts on different donors fit on every donor unless asked", {
    skip_if_not_installed("pgenlibr")
    skip_if_not_installed("grpreg")
    skip_if_not_installed("glmnet")
    # Liver measured on fewer donors for g1.
    differ <- .fitSamplesDataset(editLiver = function(y) {
        `[<-`(y, "g1", 6:12, NA)
    })
    run <- function(methods, completeSamples) {
        suppressWarnings(suppressMessages(twasWeightsPipeline(
            differ,
            methods = methods,
            jointSpecification = "context",
            region = .fitSamplesWindow(),
            traitId = "g1",
            completeSamples = completeSamples,
            fitRetention = "slim",
            seed = 1L
        )))
    }
    # grpreg fits each context on its own donors, glmnet on those both share;
    # either way the group is fitted, under either setting.
    for (completeSamples in c(FALSE, TRUE)) {
        tw <- run(c("mcp", "lasso"), completeSamples)
        joint <- !is.na(tw$jointContexts)
        expect_equal(sum(joint), 2L, info = completeSamples)
    }
    expect_error(run("lasso", NA), "completeSamples")
})

test_that("a preset's methods that fit no group are left out of it", {
    marker <- new(
        "TwasJointPipeline",
        config = list(engines = list(mcp = "ncvreg"))
    )
    norm <- list(tokens = c("mcp", "lasso"))
    spec <- list(list(axes = "context", scope = NULL))
    expect_null(pecotmr:::.twasAssertSpecFits(spec, "default", norm, marker))
    expect_error(
        pecotmr:::.twasAssertSpecFits(spec, c("mcp", "lasso"), norm, marker),
        "which mcp cannot fit"
    )
})

test_that("on grpreg and abess the studies take the group penalty", {
    skip_if_not_installed("PlinkMatrix")
    skip_if_not_installed("grpreg")
    skip_if_not_installed("abess")
    run <- function(coupling) {
        suppressWarnings(suppressMessages(twasWeightsPipeline(
            .fm_disjointStudies(),
            methods = c("mcp", "l0learn"),
            backend = c(mcp = "grpreg", l0learn = "abess"),
            jointSpecification = "study",
            cisWindow = 50000L,
            crossValidationParam = CrossValidationParam(folds = 2),
            coupling = coupling,
            fitRetention = "slim",
            seed = 1L
        )))
    }
    fits <- function(tw, method) {
        joint <- which(!is.na(tw$jointStudies))
        expect_length(joint, 2L)
        expect_equal(
            unique(as.character(tw$jointStudies[joint])),
            "study1;study2"
        )
        cell <- pecotmr:::.twrCellParts(tw, joint[[1L]], method)
        expect_true(is.finite(cvResult(cell)$metrics[["rsq"]]))
        methodFits(cell)
    }
    # Uncoupled: the group penalty alone, one fit of both studies.
    alone <- run(NULL)
    expect_equal(ncol(fits(alone, "mcp")$coef), 2L)
    expect_true(is_in("supportSize", names(fits(alone, "l0learn"))))
    # Coupled: the group penalty with the coupling, each study at its own
    # strength and grid point.
    coupled <- run(list(study = c(0.1, 1)))
    for (method in c("mcp", "l0learn")) {
        fit <- fits(coupled, method)
        expect_equal(dimnames(fit$strength)[[2L]], "study")
        expect_true(all(fit$strength %in% c(0.1, 1)))
    }
    expect_true(is_in("supportSize", names(fits(coupled, "l0learn"))))
})

test_that("a collection's joint fits read its backend choices", {
    norm <- pecotmr:::.twasNormWithBackends(
        TwasWeightsMethodsParam(
            qtlDatasetMethods = c("bayesC", "lasso"),
            qtlSumStatsMethods = "ldpred2Auto"
        ),
        c(bayesC = "bglr", lasso = "bigsnpr")
    )
    expect_equal(norm$methodList$bayes_c_weights$backend, "bglr")
    # A choice for the summary-statistics path alone stays off this one.
    expect_false("ldpred2_auto_weights" %in% names(norm$methodList))
    expect_null(norm$methodList$lasso_weights$backend)
    expect_identical(
        pecotmr:::.twasNormWithBackends("lasso", NULL)$methodList,
        pecotmr:::.twasNormalizeMethods("lasso")$methodList
    )
    expect_equal(
        pecotmr:::.twasMultitraitTokens(
            c("bayesC", "bayesN", "bayesB"),
            c(bayesC = "bglr", bayesN = "qgg", bayesB = "bglr")
        ),
        "bayesC"
    )
    expect_length(pecotmr:::.twasMultitraitTokens("bayesC", NULL), 0L)
})

test_that("the ensemble across studies stacks each study's own fits", {
    skip_if_not_installed("PlinkMatrix")
    skip_if_not_installed("glmnet")
    run <- function(strengths, transferScale = "perSd") {
        suppressWarnings(suppressMessages(twasWeightsPipeline(
            .fm_disjointStudies(),
            methods = c("lasso", "enet"),
            jointSpecification = "study",
            cisWindow = 50000L,
            crossValidationParam = CrossValidationParam(folds = 2),
            ensembleParam = EnsembleParam(
                enabled = TRUE,
                acrossStudies = TRUE,
                transferScale = transferScale
            ),
            coupling = if (!is.null(strengths)) list(study = strengths),
            verbose = 0,
            seed = 1L
        )))
    }
    tw <- run(NULL)
    across <- which(!is.na(tw$jointStudies))
    # Without coupling the group's only rows are its ensembles.
    expect_equal(as.character(tw$study[across]), c("study1", "study2"))
    for (r in across) {
        ens <- pecotmr:::.twrCellParts(tw, r, "ensemble")
        cv <- cvResult(ens)
        expect_setequal(
            names(cv$methodCoef),
            c("study1/lasso", "study1/enet", "study2/lasso", "study2/enet")
        )
        expect_equal(sum(cv$methodCoef), 1)
        expect_null(cv$metrics)
    }
    coupled <- run(c(0.1, 1))
    joint <- which(!is.na(coupled$jointStudies) & coupled$study == "study1")
    ens <- pecotmr:::.twrCellParts(coupled, joint, "ensemble")
    expect_true(all(
        c("lasso", "enet", "study1/lasso", "study2/lasso") %in%
            names(cvResult(ens)$methodCoef)
    ))
    perAllele <- run(NULL, "perAllele")
    expect_equal(sum(!is.na(perAllele$jointStudies)), 2L)
    # One study has nothing to stack across.
    expect_error(
        twasWeightsPipeline(
            as.list(.fm_disjointStudies())[["study1"]],
            methods = "lasso",
            crossValidationParam = CrossValidationParam(folds = 3),
            ensembleParam = EnsembleParam(enabled = TRUE, acrossStudies = TRUE),
            verbose = 0
        ),
        "stacks the studies"
    )
})

test_that("EnsembleParam stacks within a study, per SD, by default", {
    p <- EnsembleParam()
    expect_false(p$acrossStudies)
    expect_equal(p$r2Threshold, 0.01)
    expect_equal(p$transferScale, "perSd")
    expect_error(EnsembleParam(transferScale = "perVariant"), "transferScale")
    expect_error(EnsembleParam(acrossStudies = NA), "acrossStudies")
})

test_that("coupling names axes, each with distinct non-negative strengths", {
    studies <- .fm_disjointStudies()
    expect_error(
        twasWeightsPipeline(studies, coupling = list(study = c(1, 1))),
        "strengths"
    )
    expect_error(
        twasWeightsPipeline(studies, coupling = list(study = -0.1)),
        "strengths"
    )
    expect_error(
        twasWeightsPipeline(studies, coupling = list(tissue = 1)),
        "coupling"
    )
    expect_error(
        twasWeightsPipeline(studies, coupling = c(0.1, 1)),
        "coupling"
    )
})

test_that("a coupling named in a run with no specification is refused", {
    # Without a jointSpecification there are no groups to couple; the default
    # coupling is left unused without complaint.
    qd <- .tp_makeQtlDataset(contexts = c("brain", "liver"), traits = "ENSG_A")
    ss <- .tp_makeMultiCtxQtlSumStats(contexts = c("c1", "c2"))
    byContext <- list(context = c(0.1, 1))
    for (data in list(qd, ss, .fm_disjointStudies())) {
        expect_error(
            twasWeightsPipeline(data, methods = "lasso", coupling = byContext),
            "this run has none"
        )
    }
    expect_null(pecotmr:::.twasAssertCouplingGroups(byContext, FALSE, NULL))
    expect_null(pecotmr:::.twasAssertCouplingGroups(NULL, TRUE, NULL))
    expect_null(pecotmr:::.twasAssertCouplingGroups(byContext, TRUE, "context"))
})

test_that("mr.mash is fitted on the groups across studies", {
    skip_if_not_installed("mr.mashr")
    skip_if_not(
        is_in("missing_y_method", names(formals(mr.mashr::mr.mash))),
        "mr.mashr predates missing_y_method"
    )
    fit <- function(data, spec) {
        suppressWarnings(suppressMessages(twasWeightsPipeline(
            data,
            methods = "mrmash",
            jointSpecification = spec,
            cisWindow = 50000L,
            crossValidationParam = CrossValidationParam(folds = 0),
            verbose = 0
        )))
    }
    # The study axis alone: one fit per (context, trait), a row per study.
    alone <- S4Vectors::mcols(
        fit(.fm_disjointStudies(), "study"),
        use.names = FALSE
    )
    expect_equal(as.character(alone$study), c("study1", "study2"))
    expect_true(all(alone$jointStudies == "study1;study2"))
    # Composed with the context: one fit over each study's contexts.
    composed <- S4Vectors::mcols(
        fit(.fm_disjointTwoContextStudies(), list(c("study", "context"))),
        use.names = FALSE
    )
    expect_equal(
        as.character(composed$context),
        c("brain", "liver", "brain", "liver")
    )
    expect_true(all(composed$jointContexts == "brain;liver"))
    expect_equal(as.integer(composed$jointIndex), 1:4)
})

test_that("mr.mash across studies takes the prior over its spec's axes", {
    # The study+context prior's rows run study2 first, and it was fitted on
    # the z scale (alpha = 1), so the group takes them reordered and divided
    # by sqrt(n_k n_l); the context prior is over other axes and is passed by.
    skip_if_not_installed("PlinkMatrix")
    rows <- tibble(
        study = c("study2", "study2", "study1", "study1"),
        context = c("brain", "liver", "brain", "liver"),
        trait = NA_character_,
        n = c(400, 400, 100, 100)
    )
    U <- matrix(0.5, 4L, 4L) + diag(c(3.5, 2.5, 1.5, 0.5))
    composedPrior <- list_assign(
        mashPriorPayload(U = list(comp = U), alpha = 1),
        axes = c("study", "context"),
        conditions = rows
    )
    captured <- list()
    local_mocked_bindings(
        mrmashWeights = function(X, Y, ...) {
            captured <<- c(
                captured,
                list(list(prior = list(...)$dataDrivenPriorMatrices, Y = Y))
            )
            matrix(
                0,
                ncol(X),
                ncol(Y),
                dimnames = list(colnames(X), colnames(Y))
            )
        },
        .package = "pecotmr"
    )
    suppressWarnings(suppressMessages(twasWeightsPipeline(
        .fm_disjointTwoContextStudies(),
        methods = "mrmash",
        jointSpecification = list(c("study", "context")),
        mashPrior = MashPrior(
            fullFit = list(
                context = mashPriorPayload(),
                "study+context" = composedPrior
            )
        ),
        cisWindow = 50000L,
        crossValidationParam = CrossValidationParam(folds = 0),
        verbose = 0
    )))
    expect_length(captured, 1L)
    labels <- colnames(captured[[1L]]$Y)
    # The group's columns are study1's contexts, then study2's.
    at <- c(3L, 4L, 1L, 2L)
    expect_equal(
        captured[[1L]]$prior$U$comp,
        `dimnames<-`(
            U[at, at] / sqrt(outer(rows$n[at], rows$n[at])),
            list(labels, labels)
        )
    )
})

# ===========================================================================
# Mop-up: gate no-op, CV unwrap no-partition, QtlSumStats jointSpec + univariate
# combine, multivariate group/SNP-order edges, MultiStudy list-form methods,
# ensembleWeights sample-overlap / contextIndex / vector-weight paths, and the
# nnls / glmnet solver fallbacks.
# ===========================================================================

test_that(".twasCheckFineMappingMethods: empty token list is a no-op", {
    expect_null(pecotmr:::.twasCheckFineMappingMethods(
        character(0),
        NULL,
        "QtlDataset"
    ))
})

test_that(".twasCvResultFor skips an entry whose CV has no partition", {
    nested <- list(
        region1 = list(prediction = list(susie_predicted = matrix(0, 1, 1)))
    )
    entry <- FineMappingRow(
        variantIds = "chr1:100:A:G",
        susieFit = list(),
        topLoci = data.frame(variant_id = "chr1:100:A:G", pip = 0.9),
        cvResult = nested
    )
    fmr <- QtlFineMappingResult(
        studyName = "S",
        context = "c1",
        trait = "t1",
        method = "susie",
        entry = list(entry)
    )
    expect_null(pecotmr:::.twasCvResultFor(fmr, "S", "c1", "t1"))
})

test_that("sumstat jointSpec mr.mash-only with no fits errors", {
    ss <- .tp_makeQtlSumStats()
    local_mocked_bindings(
        .twasDispatchJointSpecsQtlSumStats = function(...) NULL,
        .package = "pecotmr"
    )
    expect_error(
        suppressMessages(twasWeightsPipeline(
            ss,
            methods = "mrmash",
            jointSpecification = "context"
        )),
        "no joint fits produced"
    )
})

test_that("sumstat TWAS combines jointSpec mr.mash and univariate lasso", {
    ss <- .tp_makeQtlSumStats()
    jointRes <- .tp_tw(
        studyName = "s1",
        context = "c1",
        trait = "t1",
        method = "mrmash",
        jointContexts = "c1,c2"
    )
    mockArgs <- c(
        list(
            .handleDosage = .tp_mockExtractor(),
            .twasDispatchJointSpecsQtlSumStats = function(...) jointRes
        ),
        .tp_mockSumstatWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(twasWeightsPipeline(
        ss,
        methods = c("mrmash", "lasso"),
        jointSpecification = "context",
        verbose = 0
    )))
    expect_true("mrmash" %in% methodNames(res)) # from the joint result
    expect_true("lasso" %in% methodNames(res)) # from the per-tuple loop
})

test_that("twasWeightsPipeline(QtlSumStats): mr.mash skips 1-context traits", {
    # t1 has 2 contexts (processed); t2 has 1 context (skipped at the < 2
    # guard).
    entries <- map(1:3, function(.) .tp_makeSumstatsEntry())
    ss <- QtlSumStats(
        studyName = rep("s1", 3),
        context = c("c1", "c2", "c1"),
        trait = c("t1", "t1", "t2"),
        entry = entries,
        genome = "hg19",
        ldReference = .tp_makeHandle(snp_n = 20L),
        qcOptions = list(step1 = "ok")
    )
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        mrmashRssWeights = function(stat, ldReference, ...) {
            k <- if (is.matrix(stat$z)) ncol(stat$z) else 1L
            ids <- stat$variantNames
            matrix(0, length(ids), k, dimnames = list(ids, NULL))
        },
        .package = "pecotmr"
    )
    res <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(
            ss,
            methods = "mrmash",
            jointSpecification = "context",
            verbose = 0
        )
    ))
    expect_setequal(traitNames(res), "t1") # only t1
})

test_that("sumstat TWAS errors on mismatched SNP order in a joint group", {
    ss <- .tp_makeQtlSumStats(n_entries = 2L) # (s1, t1) x 2 ctx
    calls <- 0L
    local_mocked_bindings(
        .sumStatsDf = function(x, studyName, context, trait, require, ...) {
            calls <<- calls + 1L
            vid <- if (calls == 1L) {
                c("chr1:100:A:G", "chr1:200:A:G")
            } else {
                c("chr1:200:A:G", "chr1:100:A:G")
            }
            data.frame(
                variant_id = vid,
                z = c(1, 2),
                N = c(1000, 1000),
                stringsAsFactors = FALSE
            )
        },
        .package = "pecotmr"
    )
    expect_error(
        suppressMessages(twasWeightsPipeline(
            ss,
            methods = "mrmash",
            jointSpecification = "context",
            verbose = 0
        )),
        "statistics at the same variants"
    )
})

test_that("ensembleWeights: partial sample overlap emits a message", {
    samp <- paste0("s", 1:30)
    pb <- list(
        a_predicted = matrix(rnorm(30), 30, 1, dimnames = list(samp, NULL)),
        b_predicted = matrix(rnorm(30), 30, 1, dimnames = list(samp, NULL))
    )
    y <- setNames(rnorm(25), paste0("s", 1:25)) # subset of samples
    expect_message(
        ensembleWeights(cvResults = list(prediction = pb), Y = y),
        "common samples"
    )
})

test_that("ensembleWeights errors on a contextIndex past Y's columns", {
    samp <- paste0("s", 1:30)
    pb <- list(
        a_predicted = matrix(rnorm(30), 30, 1, dimnames = list(samp, NULL)),
        b_predicted = matrix(rnorm(30), 30, 1, dimnames = list(samp, NULL))
    )
    Ymat <- matrix(rnorm(30), 30, 1, dimnames = list(samp, "ctx1"))
    expect_error(
        ensembleWeights(
            cvResults = list(prediction = pb),
            Y = Ymat,
            contextIndex = 2
        ),
        "exceeds number of columns"
    )
})

test_that("ensembleWeights makes a method's weight vector a column", {
    samp <- paste0("s", 1:30)
    y <- rnorm(30)
    names(y) <- samp
    pb <- list(
        a_predicted = matrix(
            y + rnorm(30, sd = .3),
            30,
            1,
            dimnames = list(samp, NULL)
        ),
        b_predicted = matrix(
            y + rnorm(30, sd = .5),
            30,
            1,
            dimnames = list(samp, NULL)
        )
    )
    wl <- list(
        # bare vectors
        a_weights = setNames(rep(0.1, 3), sprintf("chr1:%d:A:G", 100L * (1:3))),
        b_weights = setNames(rep(0.2, 3), sprintf("chr1:%d:A:G", 100L * (1:3)))
    )
    res <- ensembleWeights(
        cvResults = list(prediction = pb),
        Y = y,
        twasWeightList = wl
    )
    expect_length(res$ensembleTwasWeights, 3L)
})

test_that(".solveEnsembleNnls: failure or all-zero gives equal weights", {
    skip_if_not_installed("nnls")
    P <- matrix(rnorm(20), 10, 2)
    y <- rnorm(10)
    local_mocked_bindings(nnls = function(...) stop("boom"), .package = "nnls")
    expect_warning(
        z <- pecotmr:::.solveEnsembleNnls(P, y, 2L),
        "NNLS solver failed"
    )
    expect_equal(z, c(0.5, 0.5))
    local_mocked_bindings(
        nnls = function(...) list(x = c(0, 0)),
        .package = "nnls"
    )
    expect_warning(z2 <- pecotmr:::.solveEnsembleNnls(P, y, 2L), "all-zero")
    expect_equal(z2, c(0.5, 0.5))
})

test_that(".solveEnsembleGlmnet: routes through fitGlmnetCv", {
    skip_if_not_installed("glmnet")
    set.seed(3)
    P <- matrix(rnorm(60), 20, 3)
    yObs <- rnorm(20)
    captured <- NULL
    local_mocked_bindings(
        cv.glmnet = function(...) {
            captured <<- list(...)
            structure(list(), class = "cv.glmnet")
        },
        .package = "glmnet"
    )
    # coef() on the fake fit errors downstream of the call; only the
    # arguments that reached the engine are under test here.
    try(pecotmr:::.solveEnsembleGlmnet(P, yObs, 3L), silent = TRUE)
    # `lower.limits = 0` is what makes the stacking regression non-negative;
    # it has no pecotmr formal, so it travels in the engine's options bag.
    expect_equal(captured$lower.limits, 0)
    expect_false(captured$intercept)
    expect_equal(captured$alpha, 1)
})

test_that(".solveEnsembleGlmnet: solver failure falls back to equal weights", {
    skip_if_not_installed("glmnet")
    P <- matrix(rnorm(20), 10, 2)
    y <- rnorm(10)
    local_mocked_bindings(
        cv.glmnet = function(...) stop("boom"),
        .package = "glmnet"
    )
    expect_warning(
        z <- pecotmr:::.solveEnsembleGlmnet(P, y, 2L),
        "glmnet solver failed"
    )
    expect_equal(z, c(0.5, 0.5))
})

test_that(".solveEnsembleGlmnet: all-zero fit falls back to equal weights", {
    skip_if_not_installed("glmnet")
    # `lower.limits = 0` forbids negative coefficients, so a strictly
    # NEGATIVE predictor/outcome relation drives every coefficient to zero
    # at any lambda -- deterministic without seeding the CV folds.
    n <- 60L
    x1 <- seq_len(n) / n
    P <- cbind(x1, x1^2, sqrt(x1))
    y <- -x1
    expect_warning(
        z <- pecotmr:::.solveEnsembleGlmnet(P, y, 3L),
        "all-zero solution"
    )
    expect_equal(z, rep(1 / 3, 3L))
})

test_that(".ensembleBuildPd accepts vector predictions", {
    nm <- list(
        predNames = c("aPredicted", "bPredicted"),
        baseNames = c("a", "b"),
        K = 2L
    )
    aln <- list(yD = c(1, 2, 3, 4), predOrder = 1:4, nD = 4L)
    predsD <- list(aPredicted = c(1, 2, 3, 4), bPredicted = c(5, 6, 7, 8))
    Pd <- pecotmr:::.ensembleBuildPd(predsD, nm, aln, contextIndex = 1L, d = 1L)
    # A plain vector takes the non-matrix branch: no context column to pick.
    expect_equal(dim(Pd), c(4L, 2L))
    expect_equal(colnames(Pd), c("a", "b"))
    expect_equal(unname(Pd[, "a"]), c(1, 2, 3, 4))
    expect_equal(unname(Pd[, "b"]), c(5, 6, 7, 8))
})

test_that(".ensembleBuildPd errors when prediction length misaligns", {
    nm <- list(
        predNames = c("aPredicted", "bPredicted"),
        baseNames = c("a", "b"),
        K = 2L
    )
    # predOrder selects 3 rows but the alignment claims 5 samples.
    aln <- list(yD = c(1, 2, 3, 4, 5), predOrder = 1:3, nD = 5L)
    predsD <- list(aPredicted = c(1, 2, 3, 4), bPredicted = c(5, 6, 7, 8))
    expect_error(
        pecotmr:::.ensembleBuildPd(predsD, nm, aln, 1L, 7L),
        "Prediction length for method 'aPredicted' in dataset 7"
    )
})

test_that(".ensembleAccumulateWeights returns a matrix for multi-context", {
    w1 <- matrix(
        c(1, 2, 3, 4),
        nrow = 2L,
        dimnames = list(c("v1", "v2"), c("c1", "c2"))
    )
    w2 <- matrix(
        c(5, 6, 7, 8),
        nrow = 2L,
        dimnames = list(c("v1", "v2"), c("c1", "c2"))
    )
    out <- pecotmr:::.ensembleAccumulateWeights(
        list(a_weights = w1, b_weights = w2),
        c("a_weights", "b_weights"),
        c(TRUE, TRUE),
        c(0.25, 0.75)
    )
    # Two columns, so the univariate vector shortcut must NOT fire.
    expect_true(is.matrix(out))
    expect_equal(dim(out), c(2L, 2L))
    expect_equal(dimnames(out), list(c("v1", "v2"), c("c1", "c2")))
    expect_equal(out, 0.25 * w1 + 0.75 * w2)
})

test_that(".ensembleAccumulateWeights never returns a partial sum", {
    w1 <- matrix(
        c(1, 2, 3, 4),
        nrow = 2L,
        dimnames = list(c("v1", "v2"), c("c1", "c2"))
    )
    expect_warning(
        out <- pecotmr:::.ensembleAccumulateWeights(
            list(a_weights = w1, b_weights = matrix(1:6, nrow = 3L)),
            c("a_weights", "b_weights"),
            c(TRUE, TRUE),
            c(0.5, 0.5)
        ),
        "inconsistent dimensions"
    )
    expect_null(out)
})

# ---------------------------------------------------------------------------
# RSS panel filters on QtlSumStats input.
#
# No genotype matrix exists on this path, so mafCutoff / macCutoff /
# imissCutoff are measured against the LD reference panel, using the same
# thresholds the QtlDataset path applies to dosage.
# ---------------------------------------------------------------------------

# @noRd
.twrssf_qcd <- function() {
    data(qtlSumStatsExample, envir = environment())
    suppressMessages(summaryStatsQc(qtlSumStatsExample))
}

# @noRd
.twrssf_n <- function(ss, ...) {
    # `...` is the panel filter: every caller passes only its fields.
    sum(lengths(suppressWarnings(suppressMessages(
        twasWeightsPipeline(
            ss,
            methods = "lasso",
            panelFilterParam = PanelFilterParam(...)
        )
    ))))
}

# QC'd once: summaryStatsQc() is the costliest step here, and every test
# below only reads its result.
.twrssfQcd <- .twrssf_qcd()

test_that("twasWeightsPipeline RSS: no cutoff keeps all, cutoffs match panel", {
    skip_if_not_installed("PlinkMatrix")
    ss <- .twrssfQcd
    full <- .twrssf_n(ss)
    # Nothing is filtered by default.
    expect_equal(full, sum(lengths(ss)))
    ids <- .sumStatsDf(
        ss,
        studyName = ss$study[[1L]],
        context = ss$context[[1L]],
        trait = ss$trait[[1L]],
        require = c("Z", "N"),
        derive = "zFromBetaSe"
    )$variant_id
    cuts <- c(0.05, 0.2)
    kept <- map_int(cuts, function(cut) .twrssf_n(ss, mafCutoff = cut))
    # Each MAF cutoff drops panel-rare variants, the stricter one more ...
    expect_lt(kept[[1L]], full)
    expect_lt(kept[[2L]], kept[[1L]])
    # ... and exactly the variants the shared filter names: no more (something
    # else is filtering) and no fewer (the cutoff silently did nothing).
    for (i in seq_along(cuts)) {
        expect_equal(
            kept[[i]],
            length(.panelVariantFilter(
                ldReference(ss)[[1L]],
                ids,
                PanelFilterParam(mafCutoff = cuts[[i]])
            )),
            label = str_c("mafCutoff ", cuts[[i]])
        )
    }
})

test_that("twasWeightsPipeline(QtlSumStats) fits PRS-CS and SDPR", {
    # Unmocked: both read the entry's z. They used to read a `b` this path
    # never supplies, so every entry failed with a warning. A short chain is
    # enough to show each method produces its row.
    skip_if_not_installed("PlinkMatrix")
    ss <- .twrssfQcd
    res <- suppressMessages(twasWeightsPipeline(
        ss,
        methods = list(
            prsCs = PrsCsOptions(nIter = 20, nBurnin = 5, thin = 1, seed = 1),
            dprGibbs = SdprOptions(
                iter = 20,
                burn = 5,
                thin = 1,
                verbose = FALSE
            )
        ),
        verbose = 0
    ))
    expect_setequal(methodNames(res), c("prsCs", "dprGibbs"))
    expect_error(
        twasWeightsPipeline(ss, methods = list(prsCs = PrsCsOptions(maf = 0.2))),
        "omit `maf`"
    )
})

test_that("twasWeightsPipeline RSS treats MAC as a MAF equivalent", {
    skip_if_not_installed("PlinkMatrix")
    ss <- .twrssfQcd
    nSamp <- ncol(ldReference(ss)[[1L]])
    expect_equal(
        .twrssf_n(ss, macCutoff = 0.1 * 2 * nSamp),
        .twrssf_n(ss, mafCutoff = 0.1)
    )
})

test_that("twasWeightsPipeline RSS honours a missingness cutoff", {
    skip_if_not_installed("PlinkMatrix")
    ss <- .twrssfQcd
    expect_lt(.twrssf_n(ss, imissCutoff = 0), sum(lengths(ss)))
    expect_equal(.twrssf_n(ss, imissCutoff = 1), sum(lengths(ss)))
})

test_that(".twasQssUnivariateFitCtx keeps z, ids and LD reference aligned", {
    skip_if_not_installed("PlinkMatrix")
    ss <- .twrssfQcd
    sketch <- ldReference(ss)[[1L]]
    args <- list(ss, ss$study[[1L]], ss$context[[1L]], ss$trait[[1L]], sketch)
    plain <- exec(pecotmr:::.twasQssUnivariateFitCtx, !!!args)
    cut <- suppressMessages(exec(
        pecotmr:::.twasQssUnivariateFitCtx,
        !!!args,
        cutoffs = list(mafCutoff = 0.2, macCutoff = 0, imissCutoff = 1)
    ))
    expect_lt(length(cut$variantIds), length(plain$variantIds))
    # z, the stored variant names and the LD reference all agree on the set:
    # the in-memory reference block holds exactly the kept variants, with its
    # dosage realized once for every method fitted to it.
    expect_equal(length(cut$stat$z), length(cut$variantIds))
    expect_equal(cut$stat$variantNames, cut$variantIds)
    expect_equal(nrow(cut$ldReference), length(cut$variantIds))
    expect_true(is.matrix(
        SummarizedExperiment::assay(cut$ldReference, "dosage")
    ))
    R <- pecotmr:::.ldFromRef(cut$ldReference, cut$variantIds, "test")
    expect_equal(rownames(R), cut$variantIds)
    keep <- is_in(plain$variantIds, cut$variantIds)
    expect_equal(cut$stat$z, plain$stat$z[keep])
})

# ===========================================================================
# Fine-mapping method resolution and per-token argument plumbing
# ===========================================================================

test_that("no fineMappingResult means no fine-mapping methods are present", {
    expect_equal(
        pecotmr:::.twasFineMappingMethodsPresent(NULL),
        character(0)
    )
})

test_that("a fine-mapping token with no weight extractor is refused", {
    # susie/susieInf/mvsusie/fsusie have adapters; `ser` is a
    # fine-mapping-only method with no weights to extract, so asking for it
    # is an error rather than a silently missing row.
    expect_null(pecotmr:::.twasCheckFmAdapters(character(0)))
    expect_error(
        pecotmr:::.twasCheckFmAdapters("ser"),
        "method\\(s\\) ser have no TWAS-weight extractor"
    )
})

test_that("per-token user arguments default to an empty list", {
    # NULL would splice as a missing argument rather than "nothing to add".
    expect_equal(pecotmr:::.twasUserArgs(list(), "susie"), list())
    expect_equal(
        pecotmr:::.twasUserArgs(list(susie = list(L = 5)), "susie"),
        list(L = 5)
    )
})

# ===========================================================================
# The methods= argument in its three accepted shapes
# ===========================================================================

test_that("method tokens are read from a character vector or a named list", {
    # The argument reaches here as either a character vector or a list keyed
    # by implementation name; both must yield the same bare tokens so the
    # downstream comparisons work on one vocabulary.
    f <- pecotmr:::.twasMethodTokensFromArg
    expect_equal(f(c("lasso", "enet")), c("lasso", "enet"))
    expect_equal(
        f(list(lasso = list(), enet = list())),
        c("lasso", "enet")
    )
    # Anything else contributes no tokens rather than erroring.
    expect_equal(f(42), character(0))
})

test_that("mrmash is stripped from either shape, leaving others intact", {
    # mrmash is dispatched by the joint path, so the per-method loop must not
    # also run it -- otherwise the tuple is fitted twice.
    g <- pecotmr:::.twasMsDropMethods
    expect_equal(g(c("lasso", "mrmash", "enet"), "mrmash"), c("lasso", "enet"))
    expect_equal(
        names(g(
            list(lasso_weights = list(), mrmash_weights = list()),
            "mrmash"
        )),
        "lasso_weights"
    )
    # Several methods go at once.
    expect_equal(
        g(c("lasso", "mrmash", "mvsusie"), c("mrmash", "mvsusie")),
        "lasso"
    )
    # An unrecognised shape passes through untouched.
    expect_equal(g(42, "mrmash"), 42)
})

# ===========================================================================
# Merging per-region and joint results
# ===========================================================================

test_that("merging regions short-circuits on none and on one", {
    # A single region needs no key-wise merge, and no regions is NULL rather
    # than an empty collection the caller would have to special-case anyway.
    data(twasWeightsExample)
    expect_null(pecotmr:::.twasMergeRegionResults(list(), NULL))
    expect_identical(
        pecotmr:::.twasMergeRegionResults(list(twasWeightsExample), NULL),
        twasWeightsExample
    )
})

test_that("assembling per-tuple and joint results covers all four cases", {
    # Both empty is an error -- the run produced nothing and returning an
    # empty collection would look like a successful null result.
    data(twasWeightsExample)
    tw <- twasWeightsExample
    expect_error(
        pecotmr:::.twasQdsAssemble(NULL, NULL),
        "no \\(context, trait\\) pair produced any weights"
    )
    expect_identical(pecotmr:::.twasQdsAssemble(tw, NULL), tw)
    expect_identical(pecotmr:::.twasQdsAssemble(NULL, tw), tw)
})

test_that("an empty methods argument is detected in either shape", {
    expect_true(pecotmr:::.twasMethodsEmpty(character(0)))
    expect_true(pecotmr:::.twasMethodsEmpty(list()))
    expect_false(pecotmr:::.twasMethodsEmpty("lasso"))
})

# ---------------------------------------------------------------------------
# Multivariate skip/merge paths: a region or tuple that produces no fit must
# drop out quietly rather than contributing empty weights.
# ---------------------------------------------------------------------------

test_that(".twasQssAssemble passes the joint result through alone", {
    jr <- "SENTINEL_JOINT"
    expect_identical(
        pecotmr:::.twasQssAssemble(list(), jr),
        jr
    )
})

test_that(".twasMsJointPhase aborts when only mrmash asked and it fails", {
    local_mocked_bindings(
        .twasDispatchJointSpecsMultiStudy = function(...) NULL,
        .package = "pecotmr"
    )
    # Stripping mrmash leaves nothing, so a NULL joint result is fatal
    # rather than a fall-through to the per-tuple phase.
    expect_error(
        pecotmr:::.twasMsJointPhase(
            list(spec1 = "x"),
            "mrmash",
            list(data = NULL, backend = NULL, verbose = FALSE)
        ),
        "no joint fits produced"
    )
})

test_that(".twasRunJointSpecGrid returns NULL when every region is empty", {
    local_mocked_bindings(
        .twasJointSpecRegionWork = function(...) {
            pecotmr:::.qtlWorkValue(NULL)
        },
        .twasRegionLabel = function(x) "rX",
        .package = "pecotmr"
    )
    expect_null(
        pecotmr:::.twasRunJointSpecGrid(
            spec = list(list(axes = "context", scope = NULL)),
            tokens = "mrmash",
            contexts = NULL,
            traits = "T1",
            marker = NULL,
            ctx = list(xRegions = list(1, 2))
        )
    )
})

test_that(".fmrAnyCvResult reports whether any row carries cross-validation", {
    # Not a fine-mapping result at all, and a result whose rows carry no
    # cvResult, both answer FALSE; one row with a cvResult answers TRUE.
    expect_false(pecotmr:::.fmrAnyCvResult(NULL))
    expect_false(pecotmr:::.fmrAnyCvResult("not a result"))
    tl <- data.frame(
        variant_id = "chr1:100:A:G",
        pip = 0.5,
        stringsAsFactors = FALSE
    )
    bare <- FineMappingRow("chr1:100:A:G", list(), tl)
    noCv <- QtlFineMappingResult(
        studyName = "S",
        context = "C",
        trait = "T",
        method = "susie",
        entry = list(bare)
    )
    expect_false(pecotmr:::.fmrAnyCvResult(noCv))
    expect_false(.fmrAnyCvResult(noCv[0]))
    expect_error(
        .twasCheckFineMappingMethods("susie", noCv, "QtlDataset", cvFolds = 2),
        "carries no cross-validation"
    )
    expect_equal(.twasFineMappingFitIds(noCv, "S", "C", "T"), list())
    withCv <- QtlFineMappingResult(
        studyName = "S",
        context = "C",
        trait = "T",
        method = "susie",
        entry = list(FineMappingRow(
            "chr1:100:A:G",
            list(),
            tl,
            cvResult = list(
                samplePartition = data.frame(
                    Sample = c("s1", "s2"),
                    Fold = c(1L, 2L)
                )
            )
        ))
    )
    expect_true(pecotmr:::.fmrAnyCvResult(withCv))
})

test_that("a per-method bundle may name wrapper and engine arguments", {
    skip_if_not_installed("mr.mashr")
    # A token's arguments are one flat bag that .splitMethodArgs routes in
    # two directions, so both destinations' names are legal and the bundle
    # is NOT coerced into the engine's Options record -- that would reject
    # the wrapper half.
    wrapper <- TwasWeightsMethodsParam(
        qtlDatasetMethods = list(
            mrmash = list(dataDrivenPriorMatrices = list())
        )
    )
    expect_true(is_in(
        "dataDrivenPriorMatrices",
        names(wrapper$qtlDatasetMethods$mrmash)
    ))
    engine <- TwasWeightsMethodsParam(
        qtlDatasetMethods = list(mrmash = list(max_iter = 5))
    )
    expect_true(is_in("max_iter", names(engine$qtlDatasetMethods$mrmash)))
    # A name belonging to neither reaches nothing, so it is a mistake.
    expect_error(
        TwasWeightsMethodsParam(
            qtlDatasetMethods = list(mrmash = list(zzz = 1))
        ),
        "unknown argument"
    )
})

test_that("a fit-derived method takes no options but can be selected", {
    # Naming one with list() selects it, which the aggregator could not
    # express -- it conflated selecting a method with configuring one.
    expect_s4_class(
        TwasWeightsMethodsParam(qtlDatasetMethods = list(mvsusie = list())),
        "TwasWeightsMethodsParam"
    )
    expect_error(
        TwasWeightsMethodsParam(
            qtlDatasetMethods = list(susie = list(L = 1))
        ),
        "extracts weights from a fit supplied via"
    )
})

test_that("an entry must come from that method's constructor for that path", {
    skip_if_not_installed("glmnet")
    # lasso and enet share the glmnet constructor, so the check is on the
    # engine the method uses -- and now on the engine for THIS path, which
    # the path-blind aggregator could not narrow to.
    expect_s4_class(
        TwasWeightsMethodsParam(
            qtlDatasetMethods = list(enet = GlmnetOptions())
        ),
        "TwasWeightsMethodsParam"
    )
    expect_error(
        TwasWeightsMethodsParam(qtlDatasetMethods = list(lasso = QggOptions())),
        "uses the 'glmnet' or 'grpreg' constructor"
    )
    # A method with several backends takes any of their constructors.
    expect_error(
        TwasWeightsMethodsParam(
            qtlDatasetMethods = list(bayesA = GlmnetOptions())
        ),
        "uses the 'qgg' or 'hibayes' constructor"
    )
    expect_s4_class(
        TwasWeightsMethodsParam(
            qtlDatasetMethods = list(bayesA = HibayesOptions())
        ),
        "TwasWeightsMethodsParam"
    )
})

test_that("each path takes that path's own constructor", {
    # lasso fits with glmnet on individual data and with pecotmr's lassosum
    # solver on summary statistics. The aggregator accepted either for
    # either; the slots now say which belongs where.
    skip_if_not_installed("glmnet")
    expect_s4_class(
        TwasWeightsMethodsParam(
            qtlDatasetMethods = list(lasso = GlmnetOptions()),
            qtlSumStatsMethods = list(lasso = LassosumOptions())
        ),
        "TwasWeightsMethodsParam"
    )
    expect_s4_class(
        TwasWeightsMethodsParam(
            qtlSumStatsMethods = list(
                mcp = PenalizedRssOptions(),
                dprGibbs = SdprOptions()
            )
        ),
        "TwasWeightsMethodsParam"
    )
    # Crossed over, each is wrong for the slot it is in.
    expect_error(
        TwasWeightsMethodsParam(
            qtlDatasetMethods = list(lasso = LassosumOptions())
        ),
        "options are for QtlSumStats"
    )
    # dprVb has no summary-statistics path at all.
    expect_error(
        TwasWeightsMethodsParam(qtlSumStatsMethods = list(dprVb = list())),
        "dprVb is not a method this pipeline runs on QtlSumStats"
    )
})

test_that("a fine-mapping method's TWAS rows keep none of its fit", {
    # Its weights are extracted from the fineMappingResult's fit; a row
    # keeping it too held a second copy per (gene, context).
    for (tk in c("susie", "susieInf", "mvsusie", "fsusie")) {
        expect_identical(pecotmr:::.twasRowRetention(tk, "full"), "none")
    }
    expect_identical(pecotmr:::.twasRowRetention("lasso", "full"), "full")
    expect_identical(pecotmr:::.twasRowRetention(NULL, "slim"), "slim")
    # The joint engine's floor (it keeps its fits) yields to the same rule.
    cfg <- list(fitRetention = "none")
    expect_identical(pecotmr:::.jointRetentionLevel(cfg, "mvsusie"), "none")
    expect_identical(pecotmr:::.jointRetentionLevel(cfg, "mrmash"), "slim")
})

test_that("TWAS checks the scale of matching fits and CV-only rows", {
    qd <- .tp_makeQtlDataset(traits = "ENSG_A")
    .tp_mockFits()
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        .package = "pecotmr"
    )
    run <- function(fm, scaled, cv = CrossValidationParam()) {
        twasWeightsPipeline(
            qd,
            methods = "susie",
            fineMappingResult = fm,
            cisWindow = 1000L,
            residualizationParam = ResidualizationParam(
                scaleResiduals = scaled
            ),
            crossValidationParam = cv,
            verbose = 0
        )
    }
    fm <- .tp_makeStubFineMappingResult(traits = c("ENSG_A", "ENSG_B"))
    fm$standardized <- c(FALSE, TRUE)
    expect_error(run(fm, TRUE), "scaleResiduals = FALSE")
    expect_false(weightStandardized(run(fm, FALSE)))
    cv <- list(samplePartition = data.frame(Sample = "s1", Fold = 1L))
    only <- QtlFineMappingResult(
        studyName = "study1",
        context = "brain",
        trait = "ENSG_A",
        method = "susie",
        entry = list(pecotmr:::.fmCvOnlyRow(cv)),
        weightStandardized = TRUE
    )
    expect_error(
        run(only, FALSE, CrossValidationParam(folds = 2, fitFullData = FALSE)),
        "scaleResiduals = TRUE"
    )
})

test_that("a fine-mapping fit on other variants than TWAS's is refused", {
    cond <- tibble::tibble(study = "s", context = "c", trait = "t")
    check <- function(fitIds, xIds) {
        pecotmr:::.twasAssertFitVariants(fitIds, xIds, "susie", cond)
    }
    ids <- c("v1", "v2", "v3")
    # A fit that does not say what its variants are is not checked.
    expect_null(check(NULL, ids))
    expect_null(check(ids, ids))
    expect_error(
        check(c(ids, "v4", "v5"), c("v1", "v3")),
        "is on 5 variants, but the genotypes TWAS reads for it are on 2 \\(3"
    )
    expect_error(check(rev(ids), ids), "the same variants in another order")
})

test_that("TWAS under another genotype filter than its fine-mapping stops", {
    skip_if_not_installed("pgenlibr")
    data <- .fitSamplesDataset()
    window <- .fitSamplesWindow()
    fm <- suppressWarnings(suppressMessages(fineMappingPipeline(
        data,
        methods = "susie",
        region = window,
        contexts = "brain",
        traitId = "g1",
        seed = 1L
    )))
    # The fine-mapping fit is on every variant of the window; a MAF cutoff
    # leaves TWAS fewer, which its weights cannot be read for.
    expect_error(
        suppressWarnings(suppressMessages(twasWeightsPipeline(
            data,
            methods = "susie",
            fineMappingResult = fm,
            region = window,
            contexts = "brain",
            traitId = "g1",
            genotypeFilterParam = GenotypeFilterParam(mafCutoff = 0.3),
            seed = 1L
        ))),
        "same genotypeFilterParam"
    )
})

test_that("both kinds of method run together on one read", {
    .tp_mockClosedForm()
    skip_if_not_installed("pgenlibr")
    skip_if_not_installed("mr.mashr")
    window <- .fitSamplesWindow()
    # g1 and g2, which observe different samples; g3 observes g1's.
    traits <- c("g1", "g2")
    alone <- function(method) {
        suppressWarnings(suppressMessages(twasWeightsPipeline(
            .fitSamplesDataset(),
            methods = method,
            jointSpecification = "trait",
            region = window,
            traitId = traits,
            seed = 1L
        )))
    }
    lasso <- alone("lasso")
    mrmash <- alone("mrmash")
    run <- .countBlocks(suppressWarnings(twasWeightsPipeline(
        .fitSamplesDataset(),
        methods = c("lasso", "mrmash"),
        jointSpecification = "trait",
        region = window,
        traitId = traits,
        seed = 1L
    )))
    # One read of the window serves both kinds of fit.
    expect_equal(run$reads, 1L)
    both <- S4Vectors::mcols(run$result)
    # The lasso's fits of the traits together share their rows with
    # mr.mash's, so the methods' weight sets add up rather than the rows.
    expect_equal(
        nrow(pecotmr:::.twasCells(run$result)),
        nrow(pecotmr:::.twasCells(lasso)) + nrow(pecotmr:::.twasCells(mrmash))
    )
    # Each method's fits are what asking for it alone gives.
    weightsAt <- function(res, method, context, trait) {
        weights(
            res,
            studyName = "s",
            context = context,
            trait = trait,
            method = method
        )
    }
    for (context in c("brain", "liver")) {
        for (trait in traits) {
            expect_equal(
                weightsAt(run$result, "lasso", context, trait),
                weightsAt(lasso, "lasso", context, trait)
            )
            expect_equal(
                weightsAt(run$result, "mrmash", context, trait),
                weightsAt(mrmash, "mrmash", context, trait)
            )
        }
    }
})

test_that("a multi-study run takes both kinds of method", {
    .tp_mockFits()
    skip_if_not_installed("pgenlibr")
    skip_if_not_installed("mr.mashr")
    res <- suppressWarnings(suppressMessages(twasWeightsPipeline(
        .fitSamplesTwoStudies(),
        methods = c("lasso", "mrmash"),
        jointSpecification = "context",
        region = .fitSamplesWindow(),
        traitId = "g1",
        seed = 1L
    )))
    expect_setequal(methodNames(res), c("lasso", "mrmash"))
    expect_setequal(as.character(S4Vectors::mcols(res)$study), c("s", "s2"))
    # Each study's two contexts of g1, by each method.
    expect_equal(nrow(res), 8L)
})

test_that(".twasNormKeep keeps a multi-word method's options", {
    # Their list keys (bayes_r_weights) do not strip to their tokens (bayesR).
    norm <- pecotmr:::.twasNormalizeMethods(c(
        "mrmash",
        "bayesR",
        "dprVb",
        "lasso"
    ))
    norm$methodList$dpr_vb_weights <- list(nK = 4L)
    kept <- pecotmr:::.twasNormKeep(norm, c("dprVb", "lasso"))
    expect_equal(kept$tokens, c("dprVb", "lasso"))
    expect_setequal(
        pecotmr:::.twasTokensFromMethodList(kept$methodList),
        c("dprVb", "lasso")
    )
    expect_equal(kept$methodList$dpr_vb_weights, list(nK = 4L))
})

test_that("a worker's engine error reaches the caller of the pipeline", {
    skip_if_not_installed("pgenlibr")
    local_mocked_bindings(
        lassoWeights = function(...) stop("the engine's own message"),
        .package = "pecotmr"
    )
    expect_error(
        suppressMessages(twasWeightsPipeline(
            .fitSamplesDataset(),
            methods = "lasso",
            region = .fitSamplesWindow(),
            seed = 1L
        )),
        "the engine's own message",
        fixed = TRUE
    )
})

test_that("retainX reaches only a full fit that can hold X", {
    # Told by each weight function's own formal.
    expect_setequal(
        pecotmr:::.twasTokensKeepingX(),
        c(
            "lasso",
            "enet",
            "ridge",
            "scad",
            "mcp",
            "mrash",
            "dprGibbs",
            "dprVb",
            "dprAdaptiveGibbs"
        )
    )
    apply <- pecotmr:::.twasApplyRetainFit
    expect_identical(
        apply(list(), "full", TRUE, "lassoWeights"),
        list(fitRetention = "full", retainX = TRUE)
    )
    expect_identical(
        apply(list(), "full", FALSE, "lassoWeights"),
        list(fitRetention = "full")
    )
    # A fit with no copy of X takes no such argument...
    expect_identical(
        apply(list(), "full", TRUE, "mrmashWeights"),
        list(fitRetention = "full")
    )
    # ...and a method's own lower level stands, with nothing to keep it in.
    expect_identical(
        apply(list(fitRetention = "slim"), "full", TRUE, "lassoWeights"),
        list(fitRetention = "slim")
    )
    expect_identical(apply(list(), "none", FALSE, "lassoWeights"), list())
})

test_that("twasWeightsPipeline rejects retainX unless the fit is full", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    required <- "requires `fitRetention = \"full\"`"
    # The default level included, before any genotypes are read.
    expect_error(
        twasWeightsPipeline(qd, methods = "lasso", retainX = TRUE),
        required,
        fixed = TRUE
    )
    for (level in c("slim", "none")) {
        expect_error(
            twasWeightsPipeline(
                qd,
                methods = "lasso",
                fitRetention = level,
                retainX = TRUE
            ),
            required,
            fixed = TRUE
        )
    }
    expect_error(
        twasWeightsPipeline(
            qd,
            methods = "lasso",
            fitRetention = "full",
            retainX = NA
        ),
        "retainX"
    )
    # Summary statistics have no X to keep.
    expect_error(
        twasWeightsPipeline(
            .tp_makeQtlSumStats(),
            methods = "lasso",
            fitRetention = "full",
            retainX = TRUE
        ),
        "unused argument"
    )
})

test_that("a multi-study run rejects retainX before any study runs", {
    local_mocked_bindings(
        .twasPerStudy = function(qd, cfg) abort("a study ran"),
        .package = "pecotmr"
    )
    expect_error(
        twasWeightsPipeline(
            .tp_makeMultiStudy(),
            methods = "lasso",
            retainX = TRUE
        ),
        "requires `fitRetention = \"full\"`",
        fixed = TRUE
    )
})

test_that("a multi-study joint record carries retainX", {
    record <- pecotmr:::.twasMsJointCfg(
        list(
            retainX = TRUE,
            genotypeFilterParam = GenotypeFilterParam(),
            phenotypeFilterParam = PhenotypeFilterParam()
        ),
        NULL,
        NULL
    )
    expect_true(record$retainX)
})

test_that("retainX says when no method's fit has a copy of X", {
    check <- pecotmr:::.twasCheckRetainX
    expect_error(
        check(TRUE, "full", c("bayesR", "mrmash")),
        "bayesR, mrmash hold no copy of X"
    )
    # A method with no copy loses nothing beside one that keeps it.
    expect_silent(check(TRUE, "full", c("lasso", "bayesR")))
    expect_silent(check(FALSE, "slim", "bayesR"))
    expect_silent(check(TRUE, "full", NULL))
})

test_that("a TWAS fit keeps X only if asked", {
    skip_if_not_installed("pgenlibr")
    fitsAt <- function(retainX) {
        res <- suppressMessages(twasWeightsPipeline(
            .fitSamplesDataset(),
            methods = "lasso",
            region = .fitSamplesWindow(),
            fitRetention = "full",
            retainX = retainX,
            seed = 1L
        ))
        cell <- list(
            res,
            studyName = "s",
            context = "brain",
            trait = "g1",
            method = "lasso"
        )
        list(
            weights = exec(weights, !!!cell),
            fit = exec(methodFits, !!!cell)
        )
    }
    full <- fitsAt(FALSE)
    withX <- fitsAt(TRUE)
    expect_identical(full$fit$call$x, quote(x))
    expect_true(is.matrix(withX$fit$call$x))
    # Dropping it changes nothing else the fit knows.
    expect_equal(full$weights, withX$weights)
    expect_equal(full$fit$cvm, withX$fit$cvm)
    expect_lt(
        length(serialize(full$fit, NULL)),
        length(serialize(withX$fit, NULL))
    )
})

test_that("retainX leaves a fine-mapping method's rows keeping no fit", {
    skip_if_not_installed("pgenlibr")
    ds <- .fitSamplesDataset()
    window <- .fitSamplesWindow()
    fm <- suppressMessages(fineMappingPipeline(
        ds,
        methods = "susie",
        region = window,
        seed = 1L
    ))
    res <- suppressWarnings(suppressMessages(twasWeightsPipeline(
        ds,
        methods = c("lasso", "susie"),
        fineMappingResult = fm,
        region = window,
        fitRetention = "full",
        retainX = TRUE,
        seed = 1L
    )))
    fitOf <- function(method) {
        methodFits(
            res,
            studyName = "s",
            context = "brain",
            trait = "g1",
            method = method
        )
    }
    expect_true(is.matrix(fitOf("lasso")$call$x))
    expect_length(fitOf("susie"), 0L)
})

test_that("a multi-study run keeps X in its individual-level fits if asked", {
    skip_if_not_installed("pgenlibr")
    skip_if_not_installed("mr.mashr")
    # The lasso's fits are the ones checked; mr.mash's only added time.
    res <- suppressWarnings(suppressMessages(twasWeightsPipeline(
        .fitSamplesTwoStudies(),
        methods = "lasso",
        jointSpecification = "context",
        region = .fitSamplesWindow(),
        traitId = "g1",
        fitRetention = "full",
        retainX = TRUE,
        seed = 1L
    )))
    for (study in c("s", "s2")) {
        fit <- methodFits(
            res,
            studyName = study,
            context = "brain",
            trait = "g1",
            method = "lasso"
        )
        expect_true(is.matrix(fit$call$x))
    }
})

test_that("twasWeightsPipeline says when fitRetention = 'full' can't be kept", {
    # Not every method distinguishes the levels; for the rest "full" would be
    # silently indistinguishable from "slim". The SuSiE family keeps no fit
    # on its rows either way: the fine-mapping result holds it.
    expect_error(
        twasWeightsPipeline(
            .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A"),
            methods = "susie",
            fitRetention = "full"
        ),
        "honoured on QtlDataset input only by mrmash, lasso"
    )
    # A mixed run warns and proceeds -- lasso honours "full", susie does not.
    # Asserted on the rule itself: driving it through the pipeline would also
    # need a fine-mapping result, which tests the fixture rather than the rule.
    warnFull <- pecotmr:::.twasWarnUnretainableDetail
    expect_warning(
        warnFull("full", c("susie", "lasso"), "QtlDataset"),
        "susie retain their usual fit"
    )
    expect_silent(
        warnFull("full", c("lasso", "mrmash", "bayesR", "mrash"), "QtlDataset")
    )
    expect_silent(warnFull("slim", "susie", "QtlDataset"))
    expect_silent(warnFull("none", "susie", "QtlDataset"))
    # On summary statistics the shrinkage-grid methods keep their candidate
    # coefficients at "full"; PRS-CS keeps the same fit either way.
    expect_silent(warnFull("full", c("lasso", "scad"), "QtlSumStats"))
    expect_warning(
        warnFull("full", c("lasso", "prsCs"), "QtlSumStats"),
        "prsCs retain their usual fit"
    )
    expect_error(
        warnFull("full", "prsCs", "QtlSumStats"),
        "honoured on QtlSumStats input only by"
    )
    # Tokens unknown yet (methods = NULL) defers rather than guessing.
    expect_silent(warnFull("full", NULL, "QtlDataset"))
})

test_that("twasWeightsPipeline(QtlSumStats) hands its fitRetention down", {
    # A weight function taking fitRetention receives the run's level --
    # "none" too, which the fine-mapping adapters here need told -- unless
    # the method sets its own; the fit it returns is kept on the row.
    ss <- .tp_makeQtlSumStats()
    seen <- new.env(parent = emptyenv())
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        lassosumRssWeights = function(
            stat,
            ldReference,
            fitRetention = "none",
            ...
        ) {
            seen$level <- fitRetention
            w <- rep(0, length(stat$variantNames))
            if (identical(fitRetention, "none")) {
                return(w)
            }
            `attr<-`(w, "fit", list(level = fitRetention))
        },
        .package = "pecotmr"
    )
    run <- function(...) {
        suppressMessages(suppressWarnings(
            twasWeightsPipeline(ss, verbose = 0, ...)
        ))
    }
    fitOf <- function(res) {
        methodFits(
            res,
            studyName = "s1",
            context = "c1",
            trait = "t1",
            method = "lasso"
        )
    }
    slim <- run(methods = "lasso")
    expect_identical(seen$level, "slim")
    expect_identical(fitOf(slim), list(level = "slim"))
    none <- run(methods = "lasso", fitRetention = "none")
    expect_identical(seen$level, "none")
    expect_null(fitOf(none))
    own <- run(methods = list(lasso = list(fitRetention = "full")))
    expect_identical(seen$level, "full")
    expect_identical(fitOf(own), list(level = "full"))
})

test_that("twasWeightsPipeline: fitRetention rejects an unknown level", {
    expect_error(
        twasWeightsPipeline(
            .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A"),
            methods = "lasso",
            fitRetention = "trimmed"
        ),
        "must be one of"
    )
})

test_that("twasWeightsPipeline(QtlDataset): residualization reaches the fit", {
    # It was a declared formal that .twasPipelineQtlDataset did not even
    # take, so every QtlDataset run used the default regardless of the ask.
    cap <- new.env(parent = emptyenv())
    local_mocked_bindings(
        .fmResidGeno = function(x, residualizationParam, ...) {
            cap$geno <- residualizationParam
            matrix(
                0,
                nrow = 2,
                ncol = 2,
                dimnames = list(c("s1", "s2"), c("v1", "v2"))
            )
        },
        .package = "pecotmr"
    )
    suppressWarnings(try(
        suppressMessages(twasWeightsPipeline(
            .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A"),
            methods = "lasso",
            cisWindow = 1000L,
            verbose = 0,
            crossValidationParam = CrossValidationParam(folds = 0),
            residualizationParam = ResidualizationParam(
                residualizeGenotype = FALSE
            )
        )),
        silent = TRUE
    ))
    expect_false(cap$geno$residualizeGenotype)
})

test_that("twasWeightsPipeline(QtlDataset): usePCA adds top-PC rows", {
    # The TWAS peer of fineMappingPipeline's usePCA: a second dispatch cell
    # whose enumerator builds the same IndividualJointGroup with PC scores as
    # Y, so CV / ensemble / retention apply unchanged.
    qd <- .tp_makeQtlDataset(
        contexts = "brain",
        traits = c("ENSG_A", "ENSG_B")
    )
    mockArgs <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockIndividualWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    withPc <- suppressMessages(suppressWarnings(twasWeightsPipeline(
        qd,
        methods = "lasso",
        cisWindow = 1000L,
        verbose = 0,
        usePCA = TRUE,
        nPCs = 2L,
        crossValidationParam = CrossValidationParam(folds = 0),
        ensembleParam = EnsembleParam()
    )))
    # Without usePCA there are no PC rows: the end-to-end test at the top of
    # this file pins a default run's traitNames to the two genes.
    pcs <- unique(as.character(traitNames(withPc)))
    expect_true(any(str_detect(pcs, "^topPC")))
    # the per-trait rows are still there -- PC rows are additional
    expect_true(all(is_in(c("ENSG_A", "ENSG_B"), pcs)))
})

test_that("a joint method across studies needs a jointSpecification", {
    multi <- .tp_makeQtlDataset(
        contexts = c("brain", "liver"),
        traits = "ENSG_A"
    )
    multi2 <- .tp_makeQtlDataset(
        contexts = c("brain", "liver"),
        traits = "ENSG_B"
    )
    ms <- MultiStudyQtlDataset(qtlDatasets = list(s1 = multi, s2 = multi2))
    expect_error(
        twasWeightsPipeline(ms, methods = "mrmash", verbose = 0),
        paste0(
            "twasWeightsPipeline\\(MultiStudyQtlDataset\\): mrmash fit ",
            "conditions jointly"
        )
    )
})

test_that("a joint group resumes from the cache in full, from its own fit", {
    # A joint fit spans every condition of its group, so it is resumed only
    # when the cache holds them all -- reusing some while refitting the
    # others would mix two fits -- and only from rows of that same group: a
    # row of the tuple's own fit, or of another group's, is another fit.
    cached <- function(contexts, jointContexts, method = "mrmash") {
        TwasWeights(
            studyName = rep("s1", length(contexts)),
            context = contexts,
            trait = rep("t1", length(contexts)),
            method = rep(method, length(contexts)),
            entry = map(contexts, function(cx) {
                TwasWeightsRow(variantIds = "chr1:100:A:G", weights = 0.5)
            }),
            jointContexts = jointContexts
        )
    }
    cond <- tibble(study = "s1", context = c("c1", "c2"), trait = "t1")
    lookup <- function(cache) {
        pecotmr:::.jointTokenCacheLookup(
            new("TwasJointPipeline"),
            "mrmash",
            cond,
            cache
        )
    }
    # The group's own rows, its members in any order.
    expect_length(lookup(cached(c("c1", "c2"), rep("c2;c1", 2L))), 2L)
    # One condition cached out of two: no reuse.
    expect_null(lookup(cached("c1", "c1;c2")))
    # The tuples' own fits, another group's, or another method's are not it.
    expect_null(lookup(cached(c("c1", "c2"), NULL)))
    expect_null(lookup(cached(c("c1", "c2"), rep("c1;c2;c3", 2L))))
    expect_null(lookup(cached(c("c1", "c2"), rep("c1;c2", 2L), "lasso")))
    # No cache at all is the ordinary case and must not error.
    expect_null(lookup(NULL))
})

test_that("twasWeightsPipeline: multivariate resume is all-or-nothing", {
    # The unit test above asks the group lookup directly, which cannot tell a
    # cache hit from a mocked fit -- both hand back weights. Here the fitter
    # is a counting spy, so "reused" means it was never reached.
    ss <- .tp_makeQtlSumStats(n_entries = 2L) # 2 contexts of (s1, t1)
    calls <- new.env(parent = emptyenv())
    calls$n <- 0L
    mockArgs <- c(
        list(
            .handleDosage = .tp_mockExtractor(),
            mrmashRssWeights = function(stat, ldReference, ...) {
                calls$n <- calls$n + 1L
                k <- if (is.matrix(stat$z)) ncol(stat$z) else 1L
                ids <- stat$variantNames
                matrix(0, length(ids), k, dimnames = list(ids, NULL))
            }
        ),
        .tp_mockSumstatWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)

    # Cold run: one joint fit spans both contexts of the group.
    cold <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(
            ss,
            methods = "mrmash",
            jointSpecification = "context",
            verbose = 0
        )
    ))
    expect_equal(nrow(cold), 2L)
    expect_equal(calls$n, 1L)

    # Every context of the group is cached, so nothing is refitted.
    calls$n <- 0L
    warm <- suppressMessages(suppressWarnings(twasWeightsPipeline(
        ss,
        methods = "mrmash",
        jointSpecification = "context",
        verbose = 0,
        twasWeights = cold
    )))
    expect_equal(nrow(warm), 2L)
    expect_equal(calls$n, 0L)

    # One context short: the whole group refits rather than mixing two fits.
    calls$n <- 0L
    partial <- cold[1]
    expect_equal(nrow(partial), 1L)
    refit <- suppressMessages(suppressWarnings(twasWeightsPipeline(
        ss,
        methods = "mrmash",
        jointSpecification = "context",
        verbose = 0,
        twasWeights = partial
    )))
    expect_equal(nrow(refit), 2L)
    expect_equal(calls$n, 1L)
})

test_that(".ensembleAssertCv reports the fold count it actually saw", {
    # The message interpolated `crossValidation$folds`, but the formal is
    # `crossValidationParam` -- so firing the assertion raised glue's own
    # "failed to evaluate" instead of the actionable message. Error paths
    # are where this hides: the condition was right, only the report was not.
    expect_error(
        pecotmr:::.ensembleAssertCv(
            EnsembleParam(enabled = TRUE),
            CrossValidationParam(folds = 0)
        ),
        "requires CrossValidationParam\\(folds >= 2\\); got folds = 0"
    )
    # Enabled with folds, or disabled entirely, both pass silently.
    expect_silent(pecotmr:::.ensembleAssertCv(
        EnsembleParam(enabled = TRUE),
        CrossValidationParam(folds = 5)
    ))
    expect_silent(pecotmr:::.ensembleAssertCv(
        EnsembleParam(),
        CrossValidationParam(folds = 0)
    ))
})

# ---------------------------------------------------------------------------
# The weight SCALE record
#
# `weight_standardized` is published alongside every weight, and it cannot be
# recovered from the numbers: the standardized-to-raw conversion is a
# per-variant factor 1/sqrt(2*af*(1-af)), so the two scales differ by an
# allele-frequency-dependent amount at every variant and neither is
# recognisable on its own. The pipelines therefore record it rather than take
# it as an argument: from the residualization settings on individual-level
# data, and always standardized on summary statistics.
# ---------------------------------------------------------------------------

test_that("a summary-statistics run records the standardized scale itself", {
    # The RSS likelihood is written in standardized units, so the scale is not
    # the caller's to declare there -- the method has no such argument, and
    # its rows record TRUE on their own.
    ss <- .tp_makeQtlSumStats()
    expect_error(
        twasWeightsPipeline(ss, methods = "lasso", weightStandardized = FALSE),
        "unused argument"
    )
    mockArgs <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockSumstatWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(suppressWarnings(
        twasWeightsPipeline(ss, methods = "lasso", verbose = 0)
    ))
    expect_true(all(map_lgl(.collectionEntries(res), weightStandardized)))
})

test_that("twasWeightsPipeline(QtlDataset) records the accessor's scale", {
    qd <- .tp_makeQtlDataset(traits = "ENSG_A")
    mockArgs <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockIndividualWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    recorded <- function(...) {
        res <- suppressMessages(suppressWarnings(twasWeightsPipeline(
            qd,
            methods = "lasso",
            cisWindow = 1000L,
            estimatePi = FALSE,
            verbose = 0,
            crossValidationParam = CrossValidationParam(folds = 0),
            residualizationParam = ResidualizationParam(...)
        )))
        unique(map_lgl(.collectionEntries(res), weightStandardized))
    }
    # Derived, not declared: by default genotypes are standardized on the way
    # to every fitter, so there is nothing for a caller to say ...
    expect_true(recorded())
    # ... and turning the scaling off is recorded too.
    expect_false(recorded(scaleResiduals = FALSE))
})

test_that("no TWAS pipeline takes a standardizeGenotypes argument", {
    expect_false(is_in(
        "standardizeGenotypes",
        names(formals(pecotmr:::.twasPipelineQtlDataset))
    ))
})

# ---- joint fits receive the caller's settings ------------------------------

test_that("QtlDataset: explicit joint fits get every caller setting", {
    # The explicit-joint dispatch built its own pipeline record -- default
    # cross-validation, no fitRetention -- and handed the engine neither the
    # residualization settings nor the per-method options.
    cap <- new.env(parent = emptyenv())
    .captureJointEngine(cap)
    rp <- ResidualizationParam(scaleResiduals = FALSE)
    expect_error(
        suppressMessages(twasWeightsPipeline(
            .tp_makeQtlDataset(contexts = c("brain", "liver")),
            methods = list(mrmash = list(max_iter = 5)),
            traitId = "ENSG_A",
            cisWindow = 1000L,
            jointSpecification = "context",
            residualizationParam = rp,
            crossValidationParam = CrossValidationParam(
                folds = 2,
                fitFullData = FALSE
            ),
            fitRetention = "full",
            seed = 7L
        )),
        "no joint fits produced"
    )
    ind <- .capturedCall(cap, "individual")
    expect_identical(ind$args$residualizationParam, rp)
    expect_equal(ind$config$crossValidationParam$folds, 2)
    expect_false(ind$config$crossValidationParam$fitFullData)
    expect_equal(ind$config$fitRetention, "full")
    # Honest now that the setting reaches the fit.
    expect_false(ind$config$standardized)
    expect_equal(ind$args$methodList$mrmash_weights$max_iter, 5)
})

test_that("QtlSumStats: joint fits get fitRetention and the mr.mash options", {
    cap <- new.env(parent = emptyenv())
    .captureJointEngine(cap)
    expect_error(
        suppressMessages(twasWeightsPipeline(
            .tp_makeMultiCtxQtlSumStats(),
            methods = list(mrmash = list(max_iter = 5)),
            jointSpecification = "context",
            fitRetention = "full"
        )),
        "no joint fits produced"
    )
    ss <- .capturedCall(cap, "sumstats")
    expect_equal(ss$config$fitRetention, "full")
    expect_equal(ss$args$methodArgs$mrmash$max_iter, 5)
})

test_that("MultiStudyQtlDataset: joint fits get every caller setting", {
    cap <- new.env(parent = emptyenv())
    .captureJointEngine(cap)
    rp <- ResidualizationParam(scaleResiduals = FALSE)
    expect_error(
        suppressMessages(twasWeightsPipeline(
            .tp_makeMultiStudy(),
            methods = list(mrmash = list(max_iter = 5)),
            cisWindow = 1000L,
            jointSpecification = "context",
            residualizationParam = rp,
            crossValidationParam = CrossValidationParam(folds = 2),
            genotypeFilterParam = GenotypeFilterParam(mafCutoff = 0.05),
            fitRetention = "full",
            seed = 7L
        )),
        "no joint fits produced"
    )
    ind <- .capturedCall(cap, "individual")
    expect_identical(ind$args$residualizationParam, rp)
    expect_equal(ind$config$crossValidationParam$folds, 2)
    expect_equal(ind$config$fitRetention, "full")
    expect_equal(ind$args$methodList$mrmash_weights$max_iter, 5)
    expect_equal(ind$args$genotypeFilter$mafCutoff, 0.05)
    ss <- .capturedCall(cap, "sumstats")
    expect_equal(ss$config$fitRetention, "full")
    expect_equal(ss$args$methodArgs$mrmash$max_iter, 5)
})

test_that("refuses full-data weights from a CV-only fineMappingResult", {
    # A fine-mapping-derived weight is read off the fine-mapping fit, which a
    # cross-validation-only row does not have; a cross-validation-only TWAS
    # run needs only the folds, which the row does carry.
    cv <- list(samplePartition = data.frame(Sample = "s1", Fold = 1L))
    fmr <- QtlFineMappingResult(
        studyName = "s",
        context = "c",
        trait = "t",
        method = "susie",
        entry = list(pecotmr:::.fmCvOnlyRow(cv))
    )
    expect_error(
        pecotmr:::.twasCheckFineMappingMethods("susie", fmr, "QtlDataset"),
        "cross-validation-only"
    )
    expect_silent(pecotmr:::.twasCheckFineMappingMethods(
        "susie",
        fmr,
        "QtlDataset",
        cvFolds = 3,
        fitFullData = FALSE
    ))
})

# ===========================================================================
# Per-row LD references
# ===========================================================================

test_that("a multivariate TWAS group refuses contexts on two LD references", {
    # mr.mash fits a (study, trait)'s contexts together against one LD
    # matrix, so rows on different references cannot share the fit.
    gr <- GenomicRanges::GRanges(
        "chr1",
        IRanges::IRanges(100L * (1:5), width = 1L)
    )
    S4Vectors::mcols(gr) <- S4Vectors::DataFrame(
        SNP = sprintf("chr1:%d:A:G", 100L * (1:5)),
        A1 = "A",
        A2 = "G",
        Z = c(6, 5.5, 1, 0.5, 0.2),
        N = 1000L
    )
    ids <- sprintf("chr1:%d:A:G", 100L * (1:5))
    ldm <- function(rho) {
        LdMatrix(`dimnames<-`(rho^abs(outer(1:5, 1:5, "-")), list(ids, ids)))
    }
    ss <- QtlSumStats(
        studyName = c("S", "S"),
        context = c("c1", "c2"),
        trait = c("t1", "t1"),
        entry = list(gr, gr),
        genome = "hg19",
        ldReference = list(ldm(0.1), ldm(0.95)),
        qcOptions = list(step1 = "ok")
    )
    expect_error(
        suppressMessages(twasWeightsPipeline(
            ss,
            methods = "mrmash",
            jointSpecification = "context"
        )),
        "a joint fit uses one LD matrix"
    )
})

test_that("mr.mash across studies takes each study's own LD reference", {
    skip_if_not_installed("mr.mashr")
    skip_if_not(
        is_in("missing_y_method", names(formals(mr.mashr::mr.mash))),
        "mr.mashr predates missing_y_method"
    )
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
    # Two studies, each on its own panel; the second lacks the last variant.
    ss <- QtlSumStats(
        studyName = c("S1", "S2"),
        context = c("c1", "c1"),
        trait = c("t1", "t1"),
        entry = list(gr, gr[1:4]),
        genome = "hg19",
        ldReference = list(ldm(0.1), ldm(0.6)),
        qcOptions = list(step1 = "ok")
    )
    res <- suppressWarnings(suppressMessages(twasWeightsPipeline(
        ss,
        methods = "mrmash",
        jointSpecification = "study",
        verbose = 0
    )))
    md <- S4Vectors::mcols(res, use.names = FALSE)
    expect_equal(as.character(md$study), c("S1", "S2"))
    expect_true(all(md$jointStudies == "S1;S2"))
    # Composed with the context: each study's contexts on the study's own
    # reference, one mr.mash fit over the four conditions.
    both <- QtlSumStats(
        studyName = c("S1", "S1", "S2", "S2"),
        context = c("c1", "c2", "c1", "c2"),
        trait = rep("t1", 4L),
        entry = list(gr, gr, gr[1:4], gr[1:4]),
        genome = "hg19",
        ldReference = list(ldm(0.1), ldm(0.1), ldm(0.6), ldm(0.6)),
        qcOptions = list(step1 = "ok")
    )
    composed <- S4Vectors::mcols(
        suppressWarnings(suppressMessages(twasWeightsPipeline(
            both,
            methods = "mrmash",
            jointSpecification = list(c("study", "context")),
            verbose = 0
        ))),
        use.names = FALSE
    )
    expect_equal(as.character(composed$study), c("S1", "S1", "S2", "S2"))
    expect_equal(as.integer(composed$jointIndex), 1:4)
    # A study's own contexts on two references share no sample frame.
    mixed <- QtlSumStats(
        studyName = c("S1", "S1", "S2", "S2"),
        context = c("c1", "c2", "c1", "c2"),
        trait = rep("t1", 4L),
        entry = list(gr, gr, gr[1:4], gr[1:4]),
        genome = "hg19",
        ldReference = list(ldm(0.1), ldm(0.3), ldm(0.6), ldm(0.6)),
        qcOptions = list(step1 = "ok")
    )
    expect_error(
        suppressMessages(twasWeightsPipeline(
            mixed,
            methods = "mrmash",
            jointSpecification = list(c("study", "context")),
            verbose = 0
        )),
        "a joint fit uses one LD matrix"
    )
})

test_that("twasWeightsPipeline(QtlSumStats) lays a cisWindow around traitPos", {
    mockArgs <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockSumstatWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    # The entry's variants sit every 100 bp from chr1:100 to chr1:800 and the
    # trait at chr1:400, so the fit keeps the variants within `cisWindow` of
    # it; with no window it keeps them all.
    ss <- .tp_makeQtlSumStats(traitPos = GenomicRanges::GRanges("chr1:400"))
    keptIds <- function(cisWindow) {
        res <- suppressMessages(twasWeightsPipeline(
            ss,
            methods = "lasso",
            cisWindow = cisWindow,
            verbose = 0
        ))
        variantIds(
            res,
            studyName = "s1",
            context = "c1",
            trait = "t1",
            method = "lasso"
        )
    }
    expect_equal(keptIds(150), sprintf("chr1:%d:A:G", c(300L, 400L, 500L)))
    expect_equal(keptIds(0), "chr1:400:A:G")
    expect_equal(keptIds(NULL), sprintf("chr1:%d:A:G", 100L * (1:8)))
    # A tuple without a trait position has no window to lay.
    expect_error(
        twasWeightsPipeline(.tp_makeQtlSumStats(), cisWindow = 1000),
        "twasWeightsPipeline: `cisWindow` is laid around each tuple's trait",
        fixed = TRUE
    )
    # The selection is parsed before the window is laid, so naming a context
    # reaches the same check rather than failing on the unparsed selection.
    expect_error(
        twasWeightsPipeline(
            .tp_makeQtlSumStats(),
            contexts = "c1",
            cisWindow = 1000
        ),
        "twasWeightsPipeline: `cisWindow` is laid around each tuple's trait",
        fixed = TRUE
    )
})

test_that("twasWeightsPipeline(QtlSumStats) records traitPos and its window", {
    mockArgs <- c(
        list(.handleDosage = .tp_mockExtractor()),
        .tp_mockSumstatWeights(),
        list(.package = "pecotmr")
    )
    exec(local_mocked_bindings, !!!mockArgs)
    # A per-tuple fit's row carries its input's trait position and the window
    # the cisWindow laid around it, as a joint fit's row does.
    ss <- .tp_makeQtlSumStats(traitPos = GenomicRanges::GRanges("chr1:400"))
    res <- suppressMessages(twasWeightsPipeline(
        ss,
        methods = "lasso",
        cisWindow = 150,
        verbose = 0
    ))
    tp <- traitPosition(res)
    rg <- genomicRegion(res)
    expect_equal(
        as.character(GenomicRanges::seqnames(c(tp, rg))),
        c("chr1", "chr1")
    )
    expect_equal(GenomicRanges::start(tp), 400L)
    expect_equal(
        c(GenomicRanges::start(rg), GenomicRanges::end(rg)),
        c(250L, 550L)
    )
})

test_that("twasWeightsPipeline refuses a phenotype QC its fits cannot take", {
    keep <- PhenotypeFilterParam(naAction = "keep")
    expect_error(
        twasWeightsPipeline(
            .tp_makeQtlDataset(),
            methods = "lasso",
            phenotypeFilterParam = keep
        ),
        "twasWeightsPipeline: naAction = \"keep\" is not available"
    )
    expect_error(
        twasWeightsPipeline(
            .tp_makeMultiStudy(),
            methods = "lasso",
            phenotypeFilterParam = keep
        ),
        "naAction = \"keep\" is not available"
    )
})

# ===========================================================================
# Narrowed fine-mapping rows: their fits are reused whole, which warns once
# ===========================================================================

# The stub fine-mapping result with its rows narrowed to two of their three
# variants. A row is narrowed when it holds fewer variants than its fit has,
# so the stub fits, which the rows key into the fits dictionary, carry the
# PIPs of all three.
.tp_narrowedFineMapping <- function(...) {
    x <- .tp_makeStubFineMappingResult(...)
    methods::slot(x, "fits") <- map(
        x@fits,
        function(fit) c(fit, list(pip = c(0.9, 0.5, 0.1)))
    )
    endoapply(x, utils::head, 2L)
}

test_that("each twasWeightsPipeline method warns about narrowed fits", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    fromDataset <- .fitCoverageCondition(twasWeightsPipeline(
        qd,
        methods = "lasso",
        fineMappingResult = .tp_narrowedFineMapping()
    ))
    expect_s3_class(fromDataset, "pecotmrFitCoverage")
    expect_match(
        conditionMessage(fromDataset),
        "twasWeightsPipeline\\(\\): 1 row"
    )
    fromSumStats <- .fitCoverageCondition(twasWeightsPipeline(
        .tp_makeQtlSumStats(),
        methods = "lasso",
        fineMappingResult = .tp_narrowedFineMapping(
            studyName = "s1",
            contexts = "c1",
            traits = "t1"
        )
    ))
    expect_s3_class(fromSumStats, "pecotmrFitCoverage")
    fromStudies <- .fitCoverageCondition(twasWeightsPipeline(
        .tp_makeMultiStudy(),
        methods = "lasso",
        fineMappingResult = .tp_narrowedFineMapping()
    ))
    expect_s3_class(fromStudies, "pecotmrFitCoverage")
})

# A stand-in for one study's run that warns about the rows the collection's
# run has already named.
.tp_warnAndReturn <- function(...) {
    warn("twasWeightsPipeline(): narrowed", class = "pecotmrFitCoverage")
    "ran"
}

test_that("each study's run is muffled once the collection has warned", {
    local_mocked_bindings(
        twasWeightsPipeline = .tp_warnAndReturn,
        .package = "pecotmr"
    )
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    expect_no_warning(out <- pecotmr:::.twasPerStudy(qd, list()))
    expect_equal(out, "ran")
    expect_no_warning(
        out <- pecotmr:::.twasSumStats(.tp_makeQtlSumStats(), list())
    )
    expect_equal(out, "ran")
})

# ===========================================================================
# enet and ridge: glmnet on individual data, the penalized RSS solver on
# summary statistics, with the enet mixing settable on both
# ===========================================================================

test_that("enet and ridge are registered for both input kinds", {
    implFor <- pecotmr:::.twasMethodImplFor
    expect_equal(implFor("enet", "QtlDataset"), "enetWeights")
    expect_equal(implFor("enet", "QtlSumStats"), "enetRssWeights")
    expect_equal(implFor("ridge", "QtlDataset"), "ridgeWeights")
    expect_equal(implFor("ridge", "QtlSumStats"), "ridgeRssWeights")
    expect_true(is_in(
        "alpha",
        pecotmr:::.twasChainAccepted("enet", "QtlSumStats")
    ))
    expect_equal(
        pecotmr:::.twasTokensFromMethodList(list(ridge_weights = list())),
        "ridge"
    )
    expect_true(all(is_in(
        c("enet", "ridge"),
        pecotmr:::.twasFullDetailTokens("QtlSumStats")
    )))
})

test_that("the enet mixing reaches the individual-level wrapper", {
    seen <- NULL
    mocks <- list(
        .handleDosage = .tp_mockExtractor(),
        enetWeights = function(
            X,
            y,
            alpha = 0.5,
            methodArgs = GlmnetOptions()
        ) {
            seen <<- alpha
            rep(0, ncol(X))
        }
    )
    mockArgs <- c(mocks, list(.package = "pecotmr"))
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(twasWeightsPipeline(
        .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A"),
        methods = list(enet = list(alpha = 0.3)),
        cisWindow = 1000L,
        estimatePi = FALSE,
        verbose = 0,
        crossValidationParam = CrossValidationParam(folds = 0),
        ensembleParam = EnsembleParam()
    ))
    expect_equal(seen, 0.3)
    expect_setequal(methodNames(res), "enet")
})

test_that("enet and ridge run on summary statistics, alpha set per method", {
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        .package = "pecotmr"
    )
    # Each method draws its own held-out splits, so the lasso and the
    # alpha = 1 elastic net are compared under a deterministic selection.
    res <- suppressMessages(suppressWarnings(twasWeightsPipeline(
        .tp_makeQtlSumStats(),
        methods = list(
            lasso = list(selection = "minFbeta"),
            enet = list(alpha = 1, selection = "minFbeta"),
            ridge = list()
        ),
        verbose = 0
    )))
    expect_setequal(methodNames(res), c("lasso", "enet", "ridge"))
    # At alpha = 1 the elastic net is the lasso, so the two rows agree.
    rowOf <- function(m) {
        weights(res, studyName = "s1", context = "c1", trait = "t1", method = m)
    }
    expect_equal(as.numeric(rowOf("enet")), as.numeric(rowOf("lasso")))
    expect_true(all(rowOf("ridge") != 0))
})

test_that("an alphabet method's plain options are built for its backend", {
    # A method with several engines has no single constructor to read off its
    # signature, so the leftover options take its backend's.
    split <- pecotmr:::.splitMethodArgs(
        "bayesRWeights",
        list(nIter = 10, nub = 5)
    )
    expect_equal(split$nIter, 10)
    expect_equal(S4Vectors::metadata(split$methodArgs)$engine, "qgg")
    skip_if_not_installed("hibayes")
    split <- pecotmr:::.splitMethodArgs(
        "bayesRWeights",
        list(backend = "hibayes", dfvg = 5)
    )
    expect_equal(split$backend, "hibayes")
    expect_equal(S4Vectors::metadata(split$methodArgs)$engine, "hibayes")
    expect_equal(split$methodArgs$dfvg, 5)
})

# ---------------------------------------------------------------------------
# The molecular type the weights take from their data
# ---------------------------------------------------------------------------

test_that("twasWeightsPipeline records each context's type from the dataset", {
    plain <- .tp_makeQtlDataset(contexts = c("brain", "liver"))
    qd <- QtlDataset(
        studyName = "study1",
        genotypes = pecotmr:::.qtlGenotypeSe(plain),
        phenotypes = as.list(MultiAssayExperiment::experiments(plain))[
            c("brain", "liver")
        ],
        dataType = c(brain = "expression", liver = "splicing")
    )
    mockArgs <- list(
        .handleDosage = .tp_mockExtractor(),
        lassoWeights = function(X, Y, ...) {
            matrix(0.1, ncol(X), 1L, dimnames = list(colnames(X), NULL))
        },
        .package = "pecotmr"
    )
    exec(local_mocked_bindings, !!!mockArgs)
    res <- suppressMessages(twasWeightsPipeline(
        qd,
        methods = "lasso",
        cisWindow = 1e6,
        verbose = 0
    ))
    types <- map2_chr(
        as.character(res$context),
        as.character(res$trait),
        function(context, trait) {
            dataType(
                res,
                studyName = "study1",
                context = context,
                trait = trait,
                method = "lasso"
            )
        }
    )
    expect_equal(
        types,
        unname(c(brain = "expression", liver = "splicing")[
            as.character(res$context)
        ])
    )
    # A dataset that records none leaves the weights without one.
    untyped <- suppressMessages(twasWeightsPipeline(
        plain,
        methods = "lasso",
        cisWindow = 1e6,
        verbose = 0
    ))
    expect_null(dataType(
        untyped,
        studyName = "study1",
        context = "brain",
        trait = as.character(untyped$trait)[[1L]],
        method = "lasso"
    ))
})

test_that(".twasRecordDataTypes leaves alone what the data does not answer", {
    expect_null(pecotmr:::.twasRecordDataTypes(NULL, NULL))
    row <- list(lasso = NULL, enet = "old")
    expect_identical(pecotmr:::.twasRowDataType(row, NA_character_), row)
    expect_identical(
        pecotmr:::.twasRowDataType(row, "expression"),
        list(lasso = "expression", enet = "expression")
    )
})

# ---- h2: the heritability a run's methods start from ----
test_that("twasWeightsPipeline(QtlSumStats) gives each row's trait its h2", {
    ss <- .tp_makeQtlSumStats()
    seen <- list()
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        bayesRRssWeights = function(stat, ldReference, h2Estimate = NULL, ...) {
            seen <<- c(seen, list(h2Estimate))
            rep(0, length(stat$variantNames))
        },
        .package = "pecotmr"
    )
    run <- function(
        methods = "bayesR",
        h2Estimate = NULL,
        h2EstimateParam = NULL
    ) {
        seen <<- list()
        suppressMessages(suppressWarnings(
            twasWeightsPipeline(
                ss,
                methods = methods,
                h2Estimate = h2Estimate,
                h2EstimateParam = h2EstimateParam,
                verbose = 0
            )
        ))
        seen
    }
    # None: the method keeps its engines' own.
    expect_null(run()[[1L]])
    # Settings estimate the row's first, settled for the engines.
    estimated <- run(h2EstimateParam = .h2LocalSettings("lava"))[[1L]]
    expect_true(is.numeric(estimated) && estimated >= 0.001)
    expect_lte(estimated, 0.99)
    # One number serves every trait.
    expect_equal(run(h2Estimate = 0.35)[[1L]], 0.35)
    # An H2Estimate gives the row its value; a method's own setting wins.
    est <- suppressWarnings(estimateLocalH2(ss))
    S4Vectors::mcols(est)$h2 <- 0.42
    expect_equal(run(h2Estimate = est)[[1L]], 0.42)
    expect_equal(
        run(list(bayesR = list(h2Estimate = 0.3)), est)[[1L]],
        0.3
    )
    expect_error(
        run(h2EstimateParam = .h2LocalSettings("greml")),
        "the phenotype statistic needs individual-level data"
    )
    expect_error(
        run(h2Estimate = 0.3, h2EstimateParam = .h2LocalSettings("lava")),
        "not both"
    )
    # It must cover every selected tuple.
    two <- .tp_makeQtlSumStats(n_entries = 2L)
    one <- suppressWarnings(estimateLocalH2(two, contexts = "c1"))
    expect_error(
        suppressMessages(twasWeightsPipeline(
            two,
            methods = "bayesR",
            h2Estimate = one,
            verbose = 0
        )),
        "holds no row for 1 selected"
    )
})

test_that("twasWeightsPipeline(QtlDataset) estimates h2 in-sample", {
    qd <- .tp_makeQtlDataset(contexts = "brain", traits = "ENSG_A")
    seen <- list()
    local_mocked_bindings(
        .handleDosage = .tp_mockExtractor(),
        bayesNWeights = function(X, y, h2Estimate = NULL, ...) {
            seen <<- c(seen, list(h2Estimate))
            rep(0, ncol(X))
        },
        .package = "pecotmr"
    )
    run <- function(h2Estimate = NULL, h2EstimateParam = NULL) {
        seen <<- list()
        suppressMessages(twasWeightsPipeline(
            qd,
            methods = "bayesN",
            h2Estimate = h2Estimate,
            h2EstimateParam = h2EstimateParam,
            cisWindow = 1000L,
            estimatePi = FALSE,
            verbose = 0,
            crossValidationParam = CrossValidationParam(folds = 0)
        ))
        seen[[1L]]
    }
    est <- suppressWarnings(estimateLocalH2(qd, cisWindow = 1000L))
    want <- heritabilityEstimate(est)
    got <- suppressWarnings(run(h2EstimateParam = H2EstimateParam()))
    if (is.na(want)) {
        expect_null(got)
    } else {
        expect_equal(got, min(max(want, 0.001), 0.99))
    }
    S4Vectors::mcols(est)$h2 <- 0.25
    expect_equal(run(h2Estimate = est), 0.25)
})

test_that("a run's h2 reaches each method as that method takes it", {
    withH2 <- pecotmr:::.twasWithH2
    hdlL <- .h2LocalSettings("hdlL")
    estimated <- list(param = hdlL, value = 0.4)
    supplied <- list(param = NULL, value = 0.4)
    expect_equal(
        withH2(list(), "bayesR", estimated, "sumstat")$h2Estimate,
        0.4
    )
    # LDpred2 estimates under the settings itself, on its own terms...
    expect_identical(
        withH2(list(), "ldpred2Auto", estimated, "sumstat")$h2EstimateParam,
        hdlL
    )
    expect_identical(
        withH2(list(), "ldpred2Grid", estimated, "sumstat")$h2EstimateParam,
        hdlL
    )
    # ...or takes the value, LDpred2-grid centring its grid on it.
    expect_equal(
        withH2(list(), "ldpred2Auto", supplied, "sumstat")$h2Estimate,
        0.4
    )
    expect_equal(
        withH2(list(), "ldpred2Grid", supplied, "sumstat")$h2Estimate,
        0.4
    )
    # A method that takes none, or sets its own, is left alone.
    expect_identical(withH2(list(), "lasso", supplied, "sumstat"), list())
    own <- list(backend = "hibayes", vg = 0.1)
    expect_identical(withH2(own, "bayesR", supplied, "individual"), own)
    expect_identical(
        withH2(list(h2Estimate = 0.3), "bayesC", supplied, "sumstat"),
        list(h2Estimate = 0.3)
    )
    expect_identical(
        withH2(list(h2Grid = 0.2), "ldpred2Grid", supplied, "sumstat"),
        list(h2Grid = 0.2)
    )
    expect_identical(withH2(list(), "bayesR", NULL, "sumstat"), list())
})

test_that("a collection holding summary statistics refuses REML's settings", {
    msqd <- MultiStudyQtlDataset(
        qtlDatasets = list(study1 = .tp_makeQtlDataset()),
        sumStats = .tp_makeQtlSumStats()
    )
    expect_error(
        pecotmr:::.msAssertH2(.h2LocalSettings("greml"), msqd, "test"),
        "needs individual-level data"
    )
    expect_null(pecotmr:::.msAssertH2(.h2LocalSettings("lava"), msqd, "test"))
    expect_null(pecotmr:::.msAssertH2(NULL, msqd, "test"))
})

# ---------------------------------------------------------------------------
# Penalized RSS across summary-statistics studies
# ---------------------------------------------------------------------------

# Two studies on disjoint halves of eqtlRegionExample's people as summary
# statistics, each on its own in-sample LD reference: B lacks the last
# variant and spells three with their alleles the other way round, its z and
# LD signed to match.
.tp_twoStudySumStats <- function() {
    data(eqtlRegionExample, envir = environment())
    X0 <- eqtlRegionExample$X
    p <- colMeans(X0) / 2
    cols <- which(pmin(p, 1 - p) >= 0.05)[301:330]
    pos <- 1000L + 10L * seq_along(cols)
    ids <- sprintf("chr1:%d:G:A", pos)
    flipped <- sprintf("chr1:%d:A:G", pos)
    withr::local_seed(7L)
    rows <- list(1:250, 251:415)
    Xs <- map(rows, function(r) scale(X0[r, cols]))
    zs <- map(Xs, function(X) {
        y <- scale(drop(X[, c(5, 20)] %*% c(0.4, -0.3)) + rnorm(nrow(X)))
        as.numeric(crossprod(X, y)) / sqrt(nrow(X) - 1)
    })
    flip <- seq_along(ids) %in% 7:9
    keepB <- seq_along(ids) != 30L
    sign <- ifelse(flip, -1, 1)
    entry <- function(k, keep, flip) {
        gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(pos, width = 1L))
        S4Vectors::mcols(gr) <- S4Vectors::DataFrame(
            SNP = ifelse(flip, flipped, ids),
            A1 = ifelse(flip, "G", "A"),
            A2 = ifelse(flip, "A", "G"),
            Z = ifelse(flip, -zs[[k]], zs[[k]]),
            N = length(rows[[k]])
        )
        gr[keep]
    }
    spellB <- ifelse(flip, flipped, ids)
    ldB <- (stats::cor(Xs[[2L]]) * outer(sign, sign))[keepB, keepB]
    QtlSumStats(
        studyName = c("A", "B"),
        context = c("c1", "c1"),
        trait = c("t1", "t1"),
        entry = list(
            entry(1L, rep(TRUE, 30L), rep(FALSE, 30L)),
            entry(2L, keepB, flip)
        ),
        genome = "hg19",
        ldReference = list(
            LdMatrix(
                `dimnames<-`(stats::cor(Xs[[1L]]), list(ids, ids)),
                nSamples = 250L
            ),
            LdMatrix(
                `dimnames<-`(ldB, list(spellB[keepB], spellB[keepB])),
                nSamples = 165L
            )
        ),
        qcOptions = list(step1 = "ok")
    )
}

test_that("a study-axis spec fits lasso across summary-statistics studies", {
    ss <- .tp_twoStudySumStats()
    run <- function(strengths, methods = "lasso") {
        withr::with_seed(
            1L,
            suppressMessages(twasWeightsPipeline(
                ss,
                methods = methods,
                jointSpecification = "study",
                coupling = if (!is.null(strengths)) list(study = strengths),
                verbose = 0
            ))
        )
    }
    tw <- run(c(0.1, 1))
    joint <- !is.na(tw$jointStudies)
    expect_equal(sum(joint), 2L)
    expect_equal(unique(as.character(tw$jointStudies[joint])), "A;B")
    expect_equal(sum(!joint), 2L)
    cellB <- pecotmr:::.twrCellParts(
        tw,
        which(tw$study == "B" & joint),
        "lasso"
    )
    lacked <- "chr1:1300:G:A"
    expect_true(lacked %in% variantIds(cellB))
    expect_equal(unname(weights(cellB)[variantIds(cellB) == lacked]), 0)
    expect_equal(nrow(methodFits(cellB)$selection), 2L)
    # Each coupled row keeps its own study's LD reference.
    expect_false(identical(
        pecotmr:::.rowLdRef(tw, which(tw$study == "A" & joint)),
        pecotmr:::.rowLdRef(tw, which(tw$study == "B" & joint))
    ))
    # Uncoupled, the studies take the group penalty alone, both at one grid
    # point, each variant in both studies' weights or in neither.
    alone <- run(NULL)
    grouped <- which(!is.na(alone$jointStudies))
    expect_length(grouped, 2L)
    chosen <- methodFits(
        pecotmr:::.twrCellParts(alone, grouped[[1L]], "lasso")
    )$selection
    expect_equal(nrow(chosen), 2L)
    expect_equal(chosen$lambda[[1L]], chosen$lambda[[2L]])
    expect_equal(chosen$s[[1L]], chosen$s[[2L]])
    cells <- map(grouped, function(r) {
        pecotmr:::.twrCellParts(alone, r, "lasso")
    })
    # Over the variants both studies carry: study B lacks `lacked`.
    shared <- setdiff(
        intersect(variantIds(cells[[1L]]), variantIds(cells[[2L]])),
        lacked
    )
    expect_identical(
        weights(cells[[1L]])[match(shared, variantIds(cells[[1L]]))] != 0,
        weights(cells[[2L]])[match(shared, variantIds(cells[[2L]]))] != 0
    )
})

test_that("studies on their own LD stack their z-scores over the union", {
    ss <- .tp_twoStudySumStats()
    cols <- list(
        study = as.character(ss$study),
        context = as.character(ss$context),
        trait = as.character(ss$trait)
    )
    refs <- map(1:2, pecotmr:::.rowLdRef, x = ss)
    jz <- pecotmr:::.buildJointSumstatZUnion(
        1:2,
        cols,
        refs,
        list(data = ss, cutoffs = NULL, label = "test")
    )
    expect_equal(dim(jz$Z), c(30L, 2L))
    expect_equal(colnames(jz$Z), c("A", "B"))
    expect_true(is.na(jz$Z["chr1:1300:G:A", "B"]))
    # B's flipped variants are signed into A's allele frame.
    own <- S4Vectors::mcols(ss[[2L]])
    at <- match("chr1:1070:A:G", own$SNP)
    expect_equal(jz$Z["chr1:1070:G:A", "B"], -own$Z[[at]])
    expect_equal(jz$nVec, c(250, 165))
})

test_that("a study-axis spec fits prsCs across summary-statistics studies", {
    ss <- .tp_twoStudySumStats()
    tw <- withr::with_seed(
        1L,
        suppressMessages(twasWeightsPipeline(
            ss,
            methods = list(prsCs = list(nIter = 60L, nBurnin = 30L, seed = 2L)),
            jointSpecification = "study",
            verbose = 0
        ))
    )
    joint <- !is.na(tw$jointStudies)
    expect_equal(sum(joint), 2L)
    expect_equal(sum(!joint), 2L)
    cellA <- pecotmr:::.twrCellParts(
        tw,
        which(tw$study == "A" & joint),
        "prsCs"
    )
    expect_equal(dim(methodFits(cellA)$rhoEst), c(2L, 2L))
    expect_length(weights(cellA), 30L)
})

test_that("a study-axis spec fits dprGibbs across summary-statistics studies", {
    ss <- .tp_twoStudySumStats()
    tw <- withr::with_seed(
        1L,
        suppressMessages(twasWeightsPipeline(
            ss,
            methods = list(
                dprGibbs = list(
                    iter = 60L,
                    burn = 20L,
                    thin = 2L,
                    M = 20L,
                    verbose = FALSE,
                    seed = 2L,
                    rho = 0.6
                )
            ),
            jointSpecification = "study",
            verbose = 0
        ))
    )
    joint <- !is.na(tw$jointStudies)
    expect_equal(sum(joint), 2L)
    expect_equal(sum(!joint), 2L)
    cellA <- pecotmr:::.twrCellParts(
        tw,
        which(tw$study == "A" & joint),
        "dprGibbs"
    )
    expect_equal(methodFits(cellA)$rhoEst, matrix(c(1, 0.6, 0.6, 1), 2L))
    expect_length(weights(cellA), 30L)
})

test_that("the summary-statistics stack weighs the predictor that predicts", {
    set.seed(2)
    p <- 20L
    truth <- replace(numeric(p), c(3L, 9L), c(0.3, -0.2))
    cor <- truth + rnorm(p, sd = 0.02)
    ld <- list(R = diag(p), nSamples = 2000L)
    # A refit that keeps the strong correlations, and one that shrinks every
    # correlation hard: the first predicts the held-out parts far better.
    own <- list(
        sparse = list(
            weights = cor * (abs(cor) > 0.1),
            refit = list(
                fn = function(trainCor, share) trainCor * (abs(trainCor) > 0.1),
                args = list()
            )
        ),
        shrunk = list(
            weights = 0.1 * cor,
            refit = list(
                fn = function(trainCor, share) 0.1 * trainCor,
                args = list()
            )
        )
    )
    external <- matrix(truth, ncol = 1L, dimnames = list(NULL, "B/truth"))
    ens <- pecotmr:::.sumstatEnsemble(own, external, cor, 2000, ld, 0.01)
    expect_named(ens$methodCoef, c("sparse", "shrunk", "B/truth"))
    expect_equal(sum(ens$methodCoef), 1)
    expect_lt(ens$methodCoef[["shrunk"]], 0.5)
    expect_equal(
        ens$weights,
        drop(
            cbind(own$sparse$weights, own$shrunk$weights, truth) %*%
                ens$methodCoef
        )
    )
    expect_null(pecotmr:::.sumstatEnsemble(own, external, cor, 2000, ld, 0.9))
})

test_that("summary statistics stack their methods on held-out splits", {
    ss <- .tp_twoStudySumStats()
    run <- function(ensembleParam, methods = c("lasso", "enet", "ridge")) {
        withr::with_seed(
            1L,
            suppressMessages(twasWeightsPipeline(
                ss[1L],
                methods = methods,
                ensembleParam = ensembleParam,
                verbose = 0
            ))
        )
    }
    tw <- run(EnsembleParam(enabled = TRUE))
    expect_true("ensemble" %in% methodNames(tw))
    ens <- pecotmr:::.twrCellParts(tw, which(tw$study == "A"), "ensemble")
    cv <- cvResult(ens)
    expect_named(cv$methodCoef, c("lasso", "enet", "ridge"))
    expect_equal(sum(cv$methodCoef), 1)
    expect_true(all(cv$methodCoef >= 0))
    expect_named(cv$metrics, c("corr", "rsq"))
    expect_gt(cv$metrics[["rsq"]], 0)
    expect_length(weights(ens), 30L)
    # A method below the threshold stays out; one method alone is no stack.
    expect_false(
        "ensemble" %in%
            methodNames(run(EnsembleParam(enabled = TRUE, r2Threshold = 0.9)))
    )
    expect_error(
        run(EnsembleParam(enabled = TRUE, solver = "glmnet")),
        "stacks individual-level predictions"
    )
    expect_error(
        run(EnsembleParam(enabled = TRUE, acrossStudies = TRUE)),
        "stacks the studies a \"study\" jointSpecification joins"
    )
})

test_that("the ensemble across summary-statistics studies stacks each study", {
    ss <- .tp_twoStudySumStats()
    run <- function(strengths, transferScale = "perSd") {
        withr::with_seed(
            1L,
            suppressMessages(twasWeightsPipeline(
                ss,
                # One LD shrinkage, not the default four: the ensemble refits
                # each coupled grid on every held-out split, and the stacking
                # is what is tested.
                methods = list(lasso = list(s = 0.9), enet = list(s = 0.9)),
                jointSpecification = "study",
                coupling = if (!is.null(strengths)) list(study = strengths),
                ensembleParam = EnsembleParam(
                    enabled = TRUE,
                    acrossStudies = TRUE,
                    transferScale = transferScale
                ),
                verbose = 0
            ))
        )
    }
    tw <- run(NULL)
    across <- which(!is.na(tw$jointStudies))
    expect_equal(as.character(tw$study[across]), c("A", "B"))
    ensB <- pecotmr:::.twrCellParts(tw, across[2L], "ensemble")
    expect_setequal(
        names(cvResult(ensB)$methodCoef),
        c("B/lasso", "B/enet", "A/lasso", "A/enet")
    )
    # B's ensemble is over the variants B carries.
    expect_length(weights(ensB), 29L)
    # With coupling, the fits across studies join each study's stack.
    coupled <- run(c(0.1, 1))
    joint <- which(!is.na(coupled$jointStudies) & coupled$study == "A")
    ensA <- pecotmr:::.twrCellParts(coupled, joint, "ensemble")
    expect_true(all(
        c("lasso", "enet", "A/lasso", "B/lasso") %in%
            names(cvResult(ensA)$methodCoef)
    ))
    # The LD matrices record no allele frequencies to carry weights per allele.
    expect_error(
        run(NULL, "perAllele"),
        "needs each study's allele frequencies"
    )
})

test_that("a summary-statistics ensemble needs two methods it can refit", {
    ss <- .tp_twoStudySumStats()
    tw <- withr::with_seed(
        1L,
        suppressMessages(twasWeightsPipeline(
            ss[1L],
            methods = "lasso",
            ensembleParam = EnsembleParam(enabled = TRUE),
            verbose = 0
        ))
    )
    expect_false("ensemble" %in% methodNames(tw))
    # A refit that fails contributes no weights to its split.
    local_mocked_bindings(.twasTryWeights = function(...) NULL)
    expect_equal(
        pecotmr:::.twasQssRefit(
            c(0.1, 0.2),
            0.75,
            "lassosumRssWeights",
            list(),
            list(z = c(1, 2), n = 100, variantNames = c("a", "b")),
            NULL,
            "x"
        ),
        c(0, 0)
    )
})

test_that("a per-allele ensemble runs when every reference records AF", {
    ss <- .tp_twoStudySumStats()
    local_mocked_bindings(.ldRefLacksAf = function(ref) FALSE)
    expect_null(pecotmr:::.ensembleAssertAlleleFrequencies(
        list(acrossStudies = TRUE, transferScale = "perAllele"),
        ss,
        "QtlSumStats"
    ))
})

test_that("weights read off fits across studies need a fit or a CV", {
    read <- list(
        residualizationParam = ResidualizationParam(),
        crossValidationParam = list(folds = 3L, weightMethods = "lasso")
    )
    expect_null(pecotmr:::.twasAcrossStudyPiece(NULL, NULL, list(), read))
    # A fine-mapping row that recorded no scale takes this run's.
    expect_identical(
        pecotmr:::.twasFmRowStandardized(S4Vectors::DataFrame(x = 1), 1L, read),
        pecotmr:::.qtlScaleResiduals(ResidualizationParam())
    )
    expect_error(
        pecotmr:::.twasFmFitColumn(NULL, "mvsusie", NA_integer_, "A"),
        "records no position in the fit"
    )
    # mvsusie's cross-validation was not asked for, so its rows carry none.
    expect_null(pecotmr:::.twasAcrossStudyCv(NULL, "mvsusie", NULL, read))
    fm <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1L, width = 1L))
    S4Vectors::mcols(fm) <- S4Vectors::DataFrame(
        method = "mvsusie",
        study = "A",
        context = "c",
        trait = "t"
    )
    local_mocked_bindings(
        .fmrRowParts = function(fm, i) NULL,
        susieFit = function(x) NULL,
        cvResult = function(x) NULL,
        .fmrJointIndexAt = function(fm, i) 1L,
        .twasAcrossStudyEntry = function(...) NULL
    )
    expect_null(pecotmr:::.twasAcrossStudyRecord(1L, fm, read))
})

test_that("a MultiStudyQtlDataset's heritability tuples are each study's", {
    skip_if_not_installed("PlinkMatrix")
    data(multiStudyQtlDatasetExample, envir = environment())
    qd <- as.list(multiStudyQtlDatasetExample)[[1L]]
    cfg <- list(contexts = NULL, traitId = NULL, region = NULL)
    tuples <- pecotmr:::.twasMsStudyTuples(qd, cfg)
    expect_gt(nrow(tuples), 0L)
    expect_true(all(tuples$study == studyName(qd)))
    # A method given neither a value nor settings has no heritability.
    expect_null(pecotmr:::.twasH2Given(
        "bayesC",
        list(param = NULL, value = NULL)
    ))
})

test_that("resuming TWAS reuses only matching training data and CV settings", {
    local_mocked_bindings(.handleDosage = .tp_mockExtractor(), .package = "pecotmr")
    local_mocked_bindings(
        enetWeights = function(X, y, alpha, ...) alpha * crossprod(X, y) / nrow(X),
        .package = "pecotmr"
    )
    qd <- .tp_makeQtlDataset(traits = "ENSG_A")
    run <- function(cache = NULL, cap = NULL, adjust = TRUE, full = TRUE, alpha = 0.5) {
        twasWeightsPipeline(
            qd, methods = list(enet = list(alpha = alpha)),
            twasWeights = cache, cisWindow = 1000L,
            residualizationParam = ResidualizationParam(
                residualizePhenotype = adjust
            ),
            crossValidationParam = CrossValidationParam(
                folds = 3, nested = TRUE, maxVariants = cap, fitFullData = full,
                samplePartition = data.frame(
                    Sample = paste0("s", 1:40), Fold = rep(1:3, length.out = 40)
                )
            ),
            seed = 123, verbose = 0
        )
    }
    old <- run()
    for (args in list(
        list(cap = 8L), list(adjust = FALSE), list(full = FALSE), list(alpha = 0.8)
    )) {
        fresh <- exec(run, !!!args)
        resumed <- exec(run, old, !!!args)
        expect_identical(cvResult(resumed), cvResult(fresh))
        expect_identical(weights(resumed), weights(fresh))
    }
    local_mocked_bindings(.cvRunFold = function(...) stop("refit"), .package = "pecotmr")
    expect_identical(cvResult(run(old)), cvResult(old))
})

test_that("ensemble predictions and weights follow sample, variant and trait IDs", {
    set.seed(49)
    ids <- paste0("s", 1:30)
    a <- set_names(rnorm(30), ids)
    b <- set_names(rnorm(30), ids)
    y <- (a + b) / 2
    w <- matrix(1:6, 3, dimnames = list(letters[1:3], c("x", "y")))
    fit <- function(pred, wt = list(a_weights = w, b_weights = w[3:1, 2:1])) {
        ensembleWeights(
            list(prediction = list(a_predicted = a, b_predicted = pred)),
            rev(y), wt
        )
    }
    res <- fit(as.matrix(rev(b)))
    expect_equal(unname(res$methodCoef), c(.5, .5), tolerance = 1e-6)
    expect_equal(res$ensembleTwasWeights, w, tolerance = 1e-6)
    expect_equal(fit(b), res)
    expect_error(fit(b, list(a_weights = w)), "b_weights")
    expect_error(fit(b[-1]), "sample")
    expect_error(fit(set_names(b, rep(ids[1], 30))), "unique")
    expect_error(fit(unname(b[-1])), "Prediction length")
    expect_equal(fit(a * 0, list(a_weights = w))$ensembleTwasWeights, w)
})

test_that("the selected trait follows Y even if all prediction columns move", {
    set.seed(17)
    a <- rnorm(40)
    b <- rnorm(40)
    y <- cbind(first = .2 * a + .8 * b, second = b)
    cv <- list(prediction = list(
        a_predicted = cbind(second = b, first = a),
        b_predicted = cbind(second = a, first = b)
    ))
    expect_equal(ensembleWeights(cv, y)$methodCoef, c(a = .2, b = .8), tolerance = 1e-6)
})
