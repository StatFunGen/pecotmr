context("QtlDataset internal helpers")

# The bundled genotype files the tests that read real panels open.
test_data_dir <- test_path("test_data")

# ===========================================================================
# Fixture builder: a QtlDataset whose GenotypeHandle is a stub. extraction
# functions are stubbed in individual tests via local_mocked_bindings.
# ===========================================================================

# `a1` / `a2` are parameters so a test needing indels asks for them, rather
# than reaching into the built handle's snpInfo to rewrite the alleles.
.qh_makeHandle <- function(
    snp_n = 6L,
    n_samples = 12L,
    a1 = rep("A", snp_n),
    a2 = rep("G", snp_n)
) {
    new(
        "GenotypeHandle",
        path = "/tmp/test",
        format = "plink2",
        snpInfo = data.frame(
            SNP = paste0("rs", seq_len(snp_n)),
            CHR = rep("chr1", snp_n),
            BP = seq(100L, by = 100L, length.out = snp_n),
            A1 = a1,
            A2 = a2,
            stringsAsFactors = FALSE
        ),
        nSamples = n_samples,
        sampleIds = paste0("s", seq_len(n_samples)),
        pgenPtr = NULL
    )
}

.qh_makeSe <- function(
    traits = c("ENSG1", "ENSG2"),
    n_samples = 12,
    starts = NULL,
    chr = "chr1",
    extra_cov = NULL
) {
    if (is.null(starts)) {
        starts <- seq(1000L, by = 1000L, length.out = length(traits))
    }
    rng <- GenomicRanges::GRanges(
        seqnames = rep(chr, length(traits)),
        ranges = IRanges::IRanges(start = starts, width = 500L)
    )
    names(rng) <- traits
    expr <- matrix(
        rnorm(length(traits) * n_samples),
        nrow = length(traits),
        ncol = n_samples,
        dimnames = list(traits, paste0("s", seq_len(n_samples)))
    )
    cd_list <- list(
        sex = rep(c("M", "F"), length.out = n_samples),
        age = seq_len(n_samples)
    )
    if (!is.null(extra_cov)) {
        cd_list <- c(cd_list, extra_cov)
    }
    cd <- S4Vectors::DataFrame(
        cd_list,
        row.names = paste0("s", seq_len(n_samples))
    )
    SummarizedExperiment::SummarizedExperiment(
        assays = list(expression = expr),
        rowRanges = rng,
        colData = cd
    )
}

# The dataset holds data only: a test that filters passes the filter to the
# extraction (.qh_filter()), as a pipeline does.
.qh_makeDataset <- function(
    contexts = c("brain", "liver"),
    n_samples = 12L,
    geno_cov = NULL,
    a1 = rep("A", 6L),
    a2 = rep("G", 6L)
) {
    gh <- .qh_makeHandle(n_samples = n_samples, a1 = a1, a2 = a2)
    pheno <- setNames(
        map(contexts, function(.) .qh_makeSe(n_samples = n_samples)),
        contexts
    )
    if (is.null(geno_cov)) {
        geno_cov <- matrix(numeric(0), nrow = 0, ncol = 0)
    }
    QtlDataset(
        studyName = "study1",
        genotypes = .withGenotypeCovariates(gh, geno_cov),
        phenotypes = pheno
    )
}

# A resolved genotype filter, the form a pipeline threads to each extraction.
.qh_filter <- function(...) {
    pecotmr:::.qtlResolveFilter(GenotypeFilterParam(...))
}

# ===========================================================================
# .qtlResidualizeQr — pure linear algebra
# ===========================================================================

test_that(".qtlResidualizeQr: intercept-only residualization centers Y", {
    set.seed(0)
    Y <- matrix(rnorm(20) + 5, nrow = 10, ncol = 2)
    res <- pecotmr:::.qtlResidualizeQr(Y, C = NULL, scaleResiduals = FALSE)
    # After removing the intercept, columns should have zero mean.
    expect_equal(unname(colMeans(res)), c(0, 0), tolerance = 1e-10)
})

test_that(".qtlResidualizeQr removes the covariate signal", {
    set.seed(1)
    n <- 50
    C <- matrix(
        rnorm(n * 2),
        nrow = n,
        ncol = 2,
        dimnames = list(NULL, c("c1", "c2"))
    )
    # Y = 0.5 * c1 - 0.3 * c2 + noise
    Y <- matrix(
        0.5 * C[, 1] - 0.3 * C[, 2] + rnorm(n, sd = 0.1),
        nrow = n,
        ncol = 1
    )
    res <- pecotmr:::.qtlResidualizeQr(Y, C = C, scaleResiduals = FALSE)
    # Residuals should be near-zero (only contain the noise).
    expect_lt(max(abs(res)), 0.5)
    # And uncorrelated with the covariates.
    expect_lt(abs(cor(res[, 1], C[, 1])), 1e-8)
    expect_lt(abs(cor(res[, 1], C[, 2])), 1e-8)
})

test_that(".qtlResidualizeQr: scaleResiduals gives each column unit variance", {
    set.seed(2)
    Y <- matrix(rnorm(30), nrow = 10, ncol = 3)
    res <- pecotmr:::.qtlResidualizeQr(Y, C = NULL, scaleResiduals = TRUE)
    sds <- apply(res, 2, sd)
    expect_equal(sds, c(1, 1, 1), tolerance = 1e-10)
})

test_that(".qtlResidualizeQr: constant residual columns survive the rescale", {
    # Y is exactly its own mean -> residuals are 0, sd is 0 (and clamped to 1).
    Y <- matrix(5, nrow = 5, ncol = 1)
    res <- pecotmr:::.qtlResidualizeQr(Y, C = NULL, scaleResiduals = TRUE)
    expect_true(all(abs(res) < 1e-10))
})

test_that(".qtlResidualizeQr drops rank-deficient covariates by pivoted QR", {
    set.seed(3)
    n <- 30
    c1 <- rnorm(n)
    C <- matrix(
        cbind(c1, 2 * c1, rnorm(n)),
        nrow = n,
        dimnames = list(NULL, c("a", "b", "c"))
    )
    Y <- matrix(rnorm(n), nrow = n, ncol = 1)
    # Even though `a` and `b` are collinear, the QR should not error.
    expect_no_error(pecotmr:::.qtlResidualizeQr(
        Y,
        C = C,
        scaleResiduals = FALSE
    ))
})

# ===========================================================================
# .qtlResolveVariantRegion
# ===========================================================================

test_that(".qtlResolveVariantRegion: both traitId and region errors", {
    qd <- .qh_makeDataset()
    region <- GenomicRanges::GRanges("chr1", IRanges::IRanges(100, 200))
    expect_error(
        pecotmr:::.qtlResolveVariantRegion(
            qd,
            traitId = "ENSG1",
            region = region
        ),
        "Specify either `traitId` or `region`, not both"
    )
})

test_that(".qtlResolveVariantRegion: neither argument returns NULL", {
    qd <- .qh_makeDataset()
    expect_null(pecotmr:::.qtlResolveVariantRegion(qd))
})

test_that(".qtlResolveVariantRegion: traitId requires cisWindow", {
    qd <- .qh_makeDataset()
    expect_error(
        pecotmr:::.qtlResolveVariantRegion(qd, traitId = "ENSG1"),
        "`cisWindow` is required"
    )
    expect_error(
        pecotmr:::.qtlResolveVariantRegion(
            qd,
            traitId = "ENSG1",
            cisWindow = -1
        ),
        "non-negative"
    )
})

test_that(".qtlResolveVariantRegion: traitId widens by cisWindow each side", {
    qd <- .qh_makeDataset()
    gr <- pecotmr:::.qtlResolveVariantRegion(
        qd,
        traitId = "ENSG1",
        cisWindow = 200L
    )
    # ENSG1 spans 1000-1499. With cisWindow=200, span is 800-1699.
    expect_equal(as.character(GenomicRanges::seqnames(gr)), "chr1")
    expect_equal(GenomicRanges::start(gr), 800L)
    expect_equal(GenomicRanges::end(gr), 1699L)
})

test_that(".qtlResolveVariantRegion: traitId span is clipped at 1", {
    qd <- .qh_makeDataset()
    # ENSG1 starts at 1000; a 5000-bp window would push us below 1.
    gr <- pecotmr:::.qtlResolveVariantRegion(
        qd,
        traitId = "ENSG1",
        cisWindow = 5000L
    )
    expect_equal(GenomicRanges::start(gr), 1L)
})

test_that(".qtlResolveVariantRegion: unknown trait errors", {
    qd <- .qh_makeDataset()
    expect_error(
        pecotmr:::.qtlResolveVariantRegion(
            qd,
            traitId = "GHOST",
            cisWindow = 0L
        ),
        "None of the requested traitId values were found"
    )
})

test_that(".qtlResolveVariantRegion: traits across chromosomes error", {
    # Build a dataset where two contexts hold traits on different chromosomes
    # but share a name (validity allows this — names differ).
    gh <- .qh_makeHandle()
    se1 <- .qh_makeSe(traits = "ENSG_A", chr = "chr1")
    se2 <- .qh_makeSe(traits = "ENSG_B", chr = "chr2")
    qd <- QtlDataset(
        studyName = "s1",
        genotypes = gh,
        phenotypes = list(brain = se1, liver = se2)
    )
    # Combining single-row GRanges from chr1 and chr2 emits a Bioconductor
    # warning about disjoint seqlevels — that's exactly the cross-chromosome
    # case we are exercising, so suppress it.
    expect_error(
        suppressWarnings(pecotmr:::.qtlResolveVariantRegion(
            qd,
            traitId = c("ENSG_A", "ENSG_B"),
            cisWindow = 0L
        )),
        "share a chromosome"
    )
})

test_that(".qtlResolveVariantRegion takes a GRanges region, of any length", {
    qd <- .qh_makeDataset()
    expect_error(
        pecotmr:::.qtlResolveVariantRegion(qd, region = "chr1:100-200"),
        "`region` must be a GRanges"
    )
    expect_error(
        pecotmr:::.qtlResolveVariantRegion(
            qd,
            region = GenomicRanges::GRanges()
        ),
        "at least one range"
    )
    # A multi-range region is now taken literally (joint multi-region
    # extraction).
    multi <- GenomicRanges::GRanges(
        c("chr1", "chr1"),
        IRanges::IRanges(c(1, 100), c(50, 200))
    )
    gr <- pecotmr:::.qtlResolveVariantRegion(qd, region = multi)
    expect_s4_class(gr, "GRanges")
    expect_equal(length(gr), 2L)
})

test_that(".qtlResolveVariantRegion: region path expands by cisWindow", {
    qd <- .qh_makeDataset()
    region <- GenomicRanges::GRanges("chr1", IRanges::IRanges(500, 1000))
    gr <- pecotmr:::.qtlResolveVariantRegion(
        qd,
        region = region,
        cisWindow = 250L
    )
    expect_equal(GenomicRanges::start(gr), 250L)
    expect_equal(GenomicRanges::end(gr), 1250L)
})

# ===========================================================================
# .qtlVariantIndices
# ===========================================================================

test_that(".qtlVariantIndices: NULL region returns all SNP indices", {
    qd <- .qh_makeDataset()
    idx <- pecotmr:::.qtlVariantIndices(qd)
    expect_equal(idx, seq_len(nrow(snpInfo(genotypeHandle(qd)))))
})

test_that(".qtlVariantIndices: filters by chromosome and BP range", {
    qd <- .qh_makeDataset()
    # The handle has SNPs at chr1:100, 200, ..., 600.
    region <- GenomicRanges::GRanges("chr1", IRanges::IRanges(150, 350))
    idx <- pecotmr:::.qtlVariantIndices(qd, region = region)
    expect_equal(idx, c(2L, 3L))
})

test_that(".qtlVariantIndices: a bare-named region is read as UCSC", {
    qd <- .qh_makeDataset()
    r1 <- GenomicRanges::GRanges("chr1", IRanges::IRanges(50, 250))
    r2 <- GenomicRanges::GRanges("1", IRanges::IRanges(50, 250))
    idx <- pecotmr:::.qtlVariantIndices(qd, r1)
    expect_gt(length(idx), 0L)
    expect_equal(
        pecotmr:::.qtlVariantIndices(qd, pecotmr:::.qtlLiteralRegion(r2, NULL)),
        idx
    )
})

test_that(".qtlVariantIndices: returns integer(0) when no overlap", {
    qd <- .qh_makeDataset()
    region <- GenomicRanges::GRanges("chr2", IRanges::IRanges(100, 200))
    expect_equal(pecotmr:::.qtlVariantIndices(qd, region), integer(0))
})

# ===========================================================================
# traitPosition / .qtlTraitPos
# ===========================================================================

test_that("traitPosition gives each trait's span over all its contexts", {
    # .qh_makeSe places ENSG1 @ chr1:1000-1500 and ENSG2 @ chr1:2000-2500 in
    # every context, so each trait's cross-context union span is that single
    # interval.
    qd <- .qh_makeDataset(contexts = c("brain", "liver"))
    gr <- traitPosition(qd)
    expect_s4_class(gr, "GRanges")
    expect_setequal(names(gr), c("ENSG1", "ENSG2"))
    expect_equal(as.character(GenomicRanges::seqnames(gr["ENSG1"])), "chr1")
    expect_equal(GenomicRanges::start(gr["ENSG1"]), 1000L)
    # start 1000 + width 500 - 1
    expect_equal(GenomicRanges::end(gr["ENSG1"]), 1499L)
    expect_equal(GenomicRanges::start(gr["ENSG2"]), 2000L)
    # single-trait selection routes through the traitId branch of the method
    one <- traitPosition(qd, trait = "ENSG2")
    expect_equal(names(one), "ENSG2")
    expect_equal(GenomicRanges::start(one), 2000L)
})

test_that("traitPosition refuses a trait absent from every context", {
    # No placeholder range: an unknown name is an error, as it is for
    # rowRanges(), naming every trait that is missing.
    qd <- .qh_makeDataset(contexts = "brain")
    expect_error(
        traitPosition(qd, trait = c("NOPE", "ALSO")),
        "in no context of this QtlDataset: NOPE, ALSO"
    )
})

# (QtlDataset validity requires a trait's rowRanges to be identical across
# contexts, so the cross-context min/max union in .qtlTraitPos only ever sees
# matching ranges; the two-context fixture above already exercises that loop.)

# ===========================================================================
# .qtlResolveFilter: a run's genotype filter
# ===========================================================================

test_that(".qtlResolveFilter carries every set field; keepSamples narrows", {
    qd <- .qh_makeDataset(contexts = "brain")
    filt <- .qh_filter(
        mafCutoff = 0.05,
        macCutoff = 10,
        xvarCutoff = 0.01,
        imissCutoff = 0.1,
        keepIndel = FALSE,
        keepSamples = c("s1", "s2"),
        keepVariants = c("rs1", "rs2")
    )
    expect_equal(filt$mafCutoff, 0.05)
    expect_equal(filt$macCutoff, 10)
    expect_equal(filt$xvarCutoff, 0.01)
    expect_equal(filt$imissCutoff, 0.1)
    expect_false(filt$keepIndel)
    expect_equal(filt$keepVariants, c("rs1", "rs2"))
    out <- pecotmr:::.qtlRestrictSamples(qd, filt$keepSamples)
    expect_setequal(
        rownames(MultiAssayExperiment::colData(out)),
        c("s1", "s2")
    )
})

test_that("an unset filter filters nothing and leaves the dataset whole", {
    qd <- .qh_makeDataset(contexts = "brain")
    filt <- .qh_filter()
    expect_equal(filt$mafCutoff, 0)
    expect_true(filt$keepIndel)
    expect_identical(
        pecotmr:::.qtlRestrictSamples(qd, filt$keepSamples),
        qd
    )
})

# ===========================================================================
# .qtlResolvePhenoSelection
# ===========================================================================

test_that(".qtlResolvePhenoSelection: NULL gives every colData column", {
    qd <- .qh_makeDataset(contexts = c("brain", "liver"))
    out <- pecotmr:::.qtlResolvePhenoSelection(
        qd,
        contexts = c("brain", "liver"),
        toResidualize = NULL
    )
    expect_equal(names(out), c("brain", "liver"))
    expect_setequal(out$brain, c("sex", "age"))
    expect_setequal(out$liver, c("sex", "age"))
})

test_that(".qtlResolvePhenoSelection: a character vector fits every context", {
    qd <- .qh_makeDataset(contexts = c("brain", "liver"))
    out <- pecotmr:::.qtlResolvePhenoSelection(
        qd,
        contexts = c("brain", "liver"),
        toResidualize = "age"
    )
    expect_equal(out$brain, "age")
    expect_equal(out$liver, "age")
})

test_that(".qtlResolvePhenoSelection errors on an unknown name", {
    qd <- .qh_makeDataset(contexts = "brain")
    expect_error(
        pecotmr:::.qtlResolvePhenoSelection(
            qd,
            contexts = "brain",
            toResidualize = "ghost"
        ),
        "no covariate.*ghost"
    )
})

test_that(".qtlResolvePhenoSelection: named list dispatches per context", {
    qd <- .qh_makeDataset(contexts = c("brain", "liver"))
    out <- pecotmr:::.qtlResolvePhenoSelection(
        qd,
        contexts = c("brain", "liver"),
        toResidualize = list(brain = "age", liver = "sex")
    )
    expect_equal(out$brain, "age")
    expect_equal(out$liver, "sex")
})

test_that(".qtlResolvePhenoSelection: list missing keys errors", {
    qd <- .qh_makeDataset(contexts = c("brain", "liver"))
    expect_error(
        pecotmr:::.qtlResolvePhenoSelection(
            qd,
            contexts = c("brain", "liver"),
            toResidualize = list(brain = "age")
        ),
        "list does not cover all"
    )
})

test_that(".qtlResolvePhenoSelection: a key naming no context errors", {
    qd <- .qh_makeDataset(contexts = "brain")
    expect_error(
        pecotmr:::.qtlResolvePhenoSelection(
            qd,
            contexts = "brain",
            toResidualize = list(brain = "age", ghost = "sex")
        ),
        "list key.*name no context of the dataset: ghost"
    )
})

test_that(".qtlResolvePhenoSelection: one context reads its key alone", {
    qd <- .qh_makeDataset(contexts = c("brain", "liver"))
    out <- pecotmr:::.qtlResolvePhenoSelection(
        qd,
        contexts = "brain",
        toResidualize = list(brain = "age", liver = "sex")
    )
    expect_equal(out, list(brain = "age"))
})

test_that(".qtlResolvePhenoSelection: unnamed list errors", {
    qd <- .qh_makeDataset(contexts = "brain")
    expect_error(
        pecotmr:::.qtlResolvePhenoSelection(
            qd,
            contexts = "brain",
            toResidualize = list("age")
        ),
        "must be named"
    )
})

test_that(".qtlResolvePhenoSelection: unsupported type errors", {
    qd <- .qh_makeDataset(contexts = "brain")
    expect_error(
        pecotmr:::.qtlResolvePhenoSelection(
            qd,
            contexts = "brain",
            toResidualize = 42L
        ),
        "must be NULL, a character vector, or a named list"
    )
})

# ===========================================================================
# .qtlResolveGenoSelection
# ===========================================================================

test_that(".qtlResolveGenoSelection: NULL gives every genotype covariate", {
    gc <- matrix(
        rnorm(12 * 3),
        nrow = 12,
        ncol = 3,
        dimnames = list(paste0("s", 1:12), c("pc1", "pc2", "pc3"))
    )
    qd <- .qh_makeDataset(contexts = "brain", geno_cov = gc)
    expect_setequal(
        pecotmr:::.qtlResolveGenoSelection(qd, toResidualize = NULL),
        c("pc1", "pc2", "pc3")
    )
})

test_that(".qtlResolveGenoSelection: no genotype covariates, character(0)", {
    qd <- .qh_makeDataset(contexts = "brain")
    expect_equal(
        pecotmr:::.qtlResolveGenoSelection(qd, toResidualize = NULL),
        character(0)
    )
})

test_that(".qtlResolveGenoSelection: subset selection works", {
    gc <- matrix(
        0,
        nrow = 12,
        ncol = 3,
        dimnames = list(paste0("s", 1:12), c("pc1", "pc2", "pc3"))
    )
    qd <- .qh_makeDataset(contexts = "brain", geno_cov = gc)
    expect_equal(
        pecotmr:::.qtlResolveGenoSelection(qd, toResidualize = c("pc1", "pc3")),
        c("pc1", "pc3")
    )
})

test_that(".qtlResolveGenoSelection: unknown name errors", {
    gc <- matrix(
        0,
        nrow = 12,
        ncol = 2,
        dimnames = list(paste0("s", 1:12), c("pc1", "pc2"))
    )
    qd <- .qh_makeDataset(contexts = "brain", geno_cov = gc)
    expect_error(
        pecotmr:::.qtlResolveGenoSelection(qd, toResidualize = "pc99"),
        "no covariate.*pc99"
    )
})

# ===========================================================================
# .qtlBuildResidualizationDesign
# ===========================================================================

test_that(".qtlBuildResidualizationDesign: one context's colData matrix", {
    qd <- .qh_makeDataset(contexts = "brain")
    phenoSel <- list(brain = c("age", "sex"))
    D <- pecotmr:::.qtlBuildResidualizationDesign(
        qd,
        contexts = "brain",
        phenoSelection = phenoSel,
        genoSelection = character(0),
        includePheno = TRUE,
        includeGeno = FALSE
    )
    expect_true(is.matrix(D))
    expect_equal(nrow(D), 12L)
    expect_setequal(colnames(D), c("brain.age", "brain.sex"))
})

test_that(".qtlBuildResidualizationDesign joins pheno covariates of contexts", {
    qd <- .qh_makeDataset(contexts = c("brain", "liver"))
    phenoSel <- list(brain = "age", liver = "sex")
    D <- pecotmr:::.qtlBuildResidualizationDesign(
        qd,
        contexts = c("brain", "liver"),
        phenoSelection = phenoSel,
        genoSelection = character(0),
        includePheno = TRUE,
        includeGeno = FALSE
    )
    expect_equal(ncol(D), 2L)
    expect_setequal(colnames(D), c("brain.age", "liver.sex"))
})

test_that("the design with only includeGeno holds the genotype covariates", {
    gc <- matrix(
        rnorm(12 * 2),
        nrow = 12,
        ncol = 2,
        dimnames = list(paste0("s", 1:12), c("pc1", "pc2"))
    )
    qd <- .qh_makeDataset(contexts = "brain", geno_cov = gc)
    D <- pecotmr:::.qtlBuildResidualizationDesign(
        qd,
        contexts = "brain",
        phenoSelection = list(brain = character(0)),
        genoSelection = c("pc1", "pc2"),
        includePheno = FALSE,
        includeGeno = TRUE
    )
    expect_equal(ncol(D), 2L)
    expect_setequal(colnames(D), c("pc1", "pc2"))
})

test_that(".qtlBuildResidualizationDesign joins pheno and geno blocks", {
    gc <- matrix(
        rnorm(12 * 2),
        nrow = 12,
        ncol = 2,
        dimnames = list(paste0("s", 1:12), c("pc1", "pc2"))
    )
    qd <- .qh_makeDataset(contexts = "brain", geno_cov = gc)
    D <- pecotmr:::.qtlBuildResidualizationDesign(
        qd,
        contexts = "brain",
        phenoSelection = list(brain = "age"),
        genoSelection = "pc1",
        includePheno = TRUE,
        includeGeno = TRUE
    )
    expect_equal(ncol(D), 2L)
    expect_setequal(colnames(D), c("brain.age", "pc1"))
})

test_that(".qtlBuildResidualizationDesign: NULL when nothing is included", {
    qd <- .qh_makeDataset(contexts = "brain")
    D <- pecotmr:::.qtlBuildResidualizationDesign(
        qd,
        contexts = "brain",
        phenoSelection = list(brain = character(0)),
        genoSelection = character(0),
        includePheno = FALSE,
        includeGeno = FALSE
    )
    expect_null(D)
})

test_that(".qtlBuildResidualizationDesign intersects the blocks' samples", {
    # Build a dataset where the genotype covariates only cover samples s1..s6.
    gc <- matrix(
        rnorm(6 * 1),
        nrow = 6,
        ncol = 1,
        dimnames = list(paste0("s", 1:6), "pc1")
    )
    qd <- .qh_makeDataset(contexts = "brain", geno_cov = gc)
    D <- pecotmr:::.qtlBuildResidualizationDesign(
        qd,
        contexts = "brain",
        phenoSelection = list(brain = "age"),
        genoSelection = "pc1",
        includePheno = TRUE,
        includeGeno = TRUE
    )
    expect_equal(nrow(D), 6L)
    expect_setequal(rownames(D), paste0("s", 1:6))
})

# ===========================================================================
# .qtlExtractBlock (uses mocked extractBlockGenotypes)
# ===========================================================================

# Build a stub extractBlockGenotypes that returns a synthetic SE for the
# requested snpIdx, drawing dosages from a per-handle-deterministic seed so
# the same indices always give the same numbers.
.qh_mockExtractor <- function(seed = 42, n_samples = 12L, n_snp = 6L) {
    function(handle, snpIdx, sampleIdx = NULL) {
        set.seed(seed)
        # Build a (n_samples x n_snp) dosage matrix for the whole panel; the
        # caller's snpIdx subsets columns.
        panel <- matrix(
            rbinom(n_samples * n_snp, 2, 0.3),
            nrow = n_samples,
            ncol = n_snp
        )
        panel[sampleIdx %||% seq_len(nrow(panel)), snpIdx, drop = FALSE]
    }
}

test_that(".qtlExtractBlock refuses a missing filter rather than skip it", {
    # A pipeline threads its resolved filter to every extraction; NULL means
    # a call site dropped it, which must not pass for "no filter".
    qd <- .qh_makeDataset()
    expect_error(
        pecotmr:::.qtlExtractBlock(qd, filter = NULL),
        "No resolved genotype filter"
    )
})

test_that("a NULL residualization bundle scales, as an unset field does", {
    expect_true(pecotmr:::.qtlScaleResiduals(NULL))
    expect_true(pecotmr:::.qtlScaleResiduals(ResidualizationParam()))
    expect_false(pecotmr:::.qtlScaleResiduals(
        ResidualizationParam(scaleResiduals = FALSE)
    ))
})

test_that(".qtlExtractBlock gives the dosages of kept variants and samples", {
    qd <- .qh_makeDataset()
    local_mocked_bindings(
        .handleDosage = .qh_mockExtractor(),
        .package = "pecotmr"
    )
    blk <- pecotmr:::.qtlExtractBlock(qd)
    expect_equal(nrow(blk$geno), 12L)
    expect_equal(ncol(blk$geno), 6L)
    # Named by range and alleles, whatever the file calls them (rs1 to rs6).
    expect_equal(blk$variantIds, str_c("chr1:", 1:6 * 100L, ":G:A"))
    expect_equal(blk$sampleIds, paste0("s", 1:12))
    expect_equal(length(blk$maf), 6L)
})

test_that(".qtlExtractBlock: empty snpIdx returns a zero-column block", {
    qd <- .qh_makeDataset()
    region <- GenomicRanges::GRanges("chr2", IRanges::IRanges(1, 1000))
    blk <- pecotmr:::.qtlExtractBlock(qd, window = region)
    expect_equal(ncol(blk$geno), 0L)
    expect_equal(blk$variantIds, character(0))
})

test_that(".qtlExtractBlock: keepVariants narrows the variants returned", {
    qd <- .qh_makeDataset()
    local_mocked_bindings(
        .handleDosage = .qh_mockExtractor(),
        .package = "pecotmr"
    )
    blk <- pecotmr:::.qtlExtractBlock(
        qd,
        filter = .qh_filter(keepVariants = c("rs2", "rs4"))
    )
    expect_setequal(blk$variantIds, c("chr1:200:G:A", "chr1:400:G:A"))
})

test_that(".qtlExtractBlock: keepVariants match as a keep-list file does", {
    # rs1 to rs6 sit at chr1:100 to chr1:600 with alleles G/A; rs3 is T/A.
    qd <- .qh_makeDataset(a2 = replace(rep("G", 6L), 3L, "T"))
    local_mocked_bindings(
        .handleDosage = .qh_mockExtractor(),
        .package = "pecotmr"
    )
    keptIds <- function(...) {
        filter <- .qh_filter(keepVariants = c(...))
        pecotmr:::.qtlExtractBlock(qd, filter = filter)$variantIds
    }
    # An rsID-labelled panel is found by position and alleles, in either order.
    expect_equal(keptIds("chr1:100:G:A"), "chr1:100:G:A")
    expect_equal(keptIds("chr1:100:A:G"), "chr1:100:G:A")
    # A palindrome spelled the other way is the same variant.
    expect_equal(keptIds("chr1:300:A:T"), "chr1:300:T:A")
    # A variant listed in both allele orders is no conflict.
    expect_equal(keptIds("chr1:100:G:A", "chr1:100:A:G"), "chr1:100:G:A")
    # Ids and rsIDs together, each matched by what it carries.
    expect_equal(
        keptIds("rs2", "chr1:400:G:A"),
        c("chr1:200:G:A", "chr1:400:G:A")
    )
    expect_length(keptIds("chr1:100:G:C"), 0L)
})

test_that(".qtlExtractBlock filters a held read as it would its own", {
    qd <- .qh_makeDataset()
    local_mocked_bindings(
        .handleDosage = .qh_mockExtractor(),
        .package = "pecotmr"
    )
    filter <- .qh_filter(mafCutoff = 0.01, keepVariants = str_c("rs", 1:5))
    window <- GenomicRanges::GRanges("chr1:100-400")
    held <- pecotmr:::.qtlReadBlock(qd, window, NULL, filter)
    for (samples in list(NULL, str_c("s", 1:6))) {
        expect_identical(
            pecotmr:::.qtlExtractBlock(qd, window, samples, filter, held),
            pecotmr:::.qtlExtractBlock(qd, window, samples, filter)
        )
    }
    # A window inside the one read, and none of it at all.
    for (inside in c("chr1:200-300", "chr1:1-10", "chr1:600-700")) {
        narrower <- GenomicRanges::GRanges(inside)
        expect_identical(
            pecotmr:::.qtlExtractBlock(qd, narrower, NULL, filter, held),
            pecotmr:::.qtlExtractBlock(qd, narrower, NULL, filter)
        )
    }
})

test_that(".qtlExtractBlock refuses a held read missing samples it wants", {
    qd <- .qh_makeDataset()
    local_mocked_bindings(
        .handleDosage = .qh_mockExtractor(),
        .package = "pecotmr"
    )
    filter <- .qh_filter()
    held <- pecotmr:::.qtlReadBlock(qd, NULL, str_c("s", 1:3), filter)
    expect_error(
        pecotmr:::.qtlExtractBlock(qd, NULL, str_c("s", 1:6), filter, held),
        "does not cover"
    )
    # A sample the panel does not hold is simply not there to be read.
    expect_equal(
        pecotmr:::.qtlExtractBlock(
            qd,
            NULL,
            c("s1", "nobody"),
            filter,
            held
        )$sampleIds,
        "s1"
    )
})

test_that(".qtlReadBlock reads what is asked for, or nothing", {
    qd <- .qh_makeDataset()
    seen <- list()
    mock <- .qh_mockExtractor()
    local_mocked_bindings(
        .handleDosage = function(handle, snpIdx, sampleIdx = NULL) {
            seen <<- c(seen, list(list(snpIdx, sampleIdx)))
            mock(handle, snpIdx, sampleIdx)
        },
        .package = "pecotmr"
    )
    filter <- .qh_filter(keepVariants = c("rs2", "rs4"))
    held <- pecotmr:::.qtlReadBlock(qd, NULL, c("s5", "s2"), filter)
    expect_equal(rownames(held$dosage), c("s2", "s5"))
    expect_equal(colnames(held$dosage), c("chr1:200:G:A", "chr1:400:G:A"))
    expect_equal(seen[[1L]], list(c(2L, 4L), c(2L, 5L)))
    # Every sample: no restriction goes to the reader.
    pecotmr:::.qtlReadBlock(qd, NULL, NULL, filter)
    expect_null(seen[[2L]][[2L]])
    # A dataset narrowed to some samples reads only those.
    narrowed <- pecotmr:::.qtlRestrictSamples(qd, str_c("s", 1:6))
    pecotmr:::.qtlReadBlock(narrowed, NULL, NULL, filter)
    expect_equal(seen[[3L]][[2L]], 1:6)
    # No variant survives, or the window holds none: nothing is read.
    empty <- list(snpIdx = integer(0), dosage = NULL)
    expect_identical(
        pecotmr:::.qtlReadBlock(qd, NULL, NULL, .qh_filter(keepVariants = "x")),
        empty
    )
    expect_identical(
        pecotmr:::.qtlReadBlock(
            qd,
            GenomicRanges::GRanges("chr9:1-2"),
            NULL,
            filter
        ),
        empty
    )
    expect_length(seen, 3L)
})

test_that(".qtlWindowGroups puts a window with any window it holds", {
    gr <- GenomicRanges::GRanges
    windows <- list(
        gr("chr1:10-20"), # inside the next
        gr("chr1:1-100"),
        gr("chr2:1-100"),
        gr("chr1:10-20"), # the first again
        gr("chr1:50-150"), # overlaps the second, but is not inside it
        NULL # no window: may read nothing, so it holds nothing
    )
    expect_equal(
        pecotmr:::.qtlWindowGroups(windows),
        list(c(1L, 2L, 4L), 3L, 5L, 6L)
    )
    # The widest of a group is what is read, wherever it falls among its items.
    expect_identical(
        pecotmr:::.qtlWidestWindow(windows[c(1L, 2L, 4L)]),
        windows[[2L]]
    )
    expect_null(pecotmr:::.qtlWidestWindow(windows[6L]))
    # A window of several ranges is held only if each of them is.
    wide <- gr("chr1:1-100")
    within <- gr(c("chr1:1-10", "chr1:50-60"))
    across <- gr(c("chr1:1-10", "chr2:1-10"))
    expect_equal(
        pecotmr:::.qtlWindowGroups(list(within, wide)),
        list(c(1L, 2L))
    )
    expect_equal(
        pecotmr:::.qtlWindowGroups(list(across, wide)),
        list(1L, 2L)
    )
    # Two ranges of one window held by different ranges of another.
    twoParts <- gr(c("chr1:1-100", "chr2:1-100"))
    expect_equal(
        pecotmr:::.qtlWindowGroups(list(across, twoParts)),
        list(c(1L, 2L))
    )
    # Nothing to compare, and one window alone.
    expect_equal(pecotmr:::.qtlWindowGroups(list()), list())
    expect_equal(pecotmr:::.qtlWindowGroups(list(NULL, wide)), list(1L, 2L))
})

# Plans over mocked reads and blocks: what was read and built, in order.
.qh_workMocks <- function(env = parent.frame()) {
    log <- new.env(parent = emptyenv())
    log$reads <- list()
    log$builds <- list()
    testthat::local_mocked_bindings(
        .qtlReadBlock = function(x, window, samples, filter) {
            log$reads <- c(log$reads, list(list(as.character(window), samples)))
            "read"
        },
        .fmResidGeno = function(x, ..., contexts, region, samples, read) {
            force(read)
            log$builds <- c(
                log$builds,
                list(list(contexts, as.character(region), samples))
            )
            matrix(
                1,
                nrow = 2L,
                ncol = 2L,
                dimnames = list(c("s1", "s2"), c("v1", "v2"))
            )
        },
        .package = "pecotmr",
        .env = env
    )
    log
}

test_that("windows and traits on several chromosomes combine in silence", {
    gr <- GenomicRanges::GRanges
    expect_no_warning(
        groups <- pecotmr:::.qtlWindowGroups(list(
            gr("chr1:1-9"),
            gr("chr2:1-9")
        ))
    )
    expect_equal(groups, list(1L, 2L))
    # Each context holds a chromosome the other does not.
    onChromosomes <- function(traits, chroms) {
        se <- .qh_makeSe(traits = traits)
        SummarizedExperiment::rowRanges(se) <- `names<-`(
            gr(chroms, IRanges::IRanges(1000L, width = 500L)),
            traits
        )
        se
    }
    qd <- QtlDataset(
        studyName = "study1",
        genotypes = .qh_makeHandle(n_samples = 12L),
        phenotypes = list(
            brain = onChromosomes(c("a", "b"), c("chr1", "chr2")),
            liver = onChromosomes(c("a", "c"), c("chr1", "chr3"))
        )
    )
    expect_no_warning(span <- pecotmr:::.qtlTraitRegion(qd, "a", 100L))
    expect_equal(as.character(span), "chr1:900-1599")
})

test_that(".qtlRunWork runs every plan's fits on one read and one block", {
    log <- .qh_workMocks()
    wide <- GenomicRanges::GRanges("chr1:1-100")
    other <- GenomicRanges::GRanges("chr2:1-100")
    spec <- pecotmr:::.qtlFitSpec
    fit <- function(item, tag, block) str_c(tag, item, ncol(block$X))
    labelled <- function(fits, label) list(label, fits)
    univariate <- pecotmr:::.qtlWork(
        list("a", "b", "c"),
        list(
            spec(wide, "brain", "s1"),
            spec(other, "brain", "s3"),
            spec(wide, "liver", "s1")
        ),
        fit,
        list(tag = "u"),
        labelled,
        list(label = "univariate")
    )
    pcs <- pecotmr:::.qtlWork(
        list("d"),
        list(spec(wide, "brain", "s1")),
        fit,
        list(tag = "p")
    )
    out <- pecotmr:::.qtlRunWork(
        pecotmr:::.qtlWorkOf(
            list(
                univariate,
                pecotmr:::.qtlWorkValue("none"),
                pecotmr:::.qtlWorkOf(list(pcs), rev)
            )
        ),
        NULL,
        NULL
    )
    # Each plan's fits came back to it, in its order, and through its `finish`.
    expect_equal(out[[1L]], list("univariate", list("ua2", "ub2", "uc2")))
    expect_equal(out[[2L]], "none")
    expect_equal(out[[3L]], list(list("pd2")))
    # One read per window; brain's block on chr1 served both plans; liver's has
    # other covariates, so it is its own.
    expect_length(log$reads, 2L)
    expect_equal(
        log$builds,
        list(
            list("brain", "chr1:1-100", "s1"),
            list("liver", "chr1:1-100", "s1"),
            list("brain", "chr2:1-100", "s3")
        )
    )
    # Nothing planned, nothing read.
    log$reads <- list()
    expect_null(pecotmr:::.qtlRunWork(
        pecotmr:::.qtlWorkValue(NULL),
        NULL,
        NULL
    ))
    expect_length(log$reads, 0L)
})

test_that(".qtlUnionSamples joins what fits ask for; no limit wins", {
    expect_equal(
        pecotmr:::.qtlUnionSamples(list(c("a", "b"), c("b", "c"))),
        c("a", "b", "c")
    )
    expect_null(pecotmr:::.qtlUnionSamples(list("a", NULL)))
})

test_that(".qtlRunWork reads nothing for an item with no genotypes to fit on", {
    log <- .qh_workMocks()
    seen <- list()
    fit <- function(item, block) {
        seen[[item]] <<- is.null(block)
        item
    }
    out <- pecotmr:::.qtlRunWork(
        pecotmr:::.qtlWork(list("g", "h"), list(NULL, NULL), fit),
        NULL,
        NULL
    )
    expect_equal(out, list("g", "h"))
    expect_true(seen$g)
    expect_length(log$reads, 0L)
    expect_length(log$builds, 0L)
})

test_that(".qtlRunWork builds a block once over the widest window it serves", {
    log <- .qh_workMocks()
    wide <- GenomicRanges::GRanges("chr1:1-100")
    narrow <- GenomicRanges::GRanges("chr1:10-20")
    views <- list()
    local_mocked_bindings(
        .qtlBlockFor = function(block, spec, dataset) {
            views[[length(views) + 1L]] <<- as.character(spec$window)
            block
        },
        .package = "pecotmr"
    )
    work <- pecotmr:::.qtlWork(
        list("a", "b"),
        list(
            pecotmr:::.qtlFitSpec(narrow, "brain", "s1"),
            pecotmr:::.qtlFitSpec(wide, "brain", "s1")
        ),
        function(item, block) item
    )
    pecotmr:::.qtlRunWork(work, NULL, list(imissCutoff = 0))
    expect_length(log$reads, 1L)
    expect_equal(log$builds, list(list("brain", "chr1:1-100", "s1")))
    expect_equal(views, list("chr1:10-20", "chr1:1-100"))
    # A missingness filter looks across a block's variants, so a wider block
    # could keep other samples: each window then gets its own, from one read.
    log$reads <- list()
    log$builds <- list()
    pecotmr:::.qtlRunWork(work, NULL, list(imissCutoff = 0.1))
    expect_length(log$reads, 1L)
    expect_equal(
        log$builds,
        list(
            list("brain", "chr1:10-20", "s1"),
            list("brain", "chr1:1-100", "s1")
        )
    )
})

test_that(".qtlFitBlock keeps allele frequencies if the run reports them", {
    local_mocked_bindings(
        .fmResidGeno = function(...) matrix(1, 2L, 2L),
        .fmAfForX = function(...) c(0.1, 0.2),
        .package = "pecotmr"
    )
    spec <- pecotmr:::.qtlFitSpec(NULL, "brain", "s1")
    run <- list(dataset = NULL, filter = NULL, residualizationParam = NULL)
    expect_equal(
        pecotmr:::.qtlFitBlock(spec, c(run, withAf = TRUE), NULL)$af,
        c(0.1, 0.2)
    )
    expect_null(pecotmr:::.qtlFitBlock(spec, c(run, withAf = FALSE), NULL)$af)
    expect_null(pecotmr:::.qtlFitBlock(NULL, run, NULL))
})

test_that(".qtlBlockFor cuts a block to the fit's own window", {
    skip_if_not_installed("pgenlibr")
    data <- .fitSamplesDataset()
    wide <- .fitSamplesWindow()
    narrow <- GenomicRanges::GRanges("chr21:17513228-17520000")
    filter <- pecotmr:::.qtlResolveFilter(GenotypeFilterParam(mafCutoff = 0.05))
    run <- list(
        dataset = data,
        filter = filter,
        residualizationParam = ResidualizationParam(),
        withAf = TRUE
    )
    samples <- colnames(data[["brain"]])
    spec <- pecotmr:::.qtlFitSpec
    whole <- pecotmr:::.qtlFitBlock(spec(wide, "brain", samples), run, NULL)
    own <- pecotmr:::.qtlFitBlock(spec(narrow, "brain", samples), run, NULL)
    cut <- pecotmr:::.qtlBlockFor(whole, spec(narrow, "brain", samples), data)
    # Exactly what a block built for the narrow window holds.
    expect_lt(ncol(cut$X), ncol(whole$X))
    expect_identical(cut$X, own$X)
    expect_identical(cut$af, own$af)
    # Its own window: the same block, not a copy; no block stays none.
    expect_identical(
        pecotmr:::.qtlBlockFor(whole, spec(wide, "brain", samples), data),
        whole
    )
    expect_null(pecotmr:::.qtlBlockFor(
        NULL,
        spec(narrow, "brain", samples),
        data
    ))
})

test_that(".qtlRunWork lets go of the raw read and each block when done", {
    # Finalizers on what a read and a block hold show what garbage collection
    # can reach while a fit runs.
    gone <- new.env(parent = emptyenv())
    gone$read <- FALSE
    gone$brain <- FALSE
    watched <- function(flag, value) {
        holder <- new.env(parent = emptyenv())
        reg.finalizer(holder, function(e) gone[[flag]] <- TRUE)
        attr(value, "watch") <- holder
        value
    }
    local_mocked_bindings(
        .qtlReadBlock = function(x, window, samples, filter) {
            list(snpIdx = 1L, dosage = watched("read", matrix(1)))
        },
        .fmResidGeno = function(x, ..., contexts, read) {
            force(read)
            X <- matrix(1, 2L, 1L, dimnames = list(c("s1", "s2"), "v1"))
            if (identical(contexts, "brain")) watched("brain", X) else X
        },
        .package = "pecotmr"
    )
    seen <- list()
    fit <- function(item, block) {
        invisible(gc(FALSE))
        seen[[item]] <<- list(read = gone$read, brain = gone$brain)
        item
    }
    window <- GenomicRanges::GRanges("chr1:1-100")
    pecotmr:::.qtlRunWork(
        pecotmr:::.qtlWork(
            list("first", "second", "last"),
            list(
                pecotmr:::.qtlFitSpec(window, "brain", "s1"),
                pecotmr:::.qtlFitSpec(window, "brain", "s1"),
                pecotmr:::.qtlFitSpec(window, "liver", "s1")
            ),
            fit
        ),
        NULL,
        NULL
    )
    # A later block still needs the read while the earlier block's fits run, and
    # that block is in use.
    expect_false(seen$first$read)
    expect_false(seen$second$brain)
    # By the last block's fits both the read and the earlier block have gone.
    expect_true(seen$last$read)
    expect_true(seen$last$brain)
})

test_that(".qtlRowsOf copies only when the rows change", {
    X <- matrix(1:4, 2L, dimnames = list(c("a", "b"), c("x", "y")))
    expect_identical(pecotmr:::.qtlRowsOf(X, c("a", "b")), X)
    expect_identical(pecotmr:::.qtlRowsOf(X, "b"), X["b", , drop = FALSE])
})

test_that(".qtlExtractBlock: keepIndel = FALSE keeps SNPs only", {
    # One character each, but not a SNP: rs2 *, rs3 an I/D code, rs5 N.
    qd <- .qh_makeDataset(
        a1 = c("A", "*", "I", "A", "N", "A"),
        a2 = c("G", "G", "D", "G", "G", "G")
    )
    local_mocked_bindings(
        .handleDosage = .qh_mockExtractor(),
        .package = "pecotmr"
    )
    blk <- pecotmr:::.qtlExtractBlock(
        qd,
        filter = .qh_filter(keepIndel = FALSE)
    )
    expect_equal(parseVariantId(blk$variantIds)$pos, c(100L, 400L, 600L))
})

test_that(".qtlExtractBlock: keepIndel = TRUE (default) keeps indel variants", {
    qd <- .qh_makeDataset(a1 = replace(rep("A", 6L), 2L, "AT"))
    local_mocked_bindings(
        .handleDosage = .qh_mockExtractor(),
        .package = "pecotmr"
    )
    blk <- pecotmr:::.qtlExtractBlock(qd)
    expect_equal(length(blk$variantIds), 6L)
})

test_that("keepIndel resolves to TRUE and must be a flag", {
    expect_true(.qh_filter()$keepIndel)
    expect_error(GenotypeFilterParam(keepIndel = c(TRUE, FALSE)), "keepIndel")
    expect_error(GenotypeFilterParam(keepIndel = NA), "keepIndel")
})

test_that(".qtlExtractBlock: mafCutoff drops low-MAF variants", {
    # The mocked extractor returns binomial(0.3) dosages: realized MAFs hover
    # around 0.3-0.5 (small sample noise). Cutoff above the realized maximum
    # drops everything.
    qd <- .qh_makeDataset()
    local_mocked_bindings(
        .handleDosage = .qh_mockExtractor(),
        .package = "pecotmr"
    )
    blk <- pecotmr:::.qtlExtractBlock(qd, filter = .qh_filter(mafCutoff = 0.51))
    expect_equal(ncol(blk$geno), 0L)
})

test_that(".qtlExtractBlock: mafCutoff retains variants above the threshold", {
    # realized MAFs include 0.458 and 0.5
    qd <- .qh_makeDataset()
    local_mocked_bindings(
        .handleDosage = .qh_mockExtractor(),
        .package = "pecotmr"
    )
    blk <- pecotmr:::.qtlExtractBlock(qd, filter = .qh_filter(mafCutoff = 0.4))
    expect_true(ncol(blk$geno) >= 1L)
    expect_true(all(blk$maf >= 0.4))
})

test_that("joint-fit variants pass the cutoffs in every condition's samples", {
    # v1 is common overall but monomorphic in condition a's samples; v2 has
    # one minor allele in condition b's; v3 is common in both.
    dosage <- cbind(
        v1 = c(0, 0, 0, 0, 2, 2, 2, 2),
        v2 = c(1, 1, 0, 1, 0, 0, 1, 0),
        v3 = c(0, 1, 2, 1, 1, 0, 1, 2)
    )
    rownames(dosage) <- sprintf("s%d", 1:8)
    a <- sprintf("s%d", 1:4)
    b <- sprintf("s%d", 5:8)
    filter <- .qh_filter(mafCutoff = 0.1)
    pooled <- pecotmr:::.qtlVariantFilters(dosage, filter)
    expect_equal(colnames(pooled$dosage), c("v1", "v2", "v3"))
    out <- pecotmr:::.qtlVariantFilters(dosage, filter, list(a, b))
    expect_equal(colnames(out$dosage), c("v2", "v3"))
    # The frequencies reported are the block's.
    expect_equal(out$maf, pooled$maf[2:3])
    # A count floor is read against each condition's own sample count: one
    # minor allele among b's 4 samples falls short of a count of 2.
    counted <- pecotmr:::.qtlVariantFilters(
        dosage,
        .qh_filter(macCutoff = 2),
        list(a, b)
    )
    expect_equal(colnames(counted$dosage), "v3")
    # A condition the block holds none of has nothing fitted and asks nothing.
    expect_equal(
        colnames(
            pecotmr:::.qtlVariantFilters(dosage, filter, list("s99"))$dosage
        ),
        c("v1", "v2", "v3")
    )
})

# Deterministic dosage panel so the directional (un-folded) effect-allele
# frequency is exactly known: rs1 = 0.70, rs2 = 0.20, rs3 = 0.50, rest 0.
.qh_directionalExtractor <- function() {
    function(handle, snpIdx, sampleIdx = NULL) {
        panel <- matrix(
            0,
            nrow = length(sampleIds(handle)),
            ncol = nrow(snpInfo(handle)),
            # The fixture labels variant k "rsk"; a panel's seed keeps no
            # labels, so its columns are named by position.
            dimnames = list(
                sampleIds(handle),
                str_c("rs", seq_len(nrow(snpInfo(handle))))
            )
        )
        panel[, "rs1"] <- c(2, 2, 2, 2, 1, 1, 1, 1, 1, 1) # sum 14 -> p = 0.70
        panel[, "rs2"] <- c(1, 1, 1, 1, 0, 0, 0, 0, 0, 0) # sum  4 -> p = 0.20
        panel[, "rs3"] <- 1 # sum 10 -> p = 0.50
        panel[sampleIdx %||% seq_len(nrow(panel)), snpIdx, drop = FALSE]
    }
}

test_that(".qtlExtractBlock gives directional af; maf is its folded form", {
    qd <- .qh_makeDataset()
    local_mocked_bindings(
        .handleDosage = .qh_mockExtractor(),
        .package = "pecotmr"
    )
    blk <- pecotmr:::.qtlExtractBlock(qd)
    expect_equal(length(blk$af), length(blk$variantIds))
    # `maf` is exactly the minor-allele fold of the directional `af`.
    expect_equal(unname(blk$maf), pmin(unname(blk$af), 1 - unname(blk$af)))
})

test_that("af gives the directional effect-allele frequency, not MAF", {
    qd <- .qh_makeDataset(n_samples = 10L)
    local_mocked_bindings(
        .handleDosage = .qh_directionalExtractor(),
        .package = "pecotmr"
    )
    af <- af(qd)
    expect_named(af)
    # Directional: 0.70 / 0.20 retained verbatim, NOT folded to 0.30 / 0.20.
    expect_equal(unname(af[["rs1"]]), 0.70)
    expect_equal(unname(af[["rs2"]]), 0.20)
    expect_equal(unname(af[["rs3"]]), 0.50)
})

test_that("maf stays folded while af is directional; one folds to the other", {
    qd <- .qh_makeDataset(n_samples = 10L)
    local_mocked_bindings(
        .handleDosage = .qh_directionalExtractor(),
        .package = "pecotmr"
    )
    af <- af(qd)
    maf <- maf(qd)
    # maf folds rs1's 0.70 down to 0.30; af does not.
    expect_equal(unname(maf[["rs1"]]), 0.30)
    expect_equal(unname(maf[names(af)]), pmin(unname(af), 1 - unname(af)))
})


context("QtlDataset residualization methods")

# ===========================================================================
# Fixture: mirrors the .qh_* builders above so extractBlockGenotypes can be
# mocked the same way.
# ===========================================================================

.qr_makeHandle <- function(snp_n = 6L, n_samples = 12L) {
    new(
        "GenotypeHandle",
        path = "/tmp/test",
        format = "plink2",
        snpInfo = data.frame(
            SNP = paste0("rs", seq_len(snp_n)),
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

.qr_makeSe <- function(
    traits = c("ENSG1", "ENSG2"),
    n_samples = 12,
    starts = NULL,
    chr = "chr1"
) {
    if (is.null(starts)) {
        starts <- seq(1000L, by = 1000L, length.out = length(traits))
    }
    rng <- GenomicRanges::GRanges(
        seqnames = rep(chr, length(traits)),
        ranges = IRanges::IRanges(start = starts, width = 500L)
    )
    names(rng) <- traits
    expr <- matrix(
        rnorm(length(traits) * n_samples),
        nrow = length(traits),
        ncol = n_samples,
        dimnames = list(traits, paste0("s", seq_len(n_samples)))
    )
    # Use numeric covariates only — .qtlBuildResidualizationDesign coerces the
    # full colData via as.matrix(as.data.frame(...)), so character columns
    # would coerce to NA and break lm.fit downstream.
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

.qr_makeDataset <- function(
    contexts = c("brain", "liver"),
    n_samples = 12L,
    geno_cov = NULL
) {
    gh <- .qr_makeHandle(n_samples = n_samples)
    pheno <- setNames(
        map(contexts, function(.) .qr_makeSe(n_samples = n_samples)),
        contexts
    )
    if (is.null(geno_cov)) {
        geno_cov <- matrix(numeric(0), nrow = 0, ncol = 0)
    }
    QtlDataset(
        studyName = "study1",
        genotypes = .withGenotypeCovariates(gh, geno_cov),
        phenotypes = pheno
    )
}

.qr_mockExtractor <- function(seed = 42, n_samples = 12L, n_snp = 6L) {
    function(handle, snpIdx, sampleIdx = NULL) {
        set.seed(seed)
        panel <- matrix(
            rbinom(n_samples * n_snp, 2, 0.3),
            nrow = n_samples,
            ncol = n_snp
        )
        panel[sampleIdx %||% seq_len(nrow(panel)), snpIdx, drop = FALSE]
    }
}

# ===========================================================================
# Residualization flags (NULL = unset)
#
# ResidualizationParam() defaults each flag to NULL, so "not given" is
# representable apart from FALSE and the accessors just read the field.
# ===========================================================================

test_that("an unset residualization flag means the side is residualized", {
    cfg <- ResidualizationParam()
    expect_null(cfg$residualizePhenotype)
    expect_null(cfg$residualizeGenotype)
    expect_length(cfg, 0L)
})

test_that("FALSE is distinguishable from unset", {
    cfg <- ResidualizationParam(residualizePhenotype = FALSE)
    expect_false(cfg$residualizePhenotype)
    # the other side stays unset rather than being pinned to TRUE
    expect_null(cfg$residualizeGenotype)
    expect_equal(names(cfg), "residualizePhenotype")
})

# ===========================================================================
# .qtlHandleCovariateNa (covariate missing-value strategy)
# ===========================================================================

test_that(".qtlHandleCovariateNa passes NULL and NA-free inputs through", {
    expect_null(pecotmr:::.qtlHandleCovariateNa(NULL))
    C <- matrix(c(1, 2, 3, 4), nrow = 2)
    expect_identical(pecotmr:::.qtlHandleCovariateNa(C), C)
    expect_identical(pecotmr:::.qtlHandleCovariateNa(C, "drop"), C)
})

test_that(".qtlHandleCovariateNa: impute (default) fills NA with column mean", {
    C <- matrix(
        c(
            1,
            NA,
            3, # col1 observed mean = (1 + 3)/2 = 2
            10,
            20,
            NA
        ), # col2 observed mean = (10 + 20)/2 = 15
        nrow = 3,
        ncol = 2,
        dimnames = list(c("s1", "s2", "s3"), c("a", "b"))
    )
    out <- pecotmr:::.qtlHandleCovariateNa(C)
    expect_false(anyNA(out))
    expect_equal(dim(out), dim(C))
    expect_equal(out["s2", "a"], 2)
    expect_equal(out["s3", "b"], 15)
    # observed cells are untouched
    expect_equal(out["s1", "a"], 1)
})

test_that(".qtlHandleCovariateNa: impute fills an all-missing column with 0", {
    C <- matrix(
        c(NA_real_, NA_real_, 5, 7),
        nrow = 2,
        ncol = 2,
        dimnames = list(c("s1", "s2"), c("a", "b"))
    )
    out <- pecotmr:::.qtlHandleCovariateNa(C, "impute")
    expect_false(anyNA(out))
    expect_equal(out[, "a"], c(s1 = 0, s2 = 0))
})

test_that(".qtlHandleCovariateNa: drop removes samples missing a covariate", {
    C <- matrix(
        c(1, NA, 3, 4, 5, 6),
        nrow = 3,
        ncol = 2,
        dimnames = list(c("s1", "s2", "s3"), c("a", "b"))
    )
    out <- pecotmr:::.qtlHandleCovariateNa(C, "drop")
    expect_equal(rownames(out), c("s1", "s3"))
    expect_false(anyNA(out))
})

# ===========================================================================
# residualizedGenotypes (QtlDataset)
# ===========================================================================

test_that("residualizedGenotypes: requires contexts", {
    qd <- .qr_makeDataset()
    expect_error(residualizedGenotypes(qd), "`context` is required")
    expect_error(
        residualizedGenotypes(qd, context = NULL),
        "`context` is required"
    )
    expect_error(
        residualizedGenotypes(qd, context = character(0)),
        "`context` is required"
    )
})

test_that("residualizedGenotypes: unknown context errors", {
    qd <- .qr_makeDataset()
    expect_error(
        residualizedGenotypes(qd, context = "ghost"),
        "Unknown context"
    )
})

test_that("residualizedGenotypes: empty genotype block short-circuits to G", {
    qd <- .qr_makeDataset()
    local_mocked_bindings(
        .handleDosage = .qr_mockExtractor(),
        .package = "pecotmr"
    )
    # region with no SNPs in the panel.
    region <- GenomicRanges::GRanges("chr2", IRanges::IRanges(1, 1000))
    G <- pecotmr:::.qtlResidualizedGenotypes(
        qd,
        contexts = "brain",
        window = region
    )
    expect_equal(ncol(G), 0L)
})

test_that("residualizedGenotypes keeps the panel's own labels", {
    skip_if_not_installed("pgenlibr")
    X <- residualizedGenotypes(
        .fitSamplesDataset(.rsIdPanel()),
        context = "brain"
    )
    expect_true(all(startsWith(colnames(X), "rs")))
    expect_equal(
        unname(X),
        unname(residualizedGenotypes(.fitSamplesDataset(), context = "brain"))
    )
})

test_that("residualizedGenotypes: produces residualized matrix shape", {
    qd <- .qr_makeDataset(contexts = "brain")
    local_mocked_bindings(
        .handleDosage = .qr_mockExtractor(),
        .package = "pecotmr"
    )
    G <- residualizedGenotypes(qd, context = "brain")
    expect_equal(nrow(G), 12L)
    expect_equal(ncol(G), 6L)
    # When scaleResiduals = TRUE (the default), kept columns should have unit sd
    # (constant columns are clamped to zero in .qtlResidualizeQr).
    sds <- apply(G, 2L, sd)
    nonZero <- sds > 1e-6
    expect_true(all(abs(sds[nonZero] - 1) < 1e-6))
})

test_that("residualizedGenotypes residualizes on the selected covariate only", {
    qd <- .qr_makeDataset(contexts = "brain")
    local_mocked_bindings(
        .handleDosage = .qr_mockExtractor(),
        .package = "pecotmr"
    )
    G <- residualizedGenotypes(
        qd,
        context = "brain",
        residualizationParam = ResidualizationParam(phenotypeCovariates = "age")
    )
    expect_equal(nrow(G), 12L)
    # Resulting columns should be uncorrelated with 'age'.
    age <- seq_len(12)
    for (j in seq_len(ncol(G))) {
        expect_lt(abs(cor(G[, j], age)), 1e-6)
    }
})

test_that("residualizedGenotypes: respects residualizePhenotype = FALSE", {
    qd <- .qr_makeDataset(contexts = "brain")
    local_mocked_bindings(
        .handleDosage = .qr_mockExtractor(),
        .package = "pecotmr"
    )
    # When pheno is disabled, the design becomes intercept-only, so the result
    # is just the centered (and scaled) raw block.
    G1 <- residualizedGenotypes(
        qd,
        context = "brain",
        residualizationParam = ResidualizationParam(
            residualizePhenotype = FALSE
        )
    )
    expect_equal(nrow(G1), 12L)
    expect_equal(ncol(G1), 6L)
})

test_that("residualizedGenotypes refuses a bare list for the bundle", {
    qd <- .qr_makeDataset(contexts = "brain")
    expect_error(
        residualizedGenotypes(
            qd,
            context = "brain",
            residualizationParam = list(residualizePhenotype = FALSE)
        ),
        "ResidualizationParam"
    )
})

test_that("residualizedGenotypes: joint-context mode intersects samples", {
    qd <- .qr_makeDataset(contexts = c("brain", "liver"))
    local_mocked_bindings(
        .handleDosage = .qr_mockExtractor(),
        .package = "pecotmr"
    )
    G <- residualizedGenotypes(qd, context = c("brain", "liver"))
    expect_equal(nrow(G), 12L)
    expect_setequal(rownames(G), paste0("s", 1:12))
})

test_that("residualizedGenotypes: includes genotype covariates when supplied", {
    gc <- matrix(
        rnorm(12 * 2),
        nrow = 12,
        ncol = 2,
        dimnames = list(paste0("s", 1:12), c("pc1", "pc2"))
    )
    qd <- .qr_makeDataset(contexts = "brain", geno_cov = gc)
    local_mocked_bindings(
        .handleDosage = .qr_mockExtractor(),
        .package = "pecotmr"
    )
    G <- residualizedGenotypes(
        qd,
        context = "brain",
        residualizationParam = ResidualizationParam(
            genotypeCovariates = c("pc1", "pc2")
        )
    )
    # Columns should be uncorrelated with the included PCs.
    for (j in seq_len(ncol(G))) {
        expect_lt(abs(cor(G[, j], gc[rownames(G), 1])), 1e-6)
        expect_lt(abs(cor(G[, j], gc[rownames(G), 2])), 1e-6)
    }
})

test_that("residualizedGenotypes: mean-imputes missing covariates by default", {
    gc <- matrix(
        rnorm(12 * 2),
        nrow = 12,
        ncol = 2,
        dimnames = list(paste0("s", 1:12), c("pc1", "pc2"))
    )
    gc[3, "pc1"] <- NA # missing covariate cell
    qd <- .qr_makeDataset(contexts = "brain", geno_cov = gc)
    local_mocked_bindings(
        .handleDosage = .qr_mockExtractor(),
        .package = "pecotmr"
    )
    # Default covariateNaAction = "impute": no error, all 12 samples retained.
    G <- residualizedGenotypes(
        qd,
        context = "brain",
        residualizationParam = ResidualizationParam(
            genotypeCovariates = c("pc1", "pc2")
        )
    )
    expect_equal(nrow(G), 12L)
    expect_false(anyNA(G))
})

test_that("residualizedGenotypes: 'drop' removes samples missing covariates", {
    gc <- matrix(
        rnorm(12 * 2),
        nrow = 12,
        ncol = 2,
        dimnames = list(paste0("s", 1:12), c("pc1", "pc2"))
    )
    gc[3, "pc1"] <- NA
    qd <- .qr_makeDataset(contexts = "brain", geno_cov = gc)
    local_mocked_bindings(
        .handleDosage = .qr_mockExtractor(),
        .package = "pecotmr"
    )
    G <- residualizedGenotypes(
        qd,
        context = "brain",
        residualizationParam = ResidualizationParam(
            genotypeCovariates = c("pc1", "pc2"),
            covariateNaAction = "drop"
        )
    )
    expect_equal(nrow(G), 11L)
    expect_false("s3" %in% rownames(G))
})

# ===========================================================================
# residualizedPhenotypes (QtlDataset)
# ===========================================================================

test_that("residualizedPhenotypes: requires contexts", {
    qd <- .qr_makeDataset()
    expect_error(residualizedPhenotypes(qd), "`context` is required")
})

test_that("residualizedPhenotypes: unknown context errors", {
    qd <- .qr_makeDataset()
    expect_error(
        residualizedPhenotypes(qd, context = "ghost"),
        "Unknown context"
    )
})

test_that("residualizedPhenotypes: returns one matrix per context", {
    qd <- .qr_makeDataset(contexts = c("brain", "liver"))
    res <- residualizedPhenotypes(qd, context = c("brain", "liver"))
    expect_equal(names(res), c("brain", "liver"))
    expect_equal(nrow(res$brain), 12L)
    expect_equal(ncol(res$brain), 2L)
    expect_equal(nrow(res$liver), 12L)
})

test_that("residualizedPhenotypes: an absent trait gives zero columns", {
    # The trait filter keeps none of brain's traits; residualizing that empty
    # selection answers an empty matrix rather than failing inside lm.fit().
    qd <- .qr_makeDataset()
    expect_warning(
        res <- residualizedPhenotypes(qd, context = "brain", trait = "absent"),
        "context 'brain' is missing trait(s): absent",
        fixed = TRUE
    )
    expect_equal(dim(res$brain), c(12L, 0L))
})

test_that("residualizedPhenotypes: residualizes against age covariate", {
    qd <- .qr_makeDataset(contexts = "brain")
    Y <- residualizedPhenotypes(
        qd,
        context = "brain",
        residualizationParam = ResidualizationParam(phenotypeCovariates = "age")
    )[["brain"]]
    age <- seq_len(12)
    for (j in seq_len(ncol(Y))) {
        expect_lt(abs(cor(Y[, j], age)), 1e-6)
    }
})

test_that("residualizedPhenotypes: respects residualizePhenotype = FALSE", {
    qd <- .qr_makeDataset(contexts = "brain")
    Y <- residualizedPhenotypes(
        qd,
        context = "brain",
        residualizationParam = ResidualizationParam(
            residualizePhenotype = FALSE
        )
    )[["brain"]]
    expect_equal(nrow(Y), 12L)
    expect_equal(ncol(Y), 2L)
})

test_that("residualizedPhenotypes: trait subsets to requested traits", {
    qd <- .qr_makeDataset(contexts = "brain")
    Y <- residualizedPhenotypes(qd, context = "brain", trait = "ENSG1")[[
        "brain"
    ]]
    expect_equal(ncol(Y), 1L)
    expect_equal(colnames(Y), "ENSG1")
})

test_that("residualizedPhenotypes: scaleResiduals = FALSE skips rescaling", {
    qd <- .qr_makeDataset(contexts = "brain")
    Y <- residualizedPhenotypes(
        qd,
        context = "brain",
        residualizationParam = ResidualizationParam(scaleResiduals = FALSE)
    )[["brain"]]
    # Without scaling the residual columns generally won't have sd = 1.
    sds <- apply(Y, 2L, sd)
    expect_false(any(abs(sds - 1) < 1e-6))
})

# ===========================================================================
# covariateScope: whose covariates a run on several contexts takes
# ===========================================================================

# Two contexts with a covariate of their own and different samples: brain
# has all 12, liver the first 10.
.qr_scopeDataset <- function() {
    set.seed(11)
    brain <- .qr_makeSe(n_samples = 12L)
    SummarizedExperiment::colData(brain) <- .qr_scopeCovariate("brainPc", 12L)
    liver <- .qr_makeSe(n_samples = 10L)
    SummarizedExperiment::colData(liver) <- .qr_scopeCovariate("liverPc", 10L)
    QtlDataset(
        studyName = "study1",
        genotypes = .withGenotypeCovariates(
            .qr_makeHandle(),
            matrix(
                rnorm(24),
                12L,
                2L,
                dimnames = list(paste0("s", 1:12), c("pc1", "pc2"))
            )
        ),
        phenotypes = list(brain = brain, liver = liver)
    )
}

.qr_scopeCovariate <- function(name, n) {
    S4Vectors::DataFrame(
        setNames(list(rnorm(n)), name),
        row.names = paste0("s", seq_len(n))
    )
}

# The largest absolute correlation between a column of `A` and one of `B`.
.qr_maxCor <- function(A, B) {
    max(abs(cor(A, B)))
}

# Two contexts on .qr_scopeDataset()'s samples that record the donors' age
# alike, and each a principal component of its own under the same name.
.qr_sharedCovariateDataset <- function() {
    set.seed(12)
    age <- rnorm(12L)
    brain <- .qr_makeSe(n_samples = 12L)
    SummarizedExperiment::colData(brain) <- .qr_sharedCovariates(age, 12L)
    liver <- .qr_makeSe(n_samples = 10L)
    SummarizedExperiment::colData(liver) <- .qr_sharedCovariates(age, 10L)
    QtlDataset(
        studyName = "study1",
        genotypes = .withGenotypeCovariates(
            .qr_makeHandle(),
            matrix(
                rnorm(24),
                12L,
                2L,
                dimnames = list(paste0("s", 1:12), c("pc1", "pc2"))
            )
        ),
        phenotypes = list(brain = brain, liver = liver)
    )
}

# The first `n` donors' `age`, and a PC1 of the context's own.
.qr_sharedCovariates <- function(age, n) {
    S4Vectors::DataFrame(
        age = age[seq_len(n)],
        PC1 = rnorm(n),
        row.names = paste0("s", seq_len(n))
    )
}

test_that("each context's phenotypes take their own covariates by default", {
    qd <- .qr_scopeDataset()
    both <- residualizedPhenotypes(qd, context = c("brain", "liver"))
    expect_equal(
        both$brain,
        residualizedPhenotypes(qd, context = "brain")$brain
    )
    expect_equal(
        both$liver,
        residualizedPhenotypes(qd, context = "liver")$liver
    )
    expect_equal(nrow(both$brain), 12L)
    expect_equal(nrow(both$liver), 10L)
})

test_that("a selection keyed by every context serves each context", {
    qd <- .qr_scopeDataset()
    rp <- ResidualizationParam(
        phenotypeCovariates = list(brain = "brainPc", liver = "liverPc")
    )
    res <- residualizedPhenotypes(
        qd,
        context = c("brain", "liver"),
        residualizationParam = rp
    )
    expect_equal(res$brain, residualizedPhenotypes(qd, context = "brain")$brain)
    expect_equal(res$liver, residualizedPhenotypes(qd, context = "liver")$liver)
    # A run that reads one context at a time takes the same list.
    one <- residualizedPhenotypes(
        qd,
        context = "liver",
        residualizationParam = rp
    )
    expect_equal(one$liver, res$liver)
})

test_that("the union scope takes every context's covariates", {
    qd <- .qr_scopeDataset()
    shared <- paste0("s", 1:10)
    pc <- phenotypeCovariates(qd, context = c("brain", "liver"))
    covariates <- cbind(
        pc$brain[shared, , drop = FALSE],
        pc$liver[shared, , drop = FALSE],
        genotypeCovariates(qd)[shared, ]
    )
    res <- residualizedPhenotypes(
        qd,
        context = c("brain", "liver"),
        residualizationParam = ResidualizationParam(covariateScope = "union")
    )
    expect_equal(rownames(res$brain), shared)
    expect_lt(.qr_maxCor(res$brain, covariates), 1e-6)
    expect_lt(.qr_maxCor(res$liver, covariates), 1e-6)
    # By default brain's residuals keep what liver's covariate explains.
    own <- residualizedPhenotypes(qd, context = c("brain", "liver"))$brain
    expect_gt(.qr_maxCor(own[shared, ], pc$liver[shared, , drop = FALSE]), 0.01)
})

test_that("the union design is imputed once for a fit and stays raw for CV", {
    ids <- paste0("s", 1:12)
    pcs <- cbind(pc = c(NA_real_, (2:12)^2), pc2 = (1:12)^3)
    rownames(pcs) <- ids
    qd <- .qr_makeDataset(geno_cov = pcs)
    ctx <- c("brain", "liver")
    rp <- ResidualizationParam(covariateScope = "union")
    designs <- pecotmr:::.qtlPhenoDesigns(qd, ctx, rp)
    expect_length(designs, 1L)
    expect_true(is.na(designs[[1L]]["s1", "pc"]))

    fit <- residualizedPhenotypes(qd, context = ctx, residualizationParam = rp)
    pcs[1L, "pc"] <- mean(pcs[, "pc"], na.rm = TRUE)
    expect_lt(.qr_maxCor(fit$brain, pcs), 1e-6)
    expect_lt(.qr_maxCor(fit$liver, pcs), 1e-6)

    cv <- list(data = qd, nested = TRUE, residualizationParam = rp)
    X <- matrix(0, length(ids), 1L, dimnames = list(ids, "snp"))
    raw <- pecotmr:::.cvNestedData(cv, X, ctx, c("ENSG1", "ENSG2"), X)
    expect_identical(raw$pheno$brain, designs[[1L]])
    expect_identical(raw$pheno$liver, designs[[1L]])
    expect_identical(raw$geno, designs[[1L]])
})

test_that("contexts sharing no covariate share genotypes on genotype ones", {
    qd <- .qr_scopeDataset()
    local_mocked_bindings(
        .handleDosage = .qr_mockExtractor(),
        .package = "pecotmr"
    )
    shared <- paste0("s", 1:10)
    G <- residualizedGenotypes(qd, context = c("brain", "liver"))
    expect_equal(rownames(G), shared)
    # One context's genotypes with its phenotype covariates left out, on the
    # samples both contexts have.
    alone <- pecotmr:::.qtlResidualizedGenotypes(
        qd,
        "brain",
        samples = shared,
        residualizationParam = ResidualizationParam(
            residualizePhenotype = FALSE
        )
    )
    expect_equal(unname(G), unname(alone))
    expect_lt(.qr_maxCor(G, genotypeCovariates(qd)[shared, ]), 1e-6)
})

test_that("shared genotypes take the covariates every context shares", {
    qd <- .qr_sharedCovariateDataset()
    local_mocked_bindings(
        .handleDosage = .qr_mockExtractor(),
        .package = "pecotmr"
    )
    shared <- paste0("s", 1:10)
    pc <- phenotypeCovariates(qd, context = c("brain", "liver"))
    G <- residualizedGenotypes(qd, context = c("brain", "liver"))
    expect_equal(rownames(G), shared)
    # Age, the same in both contexts, is out of them with the genotype
    # covariates; each context's PC1 is its own, and stays in.
    removed <- cbind(
        pc$brain[shared, "age", drop = FALSE],
        genotypeCovariates(qd)[shared, ]
    )
    expect_lt(.qr_maxCor(G, removed), 1e-6)
    expect_gt(.qr_maxCor(G, pc$brain[shared, "PC1", drop = FALSE]), 0.01)
    expect_gt(.qr_maxCor(G, pc$liver[shared, "PC1", drop = FALSE]), 0.01)
    # Brain's genotypes on those samples, with age alone of its covariates.
    alone <- pecotmr:::.qtlResidualizedGenotypes(
        qd,
        "brain",
        samples = shared,
        residualizationParam = ResidualizationParam(
            phenotypeCovariates = "age"
        )
    )
    expect_equal(unname(G), unname(alone))
})

test_that("a covariate is shared only where every context selects it", {
    qd <- .qr_sharedCovariateDataset()
    local_mocked_bindings(
        .handleDosage = .qr_mockExtractor(),
        .package = "pecotmr"
    )
    shared <- paste0("s", 1:10)
    pc <- phenotypeCovariates(qd, context = c("brain", "liver"))
    G <- residualizedGenotypes(
        qd,
        context = c("brain", "liver"),
        residualizationParam = ResidualizationParam(
            phenotypeCovariates = list(brain = c("age", "PC1"), liver = "PC1")
        )
    )
    # Liver's phenotypes keep age, so the shared genotypes do too: they take
    # the genotype covariates alone.
    alone <- pecotmr:::.qtlResidualizedGenotypes(
        qd,
        "brain",
        samples = shared,
        residualizationParam = ResidualizationParam(
            residualizePhenotype = FALSE
        )
    )
    expect_equal(unname(G), unname(alone))
    expect_gt(.qr_maxCor(G, pc$brain[shared, "age", drop = FALSE]), 0.01)
})

test_that("under the union scope shared genotypes take every covariate", {
    qd <- .qr_scopeDataset()
    local_mocked_bindings(
        .handleDosage = .qr_mockExtractor(),
        .package = "pecotmr"
    )
    shared <- paste0("s", 1:10)
    pc <- phenotypeCovariates(qd, context = c("brain", "liver"))
    G <- residualizedGenotypes(
        qd,
        context = c("brain", "liver"),
        residualizationParam = ResidualizationParam(covariateScope = "union")
    )
    expect_equal(rownames(G), shared)
    covariates <- cbind(
        pc$brain[shared, , drop = FALSE],
        pc$liver[shared, , drop = FALSE],
        genotypeCovariates(qd)[shared, ]
    )
    expect_lt(.qr_maxCor(G, covariates), 1e-6)
})

test_that("a run on one context is the same under either scope", {
    qd <- .qr_scopeDataset()
    union <- ResidualizationParam(covariateScope = "union")
    expect_equal(
        residualizedPhenotypes(qd, context = "liver"),
        residualizedPhenotypes(
            qd,
            context = "liver",
            residualizationParam = union
        )
    )
    local_mocked_bindings(
        .handleDosage = .qr_mockExtractor(),
        .package = "pecotmr"
    )
    expect_equal(
        residualizedGenotypes(qd, context = "liver"),
        residualizedGenotypes(
            qd,
            context = "liver",
            residualizationParam = union
        )
    )
})

test_that("covariateScope is 'perOutcome' or 'union'", {
    expect_equal(
        ResidualizationParam(covariateScope = "union")$covariateScope,
        "union"
    )
    expect_error(
        ResidualizationParam(covariateScope = "both"),
        "covariateScope"
    )
})

# ===========================================================================
# Phenotype QC (PhenotypeFilterParam) applied by the extraction workers
# ===========================================================================

# The run's resolved phenotype QC, as a pipeline hands it to the workers.
.qr_pheno <- function(...) {
    pecotmr:::.qtlResolvePhenotypeFilter(
        PhenotypeFilterParam(...),
        naDefault = "keep",
        naAllowed = c("keep", "drop", "impute"),
        caller = "test"
    )
}

# Helper to build a single-context SE with controlled NA placement.
.qr_makeSeWithNa <- function(n_samples = 8L, na_idx = c(2L, 5L)) {
    traits <- c("ENSG1", "ENSG2")
    rng <- GenomicRanges::GRanges(
        seqnames = "chr1",
        ranges = IRanges::IRanges(start = c(1000L, 2000L), width = 500L)
    )
    names(rng) <- traits
    expr <- matrix(
        rnorm(length(traits) * n_samples),
        nrow = length(traits),
        ncol = n_samples,
        dimnames = list(traits, paste0("s", seq_len(n_samples)))
    )
    # Sprinkle NAs in the first trait at na_idx samples
    expr[1L, na_idx] <- NA_real_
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

test_that("naAction = 'drop' drops samples with an NA in a selected trait", {
    gh <- .qr_makeHandle(n_samples = 8L)
    se <- .qr_makeSeWithNa(n_samples = 8L, na_idx = c(2L, 5L))
    qd <- QtlDataset(
        studyName = "study1",
        genotypes = gh,
        phenotypes = list(brain = se)
    )
    out <- pecotmr:::.qtlMolecularTraits(
        qd,
        "brain",
        phenotypeFilter = .qr_pheno(naAction = "drop")
    )[["brain"]]
    expect_s4_class(out, "SummarizedExperiment")
    expect_equal(ncol(out), 6L)
    expect_false(any(is.na(SummarizedExperiment::assay(out))))
})

test_that("naAction = 'impute' mean-imputes NAs per trait", {
    gh <- .qr_makeHandle(n_samples = 8L)
    se <- .qr_makeSeWithNa(n_samples = 8L, na_idx = c(2L, 5L))
    qd <- QtlDataset(
        studyName = "study1",
        genotypes = gh,
        phenotypes = list(brain = se)
    )
    out <- pecotmr:::.qtlMolecularTraits(
        qd,
        "brain",
        phenotypeFilter = .qr_pheno(naAction = "impute")
    )[["brain"]]
    Y <- SummarizedExperiment::assay(out)
    expect_equal(ncol(Y), 8L)
    expect_false(any(is.na(Y)))
    # Imputed values equal the mean of the non-missing entries of the same
    # trait.
    orig <- SummarizedExperiment::assay(se)
    obsMean <- mean(orig[1L, !is.na(orig[1L, ])])
    expect_equal(Y[1L, 2L], obsMean)
    expect_equal(Y[1L, 5L], obsMean)
})

test_that("residualizing under naAction = 'impute' yields NA-free residuals", {
    gh <- .qr_makeHandle(n_samples = 8L)
    se <- .qr_makeSeWithNa(n_samples = 8L, na_idx = c(2L, 5L))
    qd <- QtlDataset(
        studyName = "study1",
        genotypes = gh,
        phenotypes = list(brain = se)
    )
    Y <- pecotmr:::.qtlResidualizedPhenotypes(
        qd,
        "brain",
        phenotypeFilter = .qr_pheno(naAction = "impute")
    )[["brain"]]
    expect_false(any(is.na(Y)))
    expect_equal(nrow(Y), 8L)
})

# ===========================================================================
# Outliers: dropped under the run's QC, kept by the accessors
# ===========================================================================

# Build a single-context SE with a clear multivariate outlier at sample s10.
.qr_makeSeWithOutlier <- function(
    n_samples = 30L,
    outlier_idx = 10L,
    outlier_z = 20
) {
    traits <- c("ENSG1", "ENSG2", "ENSG3")
    rng <- GenomicRanges::GRanges(
        seqnames = "chr1",
        ranges = IRanges::IRanges(start = c(1000L, 2000L, 3000L), width = 500L)
    )
    names(rng) <- traits
    set.seed(7L)
    expr <- matrix(
        rnorm(length(traits) * n_samples),
        nrow = length(traits),
        ncol = n_samples,
        dimnames = list(traits, paste0("s", seq_len(n_samples)))
    )
    # Slam a large value across all traits for the chosen sample.
    expr[, outlier_idx] <- outlier_z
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

test_that("outlierAction = 'drop' drops a clear multivariate outlier", {
    skip_if_not_installed("robustbase")
    gh <- .qr_makeHandle(n_samples = 30L)
    se <- .qr_makeSeWithOutlier(n_samples = 30L, outlier_idx = 10L)
    qd <- QtlDataset(
        studyName = "study1",
        genotypes = gh,
        phenotypes = list(brain = se)
    )
    out <- pecotmr:::.qtlMolecularTraits(
        qd,
        "brain",
        phenotypeFilter = .qr_pheno(outlierAction = "drop")
    )[["brain"]]
    expect_s4_class(out, "SummarizedExperiment")
    expect_lt(ncol(out), 30L)
    expect_false("s10" %in% colnames(out))
})

test_that("the accessors apply no phenotype QC: an outlier stays", {
    gh <- .qr_makeHandle(n_samples = 30L)
    se <- .qr_makeSeWithOutlier(n_samples = 30L, outlier_idx = 10L)
    qd <- QtlDataset(
        studyName = "study1",
        genotypes = gh,
        phenotypes = list(brain = se)
    )
    out <- molecularTraits(qd, context = "brain")[["brain"]]
    expect_equal(ncol(out), 30L)
    # QC belongs to the run, so the accessors take none of its settings.
    expect_error(
        molecularTraits(qd, context = "brain", outlierAction = "drop"),
        "unused argument"
    )
    expect_error(
        residualizedPhenotypes(qd, context = "brain", naAction = "drop"),
        "unused argument"
    )
})

test_that("outlierAction = 'drop' drops residualized outliers", {
    skip_if_not_installed("robustbase")
    gh <- .qr_makeHandle(n_samples = 30L)
    se <- .qr_makeSeWithOutlier(n_samples = 30L, outlier_idx = 10L)
    qd <- QtlDataset(
        studyName = "study1",
        genotypes = gh,
        phenotypes = list(brain = se)
    )
    Y <- pecotmr:::.qtlResidualizedPhenotypes(
        qd,
        "brain",
        phenotypeFilter = .qr_pheno(outlierAction = "drop")
    )[["brain"]]
    expect_lt(nrow(Y), 30L)
    expect_false("s10" %in% rownames(Y))
})

test_that(".qtlOutlierKeepMask: one trait is a z-test (drops a huge value)", {
    set.seed(11L)
    Y <- matrix(
        c(rnorm(29), 50),
        ncol = 1L,
        dimnames = list(paste0("s", 1:30), "ENSG1")
    )
    keep <- pecotmr:::.qtlOutlierKeepMask(Y, pvalThreshold = 1e-3)
    expect_equal(length(keep), 30L)
    expect_false(keep[[30L]])
})

test_that(".qtlOutlierKeepMask: returns all-TRUE when n < p + 2", {
    Y <- matrix(rnorm(6), nrow = 2L, ncol = 3L)
    expect_warning(
        keep <- pecotmr:::.qtlOutlierKeepMask(Y, 1e-3),
        "covariance estimate"
    )
    expect_true(all(keep))
})

test_that(".qtlOutlierKeepMask judges only samples with every trait", {
    set.seed(11L)
    Y <- matrix(
        rnorm(80),
        ncol = 2L,
        dimnames = list(paste0("s", 1:40), c("g1", "g2"))
    )
    Y[1L, ] <- 50
    # Huge, but missing a trait: kept unjudged, and out of the estimate.
    Y[2L, ] <- c(50, NA)
    Y[3:5, "g2"] <- NA
    complete <- stats::complete.cases(Y)
    keep <- pecotmr:::.qtlOutlierKeepMask(Y, pvalThreshold = 1e-3)
    expect_length(keep, 40L)
    expect_false(keep[[1L]])
    expect_true(all(keep[!complete]))
    expect_equal(
        keep[complete],
        pecotmr:::.qtlOutlierKeepMask(Y[complete, ], pvalThreshold = 1e-3)
    )
    # With no sample complete, nothing is judged.
    expect_equal(
        pecotmr:::.qtlOutlierKeepMask(
            rbind(c(1, NA), c(NA, 2)),
            pvalThreshold = 1e-3
        ),
        c(TRUE, TRUE)
    )
})

test_that(".qtlResiduals leaves a trait with no values missing throughout", {
    X <- cbind(1, c(1, 2, 3, 4))
    Y <- cbind(a = c(1, 3, 2, 5), b = NA_real_)
    out <- pecotmr:::.qtlResiduals(X, Y)
    expect_equal(
        unname(out[, 1L]),
        unname(stats::lm.fit(X, Y[, "a"])$residuals)
    )
    expect_true(all(is.na(out[, 2L])))
})

# ===========================================================================
# QtlDataset construction and validity
# ===========================================================================

test_that("QtlDataset: builds and validates with a single-context SE", {
    se <- .sc_makeSe()
    qd <- QtlDataset(
        studyName = "study1",
        genotypes = .sc_makeGenotypeHandle(),
        phenotypes = list(brain = se)
    )
    expect_s4_class(qd, "QtlDataset")
    expect_equal(studyName(qd), "study1")
    expect_equal(contexts(qd), "brain")
})


test_that("QtlDataset: rejects empty study name", {
    se <- .sc_makeSe()
    expect_error(
        QtlDataset(
            studyName = "",
            genotypes = .sc_makeGenotypeHandle(),
            phenotypes = list(brain = se)
        ),
        "Variable 'studyName'.*at least 1 characters"
    )
})


test_that("QtlDataset: rejects empty phenotype list", {
    expect_error(
        QtlDataset(
            studyName = "s1",
            genotypes = .sc_makeGenotypeHandle(),
            phenotypes = list()
        ),
        "must not be empty"
    )
})


test_that("QtlDataset: rejects unnamed phenotype list", {
    se <- .sc_makeSe()
    expect_error(
        QtlDataset(
            studyName = "s1",
            genotypes = .sc_makeGenotypeHandle(),
            phenotypes = list(se)
        ),
        "named list"
    )
})


test_that("QtlDataset: rejects non-SE elements in phenotype list", {
    expect_error(
        QtlDataset(
            studyName = "s1",
            genotypes = .sc_makeGenotypeHandle(),
            phenotypes = list(brain = data.frame(x = 1))
        ),
        "must be a SummarizedExperiment"
    )
})


test_that("GenotypeFilterParam: rejects negative QC cutoffs", {
    expect_error(GenotypeFilterParam(mafCutoff = -0.1), "is not >= 0")
    expect_error(GenotypeFilterParam(imissCutoff = Inf), "imissCutoff")
})


test_that("QtlDataset: rejects shared traits with inconsistent rowRanges", {
    se1 <- .sc_makeSe(traits = c("ENSG1"))
    # Build se2 from scratch with a different start position for ENSG1 so
    # rownames(se) stays in sync with rowRanges (the validity check skips
    # contexts whose rowRanges length mismatches rownames length).
    rng2 <- GenomicRanges::GRanges(
        seqnames = "chr1",
        ranges = IRanges::IRanges(start = 9999L, width = 500L)
    )
    names(rng2) <- "ENSG1"
    expr2 <- matrix(
        rnorm(10),
        nrow = 1,
        ncol = 10,
        dimnames = list("ENSG1", paste0("s", 1:10))
    )
    cd2 <- S4Vectors::DataFrame(
        sex = rep(c("M", "F"), 5),
        row.names = paste0("s", 1:10)
    )
    se2 <- SummarizedExperiment::SummarizedExperiment(
        assays = list(expression = expr2),
        rowRanges = rng2,
        colData = cd2
    )
    expect_error(
        QtlDataset(
            studyName = "s1",
            genotypes = .sc_makeGenotypeHandle(),
            phenotypes = list(brain = se1, liver = se2)
        ),
        "inconsistent rowRanges"
    )
})

test_that("QtlDataset validity compares each later sighting with the first", {
    # brain holds each trait's first sighting. liver moves ENSG2 and agrees
    # on ENSG1; spleen agrees on ENSG2, moves ENSG1 and adds ENSG3. A
    # context without rownames, or without ranges, positions nothing.
    unnamed <- SummarizedExperiment::SummarizedExperiment(
        assays = list(
            expression = matrix(
                0,
                2L,
                10L,
                dimnames = list(NULL, paste0("s", 1:10))
            )
        ),
        rowRanges = GenomicRanges::GRanges(
            "chr1",
            IRanges::IRanges(c(1L, 9L), width = 5L)
        )
    )
    unranged <- SummarizedExperiment::SummarizedExperiment(
        assays = list(
            expression = matrix(
                0,
                2L,
                10L,
                dimnames = list(c("ENSG1", "ENSG2"), paste0("s", 1:10))
            )
        )
    )
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(
            brain = .sc_makeSe(c("ENSG1", "ENSG2")),
            liver = .sc_makeSe(c("ENSG2", "ENSG1"), starts = c(2500L, 1000L)),
            spleen = .sc_makeSe(
                c("ENSG3", "ENSG2", "ENSG1"),
                starts = c(3000L, 2000L, 1200L)
            ),
            unnamed = unnamed,
            unranged = unranged
        )
    )
    expected <- glue(
        "trait '{c('ENSG2', 'ENSG1')}' has inconsistent rowRanges across ",
        "contexts"
    )
    expect_identical(
        pecotmr:::.qtlValidateTraitPositions(mae),
        as.character(expected)
    )
})


test_that("QtlDataset tolerates seqnames differing only by chr prefix", {
    se1 <- .sc_makeSe(traits = c("ENSG1")) # ENSG1 at chr1:1000-1499
    # se2 is the SAME locus but with a non-prefixed seqname ("1" vs "chr1");
    # canonChrom() reconciliation should treat these as the same trait position.
    rng2 <- GenomicRanges::GRanges(
        seqnames = "1",
        ranges = IRanges::IRanges(start = 1000L, width = 500L)
    )
    names(rng2) <- "ENSG1"
    expr2 <- matrix(
        rnorm(10),
        nrow = 1,
        ncol = 10,
        dimnames = list("ENSG1", paste0("s", 1:10))
    )
    cd2 <- S4Vectors::DataFrame(
        sex = rep(c("M", "F"), 5),
        row.names = paste0("s", 1:10)
    )
    se2 <- SummarizedExperiment::SummarizedExperiment(
        assays = list(expression = expr2),
        rowRanges = rng2,
        colData = cd2
    )
    expect_s4_class(
        QtlDataset(
            studyName = "s1",
            genotypes = .sc_makeGenotypeHandle(),
            phenotypes = list(brain = se1, liver = se2)
        ),
        "QtlDataset"
    )
})

# ===========================================================================
# updateObject
# ===========================================================================

test_that("updateObject drops the slots a QtlDataset no longer has", {
    data(qtlDatasetExample)
    old <- qtlDatasetExample
    attr(old, "mafCutoff") <- 0.01
    attr(old, "keepIndel") <- TRUE
    up <- updateObject(old)
    expect_null(attr(up, "mafCutoff"))
    expect_null(attr(up, "keepIndel"))
    expect_true(methods::validObject(up))
    expect_message(
        updateObject(qtlDatasetExample, verbose = TRUE),
        "updateObject\\(object = 'QtlDataset'\\)"
    )
})

test_that("updateObject renames study and reads saved genotypes again", {
    skip_if_not_installed("PlinkMatrix")
    data(qtlDatasetExample)
    current <- .qtlGenotypeSe(qtlDatasetExample)
    # Saved by a version that named the slot `study` and read PLINK1 files
    # through a GenotypeHandle (helper-savedObjects.R).
    saved <- .savedHandlePanel(current, .ldRefSource(current)$path, "plink1")
    old <- .savedUnder(
        .qtlWithGenotypePanel(qtlDatasetExample, saved),
        c(study = "studyName")
    )
    up <- updateObject(old)
    expect_true(methods::validObject(up))
    expect_identical(studyName(up), studyName(qtlDatasetExample))
    geno <- .qtlGenotypeSe(up)
    expect_s4_class(.panelSeed(geno), "GenotypeDosageSeed")
    expect_identical(dimnames(geno), dimnames(current))
    expect_identical(
        SummarizedExperiment::colData(geno),
        SummarizedExperiment::colData(current)
    )
})

test_that("updateObject drops the copies of labels saved genotypes kept", {
    data(qtlDatasetExample)
    current <- .qtlGenotypeSe(qtlDatasetExample)
    saved <- .savedLabelledPanel(current)
    expect_false(is.null(SummarizedExperiment::rowData(saved)$SNP))
    old <- .qtlWithGenotypePanel(qtlDatasetExample, saved)
    geno <- .qtlGenotypeSe(updateObject(old))
    expect_identical(
        SummarizedExperiment::rowRanges(geno),
        .dropRedundantLabels(SummarizedExperiment::rowRanges(current))
    )
    expect_null(dimnames(.panelSeed(geno))[[1L]])
    expect_identical(dimnames(geno), dimnames(current))
})

test_that("updateObject refuses a QtlDataset whose genotypes cannot be read", {
    data(qtlDatasetExample)
    current <- .qtlGenotypeSe(qtlDatasetExample)
    gone <- .savedHandlePanel(
        current,
        file.path(tempdir(), "nowhere"),
        "plink1"
    )
    old <- .qtlWithGenotypePanel(qtlDatasetExample, gone)
    cnd <- tryCatch(updateObject(old), error = identity)
    expect_s3_class(cnd, "pecotmrUnreadablePanel")
})

# ===========================================================================
# show()
# ===========================================================================

test_that("show.QtlDataset lists context names and trait count", {
    qd <- .sh_makeQtlDataset()
    out <- capture.output(show(qd))
    expect_true(any(grepl("QtlDataset for study 'study1'", out)))
    expect_true(any(grepl("1 context\\(s\\): brain", out)))
    expect_true(any(grepl("2 unique traits", out)))
    expect_true(any(grepl("Genotypes: plink2 @ /tmp/test", out)))
})

# ===========================================================================
# Multi-region variant extraction: genotypes() with a multi-range region
# (the mechanism behind jointRegions). Single-file (chr21) and sharded
# (chr21+chr22) handles wrapped in a QtlDataset with a minimal phenotype SE.
# ===========================================================================
.mr_makeSE <- function(samples, chrom = "chr21", traits = c("g1", "g2")) {
    rng <- GenomicRanges::GRanges(
        chrom,
        IRanges::IRanges(
            start = seq(1e6L, by = 1e5L, length.out = length(traits)),
            width = 1000L
        )
    )
    names(rng) <- traits
    expr <- matrix(
        0,
        nrow = length(traits),
        ncol = length(samples),
        dimnames = list(traits, samples)
    )
    SummarizedExperiment::SummarizedExperiment(
        assays = list(expression = expr),
        rowRanges = rng,
        colData = S4Vectors::DataFrame(row.names = samples)
    )
}
# A pipeline's extraction over an analysis window of one or more ranges.
.mr_geno <- function(qd, window) {
    pecotmr:::.qtlExtractBlock(qd, window = window)$geno
}
.mr_ncol <- function(qd, window) ncol(.mr_geno(qd, window))
.mr_vids <- function(qd, window) colnames(.mr_geno(qd, window))

test_that("multi-range region unions disjoint sub-ranges on one chromosome", {
    skip_if_not_installed("pgenlibr")
    h <- GenotypeHandle(
        plink2Prefix = file.path(test_data_dir, "test_variants")
    )
    qd <- QtlDataset(
        studyName = "S",
        genotypes = h,
        phenotypes = list(ctx = .mr_makeSE(sampleIds(h)))
    )
    bp <- snpInfo(h)$BP
    lo <- min(bp)
    hi <- max(bp)
    mid <- lo + (hi - lo) %/% 2L
    rA <- GenomicRanges::GRanges("chr21", IRanges::IRanges(lo, mid))
    rB <- GenomicRanges::GRanges("chr21", IRanges::IRanges(mid + 1L, hi))
    rAB <- GenomicRanges::GRanges(
        "chr21",
        IRanges::IRanges(c(lo, mid + 1L), c(mid, hi))
    )

    nA <- .mr_ncol(qd, rA)
    nB <- .mr_ncol(qd, rB)
    expect_gt(nA, 0L)
    expect_gt(nB, 0L)
    expect_equal(.mr_ncol(qd, rAB), nA + nB)
    expect_equal(.mr_vids(qd, rAB), c(.mr_vids(qd, rA), .mr_vids(qd, rB)))
})

test_that("multi-range region spans chromosomes on a sharded handle", {
    skip_if_not_installed("pgenlibr")
    hs <- GenotypeHandle(
        genoMeta = c(
            "21" = file.path(test_data_dir, "test_variants"),
            "22" = file.path(test_data_dir, "test_variants_chr22")
        )
    )
    qd <- QtlDataset(
        studyName = "S",
        genotypes = hs,
        phenotypes = list(ctx = .mr_makeSE(sampleIds(hs)))
    )
    bp <- snpInfo(GenotypeHandle(
        plink2Prefix = file.path(test_data_dir, "test_variants")
    ))$BP
    lo <- min(bp)
    hi <- max(bp)
    r21 <- GenomicRanges::GRanges("chr21", IRanges::IRanges(lo, hi))
    r22 <- GenomicRanges::GRanges("chr22", IRanges::IRanges(lo, hi))
    rBoth <- GenomicRanges::GRanges(
        c("chr21", "chr22"),
        IRanges::IRanges(c(lo, lo), c(hi, hi))
    )

    n21 <- .mr_ncol(qd, r21)
    n22 <- .mr_ncol(qd, r22)
    expect_gt(n21, 0L)
    expect_gt(n22, 0L)
    expect_equal(.mr_ncol(qd, rBoth), n21 + n22)

    gBoth <- .mr_geno(qd, rBoth)
    g21 <- .mr_geno(qd, r21)
    expect_equal(unname(gBoth[, seq_len(n21)]), unname(g21))
    expect_true(all(startsWith(
        colnames(gBoth)[(n21 + 1):(n21 + n22)],
        "chr22:"
    )))
})

test_that("multi-region: single-range extraction is unchanged (regression)", {
    skip_if_not_installed("pgenlibr")
    h <- GenotypeHandle(
        plink2Prefix = file.path(test_data_dir, "test_variants")
    )
    qd <- QtlDataset(
        studyName = "S",
        genotypes = h,
        phenotypes = list(ctx = .mr_makeSE(sampleIds(h)))
    )
    bp <- snpInfo(h)$BP
    r <- GenomicRanges::GRanges("chr21", IRanges::IRanges(min(bp), max(bp)))
    expect_equal(.mr_ncol(qd, r), nrow(snpInfo(h)))
})

# ===========================================================================
# Accessors: genotypeCovariates / phenotypeCovariates
# ===========================================================================

test_that("genotypeCovariates returns the genotype experiment's colData", {
    gc <- matrix(
        rnorm(12 * 2),
        nrow = 12,
        ncol = 2,
        dimnames = list(paste0("s", 1:12), c("pc1", "pc2"))
    )
    qd <- .qr_makeDataset(contexts = "brain", geno_cov = gc)
    # The covariates live on the genotype experiment's colData, one row per
    # panel sample.
    cd <- SummarizedExperiment::colData(pecotmr:::.qtlGenotypeSe(qd))
    expect_equal(colnames(cd), c("pc1", "pc2"))
    expect_equal(rownames(cd), sampleIds(genotypeHandle(qd)))
    expect_identical(
        genotypeCovariates(qd),
        pecotmr:::.qtlColDataMatrix(pecotmr:::.qtlGenotypeSe(qd))
    )
    expect_equal(unname(genotypeCovariates(qd)), unname(gc))
})

test_that("phenotypeCovariates returns per-context colData matrices", {
    qd <- .qr_makeDataset(contexts = c("brain", "liver"))
    out <- phenotypeCovariates(qd, context = c("brain", "liver"))
    expect_equal(names(out), c("brain", "liver"))
    expect_true(is.matrix(out$brain))
    expect_setequal(colnames(out$brain), c("sex", "age"))
    expect_equal(nrow(out$brain), 12L)
    # Single-context request still returns a named list of length 1.
    one <- phenotypeCovariates(qd, context = "liver")
    expect_equal(names(one), "liver")
})

test_that("phenotypeCovariates: requires contexts and rejects unknown ones", {
    qd <- .qr_makeDataset(contexts = "brain")
    expect_error(phenotypeCovariates(qd), "`context` is required")
    expect_error(
        phenotypeCovariates(qd, context = character(0)),
        "`context` is required"
    )
    expect_error(
        phenotypeCovariates(qd, context = "ghost"),
        "Unknown context"
    )
})

# ===========================================================================
# .qtlResolveVariantRegion: region-path cisWindow validation
# ===========================================================================

test_that(".qtlResolveVariantRegion refuses a vector or negative cisWindow", {
    qd <- .qh_makeDataset()
    region <- GenomicRanges::GRanges("chr1", IRanges::IRanges(100, 200))
    expect_error(
        pecotmr:::.qtlResolveVariantRegion(qd, region = region, cisWindow = -5),
        "cisWindow"
    )
    expect_error(
        pecotmr:::.qtlResolveVariantRegion(
            qd,
            region = region,
            cisWindow = c(1, 2)
        ),
        "cisWindow"
    )
})

# ===========================================================================
# .qtlExtractBlock: indel-empty / sample-empty / imiss / xvar / impute paths
# ===========================================================================

test_that(".qtlExtractBlock: no indels from an all-indel panel, empty block", {
    # Every variant a multi-base allele, so the indel filter drops them all.
    qd <- .qh_makeDataset(a1 = rep("AT", 6L))
    local_mocked_bindings(
        .handleDosage = .qh_mockExtractor(),
        .package = "pecotmr"
    )
    blk <- pecotmr:::.qtlExtractBlock(
        qd,
        filter = .qh_filter(keepIndel = FALSE)
    )
    expect_equal(ncol(blk$geno), 0L)
    expect_equal(nrow(blk$geno), 0L)
    expect_equal(blk$variantIds, character(0))
    expect_equal(blk$maf, numeric(0))
})

test_that(".qtlExtractBlock: keepSamples off the panel gives no samples", {
    qd <- .qh_makeDataset()
    # none are panel samples
    qd <- pecotmr:::.qtlRestrictSamples(qd, c("zzz1", "zzz2"))
    local_mocked_bindings(
        .handleDosage = .qh_mockExtractor(),
        .package = "pecotmr"
    )
    blk <- pecotmr:::.qtlExtractBlock(qd)
    expect_equal(nrow(blk$geno), 0L)
    expect_equal(ncol(blk$geno), 6L) # columns retained, samples gone
    expect_equal(blk$sampleIds, character(0))
    expect_true(all(is.na(blk$maf)))
    expect_true(all(is.na(blk$af)))
})

# Extractor returning dosages with NAs: s1 is fully missing (driving the
# per-sample imiss filter), and s2/rs2 carries a single scattered NA that
# survives the filter (exercising the mean-impute loop).
.qh_naExtractor <- function() {
    function(handle, snpIdx, sampleIdx = NULL) {
        ns <- length(sampleIds(handle))
        nv <- nrow(snpInfo(handle))
        set.seed(123L)
        panel <- matrix(
            rbinom(ns * nv, 2, 0.4),
            nrow = ns,
            ncol = nv,
            # The fixture labels variant k "rsk"; a panel's seed keeps no
            # labels, so its columns are named by position.
            dimnames = list(sampleIds(handle), str_c("rs", seq_len(nv)))
        )
        panel["s1", ] <- NA_real_ # fully missing sample -> dropped by imiss
        panel["s2", "rs2"] <- NA_real_ # scattered NA -> kept then mean-imputed
        panel[sampleIdx %||% seq_len(nrow(panel)), snpIdx, drop = FALSE]
    }
}

test_that(".qtlExtractBlock: imissCutoff drops samples, imputes the rest", {
    # s1 (100% NA) dropped; s2 (1 NA) kept then imputed
    qd <- .qh_makeDataset()
    local_mocked_bindings(
        .handleDosage = .qh_naExtractor(),
        .package = "pecotmr"
    )
    blk <- pecotmr:::.qtlExtractBlock(
        qd,
        filter = .qh_filter(imissCutoff = 0.5)
    )
    expect_false("s1" %in% blk$sampleIds)
    expect_true("s2" %in% blk$sampleIds)
    expect_false(anyNA(blk$geno)) # scattered NA was mean-imputed
    expect_equal(nrow(blk$geno), 11L) # 12 samples minus s1
})

# Extractor with one constant (zero-variance) column to drive the xvar filter.
.qh_lowVarExtractor <- function() {
    function(handle, snpIdx, sampleIdx = NULL) {
        ns <- length(sampleIds(handle))
        nv <- nrow(snpInfo(handle))
        set.seed(99L)
        panel <- matrix(
            rbinom(ns * nv, 2, 0.4),
            nrow = ns,
            ncol = nv,
            # The fixture labels variant k "rsk"; a panel's seed keeps no
            # labels, so its columns are named by position.
            dimnames = list(sampleIds(handle), str_c("rs", seq_len(nv)))
        )
        panel[, "rs1"] <- 1L # constant column -> variance 0
        panel[sampleIdx %||% seq_len(nrow(panel)), snpIdx, drop = FALSE]
    }
}

test_that(".qtlExtractBlock: xvarCutoff drops near-constant variants", {
    qd <- .qh_makeDataset()
    local_mocked_bindings(
        .handleDosage = .qh_lowVarExtractor(),
        .package = "pecotmr"
    )
    blk <- pecotmr:::.qtlExtractBlock(
        qd,
        filter = .qh_filter(xvarCutoff = 0.01)
    )
    # constant column dropped on variance
    expect_false("rs1" %in% blk$variantIds)
    expect_true(ncol(blk$geno) >= 1L)
})

# ===========================================================================
# molecularTraits: contexts validation, region overlap filtering, empty-Y
# ===========================================================================

test_that("molecularTraits: requires contexts", {
    qd <- .qr_makeDataset()
    expect_error(molecularTraits(qd), "`context` is required")
    expect_error(
        molecularTraits(qd, context = character(0)),
        "`context` is required"
    )
})

test_that("molecularTraits: unknown context errors", {
    qd <- .qr_makeDataset()
    expect_error(molecularTraits(qd, context = "ghost"), "Unknown context")
})

test_that("a pipeline's window keeps only the overlapping traits", {
    qd <- .qr_makeDataset(contexts = "brain")
    # brain SE: ENSG1 @ chr1:1000-1499, ENSG2 @ chr1:2000-2499.
    region <- GenomicRanges::GRanges("chr1", IRanges::IRanges(900, 1600))
    out <- pecotmr:::.qtlMolecularTraits(
        qd,
        contexts = "brain",
        window = region
    )[["brain"]]
    expect_s4_class(out, "SummarizedExperiment")
    expect_equal(rownames(out), "ENSG1")
})

test_that("an unmatched window under naAction = 'drop' gives an empty SE", {
    qd <- .qr_makeDataset(contexts = "brain")
    # no overlap
    region <- GenomicRanges::GRanges("chr2", IRanges::IRanges(1, 100))
    out <- pecotmr:::.qtlMolecularTraits(
        qd,
        contexts = "brain",
        window = region,
        phenotypeFilter = .qr_pheno(naAction = "drop")
    )[["brain"]]
    expect_s4_class(out, "SummarizedExperiment")
    expect_equal(nrow(out), 0L)
})

# ===========================================================================
# .qtlOutlierKeepMask: degenerate + robustbase-present-failure +
# robustbase-absent
# ===========================================================================

test_that(".qtlOutlierKeepMask keeps all when n or p is 0", {
    expect_equal(
        pecotmr:::.qtlOutlierKeepMask(matrix(numeric(0), 0L, 0L), 1e-3),
        logical(0)
    )
    expect_equal(
        pecotmr:::.qtlOutlierKeepMask(matrix(numeric(0), 5L, 0L), 1e-3),
        rep(TRUE, 5L)
    )
})

test_that(".qtlOutlierKeepMask: a covMcd failure falls back to colMeans/cov", {
    skip_if_not_installed("robustbase")
    local_mocked_bindings(
        covMcd = function(...) stop("forced covMcd failure"),
        .package = "robustbase"
    )
    set.seed(8L)
    Y <- matrix(c(rnorm(29), 60), ncol = 1L)
    expect_message(
        keep <- pecotmr:::.qtlOutlierKeepMask(Y, pvalThreshold = 1e-3),
        "robustbase's MCD estimator failed"
    )
    expect_length(keep, 30L)
    expect_false(keep[[30L]]) # the planted 60 is still flagged
})

# ===========================================================================
# .qtlApplyPhenoOutliers: action=="keep" and the all-kept short-circuit
# ===========================================================================

test_that(".qtlApplyPhenoOutliers: action='keep' returns the SE unchanged", {
    se <- .qr_makeSe(n_samples = 12L)
    out <- pecotmr:::.qtlApplyPhenoOutliers(se, "keep", 1e-3)
    expect_identical(out, se)
})

test_that(".qtlApplyPhenoOutliers: 'drop' on clean data keeps every sample", {
    set.seed(101L)
    traits <- c("ENSG1", "ENSG2")
    n <- 40L
    rng <- GenomicRanges::GRanges(
        "chr1",
        IRanges::IRanges(start = c(1000L, 2000L), width = 500L)
    )
    names(rng) <- traits
    expr <- matrix(
        rnorm(length(traits) * n),
        nrow = length(traits),
        ncol = n,
        dimnames = list(traits, paste0("s", seq_len(n)))
    )
    cd <- S4Vectors::DataFrame(row.names = paste0("s", seq_len(n)))
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(expression = expr),
        rowRanges = rng,
        colData = cd
    )
    # A very strict threshold so clean Gaussian data flags nothing (all kept).
    out <- pecotmr:::.qtlApplyPhenoOutliers(se, "drop", 1e-30)
    expect_equal(ncol(out), n)
})

# ===========================================================================
# .qtlBuildResidualizationDesign: empty-selection skip, rowname restore, NULL
# ===========================================================================

test_that(".qtlBuildResidualizationDesign skips empty-selection contexts", {
    qd <- .qr_makeDataset(contexts = c("brain", "liver"))
    D <- pecotmr:::.qtlBuildResidualizationDesign(
        qd,
        contexts = c("brain", "liver"),
        phenoSelection = list(brain = "age", liver = character(0)),
        genoSelection = character(0),
        includePheno = TRUE,
        includeGeno = FALSE
    )
    expect_equal(ncol(D), 1L)
    expect_setequal(colnames(D), "brain.age")
})

test_that("QtlDataset rejects a context that does not name its samples", {
    # Which samples a context observes is recorded in the sampleMap, and an
    # unnamed SE cannot say. MultiAssayExperiment would silently move such an
    # experiment to `drops` rather than complain, so the constructor catches
    # it first and says why.
    expr <- matrix(rnorm(2 * 6), nrow = 2)
    rng <- GenomicRanges::GRanges(
        "chr1",
        IRanges::IRanges(start = c(1000L, 2000L), width = 500L)
    )
    names(rng) <- c("ENSG1", "ENSG2")
    cd <- S4Vectors::DataFrame(age = 1:6) # no row.names
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(expression = expr),
        rowRanges = rng,
        colData = cd
    )
    expect_error(
        QtlDataset(
            studyName = "s1",
            genotypes = .qr_makeHandle(n_samples = 6L),
            phenotypes = list(brain = se)
        ),
        "has no column names"
    )
})

test_that(".qtlBuildResidualizationDesign: disjoint blocks error", {
    # The genotype file holds s1..s12. Phenotype colData covers s1..s6;
    # genotype covariates cover s7..s12, so no sample carries both and
    # residualizing would be a no-op in disguise.
    gh <- .qr_makeHandle(n_samples = 12L)
    se <- .qr_makeSe(n_samples = 6L)
    gc <- matrix(
        rnorm(6),
        nrow = 6,
        ncol = 1,
        dimnames = list(paste0("s", 7:12), "pc1")
    )
    qd <- QtlDataset(
        studyName = "s1",
        genotypes = .withGenotypeCovariates(gh, gc),
        phenotypes = list(brain = se)
    )
    expect_error(
        pecotmr:::.qtlBuildResidualizationDesign(
            qd,
            contexts = "brain",
            phenoSelection = list(brain = "age"),
            genoSelection = "pc1",
            includePheno = TRUE,
            includeGeno = TRUE
        ),
        "No samples in common"
    )
})

# ===========================================================================
# residualized{Genotypes,Phenotypes}: disjoint sample-set errors
# ===========================================================================

# A dataset whose genotype file holds s1..s24, of which both contexts
# observe s1..s12 and the genotype covariates name s13..s24: every covariate
# row names a sample of the file, but no phenotyped sample has covariates.
.qr_makeDisjointDataset <- function() {
    gc <- matrix(
        rnorm(12 * 2),
        nrow = 12,
        ncol = 2,
        dimnames = list(paste0("s", 13:24), c("pc1", "pc2"))
    )
    QtlDataset(
        studyName = "study1",
        genotypes = .withGenotypeCovariates(
            .qr_makeHandle(n_samples = 24L),
            gc
        ),
        phenotypes = list(
            brain = .qr_makeSe(n_samples = 12L),
            liver = .qr_makeSe(n_samples = 12L)
        )
    )
}

test_that("residualizedGenotypes errors when no sample has both inputs", {
    # Genotypes for several contexts are read on the samples they all have,
    # s1..s12 here, and none of those has covariates. (One context's
    # genotypes are read on every sample of the file, so they always share
    # some with covariates that must name the file's samples.)
    qd <- .qr_makeDisjointDataset()
    local_mocked_bindings(
        .handleDosage = .qr_mockExtractor(n_samples = 24L),
        .package = "pecotmr"
    )
    expect_error(
        residualizedGenotypes(
            qd,
            context = c("brain", "liver"),
            residualizationParam = ResidualizationParam(
                residualizePhenotype = FALSE,
                genotypeCovariates = c("pc1", "pc2")
            )
        ),
        "No samples in common between the genotype matrix"
    )
})

test_that("residualizedPhenotypes errors when no sample has both inputs", {
    qd <- .qr_makeDisjointDataset()
    expect_error(
        residualizedPhenotypes(
            qd,
            context = "brain",
            residualizationParam = ResidualizationParam(
                residualizePhenotype = FALSE,
                genotypeCovariates = c("pc1", "pc2")
            )
        ),
        "no samples shared between phenotype data"
    )
})

test_that("genotypeHandle returns the handle, genotypes a dosage block", {
    # These are different accessors on purpose: genotypes() extracts
    # dosages through the filter stack, genotypeHandle() hands back the
    # GenotypeHandle the dataset was built on -- none for a panel that reads
    # through its own seed, as the example's PLINK1 panel does.
    skip_if_not_installed("PlinkMatrix")
    skip_if_not_installed("pgenlibr")
    h <- GenotypeHandle(
        plink2Prefix = file.path(test_data_dir, "test_variants")
    )
    x <- QtlDataset(
        studyName = "S",
        genotypes = h,
        phenotypes = list(ctx = .mr_makeSE(sampleIds(h)))
    )
    expect_s4_class(genotypeHandle(x), "GenotypeHandle")
    expect_true(is.matrix(genotypes(x)))
    data(qtlDatasetExample, envir = environment())
    expect_null(genotypeHandle(qtlDatasetExample))
    expect_true(is.matrix(genotypes(qtlDatasetExample)))
})


# ===========================================================================
# QtlDataset as a MultiAssayExperiment
#
# The class extends MAE so the multi-assay and tidy surfaces apply directly.
# What needs pinning is the mapping between our concepts and theirs: contexts
# are experiments, the genotype panel is one more experiment, and the sample
# correspondence that used to be implicit is now a sampleMap.
# ===========================================================================

# A dataset whose two contexts observe overlapping but different samples --
# the case a single shared sample list cannot express.
# @noRd
.qm_makeDataset <- function(n_samples = 12L) {
    ids <- paste0("s", seq_len(n_samples))
    brain <- .qr_makeSe(traits = "ENSG1", n_samples = n_samples)
    liver <- .qr_makeSe(traits = "ENSG2", n_samples = n_samples)
    brain <- brain[, seq_len(n_samples - 2L)]
    liver <- liver[, 3:n_samples]
    QtlDataset(
        studyName = "study1",
        genotypes = .withGenotypeCovariates(
            .qr_makeHandle(n_samples = n_samples),
            matrix(
                rnorm(n_samples * 2L),
                nrow = n_samples,
                ncol = 2L,
                dimnames = list(ids, c("pc1", "pc2"))
            )
        ),
        phenotypes = list(brain = brain, liver = liver)
    )
}

test_that("a QtlDataset is a MultiAssayExperiment of contexts plus genotype", {
    qd <- .qm_makeDataset()
    expect_s4_class(qd, "MultiAssayExperiment")
    expect_equal(
        names(MultiAssayExperiment::experiments(qd)),
        c("genotype", "brain", "liver")
    )
    # The genotype experiment is not a context.
    expect_equal(contexts(qd), c("brain", "liver"))
})

test_that("the sampleMap records which samples each context observes", {
    qd <- .qm_makeDataset()
    sm <- MultiAssayExperiment::sampleMap(qd)
    counts <- table(as.character(sm$assay))
    expect_equal(unname(counts[["genotype"]]), 12L)
    expect_equal(unname(counts[["brain"]]), 10L)
    expect_equal(unname(counts[["liver"]]), 10L)
    # colData is the union, so a sample missing from one context still exists.
    expect_equal(nrow(MultiAssayExperiment::colData(qd)), 12L)
})

test_that("the genotype experiment describes variants the way the readers do", {
    qd <- .qm_makeDataset()
    gr <- SummarizedExperiment::rowRanges(pecotmr:::.qtlGenotypeSe(qd))
    si <- snpInfo(.qr_makeHandle())
    expect_equal(length(gr), nrow(si))
    # Spelled with the chr prefix, as extractBlockGenotypes() spells them, so
    # ranges from the two actually overlap rather than silently missing on it.
    expect_true(all(str_detect(
        as.character(GenomicRanges::seqnames(gr)),
        "^chr"
    )))
    # The file's labels name the rows, so no SNP column repeats them.
    expect_equal(colnames(S4Vectors::mcols(gr)), c("A1", "A2"))
    expect_equal(names(gr), si$SNP)
    expect_equal(GenomicRanges::start(gr), as.integer(si$BP))
})

test_that("the dosage assay is delayed and oriented variants x samples", {
    qd <- .qm_makeDataset()
    a <- SummarizedExperiment::assay(pecotmr:::.qtlGenotypeSe(qd), "dosage")
    expect_s4_class(a, "DelayedMatrix")
    handle <- genotypeHandle(qd)
    expect_equal(nrow(a), nrow(snpInfo(handle)))
    expect_equal(ncol(a), length(sampleIds(handle)))
})

test_that("subsetting by sample keeps the class and its own slots", {
    qd <- .qm_makeDataset()
    out <- qd[, paste0("s", 1:5), ]
    expect_s4_class(out, "QtlDataset")
    expect_equal(nrow(MultiAssayExperiment::colData(out)), 5L)
    expect_equal(studyName(out), studyName(qd))
    expect_identical(genotypeHandle(out), genotypeHandle(qd))
})

test_that("subsetting by context keeps the genotype experiment", {
    # Selecting experiments selects among contexts. Dropping the genotype
    # experiment would break validity and silently lose the covariates.
    qd <- .qm_makeDataset()
    # MultiAssayExperiment announces the experiment it drops; here that is
    # `liver`, which is what was asked for.
    expect_warning(out <- qd[,, "brain"], "dropped")
    expect_equal(
        names(MultiAssayExperiment::experiments(out)),
        c("genotype", "brain")
    )
    expect_equal(contexts(out), "brain")
    expect_equal(ncol(genotypeCovariates(out)), 2L)
    expect_true(validObject(out))
})

test_that("subsetting by context also applies feature and sample subscripts", {
    # `x[i, j, k]`: the experiment axis is applied here, then the remaining
    # axes go back through the method with no `k` so the inherited one runs.
    # With no sample subscript, every sample survives.
    qd <- .qm_makeDataset()
    s5 <- str_c("s", 1:5)
    cases <- suppressWarnings(suppressMessages(list(
        `sample and context` = list(out = qd[, s5, "brain"], nSamples = 5L),
        `feature and context` = list(out = qd[1, , "brain"], nSamples = 12L),
        `all three` = list(out = qd[1, s5, "brain"], nSamples = 5L)
    )))
    for (case in names(cases)) {
        out <- cases[[case]]$out
        expect_true(is(out, "QtlDataset"), info = case)
        expect_equal(contexts(out), "brain", info = case)
        expect_equal(
            nrow(MultiAssayExperiment::colData(out)),
            cases[[case]]$nSamples,
            info = case
        )
        expect_true(validObject(out), info = case)
    }
})

test_that("experiment subscripts may be logical or numeric, not just names", {
    qd <- .qm_makeDataset()
    nms <- names(MultiAssayExperiment::experiments(qd))
    expect_equal(nms, c("genotype", "brain", "liver"))
    expect_equal(pecotmr:::.qtlExperimentIndex("brain", nms), 2L)
    expect_equal(
        pecotmr:::.qtlExperimentIndex(c(TRUE, TRUE, FALSE), nms),
        c(1L, 2L)
    )
    expect_equal(pecotmr:::.qtlExperimentIndex(c(1, 2), nms), c(1L, 2L))
})

test_that("a logical experiment subscript recycles over the experiments", {
    # rep(k, length.out =) is what makes a short logical usable at all.
    nms <- c("genotype", "brain", "liver")
    expect_equal(pecotmr:::.qtlExperimentIndex(TRUE, nms), c(1L, 2L, 3L))
    expect_equal(pecotmr:::.qtlExperimentIndex(c(TRUE, FALSE), nms), c(1L, 3L))
})

test_that("subsetting to no context at all is an error", {
    qd <- .qm_makeDataset()
    expect_error(qd[,, "genotype"], "selects no QTL context")
})

test_that("keepSamples narrows the dataset rather than recording a filter", {
    qd <- .qm_makeDataset()
    kept <- pecotmr:::.qtlRestrictSamples(qd, paste0("s", 1:4))
    expect_equal(nrow(MultiAssayExperiment::colData(kept)), 4L)
    # A keep set sharing nothing with the panel is an empty request, not an
    # error -- MultiAssayExperiment rejects a character subscript that matches
    # nothing, so the restriction indexes positionally.
    none <- pecotmr:::.qtlRestrictSamples(qd, c("zzz1", "zzz2"))
    expect_equal(nrow(MultiAssayExperiment::colData(none)), 0L)
})

test_that("a context may not be called 'genotype'", {
    expect_error(
        QtlDataset(
            studyName = "study1",
            genotypes = .qr_makeHandle(),
            phenotypes = list(genotype = .qr_makeSe())
        ),
        "reserved"
    )
})

test_that("replacing the genotype panel moves the assay's seed with it", {
    # The handle lives in one place, the assay's seed, so replacing the
    # genotype panel moves the seed the dosages read through. A seed's handle
    # keeps no variant table to build a panel from, so the replacement is a
    # panel over a whole handle.
    qd <- .qm_makeDataset()
    handle <- .qr_makeHandle()
    # A bundled resource that resolves: building the panel looks beside it
    # for a sketch's .afreq sidecar.
    handle@path <- "pecotmr://extdata/toy_ref"
    out <- pecotmr:::.qtlWithGenotypePanel(
        qd,
        pecotmr:::.genotypeExperiment(handle)
    )
    seedPath <- path(pecotmr:::.ghSeedHandle(
        DelayedArray::seed(SummarizedExperiment::assay(
            pecotmr:::.qtlGenotypeSe(out),
            "dosage"
        ))
    ))
    expect_equal(path(genotypeHandle(out)), "pecotmr://extdata/toy_ref")
    expect_equal(seedPath, "pecotmr://extdata/toy_ref")
})


# Cell counts of the context experiments, for the expected longForm size.
# Defined before the tests that use it: testthat evaluates each test_that()
# as the file is sourced, so a helper below them does not exist yet.
# @noRd
.qmContextCells <- function(qd) {
    exps <- MultiAssayExperiment::experiments(qd)
    total <- 0L
    for (ctx in contexts(qd)) {
        se <- exps[[ctx]]
        total <- total + nrow(se) * ncol(se)
    }
    total
}

test_that("longForm reshapes the contexts and leaves genotypes out", {
    # Genotype dosages are the substrate the contexts are read against, not a
    # measurement, and at variants x samples they would dwarf them.
    qd <- .qm_makeDataset()
    lf <- MultiAssayExperiment::longForm(qd)
    expect_setequal(unique(as.character(lf$assay)), c("brain", "liver"))
    expect_equal(nrow(lf), .qmContextCells(qd))
})

test_that("longForm says nothing about the drop it always makes", {
    # MultiAssayExperiment warns AND messages that it dropped an experiment.
    # Omitting genotypes is this method's documented job, so neither is news.
    qd <- .qm_makeDataset()
    expect_silent(MultiAssayExperiment::longForm(qd))
})

test_that("longForm(genotype = TRUE) reads the dosages in", {
    # MultiAssayExperiment reshapes a delayed assay to zero rows and then
    # errors, so including genotypes means materializing them -- which needs
    # a handle with real data behind it, not the synthetic one.
    skip_if_not_installed("PlinkMatrix")
    data(qtlDatasetExample, envir = environment())
    qd <- qtlDatasetExample
    lf <- MultiAssayExperiment::longForm(qd, genotype = TRUE)
    expect_true(is_in("genotype", unique(as.character(lf$assay))))
    geno <- pecotmr:::.qtlGenotypeSe(qd)
    expect_equal(
        sum(as.character(lf$assay) == "genotype"),
        nrow(geno) * ncol(geno)
    )
})

test_that("longForm leaves the dataset's assay delayed", {
    # Realizing is local to the reshape; the object must not be mutated.
    skip_if_not_installed("PlinkMatrix")
    data(qtlDatasetExample, envir = environment())
    qd <- qtlDatasetExample
    invisible(MultiAssayExperiment::longForm(qd, genotype = TRUE))
    expect_s4_class(
        SummarizedExperiment::assay(pecotmr:::.qtlGenotypeSe(qd), "dosage"),
        "DelayedMatrix"
    )
})

# ===========================================================================
# Genotype panels as the constructor's public input
# ===========================================================================

test_that("QtlDataset accepts a panel built from a GenotypeFile", {
    # GenotypeHandle is internal, so a panel is the only genotype source a
    # user can now build -- the constructor has to take it.
    gh <- .qh_makeHandle()
    panel <- .genotypeExperiment(gh)
    qd <- QtlDataset(
        studyName = "study1",
        genotypes = panel,
        phenotypes = list(brain = .qh_makeSe())
    )
    expect_s4_class(qd, "QtlDataset")
    # The slot keeps the handle either way: it is the seed the dosage assay
    # reads through, not a second copy of the panel, so its variant table
    # keeps only the columns reading needs.
    expect_identical(genotypeHandle(qd), pecotmr:::.readingHandle(gh))
    expect_equal(
        dim(qd),
        dim(.qh_makeDataset(contexts = "brain"))
    )
})

test_that("QtlDataset refuses a panel that has already been subset", {
    # Variant selection indexes the handle's whole snpInfo, so a narrowed
    # panel would leave extraction reading the wrong rows.
    gh <- .qh_makeHandle()
    panel <- .genotypeExperiment(gh)
    expect_error(
        QtlDataset(
            studyName = "study1",
            genotypes = panel[1:3, ],
            phenotypes = list(brain = .qh_makeSe())
        ),
        "subset panel"
    )
})

test_that("QtlDataset still rejects a genotype source it cannot open", {
    expect_error(
        QtlDataset(
            studyName = "study1",
            genotypes = "not a panel",
            phenotypes = list(brain = .qh_makeSe())
        ),
        "must be a GenotypeFile or a genotype panel"
    )
})

test_that("QtlDataset takes a panel built from a GenotypeFile's parts", {
    # The user's route: open the file, then build the panel with
    # SummarizedExperiment(), the genotype covariates as its colData -- as a
    # context's covariates are its experiment's.
    skip_if_not_installed("PlinkMatrix")
    gf <- GenotypeFile(
        system.file("extdata", "toy_ref.bed", package = "pecotmr")
    )
    pcs <- S4Vectors::DataFrame(
        PC1 = seq_len(ncol(gf)) / 10,
        row.names = colnames(gf)
    )
    panel <- SummarizedExperiment::SummarizedExperiment(
        assays = list(dosage = DelayedArray::DelayedArray(gf)),
        rowRanges = SummarizedExperiment::rowRanges(gf),
        colData = pcs
    )
    se <- .qh_makeSe(chr = "chr22", starts = c(14600000L, 14900000L))
    colnames(se) <- head(colnames(gf), 12)
    qd <- QtlDataset("study1", genotypes = panel, phenotypes = list(brain = se))
    expect_equal(unname(genotypeCovariates(qd)[colnames(gf), "PC1"]), pcs$PC1)
    # The panel's metadata was the caller's to give, so the record of its
    # source is read off its seed.
    expect_identical(
        S4Vectors::metadata(pecotmr:::.qtlGenotypeSe(qd))$genotypeSource,
        pecotmr:::.gfSourceRecord(gf)
    )
    # The GenotypeFile itself is the panel without covariates.
    bare <- QtlDataset("study1", genotypes = gf, phenotypes = list(brain = se))
    expect_equal(ncol(genotypeCovariates(bare)), 0L)
    expect_identical(dim(bare), dim(qd))
})

test_that("QtlDataset refuses a panel whose samples were renamed", {
    # The dosages read the file's samples in the file's order, so a panel
    # whose colnames no longer name them would pair one sample's phenotypes
    # with another's genotypes. colData<- renames rather than matches.
    panel <- .genotypeExperiment(.qh_makeHandle())
    reordered <- panel
    SummarizedExperiment::colData(reordered) <- S4Vectors::DataFrame(
        pc1 = rnorm(12),
        row.names = rev(colnames(panel))
    )
    renamed <- panel
    colnames(renamed) <- paste0("x", 1:12)
    unnamed <- panel
    colnames(unnamed) <- NULL
    expected <- c(
        "in another order than its genotype files hold them",
        "by other ids than its genotype files hold",
        "has no sample names"
    )
    walk2(
        list(reordered, renamed, unnamed),
        expected,
        function(genotypes, msg) {
            expect_error(
                QtlDataset(
                    "study1",
                    genotypes = genotypes,
                    phenotypes = list(brain = .qh_makeSe())
                ),
                msg
            )
        }
    )
})

test_that("QtlDataset refuses a stochastic sketch however it is built", {
    # A hand-built panel carries no metadata, so the sketch is recognised
    # from its sidecar, as the panel a GenotypeFile opens is.
    skip_if_not_installed("pgenlibr")
    sketch <- GenotypeFile(test_path(
        "test_data",
        "test_harmonize_regions.pgen"
    ))
    panel <- SummarizedExperiment::SummarizedExperiment(
        assays = list(dosage = DelayedArray::DelayedArray(sketch)),
        rowRanges = SummarizedExperiment::rowRanges(sketch)
    )
    walk(list(sketch, panel), function(genotypes) {
        expect_error(
            QtlDataset(
                "study1",
                genotypes = genotypes,
                phenotypes = list(brain = .qh_makeSe())
            ),
            "is a stochastic LD sketch"
        )
    })
})


# ===========================================================================
# Validity and guard branches
#
# Every construction elsewhere in this file builds a VALID object, so the
# message-returning arms of the checks and the two sample-intersection
# guards were never executed.
# ===========================================================================

test_that("the phenotype-list check rejects duplicated context names", {
    se <- .qh_makeSe()
    errs <- pecotmr:::.qtlCheckPhenotypeList(list(brain = se, brain = se))
    expect_true(any(str_detect(
        errs,
        "context names in 'phenotypes' must be unique"
    )))
})

test_that("the phenotype check reports a missing genotype experiment", {
    # Reached with a bare MultiAssayExperiment: a QtlDataset that had lost the
    # genotype experiment would fail MAE's own validity first.
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(brain = .qh_makeSe())
    )
    expect_equal(
        pecotmr:::.qtlValidatePhenotypes(mae),
        "experiment 'genotype' is missing"
    )
})

test_that("the phenotype check reports an empty context set", {
    qd <- .qh_makeDataset()
    gse <- MultiAssayExperiment::experiments(qd)[["genotype"]]
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(genotype = gse)
    )
    expect_equal(
        pecotmr:::.qtlValidatePhenotypes(mae),
        "'phenotypes' must not be empty"
    )
})

test_that("aligning genotypes and covariates errors with no shared samples", {
    G <- matrix(0, 2L, 2L, dimnames = list(c("a", "b"), c("v1", "v2")))
    C <- matrix(0, 2L, 1L, dimnames = list(c("x", "y"), "pc1"))
    expect_error(
        pecotmr:::.qtlAlignGC(G, C, contexts = "brain"),
        "No samples in common between the genotype matrix"
    )
    # ...and a NULL covariate matrix is a no-op rather than an error.
    expect_equal(pecotmr:::.qtlAlignGC(G, NULL, "brain"), list(G = G, C = NULL))
})

test_that("residualizing a context errors when covariates share no samples", {
    se <- .qh_makeSe()
    C <- matrix(
        0,
        2L,
        1L,
        dimnames = list(c("nobody1", "nobody2"), "pc1")
    )
    expect_error(
        pecotmr:::.qtlResidualizeContextPheno(
            se,
            C,
            ctx = "brain",
            outlierAction = "none",
            outlierPvalThreshold = 1,
            scaleResiduals = FALSE
        ),
        "context 'brain': no samples shared"
    )
})


test_that("trait-position validation skips a context whose ranges misalign", {
    # rowRanges and rownames disagreeing means the context cannot be compared
    # against the others; it is skipped rather than reported as a conflict.
    mkSe <- function(traits) {
        SummarizedExperiment::SummarizedExperiment(
            assays = list(
                x = matrix(
                    0,
                    length(traits),
                    2L,
                    dimnames = list(traits, c("s1", "s2"))
                )
            )
        )
    }
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments = list(
            brain = mkSe(c("t1", "t2")),
            liver = mkSe(c("t1", "t2"))
        )
    )
    expect_equal(pecotmr:::.qtlValidateTraitPositions(mae), character(0))
})

test_that("aligning covariates with nothing to align returns NULL", {
    expect_null(pecotmr:::.qtlAlignCovariates(list(), NULL))
})

test_that("outlier detection reports a singular trait covariance once", {
    skip_if_not_installed("robustbase")
    # robustbase::covMcd() warns, in its own words, that the samples lie
    # on a line; that warning is the one signal, so pecotmr adds none.
    Y <- cbind(a = c(1, 2, 3, 4), b = c(2, 4, 6, 8))
    expect_warning(
        expect_no_message(
            keep <- pecotmr:::.qtlOutlierKeepMask(Y, pvalThreshold = 0.05)
        ),
        "covariance matrix of the data is singular"
    )
    expect_length(keep, 4L)
})

test_that("a non-robust fallback announces its own singular covariance", {
    skip_if_not_installed("robustbase")
    # With no MCD there is no robustbase warning, so pecotmr says both what
    # it fell back to and that it took a pseudo-inverse.
    local_mocked_bindings(
        covMcd = function(...) stop("forced covMcd failure"),
        .package = "robustbase"
    )
    Y <- cbind(a = c(1, 2, 3, 4), b = c(2, 4, 6, 8))
    msgs <- capture_messages(
        pecotmr:::.qtlOutlierKeepMask(Y, pvalThreshold = 0.05)
    )
    expect_true(any(str_detect(msgs, "MCD estimator failed")))
    expect_true(any(str_detect(msgs, "pseudo-inverse")))
})

test_that("CovMcdOptions refuses the data and the RNG seed", {
    expect_error(CovMcdOptions(x = matrix(0)), "the trait matrix")
    expect_error(CovMcdOptions(seed = 1), "pecotmr's own RNG handling")
    expect_error(CovMcdOptions(nosuch = 1), "unknown argument")
    expect_equal(CovMcdOptions(alpha = 0.75)$alpha, 0.75)
})

test_that(".qtlOutlierKeepMask forwards outlierArgs to robustbase::covMcd", {
    skip_if_not_installed("robustbase")
    seen <- NULL
    real <- robustbase::covMcd
    set.seed(3)
    Y <- matrix(rnorm(60 * 2), 60, 2)
    with_mocked_bindings(
        pecotmr:::.qtlOutlierKeepMask(
            Y,
            pvalThreshold = 1e-3,
            outlierArgs = CovMcdOptions(alpha = 0.9)
        ),
        covMcd = function(...) {
            seen <<- list(...)
            real(...)
        },
        .package = "robustbase"
    )
    expect_equal(seen$alpha, 0.9)
})

test_that("the three filter bundles are separate on purpose", {
    # imissCutoff genuinely differs: it resolves to 0 on the genotype path
    # (admit no missingness) and 1 on the panel path (filter nothing, so the
    # allele-frequency sidecar can be read instead of materializing dosage).
    expect_equal(
        pecotmr:::.qtlResolveFilter(GenotypeFilterParam())$imissCutoff,
        0
    )
    expect_equal(PanelFilterParam()$imissCutoff, 1)
})

test_that("an unset genotype filter field is absent, not NULL", {
    # The bundle reports only what was set; a run resolves an unset field to
    # its default (.qtlResolveFilter()).
    expect_length(GenotypeFilterParam(), 0L)
    expect_equal(names(GenotypeFilterParam(mafCutoff = 0)), "mafCutoff")
    # A set zero is reported; an unset field is not.
    expect_equal(GenotypeFilterParam(mafCutoff = 0)$mafCutoff, 0)
    expect_null(GenotypeFilterParam()$mafCutoff)
})

test_that("every GenotypeFilterParam field is one a run resolves", {
    expect_setequal(
        names(formals(GenotypeFilterParam)),
        names(pecotmr:::.qtlResolveFilter(GenotypeFilterParam()))
    )
})

test_that("each bundle carries only fields its consumers read", {
    expect_setequal(
        names(PanelFilterParam()),
        c("mafCutoff", "macCutoff", "imissCutoff")
    )
    # slotNames, not names: nCutoff is unset (NULL) by default.
    expect_setequal(
        methods::slotNames("SumstatsFilterParam"),
        c("removeIndels", "removeStrandAmbiguous", "infoCutoff", "nCutoff")
    )
})

test_that("a field belonging to another bundle is refused", {
    # The whole point of three constructors: a sumstats-row option passed to
    # the genotype filter would be silently ignored if they were one.
    expect_error(GenotypeFilterParam(removeIndels = TRUE), "unused argument")
    expect_error(PanelFilterParam(xvarCutoff = 0.1), "unused argument")
    expect_error(SumstatsFilterParam(mafCutoff = 0.01), "unused argument")
})

test_that("all three are MethodParams and read like a list", {
    bundles <- list(
        GenotypeFilterParam(),
        PanelFilterParam(),
        SumstatsFilterParam()
    )
    for (a in bundles) {
        expect_s4_class(a, "MethodParam")
        # A settings record is NOT an engine argument bag: the two families
        # are disjoint, which is what lets .assertMethodParam() reject one where
        # the other was wanted.
        expect_false(is(a, "MethodOptions"))
        expect_type(as.list(a), "list")
    }
})


test_that("a stochastic LD sketch is refused as a study's genotypes", {
    skip_if_not_installed("pgenlibr")
    sketch <- .openPanel(
        test_path("test_data", "test_harmonize_regions.pgen")
    )
    expect_error(
        pecotmr:::.qtlCheckRealGenotypes(pecotmr:::.ldRefHandle(sketch)),
        "is a stochastic LD sketch"
    )
    real <- .openPanel(test_path("test_data", "test_variants.pgen"))
    expect_null(pecotmr:::.qtlCheckRealGenotypes(pecotmr:::.ldRefHandle(real)))
})

test_that("a QtlDataset reads genotypes held in memory as from a file", {
    # The genotype experiment is read through its own rows and assay, not a
    # handle, so a panel from any backend -- here one held in memory -- gives
    # the same blocks as the file it was read from.
    skip_if_not_installed("PlinkMatrix")
    data(qtlDatasetExample, envir = environment())
    disk <- pecotmr:::.qtlGenotypeSe(qtlDatasetExample)
    mem <- SummarizedExperiment::SummarizedExperiment(
        assays = list(
            dosage = as.matrix(SummarizedExperiment::assay(disk, "dosage"))
        ),
        rowRanges = SummarizedExperiment::rowRanges(disk),
        colData = SummarizedExperiment::colData(disk)
    )
    qd <- QtlDataset(
        studyName = studyName(qtlDatasetExample),
        genotypes = mem,
        phenotypes = pecotmr:::.qtlPhenotypeList(qtlDatasetExample)
    )
    expect_null(genotypeHandle(qd))
    region <- SummarizedExperiment::rowRanges(disk)[1:30]
    expect_equal(
        genotypes(qd[region, , ]),
        genotypes(qtlDatasetExample[region, , ])
    )
    out <- capture.output(show(qd))
    expect_true(any(grepl("held in memory", out)))
})

# ===========================================================================
# PhenotypeFilterParam: the run's phenotype QC
# ===========================================================================

test_that("PhenotypeFilterParam: unset fields take each pipeline's default", {
    p <- PhenotypeFilterParam()
    expect_length(p, 0L)
    fm <- pecotmr:::.fmResolvePhenotypeFilter(p)
    expect_equal(fm$naAction, "drop")
    expect_equal(fm$outlierAction, "keep")
    expect_equal(fm$outlierPvalThreshold, 1e-3)
    expect_s4_class(fm$outlierArgs, "MethodOptions")
    # colocboost takes missing phenotypes as they are.
    expect_equal(pecotmr:::.cbResolvePhenotypeFilter(p)$naAction, "keep")
    tw <- pecotmr:::.twasResolvePhenotypeFilter(
        PhenotypeFilterParam(naAction = "impute", outlierPvalThreshold = 0.01)
    )
    expect_equal(tw$naAction, "impute")
    expect_equal(tw$outlierPvalThreshold, 0.01)
})

test_that("PhenotypeFilterParam: a fit that cannot take NAs refuses 'keep'", {
    keep <- PhenotypeFilterParam(naAction = "keep")
    expect_error(
        pecotmr:::.fmResolvePhenotypeFilter(keep),
        "fineMappingPipeline: naAction = \"keep\" is not available"
    )
    expect_error(
        pecotmr:::.twasResolvePhenotypeFilter(keep),
        "twasWeightsPipeline: .*Use \"drop\" or \"impute\""
    )
    expect_equal(pecotmr:::.cbResolvePhenotypeFilter(keep)$naAction, "keep")
})

test_that("PhenotypeFilterParam: a bad value is named where it is set", {
    expect_error(PhenotypeFilterParam(naAction = "zap"), "naAction")
    expect_error(PhenotypeFilterParam(outlierAction = "zap"), "outlierAction")
    expect_error(
        PhenotypeFilterParam(outlierPvalThreshold = 2),
        "outlierPvalThreshold"
    )
    expect_error(PhenotypeFilterParam(outlierArgs = list()), "outlierArgs")
    # A record built for another engine means nothing to the detector.
    expect_error(
        PhenotypeFilterParam(outlierArgs = GlmnetOptions()),
        "must be built with CovMcdOptions\\(\\) \\(got a record for glmnet"
    )
    expect_s4_class(
        PhenotypeFilterParam(outlierArgs = CovMcdOptions(alpha = 0.9)),
        "PhenotypeFilterParam"
    )
    expect_error(
        pecotmr:::.fmResolvePhenotypeFilter(GenotypeFilterParam()),
        "PhenotypeFilterParam"
    )
})

test_that("molecularTraits / residualizedPhenotypes: lists for one context", {
    qd <- .qr_makeDataset(contexts = "brain")
    mt <- molecularTraits(qd, context = "brain")
    expect_type(mt, "list")
    expect_named(mt, "brain")
    expect_s4_class(mt[["brain"]], "SummarizedExperiment")
    rp <- residualizedPhenotypes(qd, context = "brain")
    expect_named(rp, "brain")
    expect_true(is.matrix(rp[["brain"]]))
})

# ===========================================================================
# .qtlResidualizeQr
# ===========================================================================

test_that("a constant genotype column comes back as zeros, not NaN", {
    # `.qtlResidualizeQr()` treats anything below sqrt(.Machine$double.eps) as
    # constant: lm.fit residuals of a constant column are ~1e-16 rather than
    # 0, and dividing the (also tiny) residuals by that amplifies roundoff to
    # unit scale. The column is zeroed instead, and .dropZeroVariance()
    # removes it downstream.
    Y <- cbind(a = c(1, 2, 3, 4), b = c(2, 2, 2, 2))
    out <- pecotmr:::.qtlResidualizeQr(Y, NULL, scaleResiduals = TRUE)
    expect_equal(unname(out[, "b"]), rep(0, 4))
    expect_equal(sd(out[, "a"]), 1)
    expect_false(anyNA(out))
})

# ===========================================================================
# The molecular type each context records
# ===========================================================================

test_that("QtlDataset records each context's molecular type", {
    build <- function(dataType) {
        gh <- .qh_makeHandle(n_samples = 12L)
        QtlDataset(
            studyName = "study1",
            genotypes = gh,
            phenotypes = list(
                brain = .qh_makeSe(n_samples = 12L),
                liver = .qh_makeSe(n_samples = 12L)
            ),
            dataType = dataType
        )
    }
    # None recorded.
    expect_equal(
        dataType(.qh_makeDataset()),
        c(brain = NA_character_, liver = NA_character_)
    )
    expect_equal(dataType(build(NULL)), dataType(.qh_makeDataset()))
    # One for all, by context, or for some.
    expect_equal(
        dataType(build("expression")),
        c(brain = "expression", liver = "expression")
    )
    expect_equal(
        dataType(build(c(liver = "splicing", brain = "expression"))),
        c(brain = "expression", liver = "splicing")
    )
    expect_equal(
        dataType(build(c(liver = "splicing"))),
        c(brain = NA_character_, liver = "splicing")
    )
    # What it records survives the subsetting that narrows a dataset.
    typed <- build(c(brain = "expression", liver = "splicing"))
    expect_equal(dataType(typed[, seq_len(6L), ]), dataType(typed))
    expect_equal(
        dataType(suppressWarnings(typed[,, "liver"])),
        c(liver = "splicing")
    )
    # A context's own record stands unless the constructor is given another.
    se <- S4Vectors::`metadata<-`(
        .qh_makeSe(n_samples = 12L),
        value = list(dataType = "methylation", other = 1)
    )
    own <- QtlDataset(
        studyName = "study1",
        genotypes = .qh_makeHandle(n_samples = 12L),
        phenotypes = list(brain = se)
    )
    expect_equal(dataType(own), c(brain = "methylation"))
    over <- QtlDataset(
        studyName = "study1",
        genotypes = .qh_makeHandle(n_samples = 12L),
        phenotypes = list(brain = se),
        dataType = "expression"
    )
    expect_equal(dataType(over), c(brain = "expression"))
    expect_equal(
        S4Vectors::metadata(MultiAssayExperiment::experiments(over)[[
            "brain"
        ]])$other,
        1
    )
    # Refused: not one per context, a context it does not have, not text.
    expect_error(build(c("a", "b", "c")), "has 3 values for 2 context")
    expect_error(build(c(lung = "a")), "names no such context: lung")
    expect_error(build(1), "dataType")
})

# ===========================================================================
# The genome build a dataset records
# ===========================================================================

test_that("QtlDataset records its genome build in every experiment", {
    build <- function(genome, liver = .qh_makeSe(n_samples = 12L)) {
        QtlDataset(
            studyName = "study1",
            genotypes = .qh_makeHandle(n_samples = 12L),
            phenotypes = list(
                brain = .qh_makeSe(n_samples = 12L),
                liver = liver
            ),
            genome = genome
        )
    }
    builds <- function(x) {
        map(as.list(MultiAssayExperiment::experiments(x)), function(se) {
            unique(unname(GenomeInfoDb::genome(se)))
        })
    }
    # None by default; given, every experiment names it, the genotypes too.
    expect_true(all(is.na(unlist(builds(.qh_makeDataset())))))
    hg38 <- build("hg38")
    expect_setequal(names(builds(hg38)), c("genotype", "brain", "liver"))
    expect_true(all(unlist(builds(hg38)) == "hg38"))
    expect_identical(pecotmr:::.namedBuilds(hg38), "hg38")
    # It survives the subsetting that narrows a dataset.
    expect_identical(pecotmr:::.namedBuilds(hg38[, seq_len(6L), ]), "hg38")
    expect_identical(
        pecotmr:::.namedBuilds(suppressWarnings(hg38[,, "liver"])),
        "hg38"
    )
    # A build the inputs already name is kept, and naming it again is fine.
    liver <- GenomeInfoDb::`genome<-`(
        .qh_makeSe(n_samples = 12L),
        value = "hg38"
    )
    expect_identical(pecotmr:::.namedBuilds(build(NULL, liver)), "hg38")
    expect_identical(pecotmr:::.namedBuilds(build("hg38", liver)), "hg38")
    # Refused: another build than the inputs', or not one string.
    expect_error(build("hg19", liver), "the inputs name hg38")
    expect_error(build(c("hg19", "hg38")), "genome")
    expect_error(build(""), "genome")
    expect_error(build(NA_character_), "genome")
})
