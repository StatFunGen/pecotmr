# GenotypeFile: genotype files opened, not read, and the parts of a genotype
# panel built from them with SummarizedExperiment().

.gfToyBed <- system.file("extdata", "toy_ref.bed", package = "pecotmr")
.gfSketchStem <- file.path(
    system.file("extdata", "ld_reference", "chr22", package = "pecotmr"),
    "protocol_example.LD.chr22"
)
# A per-chromosome PLINK1 set, given as a named vector.
.gfChromSet <- c(
    "21" = test_path("test_data", "test_variants.bed"),
    "22" = test_path("test_data", "test_variants_chr22.bed")
)

# The panel a user builds from a GenotypeFile's parts, with no metadata and
# no covariates. (colData is left out, not NULL: SummarizedExperiment()
# names the samples from the assay only when it is missing.)
.gfHandBuilt <- function(gf) {
    SummarizedExperiment::SummarizedExperiment(
        assays = list(dosage = DelayedArray::DelayedArray(gf)),
        rowRanges = SummarizedExperiment::rowRanges(gf)
    )
}

# The panel built from `gf`'s parts finds the record of `gf`'s source on its
# dosage seed.
.gfExpectSeedRecord <- function(gf) {
    expect_identical(
        pecotmr:::.ldRefSource(.gfHandBuilt(gf)),
        pecotmr:::.gfSourceRecord(gf)
    )
}

test_that("a GenotypeFile hands back the parts of a genotype panel", {
    skip_if_not_installed("PlinkMatrix")
    gf <- GenotypeFile(.gfToyBed)
    panel <- .openPanel(.gfToyBed)
    expect_s4_class(gf, "GenotypeFile")
    expect_s4_class(gf, "BiocFile")
    expect_identical(dim(gf), dim(panel))
    expect_identical(colnames(gf), colnames(panel))
    expect_identical(rownames(gf), rownames(panel))
    expect_identical(fileFormat(gf), "plink1")
    expect_identical(path(gf), str_remove(normalizePath(.gfToyBed), "\\.bed$"))
    dosage <- DelayedArray::DelayedArray(gf)
    expect_s4_class(dosage, "DelayedMatrix")
    # Named by sample, not by variant: the panel's rowRanges name its rows.
    expect_identical(dimnames(dosage), list(NULL, colnames(gf)))
    gr <- SummarizedExperiment::rowRanges(gf)
    expect_true(all(is_in(c("A1", "A2"), colnames(S4Vectors::mcols(gr)))))
    # The panel built from the parts reads the dosages the panel pecotmr
    # builds does.
    built <- .gfHandBuilt(gf)
    expect_identical(
        as.matrix(SummarizedExperiment::assay(built, "dosage")[1:20, 1:10]),
        as.matrix(SummarizedExperiment::assay(panel, "dosage")[1:20, 1:10])
    )
    expect_identical(
        SummarizedExperiment::rowRanges(built),
        SummarizedExperiment::rowRanges(panel)
    )
})

test_that("a GenotypeFile is named by one source", {
    expect_error(GenotypeFile(), "Exactly one of `path`")
    expect_error(
        GenotypeFile("x.bed", plink1Prefix = "x"),
        "Give `path` or a keyword source, not both.*`plink1Prefix`"
    )
    expect_error(GenotypeFile(plink1Prefx = "x"), "unused argument")
})

test_that("a GenotypeFile names its format and its dosages' rows", {
    skip_if_not_installed("PlinkMatrix")
    gf <- GenotypeFile(.gfToyBed)
    expect_error(
        methods::validObject(`slot<-`(gf, "format", value = "bcf")),
        "format must be one of"
    )
    expect_error(
        methods::validObject(
            `slot<-`(gf, "variants", value = gf@variants[1:3])
        ),
        "one row per variant"
    )
})

test_that("a GenotypeFile shows its source, size and projection", {
    skip_if_not_installed("PlinkMatrix")
    skip_if_not_installed("pgenlibr")
    expect_output(
        show(GenotypeFile(.gfToyBed)),
        "GenotypeFile: plink1 @ .*toy_ref.*17,421 variants x 165 samples"
    )
    sketch <- GenotypeFile(plink2Prefix = .gfSketchStem)
    expect_output(show(sketch), "a stochastic LD sketch of 60 real samples")
    set <- GenotypeFile(genoMeta = .gfChromSet)
    expect_output(show(set), "one file per chromosome: 2")
})

test_that("a panel built from a GenotypeFile's parts is a whole panel", {
    skip_if_not_installed("PlinkMatrix")
    skip_if_not_installed("pgenlibr")
    # Its metadata is the caller's, so its source is read off its seed, and a
    # stochastic sketch is recognised from its sidecar when it is opened as
    # an LD reference: the three standard parts make a complete panel.
    gf <- GenotypeFile(.gfToyBed)
    built <- .gfHandBuilt(gf)
    expect_null(S4Vectors::metadata(built)$genotypeSource)
    expect_identical(
        pecotmr:::.ldRefSource(built),
        pecotmr:::.gfSourceRecord(gf)
    )
    sketch <- GenotypeFile(plink2Prefix = .gfSketchStem)
    ref <- pecotmr:::.asLdRef(.gfHandBuilt(sketch))
    expect_true(pecotmr:::.ldRefIsProjection(ref))
    expect_identical(pecotmr:::.ldRefRealNSamples(ref), 60L)
    expect_identical(
        S4Vectors::metadata(ref)$genotypeSource,
        pecotmr:::.gfSourceRecord(sketch)
    )
})

test_that("a panel built from any backend's parts names its files", {
    skip_if_not_installed("PlinkMatrix")
    skip_if_not_installed("VariantAnnotation")
    skip_if_not_installed("GDSArray")
    # A VCF's or a GDS file's seed names its file as a PLINK1 stem's does. A
    # per-chromosome set's dosages are its files' seeds bound in turn, named
    # by sample only as one file's are, so each file's block of rows names
    # that file and its chromosomes.
    set <- GenotypeFile(genoMeta = .gfChromSet)
    expect_identical(
        dimnames(DelayedArray::DelayedArray(set)),
        list(NULL, colnames(set))
    )
    walk(
        list(
            GenotypeFile(test_path("test_data", "test_variants.vcf.gz")),
            GenotypeFile(test_path("test_data", "test_variants.gds")),
            set
        ),
        .gfExpectSeedRecord
    )
})

test_that("a GenotypeFile is an LD reference as it stands", {
    skip_if_not_installed("PlinkMatrix")
    gf <- GenotypeFile(.gfToyBed)
    panel <- .openPanel(.gfToyBed)
    expect_identical(
        computeLd(gf, snpIdx = 1:5),
        computeLd(panel, snpIdx = 1:5)
    )
    gr <- SummarizedExperiment::rowRanges(panel)[1:3]
    S4Vectors::mcols(gr) <- S4Vectors::DataFrame(
        SNP = names(gr),
        A1 = gr$A1,
        A2 = gr$A2,
        Z = c(1, -1, 2),
        N = 1000L
    )
    ss <- GwasSumStats(
        studyName = "t1",
        entry = list(gr),
        genome = "hg19",
        ldReference = gf
    )
    stored <- ldReference(ss)[[1L]]
    expect_s4_class(stored, "RangedSummarizedExperiment")
    expect_identical(dim(stored), dim(gf))
    expect_identical(
        pecotmr:::.ldRefSource(stored),
        pecotmr:::.gfSourceRecord(gf)
    )
})
