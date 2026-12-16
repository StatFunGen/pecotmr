# =============================================================================
# GenotypeFile -- genotype files opened, not read
# -----------------------------------------------------------------------------
# The public way to open genotypes. A GenotypeFile lists a file's variants
# and samples and holds a DelayedArray over its dosages, which reads the
# file only when something touches it; the usual generics hand back the parts
# a genotype panel (a RangedSummarizedExperiment) is built from, so the
# caller builds one with SummarizedExperiment() and gives it whatever colData
# it needs -- a QTL study's genotype covariates -- as it does each context's
# phenotypes. Where the genotypes come from, and a stochastic sketch's real
# sample count, are kept here too; a panel built from the parts finds the
# first on its dosage seed and the second in the sketch's sidecar
# (.withPanelRecords()).
# =============================================================================

#' @include AllGenerics.R
NULL

#' Genotype Files
#'
#' @description A reference to genotype data on disk, in its own format (VCF,
#'   PLINK1, PLINK2, GDS or BGEN), opened but not read: its variants and
#'   samples are listed, and its dosages are read only when something
#'   touches them. A \code{GenotypeFile} holds the parts a genotype panel is
#'   built from, which the usual generics return:
#'   \describe{
#'     \item{\code{DelayedArray(x)}}{the dosages, a \code{DelayedArray} of
#'       variants x samples whose columns are named by sample;}
#'     \item{\code{rowRanges(x)}}{the variants, one width-1 range each, in the
#'       dosages' row order, with the allele each dosage counts as \code{A1}
#'       and the other as \code{A2} (and, for a stochastic LD sketch, each
#'       variant's A1 frequency as \code{AF});}
#'     \item{\code{colnames(x)}}{the sample ids;}
#'     \item{\code{path(x)}, \code{fileFormat(x)}}{the file read -- a PLINK
#'       fileset's stem, or a per-chromosome set's meta file -- and its
#'       format.}
#'   }
#'   A panel is built from them with
#'   \code{SummarizedExperiment::SummarizedExperiment()}, as each context's
#'   phenotypes are, and its \code{colData} carries whatever is known of the
#'   samples, such as a QTL study's genotype covariates (see
#'   \code{\link{QtlDataset}}). The dosages and the variants must come from
#'   the same \code{GenotypeFile}: \code{SummarizedExperiment()} checks
#'   that their lengths agree, not that each row's variant is the one its
#'   dosages count.
#'
#'   A \code{GenotypeFile} is also an LD reference as it stands: pass it as
#'   the \code{ldReference} of any function that takes one, or to
#'   \code{\link{computeLd}}.
#'
#'   A panel that is not one self-describing file is named by keyword
#'   instead of by \code{path}: pass \code{plink1Prefix} or
#'   \code{plink2Prefix} for a triplet stem, \code{bed}/\code{bim}/\code{fam}
#'   or \code{pgen}/\code{pvar}/\code{psam} for explicit triplet paths,
#'   \code{genoMeta} for a one-file-per-chromosome panel (optionally narrowed
#'   with \code{chroms}), or \code{ldMeta} plus \code{block} to resolve a
#'   block out of an LD-meta table. Exactly one source may be given.
#' @param path Character, path to a single self-describing genotype file
#'   (\code{.vcf.gz}, \code{.vcf.bgz}, \code{.gds} or \code{.bgen}) or a
#'   PLINK1 \code{.bed}. Omit it when naming the panel by one of the keyword
#'   sources described above.
#'
#'   A VCF must be bgzip-compressed with its tabix index (\code{.tbi}) beside
#'   it, through which its records are read a block at a time; a BCF cannot
#'   be read. Its dosage is its FORMAT/DS when the header declares one, else
#'   the copies of the ALT allele in each GT call, a call with a missing
#'   allele being missing.
#'
#'   A GDS file is SNPRelate's, whose genotype codes count the first of each
#'   SNP's two alleles (A1), or SeqArray's, read like a VCF: its FORMAT/DS
#'   when it stores one, else its genotype calls.
#'
#'   A BGEN file of any layout (BGEN 1.1, 1.2 or 1.3), phased or unphased
#'   and of any ploidy, needs its \code{.bgi} index beside it and its sample
#'   ids in the file or in a \code{.sample} file beside it. Its dosage is the
#'   expected count of A1, from 0 to the sample's ploidy.
#'
#'   A PLINK1 fileset, a \code{.bed} with its \code{.bim} and \code{.fam}
#'   beside it, is read through the PlinkMatrix package: its dosage counts
#'   each variant's A1 allele, the \code{.bim}'s fifth column, a missing
#'   call being missing. Its samples are named by the \code{.fam}'s
#'   individual ids.
#'
#'   In a VCF, a SeqArray GDS or a BGEN file, A2 is each record's first (REF)
#'   allele, and a record with more than one other allele is read, with a
#'   warning, as one variant per other allele, each counting its own.
#' @param format Character, one of "vcf", "plink1", "plink2", "gds", "bgen".
#'   If NULL, inferred from the file extension.
#' @param plink1Prefix,plink2Prefix Character. Stem of a plink1
#'   (\code{.bed}/\code{.bim}/\code{.fam}) or plink2
#'   (\code{.pgen}/\code{.pvar}/\code{.psam}) triplet, without the extension.
#' @param bed,bim,fam Character. Explicit paths to the three files of a plink1
#'   triplet, when they do not share a stem.
#' @param pgen,pvar,psam Character. Explicit paths to the three files of a
#'   plink2 triplet, when they do not share a stem.
#' @param ldMeta Path to an LD-meta TSV (columns \code{chrom}, \code{start},
#'   \code{end}, \code{path}). Requires \code{block}: the row covering it is
#'   resolved and the file it names is read with the matching backend.
#' @param block The \code{GRanges} window whose LD block to read out of
#'   \code{ldMeta}. It chooses a file rather than filtering records: the
#'   panel is the whole LD block that covers it.
#' @param genoMeta One-file-per-chromosome specification: a path to a
#'   \code{#chr,path} meta file, or a named character vector (names =
#'   chromosomes, values = payload paths / prefixes). Every file must be of
#'   one format and hold the same samples in the same order.
#' @param chroms Optional character vector of chromosomes. Only the
#'   \code{genoMeta} shards whose chromosome is listed are read; a label may
#'   be in any style (\code{"chr1"} or \code{"1"}). Meaningful only with
#'   \code{genoMeta}.
#' @param vcfArgs Optional named list of arguments forwarded to
#'   \code{VariantAnnotation::readVcf} when a VCF's records are read (its
#'   genotypes are read a block at a time, as they are needed).
#' @param x,object,seed A \code{GenotypeFile}.
#' @param ... Not used.
#' @return \code{GenotypeFile()} returns a \code{GenotypeFile}.
#'   \code{DelayedArray()} returns its dosages, \code{rowRanges()} its
#'   variants as a \code{GRanges}, \code{path()} and \code{fileFormat()} a
#'   string each.
#' @slot resource The file read, as \code{path()} returns it.
#' @slot format The genotype format, as \code{fileFormat()} returns it.
#' @slot chromPaths A per-chromosome set's files, named by chromosome; empty
#'   for one file.
#' @slot dosage The \code{DelayedArray} of dosages, variants x samples.
#' @slot variants The variants, a \code{GRanges} in the dosages' row order.
#' @slot ldProjection For a stochastic LD sketch, a list holding the number
#'   of real samples its pseudo-samples are projected from
#'   (\code{nSamples}); empty otherwise.
#' @seealso \code{\link{QtlDataset}}, \code{\link{computeLd}}
#' @examples
#' if (requireNamespace("PlinkMatrix", quietly = TRUE)) {
#'     bed <- system.file("extdata", "toy_ref.bed", package = "pecotmr")
#'     gf <- GenotypeFile(bed)
#'     gf
#'     dim(gf)
#'     head(colnames(gf))
#'
#'     # A genotype panel, its samples' covariates as colData.
#'     covariates <- S4Vectors::DataFrame(
#'         PC1 = rnorm(ncol(gf)),
#'         row.names = colnames(gf)
#'     )
#'     panel <- SummarizedExperiment::SummarizedExperiment(
#'         assays = list(dosage = DelayedArray::DelayedArray(gf)),
#'         rowRanges = SummarizedExperiment::rowRanges(gf),
#'         colData = covariates
#'     )
#'     panel
#'
#'     # The same files named by their PLINK1 stem.
#'     dim(GenotypeFile(plink1Prefix = sub("\\.bed$", "", bed)))
#' }
#' @name GenotypeFile
#' @aliases GenotypeFile-class
#' @importClassesFrom BiocIO BiocFile
#' @importClassesFrom DelayedArray DelayedArray
#' @importClassesFrom GenomicRanges GRanges
#' @export
setClass(
    "GenotypeFile",
    contains = "BiocFile",
    representation(
        format = "character",
        chromPaths = "character",
        dosage = "DelayedArray",
        variants = "GRanges",
        ldProjection = "list"
    )
)

setValidity("GenotypeFile", function(object) {
    problems <- c(
        if (!is_in(object@format, .GENOTYPE_FILE_FORMATS)) {
            glue(
                "format must be one of ",
                "{str_flatten(.GENOTYPE_FILE_FORMATS, ', ')}."
            )
        },
        if (nrow(object@dosage) != length(object@variants)) {
            "the dosages must have one row per variant."
        }
    )
    if (length(problems) == 0L) TRUE else problems
})

# The formats a GenotypeFile reads.
# @noRd
.GENOTYPE_FILE_FORMATS <- c("vcf", "plink1", "plink2", "gds", "bgen")

#' @rdname GenotypeFile
#' @export
GenotypeFile <- function(
    path = NULL,
    format = NULL,
    plink1Prefix = NULL,
    plink2Prefix = NULL,
    bed = NULL,
    bim = NULL,
    fam = NULL,
    pgen = NULL,
    pvar = NULL,
    psam = NULL,
    ldMeta = NULL,
    block = NULL,
    genoMeta = NULL,
    chroms = NULL,
    vcfArgs = list()
) {
    keywords <- list(
        plink1Prefix = plink1Prefix,
        plink2Prefix = plink2Prefix,
        bed = bed,
        bim = bim,
        fam = fam,
        pgen = pgen,
        pvar = pvar,
        psam = psam,
        ldMeta = ldMeta,
        block = block,
        genoMeta = genoMeta,
        chroms = chroms
    )
    panel <- if (is.null(path)) {
        exec(
            .genotypePanelFromSources,
            !!!keywords,
            format = format,
            vcfArgs = vcfArgs
        )
    } else {
        .gfCheckPathAlone(keywords)
        .readGenotypePanel(path, format = format, vcfArgs = vcfArgs)
    }
    .genotypeFileFromPanel(panel)
}

# A file named by `path` is the one source: a keyword source given with it
# is an error, as two sources are.
# @noRd
.gfCheckPathAlone <- function(keywords) {
    given <- names(keywords)[!map_lgl(keywords, is.null)]
    if (length(given) == 0L) {
        return(invisible(NULL))
    }
    abort(glue(
        "Give `path` or a keyword source, not both (got `path` and ",
        "{str_flatten(str_c('`', given, '`'), ', ')})."
    ))
}

# The GenotypeFile holding a panel's parts, as pecotmr's readers build the
# panel: its dosages, its variants, the record of its source and, for a
# stochastic sketch, its projection.
# @noRd
.genotypeFileFromPanel <- function(panel) {
    source <- .ldRefSource(panel)
    methods::new(
        "GenotypeFile",
        resource = source$path,
        format = source$format,
        chromPaths = source$chromPaths %||% character(0),
        dosage = SummarizedExperiment::assay(
            panel,
            "dosage",
            withDimnames = FALSE
        ),
        variants = SummarizedExperiment::rowRanges(panel),
        ldProjection = S4Vectors::metadata(panel)$ldProjection %||% list()
    )
}

# The panel a GenotypeFile opens, as pecotmr's readers build it: no
# covariates, and the records of its source and projection in its metadata,
# so nothing is read again.
# @noRd
.genotypeFilePanel <- function(x) {
    projection <- if (length(x@ldProjection) > 0L) {
        list(ldProjection = x@ldProjection)
    }
    SummarizedExperiment::SummarizedExperiment(
        assays = list(dosage = x@dosage),
        rowRanges = x@variants,
        colData = S4Vectors::DataFrame(row.names = colnames(x@dosage)),
        metadata = c(
            list(genotypeSource = .gfSourceRecord(x)),
            projection
        )
    )
}

# Where a GenotypeFile's genotypes come from, as a panel records it
# (.ldRefSource()).
# @noRd
.gfSourceRecord <- function(x) {
    list(
        format = x@format,
        path = BiocGenerics::path(x),
        chromPaths = x@chromPaths
    )
}

#' @rdname GenotypeFile
#' @importFrom DelayedArray DelayedArray
#' @export
setMethod("DelayedArray", "GenotypeFile", function(seed) seed@dosage)

#' @rdname GenotypeFile
#' @importFrom SummarizedExperiment rowRanges
#' @export
setMethod("rowRanges", "GenotypeFile", function(x, ...) x@variants)

#' @rdname GenotypeFile
#' @export
setMethod("dim", "GenotypeFile", function(x) dim(x@dosage))

#' @rdname GenotypeFile
#' @export
setMethod("dimnames", "GenotypeFile", function(x) {
    list(names(x@variants), colnames(x@dosage))
})

#' @rdname GenotypeFile
#' @importFrom BiocIO fileFormat
#' @export
setMethod("fileFormat", "GenotypeFile", function(x) x@format)

#' @rdname GenotypeFile
#' @importFrom methods show
#' @export
setMethod("show", "GenotypeFile", function(object) {
    cat(
        "GenotypeFile:",
        object@format,
        "@",
        BiocGenerics::path(object),
        "\n"
    )
    cat(
        " ",
        format(nrow(object), big.mark = ","),
        "variants x",
        format(ncol(object), big.mark = ","),
        "samples\n"
    )
    if (length(object@chromPaths) > 0L) {
        cat("  one file per chromosome:", length(object@chromPaths), "\n")
    }
    if (length(object@ldProjection) > 0L) {
        cat(
            "  a stochastic LD sketch of",
            object@ldProjection$nSamples,
            "real samples\n"
        )
    }
    invisible(object)
})
