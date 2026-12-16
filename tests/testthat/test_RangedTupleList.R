# Tests for the RangedTupleList virtual base.
#
# The class is virtual, so these exercise it through a minimal concrete
# subclass that adds the same shape of collection-level slots the real
# collections carry (a scalar, an ANY, and a list).

setClass(
    "RtlTestKid",
    contains = "RangedTupleList",
    representation(
        genome = "character",
        ldReference = "ANY",
        qcOptions = "list"
    )
)

.rtl_mk <- function(chr, pos, strand = "*") {
    GenomicRanges::GRanges(
        chr,
        IRanges::IRanges(pos, width = 1L),
        strand = strand
    )
}

.rtl_makeKid <- function() {
    x <- new(
        "RtlTestKid",
        GenomicRanges::GRangesList(
            a = .rtl_mk("chr1", c(100, 200, 300)),
            b = .rtl_mk("chr1", c(1000, 1100)),
            c = .rtl_mk("chr2", c(50, 60))
        ),
        genome = "hg38",
        ldReference = "SKETCH",
        qcOptions = list(step1 = "ok")
    )
    S4Vectors::mcols(x) <- S4Vectors::DataFrame(
        study = c("s1", "s2", "s3"),
        n = c(10L, 20L, 30L)
    )
    x
}

# ===========================================================================
# nrow / ncol shims
# ===========================================================================

test_that("nrow counts elements and ncol counts metadata columns", {
    x <- .rtl_makeKid()
    expect_equal(nrow(x), 3L)
    expect_equal(ncol(x), 2L)
    # length() keeps its GRangesList meaning (number of elements).
    expect_equal(length(x), 3L)
    # lengths() still reports variants per element.
    expect_equal(unname(lengths(x)), c(3L, 2L, 2L))
})

test_that("ncol is zero when the collection has no mcols", {
    bare <- new(
        "RtlTestKid",
        GenomicRanges::GRangesList(a = .rtl_mk("chr1", 1:2)),
        genome = "hg38",
        ldReference = NULL,
        qcOptions = list()
    )
    expect_equal(ncol(bare), 0L)
    expect_equal(nrow(bare), 1L)
})

# ===========================================================================
# $ / $<- shims
# ===========================================================================

test_that("$ reads an mcols column and $<- writes one", {
    x <- .rtl_makeKid()
    expect_equal(x$study, c("s1", "s2", "s3"))
    expect_equal(x$n, c(10L, 20L, 30L))
    expect_null(x$missingColumn)

    x$blockId <- c("b1", "b2", "b3")
    expect_equal(x$blockId, c("b1", "b2", "b3"))
    expect_equal(ncol(x), 3L)
    # Overwriting an existing column replaces it in place.
    x$study <- c("z1", "z2", "z3")
    expect_equal(x$study, c("z1", "z2", "z3"))
    expect_equal(ncol(x), 3L)
})

test_that("$<- works on a collection that had no mcols at all", {
    bare <- new(
        "RtlTestKid",
        GenomicRanges::GRangesList(a = .rtl_mk("chr1", 1:2)),
        genome = "hg38",
        ldReference = NULL,
        qcOptions = list()
    )
    bare$study <- "s1"
    expect_equal(bare$study, "s1")
    expect_equal(ncol(bare), 1L)
})

# ===========================================================================
# [ rejects a second argument
# ===========================================================================

test_that("[ selects elements and preserves class, slots and mcols", {
    x <- .rtl_makeKid()
    y <- x[c(1L, 3L)]
    expect_s4_class(y, "RtlTestKid")
    expect_equal(length(y), 2L)
    expect_equal(y@genome, "hg38")
    expect_equal(y@ldReference, "SKETCH")
    expect_equal(y$study, c("s1", "s3"))
    expect_equal(names(y), c("a", "c"))
})

test_that("[ rejects a two-argument call instead of silently dropping j", {
    # The stock CompressedList method ignores `j` and returns whole elements,
    # so x[1, "study"] would quietly mean something else than it used to.
    x <- .rtl_makeKid()
    expect_error(x[1L, "study"], "two-argument `\\[` is not supported")
    expect_error(x[, "study"], "two-argument `\\[` is not supported")
    # A trailing comma with no j is still fine.
    expect_equal(length(x[1L, ]), 1L)
    # The supported spelling for a metadata cell.
    expect_equal(S4Vectors::mcols(x)[1L, "study"], "s1")
})

# ===========================================================================
# Invariant: one seqname and one strand per element
# ===========================================================================

test_that("validity rejects an element spanning two seqnames", {
    expect_error(
        new(
            "RtlTestKid",
            GenomicRanges::GRangesList(a = .rtl_mk(c("chr1", "chr2"), c(1, 2))),
            genome = "hg38",
            ldReference = NULL,
            qcOptions = list()
        ),
        "span more than one"
    )
})

test_that("validity rejects an element spanning two strands", {
    # range() splits on strand as well as seqname, so a mixed-strand element
    # breaks the 1:1 element-to-span mapping just as a mixed-chrom one does.
    expect_error(
        new(
            "RtlTestKid",
            GenomicRanges::GRangesList(
                a = .rtl_mk("chr1", c(1, 2), strand = c("+", "-"))
            ),
            genome = "hg38",
            ldReference = NULL,
            qcOptions = list()
        ),
        "span more than one"
    )
})

test_that("validity accepts a stranded element as long as it is consistent", {
    x <- new(
        "RtlTestKid",
        GenomicRanges::GRangesList(
            a = .rtl_mk("chr1", c(1, 2), strand = "+")
        ),
        genome = "hg38",
        ldReference = NULL,
        qcOptions = list()
    )
    expect_equal(length(x), 1L)
    expect_equal(length(range(x)[[1L]]), 1L)
})

test_that("an empty collection is valid", {
    empty <- new(
        "RtlTestKid",
        GenomicRanges::GRangesList(),
        genome = "hg38",
        ldReference = NULL,
        qcOptions = list()
    )
    expect_equal(length(empty), 0L)
    expect_equal(nrow(empty), 0L)
    expect_equal(ncol(empty), 0L)
})

# ===========================================================================
# Rebuilding preserves collection-level state
# ===========================================================================

test_that(".rtlRebuild carries every subclass slot across a rebuild", {
    # Slots are derived from the class definition rather than listed by hand,
    # so a slot added later is picked up instead of silently dropped.
    x <- .rtl_makeKid()
    expect_setequal(
        pecotmr:::.rtlOwnSlots(x),
        c("genome", "ldReference", "qcOptions")
    )
    out <- pecotmr:::.rtlRebuild(
        x,
        list(a = .rtl_mk("chr1", 100), c = .rtl_mk("chr2", 50)),
        c(TRUE, FALSE, TRUE)
    )
    expect_s4_class(out, "RtlTestKid")
    expect_equal(out@genome, "hg38")
    expect_equal(out@ldReference, "SKETCH")
    expect_equal(out@qcOptions, list(step1 = "ok"))
    expect_equal(out$study, c("s1", "s3"))
    expect_equal(unname(lengths(out)), c(1L, 1L))
})

test_that("endoapply rebuilds without losing slots", {
    x <- .rtl_makeKid()
    out <- endoapply(x, head, 1L)
    expect_equal(unname(lengths(out)), c(1L, 1L, 1L))
    expect_equal(out@ldReference, "SKETCH")
    expect_equal(out$study, c("s1", "s2", "s3"))
})

test_that("endoapply dispatches only on the bare call, not the qualified one", {
    # `S4Vectors::endoapply` fetches the generic out of S4Vectors' namespace,
    # whose method table does not carry pecotmr's method, so it falls through
    # to the default and fails on the missing list coercion. Callers must use
    # the bare `endoapply()` with pecotmr loaded.
    x <- .rtl_makeKid()
    expect_s4_class(endoapply(x, head, 1L), "RtlTestKid")
    expect_error(
        S4Vectors::endoapply(x, head, 1L),
        "no method or default for coercing"
    )
})

test_that("endoapply rejects a FUN that stops returning GRanges", {
    x <- .rtl_makeKid()
    expect_error(
        endoapply(x, length),
        "non-GRanges"
    )
})

# ===========================================================================
# Narrowing by range with the standard verbs
# ===========================================================================

test_that("the standard verbs narrow a collection by range", {
    # subsetByOverlaps() keeps the elements that overlap, whole; endoapply()
    # over it trims each element to the window and keeps the class and its
    # collection-level slots.
    x <- .rtl_makeKid()
    win <- GenomicRanges::GRanges("chr1", IRanges::IRanges(150, 1050))
    byOverlaps <- IRanges::subsetByOverlaps(x, win)
    expect_s4_class(byOverlaps, "RtlTestKid")
    expect_equal(unname(lengths(byOverlaps)), c(3L, 2L))
    trimmed <- endoapply(x, IRanges::subsetByOverlaps, ranges = win)
    expect_s4_class(trimmed, "RtlTestKid")
    # a keeps 200 and 300, b keeps 1000, c (chr2) is left empty.
    expect_equal(unname(lengths(trimmed)), c(2L, 1L, 0L))
    expect_equal(trimmed@genome, "hg38")
    expect_equal(unname(lengths(trimmed[lengths(trimmed) > 0L])), c(2L, 1L))
})


# .rtlSplitByBlocks -- the LD-block counterpart to .rtlSplitBySeqname (§4.2).
# Splitting a genome-wide GWAS by seqname gives one element per chromosome,
# which is too coarse for cTWAS: its EM needs per-block context.

# @noRd
.rtl_blocks <- function() {
    b <- GenomicRanges::GRanges(
        "chr1",
        IRanges::IRanges(c(1L, 800L), c(500L, 1200L))
    )
    names(b) <- c("b1", "b2")
    b
}

# @noRd
.rtl_variants <- function(pos = c(100L, 250L, 900L)) {
    GenomicRanges::GRanges("chr1", IRanges::IRanges(pos, width = 1L))
}

test_that(".rtlSplitByBlocks splits one element into per-block pieces", {
    r <- .rtlSplitByBlocks(list(.rtl_variants()), .rtl_blocks())
    # `blockId` is the documented channel for which block a piece came from;
    # the flattened entry list is deliberately unnamed (base unlist()'s
    # `outer.inner` mangling was an artifact, and inconsistent at that).
    expect_null(names(r$entry))
    expect_equal(r$blockId, c("b1", "b2"))
    # Each piece carries its block's interval as well as its key.
    expect_identical(
        as.character(r$blockRange),
        c("chr1:1-500", "chr1:800-1200")
    )
    expect_equal(unname(lengths(r$entry)), c(2L, 1L))
    # Both pieces came from the one input element, so its metadata row is
    # replicated twice.
    expect_equal(r$fromIdx, c(1L, 1L))
})

test_that(".rtlSplitByBlocks reports variants that match no block", {
    # 1500 is past the last block. Dropping is deliberate -- a variant outside
    # every LD block has no block-local LD -- but it must not be silent.
    v <- .rtl_variants(c(100L, 1500L))
    expect_warning(
        r <- .rtlSplitByBlocks(list(v), .rtl_blocks()),
        "1 variant"
    )
    expect_equal(sum(lengths(r$entry)), 1L)
})

test_that(".rtlSplitByBlocks drops an element with no surviving variant", {
    v <- .rtl_variants(c(1500L, 1600L))
    expect_warning(
        r <- .rtlSplitByBlocks(list(v), .rtl_blocks()),
        "2 variant"
    )
    expect_length(r$entry, 0L)
    expect_length(r$fromIdx, 0L)
})

test_that(".rtlSplitByBlocks keeps fromIdx aligned across several elements", {
    # Element 1 spans both blocks, element 2 only the second: fromIdx is what
    # lets the caller replicate the right metadata row against each piece.
    r <- .rtlSplitByBlocks(
        list(.rtl_variants(), .rtl_variants(900L)),
        .rtl_blocks()
    )
    expect_equal(r$fromIdx, c(1L, 1L, 2L))
    expect_equal(r$blockId, c("b1", "b2", "b2"))
})

test_that(".rtlSplitByBlocks takes keys from names, mcols, then the range", {
    b <- .rtl_blocks()
    expect_equal(
        .rtlSplitByBlocks(list(.rtl_variants(100L)), b)$blockId,
        "b1"
    )
    names(b) <- NULL
    mcols(b)$blockId <- c("x", "y")
    expect_equal(
        .rtlSplitByBlocks(list(.rtl_variants(100L)), b)$blockId,
        "x"
    )
    mcols(b) <- NULL
    # Falls back to the block's own coordinates, one key per block ROW --
    # .rtlRangeKeys would merge them into a single span instead.
    expect_equal(
        .rtlSplitByBlocks(list(.rtl_variants(100L)), b)$blockId,
        "chr1_1_500"
    )
})

test_that(".rtlSplitByBlocks rejects an unusable manifest", {
    expect_error(.rtlSplitByBlocks(list(.rtl_variants()), "chr1"), "GRanges")
    expect_error(
        .rtlSplitByBlocks(list(.rtl_variants()), .rtl_blocks()[0L]),
        "empty"
    )
    dup <- .rtl_blocks()
    names(dup) <- c("b1", "b1")
    expect_error(
        .rtlSplitByBlocks(list(.rtl_variants()), dup),
        "unique"
    )
})

test_that(".rtlSplitByBlocks handles an empty entry list", {
    r <- .rtlSplitByBlocks(list(), .rtl_blocks())
    expect_length(r$entry, 0L)
    expect_length(r$fromIdx, 0L)
    expect_length(r$blockId, 0L)
    expect_length(r$blockRange, 0L)
})

test_that(".rtlSplitByBlocks rejects a non-GRanges element", {
    expect_error(
        .rtlSplitByBlocks(list(data.frame(a = 1)), .rtl_blocks()),
        "must be a GRanges"
    )
})

# `[[<-` -- element replacement.
#
# Subclasses of CompressedGRangesList get no working `[[<-` for free: the stock
# replacement rebuilds by coercing a plain list back to class(x), and no
# setAs("list", <subclass>) exists. A bare `contains = "CompressedGRangesList"`
# class with no methods of its own fails identically, so this is not specific
# to these classes. Installing that coercion is what we avoid -- it makes the
# replacement run while silently DROPPING the subclass's slots -- so this
# routes through .rtlRebuild() instead, which keeps them and re-runs validity.

test_that("[[<- replaces an element and keeps class, slots and mcols", {
    x <- .rtl_makeKid()
    before <- S4Vectors::mcols(x)
    x[["a"]] <- head(x[["a"]], 1L)
    expect_s4_class(x, "RtlTestKid")
    expect_equal(length(x[["a"]]), 1L)
    expect_equal(S4Vectors::mcols(x), before)
    # The collection-level slots are exactly what the setAs route would drop.
    expect_equal(x@genome, "hg38")
    expect_equal(x@ldReference, "SKETCH")
    expect_equal(x@qcOptions, list(step1 = "ok"))
})

test_that("[[<- leaves the other elements untouched", {
    x <- .rtl_makeKid()
    orig <- lengths(x)
    x[[2]] <- head(x[[2]], 1L)
    expect_equal(unname(lengths(x))[-2], unname(orig)[-2])
    expect_equal(length(x[[2]]), 1L)
})

test_that("[[<- accepts a positional or a name index", {
    byPos <- .rtl_makeKid()
    byName <- .rtl_makeKid()
    byPos[[1]] <- head(byPos[[1]], 2L)
    byName[["a"]] <- head(byName[["a"]], 2L)
    expect_equal(lengths(byPos), lengths(byName))
})

test_that("[[<- rejects a non-GRanges value", {
    # An element IS the variant set, so anything else is a category error
    # rather than something to coerce.
    x <- .rtl_makeKid()
    expect_error(
        {
            x[[1]] <- 42
        },
        "must be a GRanges"
    )
})

test_that("[[<- refuses to extend the collection", {
    # A new element has no identity row; mcols would be padded with NA, which
    # the validity method then reads as a broken tuple. Failing here names the
    # real cause instead.
    x <- .rtl_makeKid()
    expect_error(
        {
            x[[4]] <- x[[1]]
        },
        "cannot extend"
    )
})

test_that("[[<- rejects the two-index form and an unknown name", {
    x <- .rtl_makeKid()
    expect_error(
        {
            x[[1, 1]] <- x[[1]]
        },
        "single index"
    )
    expect_error(
        {
            x[["nope"]] <- x[[1]]
        },
        "no element named"
    )
})

test_that("[[<- still runs the class's validity method", {
    # The point of rebuilding rather than coercing: a replacement that breaks
    # an invariant is rejected, not stored. Element `c` is on chr2, so
    # assigning it into a chr1 element spans two seqnames.
    x <- .rtl_makeKid()
    expect_error(
        {
            x[[1]] <- c(x[[1]], x[[3]])
        },
        "more than one"
    )
})

test_that("[[<- accepts an empty element", {
    # An entry can legitimately be empty -- summaryStatsQc(pipCutoffToSkip)
    # empties a no-signal region -- so this is not a validity failure.
    x <- .rtl_makeKid()
    x[[1]] <- x[[1]][0]
    expect_equal(length(x[[1]]), 0L)
    expect_s4_class(x, "RtlTestKid")
})


# .rtlGatherElements -- element ranges for `idx`, without rebuilding the
# collection.
#
# The obvious `unlist(x[idx])` subsets the COLLECTION, reconstructing the whole
# S4 subclass and re-running validity to reach elements that are already there.
# These pin that the cheap paths return exactly what the expensive one did.

test_that(".rtlGatherElements matches unlist(x[idx]) for every index shape", {
    x <- .rtl_makeKid()
    slow <- function(idx) unlist(x[idx], use.names = FALSE)
    expect_identical(.rtlGatherElements(x, 1L), slow(1L))
    expect_identical(.rtlGatherElements(x, 2L), x[[2]])
    expect_identical(.rtlGatherElements(x, c(1L, 3L)), slow(c(1L, 3L)))
    expect_identical(
        .rtlGatherElements(x, seq_len(length(x))),
        slow(seq_len(length(x)))
    )
})

test_that(".rtlGatherElements honours a permuted full index", {
    # The all-rows fast path is guarded on the exact sequence, not on length:
    # a permutation must fall through to the general path, or the elements
    # come back silently reordered.
    x <- .rtl_makeKid()
    idx <- rev(seq_len(length(x)))
    expect_identical(
        .rtlGatherElements(x, idx),
        unlist(x[idx], use.names = FALSE)
    )
    # And that really is a different order from the unpermuted gather.
    expect_false(identical(
        .rtlGatherElements(x, idx),
        .rtlGatherElements(x, seq_len(length(x)))
    ))
})

test_that(".rtlGatherElements returns an empty GRanges for an empty index", {
    x <- .rtl_makeKid()
    out <- .rtlGatherElements(x, integer(0))
    expect_s4_class(out, "GRanges")
    expect_length(out, 0L)
})

test_that(".rtlGatherElements keeps the elements' inner mcols", {
    # Coercing to the base class must not disturb what the elements carry --
    # that inner metadata is the per-variant payload.
    x <- .rtl_makeKid()
    mcols(x[[1]])$score <- seq_len(length(x[[1]]))
    kid <- .rtl_makeKid()
    elts <- as.list(kid)
    mcols(elts[[1]])$score <- seq_len(length(elts[[1]]))
    kid <- .rtlRebuild(kid, elts, seq_along(elts))
    got <- .rtlGatherElements(kid, c(1L, 2L))
    expect_true(is_in("score", colnames(mcols(got))))
    expect_identical(got, unlist(kid[c(1L, 2L)], use.names = FALSE))
})


# ===========================================================================
# The plyranges bridge: the flatten / nest conversions and the dplyr verbs
# built on them.
#
# plyranges has no GRangesList support, so the collections cannot be operated
# on directly. The bridge flattens to a plain GenomicRanges -- which plyranges
# does support natively -- and nests the result back again.
# ===========================================================================

test_that("flattenTupleRanges concatenates every element's ranges", {
    data(qtlSumStatsMulticontextExample, envir = environment())
    mc <- qtlSumStatsMulticontextExample
    flat <- flattenTupleRanges(mc)
    expect_s4_class(flat, "GRanges")
    expect_equal(length(flat), sum(lengths(mc)))
})

test_that("flattenTupleRanges broadcasts the identity tuple, dot-prefixed", {
    data(qtlSumStatsMulticontextExample, envir = environment())
    mc <- qtlSumStatsMulticontextExample
    flat <- flattenTupleRanges(mc)
    cn <- colnames(mcols(flat))
    expect_true(all(is_in(c(".study", ".context", ".trait"), cn)))
    # One value per range, matching the element it came from.
    expect_setequal(unique(mcols(flat)$.context), as.character(mc$context))
    expect_equal(
        sum(mcols(flat)$.context == "blood"),
        lengths(mc)[[which(mc$context == "blood")]]
    )
})

test_that("the dot prefix keeps a colliding per-range column intact", {
    # On gwasFineMappingExample the outer `method` is "susie" while the
    # per-range `method` is "susieRss" -- the collection's label against the
    # fitter actually used. Broadcasting onto the bare name would overwrite
    # one with the other.
    data(gwasFineMappingExample, envir = environment())
    x <- gwasFineMappingExample
    expect_true(is_in("method", colnames(mcols(x[[1]]))))
    flat <- flattenTupleRanges(x)
    expect_true(all(is_in(c("method", ".method"), colnames(mcols(flat)))))
    expect_false(identical(
        unique(mcols(flat)$method),
        unique(mcols(flat)$.method)
    ))
})

test_that("flattenTupleRanges drops non-broadcastable payload columns", {
    # susieFit / cvResult describe an ELEMENT, so there is no range to put
    # them on.
    data(qtlFineMappingExample, envir = environment())
    flat <- flattenTupleRanges(qtlFineMappingExample)
    expect_false(is_in("susieFit", colnames(mcols(flat))))
    expect_false(is_in(".susieFit", colnames(mcols(flat))))
    expect_true(is_in(".study", colnames(mcols(flat))))
})

test_that("flattenTupleRanges restores a trimmed collection's PIPs and sets", {
    # A trimmed row stores neither: every row's come back from its fit, and
    # they are the values the untrimmed collection stores.
    for (name in .fmExampleNames()) {
        x <- .fmLoadExample(name)
        trimmed <- S4Vectors::mcols(flattenTupleRanges(trimFineMappingResult(
            x
        )))
        full <- S4Vectors::mcols(flattenTupleRanges(x))
        shared <- intersect(
            colnames(trimmed),
            c(
                "pip",
                grep("^cs_[0-9]+(_purity)?$", colnames(full), value = TRUE)
            )
        )
        expect_true("pip" %in% shared, info = name)
        expect_equal(
            as.data.frame(trimmed[shared]),
            as.data.frame(full[shared]),
            info = name
        )
    }
})

test_that("flattenTupleRanges rejects a non-collection", {
    expect_error(
        flattenTupleRanges(GenomicRanges::GRanges()),
        "RangedTupleList"
    )
})

test_that("nestTupleRanges round-trips an unmodified flatten", {
    data(qtlSumStatsMulticontextExample, envir = environment())
    mc <- qtlSumStatsMulticontextExample
    back <- nestTupleRanges(flattenTupleRanges(mc), mc)
    expect_s4_class(back, "QtlSumStats")
    expect_equal(lengths(back), lengths(mc))
    expect_equal(mcols(back), mcols(mc))
    # Collection-level slots survive, which is the point of nesting through a
    # template rather than rebuilding from the ranges alone.
    expect_identical(ldReference(back), ldReference(mc))
    expect_identical(
        unname(GenomeInfoDb::genome(back)),
        unname(GenomeInfoDb::genome(mc))
    )
})

test_that("nestTupleRanges returns a filtered flatten to its elements", {
    data(qtlSumStatsMulticontextExample, envir = environment())
    mc <- qtlSumStatsMulticontextExample
    flat <- flattenTupleRanges(mc)
    kept <- flat[mcols(flat)$Z > 0]
    back <- nestTupleRanges(kept, mc)
    expect_equal(sum(lengths(back)), length(kept))
    expect_lt(sum(lengths(back)), sum(lengths(mc)))
    # Every range lands under the tuple it carried.
    idx <- which(mc$context == "blood")
    expect_equal(
        lengths(back)[[idx]],
        sum(mcols(kept)$.context == "blood")
    )
})

test_that("nestTupleRanges keeps a tuple whose ranges all vanished", {
    # An empty element, not a dropped row: the collection keeps its shape so
    # its metadata stays aligned.
    data(qtlSumStatsMulticontextExample, envir = environment())
    mc <- qtlSumStatsMulticontextExample
    flat <- flattenTupleRanges(mc)
    onlyBlood <- flat[mcols(flat)$.context == "blood"]
    back <- nestTupleRanges(onlyBlood, mc)
    expect_equal(nrow(back), nrow(mc))
    expect_equal(sum(lengths(back) == 0L), nrow(mc) - 1L)
})

test_that("nestTupleRanges survives an NA-valued identity column", {
    # str_c() propagates NA, so an NA identity value (varY is NA_real_ on a
    # z-score collection) would make every key NA and the row lookup a
    # logical subscript full of NAs.
    data(qtlSumStatsMulticontextExample, envir = environment())
    mc <- qtlSumStatsMulticontextExample
    expect_true(any(is.na(mcols(mc)$varY)))
    expect_equal(
        lengths(nestTupleRanges(flattenTupleRanges(mc), mc)),
        lengths(mc)
    )
})

test_that("nestTupleRanges validates its arguments", {
    data(qtlSumStatsMulticontextExample, envir = environment())
    mc <- qtlSumStatsMulticontextExample
    flat <- flattenTupleRanges(mc)
    expect_error(nestTupleRanges(flat, "not a collection"), "RangedTupleList")
    expect_error(nestTupleRanges("not ranges", mc), "GRanges")
})


# ---------------------------------------------------------------------------
# plyranges / dplyr verbs.
#
# These call the methods directly rather than through the generic; the logic
# under test is the same either way. The final test checks dispatch through
# the dplyr generics, which the NAMESPACE's S3method() entries provide.
# ---------------------------------------------------------------------------

# @noRd
.trv_mc <- function() {
    data(qtlSumStatsMulticontextExample, envir = environment())
    qtlSumStatsMulticontextExample
}

test_that("filter keeps the collection and narrows its elements", {
    mc <- .trv_mc()
    out <- filter.RangedTupleList(mc, Z > 2)
    expect_s4_class(out, "QtlSumStats")
    expect_equal(nrow(out), nrow(mc))
    expect_lt(sum(lengths(out)), sum(lengths(mc)))
    expect_identical(ldReference(out), ldReference(mc))
})

test_that("filter can mix identity and per-range columns", {
    # The whole point of broadcasting the tuple: one predicate spanning both.
    mc <- .trv_mc()
    out <- filter.RangedTupleList(mc, .context == "blood" & Z > 1)
    idx <- which(mc$context == "blood")
    expect_gt(lengths(out)[[idx]], 0L)
    expect_equal(sum(lengths(out)[-idx]), 0L)
})

test_that("mutate adds a per-range column without changing the shape", {
    mc <- .trv_mc()
    out <- mutate.RangedTupleList(mc, hit = Z > 2)
    expect_equal(lengths(out), lengths(mc))
    expect_true(is_in("hit", colnames(mcols(out[[1]]))))
})

test_that("select keeps the identity columns it needs to nest", {
    # Dropping them would leave the ranges with no tuple, and every one would
    # fall into the first element.
    mc <- .trv_mc()
    out <- select.RangedTupleList(mc, Z)
    expect_equal(lengths(out), lengths(mc))
})

test_that("slice takes n ranges from EACH element", {
    # Slicing the flattened set would take n in total and empty all but the
    # first element.
    mc <- .trv_mc()
    out <- slice.RangedTupleList(mc, 1:5)
    expect_equal(unname(lengths(out)), rep(5L, nrow(mc)))
})

test_that("arrange orders within each element", {
    mc <- .trv_mc()
    out <- arrange.RangedTupleList(mc, Z)
    expect_equal(lengths(out), lengths(mc))
    for (i in seq_len(nrow(out))) {
        expect_false(is.unsorted(mcols(out[[i]])$Z))
    }
})

test_that("summarise reduces to a table rather than a collection", {
    mc <- .trv_mc()
    out <- summarise.RangedTupleList(mc, n = plyranges::n())
    expect_false(is(out, "RangedTupleList"))
    expect_equal(NROW(out), 1L)
})

test_that("group_by returns plyranges' own grouped representation", {
    mc <- .trv_mc()
    out <- group_by.RangedTupleList(mc, .context)
    expect_s4_class(out, "GroupedGenomicRanges")
    expect_equal(length(out), sum(lengths(mc)))
})


test_that("the verbs are reachable through the dplyr generics", {
    # Checked by dispatching rather than by looking the function up:
    # getS3method() finds it in the namespace whether or not it is registered.
    mc <- .trv_mc()
    expect_s4_class(dplyr::filter(mc, Z > 2), "QtlSumStats")
    expect_s4_class(dplyr::slice(mc, 1:2), "QtlSumStats")
})


# ===========================================================================
# Degenerate collections and the plyranges requirement
# ===========================================================================

test_that("flattening a collection with no identity columns keeps its ranges", {
    # With nothing to key on, every range belongs to the single element --
    # which is what a one-row collection means.
    mc <- .trv_mc()
    bare <- mc[1, ]
    mcols(bare) <- mcols(bare)[, character(0), drop = FALSE]
    flat <- flattenTupleRanges(bare)
    expect_equal(length(flat), sum(lengths(bare)))
})

test_that(".rtlTupleKeys gives every row the same key with no key columns", {
    md <- S4Vectors::DataFrame(entry = S4Vectors::SimpleList(1, 2))
    expect_equal(.rtlTupleKeys(md, character(0), 3L), rep("", 3L))
})

test_that(".rtlTupleKeyCols is empty when there are no mcols", {
    gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1, 2))
    expect_equal(.rtlTupleKeyCols(gr), character(0))
})


test_that("`[[<-` rejects a non-scalar or NA index", {
    x <- .rtl_makeKid()
    expect_error(x[[c(1L, 2L)]] <- x[[1L]], "Must have length 1")
    expect_error(x[[NA_integer_]] <- x[[1L]], "May not be NA")
})


test_that("range keys of an empty collection are empty", {
    expect_equal(
        pecotmr:::.rtlRangeKeys(GenomicRanges::GRangesList()),
        character(0)
    )
})

test_that("range keys and seqnames are read per element, NA when empty", {
    grl <- GenomicRanges::GRangesList(
        a = .rtl_mk("chr1", c(100, 300)),
        b = GenomicRanges::GRanges(),
        c = .rtl_mk("chr2", c(50, 60))
    )
    keys <- pecotmr:::.rtlRangeKeys(grl)
    expect_identical(keys, c("chr1_100_300", NA, "chr2_50_60"))
    # One formatter keys a single GRanges' span the same way.
    expect_identical(
        pecotmr:::.rtlOneRangeKey(range(grl[["a"]])),
        keys[[1L]]
    )
    expect_identical(
        pecotmr:::.rtlElementSeqnames(grl),
        c("chr1", NA, "chr2")
    )
})

test_that("elements bind into the object GRangesList() builds", {
    # Plain elements are joined from their vectors; the result must be the
    # very object GRangesList() makes, names and seqinfo included.
    data(
        qtlFineMappingExample,
        qtlSumStatsMulticontextExample,
        envir = environment()
    )
    named <- .rtl_mk("chr1", c(5, 9))
    names(named) <- c("v1", "v2")
    stranded <- .rtl_mk("chr3", 7, strand = "+")
    GenomeInfoDb::genome(stranded) <- "hg38"
    namedColumn <- .rtl_mk("chr1", c(1, 2))
    S4Vectors::mcols(namedColumn)$x <- c(p = 0.1, q = 0.2)
    plainColumn <- .rtl_mk("chr2", 3)
    S4Vectors::mcols(plainColumn)$x <- 0.3
    cases <- list(
        columnNames = list(namedColumn, plainColumn),
        # A collection stores topLoci run-length encoded; the rows it hands
        # out, which the constructors pass, hold them plain.
        fineMapping = map(
            as.list(qtlFineMappingExample),
            pecotmr:::.rtlPlainMcols
        ),
        sumStats = as.list(qtlSumStatsMulticontextExample),
        withEmpty = list(
            .rtl_mk("chr1", 1),
            GenomicRanges::GRanges(),
            .rtl_mk("chr2", 2)
        ),
        mixed = list(named, stranded, .rtl_mk("chr1", 3)),
        outerNames = list(a = .rtl_mk("chr1", 1), b = .rtl_mk("chr2", 2))
    )
    for (nm in names(cases)) {
        # The bare join is the fast path; it reports the seqinfo merge
        # warnings .rtlBindElements() silences, as GRangesList() does.
        joined <- suppressWarnings(
            pecotmr:::.rtlJoinPlainElements(cases[[nm]])
        )
        expect_false(is.null(joined), info = nm)
        expect_identical(
            pecotmr:::.rtlBindElements(cases[[nm]]),
            GenomicRanges::GRangesList(cases[[nm]]),
            info = nm
        )
    }
})

test_that("elements outside the plain case bind through GRangesList()", {
    a <- .rtl_mk("chr1", 1)
    S4Vectors::mcols(a)$x <- 1L
    otherType <- .rtl_mk("chr2", 2)
    S4Vectors::mcols(otherType)$x <- 2.5
    otherColumn <- .rtl_mk("chr2", 3)
    S4Vectors::mcols(otherColumn)$y <- "z"
    matrixColumn <- .rtl_mk("chr2", 4)
    S4Vectors::mcols(matrixColumn)$x <- matrix(1:2, nrow = 1L)
    withMetadata <- a
    S4Vectors::metadata(withMetadata) <- list(source = "test")
    cases <- list(
        list(a, otherType),
        list(a, otherColumn),
        list(matrixColumn, matrixColumn),
        list(withMetadata, a),
        list()
    )
    for (els in cases) {
        expect_null(pecotmr:::.rtlJoinPlainElements(els))
        expect_identical(
            pecotmr:::.rtlBindElements(els),
            GenomicRanges::GRangesList(els)
        )
    }
})

test_that("collections join into the GRangesList of their elements", {
    data(qtlSumStatsMulticontextExample, envir = environment())
    x <- qtlSumStatsMulticontextExample
    parts <- list(x[1L], x[2:3])
    expect_identical(
        pecotmr:::.rtlJoinParts(parts),
        GenomicRanges::GRangesList(c(as.list(parts[[1L]]), as.list(x[2:3])))
    )
})

test_that("joining elements on different chromosomes says nothing", {
    # Merging their seqinfo warns that the two share no seqlevel, which
    # GRangesList() keeps quiet, and so do both joins.
    a <- GenomicRanges::GRangesList(a = .rtl_mk("chr1", 1))
    b <- GenomicRanges::GRangesList(b = .rtl_mk("chr2", 2))
    expect_silent(joined <- pecotmr:::.rtlJoinParts(list(a, b)))
    expect_identical(
        joined,
        GenomicRanges::GRangesList(c(as.list(a), as.list(b)))
    )
    elements <- list(.rtl_mk("chr1", 1), .rtl_mk("chr2", 2))
    expect_silent(bound <- pecotmr:::.rtlBindElements(elements))
    expect_identical(bound, GenomicRanges::GRangesList(elements))
})

test_that("a variant column is found on all elements or none", {
    x <- .rtl_makeKid()
    expect_false(pecotmr:::.rtlHasVariantColumn(x, "pip"))
    withPip <- GenomicRanges::GRangesList(
        a = GenomicRanges::GRanges("chr1:1-2", pip = 0.5),
        b = GenomicRanges::GRanges("chr1:5-6", pip = 0.1)
    )
    expect_true(pecotmr:::.rtlHasVariantColumn(withPip, "pip"))
})

test_that("seqinfo is left alone when the source carries none", {
    # Nothing to restore from, so the rebuild is returned untouched.
    empty <- new(
        "RtlTestKid",
        GenomicRanges::GRangesList(),
        genome = "hg38",
        ldReference = NULL,
        qcOptions = list()
    )
    grl <- GenomicRanges::GRangesList(
        a = GenomicRanges::GRanges("chr1", IRanges::IRanges(100L, width = 1L))
    )
    expect_identical(pecotmr:::.rtlRestoreSeqinfo(grl, empty), grl)
})

# ---------------------------------------------------------------------------
# blockId(): per-ROW, on every collection flavour
#
# `blockId` was a constructor argument and a published column with no
# accessor, so reading it back meant reaching into mcols(). One method on the
# shared base rather than one per flavour: every collection that keys rows by
# LD block stores it in the same column, and the ones with no block axis want
# the same NA-padded answer.
# ---------------------------------------------------------------------------

test_that("blockId is one value per row, NA where the row records none", {
    data(gwasFineMappingExample, qtlFineMappingExample, envir = environment())
    gwas <- blockId(gwasFineMappingExample)
    expect_length(gwas, nrow(gwasFineMappingExample))
    expect_false(anyNA(gwas))
    # Per ROW, not unique() like studyName/methodNames: a block id labels one
    # fit, so the vector has to stay alignable with the rows.
    expect_type(gwas, "character")
    # A QTL result has no block axis at all, so NA per row rather than an
    # error -- code handling both flavours needs no class test.
    qtl <- blockId(qtlFineMappingExample)
    expect_length(qtl, nrow(qtlFineMappingExample))
    expect_true(all(is.na(qtl)))
})

test_that("blockId holds the length contract on every flavour", {
    data(gwasSumStatsS4Example, twasWeightsExample, envir = environment())
    for (x in list(gwasSumStatsS4Example, twasWeightsExample)) {
        expect_length(blockId(x), nrow(x))
    }
})

test_that("blockId reads the recorded value, not the variants' span", {
    # The point of storing it: the id keys the external block manifest, so it
    # carries the true block BOUNDARIES, while range(x) is only the span of
    # the variants that survived QC.
    tl <- data.frame(
        variant_id = c("chr1:100:A:G", "chr1:200:C:T"),
        pip = c(0.9, 0.1)
    )
    row <- FineMappingRow(tl$variant_id, susieFit = list(), topLoci = tl)
    res <- GwasFineMappingResult(
        studyName = "s",
        method = "susie",
        entry = list(row),
        blockId = "chr1_1_1000000"
    )
    expect_equal(blockId(res), "chr1_1_1000000")
})

# ===========================================================================
# updateObject(): collections saved before references became per-row
# ===========================================================================

# The collections saved this way are built by helper-savedObjects.R.

test_that("updateObject keys every row of an old collection to its reference", {
    data(qtlSumStatsMulticontextExample)
    mc <- qtlSumStatsMulticontextExample
    panel <- ldReference(mc)[[1L]]
    old <- .savedWithOneLdRef(mc, panel)
    # Read as it was saved, the old object is refused, not taken as LD-free.
    expect_error(ldReference(old), "updateObject")
    new <- updateObject(old)
    expect_true(methods::validObject(new))
    expect_identical(ldReference(new), list(ld1 = panel))
    expect_identical(new$ldReference, rep("ld1", nrow(mc)))
    # Saved before the slot was renamed, it holds the reference as ldSketch:
    # refused the same way, and brought to the same object.
    sketched <- .savedWithLdSketch(mc, panel)
    expect_error(ldReference(sketched), "updateObject")
    expect_identical(updateObject(sketched), new)
})

test_that("flattenTupleRanges hands out fine-mapping columns plain", {
    # A collection stores its topLoci columns compactly; the ranges it
    # flattens to carry them as its rows hand them out.
    data(qtlFineMappingExample)
    md <- S4Vectors::mcols(flattenTupleRanges(qtlFineMappingExample))
    expect_false(any(map_lgl(as.list(md), methods::is, "Rle")))
    expect_true(is_in("marginal_p", colnames(md)))
})

test_that("updateObject leaves the collection it is given as it was", {
    data(qtlSumStatsMulticontextExample)
    mc <- qtlSumStatsMulticontextExample
    panel <- ldReference(mc)[[1L]]
    old <- .savedWithOneLdRef(mc, panel)
    md <- attr(old, "elementMetadata")
    invisible(updateObject(old))
    expect_identical(methods::slot(old, "ldReference"), panel)
    expect_identical(attr(old, "elementMetadata"), md)
})

test_that("updateObject drops the copies of labels a saved reference kept", {
    data(qtlSumStatsMulticontextExample)
    mc <- qtlSumStatsMulticontextExample
    panel <- ldReference(mc)[[1L]]
    saved <- .savedLabelledPanel(panel)
    expect_false(is.null(SummarizedExperiment::rowData(saved)$SNP))
    old <- mc
    methods::slot(old, "ldReference", check = FALSE) <- list(ld1 = saved)
    ref <- ldReference(updateObject(old))[[1L]]
    expect_identical(
        SummarizedExperiment::rowRanges(ref),
        .dropRedundantLabels(SummarizedExperiment::rowRanges(panel))
    )
    expect_null(dimnames(.panelSeed(ref))[[1L]])
    expect_identical(dimnames(ref), dimnames(panel))
})

test_that("updateObject marks every row of an old LD-free collection LD-free", {
    data(qtlFineMappingExample)
    old <- .savedWithOneLdRef(qtlFineMappingExample, NULL)
    # Read as it was saved, it already reads LD-free: a NULL slot meant no
    # reference then too, so there is nothing to refuse.
    expect_identical(ldReference(old), list())
    new <- updateObject(old)
    expect_identical(ldReference(new), list())
    expect_true(all(is.na(new$ldReference)))
    # A NULL saved under the old name is read back as NULL, not as the
    # placeholder R stores it as.
    sketched <- .savedWithLdSketch(qtlFineMappingExample, NULL)
    expect_identical(updateObject(sketched), new)
})

test_that("updateObject reads a collection's saved PLINK1 reference again", {
    skip_if_not_installed("PlinkMatrix")
    data(qtlSumStatsMulticontextExample)
    mc <- qtlSumStatsMulticontextExample
    current <- ldReference(mc)[[1L]]
    saved <- .savedHandlePanel(
        current,
        "pecotmr://extdata/toy_canonical",
        "plink1"
    )
    up <- updateObject(.savedWithLdSketch(mc, saved))
    ref <- ldReference(up)[[1L]]
    expect_s4_class(.panelSeed(ref), "GenotypeDosageSeed")
    expect_identical(dimnames(ref), dimnames(current))
    expect_equal(
        as.matrix(SummarizedExperiment::assay(ref)[1:3, 1:4]),
        as.matrix(SummarizedExperiment::assay(current)[1:3, 1:4])
    )
})

# `x`, updated, reads its LD reference through the file's own backend.
.expectRereadFromDosageSeed <- function(x) {
    again <- updateObject(x)
    expect_s4_class(.panelSeed(ldReference(again)[[1L]]), "GenotypeDosageSeed")
}

test_that("updateObject keeps a reference it cannot read again, then retries", {
    skip_if_not_installed("PlinkMatrix")
    data(qtlFineMappingExample)
    files <- str_c(
        test_path("test_data", "test_variants"),
        c(".bed", ".bim", ".fam")
    )
    stem <- file.path(withr::local_tempdir(), "panel")
    moved <- str_c(stem, c(".bed", ".bim", ".fam"))
    file.copy(files, moved)
    saved <- .savedHandlePanel(
        .openPanel(stem, format = "plink1"),
        stem,
        "plink1"
    )
    unlink(moved)
    old <- .savedWithLdSketch(qtlFineMappingExample, saved)
    # The rest of the collection is brought up to date; the reference is kept
    # as saved, and the warning says why.
    expect_warning(up <- updateObject(old), "kept as saved")
    expect_identical(ldReference(up), list(ld1 = saved))
    # A bare handle, which an LD reference was before it was a panel, is kept
    # as the panel over it, recording the files it reads.
    handle <- .ldRefHandle(saved)
    expect_warning(
        upHandle <- updateObject(
            .savedWithLdSketch(qtlFineMappingExample, handle)
        ),
        "kept as saved"
    )
    expect_identical(ldReference(upHandle), list(ld1 = .asLdRef(handle)))
    # With the files back, updating again finishes the job, for either.
    file.copy(files, moved)
    walk(list(up, upHandle), .expectRereadFromDosageSeed)
})


test_that("updateObject leaves a current collection as it is", {
    data(qtlSumStatsExample)
    expect_identical(updateObject(qtlSumStatsExample), qtlSumStatsExample)
    expect_message(
        updateObject(qtlSumStatsExample, verbose = TRUE),
        "updateObject\\(object = 'QtlSumStats'\\)"
    )
})

# ===========================================================================
# Coercion, sort / unique / trim, rebuilt names, and split tuples
# ===========================================================================

test_that("as(x, 'GRanges') flattens a collection", {
    data(qtlFineMappingExample)
    expect_identical(
        as(qtlFineMappingExample, "GRanges"),
        flattenTupleRanges(qtlFineMappingExample)
    )
})

test_that("sort, unique and trim return the collection's own class", {
    data(qtlSumStatsMulticontextExample)
    x <- qtlSumStatsMulticontextExample
    # Each element is sorted on its own; the collection keeps its slots and
    # its names.
    s <- sort(endoapply(x, rev))
    expect_s4_class(s, "QtlSumStats")
    expect_identical(GenomicRanges::start(s[[1L]]), sort(start(x[[1L]])))
    expect_identical(ldReference(s), ldReference(x))
    expect_identical(names(s), names(x))
    expect_s4_class(unique(x), "QtlSumStats")
    expect_identical(lengths(unique(x)), lengths(x))
    expect_s4_class(trim(x), "QtlSumStats")
})

test_that("a rebuild names an unnamed collection from its tuples", {
    data(qtlSumStatsMulticontextExample)
    x <- qtlSumStatsMulticontextExample
    unnamed <- `names<-`(x, NULL)
    expect_null(names(unnamed))
    expect_identical(names(endoapply(unnamed, identity)), names(x))
})

test_that("nestTupleRanges returns a split tuple's pieces to their own rows", {
    # A fit-less entry on two chromosomes, given one blockId, splits into two
    # rows sharing that whole identity; only the chromosome tells their
    # ranges apart.
    ids <- c("chr1:100:A:G", "chr1:200:A:G", "chr2:100:A:G")
    tl <- data.frame(variant_id = ids, pip = c(0.5, 0.3, 0.2))
    x <- GwasFineMappingResult(
        studyName = "g1",
        method = "susie",
        entry = list(FineMappingRow(ids, susieFit = list(), topLoci = tl)),
        blockId = "b1"
    )
    expect_identical(x$blockId, c("b1", "b1"))
    expect_equal(nrow(x), 2L)
    back <- nestTupleRanges(flattenTupleRanges(x), x)
    expect_equal(unname(lengths(back)), c(2L, 1L))
    expect_identical(
        as.character(unlist(GenomicRanges::seqnames(back), use.names = FALSE)),
        c("chr1", "chr1", "chr2")
    )
    # An emptied piece has no chromosome, and stays empty.
    flat <- flattenTupleRanges(x)
    kept <- flat[as.character(GenomicRanges::seqnames(flat)) == "chr1"]
    expect_equal(unname(lengths(nestTupleRanges(kept, x))), c(2L, 0L))
})

# ===========================================================================
# Identity columns are character; metadata; genomicRegion()
# ===========================================================================

test_that("an identity column must be character, and may hold NA", {
    # A bare GRangesList takes any table; building the collection from it
    # runs validity.
    grl <- GenomicRanges::GRangesList(a = .rtl_mk("chr1", 1:2))
    S4Vectors::mcols(grl)$study <- 1L
    expect_error(
        new(
            "RtlTestKid",
            grl,
            genome = "hg38",
            ldReference = NULL,
            qcOptions = list()
        ),
        "the `study` column must be character \\(got integer\\)"
    )
    withNa <- .rtl_makeKid()
    S4Vectors::mcols(withNa)$gwasContext <- c("c1", NA, "c3")
    expect_true(validObject(withNa))
})

test_that("mcols<- and its older spellings refuse a wrong-typed identity", {
    x <- .rtl_makeKid()
    expect_error(
        S4Vectors::mcols(x)$study <- 1:3,
        "the `study` column must be character \\(got integer\\)"
    )
    expect_error(
        S4Vectors::mcols(x) <- S4Vectors::DataFrame(blockId = c(1, 2, 3)),
        "the `blockId` column must be character \\(got numeric\\)"
    )
    expect_error(
        S4Vectors::values(x)$trait <- c(TRUE, FALSE, TRUE),
        "the `trait` column must be character \\(got logical\\)"
    )
    expect_error(
        S4Vectors::elementMetadata(x)$method <- factor(c("a", "b", "c")),
        "the `method` column must be character \\(got factor\\)"
    )
    # The refused assignments left the collection as it was.
    expect_identical(x, .rtl_makeKid())
    # Character identity values, and any other column, are stored.
    S4Vectors::mcols(x)$study <- c("a", "b", "c")
    S4Vectors::mcols(x)$n <- c(1.5, 2.5, 3.5)
    expect_equal(x$study, c("a", "b", "c"))
    expect_equal(x$n, c(1.5, 2.5, 3.5))
    expect_s4_class(x, "RtlTestKid")
    # Dropping the table leaves no identity column to check.
    S4Vectors::mcols(x) <- NULL
    expect_equal(ncol(x), 0L)
})

test_that("the per-variant metadata level is passed through untouched", {
    x <- .rtl_makeKid()
    perVariant <- S4Vectors::splitAsList(
        S4Vectors::DataFrame(score = seq_len(sum(lengths(x)))),
        factor(rep(names(x), lengths(x)), levels = names(x))
    )
    S4Vectors::mcols(x, level = "within") <- perVariant
    expect_equal(S4Vectors::mcols(x[[2L]])$score, 4:5)
    expect_equal(x$study, c("s1", "s2", "s3"))
})

test_that("$<- refuses an identity column of the wrong type", {
    x <- .rtl_makeKid()
    expect_error(
        x$study <- 1:3,
        "the `study` column must be character \\(got integer\\)"
    )
    expect_error(
        x$gwasTrait <- c(1, 2, 3),
        "the `gwasTrait` column must be character \\(got numeric\\)"
    )
    # Character identity values, and any other column, are taken as given.
    x$n <- c(1L, 2L, 3L)
    x$study <- c("a", "b", "c")
    expect_equal(x$study, c("a", "b", "c"))
    expect_equal(x$n, 1:3)
})

test_that(".withMetadata attaches a list as the collection's metadata", {
    x <- .rtl_makeKid()
    out <- pecotmr:::.withMetadata(x, list(source = "unit test"))
    expect_equal(S4Vectors::metadata(out), list(source = "unit test"))
    expect_identical(pecotmr:::.withMetadata(x, list()), x)
    expect_error(pecotmr:::.withMetadata(x, "not a list"), "metadata")
})

test_that("genomicRegion() is each row's span unless a region was stored", {
    x <- .rtl_makeKid()
    expect_equal(
        as.character(genomicRegion(x)),
        c("chr1:100-300", "chr1:1000-1100", "chr2:50-60")
    )
    stored <- GenomicRanges::GRanges(
        c("chr1", "chr1", "chr2"),
        IRanges::IRanges(c(1L, 901L, 1L), c(500L, 1500L, 100L))
    )
    x$region <- stored
    expect_identical(genomicRegion(x), stored)
    expect_length(genomicRegion(x[0]), 0L)
})

test_that("nesting a flattened trimmed collection leaves its fits' columns", {
    # A trimmed collection leaves its pip and credible-set columns to its
    # fits; flattening restores them, and re-nesting drops them again once
    # the fits give them back exactly.
    trimmed <- trimFineMappingResult(.fmLoadExample("qtlFineMappingExample"))
    recorded <- S4Vectors::mcols(trimmed)$derivedColumns[[1L]]
    expect_true(length(recorded) > 0L)
    flat <- flattenTupleRanges(trimmed)
    derived <- c("pip", "cs_95", "cs_95_purity")
    expect_true(all(derived %in% colnames(S4Vectors::mcols(flat))))
    nested <- nestTupleRanges(flat, trimmed)
    expect_false(any(derived %in% .fmStoredColumns(nested)))
    expect_equal(
        topLoci(nested, signalCutoff = 0),
        topLoci(trimmed, signalCutoff = 0)
    )
    # A credible-set column a verb changed no longer matches the fits, so it
    # is stored as it was changed.
    relabelled <- flat
    S4Vectors::mcols(relabelled)$cs_95 <- "susie_0"
    kept <- nestTupleRanges(relabelled, trimmed)
    expect_true("cs_95" %in% .fmStoredColumns(kept))
    expect_true(all(S4Vectors::mcols(unlist(kept))$cs_95 == "susie_0"))
})

# ---- Run-length storage of variant metadata ----------------------------------

test_that("a column is stored as an Rle only where that is smaller", {
    md <- S4Vectors::DataFrame(
        constant = rep(5, 10),
        varying = as.numeric(1:10),
        label = rep(c("a", "b"), each = 5),
        flag = c(rep(TRUE, 9), NA),
        f = factor(rep("x", 10))
    )
    out <- pecotmr:::.rtlRleWhereSmaller(
        md,
        c("constant", "varying", "label", "flag", "f", "absent")
    )
    expect_s4_class(out$constant, "Rle")
    expect_s4_class(out$label, "Rle")
    expect_s4_class(out$flag, "Rle")
    expect_true(is.numeric(out$varying))
    # A column with attributes (a factor) stays as it is.
    expect_identical(out$f, md$f)
    # Decoding gives the plain columns back exactly.
    gr <- GenomicRanges::GRanges("chr1", IRanges::IRanges(1:10, width = 1L))
    plain <- pecotmr:::.rtlPlainMcols(S4Vectors::`mcols<-`(gr, value = out))
    expect_identical(as.list(mcols(plain)), as.list(md))
    # A GRanges with nothing encoded passes through.
    expect_identical(pecotmr:::.rtlPlainMcols(gr), gr)
})

test_that("elements taken out of a collection join on the fast path", {
    # Run-length encoded columns are not plain vectors, so the first join
    # attempt declines them; decoded, they join as plain elements would.
    mk <- function(start, v) {
        GenomicRanges::GRanges(
            "chr1",
            IRanges::IRanges(start, width = 1L),
            x = v
        )
    }
    encoded <- list(mk(1:3, S4Vectors::Rle(c(1, 1, 2))), mk(4:5, c(3, 4)))
    plain <- list(mk(1:3, c(1, 1, 2)), mk(4:5, c(3, 4)))
    expect_null(pecotmr:::.rtlJoinPlainElements(encoded))
    expect_identical(
        pecotmr:::.rtlBindElements(encoded),
        pecotmr:::.rtlBindElements(plain)
    )
})
