# =============================================================================
# Joint-analysis engine (Phase 2; dev/jointSpecification-s4-refactor.md)
# -----------------------------------------------------------------------------
# Replaces the ~14 hand-written joint-dispatch leaf functions with: the uniform
# JointGroup contract (R/JointGroup.R), per-(dataForm, pipeline) `fitJointGroup`
# methods, one enumerator per (pattern, dataForm), one `.jointDispatchTable`
# wiring row per valid cell, and the `.runJointCell` engine.
#
# Identity model: a group's `conditions` data.frame (one row per Y/Z column)
# carries each fitted condition's (study, context, trait). The output row keying
# is DERIVED -- an axis that varies across conditions collapses to "joint" with
# members in jointStudies/jointContexts/jointTraits; a constant axis keeps its
# value. cross-context / cross-trait / cross-study are the single-varying-axis
# case; composed is >1 varying axis. Fitters are shared across patterns; only
# enumeration differs.
# =============================================================================

#' @include AllGenerics.R JointGroup.R
NULL

# ---- identity derivation ----------------------------------------------------

# A group's constant value on axis `ax` (study/context/trait), or NULL when the
# axis varies (jointed) so the prior lookup matches any value there.
# @noRd
.jointAxisVal <- function(ax, conditions) {
    u <- unique(as.character(conditions[[ax]]))
    if (length(u) > 1L) NULL else u[[1L]]
}

# The data-driven-prior LOOKUP key for a group's conditions: a varying (jointed)
# axis -> NULL (match-any, because the shared joint mr.mash fit lives on every
# per-context row), a constant axis -> its single value. Used only to find the
# mr.mash fit; the OUTPUT rows carry each condition's REAL (study, context,
# trait).
.jointPriorKey <- function(conditions) {
    list(
        study = .jointAxisVal("study", conditions),
        context = .jointAxisVal("context", conditions),
        trait = .jointAxisVal("trait", conditions)
    )
}

# The ";"-joined distinct members of a varying axis (the per-row provenance tag
# jointStudies/Contexts/Traits), or NA when the axis is constant.
.jointAxisMembers <- function(conditions, ax) {
    u <- unique(as.character(conditions[[ax]]))
    if (length(u) > 1L) str_flatten(u, ";") else NA_character_
}

# The joint key of a group over conditions `cond` (.JOINT_COLUMNS): what its
# rows record and what a lookup of its fit matches on.
# @noRd
.jointKeyOfConditions <- function(cond) {
    set_names(
        map(
            c("study", "context", "trait"),
            .jointAxisMembers,
            conditions = cond
        ),
        .JOINT_COLUMNS
    )
}

# Slice a fine-mapping per-method CV payload (.fmSliceCv output:
# list(samplePartition, prediction = list(<m>_predicted = sample x condition),
# performance = list(<m>_performance = condition x 6))) down to one condition r,
# so each per-context FineMappingRow carries that context's CV.
.fmSliceCvCondition <- function(cv, r) {
    if (is.null(cv)) {
        return(NULL)
    }
    c(
        list(samplePartition = cv$samplePartition),
        compact(list(
            prediction = if (!is.null(cv$prediction)) {
                map(cv$prediction, .fmCvSliceCol, r = r)
            },
            inner = if (length(cv$inner)) map(cv$inner, .fmCvSliceCol, r = r),
            performance = if (!is.null(cv$performance)) {
                map(cv$performance, .fmCvSliceRow, r = r)
            }
        ))
    )
}

# Slice a twas joint cvResult (.jointTwasCvResult output: list(samplePartition,
# predictions = sample x condition, metrics = condition x 6, foldFits)) to one
# condition r. The per-fold mr.mash fits span all conditions, so foldFits is
# shared unchanged.
.sliceTwasCvResultToCondition <- function(cvRes, r) {
    if (is.null(cvRes)) {
        return(NULL)
    }
    out <- list(
        samplePartition = cvRes$samplePartition,
        predictions = if (!is.null(cvRes$predictions)) {
            cvRes$predictions[, r, drop = TRUE]
        } else {
            NULL
        },
        metrics = if (!is.null(cvRes$metrics)) {
            cvRes$metrics[r, , drop = TRUE]
        } else {
            NULL
        },
        foldFits = cvRes$foldFits
    )
    if (!is.null(cvRes$inner)) out$inner <- cvRes$inner[, r]
    out
}

# The engine assembles one per-row RECORD per fitted entry: a named list whose
# names match the target collection constructor's parameters (see
# .jointEntryRecords()). The driver collects these into a plain list and
# construct() folds them into a collection via .buildJointResult(). Nothing here
# enumerates columns, so adding a column needs only that it be put in the
# record.

# --- Trait-position and fine-mapping-region provenance ----------------------
# Two DISTINCT per-row anchors, kept separate because they mean different things
# and diverge by input type:
#   traitPos = the bare trait position, NO cis-window. QtlDataset -> the trait's
#              own phenotype rowRanges; QtlSumStats -> the SUPPLIED `traitPos`
#              column (NULL when absent -- the true position cannot be inferred
#              from summary statistics alone).
#   region   = the fine-mapping window. QtlDataset -> traitPos +/- cisWindow;
#              QtlSumStats -> the tuple's own `region`: the window it was
#              given, or the span of its variants as first built, before QC
#              (a pipeline's cisWindow sets it from traitPos first).
# Each returns a length-1 GRanges, or NULL when the anchor is unavailable (the
# accumulator / builder then records a chrUn sentinel). A row is named by its
# whole (study, context, trait) tuple: a QtlSumStats can carry the same
# (context, trait) in several studies, each with its own position and window.
# A QtlDataset holds one study, so `study` has nothing to choose there; a
# MultiStudyQtlDataset's individual-level study answers for itself.
#' @importFrom rlang try_fetch
.traitPosFor <- function(data, study, context, trait) {
    if (.isMultiStudyComponent(data, study)) {
        return(.traitPosFor(data[[study]], study, context, trait))
    }
    if (methods::is(data, "QtlDataset")) {
        se <- try_fetch(
            .qtlContextSe(data, context = context),
            error = function(cnd) NULL
        )
        if (is.null(se)) {
            return(NULL)
        }
        rr <- SummarizedExperiment::rowRanges(se)
        if (!is_in(trait, names(rr))) {
            return(NULL)
        }
        return(GenomicRanges::granges(rr[trait])[1L])
    }
    if (methods::is(data, "QtlSumStats")) {
        # colnames(), not names(): a collection's names() are its GRangesList
        # ELEMENT names (empty here), while the per-row columns live in mcols.
        # Reading names() made this guard always fire, so the whole branch
        # below was dead and every sumstats-derived row fell back to the
        # chrUn sentinel instead of its real trait position.
        if (!is_in("traitPos", colnames(data))) {
            return(NULL)
        }
        idx <- .qssTupleRows(data, study, context, trait)
        if (length(idx) == 0L) {
            return(NULL)
        }
        # traitPos is a GRanges column and `idx` came from which(), so this
        # is always a length-1 range.
        tp <- data$traitPos[idx[[1L]]]
        return(GenomicRanges::granges(tp)[1L])
    }
    NULL
}

.fitRegionFor <- function(data, study, context, trait, cisWindow = NULL) {
    if (.isMultiStudyComponent(data, study)) {
        return(.fitRegionFor(data[[study]], study, context, trait, cisWindow))
    }
    if (methods::is(data, "QtlDataset")) {
        tp <- .traitPosFor(data, study, context, trait)
        if (is.null(tp)) {
            return(NULL)
        }
        w <- if (is.null(cisWindow)) 0L else as.integer(cisWindow)
        return(GenomicRanges::GRanges(
            as.character(GenomicRanges::seqnames(tp))[[1L]],
            IRanges::IRanges(
                max(1L, GenomicRanges::start(tp) - w),
                GenomicRanges::end(tp) + w
            )
        ))
    }
    if (methods::is(data, "QtlSumStats")) {
        idx <- .qssTupleRows(data, study, context, trait)
        if (length(idx) == 0L) {
            return(NULL)
        }
        return(.rowRegionAt(data, idx[[1L]]))
    }
    NULL
}

# Whether `study` is one of a MultiStudyQtlDataset's individual-level studies.
# @noRd
.isMultiStudyComponent <- function(data, study) {
    methods::is(data, "MultiStudyQtlDataset") && is_in(study, names(data))
}

# The rows of a QtlSumStats holding one (study, context, trait) tuple.
# @noRd
.qssTupleRows <- function(data, study, context, trait) {
    which(
        as.character(data$study) == study &
            as.character(data$context) == context &
            as.character(data$trait) == trait
    )
}

# Vectorised per-row anchors for the pushRow builders: map the scalar helper
# over aligned (study, context, trait) vectors and assemble ONE GRanges of
# length n, using a chrUn sentinel where the anchor is unavailable. Built from
# plain chr/start/end vectors so mixed seqlevels never trip seqinfo merging.
.anchorVector <- function(
    data,
    studies,
    contexts,
    traits,
    kind = c("traitPos", "region"),
    cisWindow = NULL
) {
    kind <- arg_match(kind)
    anchors <- map(
        seq_along(traits),
        .jointAnchorAt,
        data = data,
        studies = studies,
        contexts = contexts,
        traits = traits,
        kind = kind,
        cisWindow = cisWindow
    )
    anyFound <- any(map_lgl(anchors, "found"))
    chrs <- map_chr(anchors, "chr")
    starts <- map_int(anchors, "start")
    ends <- map_int(anchors, "end")
    # Nothing resolved (e.g. a QtlSumStats with no supplied traitPos): return
    # NULL so the builder omits the column entirely and traitPosition()
    # reports an empty GRanges, rather than a column full of chrUn sentinels.
    if (!anyFound) {
        return(NULL)
    }
    GenomicRanges::GRanges(
        chrs,
        IRanges::IRanges(start = starts, end = pmax(ends, starts))
    )
}

# One trait's anchor, or the chrUn sentinel when it does not resolve. `found`
# records which it was, so the caller can tell "nothing resolved" from "every
# anchor really is chrUn:1-1".
# @noRd
.jointAnchorAt <- function(
    i,
    data,
    studies,
    contexts,
    traits,
    kind,
    cisWindow
) {
    g <- if (kind == "traitPos") {
        .traitPosFor(data, studies[[i]], contexts[[i]], traits[[i]])
    } else {
        .fitRegionFor(
            data,
            studies[[i]],
            contexts[[i]],
            traits[[i]],
            cisWindow
        )
    }
    if (is.null(g)) {
        return(list(found = FALSE, chr = "chrUn", start = 1L, end = 1L))
    }
    list(
        found = TRUE,
        chr = as.character(GenomicRanges::seqnames(g))[[1L]],
        start = GenomicRanges::start(g)[[1L]],
        end = GenomicRanges::end(g)[[1L]]
    )
}

# ---- fitters (fitJointGroup) ------------------------------------------------

# The window a joint group was analysed over. An explicit region wins; failing
# that the group's traits define it, as the union span of their own cis
# windows -- one joint fit over several traits covers all of them.
# @noRd
.jointGroupWindow <- function(data, cond, args) {
    explicit <- .asAnalysisWindow(args$region)
    if (!is.null(explicit)) {
        return(explicit)
    }
    per <- try_fetch(
        .anchorVector(
            data,
            as.character(cond$study),
            as.character(cond$context),
            as.character(cond$trait),
            "region",
            args$cisWindow
        ),
        error = function(cnd) NULL
    )
    if (is.null(per) || length(per) == 0L) {
        return(NULL)
    }
    range(per)[1L]
}


# Per-variant allele frequency for a joint group's design matrix, or NULL.
#
# The univariate/RSS paths pass `af` into postprocessFinemappingFits(); the
# joint ones did not, so every mvsusie / fsusie row exported af = NA (and
# therefore maf = NA) even though the genotypes were right there. The window is
# taken from the fit's OWN variants rather than a trait cis-window: a joint
# group spans several traits, so no single trait's window describes X.
#
# A cross-study group carries its own, one column per condition, since its
# conditions are different studies' samples and it was read from no one block.
# @noRd
.jointAfForGroup <- function(g, block) {
    if (!is(g, "IndividualJointGroup")) {
        return(NULL)
    }
    if (length(.jgAf(g)) > 0L) {
        return(.jgAf(g))
    }
    if (is.null(block$af)) {
        return(NULL)
    }
    block$af[match(colnames(.jgX(g)), colnames(block$X))]
}


# (individual, fine-mapping) -> mvSuSiE joint fit + honest per-fold CV prior.
setMethod(
    "fitJointGroup",
    signature("IndividualJointGroup", "FmJointPipeline"),
    function(group, pipeline, token, args) {
        cfg <- .jpConfig(pipeline)
        Xc <- .jgX(group)
        Yc <- .jgY(group)
        nCond <- ncol(Yc)
        if (identical(token, "fsusie")) {
            return(.jointFitFsusie(group, Xc, Yc, nCond, cfg, args))
        }
        if (!identical(token, "mvsusie")) {
            msg <- glue(
                "fitJointGroup(IndividualJointGroup, FmJointPipeline): ",
                "unsupported token '{token}' ",
                "(expected 'mvsusie' or 'fsusie')."
            )
            abort(msg)
        }
        .jointFitMvsusie(group, Xc, Yc, nCond, cfg, args, token)
    }
)

# fsusie joint fit (functional SuSiE over the trait domain; individual-level,
# cross-trait). Keep the first post-processed entry for this joint fit.
#
# The credible-set arguments supply what .fmOwnedEngineArgs("fsusieR::susiF")
# says is supplied: these are refused in FsusieOptions, so the pipeline is
# their only source. They are fitFsusie() formals, so .splitMethodArgs()
# routes them past the constructor that refuses them.
#
# The functional fit is collapsed to a variants x features weight matrix now
# (trimming later drops fitted_wc) and stored on $coef, so a trimmed fit can
# still yield TWAS weights.
#
# Returns ONE entry for the whole joint fit, unlike mvsusie's
# one-per-condition. mvsusie's posteriors carry a conditions axis, so
# .fmSliceCond() gives each condition its own 2-D slice and N rows partition
# the fit at no cost. An fsusie fit has no such axis: each trait is a POSITION
# on a shared functional grid, so `fitted_func` / `cred_band` / `outing_grid`
# describe all traits at once and cannot be sliced per trait. One row per
# trait would therefore store N copies of the same curve.
#
# The trait list itself is not lost -- every row carries the full joint
# membership in its `jointTraits` column. Only the grid POSITIONS are
# unrecoverable from that, and they are what maps a curve position back to a
# trait, so they ride on the fit.
# @noRd
.jointFitFsusie <- function(group, Xc, Yc, nCond, cfg, args) {
    if (length(.jgTraitPos(group)) != nCond) {
        msg <- glue(
            "fitJointGroup: fsusie requires per-trait positions ('pos'); ",
            "it is cross-trait individual-level only."
        )
        abort(msg)
    }
    verbose <- if (is.null(cfg$verbose)) 1 else cfg$verbose
    fit <- if (.jointFitsFullData(cfg)) {
        .jointFsusieFullFit(group, Xc, Yc, cfg, args)
    } else {
        NULL
    }
    cvM <- .jointFsusieCv(Xc, Yc, group, cfg, args, verbose)
    entry <- .jointFsusieEntry(
        r = 1L,
        fit = fit,
        cvM = cvM,
        Xc = Xc,
        cfg = cfg,
        af = args$af,
        region = args$region
    )
    if (!is.null(fit)) {
        entry@susieFit$trait_positions <- .jgTraitPos(group)
    }
    list(entry)
}

# The full-data fSuSiE fit of one joint group, with its functional fit
# collapsed to a variants x features weight matrix on $coef.
# @noRd
.jointFsusieFullFit <- function(group, Xc, Yc, cfg, args) {
    csp <- cfg$credibleSetParam
    fitArgs <- .fmMergeUserArgs(
        list(
            X = Xc,
            Y = Yc,
            pos = .jgTraitPos(group),
            maxNumSingleEffects = csp$maxNumSingleEffects,
            covLev = csp$coverage,
            minPurity = csp$minAbsCorr
        ),
        args$methodArgs[["fsusie"]]
    )
    fitFsusieArgs <- .splitMethodArgs(fitFsusie, fitArgs)
    raw <- exec(fitFsusie, !!!fitFsusieArgs)
    list_assign(
        raw,
        coef = try_fetch(
            fsusieWeights(fsusieFit = raw, variantIds = colnames(Xc)),
            error = function(cnd) NULL
        )
    ) |>
        .setFinemappingFitClass("fsusie")
}

# Per-fold fsusie CV slice, or NULL when CV is disabled.
# @noRd
.jointFsusieCv <- function(Xc, Yc, group, cfg, args, verbose) {
    cv <- cfg$crossValidationParam %||% list()
    cvFolds <- cv$folds %||% 0L
    if (cvFolds <= 1L) {
        return(NULL)
    }
    cv <- .fmWeightsCv(
        Xc,
        Yc,
        "fsusie",
        args$methodArgs,
        cvFolds,
        samplePartition = cfg$crossValidationParam$samplePartition,
        nestedData = args$nestedData,
        coverage = cfg$credibleSetParam$coverage,
        pos = .jgTraitPos(group),
        verbose = verbose,
        BPPARAM = cv$BPPARAM %||% SerialParam(),
        seed = cfg$seed
    )
    .fmSliceCv(cv, "fsusie")
}

# One fsusie per-condition (trait) FineMappingRow, with its CV slice attached.
# @noRd
.jointFsusieEntry <- function(
    r,
    fit,
    cvM,
    Xc,
    cfg,
    credibleSetParam,
    fitRetention,
    af = NULL,
    region = NULL
) {
    bare <- if (is.null(fit)) {
        .fmCvOnlyRow()
    } else {
        .fmPostprocessOne(
            fit = fit,
            method = "fsusie",
            dataX = Xc,
            dataY = NULL,
            af = af,
            region = region,
            conditionIdx = r,
            csInput = "fsusie",
            credibleSetParam = cfg$credibleSetParam,
            fitRetention = cfg$fitRetention
        )
    }
    e <- if (is.null(cvM)) {
        bare
    } else {
        .fmAttachCv(bare, .fmSliceCvCondition(cvM, r))
    }
    e
}

# Screen the conditions, fit mvSuSiE to the survivors, then emit one
# entry per original condition (NULL for screened-out columns).
# @noRd
.jointFitMvsusie <- function(group, Xc, Yc, nCond, cfg, args, token) {
    ddCut <- if (is.null(cfg$dataDrivenPriorWeightsCutoff)) {
        1e-10
    } else {
        cfg$dataDrivenPriorWeightsCutoff
    }
    verbose <- if (is.null(cfg$verbose)) 1 else cfg$verbose
    keep <- .jointMvSerScreen(Xc, Yc, nCond, args, verbose)
    if (is.null(keep)) {
        return(vector("list", nCond))
    }
    survivors <- which(keep)
    xy <- .jointMvFitRows(Xc, Yc[, survivors, drop = FALSE])
    fitted <- .jointMvFit(
        group,
        xy$X,
        xy$Y,
        cfg,
        list_assign(args, methodArgs = .jointMvMethodArgs(args, token)),
        ddCut,
        verbose,
        token
    )
    map(
        seq_len(nCond),
        .jointMvEntry,
        fitted = fitted,
        Xc = Xc,
        Yc = Yc,
        keep = keep,
        survivors = survivors,
        cfg = cfg,
        token = token,
        af = args$af,
        region = args$region
    )
}

# The rows a joint fit is given: those observing at least one of the
# conditions it fits. A cross-study group's rows each observe one study, so a
# study the screen drops leaves rows that observe nothing. Every row of any
# other group observes every condition, and the group is passed on as it is.
# @noRd
.jointMvFitRows <- function(Xc, Ys) {
    observed <- rowSums(!is.na(Ys)) > 0L
    if (all(observed)) {
        return(list(X = Xc, Y = Ys))
    }
    list(
        X = Xc[observed, , drop = FALSE],
        Y = Ys[observed, , drop = FALSE]
    )
}

# The run's per-method options, the mvSuSiE method's (`token`) `standardize`
# defaulting to FALSE when the residualizer scaled X and Y within each study
# (`ResidualizationParam(scaleResiduals = TRUE)`, the default), so the shared
# prior components describe per-SD effects. mvsusieR's own standardization
# scales each outcome's prior by sd(y) / sqrt(n): on studies of unequal size,
# its shared components would mean equal effects on the z scale, letting the
# smaller study's per-SD effect be sqrt(n_large / n_small) times larger. Where
# every condition has the same samples the two agree. A user's own
# `standardize` wins.
# @noRd
.jointMvMethodArgs <- function(args, token) {
    methodArgs <- args$methodArgs %||% list()
    user <- as.list(methodArgs[[token]] %||% list())
    scaled <- .qtlScaleResiduals(args$residualizationParam)
    if (!scaled || is_in("standardize", names(user))) {
        return(args$methodArgs)
    }
    unscaled <- set_names(list(list_assign(user, standardize = FALSE)), token)
    list_assign(methodArgs, !!!unscaled)
}

# SER pre-screen mask over the conditions: TRUE-all when no screen, the survivor
# mask when active, or NULL to signal < 2 survivors (skip the whole joint).
# @noRd
.jointMvSerScreen <- function(Xc, Yc, nCond, args, verbose) {
    if (!.fmScreenActive(args$pipCutoffToSkip)) {
        return(rep(TRUE, nCond))
    }
    keep <- as.logical(.fmSerScreenColumns(Xc, Yc, args$pipCutoffToSkip))
    if (sum(keep) < 2L) {
        if (verbose >= 1) {
            inform(glue(
                "Skipping mvsusie joint fit: < 2 of {nCond} conditions pass ",
                "the SER pre-screen."
            ))
        }
        return(NULL)
    }
    if (sum(keep) < nCond && verbose >= 1) {
        inform(glue(
            "mvsusie joint fit: SER pre-screen kept {sum(keep)} of ",
            "{nCond} conditions."
        ))
    }
    keep
}

# Fit the mvSuSiE method `token` over the surviving conditions with the
# data-driven reweighted prior, returning list(fit, cvM).
# @noRd
.jointMvFit <- function(group, Xc, Ys, cfg, args, ddCut, verbose, token) {
    key <- .jointPriorKey(.jgConditions(group))
    mvFitParts <- .fmLookupMrmashFit(
        args$mrmashPrior,
        key$study,
        key$trait,
        context = key$context,
        conditionNames = colnames(Ys)
    )
    mvCv <- .fmLookupMrmashCv(
        args$mrmashPrior,
        key$study,
        key$trait,
        context = key$context,
        conditionNames = colnames(Ys)
    )
    mvPrior <- .buildMvsusieReweightedPrior(mvFitParts, colnames(Ys), ddCut)
    fit <- if (.jointFitsFullData(cfg)) {
        .jointMvFullFit(Xc, Ys, cfg, args, mvPrior, token)
    } else {
        NULL
    }
    cvM <- .jointMvCv(
        Xc,
        Ys,
        cfg,
        args,
        mvPrior,
        mvFitParts,
        mvCv,
        ddCut,
        verbose,
        token
    )
    list(fit = fit, cvM = cvM)
}

# The full-data fit of the mvSuSiE method `token` on one joint group, under
# the reweighted prior.
# @noRd
.jointMvFullFit <- function(Xc, Ys, cfg, args, mvPrior, token) {
    mvBaseArgs <- c(
        list(
            X = Xc,
            Y = Ys,
            prior_variance = mvPrior$priorVariance,
            coverage = cfg$credibleSetParam$coverage
        ),
        compact(list(residual_variance = mvPrior$residualVariance))
    )
    fitArgs <- .fmMergeUserArgs(mvBaseArgs, args$methodArgs[[token]])
    fitMvsusieArgs <- .splitMethodArgs(fitMvsusie, fitArgs)
    exec(fitMvsusie, !!!fitMvsusieArgs) |>
        .setFinemappingFitClass(token)
}

# Whether a joint run fits the full data as well as cross-validating, from the
# CrossValidationParam's fitFullData (TRUE when unset).
# @noRd
.jointFitsFullData <- function(cfg) {
    isTRUE(cfg$crossValidationParam$fitFullData %||% TRUE)
}

# Per-fold CV slice of the mvSuSiE method `token` (reusing the mr.mash prior
# per fold), or NULL.
# @noRd
.jointMvCv <- function(
    Xc,
    Ys,
    cfg,
    args,
    mvPrior,
    mvFitParts,
    mvCv,
    ddCut,
    verbose,
    token
) {
    cv <- cfg$crossValidationParam %||% list()
    cvFolds <- cv$folds %||% 0L
    if (cvFolds <= 1L) {
        return(NULL)
    }
    sp <- cfg$crossValidationParam$samplePartition %||% mvCv$samplePartition
    mvPriorCv <- .fmBuildMvsusiePriorCv(mvCv, mvFitParts, colnames(Ys), ddCut)
    cv <- .fmWeightsCv(
        Xc,
        Ys,
        token,
        args$methodArgs,
        cvFolds,
        samplePartition = sp,
        coverage = cfg$credibleSetParam$coverage,
        verbose = verbose,
        nestedData = args$nestedData,
        mvPrior = mvPrior,
        mvPriorCv = mvPriorCv,
        BPPARAM = cv$BPPARAM %||% SerialParam(),
        seed = cfg$seed
    )
    .fmSliceCv(cv, token)
}

# One per-condition entry of the mvSuSiE method `token` (NULL for a
# screened-out column), sliced at the condition's position in the fitted
# survivor set + its CV slice. Its credible sets' purity and its allele
# frequencies are the condition's own: read on the samples that observe it,
# which for a cross-study group are its study's alone.
# @noRd
.jointMvEntry <- function(
    i,
    fitted,
    Xc,
    Yc,
    keep,
    survivors,
    cfg,
    token,
    af = NULL,
    region = NULL
) {
    if (!keep[i]) {
        return(NULL)
    }
    r <- match(i, survivors)
    bare <- if (is.null(fitted$fit)) {
        .fmCvOnlyRow()
    } else {
        .fmPostprocessOne(
            fit = fitted$fit,
            method = token,
            dataX = .jointConditionX(Xc, Yc, i),
            dataY = NULL,
            af = if (is.matrix(af)) af[, i] else af,
            region = region,
            conditionIdx = r,
            csInput = "X",
            credibleSetParam = cfg$credibleSetParam,
            fitRetention = cfg$fitRetention
        )
    }
    e <- if (is.null(fitted$cvM)) {
        bare
    } else {
        .fmAttachCv(bare, .fmSliceCvCondition(fitted$cvM, r))
    }
    e
}

# The genotypes of the samples observing condition `i`: all of them, except in
# a cross-study group, where each study's samples observe its own condition.
# @noRd
.jointConditionX <- function(Xc, Yc, i) {
    observed <- !is.na(Yc[, i])
    if (all(observed)) {
        return(Xc)
    }
    Xc[observed, , drop = FALSE]
}

# (sumstats, fine-mapping) -> mvSuSiE-rss joint fit. RSS has no sample folds and
# no fsusie variant.
setMethod(
    "fitJointGroup",
    signature("SumStatsJointGroup", "FmJointPipeline"),
    function(group, pipeline, token, args) {
        if (identical(token, "fsusie")) {
            abort(
                "fsusie has no RSS variant; it requires individual-level input."
            )
        }
        if (!identical(token, "mvsusie")) {
            msg <- glue(
                "fitJointGroup(SumStatsJointGroup, FmJointPipeline): ",
                "unsupported token '{token}' (expected 'mvsusie')."
            )
            abort(msg)
        }
        cfg <- .jpConfig(pipeline)
        # Derived ONCE here and threaded down: .jointRssEntry runs per
        # condition, so deriving inside it would rebuild the same LD for
        # every column of Z.
        ld <- .rssConditionLd(
            .jointRssStat(group),
            .jgLdRef(group),
            "jointEngine"
        )
        fitted <- .jointFitMvsusieRss(group, ld, cfg, args, token)
        # One per-condition entry (RSS has no sample folds), the credible
        # sets' purity read on the references the fit weighed
        entries <- map(
            seq_len(ncol(.jgZ(group))),
            .jointRssEntry,
            fit = fitted$fit,
            ld = .jointRssPurityLd(ld, fitted$fitLd, fitted$fit),
            cfg = cfg,
            token = token,
            region = args$region
        )
        .jointRssRecordFallback(entries, fitted, .jointRssParam(cfg))
    }
)

# The run's SusieRssParam, which the joint summary-statistics fits read as
# susie_rss's fits do; its defaults when the run gives none.
# @noRd
.jointRssParam <- function(cfg) {
    cfg$susieRssParam %||% SusieRssParam()
}

# Each condition's entry with the SER-fallback decision recorded on it, as
# .fmRssRecordFallback() records it for a susie_rss fit, when the run asks
# for the fallback (SusieRssParam's serFallback).
# @noRd
.jointRssRecordFallback <- function(entries, fitted, rssParam) {
    if (!isTRUE(rssParam$serFallback)) {
        return(entries)
    }
    # nocov start: needs an mvsusieR that fits across studies, which no
    # release does yet. Remove the marks once one does.
    map(
        entries,
        .fmRssRecordFallback,
        f = fitted,
        keepFullFit = rssParam$keepFullFit
    )
    # nocov end
}

# A summary-statistics group's statistics, as the RSS fits read them.
# @noRd
.jointRssStat <- function(group) {
    list(
        z = .jgZ(group),
        n = .jgN(group),
        variantNames = .jgVariantIds(group),
        sampleGroups = .jgConditions(group)$study
    )
}

# The heritability of each condition of a summary-statistics group under the
# run's settled `h2` (`spec`), as for one QtlSumStats row (.fmRssH2()): its
# H2Estimate row's, or its estimate on the condition's z-scores and LD (`ld`,
# .rssConditionLd()); NA where it has none. NULL without `spec`.
# @noRd
.jointRssH2 <- function(group, ld, spec, label) {
    if (is.null(spec)) {
        return(NULL)
    }
    stat <- .rssCarriedStat(.jointRssStat(group), ld)
    map_dbl(
        seq_len(ncol(stat$z)),
        .jointConditionH2,
        stat = stat,
        cond = .jgConditions(group),
        ld = ld,
        refs = .jgLdRef(group),
        spec = spec,
        label = label
    )
}

# One condition's heritability (.jointRssH2()), on its LD's matrix or
# factor.
# @noRd
.jointConditionH2 <- function(r, stat, cond, ld, refs, spec, label) {
    source <- if (is.null(ld$X)) {
        list(R = if (is.list(ld$R)) ld$R[[r]] else ld$R)
    } else {
        list(ldFactor = if (is.list(ld$X)) ld$X[[r]] else ld$X)
    }
    ref <- if (.jgIsPerConditionLd(refs)) refs[[r]] else refs
    n <- rep_len(as.numeric(stat$n), ncol(stat$z))[[r]]
    h2 <- .h2ForTrait(
        spec,
        .h2TupleKey(cond$study[[r]], cond$context[[r]], cond$trait[[r]]),
        label,
        .h2SumStatsFit,
        list(
            z = stat$z[, r],
            n = rep(n, nrow(stat$z)),
            ld = c(source, list(nSamples = .ldRefNoiseN(ref))),
            label = label,
            ldReference = ref,
            ids = .rssStatVariantIds(stat, label)
        )
    )
    h2 %||% NA_real_
}

# mvSuSiE-RSS joint fit of the method `token` over summary statistics, with
# the data-driven reweighted prior (.jointMvsusieRssArgs()), conditioned on
# its LD references as the run's SusieRssParam sets (.jointRssArgs()). `ld`
# is the group's LD (.rssConditionLd()): one matrix or factor, or one per
# condition when its studies are each on their own reference, fitted as
# different samples with each condition's sample size; with estimated
# mixture weights, the fit reads the mixtures' panels (.jointRssFitLd()).
# Returns the class-tagged fit, or with serFallback the single-effect fit it
# falls back to, as .fmRssSerFallback() gives them, and the LD the fit read
# (`fitLd`).
# @noRd
.jointFitMvsusieRss <- function(group, ld, cfg, args, token) {
    rssParam <- .jointRssParam(cfg)
    fitLd <- .jointRssFitLd(group, ld, rssParam)
    fitArgs <- .fmMergeUserArgs(
        .jointMvsusieRssArgs(group, ld, fitLd, cfg, args),
        args$methodArgs[[token]]
    )
    fit <- .rssQuietMissingZ(exec(
        .fitMvsusieRss,
        !!!.splitMethodArgs(fitMvsusieRss, fitArgs),
        rssArgs = .jointRssArgs(group, rssParam)
    ))
    fitClass <- str_c(token, "Rss")
    fallback <- .fmRssSerFallback(
        .setFinemappingFitClass(fit, fitClass),
        rssParam,
        fitClass = fitClass
    )
    c(fallback, list(fitLd = fitLd))
}

# The joint mvSuSiE-RSS fit's arguments before the run's own for the method:
# the z-scores `ld` carries (.rssFitZ()), the LD the fit reads (`fitLd`),
# and the data-driven reweighted prior (.jointMvsusieRssPrior()), whose
# mr.mash fit's residual covariance is the Y covariance (varY), zero between
# references, whose correlations mvsusie_rss reads; without a fit,
# mvsusie_rss estimates them from the near-null z-scores. With the run's
# `h2`, the residual variance is each condition's 1 - h2, as SuSiE-RSS's,
# which mvsusie_rss gives those correlations; without it, varY's.
# @noRd
.jointMvsusieRssArgs <- function(group, ld, fitLd, cfg, args) {
    mvPrior <- .jointMvsusieRssPrior(group, cfg, args)
    residual <- .rssMaskBetweenRefs(mvPrior$residualVariance, ld$group)
    residualVariance <- .rssResidualVariances(
        .jointRssH2(group, ld, cfg$h2, "fitJointGroup(SumStatsJointGroup)")
    )
    list(
        Z = .rssFitZ(.jointRssStat(group), ld),
        N = ld$n %||% as.numeric(stats::median(.jgN(group))),
        prior_variance = mvPrior$priorVariance,
        coverage = cfg$credibleSetParam$coverage
    ) |>
        c(compact(list(
            R = fitLd$R,
            X = fitLd$X,
            sample_groups = ld$group,
            residual_variance = residualVariance,
            varY = residual
        )))
}

# The data-driven reweighted mvSuSiE prior of a summary-statistics group,
# from the run's mr.mash fit of its conditions.
# @noRd
.jointMvsusieRssPrior <- function(group, cfg, args) {
    key <- .jointPriorKey(.jgConditions(group))
    mvFitParts <- .fmLookupMrmashFit(
        args$mrmashPrior,
        key$study,
        key$trait,
        context = key$context,
        conditionNames = colnames(.jgZ(group))
    )
    .buildMvsusieReweightedPrior(
        mvFitParts,
        colnames(.jgZ(group)),
        cfg$dataDrivenPriorWeightsCutoff %||% 1e-10
    )
}

# The LD-reference settings of the run's SusieRssParam that the joint RSS
# fit takes and MvsusieRssOptions() refuses: mvsusie_rss's R_finite
# (.jointRssRFinite()), R_mismatch and control, each only when it is set,
# so a fit without them asks nothing of an mvsusie_rss that predates them.
# @noRd
.jointRssArgs <- function(group, rssParam) {
    list(
        R_finite = .jointRssRFinite(group, rssParam),
        R_mismatch = if (!identical(rssParam$rMismatch, "none")) {
            rssParam$rMismatch
        },
        control = .rssControlList(rssParam$control)
    )
}

# The reference sizes of the joint RSS fit's finite-reference correction
# (mvsusie_rss's R_finite), each condition's reference's resolved as
# .fmResolveRFinite() resolves susie_rss's: one per condition, or a list
# with one element per condition when a mixture's panels each have their
# own (estimated mixture weights). NULL when the correction is off.
# @noRd
.jointRssRFinite <- function(group, rssParam) {
    sizes <- map(
        .jointConditionRefs(group),
        .fmResolveRFinite,
        rFinite = rssParam$rFinite,
        serFallback = rssParam$serFallback,
        rMismatch = rssParam$rMismatch,
        estimateMixtureWeights = rssParam$estimateMixtureWeights
    )
    if (any(lengths(sizes) > 1L)) {
        # nocov start: a mixture's panels each with a size need an mvsusieR
        # that fits across studies, which no release does yet. Remove the
        # marks once one does.
        return(sizes)
        # nocov end
    }
    list_c(sizes)
}

# Each condition's LD reference (.jgLdRefAt()).
# @noRd
.jointConditionRefs <- function(group) {
    map(seq_len(ncol(.jgZ(group))), .jgLdRefAt, g = group)
}

# The LD the joint RSS fit reads: `ld` (.rssConditionLd()), or, when the fit
# estimates the weights of GenotypeMixture references (SusieRssParam's
# estimateMixtureWeights), with each such condition's LD replaced by a list
# of its reference's panels (.jointRssPanels()).
# @noRd
.jointRssFitLd <- function(group, ld, rssParam) {
    refs <- .jointConditionRefs(group)
    if (
        !isTRUE(rssParam$estimateMixtureWeights) ||
            !any(map_lgl(refs, .ldIsMixtureRef))
    ) {
        return(ld)
    }
    # nocov start: estimating a mixture's weights needs an mvsusieR that fits
    # across studies, which no release does yet. Remove the marks once one
    # does.
    useFactor <- !is.null(ld$X)
    replace(
        ld,
        if (useFactor) "X" else "R",
        list(.jointRssPanels(group, ld, refs, useFactor))
    )
    # nocov end
}

# Each condition's LD for a fit that estimates mixture weights
# (.jointRssFitLd()): its GenotypeMixture reference's panels -- each one's
# matrix, or with `useFactor` its factor -- over the statistics' variants
# for the group's one reference (as .rssOneLd() reads it), else laid on them
# as .rssGroupLd() lays each reference's LD (.rssGroupPanels()); its LD in
# `ld` for any other reference.
# @noRd
.jointRssPanels <- function(group, ld, refs, useFactor) {
    # nocov start: reached only from .jointRssFitLd(), with an mvsusieR that
    # fits across studies, which no release does yet. Remove the marks once
    # one does.
    ids <- .jgVariantIds(group)
    if (is.null(ld$group)) {
        panels <- .ldPanelsFromRef(
            refs[[1L]],
            ids,
            "jointEngine",
            useFactor = useFactor
        )
        return(rep(list(panels), length(refs)))
    }
    refGroups <- .rssRefGroups(refs)
    panels <- map(
        seq_len(max(refGroups)),
        .rssGroupPanels,
        groups = refGroups,
        refs = refs,
        Z = as.matrix(.jgZ(group)),
        ids = ids,
        label = "jointEngine",
        useFactor = useFactor
    )
    map2(panels[refGroups], if (useFactor) ld$X else ld$R, `%||%`)
    # nocov end
}

# The LD each condition's credible sets' purity reads (.jointRssEntry()):
# `ld`, or, where the fit estimated mixture weights (`fit$omega_weights`,
# one set for each group of conditions on the same samples), the panels it
# read (`fitLd`, .jointRssFitLd()) mixed with the weights of the
# condition's group (.rssMixedPanels()).
# @noRd
.jointRssPurityLd <- function(ld, fitLd, fit) {
    if (is.null(fit$omega_weights)) {
        return(ld)
    }
    # nocov start: a fit with mixture weights needs an mvsusieR that fits
    # across studies, which no release does yet. Remove the marks once one
    # does.
    useFactor <- !is.null(fitLd$X)
    conditionLd <- if (useFactor) fitLd$X else fitLd$R
    group <- ld$group %||% rep(1L, length(conditionLd))
    mixed <- map2(
        conditionLd[match(unique(group), group)],
        fit$omega_weights,
        .rssMixedPanels,
        useFactor = useFactor
    )
    replace(ld, if (useFactor) "X" else "R", list(mixed[group]))
    # nocov end
}

# One RSS per-condition FineMappingRow of the mvSuSiE method `token`, its
# credible sets' purity read on the condition's own LD (`ld`,
# .rssConditionLd()) -- its study's, where the group's studies are each on
# their own reference: from its matrix (csInput = "Xcorr") or its factor
# (csInput = "X", never subsampled, the fit being tagged "mvsusieRss").
# `credibleSetParam` / `fitRetention` come off `cfg`, which is what the caller
# supplies; they were also declared as formals with no defaults, so nothing
# could ever have passed them without erroring. `group` was unused too.
# @noRd
.jointRssEntry <- function(r, fit, ld, cfg, token, region = NULL) {
    useFactor <- !is.null(ld$X)
    conditionLd <- if (useFactor) ld$X else ld$R
    .fmPostprocessOne(
        fit = fit,
        method = token,
        dataX = if (is.list(conditionLd)) conditionLd[[r]] else conditionLd,
        dataY = NULL,
        region = region,
        conditionIdx = r,
        csInput = if (useFactor) "X" else "Xcorr",
        credibleSetParam = cfg$credibleSetParam,
        fitRetention = cfg$fitRetention
    )
}

# Select the list element whose name (stripped of a _predicted/_performance
# suffix) matches `token`; NULL if none.
# @noRd
.jointPickByBase <- function(lst, token) {
    if (is.null(lst) || length(lst) == 0L) {
        return(NULL)
    }
    bare <- str_remove(
        names(lst),
        "(_predicted|Predicted|_performance|Performance)$"
    )
    hit <- which(bare == token)
    if (length(hit) == 0L) NULL else lst[[hit[[1L]]]]
}

# Reshape a twasWeightsCv() result into the single joint entry's cvResult: the
# out-of-fold prediction matrix, the per-condition metric rows, and -- for
# mr.mash only, the one method whose fold fits are read -- the per-fold fits
# (named fold_<j>) fineMappingPipeline builds each fold's mvSuSiE prior from.
.jointTwasCvResult <- function(cv, token) {
    if (is.null(cv)) {
        return(NULL)
    }
    ffKey <- str_c(token, "_weights")
    foldFits <- if (.twasKeepsFoldFits(token) && !is.null(cv$foldFits)) {
        ff <- map(cv$foldFits, ffKey)
        if (all(map_lgl(ff, is.null))) NULL else ff
    } else {
        NULL
    }
    list(
        samplePartition = cv$samplePartition,
        predictions = .jointPickByBase(cv$prediction, token),
        inner = .jointPickByBase(cv$inner, token),
        metrics = .jointPickByBase(cv$performance, token),
        foldFits = foldFits
    )
}

# learnTwasWeights key for a bare token (fine-mapping tokens key differently,
# e.g. susieInf -> susie_inf_weights).
.twasMethodKey <- function(token) {
    ad <- .twasFineMappingMethodAdapters[[token]]
    if (!is.null(ad)) ad$methodKey else str_c(token, "_weights")
}

# The fine-mapping key can differ from the TWAS token (susie_inf vs susieInf).
.twasFmHandoffCv <- function(fineMappingCv, token) {
    if (is.null(fineMappingCv$prediction)) return(NULL)
    cv <- .jointTwasCvResult(fineMappingCv, .fmTwasMethodKey(token))
    if (!is.null(cv$predictions)) cv
}

# Whether a TWAS method's cross-validation keeps its per-fold fits: only
# mr.mash's are read (fineMappingPipeline's per-fold mvSuSiE priors).
# @noRd
.twasKeepsFoldFits <- function(token) {
    identical(token, "mrmash")
}

# (individual, twas) -> ONE weight method fit over the group's conditions, as
# per-condition entries (sliced from the variants x conditions weight matrix),
# each with its full-data weights + retained fit + per-condition CV slice. This
# is the SHARED per-method twas fitting (one method per call, like the FM
# fitters); the SR-TWAS ensemble combines methods in a layer above (see
# .twasEnsembleLayer). Owns the orchestration formerly in
# .twasWeightsPipelineMatrix: FM-fit injection (FM-derived tokens extract from
# the precomputed fit), the FM CV handoff (reuse fine-mapping's own CV),
# spike-and-slab pi from an internal mr.ash fit, CV knobs, and fitFullData =
# FALSE (CV-only) entries.
setMethod(
    "fitJointGroup",
    signature("IndividualJointGroup", "TwasJointPipeline"),
    function(group, pipeline, token, args) {
        cfg <- .jpConfig(pipeline)
        Xc <- .jgX(group)
        Yc <- .jgY(group)
        nCond <- ncol(Yc)
        cond <- .jgConditions(group)
        stdz <- cfg$standardized %||% FALSE
        groupArgs <- .jointTwasGroupPriors(args, token, cond, colnames(Yc))
        ma <- .jointTwasGroupMethodArgs(groupArgs, token, Xc, cond, cfg)
        wm <- set_names(list(ma), .twasMethodKey(token))
        # A reused fit can store the conditions in a different order.
        columns <- args$fmColumns[[token]]
        full <- .jointTwasFitFull(
            Xc,
            if (is.null(columns)) Yc else Yc[, order(columns), drop = FALSE],
            cond,
            wm,
            args$fittedModels %||% list(),
            cfg,
            stdz,
            nCond,
            token
        )
        cvRes <- .jointTwasCv(Xc, Yc, wm, ma, full$W, groupArgs, cfg, token)
        cfg$trainingKey <- args$trainingKey[[token]]
        # One per-condition entry: that condition's weight column + the shared
        # fit + its CV slice. fitFullData = FALSE -> CV-only entry. A
        # fine-mapping fit's columns are its own conditions', each found by
        # its row (args$fmColumns).
        map2(
            seq_len(nCond),
            columns %||% seq_len(nCond),
            .jointTwasEntry,
            full = full,
            cvRes = cvRes,
            stdz = stdz,
            cfg = cfg
        )
    }
)

# A TWAS method's arguments on one individual-level group: the caller's, with
# a fine-mapping fit injected and h2 and spike-and-slab pi set as configured
# (.jointTwasMethodArgs()), naming the implementation of the mode the group
# fits it in (.jointTwasGroupMode()): BGLR's Multitrait()
# (.jointTwasMultitrait()), the coupling penalty (.jointTwasCoupled()) or a
# group penalty across the conditions (.jointTwasGrouped()).
# @noRd
.jointTwasGroupMethodArgs <- function(args, token, Xc, cond, cfg) {
    resolved <- .jointTwasMethodArgs(args, token, Xc, cond, cfg)
    switch(
        .jointTwasGroupMode(token, cond, cfg, "individual") %||% "own",
        multitrait = .jointTwasMultitrait(resolved, token, cond),
        coupled = .jointTwasCoupled(resolved, token, cfg, cond),
        grouped = .jointTwasGrouped(resolved, token, cfg),
        resolved
    )
}

# mr.mash's data-driven priors for one group, from the run's MashPrior
# (`args$mashPriors`, .unpackMashPrior()): the full-data prior into its method
# arguments and each fold's for its cross-validation, each the prior of the
# group's joint spec (`args$axes`) over its conditions
# (.mashPriorForGroup()). Another method's arguments, or a run's with no
# MashPrior, are left as they are.
# @noRd
.jointTwasGroupPriors <- function(args, token, cond, labels) {
    priors <- args$mashPriors
    if (!identical(token, "mrmash") || is.null(priors)) {
        return(args)
    }
    full <- if (!is.null(priors$full)) {
        .mashPriorForGroup(priors$full, cond, args$axes, labels)
    }
    folds <- if (!is.null(priors$folds)) {
        map(
            priors$folds,
            .mashPriorForGroup,
            cond = cond,
            axes = args$axes,
            labels = labels
        )
    }
    list_assign(
        args,
        methodList = .twasWithMrmashPrior(args$methodList, full),
        dataDrivenPriorMatricesCv = folds
    )
}

# The first of `keys` that `lst` holds, or NULL.
# @noRd
.jointTwasSuppliedArgs <- function(lst, keys) {
    hit <- intersect(keys, names(lst))
    if (length(hit) == 0L) NULL else lst[[hit[[1L]]]]
}

# Resolve the method args for a TWAS token: prefer the unified methodList, else
# the explicit-jointSpec methodArgs; inject an FM-derived fit; compute a
# spike-and-slab pi for bayes_c / bayes_b when estimatePi is on.
# @noRd
.jointTwasMethodArgs <- function(args, token, Xc, cond, cfg) {
    methodKey <- .twasMethodKey(token)
    # A method's arguments sit under its .twasMethodMap list key
    # (bayes_r_weights), which differs from its engine key (bayesR_weights)
    # for every multi-word token, so both are looked up.
    keys <- unique(c(methodKey, .twasMethodMap[[token]]$fn))
    supplied <- .jointTwasSuppliedArgs(args$methodList, keys) %||%
        .jointTwasSuppliedArgs(args$methodArgs, keys)
    # FM-fit injection: an FM-derived token extracts its weights from the
    # precomputed fine-mapping fit rather than refitting.
    withFit <- .twasWithH2(
        .jointTwasInjectFit(
            supplied %||% list(),
            token,
            args$fittedModels,
            args$fittedIds[[token]],
            colnames(Xc),
            cond
        ),
        token,
        args$h2,
        "individual"
    )
    if (isTRUE(cfg$estimatePi) && is_in(token, c("bayesC", "bayesB")) &&
        is.null(withFit$pi)) {
        if (isTRUE(cfg$crossValidationParam$nested)) {
            abort("Supply a fixed pi or set estimatePi = FALSE for nested CV.")
        }
        attr(withFit, "estimatePi") <- TRUE
    }
    withFit
}

# ---- which methods fit a joint group, and how ------------------------------
#
# What sets the axes a jointSpecification joins apart is how a group's
# conditions lay out their samples (.jointLayout()):
#   "shared"    one study's contexts or traits, all on its samples;
#   "disjoint"  one condition from each of several studies, whose samples do
#               not meet;
#   "mixed"     several studies, some holding several of the conditions.
# A group of one condition, a per-tuple fit, is "single".
#
# A TWAS method fits a group of two or more conditions in one of these modes
# (.twasJointModes()):
#   multivariate  a joint method fitted on the group (mr.mash);
#   fineMapped    a joint fine-mapping method, its weights read off the
#                 fine-mapping fit of the group;
#   multitrait    bayesC and bayesN on BGLR, whose Multitrait() fits the
#                 group's conditions at once (.twasMultitraitTokens());
#   coupled       a univariate method under the penalty on the difference
#                 between its conditions' effects along the axes `coupling`
#                 names, with its group penalty too where its engine has
#                 one, by the implementation its capabilities name
#                 (.twasCoupledImpl());
#   grouped       a univariate method under a group penalty across its
#                 conditions, each variant's effects one group, on the
#                 engine the run puts it on (.twasGroupedLayouts());
#   stacked       a univariate method whose own fit of each study the
#                 ensemble across studies stacks (EnsembleParam(acrossStudies
#                 = TRUE)), with no rows of its own.
# .TWAS_JOINT_LAYOUTS names the layouts each mode fits, on each path, and
# .groupedLayouts those of each method's group penalty on each engine; a
# coupled fit takes a group of any layout along which a coupled axis varies.
# Every input class hands the engine the methods with a mode
# (.twasJointCandidates()); a spec keeps those its groups admit
# (.jointSpecTokens()), and a group fits each in the first mode it admits
# (.jointTwasGroupMode()), so a method coupled on a group is not fitted there
# with the group penalty alone.

# The layouts each mode fits, by path.
# @noRd
.TWAS_JOINT_LAYOUTS <- list(
    multivariate = list(
        individual = c("shared", "disjoint", "mixed"),
        sumstat = c("shared", "disjoint", "mixed")
    ),
    # Across individual-level studies, their weights are read off the fits
    # with no genotype read (.twasDispatchStudySpecsIndividual()).
    fineMapped = list(
        individual = "shared",
        sumstat = c("shared", "disjoint", "mixed")
    ),
    # BGLR's residual covariance is free within a study and zero across
    # studies (.bglrStudyResiduals()).
    multitrait = list(
        individual = c("shared", "disjoint", "mixed"),
        sumstat = character(0)
    ),
    stacked = list(individual = "disjoint", sumstat = "disjoint")
)

# The layouts each method's group penalty fits on each engine (mode
# "grouped", individual data only), the first engine listed the one a run
# that names none takes (.twasGroupEngine()): glmnet's mgaussian family needs
# every condition on the same samples; grpreg and abess fit each condition on
# its own samples (.groupedDesign()), and ridge's separate fits at one lambda
# take any (.ridgeGroupedWeights()). MCP, SCAD and L0 have no group fit on
# ncvreg and L0Learn.
# @noRd
.groupedLayouts <- list(
    lasso = list(
        glmnet = "shared",
        grpreg = c("shared", "disjoint", "mixed")
    ),
    enet = list(
        glmnet = "shared",
        grpreg = c("shared", "disjoint", "mixed")
    ),
    mcp = list(grpreg = c("shared", "disjoint", "mixed")),
    scad = list(grpreg = c("shared", "disjoint", "mixed")),
    l0learn = list(abess = c("shared", "disjoint", "mixed")),
    ridge = list(glmnet = c("shared", "disjoint", "mixed"))
)

# How the conditions table `cond` of a group lays out their samples:
# "single", "shared", "disjoint" or "mixed".
# @noRd
.jointLayout <- function(cond) {
    studies <- n_distinct(cond$study)
    if (nrow(cond) < 2L) {
        return("single")
    }
    if (studies == 1L) {
        return("shared")
    }
    if (studies == nrow(cond)) "disjoint" else "mixed"
}

# The layout of the groups a spec joining `axes` makes: the study axis alone
# takes one condition from each study, the other axes stay within a study,
# and the study composed with others does both.
# @noRd
.jointSpecLayout <- function(axes) {
    if (!is_in("study", axes)) {
        return("shared")
    }
    if (length(axes) == 1L) "disjoint" else "mixed"
}

# The axes along which the conditions `cond` of a group differ.
# @noRd
.jointVaryingAxes <- function(cond) {
    keep(c("study", "context", "trait"), .jointAxisVaries, cond = cond)
}

# @noRd
.jointAxisVaries <- function(axis, cond) {
    n_distinct(cond[[axis]]) > 1L
}

# The modes `token` fits a joint group in on `path` ("individual" or
# "sumstat"), in a run whose pipeline settings are `cfg`: its own kind of
# joint fit, if it has one, then those the run switches on for it.
# @noRd
.twasJointModes <- function(token, path, cfg) {
    c(
        .twasOwnJointMode(token),
        if (is_in(token, cfg$multitraitTokens)) "multitrait",
        if (.twasCouples(token, path, cfg)) "coupled",
        if (.twasGroups(token, path, cfg)) "grouped",
        if (is_in(token, cfg$ensembleParam$stackTokens)) "stacked"
    )
}

# A joint method's own mode: "fineMapped" for one whose weights are read off
# its fine-mapping fit, else "multivariate"; NULL for a univariate method.
# @noRd
.twasOwnJointMode <- function(token) {
    if (!.twasIsMultivariateToken(token)) {
        return(NULL)
    }
    if (is.null(.twasFineMappingMethodAdapters[[token]])) {
        "multivariate"
    } else {
        "fineMapped"
    }
}

# Whether a run couples `token` on `path`: it couples some axis, and the
# method has a coupled implementation there.
# @noRd
.twasCouples <- function(token, path, cfg) {
    !is.null(cfg$coupling) && !is.null(.twasCoupledImpl(token, path))
}

# Whether a run fits `token` across conditions with a group penalty on
# `path`: on individual-level data where its engine has such a fit, and on
# summary statistics where pecotmr's own solver fits it
# (.twasGroupsSumstat()).
# @noRd
.twasGroups <- function(token, path, cfg) {
    if (identical(path, "sumstat")) {
        return(.twasGroupsSumstat(token, cfg))
    }
    !is.null(.twasGroupedLayouts(token, cfg))
}

# A penalized method on summary statistics takes the group penalty on
# pecotmr's solver, its default engine there: not on another the run's
# `backend` names (lasso's bigsnpr), nor in a run that leaves engines out (a
# study's own fits the ensemble across studies stacks).
# @noRd
.twasGroupsSumstat <- function(token, cfg) {
    !is.null(cfg$engines) &&
        !is.null(.twasCoupledImpl(token, "sumstat")$penalty) &&
        identical(cfg$engines[[token]] %||% "pecotmr", "pecotmr")
}

# The layouts `token` is fitted on with a group penalty, those of its engine
# for the fit (.twasGroupEngine()), from .groupedLayouts; NULL for none, and
# in a run that leaves engines out (a study's own fits the ensemble across
# studies stacks).
# @noRd
.twasGroupedLayouts <- function(token, cfg) {
    if (is.null(cfg$engines) || is.null(.groupedLayouts[[token]])) {
        return(NULL)
    }
    .groupedLayouts[[token]][[.twasGroupEngine(token, cfg)]]
}

# The engine `token`'s group fits run on: the one the run's `backend` names
# (`cfg$engines`), else the first of the method's with a group penalty --
# glmnet for lasso, enet and ridge, grpreg for mcp and scad, abess for
# l0learn, whose default engines have none.
# @noRd
.twasGroupEngine <- function(token, cfg) {
    cfg$engines[[token]] %||% names(.groupedLayouts[[token]])[[1L]]
}

# @noRd
.twasGroupsOn <- function(token, layout, cfg) {
    is_in(layout, .twasGroupedLayouts(token, cfg))
}

# Whether `token` fits a group of layout `layout`, varying along `axes`, on
# `path` in one of its modes other than `exclude`.
# @noRd
.twasJointAdmits <- function(token, layout, axes, path, cfg, exclude = NULL) {
    modes <- setdiff(.twasJointModes(token, path, cfg), exclude)
    any(map_lgl(
        modes,
        .twasTokenModeFits,
        token = token,
        group = list(layout = layout, axes = axes),
        path = path,
        cfg = cfg
    ))
}

# Whether `token`'s mode `mode` fits a group (its `layout` and the `axes` it
# varies along) on `path`: a coupled fit where a coupled axis varies, a group
# penalty on its engine's layouts, any other mode on its own.
# @noRd
.twasTokenModeFits <- function(mode, token, group, path, cfg) {
    switch(
        mode,
        coupled = any(is_in(group$axes, names(cfg$coupling))),
        grouped = identical(path, "sumstat") ||
            .twasGroupsOn(token, group$layout, cfg),
        .twasModeFits(mode, group$layout, path)
    )
}

# @noRd
.twasModeFits <- function(mode, layout, path) {
    is_in(layout, .TWAS_JOINT_LAYOUTS[[mode]][[path]])
}

# The methods among `tokens` a run fits on joint groups, in some mode, on
# `path`: those every input class hands the engine for its joint specs.
# @noRd
.twasJointCandidates <- function(tokens, path, cfg) {
    keep(tokens, .twasHasJointMode, path = path, cfg = cfg)
}

# @noRd
.twasHasJointMode <- function(token, path, cfg) {
    length(.twasJointModes(token, path, cfg)) > 0L
}

# The methods fitted on the groups of a spec joining `axes`, on `dataForm`
# data: TWAS's, those of `tokens` the spec's groups admit; fine-mapping's,
# every one.
# @noRd
.jointSpecTokens <- function(tokens, axes, pipeline, dataForm) {
    if (!is(pipeline, "TwasJointPipeline")) {
        return(tokens)
    }
    path <- if (identical(dataForm, "sumstats")) "sumstat" else "individual"
    keep(
        tokens,
        .twasJointAdmits,
        layout = .jointSpecLayout(axes),
        axes = axes,
        path = path,
        cfg = .jpConfig(pipeline)
    )
}

# The mode a univariate method fits the group of conditions `cond` in on
# `path`, the first its modes list that the group admits: "multitrait",
# "coupled" or "grouped". NULL for its own fit, one condition at a time, as
# on a group of one condition and in each study's own fit the ensemble
# across studies stacks (.twasStackEntries()).
# @noRd
.jointTwasGroupMode <- function(token, cond, cfg, path) {
    modes <- intersect(
        .twasJointModes(token, path, cfg),
        c("multitrait", "coupled", "grouped")
    )
    pluck(
        keep(
            modes,
            .twasTokenModeFits,
            token = token,
            group = list(
                layout = .jointLayout(cond),
                axes = .jointVaryingAxes(cond)
            ),
            path = path,
            cfg = cfg
        ),
        1L
    )
}

# A univariate method's arguments on a group it fits coupled: they name its
# coupled implementation (.lassoCoupledWeights() and its peers), which
# .resolveMethodFunction() reads, and carry the group's coupling
# (.jointCouplingSpec()).
# @noRd
.jointTwasCoupled <- function(ma, token, cfg, cond) {
    `attr<-`(
        list_assign(ma, coupling = .jointCouplingSpec(cond, cfg$coupling)),
        "impl",
        .twasCoupledImpl(token, "individual")
    )
}

# The coupling of the conditions `cond` of a group (.coupledSpec()): each
# pair differing along one coupled axis alone is coupled along it, at that
# axis's strengths in `coupling`. The conditions alike along every coupled
# axis form a unit, and those alike along the others share a column, the
# layout glmnet's mgaussian family fits the group penalty on.
# @noRd
#' @importFrom vctrs vec_group_id
.jointCouplingSpec <- function(cond, coupling) {
    axes <- intersect(.jointVaryingAxes(cond), names(coupling))
    labels <- as.data.frame(
        map(cond[c("study", "context", "trait")], as.character)
    )
    K <- nrow(cond)
    at <- expand_grid(col = seq_len(K), row = seq_len(K))
    pairs <- map2_chr(
        at$row,
        at$col,
        .jointPairAxis,
        labels = labels,
        coupled = axes
    )
    others <- setdiff(names(labels), axes)
    list(
        pairs = matrix(pairs, K, K),
        grids = coupling[axes],
        unit = as.integer(vec_group_id(labels[axes])),
        column = as.integer(vec_group_id(labels[others]))
    )
}

# The axis conditions `row` and `col` are coupled along: the one they differ
# along, when they differ along that coupled axis alone; NA otherwise.
# @noRd
.jointPairAxis <- function(row, col, labels, coupled) {
    differ <- names(labels)[
        as.character(labels[row, ]) != as.character(labels[col, ])
    ]
    if (length(differ) == 1L && is_in(differ, coupled)) {
        differ
    } else {
        NA_character_
    }
}

# A univariate method's arguments on a group it fits with a group penalty
# across the conditions: they name its implementation of that fit
# (.lassoGroupedWeights() and its peers), which .resolveMethodFunction() reads,
# and, for a method with several engines, the one its group fits run on
# (.twasGroupEngine()).
# @noRd
.jointTwasGrouped <- function(ma, token, cfg) {
    withEngine <- if (.methodHasBackends(token, "individual")) {
        list_assign(ma, backend = ma$backend %||% .twasGroupEngine(token, cfg))
    } else {
        ma
    }
    `attr<-`(withEngine, "impl", .twasMethodCapabilities[[token]]$grouped)
}

# A Bayesian alphabet method's arguments on a group BGLR's Multitrait() fits:
# they name the whole-Y implementation (.bglrJointWeights()) and each
# condition's study, which sets the residuals' structure
# (.bglrStudyResiduals()).
# @noRd
.jointTwasMultitrait <- function(ma, token, cond) {
    `attr<-`(
        list_assign(
            ma,
            method = token,
            studies = as.character(cond$study)
        ),
        "impl",
        ".bglrJointWeights"
    )
}

# The method args with the precomputed fine-mapping fit injected, when the
# token has an adapter, a fit exists, and the caller did not pass one. The
# fit's variants (`fitIds`, when known) must be the genotypes' (`xIds`) of
# the group `cond` (.twasAssertFitVariants()).
# @noRd
.jointTwasInjectFit <- function(
    ma,
    token,
    fittedModels,
    fitIds = NULL,
    xIds = NULL,
    cond = NULL
) {
    adapter <- .twasFineMappingMethodAdapters[[token]]
    if (
        is.null(adapter) ||
            is.null(fittedModels[[token]]) ||
            !is.null(ma[[adapter$fitArg]])
    ) {
        return(ma)
    }
    .twasAssertFitVariants(fitIds, xIds, token, cond)
    fittedArg <- set_names(list(fittedModels[[token]]), adapter$fitArg)
    list_assign(ma, !!!fittedArg)
}

# TWAS reads a fine-mapping method's weights off its fit, never refitting
# it, so the genotypes they apply to must be the variants the fit was made
# on, in its order. A fine-mapping run and a TWAS run under different
# genotype filters (or windows) build different blocks for one gene; that is
# refused here, by the variants, rather than later by their count alone. No
# check when the fit does not say what its variants are.
# @noRd
.twasAssertFitVariants <- function(fitIds, xIds, token, cond) {
    if (is.null(fitIds) || identical(as.character(fitIds), xIds)) {
        return(invisible(NULL))
    }
    differ <- if (setequal(fitIds, xIds)) {
        "the same variants in another order"
    } else {
        glue(
            "{sum(!is_in(fitIds, xIds))} of the fit's not among them and ",
            "{sum(!is_in(xIds, fitIds))} of theirs not in the fit"
        )
    }
    abort(c(
        glue(
            "twasWeightsPipeline: the '{token}' fine-mapping fit of ",
            "{.twasConditionsLabel(cond)} is on {length(fitIds)} variants, ",
            "but the genotypes TWAS reads for it are on {length(xIds)} ",
            "({differ})."
        ),
        i = str_c(
            "TWAS reads these weights off the fit and never refits it, so ",
            "both must be on the same variants: run fineMappingPipeline() ",
            "and twasWeightsPipeline() with the same genotypeFilterParam (its ",
            "MAF, MAC and X-variance cutoffs and keep-lists) and the same ",
            "window."
        )
    ))
}

# The retention level a joint fit runs at. The engine keeps its fit -- the
# joint layers downstream read it -- so "none" from the pipeline means "keep
# the least we can", not "keep nothing". A fine-mapping token's fit is the
# fineMappingResult's own, which its TWAS rows keep none of
# (.twasRowRetention()).
# @noRd
.jointRetentionLevel <- function(cfg, token = NULL) {
    level <- cfg$fitRetention %||% "slim"
    .twasRowRetention(token, if (identical(level, "none")) "slim" else level)
}

# Whether a joint fit keeps its copy of X: asked for, by a method whose fit has
# one. The run was refused at any level but "full", and a fine-mapping token,
# whose rows keep no fit, is not such a method.
# @noRd
.jointRetainX <- function(cfg, token) {
    isTRUE(cfg$retainX) && is_in(token, .twasTokensKeepingX())
}

# The mr.mash RSS fit of one summary-statistics joint group, with the caller's
# per-method options split across the wrapper's own formals and the engine's
# arguments exactly as the per-tuple path splits them (.twasWeightCallArgs()).
# A group whose studies are each on their own LD reference hands mr.mash.rss
# one reference per condition (mrmashRssWeights()). With the run's `h2`, the
# statistics carry each condition's heritability (.jointRssH2()), which the
# residual covariance mr.mash.rss starts from carries.
# @noRd
.jointMrmashRssWeights <- function(group, cfg, args) {
    stat <- .jointRssStat(group)
    h2 <- if (!is.null(cfg$h2)) {
        .jointRssH2(
            group,
            .rssConditionLd(stat, .jgLdRef(group), "jointEngine"),
            cfg$h2,
            "fitJointGroup(SumStatsJointGroup)"
        )
    }
    callArgs <- .twasWeightCallArgs(
        "mrmashRssWeights",
        list(
            stat = c(stat, compact(list(h2 = h2))),
            ldReference = .jgLdRef(group),
            fitRetention = .jointRetentionLevel(cfg)
        ),
        .jointMrmashRssPrior(
            .twasUserArgs(args$methodArgs, "mrmash"),
            group,
            args
        )
    )
    exec(mrmashRssWeights, !!!callArgs)
}

# mr.mash.rss's arguments with the group's own data-driven prior, from the
# run's MashPrior (`args$mashPriors`, .twasQssMashPriors()): the prior of the
# group's joint spec (`args$axes`) over its conditions, as on the
# individual-level path (.jointTwasGroupPriors()). Without one they are as
# the caller gave them.
# @noRd
.jointMrmashRssPrior <- function(userArgs, group, args) {
    if (is.null(args$mashPriors)) {
        return(userArgs)
    }
    list_assign(
        as.list(userArgs),
        dataDrivenPriorMatrices = .mashPriorForGroup(
            args$mashPriors,
            .jgConditions(group),
            args$axes,
            colnames(.jgZ(group))
        )
    )
}

# Full-data TWAS weight fit for a joint group. Returns list(W, fitParts, vids);
# W is NULL (a CV-only run) when the CrossValidationParam's fitFullData is
# FALSE.
# @noRd
.jointTwasFitFull <- function(
    Xc,
    Yc,
    cond,
    wm,
    fittedModels,
    cfg,
    stdz,
    nCond,
    token
) {
    if (!.jointFitsFullData(cfg)) {
        return(list(W = NULL, fitParts = NULL, vids = colnames(Xc)))
    }
    retention <- .jointRetentionLevel(cfg, token)
    verbose <- if (is.null(cfg$verbose)) 1 else cfg$verbose
    tw <- learnTwasWeights(
        Xc,
        Yc,
        weightMethods = wm,
        studyName = as.character(cond$study[1L]),
        context = as.character(cond$context[1L]),
        trait = as.character(cond$trait[1L]),
        fittedModels = fittedModels,
        fitRetention = retention,
        retainX = .jointRetainX(cfg, token),
        weightStandardized = stdz,
        verbose = verbose,
        seed = cfg$seed
    )
    base <- .twrRowParts(tw, 1L)
    vids <- .twrPartsVariantIds(base)
    raw <- weights(base)
    W <- if (is.matrix(raw)) {
        raw
    } else {
        matrix(raw, ncol = nCond, dimnames = list(vids, NULL))
    }
    list(W = W, fitParts = methodFits(base), vids = vids)
}

# Warn when cross-validating mr.mash with a single full-data data-driven prior
# reused across folds (information leakage; supply per-fold priors instead).
# @noRd
.jointTwasLeakageWarn <- function(args, ma) {
    if (
        is.null(args$dataDrivenPriorMatricesCv) &&
            !is.null(ma$dataDrivenPriorMatrices)
    ) {
        msg <- glue(
            "Cross-validating mr.mash with a single data-driven prior ",
            "computed on the full data: the same prior is reused for every ",
            "fold, so each fold's prior was informed by its own held-out ",
            "samples (information leakage). Supply per-fold priors via ",
            "dataDrivenPriorMatricesCv (--mixture-prior-cv) for honest ",
            "cross-validation."
        )
        warn(msg)
    }
}

# Cross-validated prediction result for a TWAS token: reuse fine-mapping's own
# CV when available, else run twasWeightsCv (skipping all-zero-weight methods).
# Whether `token` should be cross-validated. `cvWeightMethods` is the caller's
# explicit override of the CV method set; NULL (the default) means "every
# method that produced non-zero weights", which is what the per-method
# all-zero check below enforces.
# @noRd
.jointTwasCvRequested <- function(cvWeightMethods, token) {
    if (is.null(cvWeightMethods)) {
        return(TRUE)
    }
    requested <- if (is.list(cvWeightMethods)) {
        names(cvWeightMethods)
    } else {
        as.character(cvWeightMethods)
    }
    # Accept the short token, the `<token>_weights` method key, or the
    # camelCase weight function. Suffix-stripping alone is not enough for a
    # multi-word token: `susie_inf_weights` strips to `susie_inf`, which is
    # not the canonical `susieInf`.
    canonical <- map_chr(requested, .twasFmTokenFor)
    bare <- str_remove(requested, "(_weights|Weights)$")
    is_in(token, c(canonical[!is.na(canonical)], bare))
}

# Whether this token is barred from cross-validation: not requested, or its
# weights are all zero so there is nothing to validate. A fine-mapping method
# with no recoverable per-fold fits is an error rather than a silent skip.
# @noRd
.jointTwasCvBlocked <- function(W, cfg, token) {
    if (!.jointTwasCvRequested(cfg$crossValidationParam$weightMethods, token)) {
        return(TRUE)
    }
    if (!isTRUE(cfg$crossValidationParam$nested) &&
        !is.null(W) && all(W == 0)) {
        # A method whose weights are all zero contributes nothing to
        # cross-validation, and dropping it silently made an empty ensemble
        # look like a modelling result.
        warn(glue(
            "twasWeightsPipeline: method '{token}' is excluded from ",
            "cross-validation because all of its weights are zero."
        ))
        return(TRUE)
    }
    if (is_in(token, names(.twasFineMappingMethodAdapters))) {
        # No handoff means this tuple's fine-mapping entry carries no CV, and
        # nothing here fine-maps -- so the fold fits cannot be recovered.
        # Refusing beats refitting behind the user's back.
        abort(glue(
            "twasWeightsPipeline: cross-validating method '{token}' needs ",
            "each fold's own fine-mapping fit, and the supplied ",
            "fineMappingResult has no cross-validation for this ",
            "(study, context, trait). Run fineMappingPipeline() with ",
            "cvFolds > 1."
        ))
    }
    FALSE
}

# twasWeightsCv() over this cell, with the CV settings resolved from the
# per-call args first and the pipeline config as the fallback.
# @noRd
.jointTwasRunCv <- function(Xc, Yc, wm, args, cfg, cvFolds, token) {
    cv <- cfg$crossValidationParam %||% list()
    maxCv <- if ((cv$maxVariants %||% -1) <= 0) {
        Inf
    } else {
        cv$maxVariants
    }
    run <- if (is.null(args$nestedData)) twasWeightsCv else .twasWeightsCvImpl
    exec(
        run, Xc, Yc,
        !!!compact(list(nestedData = args$nestedData)),
        fold = cvFolds,
        samplePartitions = args$samplePartition %||% cv$samplePartition,
        weightMethods = wm,
        fitRetention = if (.twasKeepsFoldFits(token)) "slim" else "none",
        maxNumVariants = maxCv,
        BPPARAM = cv$BPPARAM %||% SerialParam(),
        dataDrivenPriorMatricesCv = args$dataDrivenPriorMatricesCv,
        verbose = cfg$verbose %||% 1,
        seed = cfg$seed
    )
}

# @noRd
.jointTwasCv <- function(Xc, Yc, wm, ma, W, args, cfg, token) {
    cv <- cfg$crossValidationParam %||% list()
    cvFolds <- cv$folds %||% 0L
    if (cvFolds <= 1L) {
        return(NULL)
    }
    # A fine-mapping handoff already carries this token's per-fold fits.
    cvRes <- .twasFmHandoffCv(args$fineMappingCv, token)
    if (!is.null(cvRes)) {
        if (!.cvMatches(cvRes, cv)) {
            abort("Use the same CV folds and nested setting in both pipelines.")
        }
        return(cvRes)
    }
    if (.jointTwasCvBlocked(W, cfg, token)) {
        return(NULL)
    }
    if (isTRUE(cv$nested) && !is.null(ma$dataDrivenPriorMatrices)) {
        abort("Nested CV cannot reuse learned priors across folds.")
    }
    .jointTwasLeakageWarn(args, ma)
    .jointTwasCvResult(
        .jointTwasRunCv(Xc, Yc, wm, args, cfg, cvFolds, token),
        token
    )
}

# Condition `r`'s TwasWeightsRow (empty when there are no full-data weights,
# else column `column` of the weights + shared fit + CV slice). NULL for a
# condition the fit has no column of.
# @noRd
.jointTwasEntry <- function(r, column, full, cvRes, stdz, cfg) {
    if (is.na(column)) {
        return(NULL)
    }
    cvR <- if (!is.null(cvRes)) {
        out <- .sliceTwasCvResultToCondition(cvRes, r)
        out$trainingKey <- cfg$trainingKey
        out
    } else {
        NULL
    }
    if (is.null(full$W)) {
        return(TwasWeightsRow(
            variantIds = character(0),
            weights = NULL,
            cvResult = cvR,
            weightStandardized = stdz
        ))
    }
    TwasWeightsRow(
        variantIds = full$vids,
        weights = full$W[, column],
        methodFits = full$fitParts,
        cvResult = cvR,
        weightStandardized = stdz
    )
}

# (sumstats, twas) -> ONE matrix entry: mr.mash-rss fitted on the group, or a
# fine-mapping method's weights read off its fit of the group
# (.jointTwasRssWeights()). No sample folds.
setMethod(
    "fitJointGroup",
    signature("SumStatsJointGroup", "TwasJointPipeline"),
    function(group, pipeline, token, args) {
        cfg <- .jpConfig(pipeline)
        weights <- .jointTwasRssWeights(group, cfg, args, token)
        if (is.null(weights)) {
            return(NULL)
        }
        vids <- rownames(weights) %||% rownames(.jgZ(group))
        fitParts <- attr(weights, "fit")
        nCond <- ncol(.jgZ(group))
        # A single-condition fit comes back as a bare vector; the per-condition
        # split below reads it by column either way.
        wMatrix <- if (is.matrix(weights)) {
            weights
        } else {
            matrix(weights, ncol = nCond, dimnames = list(vids, NULL))
        }
        # One per-condition entry: that condition's weight column + the shared
        # fit. A fine-mapping fit's columns are its own conditions', each found
        # by its row (args$fmColumns).
        map2(
            seq_len(nCond),
            args$fmColumns[[token]] %||% seq_len(nCond),
            .jointColEntry,
            vids = vids,
            weights = wMatrix,
            fitParts = fitParts,
            cfg = cfg
        )
    }
)

# One summary-statistics group's weights for `token`: mr.mash-rss fitted on
# it, or a fine-mapping method's read off the group's own fine-mapping fit
# (.twasGroupFmArgs()), checked against the group's block. NULL when that
# fit has no part for this region, or, with a warning, when the fit fails:
# the other groups still run.
# @noRd
#' @importFrom rlang try_fetch
.jointTwasRssWeights <- function(group, cfg, args, token) {
    mode <- .jointTwasGroupMode(token, .jgConditions(group), cfg, "sumstat")
    coupled <- is_in(mode %||% "own", c("coupled", "grouped"))
    if (!coupled && !is_in(token, c("mrmash", "mvsusie"))) {
        # Refused before the fit, which only warns: a group of studies on
        # their own references is no group for a fit taking one LD matrix.
        # mr.mash and mvSuSiE take one per condition.
        .jgOneLdRef(group, token)
    }
    try_fetch(
        if (coupled) {
            .jointTwasCoupledRss(group, cfg, args, token, mode)
        } else {
            .jointTwasRssFit(group, cfg, args, token)
        },
        error = function(cnd) {
            warn(
                glue(
                    "twasWeightsPipeline: {token} failed for ",
                    "{.twasConditionsLabel(.jgConditions(group))}."
                ),
                parent = cnd
            )
            NULL
        }
    )
}

# @noRd
.jointTwasRssFit <- function(group, cfg, args, token) {
    adapter <- .twasFineMappingMethodAdapters[[token]]
    if (is.null(adapter)) {
        return(.jointMrmashRssWeights(group, cfg, args))
    }
    fit <- args$fittedModels[[token]]
    if (is.null(fit)) {
        return(NULL)
    }
    # The group's LD reference: one, as .jointTwasRssWeights() required, or,
    # for mvSuSiE, possibly one per condition.
    callArgs <- set_names(
        list(
            .jointRssStat(group),
            .jgLdRef(group),
            fit,
            .jointRetentionLevel(cfg, token)
        ),
        c("stat", "ldReference", adapter$rssFitArg, "fitRetention")
    )
    exec(adapter$rssWeightFn, !!!callArgs)
}

# The path options a PenalizedRssOptions holds, which a penalized method's
# settings carry flattened.
# @noRd
.RSS_PATH_OPTIONS <- c("lambda", "thr", "maxiter", "strategy")

# A method's weights across `group`'s conditions, in `mode`: each
# condition's z-scores over the variants it carries, against its LD
# reference, a sampler's by its chain across them and a penalized method's
# under its own penalty, shrinkage grid and path options
# (.rssCoupledWeights()), as its capabilities name (.twasCoupledImpl()).
# @noRd
.jointTwasCoupledRss <- function(group, cfg, args, token, mode = "coupled") {
    Z <- .jgZ(group)
    .jointCoupledFit(
        map(seq_len(ncol(Z)), .jointCoupledStat, Z = Z, N = .jgN(group)),
        group,
        cfg,
        args,
        token,
        .jointRetentionLevel(cfg, token),
        mode
    )
}

# `token`'s weights across the conditions whose statistics are `stats`, each
# on its LD reference in `group`, at retention `retention`. A penalized
# method takes the group penalty across them: with the coupling `cfg` sets
# along the group's axes, each condition at its own grid point
# (`mode = "coupled"`), or alone, every condition at one ("grouped").
# @noRd
.jointCoupledFit <- function(
    stats,
    group,
    cfg,
    args,
    token,
    retention,
    mode = "coupled"
) {
    user <- .twasUserArgs(args$methodArgs, token)
    label <- glue("{token} across coupled conditions")
    Z <- .jgZ(group)
    refs <- map(seq_len(ncol(Z)), .jgLdRefAt, g = group)
    sampler <- .twasCoupledImpl(token, "sumstat")$sampler
    if (!is.null(sampler)) {
        return(exec(
            sampler,
            stats,
            refs,
            rownames(Z),
            user,
            retention,
            label,
            shared = list(
                residual = .jointRssResidual(group, cfg, args),
                seed = .jointSamplerSeed(group, cfg, args)
            )
        ))
    }
    .coupledRssRefuseSelection(user$selection, label)
    .rssCoupledWeights(
        stats,
        refs,
        rownames(Z),
        .coupledRssSpec(token, user),
        user$s %||% c(0.2, 0.5, 0.9, 1.0),
        .jointRssCoupling(group, cfg, mode),
        user[intersect(names(user), .RSS_PATH_OPTIONS)],
        retention,
        label,
        grouped = TRUE,
        choose = if (identical(mode, "grouped")) "pooled" else "own",
        residual = .jointRssResidual(group, cfg, args)
    )
}

# A MashPrior's prior over the group's conditions, which a sampler starts
# from (.samplerSeedRho(), .sdprSeedKindWeights()): its covariances on them
# and its weights, from the one prior over the spec's axes holding them; NULL
# without a MashPrior or such a prior.
# @noRd
.jointSamplerSeed <- function(group, cfg, args) {
    priors <- cfg$samplerPriors
    if (is.null(priors) || is.null(args$axes)) {
        return(NULL)
    }
    cond <- .jgConditions(group)
    rows <- compact(map(priors, .mashPriorRows, cond = cond, axes = args$axes))
    if (length(rows) != 1L) {
        return(NULL)
    }
    prior <- priors[[names(rows)]]
    list(
        U = map(prior$U, .jointSeedOnGroup, rows = rows[[1L]]),
        w = prior$w
    )
}

# @noRd
.jointSeedOnGroup <- function(U, rows) {
    unname(U[rows, rows, drop = FALSE])
}

# The residual correlation of a summary-statistics group's conditions, which
# their held-out splits are drawn with: the run's `residualCorrelation` on
# them, else the MashPrior's for their spec's axes (`args$axes`), else NULL.
# @noRd
.jointRssResidual <- function(group, cfg, args) {
    cond <- .jgConditions(group)
    if (!is.null(cfg$residualCorrelation)) {
        return(.residualOnGroup(cfg$residualCorrelation, cond))
    }
    if (is.null(cfg$residualPriors) || is.null(args$axes)) {
        return(NULL)
    }
    .mashResidualForGroup(cfg$residualPriors, cond, args$axes)
}

# A residual correlation named by condition ("study:context:trait") on the
# group's conditions, in their order. The run checked at entry that it names
# every selected condition (.twasAssertResidualCovers()).
# @noRd
.residualOnGroup <- function(residual, cond) {
    keys <- str_c(cond$study, cond$context, cond$trait, sep = ":")
    unname(residual[keys, keys, drop = FALSE])
}

# The residual correlation of the one MashPrior prior over `axes` that holds
# the group's conditions, on them; NULL when none or several do, or it has
# none.
# @noRd
.mashResidualForGroup <- function(priors, cond, axes) {
    rows <- compact(map(priors, .mashPriorRows, cond = cond, axes = axes))
    if (length(rows) != 1L) {
        return(NULL)
    }
    residual <- priors[[names(rows)]]$residualCorrelation
    if (is.null(residual)) {
        return(NULL)
    }
    unname(residual[rows[[1L]], rows[[1L]], drop = FALSE])
}

# The coupling of a summary-statistics group in `mode`: the run's along its
# axes when coupled, none when it takes the group penalty alone.
# @noRd
.jointRssCoupling <- function(group, cfg, mode) {
    cond <- .jgConditions(group)
    if (identical(mode, "grouped")) {
        return(.coupledNone(nrow(cond)))
    }
    .jointCouplingSpec(cond, cfg$coupling)
}

# Study `k`'s statistics: its z-scores and sample size over the variants it
# carries (those not NA in its column).
# @noRd
.jointCoupledStat <- function(k, Z, N) {
    held <- !is.na(Z[, k])
    list(
        z = unname(Z[held, k]),
        n = rep(N[[k]], sum(held)),
        variantNames = rownames(Z)[held]
    )
}

# The penalty a method fits across studies with: the one its capabilities
# name (.twasCoupledImpl()), from its settings (enet's alpha, mcp's and
# scad's gamma and alpha). l0learn fits the L0 penalty alone, as the
# individual-level coupled fit does.
# @noRd
.coupledRssSpec <- function(token, user) {
    penalty <- .twasCoupledImpl(token, "sumstat")$penalty
    if (identical(penalty, "L0") && !is.null(user$penalty)) {
        .coupledRequireL0(user$penalty)
    }
    switch(
        penalty,
        lasso = .rssPenalty("lasso"),
        enet = .rssPenalty("lasso", alpha = user$alpha %||% 0.5),
        ridge = .rssPenalty("lasso", alpha = 0),
        L0 = .rssPenalty("L0"),
        .rssPenalty(penalty, alpha = user$alpha %||% 1, gamma = user$gamma)
    )
}

# A fit across studies picks each study's grid point on its own held-out
# statistics, the rule the per-study fits default to.
# @noRd
.coupledRssRefuseSelection <- function(selection, label) {
    if (is.null(selection) || identical(selection, "heldOut")) {
        return(invisible(NULL))
    }
    abort(c(
        glue(
            "{label}: selection = \"{selection}\" does not apply; each ",
            "study picks its grid point on its own held-out statistics."
        ),
        i = str_c(
            "Leave `selection` unset, or pass coupling = NULL to fit ",
            "each study on its own."
        )
    ))
}

# ---- result construction (construct) ----------------------------------------

# Both pipelines assemble identically-shaped joint rows; only the result
# collection differs (the axis-3 divergence the markers encode). Only the joint*
# columns for axes that actually vary are attached.
# Fold the accumulator's per-row records into one collection: build each record
# into a 1-row collection via `constructor`, then union them with the generic
# .rbindCollections (which aligns optional columns and sets the ldReference
# slot). The only per-row transforms are: wrap `entry` in a list, and drop an NA
# joint* value so the 1-row collection omits that column (the union re-adds it,
# padded, only when some row is joint). Every other field --
# study/context/trait/method, region, and any future column -- flows through
# untouched.
.buildJointResult <- function(constructor, records) {
    if (length(records) == 0L) {
        return(NULL)
    }
    parts <- map(records, .jointBuildRecordPart, constructor = constructor)
    .rbindCollections(parts)
}

setMethod("construct", "FmJointPipeline", function(pipeline, records) {
    .buildJointResult(QtlFineMappingResult, records)
})

setMethod("construct", "TwasJointPipeline", function(pipeline, records) {
    .buildJointResult(TwasWeights, records)
})

# ---- enumerators (pattern x dataForm -> list<JointGroup>) --------------------

# cross-context / individual: one group per scoped trait present in >= 2 scoped
# contexts (the conditions are those (study, context, trait) rows).
.enumCrossContextIndividual <- function(data, scope, args = list()) {
    studyName <- studyName(data)
    if (!is_in(studyName, scope$studies)) {
        return(list())
    }
    scopedContexts <- scope$contexts[[studyName]]
    scopedTraits <- scope$traits[[studyName]]
    if (length(scopedContexts) < 2L) {
        return(list())
    }
    verbose <- if (is.null(args$verbose)) 1 else args$verbose
    compact(map(
        scopedTraits,
        .deferCrossContext,
        data = data,
        studyName = studyName,
        scopedContexts = scopedContexts,
        args = args,
        verbose = verbose
    ))
}

# One trait's deferred cross-context unit, or NULL when it cannot be fit. Its
# phenotypes are built here: the samples a fit is on decide what it can share an
# X with, and whether it needs one at all.
# @noRd
.deferCrossContext <- function(
    tid,
    data,
    studyName,
    scopedContexts,
    args,
    verbose
) {
    planned <- .crossContextPlan(
        data,
        tid,
        scopedContexts,
        verbose,
        "jointCrossContext",
        args$residualizationParam,
        args$phenotypeFilter,
        isTRUE(args$completeSamples)
    )
    if (is.null(planned)) {
        return(NULL)
    }
    .deferGroups(
        tid,
        .enumCrossContextGroupFor,
        xTraits = tid,
        xContexts = planned$perTraitContexts,
        samples = planned$fitSamples,
        conditionSamples = planned$conditionSamples,
        studyName = studyName,
        planned = planned
    )
}

# One trait's cross-context group on `X`, or NULL when it has no usable (X, Y).
# @noRd
.enumCrossContextGroupFor <- function(tid, studyName, planned, X) {
    xy <- .crossContextAssemble(
        X,
        planned$Yres,
        planned$perTraitContexts,
        planned$fitSamples,
        planned$report
    )
    if (is.null(xy)) {
        return(NULL)
    }
    new(
        "IndividualJointGroup",
        conditions = tibble(
            study = studyName,
            context = xy$perTraitContexts,
            trait = tid
        ),
        X = xy$X,
        Y = xy$Y
    )
}

# cross-context / sumstats.
.enumCrossContextSumstats <- function(data, scope, args = list()) {
    studyCol <- as.character(data$study)
    contextCol <- as.character(data$context)
    traitCol <- as.character(data$trait)
    .jeConcat(map(
        scope$studies,
        .enumCrossContextSumstatsForStudy,
        data = data,
        scope = scope,
        args = args,
        studyCol = studyCol,
        contextCol = contextCol,
        traitCol = traitCol
    ))
}

# Concatenate per-item lists, empty-safe.
# @noRd
.jeConcat <- function(pieces) {
    if (length(pieces) == 0L) {
        return(list())
    }
    list_c(pieces)
}

# The one LD reference a summary-statistics joint group's rows share. A joint
# fit reads a single LD matrix for all its conditions, so rows on different
# references cannot be fit together; that is refused, naming them, rather
# than fitting some rows against LD they were never harmonized to.
# @noRd
.jointRowsLdRef <- function(data, rows, label) {
    keys <- .ldRefKeys(data)[rows]
    if (n_distinct(keys) > 1L) {
        tuples <- str_c(
            data$study[rows],
            data$context[rows],
            data$trait[rows],
            sep = ":"
        )
        abort(c(
            glue(
                "{label}: a joint fit uses one LD matrix, but its rows use ",
                "different LD references."
            ),
            i = str_c(
                "Rows and their references: ",
                str_flatten(str_c(tuples, " -> ", keys), "; ")
            ),
            i = "Fit them separately, or give them one LD reference."
        ))
    }
    .rowLdRef(data, rows[[1L]])
}

# One study's cross-context groups (none when it has fewer than two contexts).
# @noRd
.enumCrossContextSumstatsForStudy <- function(
    s,
    data,
    scope,
    args,
    studyCol,
    contextCol,
    traitCol
) {
    scopedContexts <- scope$contexts[[s]]
    if (length(scopedContexts) < 2L) {
        return(list())
    }
    compact(map(
        scope$traits[[s]],
        .enumCrossContextSumstatsGroup,
        data = data,
        s = s,
        scopedContexts = scopedContexts,
        args = args,
        studyCol = studyCol,
        contextCol = contextCol,
        traitCol = traitCol
    ))
}

# One (study, trait) cross-context group, or NULL when fewer than two of its
# contexts carry the trait.
# @noRd
.enumCrossContextSumstatsGroup <- function(
    tid,
    data,
    s,
    scopedContexts,
    args,
    studyCol,
    contextCol,
    traitCol
) {
    tupleRows <- which(
        studyCol == s & traitCol == tid & is_in(contextCol, scopedContexts)
    )
    if (length(tupleRows) < 2L) {
        return(NULL)
    }
    label <- "jointCrossContext (QtlSumStats)"
    ldReference <- .jointRowsLdRef(data, tupleRows, label)
    ctxNames <- contextCol[tupleRows]
    jz <- .buildJointSumstatZMatrix(
        data,
        tupleRows,
        ctxNames,
        errorLabel = label,
        ldReference = ldReference,
        cutoffs = args$cutoffs
    )
    new(
        "SumStatsJointGroup",
        conditions = tibble(study = s, context = ctxNames, trait = tid),
        Z = jz$Z,
        ldReference = ldReference,
        N = jz$nVec
    )
}

# cross-trait / individual: one group per scoped context with >= 2 scoped
# traits.
.enumCrossTraitIndividual <- function(data, scope, args = list()) {
    studyName <- studyName(data)
    if (!is_in(studyName, scope$studies)) {
        return(list())
    }
    scopedContexts <- scope$contexts[[studyName]]
    scopedTraits <- scope$traits[[studyName]]
    verbose <- if (is.null(args$verbose)) 1 else args$verbose
    compact(map(
        scopedContexts,
        .deferCrossTrait,
        data = data,
        studyName = studyName,
        scopedTraits = scopedTraits,
        args = args,
        verbose = verbose
    ))
}

# One context's deferred cross-trait unit, or NULL when it cannot be fit. Its
# window spans the scoped traits the context carries.
# @noRd
.deferCrossTrait <- function(
    cx,
    data,
    studyName,
    scopedTraits,
    args,
    verbose
) {
    planned <- .crossTraitPlan(
        data,
        cx,
        scopedTraits,
        studyName,
        verbose,
        "jointCrossTrait",
        args$residualizationParam,
        args$phenotypeFilter,
        isTRUE(args$completeSamples)
    )
    if (is.null(planned)) {
        return(NULL)
    }
    .deferGroups(
        cx,
        .enumCrossTraitGroupFor,
        xTraits = planned$traitsHere,
        xContexts = cx,
        samples = planned$fitSamples,
        conditionSamples = planned$conditionSamples,
        studyName = studyName,
        planned = planned
    )
}

# One context's cross-trait group on `X`, or NULL when it has no usable (X, Y).
# @noRd
.enumCrossTraitGroupFor <- function(cx, studyName, planned, X) {
    xy <- .crossTraitAssemble(
        X,
        planned$allY,
        planned$traitsHere,
        planned$se,
        planned$completeSamples
    )
    if (is.null(xy)) {
        return(NULL)
    }
    # Functional positions (one per trait column) for fsusie's domain; mvsusie
    # ignores them. Reordered to match the trait order of Y.
    rr <- SummarizedExperiment::rowRanges(xy$se)[
        match(colnames(xy$Y), rownames(xy$se))
    ]
    new(
        "IndividualJointGroup",
        conditions = tibble(
            study = studyName,
            context = cx,
            trait = xy$traitsHere
        ),
        X = xy$X,
        Y = xy$Y,
        traitPos = as.numeric(
            (GenomicRanges::start(rr) + GenomicRanges::end(rr)) / 2
        )
    )
}

# cross-trait / sumstats.
.enumCrossTraitSumstats <- function(data, scope, args = list()) {
    studyCol <- as.character(data$study)
    contextCol <- as.character(data$context)
    traitCol <- as.character(data$trait)
    .jeConcat(map(
        scope$studies,
        .enumCrossTraitSumstatsForStudy,
        data = data,
        scope = scope,
        args = args,
        studyCol = studyCol,
        contextCol = contextCol,
        traitCol = traitCol
    ))
}

# @noRd
.enumCrossTraitSumstatsForStudy <- function(
    s,
    data,
    scope,
    args,
    studyCol,
    contextCol,
    traitCol
) {
    compact(map(
        scope$contexts[[s]],
        .enumCrossTraitSumstatsGroup,
        data = data,
        s = s,
        scopedTraits = scope$traits[[s]],
        args = args,
        studyCol = studyCol,
        contextCol = contextCol,
        traitCol = traitCol
    ))
}

# One (study, context) cross-trait group, or NULL when fewer than two of its
# traits are present.
# @noRd
.enumCrossTraitSumstatsGroup <- function(
    cx,
    data,
    s,
    scopedTraits,
    args,
    studyCol,
    contextCol,
    traitCol
) {
    tupleRows <- which(
        studyCol == s & contextCol == cx & is_in(traitCol, scopedTraits)
    )
    if (length(tupleRows) < 2L) {
        return(NULL)
    }
    label <- "jointCrossTrait (QtlSumStats)"
    ldReference <- .jointRowsLdRef(data, tupleRows, label)
    trNames <- traitCol[tupleRows]
    jz <- .buildJointSumstatZMatrix(
        .crossTraitSource(data, tupleRows, args$unwindowed),
        tupleRows,
        trNames,
        errorLabel = label,
        ldReference = ldReference,
        cutoffs = args$cutoffs
    )
    new(
        "SumStatsJointGroup",
        conditions = tibble(study = s, context = cx, trait = trNames),
        Z = jz$Z,
        ldReference = ldReference,
        N = jz$nVec
    )
}

# The data a cross-trait group's z-scores are read from: under a
# `cisWindow`, its rows' statistics before it (`unwindowed`), each clipped to
# the span of the group's windows, so every trait is fitted over the union of
# their windows as on individual-level data; the run's data otherwise. A
# trait whose statistics miss a variant of that span stops the group
# (.jointCheckSnpOrder()): a missing statistic is not read as a null effect.
# @noRd
.crossTraitSource <- function(data, tupleRows, unwindowed) {
    if (is.null(unwindowed)) {
        return(data)
    }
    span <- range(.rowRegions(data)$region[tupleRows])
    clipped <- map(as.list(unwindowed)[tupleRows], .withinWindow, win = span)
    .rtlRebuild(
        data,
        replace(as.list(data), tupleRows, clipped),
        seq_len(nrow(data))
    )
}

# cross-study / sumstats. One group per (context, trait) present in >= 2
# scoped studies; the study axis varies -> "joint" + jointStudies. The
# individual-level form is .enumCrossStudyIndividual().
.enumCrossStudySumstats <- function(data, scope, args = list()) {
    cols <- list(
        study = as.character(data$study),
        context = as.character(data$context),
        trait = as.character(data$trait)
    )
    allCtxs <- unique(unname(list_c(scope$contexts)))
    allTrs <- unique(unname(list_c(scope$traits)))
    .jeConcat(map(
        allCtxs,
        .enumCrossStudyForContext,
        data = data,
        scope = scope,
        args = args,
        cols = cols,
        allTrs = allTrs
    ))
}

# One context's cross-study groups, one per trait that has enough studies.
# @noRd
.enumCrossStudyForContext <- function(
    cx,
    data,
    scope,
    args,
    cols,
    allTrs
) {
    compact(map(
        allTrs,
        .enumCrossStudyGroupFor,
        data = data,
        scope = scope,
        args = args,
        cols = cols,
        cx = cx
    ))
}

# `map()` hands the trait first; .enumCrossStudyGroup takes it sixth.
# @noRd
.enumCrossStudyGroupFor <- function(tid, data, scope, args, cols, cx) {
    .enumCrossStudyGroup(data, scope, args, cols, cx, tid)
}

# One cross-study joint group for a (context, trait) cell, or NULL when fewer
# than two studies survive the scope filter -- a "joint" fit over one study is
# just that study, so the cell contributes nothing. Studies on one LD
# reference share its SNP order; studies each on their own reference (each
# ancestry its own panel) hold their z-scores over the union of their
# variants (.buildJointSumstatZUnion()), and the group one reference per
# condition, which only the fits across studies under the coupling read.
# @noRd
.enumCrossStudyGroup <- function(data, scope, args, cols, cx, tid) {
    candidates <- which(
        cols$context == cx &
            cols$trait == tid &
            is_in(cols$study, scope$studies)
    )
    keep <- map_lgl(
        candidates,
        .jointTupleRowInScope,
        studyCol = cols$study,
        cx = cx,
        tid = tid,
        scope = scope
    )
    tupleRows <- candidates[keep]
    if (length(tupleRows) < 2L) {
        return(NULL)
    }
    jz <- .crossStudyGroupZ(data, tupleRows, cols, args$cutoffs)
    new(
        "SumStatsJointGroup",
        conditions = tibble(
            study = cols$study[tupleRows],
            context = cx,
            trait = tid
        ),
        Z = jz$Z,
        ldReference = jz$ldReference,
        N = jz$nVec
    )
}

# The z-scores, sample sizes and LD of a cross-study group's rows: one
# reference and its SNP order when the rows share one, else each row's own
# reference and the union of their variants (.buildJointSumstatZUnion()).
# @noRd
.crossStudyGroupZ <- function(data, tupleRows, cols, cutoffs) {
    if (n_distinct(.ldRefKeys(data)[tupleRows]) > 1L) {
        refs <- map(tupleRows, .rowLdRef, x = data)
        jz <- .buildJointSumstatZUnion(
            tupleRows,
            cols,
            refs,
            list(data = data, cutoffs = cutoffs, label = "jointCrossStudy")
        )
        return(list_assign(jz, ldReference = refs))
    }
    ldReference <- .rowLdRef(data, tupleRows[[1L]])
    jz <- .buildJointSumstatZMatrix(
        data,
        tupleRows,
        cols$study[tupleRows],
        errorLabel = "jointCrossStudy",
        ldReference = ldReference,
        cutoffs = cutoffs
    )
    list_assign(jz, ldReference = ldReference)
}

# cross-study / individual: a MultiStudyQtlDataset's individual-level studies
# fitted together, one group per (context, trait) that two or more of its
# scoped studies carry. Their samples are disjoint, so a group stacks them:
# each study's samples in rows of their own, the union of the studies' variants
# in the columns, and each study's phenotype observed on its own rows alone
# (block-missing Y). Each study keeps its own residualization, filters and
# scaling. The study axis varies -> "joint" + jointStudies.
.enumCrossStudyIndividual <- function(data, scope, args = list()) {
    studies <- intersect(names(data), scope$studies)
    if (length(studies) < 2L) {
        return(list())
    }
    .jeConcat(map(
        unique(list_c(scope$contexts[studies])),
        .enumCrossStudyIndividualForContext,
        data = data,
        scope = scope,
        studies = studies,
        args = args,
        phenotypeFilter = .jointPhenotypeFilter(args)
    ))
}

# One context's cross-study units, one per trait two or more studies carry in
# it.
# @noRd
.enumCrossStudyIndividualForContext <- function(
    cx,
    data,
    scope,
    studies,
    args,
    phenotypeFilter
) {
    carried <- set_names(
        map(studies, .xsStudyTraits, cx = cx, data = data, scope = scope),
        studies
    )
    compact(map(
        unique(list_c(carried)),
        .deferCrossStudy,
        cx = cx,
        carried = carried,
        data = data,
        args = args,
        phenotypeFilter = phenotypeFilter
    ))
}

# The scoped, selected traits study `st` carries in context `cx`; none when the
# context is not one of its scoped ones.
# @noRd
.xsStudyTraits <- function(st, cx, data, scope) {
    if (!is_in(cx, scope$contexts[[st]])) {
        return(character(0))
    }
    .enumContextTraits(cx, data[[st]], scope, st)
}

# One (context, trait) cross-study unit, or NULL when fewer than two studies
# carry the trait with samples to fit. The phenotypes are read here, before any
# genotype, so the studies' samples are known to be disjoint before a block is
# read.
# @noRd
.deferCrossStudy <- function(tid, cx, carried, data, args, phenotypeFilter) {
    plans <- compact(map(
        names(keep(carried, .xsCarries, tid = tid)),
        .xsStudyPlan,
        tid = tid,
        cx = cx,
        data = data,
        args = args,
        phenotypeFilter = phenotypeFilter
    ))
    if (length(plans) < 2L) {
        return(NULL)
    }
    .xsRequireDisjointSamples(plans, glue("context '{cx}', trait '{tid}'"))
    .deferSelfReading(
        tid,
        .enumCrossStudyIndividualGroupFor,
        cx = cx,
        plans = plans,
        args = args
    )
}

# @noRd
.xsCarries <- function(traits, tid) {
    is_in(tid, traits)
}

# A cross-study unit's conditions, known before any genotype is read: those of
# every study planned into it (.deferCrossStudy(),
# .deferComposedCrossStudy()).
# @noRd
.xsUnitConditions <- function(unit) {
    list_rbind(map(unit$args$plans, "conditions"))
}

# One study's part of a cross-study unit, before any genotype is read: its
# phenotype, residualized as the study's own fits residualize it, and the
# genotypes it is to be read on. NULL when fewer than two samples have one.
# Its one condition is labelled by its study in the stacked Y.
# @noRd
.xsStudyPlan <- function(st, tid, cx, data, args, phenotypeFilter) {
    qd <- data[[st]]
    Y <- .fmResidPheno(
        qd,
        contexts = cx,
        traitId = tid,
        phenotypeFilter = phenotypeFilter,
        residualizationParam = args$residualizationParam
    )
    if (nrow(Y) < 2L) {
        return(NULL)
    }
    list(
        study = st,
        dataset = qd,
        Y = Y,
        conditions = tibble(study = st, context = cx, trait = tid),
        labels = st,
        spec = .qtlFitSpec(
            .fmGenoWindow(qd, tid, args$region, args$cisWindow),
            cx,
            rownames(Y)
        )
    )
}

# The studies of a cross-study group share no sample: its rows are each one
# study's, with residuals independent across studies, so a sample in two of
# them would be counted twice as two unrelated ones. `what` names the group.
# @noRd
.xsRequireDisjointSamples <- function(plans, what) {
    samples <- list_c(map(plans, .xsPlanSamples))
    shared <- unique(samples[duplicated(samples)])
    if (length(shared) == 0L) {
        return(invisible(NULL))
    }
    abort(c(
        glue(
            "jointCrossStudy: the studies fitted for {what} share ",
            "{length(shared)} sample(s)."
        ),
        i = glue("Studies: {str_flatten(map_chr(plans, 'study'), ', ')}."),
        i = str_c(
            "A cross-study fit stacks its studies' samples as rows of their ",
            "own, so it needs studies on disjoint samples."
        )
    ))
}

# @noRd
.xsPlanSamples <- function(plan) {
    rownames(plan$Y)
}

# One (context, trait) cross-study group, each study's genotypes read on a plan
# of its own (.xsStudyPiece()) and the studies stacked (.xsGroupOf()); NULL
# when fewer than two studies keep samples with genotypes.
# @noRd
.enumCrossStudyIndividualGroupFor <- function(tid, cx, plans, args) {
    pieces <- compact(map(plans, .xsStudyPiece, args = args))
    if (length(pieces) < 2L) {
        return(NULL)
    }
    .xsGroupOf(pieces)
}

# The studies' pieces stacked (.xsStack()) as one group, its conditions the
# pieces' in order.
# @noRd
.xsGroupOf <- function(pieces) {
    stacked <- .xsStack(pieces)
    new(
        "IndividualJointGroup",
        conditions = list_rbind(map(pieces, "conditions")),
        X = stacked$X,
        Y = stacked$Y,
        af = stacked$af
    )
}

# One study's residualized genotypes over its window, on its phenotype's
# samples, with their allele frequencies: read on the study's own dataset under
# the run's genotype filter and residualization, as its own fits read them.
# @noRd
.xsStudyPiece <- function(plan, args) {
    fits <- .qtlRunWork(
        .qtlWork(list(plan), list(plan$spec), .xsPieceOf),
        plan$dataset,
        args$genotypeFilter,
        args$residualizationParam,
        withAf = TRUE
    )
    fits[[1L]]
}

# A study's piece of its block: the samples the block shares with the
# phenotype, or NULL when fewer than two, or no variant, remain.
# @noRd
.xsPieceOf <- function(plan, block) {
    X <- block$X
    common <- intersect(rownames(X), rownames(plan$Y))
    if (length(common) < 2L || ncol(X) == 0L) {
        return(NULL)
    }
    list(
        study = plan$study,
        X = .qtlRowsOf(X, common),
        af = block$af %||% rep(NA_real_, ncol(X)),
        Y = plan$Y[common, , drop = FALSE],
        conditions = plan$conditions,
        labels = plan$labels
    )
}

# The studies' pieces as one design. Rows: each study's samples. Columns: the
# union of the studies' variants, matched by allele (matchVariants()), in
# genomic order. Where a study spells a variant's alleles the other way round,
# its genotypes are negated and its frequencies complemented into the union's
# frame. A variant a study lacks is a column of zeros in its rows -- its
# residualized genotypes have mean zero, so the column carries nothing there --
# and NA among its frequencies. Y holds each study's conditions on its own rows
# and NA elsewhere, one column per condition, labelled by the piece's
# `labels` (its study when it has none); af is variants x conditions, each
# condition with its study's frequencies.
# @noRd
.xsStack <- function(pieces) {
    ids <- .xsVariantUnion(map(pieces, .xsPieceIds))
    aligned <- map(pieces, .xsAlignPiece, ids = ids)
    labels <- map(pieces, .xsPieceLabels)
    xs <- map(aligned, "X")
    ys <- map(seq_along(pieces), .xsStudyY, pieces = pieces, labels = labels)
    afs <- map2(aligned, labels, .xsConditionAf)
    list(
        X = exec(rbind, !!!xs),
        Y = exec(rbind, !!!ys),
        af = `dimnames<-`(exec(cbind, !!!afs), list(ids, list_c(labels)))
    )
}

# The labels of a piece's Y columns: its own, else its study's (one column).
# @noRd
.xsPieceLabels <- function(piece) {
    piece$labels %||% piece$study
}

# A study's frequencies, aligned to the union, once per condition it holds.
# @noRd
.xsConditionAf <- function(aligned, labels) {
    matrix(aligned$af, nrow = length(aligned$af), ncol = length(labels))
}

# @noRd
.xsPieceIds <- function(piece) {
    colnames(piece$X)
}

# The union of the studies' variant ids, in genomic order: each study adds the
# variants no earlier one holds, matched by allele, in its own spelling.
# @noRd
.xsVariantUnion <- function(idSets) {
    ids <- reduce(idSets, .xsAddVariants)
    parsed <- parseVariantId(ids)
    ids[order(parsed$chrom, parsed$pos)]
}

# @noRd
.xsAddVariants <- function(held, ids) {
    m <- matchVariants(ids, held, removeStrandAmbiguous = FALSE)
    c(held, ids[!is_in(seq_along(ids), m$idxA)])
}

# A study's piece in the union's columns: its genotypes signed into the union's
# allele frame and zero where it lacks the variant; its frequencies likewise,
# complemented where flipped and NA where it lacks the variant.
# @noRd
.xsAlignPiece <- function(piece, ids) {
    m <- matchVariants(colnames(piece$X), ids, removeStrandAmbiguous = FALSE)
    at <- match(seq_along(ids), m$idxB)
    src <- coalesce(m$idxA[at], 1L)
    sign <- coalesce(m$sign[at], 0)
    af <- piece$af[src]
    X <- sweep(piece$X[, src, drop = FALSE], 2L, sign, "*")
    list(
        X = `dimnames<-`(X, list(rownames(piece$X), ids)),
        af = if_else(is.na(at), NA_real_, if_else(sign < 0, 1 - af, af))
    )
}

# Study `k`'s rows of the stacked phenotype: its own conditions in their
# columns, NA in the other studies'.
# @noRd
.xsStudyY <- function(k, pieces, labels) {
    y <- pieces[[k]]$Y
    cols <- map(seq_along(pieces), .xsYColumns, y = y, k = k, labels = labels)
    `dimnames<-`(
        exec(cbind, !!!cols),
        list(rownames(y), list_c(labels))
    )
}

# @noRd
.xsYColumns <- function(j, y, k, labels) {
    if (j == k) {
        return(unname(y))
    }
    matrix(NA_real_, nrow = nrow(y), ncol = length(labels[[j]]))
}

# cross-study composed / individual: a MultiStudyQtlDataset's individual-level
# studies joined on the study axis together with the context axis, the trait
# axis or both: one group per value of the axes the spec does not join on
# (each trait for c("study", "context"), each context for c("study",
# "trait"), one group for all three), its conditions every (study, context,
# trait) tuple the scoped studies carry. Each study's tuples are fitted on the
# samples it observes for all of them, as a study's own composed fit is
# (.composedYCol()); the studies are stacked as on the study axis alone
# (.xsStack()), each study's conditions observed on its own rows
# (block-missing Y), labelled by the joined axes' values.
.enumComposedCrossStudyIndividual <- function(data, scope, args = list()) {
    studies <- intersect(names(data), scope$studies)
    tuples <- list_rbind(map(
        studies,
        .xsStudyTuples,
        data = data,
        scope = scope
    ))
    if (is.null(tuples) || nrow(tuples) == 0L) {
        return(list())
    }
    complement <- setdiff(c("context", "trait"), args$axes)
    keys <- if (length(complement) == 0L) {
        rep("", nrow(tuples))
    } else {
        exec(str_c, !!!as.list(tuples[complement]), sep = "\r")
    }
    compact(map(
        unique(keys),
        .deferComposedCrossStudy,
        tuples = tuples,
        keys = keys,
        data = data,
        args = args,
        phenotypeFilter = .jointPhenotypeFilter(args)
    ))
}

# Study `st`'s scoped (context, trait) tuples, the traits each context carries.
# @noRd
.xsStudyTuples <- function(st, data, scope) {
    list_rbind(map(
        scope$contexts[[st]],
        .xsContextTuples,
        st = st,
        data = data,
        scope = scope
    ))
}

# @noRd
.xsContextTuples <- function(cx, st, data, scope) {
    traits <- .xsStudyTraits(st, cx, data, scope)
    tibble(
        study = rep(st, length(traits)),
        context = rep(cx, length(traits)),
        trait = traits
    )
}

# One composed cross-study unit, the tuples whose key is `key`, or NULL when
# fewer than two of them can be fitted. The phenotypes are read here, before
# any genotype, so the studies' samples are known to be disjoint before a
# block is read.
# @noRd
.deferComposedCrossStudy <- function(
    key,
    tuples,
    keys,
    data,
    args,
    phenotypeFilter
) {
    group <- tuples[keys == key, , drop = FALSE]
    plans <- compact(map(
        unique(group$study),
        .xsComposedStudyPlan,
        group = group,
        data = data,
        args = args,
        phenotypeFilter = phenotypeFilter
    ))
    if (sum(map_int(plans, .xsPlanWidth)) < 2L) {
        return(NULL)
    }
    .xsRequireDisjointSamples(
        plans,
        .xsGroupDescription(group, args$axes)
    )
    .deferSelfReading(
        key,
        .enumComposedCrossStudyGroupFor,
        plans = plans,
        args = args
    )
}

# How an error names a composed cross-study group: by the values of the axes
# it does not join on, or as the group of every condition.
# @noRd
.xsGroupDescription <- function(group, axes) {
    complement <- setdiff(c("context", "trait"), axes)
    if (length(complement) == 0L) {
        return("every (context, trait)")
    }
    str_flatten(
        str_c(complement, " '", map_chr(group[complement], 1L), "'"),
        ", "
    )
}

# @noRd
.xsPlanWidth <- function(plan) {
    ncol(plan$Y)
}

# Study `st`'s part of a composed cross-study unit, before any genotype is
# read: its tuples' phenotypes, residualized as its own fits residualize
# them, on the samples observed for any of them (all, under
# `completeSamples`), and the genotypes they are
# to be read on (the window of their traits). NULL when no tuple has a
# phenotype on two or more such samples.
# @noRd
.xsComposedStudyPlan <- function(st, group, data, args, phenotypeFilter) {
    rows <- group[group$study == st, , drop = FALSE]
    qd <- data[[st]]
    contexts <- unique(rows$context)
    resid <- .fmResidPheno(
        qd,
        contexts = contexts,
        traitId = unique(rows$trait),
        phenotypeFilter = phenotypeFilter,
        residualizationParam = args$residualizationParam
    )
    # A single context returns the bare matrix rather than a named list.
    YresList <- if (length(contexts) == 1L) {
        set_names(list(resid), contexts)
    } else {
        resid
    }
    shared <- .jointSamples(
        map(YresList, rownames),
        isTRUE(args$completeSamples)
    )
    cols <- map(
        map2(rows$trait, rows$context, .composedTuple),
        .composedYCol,
        YresList = YresList,
        commonSamples = shared
    )
    present <- !map_lgl(cols, is.null)
    if (!any(present)) {
        return(NULL)
    }
    .xsComposedPlanOf(
        st,
        qd,
        rows[present, , drop = FALSE],
        exec(cbind, !!!cols[present]),
        args
    )
}

# A composed cross-study plan from a study's present tuples `rows` and their
# phenotype columns `Y`, kept on the samples observing any of them, or all of
# them under `completeSamples` (.jointKeptRows()); NULL when fewer than two
# remain.
# @noRd
.xsComposedPlanOf <- function(st, qd, rows, Y, args) {
    kept <- .jointKeptRows(Y, isTRUE(args$completeSamples))
    if (sum(kept) < 2L) {
        return(NULL)
    }
    labels <- .xsConditionLabels(rows, args$axes)
    list(
        study = st,
        dataset = qd,
        Y = `colnames<-`(Y[kept, , drop = FALSE], labels),
        conditions = rows,
        labels = labels,
        spec = .qtlFitSpec(
            .fmGenoWindow(qd, unique(rows$trait), args$region, args$cisWindow),
            unique(rows$context),
            rownames(Y)[kept],
            .jointConditionSamples(
                Y[kept, , drop = FALSE],
                isTRUE(args$completeSamples)
            )
        )
    )
}

# The labels of conditions `rows` in a stacked Y: the values of the spec's
# axes, in study, context, trait order, joined by ":".
# @noRd
.xsConditionLabels <- function(rows, axes) {
    joined <- intersect(c("study", "context", "trait"), axes)
    exec(str_c, !!!as.list(rows[joined]), sep = ":")
}

# One composed cross-study group, each study's genotypes read on a plan of its
# own (.xsStudyPiece()) and the studies stacked (.xsGroupOf()); NULL when fewer
# than two conditions keep samples with genotypes.
# @noRd
.enumComposedCrossStudyGroupFor <- function(key, plans, args) {
    pieces <- compact(map(plans, .xsStudyPiece, args = args))
    if (sum(map_int(pieces, .xsPieceWidth)) < 2L) {
        return(NULL)
    }
    .xsGroupOf(pieces)
}

# @noRd
.xsPieceWidth <- function(piece) {
    ncol(piece$Y)
}

# composed / individual: ONE group joining every scoped (context, trait) tuple
# for the study. Both context and trait vary across conditions, so both collapse
# to "joint" (the conditions model handles multi-varying-axis uniformly; if the
# tuples happen to share a context it degrades to cross-trait, and vice versa).
.enumComposedIndividual <- function(data, scope, args = list()) {
    studyName <- studyName(data)
    if (!is_in(studyName, scope$studies)) {
        return(list())
    }
    verbose <- if (is.null(args$verbose)) 1 else args$verbose
    planned <- .composedPlan(
        data,
        scope,
        studyName,
        verbose,
        "composed",
        args$residualizationParam,
        args$phenotypeFilter,
        isTRUE(args$completeSamples)
    )
    if (is.null(planned)) {
        return(list())
    }
    list(.deferGroups(
        studyName,
        .enumComposedIndividualGroup,
        xTraits = planned$allTraits,
        xContexts = planned$allContexts,
        samples = planned$fitSamples,
        conditionSamples = planned$conditionSamples,
        planned = planned
    ))
}

# The composed group on `X`, or NULL when it has no usable (X, Y).
# @noRd
.enumComposedIndividualGroup <- function(studyName, planned, X) {
    xy <- .composedAlignXy(
        list(X = X, YresList = planned$YresList),
        planned$tuples,
        planned$completeSamples
    )
    if (is.null(xy)) {
        return(NULL)
    }
    # Conditions follow the fitted Y columns ("context:trait"), so dropped
    # tuples don't desync conditions from Y. Split on the first ":" (contexts
    # are simple labels; trait ids may themselves contain ":").
    labs <- colnames(xy$Y)
    conds <- tibble(
        study = studyName,
        context = str_remove(labs, ":.*$"),
        trait = str_remove(labs, "^[^:]*:")
    )
    new("IndividualJointGroup", conditions = conds, X = xy$X, Y = xy$Y)
}

# The run's resolved phenotype QC, or the univariate fits' own default -- drop
# a sample with a missing value, keep outliers -- when the engine record
# carries none.
# @noRd
.jointPhenotypeFilter <- function(args) {
    args$phenotypeFilter %||%
        .qtlResolvePhenotypeFilter(
            PhenotypeFilterParam(),
            naDefault = "drop",
            naAllowed = c("drop", "impute"),
            caller = "the joint engine"
        )
}

# univariate / individual: one 1-condition group per (study, context, trait) in
# scope -- the per-(context, trait) iteration expressed as engine groups, so
# univariate methods (lasso / enet / susie / ...) flow through the SAME per-
# method fitter + ensemble layer as the joint ones (minGroup = 1).
.enumUnivariateIndividual <- function(data, scope, args = list()) {
    studyName <- studyName(data)
    if (!is_in(studyName, scope$studies)) {
        return(list())
    }
    phenotypeFilter <- .jointPhenotypeFilter(args)
    .jeConcat(map(
        scope$contexts[[studyName]],
        .enumUnivariateForContext,
        data = data,
        scope = scope,
        args = args,
        studyName = studyName,
        phenotypeFilter = phenotypeFilter
    ))
}

# The traits of context `cx` that a study's scope selects.
# @noRd
.enumContextTraits <- function(cx, data, scope, studyName) {
    se <- .qtlContextSe(data, context = cx)
    keep(
        intersect(scope$traits[[studyName]], rownames(se)),
        .traitSelectedAt,
        traitId = scope$traitSelection,
        s = studyName,
        cx = cx
    )
}

# One context's univariate units, one per trait it carries. Their phenotypes are
# built here, before any genotype is read: the samples a fit is on are what
# decide which traits can share a residualized X.
# @noRd
.enumUnivariateForContext <- function(
    cx,
    data,
    scope,
    args,
    studyName,
    phenotypeFilter
) {
    traits <- .enumContextTraits(cx, data, scope, studyName)
    map(
        traits,
        .deferUnivariate,
        data = data,
        args = args,
        studyName = studyName,
        cx = cx,
        phenotypeFilter = phenotypeFilter
    )
}

# One trait's deferred univariate unit.
# @noRd
.deferUnivariate <- function(
    tid,
    data,
    args,
    studyName,
    cx,
    phenotypeFilter
) {
    Y <- .fmResidPheno(
        data,
        contexts = cx,
        traitId = tid,
        phenotypeFilter = phenotypeFilter,
        residualizationParam = args$residualizationParam
    )
    .deferGroups(
        tid,
        .enumUnivariateGroupFor,
        xTraits = tid,
        xContexts = cx,
        samples = rownames(Y),
        studyName = studyName,
        cx = cx,
        Y = Y
    )
}

# One (context, trait) univariate group on `X`, or NULL when fewer than two
# samples are shared between its genotypes and its phenotype.
# @noRd
.enumUnivariateGroupFor <- function(tid, studyName, cx, Y, X) {
    common <- intersect(rownames(X), rownames(Y))
    if (length(common) < 2L) {
        return(NULL)
    }
    new(
        "IndividualJointGroup",
        conditions = tibble(study = studyName, context = cx, trait = tid),
        X = .qtlRowsOf(X, common),
        Y = Y[common, , drop = FALSE]
    )
}

# composed / sumstats: general N-axis joint. `args$axes` (subset of study /
# context / trait) names the collapsed axes; rows split by the complement
# (fixed) axes form one group each. Reuses .enumerateComposedSumstatGroups.
.enumComposedSumstats <- function(data, scope, args = list()) {
    axes <- args$axes %||% c("context", "trait")
    gi <- .enumerateComposedSumstatGroups(list(axes = axes), data, scope)
    if (is.null(gi)) {
        return(list())
    }
    # `gi$groups` comes from split(), so it is NAMED; map() would carry those
    # names onto the groups, which the record assembly downstream does not
    # expect (the loop this replaced appended positionally).
    unname(compact(map(
        gi$groups,
        .enumComposedGroupFor,
        data = data,
        gi = gi,
        args = args
    )))
}

# One composed cell's group, or NULL when it spans fewer than two tuples --
# a "joint" fit over one tuple is just that tuple. A cell joining studies on
# references of their own is built as .enumComposedStudyGroup() builds it.
# @noRd
.enumComposedGroupFor <- function(gIdx, data, gi, args) {
    if (length(gIdx) < 2L) {
        return(NULL)
    }
    label <- "composed (QtlSumStats)"
    if (is_in("study", gi$axes) && n_distinct(.ldRefKeys(data)[gIdx]) > 1L) {
        return(.enumComposedStudyGroup(gIdx, data, gi, args, label))
    }
    ldReference <- .jointRowsLdRef(data, gIdx, label)
    jz <- .buildJointSumstatZMatrix(
        data,
        gIdx,
        map_chr(gIdx, .jointGroupColLabel, gi = gi),
        errorLabel = label,
        ldReference = ldReference,
        cutoffs = args$cutoffs
    )
    new(
        "SumStatsJointGroup",
        conditions = tibble(
            study = gi$studyCol[gIdx],
            context = gi$contextCol[gIdx],
            trait = gi$traitCol[gIdx]
        ),
        Z = jz$Z,
        ldReference = ldReference,
        N = jz$nVec
    )
}

# A composed cell joining studies each on its own LD reference, as the study
# axis alone joins them (.crossStudyGroupZ()): one reference per condition,
# the same for a study's conditions, which share its samples
# (.jointRowsLdRef() refuses a study whose rows do not), and the z-scores over
# the union of the studies' variants, NA at a variant a condition lacks.
# @noRd
.enumComposedStudyGroup <- function(gIdx, data, gi, args, label) {
    walk(
        split(gIdx, gi$studyCol[gIdx]),
        .jointRowsLdRef,
        data = data,
        label = label
    )
    refs <- map(gIdx, .rowLdRef, x = data)
    jz <- .buildJointSumstatZUnion(
        gIdx,
        list(study = gi$studyCol, context = gi$contextCol, trait = gi$traitCol),
        refs,
        list(data = data, cutoffs = args$cutoffs, label = label),
        labels = map_chr(gIdx, .jointGroupColLabel, gi = gi)
    )
    new(
        "SumStatsJointGroup",
        conditions = tibble(
            study = gi$studyCol[gIdx],
            context = gi$contextCol[gIdx],
            trait = gi$traitCol[gIdx]
        ),
        Z = jz$Z,
        ldReference = refs,
        N = jz$nVec
    )
}

# ---- engine -----------------------------------------------------------------

# Twas per-group args: resolve the group's fine-mapping fits + CV (keyed on its
# first condition -- the joint fit is shared across conditions) and fix ONE
# shared fold partition (so every method's out-of-fold CV predictions align for
# the ensemble layer). Returns `args` unchanged for fine-mapping pipelines.
.twasGroupArgs <- function(g, pipeline, args, tokens) {
    if (!is(pipeline, "TwasJointPipeline")) {
        return(args)
    }
    cfg <- .jpConfig(pipeline)
    cond <- .jgConditions(g)
    standardized <- if (is(g, "IndividualJointGroup")) cfg$standardized
    groupFmArgs <- .twasGroupFmArgs(args, cond, tokens, standardized)
    out <- list_assign(args, !!!groupFmArgs)
    cv <- cfg$crossValidationParam %||% list()
    if (!.cvEnabled(cv) || !is(g, "IndividualJointGroup")) {
        return(out)
    }
    list_assign(
        out,
        samplePartition = .jointCvPartition(
            fmCv = out$fineMappingCv,
            userSp = args$samplePartition %||% cv$samplePartition,
            sampleIds = rownames(.jgX(g)),
            cvFolds = cv$folds
        )
    )
}

# The group's fine-mapping fits and CV, from the fine-mapping fit over exactly
# its conditions (.twasRequireFmGroup()): the fits read off its first
# condition's row (every condition's row of a joint fit keys the one fit), and
# each condition's column of each fit (.twasGroupFmColumns()). A group of one
# condition reads that condition's own fits. Empty when the caller supplied no
# fine-mapping result.
# @noRd
.twasGroupFmArgs <- function(args, cond, tokens, standardized) {
    fmRes <- args$fineMappingResult
    if (is.null(fmRes)) {
        return(list())
    }
    joint <- .jointKeyOfConditions(cond)
    .twasRequireFmGroup(fmRes, cond, joint, tokens)
    if (!is.null(standardized) && !is.null(fmRes$standardized)) {
        .twasCheckFmScale(fmRes, cond, joint, tokens, standardized)
    }
    nR <- if (is.null(args$nRegions)) 1L else args$nRegions
    bi <- if (is.null(args$regionIndex)) 1L else args$regionIndex
    af <- .twasFineMappingFits(
        fmRes,
        studyName = as.character(cond$study[[1L]]),
        context = as.character(cond$context[[1L]]),
        trait = as.character(cond$trait[[1L]]),
        joint = joint
    )
    list(
        fittedModels = .twasFitsForRegion(af, bi, nR),
        # A multi-region fit's variants are its regions', which its row does
        # not tell apart; only a single region's are checked.
        fittedIds = if (nR == 1L) {
            .twasFineMappingFitIds(
                fmRes,
                studyName = as.character(cond$study[[1L]]),
                context = as.character(cond$context[[1L]]),
                trait = as.character(cond$trait[[1L]]),
                joint = joint,
                tokens = names(af)
            )
        },
        fineMappingCv = .twasGroupFmCv(fmRes, cond, joint),
        fmColumns = .twasGroupFmColumns(fmRes, cond, joint, names(af))
    )
}

# TWAS reuses both full-data weights and fold predictions. Check the scale
# of the rows it reads, including CV-only rows, leaving unrecorded scales
# and unrelated methods or groups alone.
# @noRd
.twasCheckFmScale <- function(fmRes, cond, joint, tokens, standardized) {
    for (token in intersect(tokens, .twasFineMappingTokens())) {
        rows <- .twasFmConditionRows(fmRes, token, cond, joint)
        if (any(fmRes$standardized[rows] != standardized, na.rm = TRUE)) {
            abort(c(
                glue(
                    "twasWeightsPipeline: the '{token}' fine-mapping result ",
                    "for {.twasConditionsLabel(cond)} used scaleResiduals = ",
                    "{!standardized}, but this run uses {standardized}."
                ),
                i = str_c(
                    "Use the same ResidualizationParam(scaleResiduals = ) ",
                    "in fineMappingPipeline() and twasWeightsPipeline()."
                )
            ))
        }
    }
    invisible(NULL)
}

# Fine-mapping and TWAS group conditions alike, so a group reads a joint
# fine-mapping method only from that method's fit over exactly its conditions.
# Fits of its conditions over others are a divergence between the two runs,
# not a fit to borrow; with none at all, there is nothing to read.
# @noRd
.twasRequireFmGroup <- function(fmRes, cond, joint, tokens) {
    if (nrow(cond) < 2L) {
        return(invisible(NULL))
    }
    walk(
        keep(
            intersect(tokens, names(.twasFineMappingMethodAdapters)),
            .twasIsMultivariateToken
        ),
        .twasRequireFmGroupFor,
        fmRes = fmRes,
        cond = cond,
        joint = joint
    )
}

# @noRd
.twasRequireFmGroupFor <- function(token, fmRes, cond, joint) {
    own <- .twasFmConditionRows(fmRes, token, cond, joint)
    if (length(own) > 0L) {
        return(invisible(NULL))
    }
    others <- .twasFmConditionRows(fmRes, token, cond, NULL)
    groups <- unique(map_chr(others, .twasFmGroupLabelAt, fmRes = fmRes))
    found <- if (length(groups) == 0L) {
        "it holds none of these conditions"
    } else {
        str_c(
            "its fits of these conditions are over ",
            str_flatten(groups, "; ")
        )
    }
    abort(c(
        glue(
            "twasWeightsPipeline: fineMappingResult has no {token} fit over ",
            "exactly {.twasJointKeyLabel(joint)} ",
            "({.twasConditionsLabel(cond)}), the group this run fits them ",
            "in; {found}."
        ),
        i = str_c(
            "TWAS reads a joint fine-mapping fit only for the group it was ",
            "fitted over: run both pipelines with the same jointSpecification ",
            "and the same contexts / traitId selection."
        )
    ))
}

# The rows `token` holds for the conditions `cond`, those of joint group
# `joint` (any group when NULL).
# @noRd
.twasFmConditionRows <- function(fmRes, token, cond, joint) {
    list_c(
        pmap(
            list(
                studyName = as.character(cond$study),
                context = as.character(cond$context),
                trait = as.character(cond$trait)
            ),
            .twasFmTokenRows,
            x = fmRes,
            token = token,
            joint = joint
        ),
        ptype = integer()
    )
}

# Row `i`'s group as a label (.twasJointKeyLabel()).
# @noRd
.twasFmGroupLabelAt <- function(i, fmRes) {
    .twasJointKeyLabel(.jointKeyAt(fmRes, i))
}

# A joint key as text: its set axes, or "no joint group".
# @noRd
.twasJointKeyLabel <- function(joint) {
    set <- discard(joint, is.na)
    if (length(set) == 0L) {
        return("no joint group")
    }
    str_flatten(str_c(names(set), " = ", unlist(set)), ", ")
}

# The first conditions of `cond` as "(study, context, trait)" text.
# @noRd
.twasConditionsLabel <- function(cond) {
    shown <- head(str_c(cond$study, ", ", cond$context, ", ", cond$trait), 3L)
    more <- if (nrow(cond) > 3L) {
        str_c(" and ", nrow(cond) - 3L, " more")
    } else {
        ""
    }
    str_c(str_flatten(str_c("(", shown, ")"), ", "), more)
}

# Each condition's column of the group's fine-mapping fit, per method among
# `tokens`: its row's position in the fit's condition axis, NA for a
# condition the fit has no row of. NULL for a group of one condition, whose
# fits have one column.
# @noRd
.twasGroupFmColumns <- function(fmRes, cond, joint, tokens) {
    if (nrow(cond) < 2L) {
        return(NULL)
    }
    set_names(
        map(
            tokens,
            .twasFmColumnsFor,
            fmRes = fmRes,
            cond = cond,
            joint = joint
        ),
        tokens
    )
}

# @noRd
.twasFmColumnsFor <- function(token, fmRes, cond, joint) {
    map_int(
        seq_len(nrow(cond)),
        .twasFmColumnAt,
        token = token,
        fmRes = fmRes,
        cond = cond,
        joint = joint
    )
}

# @noRd
.twasFmColumnAt <- function(r, token, fmRes, cond, joint) {
    rows <- .twasFmTokenRows(
        fmRes,
        token,
        as.character(cond$study[[r]]),
        as.character(cond$context[[r]]),
        as.character(cond$trait[[r]]),
        joint
    )
    if (length(rows) == 0L) {
        return(NA_integer_)
    }
    as.integer(.fmrJointIndexAt(fmRes, rows[[1L]]))
}

# The group's fine-mapping CV with one prediction column and one performance
# row per condition, in the group's order -- the shape .jointTwasCvResult()
# gives, which the per-condition slice indexes. A joint fit stores each
# condition's slice on that condition's row, so the first row alone covered
# only the first condition. The rows are those of the group's own fit
# (`joint`). A method is handed off only when every condition carries its
# CV, and only from one fold partition.
# @noRd
.twasGroupFmCv <- function(fmRes, cond, joint) {
    cvs <- pmap(
        list(
            studyName = as.character(cond$study),
            context = as.character(cond$context),
            trait = as.character(cond$trait)
        ),
        .twasCvResultFor,
        fineMappingResult = fmRes,
        joint = joint
    )
    if (length(cvs) == 1L) {
        return(cvs[[1L]])
    }
    if (any(map_lgl(cvs, is.null))) {
        return(NULL)
    }
    .twasCheckGroupPartitions(map(cvs, "samplePartition"), cond)
    list(
        samplePartition = cvs[[1L]]$samplePartition,
        prediction = .twasCvBindKeys(map(cvs, "prediction"), cbind),
        inner = .twasCvBindKeys(map(cvs, "inner"), cbind),
        performance = .twasCvBindKeys(map(cvs, "performance"), rbind)
    )
}

# The conditions of one joint group were cross-validated together, so their
# fine-mapping rows share one fold partition. Rows from separate runs would
# pair out-of-fold predictions made on different folds.
# @noRd
.twasCheckGroupPartitions <- function(partitions, cond) {
    if (all(map_lgl(partitions, identical, partitions[[1L]]))) {
        return(invisible(NULL))
    }
    labels <- str_c(cond$study, cond$context, cond$trait, sep = ":")
    abort(glue(
        "twasWeightsPipeline: the fine-mapping cross-validation of ",
        "{str_c(labels, collapse = ', ')} used different fold partitions; ",
        "a joint group needs the CV of one joint fit."
    ))
}

# Per key every condition carries, the conditions' pieces bound into one
# matrix: cbind for sample x condition predictions, rbind for condition x
# metric performance.
# @noRd
.twasCvBindKeys <- function(pieces, bind) {
    keys <- reduce(map(pieces, names), intersect)
    set_names(map(keys, .twasCvBindKey, pieces = pieces, bind = bind), keys)
}

# @noRd
.twasCvBindKey <- function(key, pieces, bind) {
    keyValues <- map(pieces, key)
    exec(bind, !!!keyValues)
}

# The fold partition every method in this group is scored on. A fine-mapping
# CV carries fits tied to its own folds, so when one is present it governs:
# the other weight methods are cross-validated on those same folds, which is
# what makes their scores comparable to the fine-mapping method's.
# @noRd
.jointCvPartition <- function(fmCv, userSp, sampleIds, cvFolds) {
    fmSp <- fmCv$samplePartition
    if (is.null(fmSp)) {
        if (!is.null(userSp)) {
            return(userSp)
        }
        return(.normalizeCvFolds(cvFolds, NULL, sampleIds)$samplePartition)
    }
    .jointCheckFmCvSamples(fmSp, sampleIds)
    .jointCheckPartitionAgreement(fmSp, userSp)
    fmSp
}

# Resume an unseeded run on its original folds, even when the first method
# is new. Otherwise draw once for the whole group.
.twasGroupPartition <- function(g, cfg, cached) {
    ids <- rownames(.jgX(g))
    if (is.null(cfg$seed)) {
        for (rows in cached) {
            sp <- cvResult(rows[[1L]])$samplePartition
            if (setequal(sp$Sample, ids)) return(sp)
        }
    }
    cv <- cfg$crossValidationParam
    .applySeed(cfg$seed)
    # Seeded CV draws the variant subset before assigning samples to folds.
    cap <- cv$maxVariants %||% -1
    if (!is.null(cfg$seed) && cap > 0 && cap < ncol(.jgX(g))) {
        .cvSelectVariants(.jgX(g), cap, NULL, 0)
    }
    .cvSamplePartition(ids, cv$folds)
}

# Every sample the fine-mapping folds name must be a sample of the dataset
# being scored. Otherwise a fold's held-out rows cannot be located here, and
# the fits would be scored against samples they were never separated from.
# @noRd
.jointCheckFmCvSamples <- function(fmSp, sampleIds) {
    unmatched <- setdiff(as.character(fmSp$Sample), as.character(sampleIds))
    if (length(unmatched) == 0L) {
        return(invisible(NULL))
    }
    shown <- str_flatten(head(unmatched, 5L), ", ")
    more <- if (length(unmatched) > 5L) {
        str_c(" (and ", length(unmatched) - 5L, " more)")
    } else {
        ""
    }
    msg <- glue(
        "twasWeightsPipeline: {length(unmatched)} sample(s) in the ",
        "fine-mapping cross-validation folds are not in this dataset: ",
        "{shown}{more}. The fold fits must come from a fineMappingPipeline() ",
        "run on these same samples."
    )
    abort(msg)
}

# An explicitly supplied partition that disagrees with the fine-mapping CV's
# is ambiguous -- the fold fits belong to one of them, and silently choosing
# would score some methods on folds the others never saw.
# @noRd
.jointCheckPartitionAgreement <- function(fmSp, userSp) {
    if (is.null(userSp)) {
        return(invisible(NULL))
    }
    if (identical(.cvPartitionKey(userSp), .cvPartitionKey(fmSp))) {
        return(invisible(NULL))
    }
    msg <- glue(
        "twasWeightsPipeline: the supplied `samplePartition` differs from ",
        "the fine-mapping cross-validation's own folds. The fine-mapping ",
        "fold fits belong to that partition, so pass it (or omit ",
        "`samplePartition` and let it be reused)."
    )
    abort(msg)
}

# Append one output record per (condition, method) to the joint-rows accumulator
# `rows` (mutated by reference), resolving each condition's fine-mapping region
# + trait position. `grp` bundles the per-group invariants list(cond, js, jc,
# jt).
# @noRd
.jointEntryRecords <- function(entries, method, grp, data) {
    cond <- grp$cond
    n <- min(length(entries), nrow(cond))
    recs <- map(
        seq_len(n),
        .jointEntryRecordAt,
        entries = entries,
        cond = cond,
        method = method,
        grp = grp,
        data = data,
        jointIndex = .jointIndexOf(entries[seq_len(n)], grp)
    )
    compact(recs)
}

# Each entry's position in its joint fit's condition axis: its rank among the
# group's fitted conditions, as a condition the SER screen dropped has no
# entry. NA for a group that is not a joint fit.
# @noRd
.jointIndexOf <- function(entries, grp) {
    out <- rep(NA_integer_, length(entries))
    if (!.jointGroupIsJoint(grp)) {
        return(out)
    }
    fitted <- !map_lgl(entries, is.null)
    replace(out, fitted, seq_len(sum(fitted)))
}

# Whether group `grp` joins conditions (a joint* axis is set).
# @noRd
.jointGroupIsJoint <- function(grp) {
    any(map_lgl(list(grp$js, grp$jc, grp$jt), .jointAxisIsSet))
}

# @noRd
.jointAxisIsSet <- function(value) {
    length(value) == 1L && !is.na(value)
}

# Run one dispatch cell: enumerate joint groups, fit each method (S4 dispatch on
# the group x pipeline pair) per group, accumulate per-context rows, build the
# per-pipeline result. The loop is GROUP-outer / token-inner so the twas
# ensemble layer can combine a group's per-method fits in place (FM is
# unaffected by the loop order). Per-method fitting is identical for FM and twas
# -- one method -> per-condition entries; the SR-TWAS ensemble is a layer ON TOP
# of that.
.runJointCell <- function(cell, pipeline, data, scope, tokens, args = list()) {
    .qtlRunWork(
        .jointCellWork(cell, pipeline, data, scope, tokens, args),
        data,
        args$genotypeFilter,
        args$residualizationParam,
        is(pipeline, "FmJointPipeline")
    )
}

# One joint cell's fits, planned: its units enumerated, none of them built yet.
# @noRd
.jointCellWork <- function(cell, pipeline, data, scope, tokens, args = list()) {
    # PC groups are labelled by component, not by trait: their enumerator
    # applies the selection itself, to the traits the components come from.
    selection <- if (identical(.jcPattern(cell), "topPc")) {
        NULL
    } else {
        scope$traitSelection
    }
    doEnsemble <- is(pipeline, "TwasJointPipeline") &&
        isTRUE(.jpConfig(pipeline)$ensembleParam$enabled)
    units <- .jcEnumerate(cell)(data, scope, args)
    .qtlWork(
        units,
        map(units, .unitSpec, data = data, args = args),
        .jointCellUnit,
        list(
            selection = selection,
            minGroup = .jcMinGroup(cell),
            pipeline = pipeline,
            data = data,
            tokens = tokens,
            args = args,
            doEnsemble = doEnsemble
        ),
        .jointCellResult,
        list(pipeline = pipeline)
    )
}

# A joint cell's result, from its units' fits.
# @noRd
.jointCellResult <- function(fits, pipeline) {
    fitted <- discard(fits, is.null)
    if (length(fitted) == 0L) {
        return(NULL)
    }
    construct(pipeline, .jeConcat(fitted))
}

# One enumerated unit built, filtered and fitted: the records of its groups,
# or NULL when none survives the selection and the minimum size. The unit is
# built here, inside the loop, so a residualized X of its own is let go before
# the next unit's is built.
# @noRd
.jointCellUnit <- function(
    unit,
    selection,
    minGroup,
    pipeline,
    data,
    tokens,
    args,
    doEnsemble,
    block = NULL
) {
    groups <- .unitGroups(unit, block) |>
        map(.jointGroupSelect, traitId = selection) |>
        compact() |>
        keep(.jointGroupMeetsMin, minGroup = minGroup)
    if (length(groups) == 0L) {
        return(NULL)
    }
    list_flatten(map(
        groups,
        .jointCellGroup,
        pipeline = pipeline,
        data = data,
        tokens = tokens,
        args = args,
        doEnsemble = doEnsemble,
        block = block
    ))
}

# A unit of joint groups not built yet: the function that builds it from a
# residualized X, its arguments, `x` first, and the genotypes it will be built
# on (the traits that name their window, the contexts of their covariates and
# the samples it may fit, and of a group fitting each condition on its own
# samples, those of each condition). The individual-level enumerators return
# these: their phenotypes are in hand, so what can share an X is known before
# any genotype is read, and a unit's X exists only while its groups are fitted.
# A unit is one group, or a context's principal components, which share one X.
# @noRd
.deferGroups <- function(
    x,
    builder,
    xTraits,
    xContexts,
    samples,
    ...,
    conditionSamples = NULL
) {
    list(
        builder = builder,
        args = list(x, ...),
        xTraits = xTraits,
        xContexts = xContexts,
        samples = samples,
        conditionSamples = conditionSamples
    )
}

# A unit not built yet that reads its own genotypes when it is: a cross-study
# group needs a block from each study, which no one dataset's read gives, so the
# builder reads them itself and is handed no X.
# @noRd
.deferSelfReading <- function(x, builder, ...) {
    list(builder = builder, args = list(x, ...), readsOwn = TRUE)
}

# The genotypes a unit's fits are on; none for a group already built, which
# holds its own, or for a unit that reads its own.
# @noRd
.unitSpec <- function(unit, data, args) {
    if (is(unit, "JointGroup") || isTRUE(unit$readsOwn)) {
        return(NULL)
    }
    .qtlFitSpec(
        .fmGenoWindow(data, unit$xTraits, args$region, args$cisWindow),
        unit$xContexts,
        unit$samples,
        unit$conditionSamples
    )
}

# The groups of an enumerated unit: built on `block` when it was deferred, as
# given when it was enumerated built (the summary-statistics groups, which hold
# no X).
# @noRd
.unitGroups <- function(unit, block = NULL) {
    built <- if (is(unit, "JointGroup")) unit else .unitBuild(unit, block)
    if (is(built, "JointGroup")) {
        return(list(built))
    }
    compact(as.list(built))
}

# A deferred unit built: on `block`, or on the blocks it reads itself.
# @noRd
.unitBuild <- function(unit, block) {
    unitArgs <- unit$args
    if (isTRUE(unit$readsOwn)) {
        return(exec(unit$builder, !!!unitArgs))
    }
    exec(unit$builder, !!!unitArgs, X = block$X)
}

# The group less any (context, trait) condition a per-context `traitId`
# selection leaves out, or NULL when it leaves out every one. A NULL
# selection keeps the group whole.
# @noRd
.jointGroupSelect <- function(g, traitId) {
    if (is.null(traitId)) {
        return(g)
    }
    cond <- .jgConditions(g)
    .jgKeepConditions(
        g,
        map_lgl(
            seq_len(nrow(cond)),
            .jointConditionSelectedAt,
            cond = cond,
            traitId = traitId
        )
    )
}

# Whether the selection keeps condition `i` of a group's conditions table.
# @noRd
.jointConditionSelectedAt <- function(i, cond, traitId) {
    .traitSelectedAt(
        cond$trait[[i]],
        traitId,
        cond$study[[i]],
        cond$context[[i]]
    )
}

# Fit every token for one joint group -> records, plus the optional SR-TWAS
# ensemble layer (built ON TOP of the shared per-method fits, when >= 2 methods
# produced entries).
# @noRd
.jointCellGroup <- function(
    g,
    pipeline,
    data,
    tokens,
    args,
    doEnsemble,
    block = NULL
) {
    grp <- .jointGroupProvenance(g, data, args)
    rowTokens <- .jointRowTokens(tokens, pipeline, g)
    fitArgs <- .jointGroupFitArgs(g, pipeline, args, block, rowTokens)
    cached <- compact(map(set_names(rowTokens), function(token) {
        .jointTokenCacheLookup(pipeline, token, grp$cond, args$cache)
    }))
    cfg <- .jpConfig(pipeline)
    if (is(pipeline, "TwasJointPipeline") &&
        .cvEnabled(cfg$crossValidationParam)) {
        # A matching fold assignment alone says nothing about the data fitted.
        cv <- cfg$crossValidationParam
        X <- .jgX(g)
        Y <- .jgY(g)
        key <- rlang::hash(list(
            X, Y, fitArgs$nestedData, cv$maxVariants, cfg$seed,
            cfg$fitRetention, cfg$retainX
        ))
        fitArgs$trainingKey <- map_chr(set_names(rowTokens), function(token) {
            opts <- .jointTwasGroupPriors(fitArgs, token, grp$cond, colnames(Y))
            ma <- .jointTwasGroupMethodArgs(opts, token, X, grp$cond, cfg)
            rlang::hash(list(
                key, ma, opts$fmColumns[[token]], opts$dataDrivenPriorMatricesCv,
                .jointTwasCvRequested(cv$weightMethods, token),
                .twasFmHandoffCv(opts$fineMappingCv, token)
            ))
        })
        cached <- compact(imap(cached, function(rows, token) {
            if (every(rows, function(row) {
                identical(cvResult(row)$trainingKey, fitArgs$trainingKey[[token]])
            })) rows
        }))
        # User and fine-mapping folds take precedence over cached folds.
        fitArgs$samplePartition <- fitArgs$samplePartition %||%
            .twasGroupPartition(g, cfg, cached)
        if (length(cached)) {
            key <- .cvPartitionKey(fitArgs$samplePartition)
            cached <- keep(cached, function(rows) {
                every(rows, function(row) {
                    sp <- cvResult(row)$samplePartition
                    identical(.cvPartitionKey(sp), key)
                })
            })
        }
    }
    perTokenEntries <- compact(map(set_names(rowTokens), function(token) {
        cached[[token]] %||% fitJointGroup(g, pipeline, token, fitArgs)
    }))
    tokenRecords <- .jeConcat(map(
        names(perTokenEntries),
        .jointTokenRecords,
        perTokenEntries = perTokenEntries,
        grp = grp,
        data = data
    ))
    stacking <- .twasStacksGroup(pipeline, g, tokens)
    if (!doEnsemble || (length(perTokenEntries) < 2L && !stacking)) {
        return(tokenRecords)
    }
    c(
        tokenRecords,
        .jointEntryRecords(
            .jointEnsembleEntries(
                g,
                perTokenEntries,
                pipeline,
                list_assign(
                    args, samplePartition = fitArgs$samplePartition,
                    nestedData = fitArgs$nestedData
                ),
                block,
                stacking
            ),
            "ensemble",
            grp,
            data
        )
    )
}

# The tokens whose fits of group `g` become its rows: all but those a group
# of two or more conditions holds only to stack them across studies
# (EnsembleParam(acrossStudies = TRUE)), which are fitted there one study at
# a time (.twasStackEntries()) and make no rows, as each study's own run has
# them.
# @noRd
.jointRowTokens <- function(tokens, pipeline, g) {
    cond <- .jgConditions(g)
    if (!is(pipeline, "TwasJointPipeline") || nrow(cond) < 2L) {
        return(tokens)
    }
    discard(
        tokens,
        .twasOnlyStacked,
        cond = cond,
        path = .jointGroupPath(g),
        cfg = .jpConfig(pipeline)
    )
}

# Whether the group of conditions `cond` holds `token` only to stack it: the
# ensemble across studies stacks it there, and no mode of its own fits it.
# @noRd
.twasOnlyStacked <- function(token, cond, path, cfg) {
    layout <- .jointLayout(cond)
    .twasStacksOn(token, layout, path, cfg) &&
        !.twasJointAdmits(
            token,
            layout,
            .jointVaryingAxes(cond),
            path,
            cfg,
            exclude = "stacked"
        )
}

# The path a group's fits take: "sumstat" for summary statistics, else
# "individual".
# @noRd
.jointGroupPath <- function(g) {
    if (is(g, "SumStatsJointGroup")) "sumstat" else "individual"
}

# Whether a run stacks across the studies of group `g`: one of the methods
# handed to it, `tokens`, is stacked on a group of its layout.
# @noRd
.twasStacksGroup <- function(pipeline, g, tokens) {
    if (!is(pipeline, "TwasJointPipeline")) {
        return(FALSE)
    }
    any(map_lgl(
        tokens,
        .twasStacksOn,
        layout = .jointLayout(.jgConditions(g)),
        path = .jointGroupPath(g),
        cfg = .jpConfig(pipeline)
    ))
}

# @noRd
.twasStacksOn <- function(token, layout, path, cfg) {
    is_in("stacked", .twasJointModes(token, path, cfg)) &&
        .twasModeFits("stacked", layout, path)
}

# A group's ensemble entries, per condition: its methods' out-of-fold
# predictions stacked (.twasEnsembleLayer()), with each study's own fits
# (.twasStackEntries()) when it is stacked across studies, cross-validated on
# the fold partition its methods share (`args$samplePartition`). On summary
# statistics only a group across studies is stacked here, on held-out splits
# (.twasSumstatEnsembleLayer()), as each study's own methods are stacked one
# tuple at a time.
# @noRd
.jointEnsembleEntries <- function(
    g,
    perTokenEntries,
    pipeline,
    args,
    block,
    stacking
) {
    cfg <- .jpConfig(pipeline)
    if (is(g, "SumStatsJointGroup")) {
        if (!stacking) {
            return(list())
        }
        return(.twasSumstatEnsembleLayer(
            g,
            .twasCoupledEntries(perTokenEntries, g, cfg),
            cfg,
            args
        ))
    }
    stack <- if (stacking) .twasStackEntries(g, pipeline, args, block)
    .twasEnsembleLayer(
        g, perTokenEntries, cfg, stack %||% list(), args$nestedData
    )
}

# The entries of the methods a summary-statistics group's ensemble across
# studies refits on its held-out splits (.twasCoupledStackMethod()): those
# fitted coupled on the group.
# @noRd
.twasCoupledEntries <- function(perTokenEntries, g, cfg) {
    perTokenEntries[map_lgl(
        names(perTokenEntries),
        .twasFitsCoupled,
        cond = .jgConditions(g),
        cfg = cfg
    )]
}

# @noRd
.twasFitsCoupled <- function(token, cond, cfg) {
    identical(.jointTwasGroupMode(token, cond, cfg, "sumstat"), "coupled")
}

# Each study's own fit of every method a group across studies stacks, as
# entries by condition: fitted on the study's samples alone (the other
# studies' rows are missing from its condition), neither coupled nor joint,
# and never read from the resume cache, which keeps the group's fits across
# studies under the same tokens.
# @noRd
.twasStackEntries <- function(g, pipeline, args, block) {
    tokens <- .jpConfig(pipeline)$ensembleParam$stackTokens
    uncoupled <- new(
        "TwasJointPipeline",
        config = list_assign(
            .jpConfig(pipeline),
            coupling = NULL,
            multitraitTokens = NULL,
            engines = NULL
        )
    )
    fitArgs <- .jointGroupFitArgs(g, uncoupled, args, block, tokens)
    compact(set_names(
        map(
            tokens,
            .twasStackFit,
            g = g,
            pipeline = uncoupled,
            fitArgs = fitArgs
        ),
        tokens
    ))
}

# @noRd
#' @importFrom rlang try_fetch
.twasStackFit <- function(token, g, pipeline, fitArgs) {
    entries <- try_fetch(
        fitJointGroup(g, pipeline, token, fitArgs),
        error = function(cnd) {
            warn(
                glue(
                    "twasWeightsPipeline: {token} failed on a study of ",
                    "the ensemble across studies."
                ),
                parent = cnd
            )
            NULL
        }
    )
    if (length(entries) == 0L) NULL else entries
}

# A group's provenance: the ";"-joined members of each varying axis (identical
# on every per-context row of this group), and the window this group was
# analysed over -- the caller's region when one was named, else the group's own
# cis window (the union span of its traits +/- cisWindow). The window is
# recorded because the fit only ever sees whichever variants survived QC; it is
# read back by genomicRegion().
# @noRd
.jointGroupProvenance <- function(g, data, args) {
    cond <- .jgConditions(g)
    key <- .jointKeyOfConditions(cond)
    list(
        cond = cond,
        js = key$jointStudies,
        jc = key$jointContexts,
        jt = key$jointTraits,
        region = .jointGroupWindow(data, cond, args),
        ldReference = .jgLdRefOf(g)
    )
}

# The arguments a joint group's fitters take, with what they cannot recover for
# themselves: allele frequencies live on the block, not inside fitJointGroup(),
# and the requested window is only ever known to the caller. Both are read back
# as args$af / args$region where the entries are post-processed.
# @noRd
.jointGroupFitArgs <- function(g, pipeline, args, block, tokens) {
    af <- .jointAfForGroup(g, block)
    cond <- .jgConditions(g)
    cv <- .jpConfig(pipeline)$crossValidationParam
    list_assign(
        .twasGroupArgs(g, pipeline, args, tokens),
        nestedData = .cvNestedData(
            cv, .jgX(g), cond$context, cond$trait, block$raw
        ),
        af = af,
        region = args$region,
        h2 = .jointGroupH2(g, pipeline, tokens)
    )
}

# What a TWAS run's `h2` gives an individual-level group's one trait
# (.twasRowH2()), made once, before the group's methods are fitted, on the
# genotypes and phenotype they fit.
# @noRd
.jointGroupH2 <- function(g, pipeline, tokens) {
    if (!is(pipeline, "TwasJointPipeline") || !is(g, "IndividualJointGroup")) {
        return(NULL)
    }
    cond <- .jgConditions(g)
    spec <- .jpConfig(pipeline)$h2
    if (isTRUE(.jpConfig(pipeline)$crossValidationParam$nested) &&
        !is.null(spec$param) && any(is_in(tokens, .twasH2Methods))) {
        abort("Nested CV cannot reuse heritability estimated on the full data.")
    }
    if (is.null(spec) || nrow(cond) != 1L) {
        return(NULL)
    }
    .twasRowH2(
        spec,
        .h2TupleKey(cond$study, cond$context, cond$trait),
        glue(
            "twasWeightsPipeline(QtlDataset): study='{cond$study}', ",
            "context='{cond$context}', trait='{cond$trait}'"
        ),
        .h2IndividualFitParam,
        list(X = .jgX(g), y = .jgY(g)[, 1L]),
        tokens
    )
}

# @noRd
.jointTokenRecords <- function(token, perTokenEntries, grp, data) {
    .jointEntryRecords(perTokenEntries[[token]], token, grp, data)
}

# All-or-nothing resume-cache lookup for a token across a group's conditions
# (twas uses the TwasWeights cache, FM the QtlFineMappingResult cache). NULL
# unless every condition is cached from a fit of this same group.
# @noRd
.jointTokenCacheLookup <- function(pipeline, token, cond, cache) {
    if (is.null(cache)) {
        return(NULL)
    }
    lookup <- if (is(pipeline, "TwasJointPipeline")) {
        .twasCacheLookup
    } else {
        .fmCacheLookup
    }
    cached <- map(
        seq_len(nrow(cond)),
        .jointCacheLookupAt,
        lookup = lookup,
        cache = cache,
        cond = cond,
        token = token,
        joint = .jointKeyOfConditions(cond)
    )
    if (any(map_lgl(cached, is.null))) {
        return(NULL)
    }
    if (is(pipeline, "TwasJointPipeline")) {
        cfg <- .jpConfig(pipeline)
        if (any((lengths(map(cached, weights)) > 0L) != .jointFitsFullData(cfg))) {
            return(NULL)
        }
        cv <- cfg$crossValidationParam
        if (!every(cached, function(e) {
            if (.cvEnabled(cv)) .cvMatches(cvResult(e), cv) else is.null(cvResult(e))
        })) {
            return(NULL)
        }
        scale <- cfg$standardized
        if (!is.null(scale) &&
            any(map_lgl(cached, weightStandardized) != scale)) {
            return(NULL)
        }
    }
    cached
}

# Stack each condition's out-of-fold predictions. Nested CV also scores the
# stack on outer folds that played no part in choosing methods or weights.
.twasEnsembleLayer <- function(
    group, perTokenEntries, cfg, stack = list(), nestedData = NULL
) {
    map(
        seq_len(nrow(.jgConditions(group))),
        .twasEnsembleCondition,
        perTokenEntries = perTokenEntries,
        group = group,
        cfg = cfg,
        stack = stack,
        nestedData = nestedData
    )
}

# One token's ensemble inputs for condition `r`, or NULL when it has no
# cross-validated predictions or no weights to contribute.
# @noRd
.twasEnsembleTokenPart <- function(tk, r, perTokenEntries) {
    e <- perTokenEntries[[tk]][[r]]
    if (is.null(e)) {
        return(NULL)
    }
    cv <- .rowCvResult(e)
    w <- .rowWeights(e)
    if (is.null(cv$predictions) || (is.null(w) && is.null(cv$inner))) {
        return(NULL)
    }
    pr <- cv$predictions
    list(
        token = tk,
        inner = cv$inner,
        pred = matrix(
            as.numeric(pr),
            ncol = 1L,
            dimnames = list(names(pr), NULL)
        ),
        weights = if (!is.null(w)) matrix(
            as.numeric(w),
            ncol = 1L,
            dimnames = list(.rowVariantIds(e), NULL)
        ),
        rsq = if (!is.null(cv$metrics) && is_in("rsq", names(cv$metrics))) {
            cv$metrics[["rsq"]]
        } else {
            NA_real_
        },
        partition = cv$samplePartition
    )
}

# Per-condition CV predictions + weights + R^2 across the group's methods, and
# the fold partition their predictions share. Returns list(preds, wts, rsq,
# partition), skipping methods with no CV / weights.
# @noRd
.twasEnsembleCollect <- function(r, perTokenEntries, stackParts = list()) {
    parts <- map(
        names(perTokenEntries), .twasEnsembleTokenPart,
        r = r, perTokenEntries = perTokenEntries
    )
    .twasEnsembleParts(compact(c(parts, stackParts)))
}

.twasEnsembleParts <- function(parts) {
    if (length(parts) == 0L) {
        return(list(preds = list(), wts = list(), rsq = c()))
    }
    contributing <- map_chr(parts, "token")
    partitions <- map(parts, "partition")
    if (any(lengths(map(parts, "inner")) > 0L)) .cvCheckPartitions(partitions)
    partitions <- compact(partitions)
    list(
        inner = map(parts, "inner"),
        preds = set_names(
            map(parts, "pred"),
            str_c(contributing, "_predicted")
        ),
        wts = set_names(
            map(parts, "weights"),
            str_c(contributing, "_weights")
        ),
        rsq = set_names(map_dbl(parts, "rsq"), contributing),
        partition = if (length(partitions) > 0L) partitions[[1L]]
    )
}

# Condition `r`'s predictors from each study's own fits `stack`, named
# "study/method": its own study's by their out-of-fold predictions, every
# other study's as fixed predictors on its samples
# (.twasStackExternalPart()). None without a stack.
# @noRd
.twasStackCollect <- function(r, stack, group, scale) {
    if (length(stack) == 0L) {
        return(list())
    }
    studies <- .jgConditions(group)$study
    own <- map2(
        map(
            names(stack),
            .twasEnsembleTokenPart,
            r = r,
            perTokenEntries = stack
        ),
        str_c(studies[[r]], "/", names(stack)),
        .twasRenamePart
    )
    external <- list_flatten(map(
        setdiff(seq_along(studies), r),
        .twasStackExternalParts,
        r = r,
        stack = stack,
        group = group,
        scale = scale
    ))
    c(own, external)
}

# @noRd
.twasRenamePart <- function(part, name) {
    if (is.null(part)) NULL else list_assign(part, token = name)
}

# Study `k`'s own fits as fixed predictors of condition `r`.
# @noRd
.twasStackExternalParts <- function(k, r, stack, group, scale) {
    map(
        names(stack),
        .twasStackExternalPart,
        k = k,
        r = r,
        stack = stack,
        group = group,
        scale = scale
    )
}

# Study k's fit of `tk`, carried to study r's genotypes
# (.twasTransferWeights()) over the variants that vary among r's samples,
# and applied to the group's samples, as its own methods' out-of-fold
# predictions cover them all (the other studies' outcomes are missing from
# r's condition). Its R^2 on r's samples is honest, as none of them fitted
# it. NULL when k has no weights for `tk`.
# @noRd
.twasStackExternalPart <- function(tk, k, r, stack, group, scale) {
    e <- stack[[tk]][[k]]
    w <- if (!is.null(e)) .rowWeights(e)
    if (is.null(w)) {
        return(NULL)
    }
    X <- .jgX(group)
    observed <- !is.na(.jgY(group)[, r])
    carried <- .twasTransferWeights(
        set_names(as.numeric(w), .rowVariantIds(e))[colnames(X)],
        .jgAf(group),
        c(k, r),
        scale,
        standardized = .rowStandardized(e)
    )
    varying <- .nonzeroVarColumns(X[observed, , drop = FALSE])
    used <- replace(carried, !varying | is.na(carried), 0)
    pred <- drop(X %*% used)
    list(
        token = str_c(.jgConditions(group)$study[[k]], "/", tk),
        pred = matrix(pred, ncol = 1L, dimnames = list(rownames(X), NULL)),
        weights = matrix(used, ncol = 1L, dimnames = list(colnames(X), NULL)),
        rsq = .cvMetricRow(pred[observed], .jgY(group)[observed, r])[["rsq"]],
        partition = NULL
    )
}

# Carry study pair[1]'s weights to pair[2], keeping the effect per SD or per
# allele. The two studies use the same genotype units. Preserving a per-allele
# effect on standardized X multiplies by target SD / source SD, preserving a
# per-SD effect on unscaled X by the inverse. Skip an unavailable conversion.
# @noRd
.twasTransferWeights <- function(w, af, pair, scale, standardized) {
    if (standardized == identical(scale, "perSd")) {
        return(w)
    }
    if (!standardized) {
        pair <- rev(pair)
    }
    sdFrom <- sqrt(
        2 * af[names(w), pair[[1L]]] * (1 - af[names(w), pair[[1L]]])
    )
    sdTo <- sqrt(2 * af[names(w), pair[[2L]]] * (1 - af[names(w), pair[[2L]]]))
    valid <- is.finite(sdFrom) & sdFrom > 0 & is.finite(sdTo)
    w * if_else(valid, sdTo / sdFrom, 0)
}

# Fit the final ensemble on qualifying methods. Nested predictions remain
# available even when too few methods pass the final screen.
# @noRd
.twasEnsembleCondition <- function(
    r, perTokenEntries, group, cfg, stack, nestedData
) {
    ep <- .ensembleResolve(cfg$ensembleParam)
    stdz <- cfg$standardized %||% FALSE
    coll <- .twasEnsembleCollect(
        r, perTokenEntries, .twasStackCollect(r, stack, group, ep$transferScale)
    )
    if (length(coll$preds) < 2L) return(NULL)
    evaluation <- list()
    if (is.null(nestedData)) {
        y <- .jgY(group)[, r]
    } else {
        nestedData$Y <- nestedData$Y[, r, drop = FALSE]
        nestedData$pheno <- nestedData$pheno[r]
        y <- .cvTargets(nestedData, coll$partition)[, 1L]
        score <- .ensembleNestedCv(coll, nestedData, ep, cfg$seed)
        evaluation <- list(
            predictions = score,
            metrics = if (all(is.finite(score))) .cvMetricRow(score, y)
        )
    }
    # A full-data screen cannot invalidate independently held-out predictions.
    cvOnly <- function() {
        if (is.null(nestedData) || !any(is.finite(score))) return(NULL)
        TwasWeightsRow(
            variantIds = character(), weights = NULL,
            cvResult = c(list(samplePartition = coll$partition), evaluation),
            weightStandardized = stdz
        )
    }
    passing <- names(coll$rsq)[.ensemblePassing(coll$rsq, ep$r2Threshold)]
    if (length(passing) < 2L || !.jointFitsFullData(cfg)) return(cvOnly())
    if (ep$solver == "glmnet") .applySeed(cfg$seed)
    ens <- try_fetch(
        ensembleWeights(
            cvResults = list(
                prediction = coll$preds[str_c(passing, "_predicted")],
                samplePartition = coll$partition
            ),
            Y = y,
            twasWeightList = coll$wts[str_c(passing, "_weights")],
            contextIndex = 1,
            solver = ep$solver,
            alpha = ep$alpha
        ),
        error = function(cnd) NULL
    )
    if (is.null(ens$ensembleTwasWeights)) return(cvOnly())
    .twasEnsembleRow(
        c(ens, evaluation),
        coll$partition,
        rownames(coll$wts[[str_c(passing[1L], "_weights")]]),
        stdz,
        if (length(stack) > 0L) .twasConditionVarying(group, r)
    )
}

# Which of a group's variants vary among condition `r`'s samples, by name: in
# a group across studies, a variant r's study lacks is zero there, and the
# ensemble gives it no weight.
# @noRd
.twasConditionVarying <- function(group, r) {
    X <- .jgX(group)[!is.na(.jgY(group)[, r]), , drop = FALSE]
    set_names(.nonzeroVarColumns(X), colnames(X))
}

# The final weights and coefficients are separate from any nested CV scores.
# `fallbackIds` names the weights when the ensemble's do not.
# @noRd
.twasEnsembleRow <- function(
    ens,
    partition,
    fallbackIds,
    stdz,
    varying = NULL
) {
    ew <- ens$ensembleTwasWeights
    vids <- (if (!is.null(names(ew))) names(ew) else rownames(ew)) %||%
        fallbackIds
    kept <- if (is.null(varying)) 1 else as.numeric(varying[vids])
    TwasWeightsRow(
        variantIds = vids,
        weights = as.numeric(ew) * kept,
        cvResult = compact(list(
            samplePartition = partition,
            predictions = ens$predictions,
            metrics = ens$metrics,
            methodCoef = ens$methodCoef,
            methodPerformance = ens$methodPerformance
        )),
        weightStandardized = stdz
    )
}

# ---- The ensemble across summary-statistics studies -------------------------
#
# A summary-statistics group across studies stacked as LEOPARD combines
# ancestries (EnsembleParam(acrossStudies = TRUE)): per condition, the
# study's own predictors -- the group's fits across studies and each
# method's own fit of the study -- refit on held-out splits of its
# statistics, beside every other study's own fits as fixed predictors
# carried to the study, all through .sumstatEnsemble().

# Each condition's ensemble entry, NULL where fewer than two predictors clear
# the threshold.
# @noRd
.twasSumstatEnsembleLayer <- function(g, perTokenEntries, cfg, args) {
    studyFits <- map(
        seq_len(ncol(.jgZ(g))),
        .twasSumstatStudyFits,
        g = g,
        cfg = cfg,
        args = args
    )
    map(
        seq_along(studyFits),
        .twasSumstatStackCondition,
        g = g,
        perTokenEntries = perTokenEntries,
        studyFits = studyFits,
        cfg = cfg,
        args = args
    )
}

# Condition `k`'s own fits of every method the run stacks, made as the
# per-tuple path makes them (.twasQssUnivariateFitOne()) on the study's
# statistics and LD reference, with the fit context their refits read.
# @noRd
.twasSumstatStudyFits <- function(k, g, cfg, args) {
    cond <- .jgConditions(g)
    key <- c(cond$study[[k]], cond$context[[k]], cond$trait[[k]])
    held <- .jointCoupledStat(k, .jgZ(g), .jgN(g))
    rowCtx <- list(
        variantIds = held$variantNames,
        stat = list(
            z = held$z,
            n = .jgN(g)[[k]],
            variantNames = held$variantNames
        ),
        ldReference = .ldRefInMemory(
            .jgLdRefAt(g, k),
            held$variantNames,
            label = "twasWeightsPipeline"
        )
    )
    tokens <- cfg$ensembleParam$stackTokens
    fitCtx <- c(
        rowCtx,
        list(
            h2 = .twasQssRowH2(
                cfg$h2,
                key[[1L]],
                key[[2L]],
                key[[3L]],
                rowCtx,
                tokens
            )
        )
    )
    list(
        fitCtx = fitCtx,
        rows = compact(map(
            tokens,
            .twasQssUnivariateFitOne,
            st = key[[1L]],
            ctx = key[[2L]],
            tr = key[[3L]],
            fitCtx = fitCtx,
            methodArgs = args$methodArgs,
            fitRetention = "none",
            fineMappingResult = NULL
        ))
    )
}

# Condition `r`'s ensemble entry (.sumstatEnsemble()), or NULL.
# @noRd
.twasSumstatStackCondition <- function(
    r,
    g,
    perTokenEntries,
    studyFits,
    cfg,
    args
) {
    fitCtx <- studyFits[[r]]$fitCtx
    own <- .twasSumstatOwnMethods(r, g, perTokenEntries, studyFits, cfg, args)
    external <- .twasSumstatExternal(
        r,
        g,
        studyFits,
        cfg$ensembleParam$transferScale
    )
    if (length(own) + ncol(external) < 2L) {
        return(NULL)
    }
    stat <- fitCtx$stat
    ld <- .rssLdSource(stat, fitCtx$ldReference, "twasWeightsPipeline")
    ens <- .sumstatEnsemble(
        own,
        external,
        .lassosumClampCor(
            .rssMarginalCor(stat, n = stat$n, p = .ldSourceSize(ld))
        ),
        stat$n,
        ld,
        cfg$ensembleParam$r2Threshold
    )
    if (is.null(ens)) {
        return(NULL)
    }
    .twasSumstatEnsembleRow(ens, fitCtx$variantIds)
}

# Condition `r`'s own predictors: the group's fits across studies, by token,
# and each method's own fit of its study, as "study/method".
# @noRd
.twasSumstatOwnMethods <- function(
    r,
    g,
    perTokenEntries,
    studyFits,
    cfg,
    args
) {
    fits <- studyFits[[r]]
    c(
        compact(map(
            set_names(names(perTokenEntries)),
            .twasCoupledStackMethod,
            r = r,
            g = g,
            perTokenEntries = perTokenEntries,
            cfg = cfg,
            args = args
        )),
        compact(set_names(
            map(
                fits$rows,
                .twasQssStackMethod,
                fitCtx = fits$fitCtx,
                methodArgs = args$methodArgs
            ),
            str_c(
                .jgConditions(g)$study[[r]],
                "/",
                map_chr(fits$rows, "method")
            )
        ))
    )
}

# The group's fit across studies of `token` as condition `r`'s predictor:
# its weights over r's variants, and the refit that replaces r's statistics
# by a held-out split's training part and fits across the studies again
# (.twasCoupledRefit()). NULL when the fit has no weights for r.
# @noRd
.twasCoupledStackMethod <- function(token, r, g, perTokenEntries, cfg, args) {
    e <- perTokenEntries[[token]][[r]]
    w <- if (!is.null(e)) .rowWeights(e)
    if (is.null(w)) {
        return(NULL)
    }
    Z <- .jgZ(g)
    stats <- map(seq_len(ncol(Z)), .jointCoupledStat, Z = Z, N = .jgN(g))
    ids <- stats[[r]]$variantNames
    list(
        weights = replace_na(
            unname(set_names(as.numeric(w), .rowVariantIds(e))[ids]),
            0
        ),
        refit = list(
            fn = ".twasCoupledRefit",
            args = list(
                token = token,
                stats = stats,
                r = r,
                g = g,
                cfg = cfg,
                args = args
            )
        )
    )
}

# The fit across studies of `token` on a group whose condition `r` is
# replaced by a held-out split's training part (`trainCor` on `share` of its
# samples): r's weights over its own variants.
# @noRd
.twasCoupledRefit <- function(trainCor, share, token, stats, r, g, cfg, args) {
    n <- share * stats[[r]]$n
    trained <- list_assign(
        stats[[r]],
        z = trainCor * sqrt((n - 2) / (1 - trainCor^2)),
        n = n
    )
    W <- .jointCoupledFit(
        replace(stats, r, list(trained)),
        g,
        cfg,
        args,
        token,
        "none"
    )
    unname(W[stats[[r]]$variantNames, r])
}

# The other studies' own fits as fixed predictors of condition `r`, over its
# variants (variants x predictors, named "study/method"): each carried to r
# (.twasSumstatTransfer()), 0 where its study lacks a variant.
# @noRd
.twasSumstatExternal <- function(r, g, studyFits, scale) {
    ids <- studyFits[[r]]$fitCtx$variantIds
    columns <- list_flatten(map(
        setdiff(seq_along(studyFits), r),
        .twasSumstatExternalStudy,
        r = r,
        g = g,
        studyFits = studyFits,
        ids = ids,
        scale = scale
    ))
    if (length(columns) == 0L) {
        return(matrix(0, length(ids), 0L))
    }
    exec(cbind, !!!columns)
}

# Study `k`'s own fits over condition r's variants `ids`, one named column
# each.
# @noRd
.twasSumstatExternalStudy <- function(k, r, g, studyFits, ids, scale) {
    rows <- studyFits[[k]]$rows
    set_names(
        map(
            rows,
            .twasSumstatExternalColumn,
            ids = ids,
            refs = list(.jgLdRefAt(g, k), .jgLdRefAt(g, r)),
            scale = scale
        ),
        str_c(.jgConditions(g)$study[[k]], "/", map_chr(rows, "method"))
    )
}

# @noRd
.twasSumstatExternalColumn <- function(row, ids, refs, scale) {
    w <- replace_na(
        unname(set_names(weights(row$entry), variantIds(row$entry))[ids]),
        0
    )
    .twasSumstatTransfer(w, ids, refs, scale)
}

# Weights `w` over variants `ids` of the study on LD reference `refs[[1]]`
# carried to the study on `refs[[2]]`: as they are per SD ("perSd"), or per
# allele ("perAllele"), each scaled by the ratio of the target's genotype SD
# to the source's, from each reference's genotype variances
# (.ldRefVariance()), which needs every source variant's allele frequency.
# @noRd
.twasSumstatTransfer <- function(w, ids, refs, scale) {
    if (!identical(scale, "perAllele") || !any(w != 0)) {
        return(w)
    }
    used <- w != 0
    variances <- map(refs, .twasRefVariance, ids = ids[used])
    if (anyNA(variances[[1L]]) || anyNA(variances[[2L]])) {
        abort(c(
            str_c(
                "twasWeightsPipeline: EnsembleParam(transferScale = ",
                "\"perAllele\") needs each study's allele frequencies, and ",
                "an LD reference records none."
            ),
            i = "Give the LdMatrix's variants an `AF` column, or use \"perSd\"."
        ))
    }
    replace(
        w,
        used,
        w[used] *
            if_else(
                variances[[1L]] > 0,
                sqrt(variances[[2L]] / variances[[1L]]),
                0
            )
    )
}

# Each variant's genotype variance on an LD reference (.ldRefVariance()), in
# the order of `ids`.
# @noRd
.twasRefVariance <- function(ref, ids) {
    .ldRefVariance(
        ref,
        .ldFromRefMatch(ref, ids, "twasWeightsPipeline", "error")$idx
    )
}

# Top-PC enumeration: PCA-reduce each context's multi-trait phenotype and make
# ONE group per top principal component, each a single-column Y named topPCk.
# Structurally identical to .enumUnivariateIndividual -- same residualization
# helpers, same IndividualJointGroup -- so everything downstream (CV,
# ensemble, retention) applies unchanged. It is the TWAS peer of
# fineMappingPipeline's .fmPcaContextPlan, sharing .fmTopPcScores().
# @noRd
.enumTopPcIndividual <- function(data, scope, args = list()) {
    studyName <- studyName(data)
    if (!is_in(studyName, scope$studies)) {
        return(list())
    }
    phenotypeFilter <- .jointPhenotypeFilter(args)
    # One unit per context: its components share the context's one X.
    compact(map(
        scope$contexts[[studyName]],
        .deferTopPc,
        data = data,
        scope = scope,
        args = args,
        studyName = studyName,
        phenotypeFilter = phenotypeFilter
    ))
}

# One context's deferred top-PC unit: its window spans the traits it selects.
# NULL when PCA has nothing to work on: it is undefined for a single trait,
# matching the fine-mapping rule.
# @noRd
.deferTopPc <- function(cx, data, scope, args, studyName, phenotypeFilter) {
    traits <- .enumContextTraits(cx, data, scope, studyName)
    if (length(traits) < 2L) {
        return(NULL)
    }
    Y <- .fmResidPheno(
        data,
        contexts = cx,
        traitId = traits,
        phenotypeFilter = phenotypeFilter,
        residualizationParam = args$residualizationParam
    )
    scores <- .fmTopPcScores(Y, args$nPCs %||% 10L)
    if (is.null(scores)) {
        return(NULL)
    }
    .deferGroups(
        cx,
        .enumTopPcForContext,
        xTraits = traits,
        xContexts = cx,
        samples = rownames(scores),
        studyName = studyName,
        scores = scores
    )
}

# One context's top-PC groups on `X`.
# @noRd
.enumTopPcForContext <- function(cx, studyName, scores, X) {
    common <- intersect(rownames(X), rownames(scores))
    if (length(common) < 2L) {
        return(list())
    }
    compact(map(
        colnames(scores),
        .enumTopPcGroup,
        X = X[common, , drop = FALSE],
        scores = scores[common, , drop = FALSE],
        studyName = studyName,
        cx = cx
    ))
}

# @noRd
.enumTopPcGroup <- function(pcName, X, scores, studyName, cx) {
    new(
        "IndividualJointGroup",
        conditions = tibble(study = studyName, context = cx, trait = pcName),
        X = X,
        Y = scores[, pcName, drop = FALSE]
    )
}

# ---- wiring table -----------------------------------------------------------
# Valid cells are rows; invalid cells are absences (a lookup miss is the error).
.jointDispatchTable <- list(
    new(
        "JointDispatchCell",
        pattern = "context",
        dataForm = "individual",
        enumerate = .enumCrossContextIndividual,
        minGroup = 2L
    ),
    new(
        "JointDispatchCell",
        pattern = "context",
        dataForm = "sumstats",
        enumerate = .enumCrossContextSumstats,
        minGroup = 2L
    ),
    new(
        "JointDispatchCell",
        pattern = "trait",
        dataForm = "individual",
        enumerate = .enumCrossTraitIndividual,
        minGroup = 2L
    ),
    new(
        "JointDispatchCell",
        pattern = "trait",
        dataForm = "sumstats",
        enumerate = .enumCrossTraitSumstats,
        minGroup = 2L
    ),
    new(
        "JointDispatchCell",
        pattern = "study",
        dataForm = "sumstats",
        enumerate = .enumCrossStudySumstats,
        minGroup = 2L
    ),
    # A MultiStudyQtlDataset's individual-level studies, block-missing Y.
    new(
        "JointDispatchCell",
        pattern = "study",
        dataForm = "individual",
        enumerate = .enumCrossStudyIndividual,
        minGroup = 2L
    ),
    new(
        "JointDispatchCell",
        pattern = "composed",
        dataForm = "individual",
        enumerate = .enumComposedIndividual,
        minGroup = 2L
    ),
    new(
        "JointDispatchCell",
        pattern = "composed",
        dataForm = "sumstats",
        enumerate = .enumComposedSumstats,
        minGroup = 2L
    ),
    # Composed axes including the study: a MultiStudyQtlDataset's
    # individual-level studies stacked, block-missing Y.
    new(
        "JointDispatchCell",
        pattern = "composedStudy",
        dataForm = "individual",
        enumerate = .enumComposedCrossStudyIndividual,
        minGroup = 2L
    ),
    new(
        "JointDispatchCell",
        pattern = "composedStudy",
        dataForm = "sumstats",
        enumerate = .enumComposedSumstats,
        minGroup = 2L
    ),
    # Univariate: per-(context, trait) 1-condition groups (twas individual
    # only),
    # so univariate methods route through the same engine fitter + ensemble
    # layer.
    new(
        "JointDispatchCell",
        pattern = "univariate",
        dataForm = "individual",
        enumerate = .enumUnivariateIndividual,
        minGroup = 1L
    ),
    new(
        "JointDispatchCell",
        pattern = "topPc",
        dataForm = "individual",
        enumerate = .enumTopPcIndividual,
        minGroup = 1L
    )
)

.lookupJointCell <- function(pattern, dataForm) {
    for (cell in .jointDispatchTable) {
        if (.jcPattern(cell) == pattern && .jcDataForm(cell) == dataForm) {
            return(cell)
        }
    }
    msg <- glue(
        "No joint dispatch cell for pattern='{pattern}', dataForm='{dataForm}'."
    )
    abort(msg)
}

# Run a parsed jointSpecification through the engine: for each spec resolve its
# scope, map its axes to a (pattern, dataForm) cell, and run every requested
# joint method (token) through `.runJointCell`, rbinding the per-spec results.
# Shared by the fm + twas QtlDataset / QtlSumStats / MultiStudy dispatchers --
# the marker (pipeline) selects the result type and the rbind. `args` is the
# per-run engine payload (mrmashPrior, methodArgs, cisWindow, region, ...).
.runJointSpecs <- function(
    parsedJointSpec,
    data,
    dataForm,
    pipeline,
    jointMethods,
    contexts,
    traitIds,
    args = list()
) {
    .qtlRunWork(
        .jointSpecsWork(
            parsedJointSpec,
            data,
            dataForm,
            pipeline,
            jointMethods,
            contexts,
            traitIds,
            args
        ),
        data,
        args$genotypeFilter,
        args$residualizationParam,
        is(pipeline, "FmJointPipeline")
    )
}

# .runJointSpecs()' fits, planned, for a caller with others to run alongside.
# @noRd
.jointSpecsWork <- function(
    parsedJointSpec,
    data,
    dataForm,
    pipeline,
    jointMethods,
    contexts,
    traitIds,
    args = list()
) {
    if (length(jointMethods) == 0L || length(parsedJointSpec) == 0L) {
        return(.qtlWorkValue(NULL))
    }
    .qtlWorkOf(
        map(
            parsedJointSpec,
            .jointSpecWork,
            data = data,
            dataForm = dataForm,
            pipeline = pipeline,
            jointMethods = jointMethods,
            contexts = contexts,
            traitIds = traitIds,
            args = args
        ),
        .jointSpecsResult,
        list(pipeline = pipeline)
    )
}

# The specs' results rbound. Every row keeps the LD reference its group was
# fitted against.
# @noRd
.jointSpecsResult <- function(perSpec, pipeline) {
    results <- compact(perSpec)
    if (length(results) == 0L) {
        return(NULL)
    }
    isFm <- is(pipeline, "FmJointPipeline")
    reduce(results, if (isFm) .rbindFineMappingResult else .rbindTwasWeights)
}

# Plan all joint methods for ONE spec: those its layout admits
# (.jointSpecTokens()), none planned when there are none. Resolve its scope
# (optionally region-restricting the traits), pick the joint cell, and plan
# it (.jointCellWork(), with ALL of them so the twas ensemble layer can
# combine a group's per-method fits).
# @noRd
.jointSpecWork <- function(
    spec,
    data,
    dataForm,
    pipeline,
    jointMethods,
    contexts,
    traitIds,
    args
) {
    tokens <- .jointSpecTokens(jointMethods, spec$axes, pipeline, dataForm)
    if (length(tokens) == 0L) {
        return(.qtlWorkValue(NULL))
    }
    scope <- .jointSpecScope(
        spec,
        data,
        dataForm,
        contexts,
        traitIds,
        args$region
    )
    cell <- .lookupJointCell(.jointSpecPattern(spec$axes), dataForm)
    spArgs <- c(args, list(axes = spec$axes))
    .jointCellWork(cell, pipeline, data, scope, tokens, spArgs)
}

# The dispatch pattern of a spec's axes: its one axis, or "composed" for
# several -- "composedStudy" when they include the study, whose groups on
# individual-level data stack the studies
# (.enumComposedCrossStudyIndividual()).
# @noRd
.jointSpecPattern <- function(axes) {
    if (length(axes) == 1L) {
        return(axes[[1L]])
    }
    if (is_in("study", axes)) "composedStudy" else "composed"
}

# One spec's scope: its own, narrowed to the run's selection and, on
# individual-level data with no trait named, to the traits inside `region`.
# @noRd
.jointSpecScope <- function(spec, data, dataForm, contexts, traitIds, region) {
    resolved <- .fmResolveSpecScope(
        spec,
        data,
        contexts = contexts,
        traitIds = traitIds
    )
    restrictToRegion <- dataForm == "individual" &&
        is.null(traitIds) &&
        !is.null(region)
    if (restrictToRegion) {
        .jointRestrictRegionTraits(resolved, data, region)
    } else {
        resolved
    }
}

# One study's traits narrowed to those inside `region`; left alone when the
# study has no context to read a phenotype from. A MultiStudyQtlDataset's
# individual-level study reads its own.
# @noRd
.jointStudyTraitsInRegion <- function(st, scope, data, region) {
    ctxs <- scope$contexts[[st]]
    if (length(ctxs) == 0L) {
        return(scope$traits[[st]])
    }
    study <- if (.isMultiStudyComponent(data, st)) data[[st]] else data
    se <- .qtlContextSe(study, context = ctxs[[1L]])
    .fmTraitsInRegion(
        se,
        intersect(scope$traits[[st]], rownames(se)),
        region
    )
}

# Region mode without an explicit traitId: restrict each study's scoped traits
# to the genes overlapping the locus (matches fineMappingPipeline). Gene coords
# are context-independent, so the first scoped context's SE supplies them.
# @noRd
.jointRestrictRegionTraits <- function(scope, data, region) {
    studies <- names(scope$traits)
    list_assign(
        scope,
        traits = set_names(
            map(
                studies,
                .jointStudyTraitsInRegion,
                scope = scope,
                data = data,
                region = region
            ),
            studies
        )
    )
}

# A QtlDataset is one study, so a study axis has nothing to join on it, alone
# or composed with others. Studies join on summary statistics and on a
# MultiStudyQtlDataset's individual-level studies
# (.enumCrossStudyIndividual(), .enumComposedCrossStudyIndividual()).
.jointRejectStudyOnIndividual <- function(parsedJointSpec) {
    for (spec in parsedJointSpec) {
        if (is_in("study", spec$axes)) {
            msg <- glue(
                "jointSpecification with axis 'study' needs more than one ",
                "study (QtlDataset is a single individual-level study)."
            )
            abort(msg)
        }
    }
}

# ---- map/apply helpers (lambda-free callbacks) ---------------------------

# Condition `r`'s column of a per-method CV prediction matrix (kept 2-D).
# @noRd
.fmCvSliceCol <- function(m, r) {
    m[, r, drop = FALSE]
}

# Condition `r`'s row of a per-method CV performance matrix (kept 2-D).
# @noRd
.fmCvSliceRow <- function(m, r) {
    m[r, , drop = FALSE]
}

# Condition `r`'s TwasWeightsRow from column `column` of a joint weight
# matrix; NULL for a condition the fit has no column of.
# @noRd
.jointColEntry <- function(r, column, vids, weights, fitParts, cfg) {
    if (is.na(column)) {
        return(NULL)
    }
    TwasWeightsRow(
        variantIds = vids,
        weights = weights[, column],
        methodFits = fitParts,
        weightStandardized = TRUE
    )
}

# A joint-axis column holding a lone NA means "not a joint axis", so it is
# dropped rather than carried as a column of NA.
# @noRd
.jointAxisIsAbsent <- function(value) {
    !is.null(value) && length(value) == 1L && is.na(value)
}

# Build one record into a 1-row collection: wrap `entry` in a list and drop any
# NA joint* axis (so the union re-adds it, padded, only when some row is joint).
# @noRd
.jointBuildRecordPart <- function(rec, constructor) {
    jointCols <- c("jointStudies", "jointContexts", "jointTraits")
    absent <- jointCols[map_lgl(rec[jointCols], .jointAxisIsAbsent)]
    kept <- rec[setdiff(names(rec), c(absent, "study", "jointIndex"))]
    # `list_assign()`, not `list_modify()`: the entry payload is itself a
    # list, and list_modify would merge into it rather than wrap it. The
    # study goes in under the constructor's own name, not by partial
    # matching.
    constructorArgs <- list_assign(
        kept,
        studyName = rec$study,
        entry = list(rec$entry)
    )
    part <- exec(constructor, !!!constructorArgs)
    .withJointIndex(part, rec$jointIndex)
}

# `x`, one row of one method, recording its position in its joint fit's
# condition axis (`jointIndex`, internal). A row from no joint fit records
# none, so a collection holding no joint rows has no such column.
# @noRd
.withJointIndex <- function(x, jointIndex) {
    if (is.null(jointIndex) || is.na(jointIndex)) {
        return(x)
    }
    value <- if (methods::is(x, "TwasWeights")) {
        IRanges::IntegerList(jointIndex)
    } else {
        jointIndex
    }
    `$<-`(x, "jointIndex", value)
}

# TRUE when tuple row `r`'s study keeps context `cx` and trait `tid` in scope.
# @noRd
.jointTupleRowInScope <- function(r, studyCol, cx, tid, scope) {
    s <- studyCol[r]
    is_in(cx, scope$contexts[[s]]) && is_in(tid, scope$traits[[s]])
}

# The "study:context:trait" column label for group member index `i`.
# @noRd
.jointGroupColLabel <- function(i, gi) {
    str_c(gi$studyCol[i], gi$contextCol[i], gi$traitCol[i], sep = ":")
}

# One joint output record for condition `i`, or NULL when that entry is absent.
# traitPos = the bare trait position (NULL when a QtlSumStats caller supplied
# none -> the column is omitted and traitPosition() reports an empty
# GRanges). region = the window the joint group was analysed over
# (.jointGroupWindow(): an explicit region, else the union of its traits' cis
# windows).
# @noRd
.jointEntryRecordAt <- function(
    i,
    entries,
    cond,
    method,
    grp,
    data,
    jointIndex
) {
    e <- entries[[i]]
    if (is.null(e)) {
        return(NULL)
    }
    st <- as.character(cond$study[[i]])
    ctx <- as.character(cond$context[[i]])
    tid <- as.character(cond$trait[[i]])
    tpos <- .traitPosFor(data, st, ctx, tid)
    list(
        study = st,
        context = ctx,
        trait = tid,
        method = method,
        entry = e,
        jointStudies = grp$js,
        jointContexts = grp$jc,
        jointTraits = grp$jt,
        traitPos = tpos,
        region = grp$region,
        # The reference the group was fitted against, so each result row
        # keeps it -- its own, when each study is on its own -- and NULL for
        # an individual-level group.
        ldReference = if (.jgIsPerConditionLd(grp$ldReference)) {
            grp$ldReference[[i]]
        } else {
            grp$ldReference
        },
        jointIndex = jointIndex[[i]]
    )
}

# Resume-cache lookup for condition `i` of joint group `joint` via the
# pipeline-specific `lookup` fn.
# @noRd
.jointCacheLookupAt <- function(i, lookup, cache, cond, token, joint) {
    lookup(
        cache,
        as.character(cond$study[[i]]),
        as.character(cond$context[[i]]),
        as.character(cond$trait[[i]]),
        token,
        joint
    )
}

# TRUE when a joint group has at least `minGroup` conditions.
# @noRd
.jointGroupMeetsMin <- function(g, minGroup) {
    nrow(.jgConditions(g)) >= minGroup
}
