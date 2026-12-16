# The genotype panel a GenotypeFile opens, as pecotmr builds it: no
# covariates, and the records of its source (and a sketch's projection) in
# its metadata -- the panel an LD reference becomes (.asLdRef()). A test
# that builds the panel itself, as a user does, calls SummarizedExperiment()
# on the GenotypeFile's parts instead.
.openPanel <- function(...) {
    pecotmr:::.genotypeFilePanel(GenotypeFile(...))
}

# A genotype panel over `genotypes` -- a handle, a GenotypeFile or a panel --
# whose colData carries `covariates`, a samples x covariates matrix matched
# to the samples by row name (or one row per sample, in order), as
# QtlDataset() takes genotype covariates.
.withGenotypeCovariates <- function(genotypes, covariates) {
    pecotmr:::.panelWithCovariates(
        pecotmr:::.genotypeExperiment(genotypes),
        covariates
    )
}
