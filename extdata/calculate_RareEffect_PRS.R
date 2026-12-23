#!/usr/bin/env -S pixi run --manifest-path /app/pixi.toml Rscript

# Calculate RareEffect PRS for each individual

## Load packages and sources

library(SAIGE)
library(data.table)
library(Matrix)
library(optparse)

option_list <- list(
    make_option(c("--effectFile"), type="character", default="",
        help="Path to effect file from RareEffect main function"),
    make_option(c("--bedFile"), type="character", default="",
        help="Path to bed file containing rare variants"),
    make_option(c("--bimFile"), type="character", default="",
        help="Path to bim file containing rare variants"),
    make_option(c("--famFile"), type="character", default="",
        help="Path to fam file containing rare variants"),
    make_option(c("--pgenPrefix"), type="character", default="",
        help="Path to PLINK2 pgen/pvar/psam files containing rare variants, without extension. Use instead of --bedFile, --bimFile and --famFile"),
    make_option(c("--groupFile"), type="character", default="",
        help="Path to group file (containing functional annotation of variants)"),
    make_option(c("--geneName"), type="character", default="",
        help="Gene name to analyze"),
    make_option(c("--groups"), type="character", default="lof,missense,synonymous",
        help="Comma-separated annotation labels of the group file to analyze (default: lof,missense,synonymous). Use the same groups as in run_RareEffect.R"),
    make_option(c("--commonVariantsToExclude"), type="character", default="",
        help="Path to file containing list of common variant IDs to exclude from PRS calculation (one variant ID per line)"),
    make_option(c("--outputPrefix"), type="character", default="",
        help="Path to save output (without extension and gene name)")
)

## list of options
parser <- OptionParser(usage="%prog [options]", option_list=option_list)
args <- parse_args(parser, positional_arguments = FALSE)
print(args)

## Validate required inputs
required_args <- c("effectFile", "groupFile", "geneName", "outputPrefix")
for (arg_name in required_args) {
    if (args[[arg_name]] == "") {
        stop(paste0("--", arg_name, " is required but not provided."))
    }
}
check_RareEffect_geno_args(args$bedFile, args$bimFile, args$famFile, args$pgenPrefix)
if (!file.exists(args$effectFile)) stop(paste0("Effect file not found: ", args$effectFile))
if (args$pgenPrefix == "") {
    if (!file.exists(args$bedFile)) stop(paste0("Bed file not found: ", args$bedFile))
    if (!file.exists(args$bimFile)) stop(paste0("Bim file not found: ", args$bimFile))
    if (!file.exists(args$famFile)) stop(paste0("Fam file not found: ", args$famFile))
}
if (!file.exists(args$groupFile)) stop(paste0("Group file not found: ", args$groupFile))
if (args$commonVariantsToExclude != "" && !file.exists(args$commonVariantsToExclude)) {
    stop(paste0("Common-variant exclusion file not found: ", args$commonVariantsToExclude))
}

## Assign variables
bedFile <- args$bedFile
bimFile <- args$bimFile
famFile <- args$famFile
pgenPrefix <- args$pgenPrefix
effectFile <- args$effectFile
groupFile <- args$groupFile
geneName <- args$geneName
groups <- parse_groups(args$groups)

## Set genotype object
var_by_func_anno <- read_groupfile(groupFile, geneName, groups)
if (pgenPrefix != "") {
    sampleID <- read_psam_ids(paste0(pgenPrefix, ".psam"))
    objGeno <- set_pgen_input(pgenPrefix, unlist(var_by_func_anno), sampleID)
} else {
    fam <- fread(famFile)
    sampleID <- as.character(fam$V2)
    objGeno <- SAIGE::setGenoInput(bgenFile = "",
            bgenFileIndex = "",
            vcfFile = "",
            vcfFileIndex = "",
            vcfField = "",
            savFile = "",
            savFileIndex = "",
            sampleFile = "",
            bedFile=bedFile,
            bimFile=bimFile,
            famFile=famFile,
            idstoIncludeFile = "",
            rangestoIncludeFile = "",
            chrom = "",
            AlleleOrder = "alt-first",
            sampleInModel = sampleID
        )
}
modglmm <- list()
modglmm$sampleID <- sampleID
n_samples <- length(sampleID)

## Read effect file
effect <- fread(effectFile)
if (!all(c("MarkerID", "BETA") %in% colnames(effect))) {
    stop("Effect file must contain 'MarkerID' and 'BETA' columns (SAIGE-style RareEffect output).")
}
# Allele convention: BETA is the effect of the ALT (Allele2) allele. Below, collapse_matrix
# recodes each test variant to the TEST-set minor allele and returns the per-variant test flip
# status. We align BETA to the allele the test genotype actually counts using that TEST-set flip
# (see map_effects), so allele matching is correct even when a variant's minor allele differs
# between the training and test cohorts. (Hence we do NOT pre-flip by any training flip here.)

for (g in groups) {
    if (length(var_by_func_anno[[g]]) == 0) print(paste0(g, " variant does not exist."))
}

# Remove variants not in the genotype file
var_by_func_anno <- lapply(var_by_func_anno, function(x) x[x %in% objGeno$markerInfo$ID])
str(var_by_func_anno)

# Read genotype matrix of each group
collapsed <- lapply(var_by_func_anno, function(x) collapse_matrix(objGeno, x, sampleID, modglmm, macThreshold = 0))
mat_list <- lapply(collapsed, function(x) x[[1]])
flipped_list <- lapply(collapsed, function(x) x[[2]])
print("Genotype matrix is loaded.")

# Remove common variants
if (args$commonVariantsToExclude == "") {
    print("No common variant exclusion file is provided.")
} else {
    var_list <- fread(args$commonVariantsToExclude, header = FALSE)
    common_var <- var_list$V1
    mat_list <- lapply(mat_list, function(m) m[, !colnames(m) %in% common_var, drop = FALSE])
    print(paste0("Common variants removed. Remaining columns - ",
                 paste0(group_short(groups), ": ", vapply(mat_list, ncol, numeric(1)), collapse = ", ")))
}

## Helper: map effect sizes from the effect file to genotype matrix columns.
## - Individual (rare) variants present in the effect file carry their own ALT-allele BETA,
##   aligned to the allele the TEST genotype counts via the test-set flip (negate when the test
##   genotype counts REF, i.e. ALT was major in the test set).
## - Variants absent from the effect file are ultra-rare; they inherit the collapsed UR effect,
##   which is defined on the minor allele (= what the genotype counts for ultra-rare variants),
##   so it is applied as-is with no flip alignment.
map_effects <- function(mat, effect_df, ur_label, flipped_df = NULL) {
    nc <- ncol(mat)
    if (nc == 0) {
        return(numeric(0))
    }

    # UR effect (per minor allele); default 0 if not in effect file
    ur_idx <- which(effect_df$MarkerID == ur_label)
    ur_effect <- if (length(ur_idx) > 0) effect_df$BETA[ur_idx][1] else 0

    # Initialize all positions with the UR effect (applied as-is on the minor allele)
    eff_vec <- rep(ur_effect, nc)

    # Test-set flip lookup: TRUE => test genotype counts REF (ALT was major in the test set)
    flip_lookup <- NULL
    if (!is.null(flipped_df) && nrow(flipped_df) > 0) {
        flip_lookup <- setNames(as.logical(flipped_df$is_flipped), as.character(flipped_df$var_list))
    }

    # Overwrite with individual variant effects (ALT-allele BETA aligned to test counted allele)
    cnames <- colnames(mat)
    for (i in seq_len(nc)) {
        idx <- which(effect_df$MarkerID == cnames[i])
        if (length(idx) > 0) {
            b <- effect_df$BETA[idx][1]
            tf <- if (!is.null(flip_lookup)) flip_lookup[[cnames[i]]] else NULL
            if (isTRUE(tf)) b <- -b   # test genotype counts REF -> effect of REF is -BETA(ALT)
            eff_vec[i] <- b
        }
    }
    return(eff_vec)
}

# Read effect size
effect <- as.data.frame(effect)

effect_list <- lapply(setNames(groups, groups), function(g) {
    map_effects(mat_list[[g]], effect, paste0(group_short(g), "_UR"), flipped_list[[g]])
})

print("Effect size is loaded.")

## Calculate PRS
calc_group_prs <- function(mat, eff) {
    if (ncol(mat) == 0) return(Matrix::Matrix(0, nrow = nrow(mat), ncol = 1, sparse = TRUE))
    mat %*% eff
}

prs <- vapply(groups, function(g) as.numeric(calc_group_prs(mat_list[[g]], effect_list[[g]])[, 1]), numeric(n_samples))
colnames(prs) <- paste0("PRS_", group_short(groups))

## The rows of every group matrix are in sampleID order (all samples are kept)
out <- data.frame(IID = sampleID, prs, PRS = rowSums(prs), check.names = FALSE, stringsAsFactors = FALSE)

## Save PRS
write.table(out, paste0(args$outputPrefix, "_", geneName, "_score.txt"), quote=FALSE, row.names=FALSE, col.names=TRUE, sep="\t")
