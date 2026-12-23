# RareEffect with PGEN input (--pgenPrefix): genotypes against the known values of the simulated fixture
# (tests/data, see make_rareeffect_fixture.R), and run_RareEffect.R / calculate_RareEffect_PRS.R results against BED input.
source(file.path(if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else Sys.getenv("SAIGE_REPO", "."), "tests", "helpers.R"))
suppressWarnings(suppressMessages(library(SAIGE)))
fx <- file.path(repo, "tests", "data", "rareeffect")
par_run <- function(cmds) invisible(parallel::mclapply(cmds, function(cmd) system(cmd), mc.cores = min(4, length(cmds))))
rs <- paste0(fx, ".group_rsid.txt"); cpra <- paste0(fx, ".group_cpra.txt")

# the same PGEN with a "#FID IID" .psam (FID != IID), and with a header-less one
for (k in c("fid", "nohdr")) for (e in c("pgen", "pvar")) file.copy(paste0(fx, ".", e), file.path(tmpdir, paste0(k, ".", e)))
file.copy(paste0(fx, ".fid.psam"), file.path(tmpdir, "fid.psam"))
writeLines(readLines(paste0(fx, ".fid.psam"))[-1], file.path(tmpdir, "nohdr.psam"))

cat("Genotypes against the known values\n")
known <- function(f) { d <- read.table(gzfile(f), header = TRUE, stringsAsFactors = FALSE); m <- as.matrix(d[, -1]); rownames(m) <- d$IID; m }
check_geno <- function(name, prefix, truth_file, tol, vars = paste0("rs", 60:1), group_names = vars) {
  truth <- known(truth_file)
  ids <- read_psam_ids(paste0(prefix, ".psam"))
  g <- suppressMessages(set_pgen_input(prefix, group_names, ids))
  r <- read_matrix_by_one_marker(g, group_names, ids)
  want <- truth[ids, vars]; flip <- colSums(want, na.rm = TRUE) > nrow(want)
  want[, flip] <- 2 - want[, flip]; want[is.na(want)] <- 0
  expect(paste(name, "genotypes"), identical(rownames(r[[1]]), ids) && max(abs(as.matrix(r[[1]]) - want)) <= tol,
         sprintf("max diff %.2g", max(abs(as.matrix(r[[1]]) - want))))
  expect(paste(name, "flipped variants"), identical(unname(flip), r[[2]]) && sum(flip) == 3)
}
hard <- paste0(fx, ".hardcalls.txt.gz")
check_geno("#IID .psam", fx, hard, 0)
check_geno("#FID IID .psam", file.path(tmpdir, "fid"), hard, 0)
check_geno("header-less .psam", file.path(tmpdir, "nohdr"), hard, 0)
check_geno("dosage", paste0(fx, "_dosage"), paste0(fx, "_dosage.txt.gz"), 1e-4)
gv <- strsplit(readLines(cpra)[1], " ")[[1]][3:62]
check_geno("CHROM:POS:REF:ALT names", fx, hard, 0, paste0("rs", 1:60), gv)

cat("Input checks\n")
fails <- function(expr, pattern) { e <- tryCatch({ expr; "" }, error = conditionMessage); grepl(pattern, e) }
expect("BED and PGEN together", fails(check_RareEffect_geno_args("a", "b", "c", "d"), "not both"))
expect("no genotype input", fails(check_RareEffect_geno_args("", "", "", ""), "Specify genotypes"))
expect("missing file", fails(set_pgen_input(file.path(tmpdir, "none"), "rs1", "x"), "not found"))
pv <- readLines(paste0(fx, ".pvar")); i <- grep("\trs5\t", pv)
f <- strsplit(pv[i], "\t")[[1]]; f[5] <- "T,C"; pv[i] <- paste(f, collapse = "\t")
for (e in c("pgen", "psam")) file.copy(paste0(fx, ".", e), file.path(tmpdir, paste0("multi.", e)))
writeLines(pv, file.path(tmpdir, "multi.pvar"))
expect("multiallelic variant", fails(suppressMessages(set_pgen_input(file.path(tmpdir, "multi"), "rs5", "x")), "Multiallelic"))

cat("run_RareEffect.R and calculate_RareEffect_PRS.R: PGEN equal to BED\n")
invisible(parallel::mclapply(c("quantitative", "binary"), function(t) step1(t, file.path(tmpdir, t)), mc.cores = 2))
for (t in c("quantitative", "binary")) if (!file.exists(file.path(tmpdir, paste0(t, ".rda")))) stop("step 1 failed: ", t)
geno <- c(bed = sprintf("--bedFile='%s.bed' --bimFile='%s.bim' --famFile='%s.fam'", fx, fx, fx),
          pgen = sprintf("--pgenPrefix='%s'", fx), fid = sprintf("--pgenPrefix='%s/fid'", tmpdir))
cases <- expand.grid(g = names(geno), trait = c("quantitative", "binary"), gene = c("GENEA", "GENEB"), opt = "", grp = rs, stringsAsFactors = FALSE)
cases <- rbind(cases,
  expand.grid(g = c("bed", "pgen"), trait = c("quantitative", "binary"), gene = "GENEA", opt = c("--apply_AR=TRUE", "--collapseLoF=TRUE"), grp = rs, stringsAsFactors = FALSE),
  data.frame(g = "pgen", trait = "quantitative", gene = "GENEA", opt = "", grp = cpra))
cases$out <- file.path(tmpdir, paste0("out", seq_len(nrow(cases))))
par_run(sprintf("Rscript '%s/extdata/run_RareEffect.R' --rdaFile='%s/%s.rda' --chrom=1 --geneName=%s --groupFile='%s' --traitType=%s %s %s --outputPrefix='%s' > '%s.log' 2>&1",
  repo, tmpdir, cases$trait, cases$gene, cases$grp, cases$trait, geno[cases$g], cases$opt, cases$out, cases$out))
par_run(sprintf("Rscript '%s/extdata/calculate_RareEffect_PRS.R' --effectFile='%s_effect.txt' --geneName=%s --groupFile='%s' %s --outputPrefix='%s' > '%s.prs.log' 2>&1",
  repo, cases$out, cases$gene, cases$grp, geno[cases$g], cases$out, cases$out))
rd <- function(f) if (file.exists(f)) read.table(f, header = TRUE, sep = "\t", stringsAsFactors = FALSE) else NULL
res <- lapply(seq_len(nrow(cases)), function(i) list(effect = rd(paste0(cases$out[i], "_effect.txt")), h2 = rd(paste0(cases$out[i], "_h2.txt")),
                                                     prs = rd(paste0(cases$out[i], "_", cases$gene[i], "_score.txt"))))
for (i in which(cases$g != "bed")) {
  j <- which(cases$g == "bed" & cases$trait == cases$trait[i] & cases$gene == cases$gene[i] & cases$opt == cases$opt[i])
  a <- res[[i]]; b <- res[[j]]
  if (cases$grp[i] == cpra && !is.null(a$effect)) a$effect$MarkerID <- b$effect$MarkerID   # only the names differ
  ok <- !any(sapply(c(a, b), is.null)) && nrow(b$effect) > 5 && any(b$effect$BETA != 0) && sd(b$prs$PRS) > 0
  expect(paste(cases$g[i], cases$trait[i], cases$gene[i], cases$opt[i], if (cases$grp[i] == cpra) "CPRA names"),
         ok && isTRUE(all.equal(a, b, tolerance = 1e-8)), if (ok) paste(nrow(b$effect), "effects") else "missing or empty output")
}
finish()
