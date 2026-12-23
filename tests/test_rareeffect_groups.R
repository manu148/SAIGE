# RareEffect with any number of annotation groups (--groups, --collapseGroups), on the simulated fixture in tests/data.
source(file.path(if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else Sys.getenv("SAIGE_REPO", "."), "tests", "helpers.R"))
suppressWarnings(suppressMessages(library(SAIGE)))
fx <- file.path(repo, "tests", "data", "rareeffect")
par_run <- function(cmds) invisible(parallel::mclapply(cmds, system, mc.cores = min(4, length(cmds))))
fails <- function(expr, pattern) { e <- tryCatch({ expr; "" }, error = conditionMessage); grepl(pattern, e) }

cat("Group names\n")
expect("parsing", identical(parse_groups(" ptv, missense,,ptv"), c("ptv", "missense")))
expect("no group", fails(parse_groups(""), "No annotation group"))
expect("same output label", fails(parse_groups("mis,missense"), "same output label"))

cat("Joint estimators for four groups against dense calculations\n")
set.seed(1); n <- 300; y <- rnorm(n); tau <- c(0.3, 0.1, 0.05, 0.2); psi <- 1.3
Gs <- lapply(c(3, 1, 5, 4), function(p) Matrix::Matrix(matrix(rbinom(n * p, 2, 0.05), n), sparse = TRUE))
V <- c(lapply(Gs, function(g) as.matrix(tcrossprod(g))), list(diag(n)))
A <- outer(1:5, 1:5, Vectorize(function(i, j) sum(V[[i]] * V[[j]]))); b <- sapply(V, function(v) sum(y * (v %*% y)))
expect("method of moments", isTRUE(all.equal(as.numeric(mom_estimator_joint(Gs, y)), as.numeric(solve(A, b)), tolerance = 1e-8)))
G <- as.matrix(do.call(cbind, Gs)); S <- diag(rep(tau, sapply(Gs, ncol)))
Vy <- G %*% S %*% t(G) + psi * diag(n); blup <- calculate_joint_blup(Gs, tau, psi, y)
expect("BLUP", isTRUE(all.equal(blup$beta, as.numeric(S %*% t(G) %*% solve(Vy, y)), tolerance = 1e-8)))
expect("prediction error variance", isTRUE(all.equal(blup$pev, unname(diag(S - S %*% t(G) %*% solve(Vy, G %*% S))), tolerance = 1e-8)))

cat("First .bim variant, read first or last\n")
known <- read.table(gzfile(paste0(fx, ".hardcalls.txt.gz")), header = TRUE); ids <- as.character(known$IID)
capture.output(g <- setGenoInput(bedFile = paste0(fx, ".bed"), bimFile = paste0(fx, ".bim"), famFile = paste0(fx, ".fam"), AlleleOrder = "alt-first", sampleInModel = ids, vcfField = ""))
for (v in list(c("rs1", "rs6"), c("rs6", "rs1")))
  expect(paste(v, collapse = ", "), max(abs(as.matrix(read_matrix_by_one_marker(g, v, ids)[[1]]) - as.matrix(known[, v]))) == 0)

cat("run_RareEffect.R and calculate_RareEffect_PRS.R\n")
invisible(parallel::mclapply(c("quantitative", "binary"), function(t) step1(t, file.path(tmpdir, t)), mc.cores = 2))
gl <- strsplit(readLines(paste0(fx, ".group_rsid.txt"))[1:2], " "); vars <- gl[[1]][3:62]; anno <- gl[[2]][3:62]
write_group <- function(name, labels) { f <- file.path(tmpdir, name); writeLines(c(paste(c("GENEA var", vars), collapse = " "), paste(c("GENEA anno", labels), collapse = " ")), f); f }
g3 <- write_group("g3", anno)
renamed <- write_group("renamed", c(lof = "ptv", missense = "del_mis", synonymous = "other-1")[anno])
g5 <- write_group("g5", rep(c("ptv", "del", "missense", "utr", "synonymous"), each = 12))
cases <- rbind(
  data.frame(name = "default", grp = g3, opt = "", popt = ""),
  data.frame(name = "renamed", grp = renamed, opt = "--groups=ptv,del_mis,other-1", popt = "--groups=ptv,del_mis,other-1"),
  data.frame(name = "five", grp = g5, opt = "--groups=ptv,del,missense,utr,synonymous", popt = "--groups=ptv,del,missense,utr,synonymous"),
  data.frame(name = "fiveAR", grp = g5, opt = "--groups=ptv,del,missense,utr,synonymous --apply_AR=TRUE", popt = "--groups=ptv,del,missense,utr,synonymous"),
  data.frame(name = "one", grp = g5, opt = "--groups=utr", popt = "--groups=utr"),
  data.frame(name = "empty", grp = g3, opt = "--groups=absent,lof,missense --collapseGroups=absent", popt = "--groups=absent,lof,missense"),
  data.frame(name = "collapse", grp = g3, opt = "--collapseGroups=lof,synonymous", popt = ""),
  data.frame(name = "collapse_old", grp = g3, opt = "--collapseLoF=TRUE --collapsesyn=TRUE", popt = ""))
cases <- merge(cases, data.frame(trait = c("quantitative", "binary")), sort = FALSE)
cases$out <- file.path(tmpdir, paste0(cases$name, "_", cases$trait))
par_run(sprintf("Rscript '%s/extdata/run_RareEffect.R' --rdaFile='%s/%s.rda' --chrom=1 --geneName=GENEA --groupFile='%s' --traitType=%s --pgenPrefix='%s' %s --outputPrefix='%s' > '%s.log' 2>&1",
  repo, tmpdir, cases$trait, cases$grp, cases$trait, fx, cases$opt, cases$out, cases$out))
par_run(sprintf("Rscript '%s/extdata/calculate_RareEffect_PRS.R' --effectFile='%s_effect.txt' --geneName=GENEA --groupFile='%s' --pgenPrefix='%s' %s --outputPrefix='%s' > '%s.prs.log' 2>&1",
  repo, cases$out, cases$grp, fx, cases$popt, cases$out, cases$out))
rd <- function(f) { if (!file.exists(f)) stop("no output: ", basename(f), call. = FALSE); read.table(f, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE) }
for (t in c("quantitative", "binary")) {
  r <- lapply(setNames(unique(cases$name), unique(cases$name)), function(k) { o <- file.path(tmpdir, paste0(k, "_", t))
    list(effect = rd(paste0(o, "_effect.txt")), h2 = rd(paste0(o, "_h2.txt")), prs = rd(paste0(o, "_GENEA_score.txt"))) })
  a <- r$default; b <- r$renamed
  num <- function(x) lapply(x, function(d) unname(as.list(d[sapply(d, is.numeric)])))
  expect(paste(t, "same results with other group names"), isTRUE(all.equal(num(a), num(b), tolerance = 1e-10)))
  expect(paste(t, "labels"), identical(b$h2$group, c("ptv", "del_mis", "other-1", "all")) && identical(names(b$prs), c("IID", "PRS_ptv", "PRS_del_mis", "PRS_other-1", "PRS")) &&
           "del_mis_UR" %in% b$effect$MarkerID && all(c("mis_UR", "syn_UR") %in% a$effect$MarkerID))
  f <- r$five
  expect(paste(t, "five groups"), identical(f$h2$group, c("ptv", "del", "missense", "utr", "synonymous", "all")) &&
           all(f$h2$n_variants[1:5] == table(factor(f$effect$annotation, f$h2$group[1:5]))) && all(is.finite(c(f$effect$BETA, f$effect$SE, f$h2$h2))) &&
           isTRUE(all.equal(sum(f$h2$h2[1:5]), f$h2$h2[6])))
  expect(paste(t, "one group"), identical(r$one$h2$group, c("utr", "all")) && all(r$one$effect$annotation == "utr"))
  expect(paste(t, "empty group"), r$empty$h2$n_variants[1] == 0 && r$empty$h2$h2[1] == 0 && all(r$empty$prs$PRS_absent == 0) && all(is.finite(r$empty$effect$BETA)))
  expect(paste(t, "--collapseGroups equals --collapseLoF/--collapsesyn"), identical(r$collapse, r$collapse_old) && identical(r$collapse$h2$n_variants[c(1, 3)], c(1L, 1L)))
  # PRS of the five groups, from the known genotypes and the effect file
  H <- as.matrix(known[, vars]); fl <- colSums(H, na.rm = TRUE) > nrow(H); H[, fl] <- 2 - H[, fl]; H[is.na(H)] <- 0
  maf <- colMeans(H) / 2; five <- rep(c("ptv", "del", "mis", "utr", "syn"), each = 12)
  for (k in c("five", "fiveAR")) {
    e <- r[[k]]$effect; ur <- e$BETA[match(paste0(five, "_UR"), e$MarkerID)]; ur[is.na(ur)] <- 0
    own <- e$BETA[match(vars, e$MarkerID)] * ifelse(fl, -1, 1); w <- ifelse(is.na(own), ur, own) * (maf < 0.01)
    expect(paste(t, k, "PRS"), max(abs(H %*% w - r[[k]]$prs$PRS)) < 1e-8 && sd(r[[k]]$prs$PRS) > 0)
  }
}
finish()
