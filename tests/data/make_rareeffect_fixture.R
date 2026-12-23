# Creates tests/data/rareeffect.* (needs plink2 on PATH; run from the repo root). Only needed to change the fixture.
# 1,000 bundled samples of the example model + 100 others, 60 simulated variants, in a VCF with hard calls (GT) and
# one with dosages (DS); BED and PGEN are made from the GT VCF. Includes missing genotypes, ALT-major variants,
# FID != IID, "##" lines in the .pvar and a group file with rsIDs and one with CHROM:POS:REF:ALT names.
set.seed(20261223)
fam <- read.table("extdata/input/genotype_100markers.fam", colClasses = "character")
pheno <- read.table("extdata/input/pheno_1000samples.txt_withdosages_withBothTraitTypes.txt", header = TRUE)
ids <- fam$V2[fam$V2 %in% pheno$IID | seq_along(fam$V2) %in% tail(seq_along(fam$V2), 100)]
ids <- sample(ids)                                    # file order differs from the model order
n <- length(ids); p <- 60
maf <- rep(c(0.0008, 0.002, 0.004, 0.006, 0.008, 0.05), length.out = p)
G <- sapply(maf, function(f) rbinom(n, 2, f))
flip <- c(4, 23, 45)                                  # ALT is the major allele
G[, flip] <- 2 - G[, flip]
for (j in c(2, 4, 10, 21, 23, 31, 50)) G[sample(n, 25), j] <- NA
gt <- c("0/0", "0/1", "1/1")[G + 1]; gt[is.na(gt)] <- "./."
D <- pmin(pmax(G + round(ifelse(runif(n * p) < 0.05, runif(n * p, -0.4, 0.4), 0), 2), 0), 2)
ds <- ifelse(is.na(D), "./.:.", paste0(gt, ":", D))
pos <- 1000 + 10 * seq_len(p); ref <- rep(c("A", "G", "AT"), length.out = p); alt <- rep(c("C", "T", "A"), length.out = p)
write_vcf <- function(m, fmt, out) {
  m <- matrix(m, n, p)
  writeLines(c("##fileformat=VCFv4.2", "##contig=<ID=1,length=249250621>",
    '##INFO=<ID=NOTE,Number=1,Type=String,Description="Text, with commas, #CHROM and spaces">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Dosage">',
    paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", ids), collapse = "\t"),
    sapply(seq_len(p), function(j) paste(c(1, pos[j], paste0("rs", j), ref[j], alt[j], ".", ".", "NOTE=x", fmt, m[, j]), collapse = "\t"))), out)
}
pre <- "tests/data/rareeffect"; tv <- tempfile(fileext = ".vcf"); td <- tempfile(fileext = ".vcf"); tf <- tempfile()
write_vcf(gt, "GT", tv); write_vcf(ds, "GT:DS", td)
run <- function(...) if (system2("plink2", c(..., "--silent")) != 0) stop("plink2 failed")
run("--vcf", tv, "--make-pgen", "--out", pre)
run("--vcf", td, "dosage=DS", "--make-pgen", "--out", paste0(pre, "_dosage"))
write.table(data.frame(0, ids, paste0("F", seq_len(n)), ids), tf, row.names = FALSE, col.names = FALSE, quote = FALSE)
run("--pfile", pre, "--update-ids", tf, "--make-pgen", "--out", paste0(pre, "_fid"))
file.rename(paste0(pre, "_fid.psam"), paste0(pre, "_fid.keep")); unlink(paste0(pre, "_fid.p", c("gen", "var")))
file.rename(paste0(pre, "_fid.keep"), paste0(pre, ".fid.psam"))
run("--pfile", pre, "--make-bed", "--out", pre)
truth <- D; colnames(truth) <- paste0("rs", seq_len(p)); hard <- G; colnames(hard) <- colnames(truth)
write.table(data.frame(IID = ids, hard), gzfile(paste0(pre, ".hardcalls.txt.gz")), row.names = FALSE, quote = FALSE, sep = "\t")
write.table(data.frame(IID = ids, truth), gzfile(paste0(pre, "_dosage.txt.gz")), row.names = FALSE, quote = FALSE, sep = "\t")
anno <- rep(c("lof", "missense", "synonymous"), each = 20)
rs <- paste0("rs", 1:p); cpra <- paste(1, pos, ref, alt, sep = ":")
grp <- function(id) c(paste(c("GENEA", "var", id, "absent1"), collapse = " "), paste(c("GENEA", "anno", anno, "lof"), collapse = " "),
                      paste(c("GENEB", "var", id[21:60]), collapse = " "), paste(c("GENEB", "anno", anno[21:60]), collapse = " "))
writeLines(grp(rs), paste0(pre, ".group_rsid.txt")); writeLines(grp(cpra), paste0(pre, ".group_cpra.txt"))
unlink(Sys.glob("tests/data/*.log"))
