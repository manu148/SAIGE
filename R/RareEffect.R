# Annotation groups from a comma-separated string (or a character vector)
parse_groups <- function(groups) {
    groups <- unique(trimws(unlist(strsplit(as.character(groups), ","))))
    groups <- groups[groups != ""]
    if (length(groups) == 0) stop("No annotation group is given in groups.")
    dup <- duplicated(group_short(groups))
    if (any(dup)) stop("Annotation groups have the same output label: ", paste(group_short(groups)[dup], collapse = ", "))
    groups
}

# Group name used in the output labels (<name>_UR, PRS_<name>). missense and synonymous are
# shortened, as in the original three-group output, so existing effect files stay valid.
group_short <- function(groups) {
    groups[groups == "missense"] <- "mis"
    groups[groups == "synonymous"] <- "syn"
    groups
}

# Read Group file and split variants by functional annotations.
# Returns a list with one vector of variant IDs per annotation in `groups`, in that order.
read_groupfile <- function(groupfile_name, gene_name, groups = c("lof", "missense", "synonymous")) {
    lines <- readLines(groupfile_name)

    # Pre-filter to only the gene's lines via fixed-string startsWith
    # (regex strsplit on every line is the dominant cost for large group files)
    prefix_sp <- paste0(gene_name, " ")
    prefix_tab <- paste0(gene_name, "\t")
    gene_lines <- lines[startsWith(lines, prefix_sp) | startsWith(lines, prefix_tab)]

    var <- NULL
    anno <- NULL
    for (marker_group_line in gene_lines) {
        marker_group_line_list <- strsplit(marker_group_line, split = "[ \t]+")[[1]]
        if (length(marker_group_line_list) < 2) next
        if (marker_group_line_list[2] == "var") {
            var <- marker_group_line_list
        } else {
            anno <- marker_group_line_list
        }
        if (!is.null(var) && !is.null(anno)) break
    }

    lapply(setNames(groups, groups), function(g) var[which(anno == g)])
}

# Number of leading "##" meta lines, and the first line after them, of a .pvar/.psam file
plink2_header <- function(path) {
    con <- file(path, "r")
    on.exit(close(con))
    n_meta <- 0
    while (length(line <- readLines(con, n = 1, warn = FALSE)) > 0 && startsWith(line, "##")) {
        n_meta <- n_meta + 1
    }
    if (length(line) == 0) stop("No data found in ", path)
    list(n_meta = n_meta, line = line, sep = if (grepl("\t", line, fixed = TRUE)) "\t" else " ")
}

# Sample IDs (IID) of a .psam file, in file order. Without a header line, plink2 treats the
# file as a .fam (FID, IID, ...). Must pick the same column as PgenClass::readPsamFile().
read_psam_ids <- function(psamFile) {
    hdr <- plink2_header(psamFile)
    fields <- strsplit(sub("\r$", "", hdr$line), "[\t ]")[[1]]
    has_header <- startsWith(hdr$line, "#")
    if (has_header) {
        iid_col <- match("IID", sub("^#", "", fields))
        if (is.na(iid_col)) stop("No IID column in ", psamFile)
    } else {
        iid_col <- min(2, length(fields))
    }
    ids <- data.table::fread(psamFile, skip = hdr$n_meta + has_header, header = FALSE, select = iid_col,
                             colClasses = "character", sep = hdr$sep, quote = "", na.strings = NULL)[[1]]
    if (anyDuplicated(ids)) {
        stop("Duplicated IID in ", psamFile, ": ", ids[anyDuplicated(ids)])
    }
    ids
}

# Open a PGEN fileset for RareEffect. Returns the same kind of object as setGenoInput(), with
# markerInfo restricted to `variants` and markerInfo$ID set to the names used in `variants`.
# Each variant is looked up by the .pvar ID first (as for a .bim), then as CHROM:POS:REF:ALT
# (the naming used by SAIGE step 2 for PGEN input).
set_pgen_input <- function(pgenPrefix, variants, sampleID) {
    pgenFile <- paste0(pgenPrefix, ".pgen")
    pvarFile <- paste0(pgenPrefix, ".pvar")
    psamFile <- paste0(pgenPrefix, ".psam")
    if (!file.exists(pvarFile) && file.exists(paste0(pvarFile, ".zst"))) {
        stop("Compressed .pvar.zst is not supported. Decompress it first: plink2 --zst-decompress ",
             pvarFile, ".zst ", pvarFile)
    }
    for (f in c(pgenFile, pvarFile, psamFile)) {
        if (!file.exists(f)) stop("PGEN input file not found: ", f)
    }

    hdr <- plink2_header(pvarFile)
    if (!startsWith(hdr$line, "#CHROM")) stop("No #CHROM header line in ", pvarFile)
    pvar <- data.table::fread(pvarFile, skip = hdr$n_meta, header = TRUE, sep = hdr$sep, quote = "",
                              select = c("#CHROM", "POS", "ID", "REF", "ALT"), na.strings = NULL,
                              colClasses = list(character = c("#CHROM", "ID", "REF", "ALT")))
    data.table::setnames(pvar, "#CHROM", "CHROM")

    variants <- unique(variants)
    row <- match(variants, pvar$ID)
    dup <- intersect(variants, pvar$ID[duplicated(pvar$ID)])
    if (length(dup) > 0) {
        warning("Variant ID occurs more than once in ", pvarFile, "; the first is used: ",
                paste(head(dup, 5), collapse = ", "))
    }
    todo <- which(is.na(row))
    if (length(todo) > 0) {
        row[todo] <- match(variants[todo], paste(pvar$CHROM, pvar$POS, pvar$REF, pvar$ALT, sep = ":"))
    }
    found <- !is.na(row)
    message(sum(found), " of ", length(variants), " variants in the group file are found in ", pvarFile)

    markerInfo <- pvar[row[found], ]
    markerInfo$ID <- variants[found]
    markerInfo$genoIndex <- row[found] - 1    # 0-based for C++
    markerInfo$genoIndex_prev <- rep(0, sum(found))
    multi <- grepl(",", markerInfo$ALT, fixed = TRUE)
    if (any(multi)) {
        stop("Multiallelic variants are not supported; split them first (e.g. bcftools norm -m-): ",
             paste(head(markerInfo$ID[multi], 5), collapse = ", "))
    }

    setPGENobjInCPP(pgenFile, psamFile, pvarFile, sampleID)
    list(genoType = "pgen", markerInfo = markerInfo)
}

# Stop unless exactly one genotype input (PLINK BED fileset or PGEN prefix) is given
check_RareEffect_geno_args <- function(bedFile, bimFile, famFile, pgenPrefix) {
    bed_given <- c(bedFile, bimFile, famFile) != ""
    if (pgenPrefix != "") {
        if (any(bed_given)) stop("Specify either pgenPrefix or bedFile/bimFile/famFile, not both.")
    } else if (!all(bed_given)) {
        stop("Specify genotypes with pgenPrefix, or with all of bedFile, bimFile and famFile.")
    }
}

read_matrix_by_one_marker <- function(objGeno, var_list, sampleID) {
    n_samples <- length(sampleID)
    if (length(var_list) == 0) {
        mat <- Matrix::Matrix(0, nrow = n_samples, ncol = 0, sparse = TRUE)
        message("No variants in the list")
        return(list(mat, rep(FALSE, 0)))
    }
    p <- length(var_list)
    is_flipped <- rep(FALSE, p)
    i_list <- vector("list", p)
    x_list <- vector("list", p)
    nz_counts <- integer(p)

    # Precompute marker index in objGeno$markerInfo$ID once
    idx_map <- match(var_list, objGeno$markerInfo$ID)
    if (anyNA(idx_map)) {
        missing_vars <- var_list[is.na(idx_map)]
        stop(sprintf("Variants not found in objGeno$markerInfo$ID: %s%s",
                     paste(head(missing_vars, 5), collapse = ", "),
                     if (length(missing_vars) > 5) sprintf(" (+%d more)", length(missing_vars) - 5) else ""))
    }

    for (i in seq_along(var_list)) {
        t_GVec <- rep(0, n_samples)
        idx <- idx_map[i]
        SAIGE::Unified_getOneMarker(t_genoType = objGeno$genoType,
            t_gIndex_prev = objGeno$markerInfo$genoIndex_prev[idx],
            t_gIndex = objGeno$markerInfo$genoIndex[idx],
            t_ref = "2",
            t_alt = "1",
            t_marker = objGeno$markerInfo$ID[idx],
            t_pd = objGeno$markerInfo$POS[idx],
            t_chr = toString(objGeno$markerInfo$CHROM[idx]),
            t_altFreq = 0,
            t_altCounts = 0,
            t_missingRate = 0,
            t_imputeInfo = 0,
            t_isOutputIndexForMissing = TRUE,
            t_indexForMissing = 0,
            t_isOnlyOutputNonZero = FALSE,
            t_indexForNonZero = 0,
            t_GVec = t_GVec,
            t_isImputation = FALSE
        )

        # Unified_getOneMarker returns missing genotypes as a large sentinel (~2^64) for BED, NOT -1,
        # and as NaN for PGEN.
        # Treat anything outside the valid [0,2] dosage range as missing and impute to 0 BEFORE
        # the allele-sum / flip decision; otherwise the sentinel overflows sum() and spuriously
        # triggers a flip, which then counts the major allele and corrupts MAC.
        miss <- which(is.na(t_GVec) | t_GVec < 0 | t_GVec > 2)
        if (length(miss) > 0) t_GVec[miss] <- 0

        # positive entries are now the non-missing, non-zero genotypes
        nz <- which(t_GVec > 0)
        vals <- t_GVec[nz]
        s <- sum(vals)
        if (s > n_samples) {
            # Major allele is ALT — flip to count the minor allele. Almost never hit for rare
            # variants. Note: this densifies the column (most zeros become 2s).
            t_GVec <- 2 - t_GVec
            t_GVec[miss] <- 0     # keep imputed-missing at 0 (not 2) after the flip
            is_flipped[i] <- TRUE
            nz <- which(t_GVec > 0)
            vals <- t_GVec[nz]
        }
        i_list[[i]] <- nz
        x_list[[i]] <- vals
        nz_counts[i] <- length(nz)
    }

    # Construct sparseMatrix from accumulated triplets in one call
    mat <- Matrix::sparseMatrix(
        i = unlist(i_list, use.names = FALSE),
        j = rep.int(seq_len(p), nz_counts),
        x = unlist(x_list, use.names = FALSE),
        dims = c(n_samples, p),
        dimnames = list(sampleID, var_list)
    )

    return(list(mat, is_flipped))
}

collapse_matrix <- function(objGeno, var_list, sampleID, modglmm, macThreshold = 10) {
    n_samples <- length(sampleID)
    mat <- Matrix::Matrix(0, nrow = n_samples, ncol = 0, sparse = TRUE)
    if (length(var_list) == 0) {
        message("No variants in the list")
        return(list(mat, NULL))
    }
    tmp <- read_matrix_by_one_marker(objGeno, var_list, sampleID)
    mat <- tmp[[1]]
    is_flipped <- tmp[[2]]
    flipped_var <- as.data.table(cbind(var_list, is_flipped))
    mat <- mat[which(rownames(mat) %in% modglmm$sampleID), , drop = FALSE]
    MAC <- colSums(mat)
    MAF <- MAC / (2 * nrow(mat))
    idx_rare <- which((MAF < 0.01) & (MAC >= macThreshold))
    idx_UR <- which((MAF > 0) & (MAC < macThreshold))
    if (length(idx_rare) == 0 & length(idx_UR) == 0) {
        message("No variants with MAF < 0.01 or MAC > 0")
        empty_mat <- Matrix::Matrix(0, nrow = nrow(mat), ncol = 0, sparse = TRUE)
        return(list(empty_mat, flipped_var))
    }
    mat_rare <- mat[, idx_rare, drop = FALSE]
    if (length(idx_UR) > 0) {
        mat_UR <- mat[, idx_UR, drop = FALSE]
        UR_rowsum <- rowSums(mat_UR)
        UR_rowsum[which(UR_rowsum > 1)] <- 1
        mat_out <- cbind(mat_rare, UR_rowsum)
        colnames(mat_out)[ncol(mat_out)] <- "UR"   # sentinel name for the collapsed ultra-rare column
    } else {
        # No ultra-rare variants: do NOT append a degenerate all-zero UR column (it would
        # otherwise surface as a meaningless *_UR row indistinguishable from a true 0 effect).
        mat_out <- mat_rare
    }
    return(list(mat_out, flipped_var))
}

get_range <- function(v) {
    # input are vectors of variants by functional annotation
    start_pos <- Inf
    end_pos <- 0
    for (i in 1:3) {
        if (length(v[[i]]) > 0) {
            pos <- as.numeric(str_split_fixed(v[[i]], ":", 4)[,2]) # Modified in 0.3
            sub_start_pos <- min(pos)
            sub_end_pos <- max(pos)
            if (start_pos > sub_start_pos) {
                start_pos <- sub_start_pos
            }
            if (end_pos < sub_end_pos) {
                end_pos <- sub_end_pos
            }
        }
    }
    return (list(start_pos, end_pos))
}


# Read phenotype file
read_pheno <- function(pheno_file, pheno_code, iid_col = "f.eid") {
    pheno <- data.table::fread(pheno_file, quote = "")
    out <- subset(pheno, select = c(iid_col, pheno_code))
    return(out)
}


calc_log_lik <- function(delta, S, UtY, Y_UUtY) {
    k <- length(S)
    n <- nrow(Y_UUtY)

    log_lik1 <- sum(as.numeric(UtY)^2 / (S + delta))   # vectorized over the k singular directions

    log_lik2 <- 1 / delta * sum((Y_UUtY)^2)

    out <- -0.5 * (n * log(2 * pi) + sum(log(S + delta)) + (n - k) * log(delta)
                   + n + n * log(1 / n * (log_lik1 + log_lik2)))

    return(as.numeric(out))
}

calc_post_beta <- function(G, delta, S, UtY, U, Sigma = NULL) {
    d_vec <- as.numeric(1 / (S + delta))
    # U %*% diag(d_vec) %*% UtY == U %*% (d_vec * UtY); avoid forming the k x k diagonal and an extra matmul
    UDUtY <- U %*% (d_vec * UtY)
    if (is.null(Sigma)) {
        out <- t(G) %*% UDUtY
    } else {
        K_sparse <- as(Sigma, "dgCMatrix")
        out <- K_sparse %*% t(G) %*% UDUtY
    }
    return(out)
}

# Run FaST-LMM to obtain posterior beta
fast_lmm <- function(G, Y, Sigma = NULL) {
    G[is.na(G)] <- 0
    GtG <- crossprod(G)
    if (sum(G, na.rm = TRUE) == 0) {
        return(list(as.matrix(0), 0, 1e6, GtG))
    }
    Y <- as.matrix(Y)

    # We need W with W W' = G Sigma G'. R's chol(Sigma) returns upper-tri R with R'R = Sigma,
    # so (G R')(G R')' = G R' R G' = G Sigma G'  =>  W = G %*% t(chol(Sigma)).
    if (is.null(Sigma)) {
        W_sparse <- as(G, "dgCMatrix")
    } else {
        L <- chol(Sigma)
        W_sparse <- as(G %*% t(L), "dgCMatrix")
    }

    svd_mat <- sparsesvd::sparsesvd(W_sparse)
    U <- svd_mat$u
    S <- (svd_mat$d)^2
    UtY <- t(U) %*% Y
    Y_UUtY <- Y - U %*% UtY

    opt <- optim(par = 1, fn = calc_log_lik, S = S, UtY = UtY, Y_UUtY = Y_UUtY,
                 method = "Brent", lower = 1e-10, upper = 1e6,
                 control = list(fnscale = -1))

    # tr(G Sigma G') = tr(G'G Sigma) = sum(GtG * Sigma) for symmetric GtG, Sigma (avoids the full matmul)
    tr_GtG_Sigma <- if (is.null(Sigma)) sum(diag(GtG)) else sum(GtG * Sigma)
    post_beta <- calc_post_beta(G, opt$par, S, UtY, U, Sigma = Sigma)

    return(list(post_beta, tr_GtG_Sigma, opt$par, GtG))
}


calc_gene_effect_size <- function(G, lof_ncol, post_beta, Y) {
    beta_lof <- post_beta[1:lof_ncol]
    beta_lof <- abs(beta_lof)
    lof_prs <- G[, 1:lof_ncol, drop = F] %*% beta_lof
    lof_prs_norm <- (lof_prs - mean(lof_prs)) / sd(lof_prs)
    m1 <- lm(Y ~ lof_prs_norm[, 1])

    return(m1$coefficients[2])
}

mom_estimator_marginal <- function(G, y, Sigma = NULL, GtG = NULL) {
    n <- length(y)
    G <- as(G, "dgCMatrix")
    G[is.na(G)] <- 0

    if (is.null(Sigma)) {
        if (is.null(GtG)) GtG <- crossprod(G)   # reuse the GtG already formed in fast_lmm when available
        t1 <- sum(GtG^2)                    # tr((GG')^2)
        t2 <- sum(diag(GtG))                # tr(G'G) == sum(G^2)
        Gty <- crossprod(G, y)
        c1 <- as.numeric(sum(Gty^2))        # y'GG'y
    } else {
        GtG_Sigma <- crossprod(G) %*% Sigma
        t1 <- sum(GtG_Sigma^2)
        t2 <- sum(diag(GtG_Sigma))
        c1 <- as.numeric(t(y) %*% G %*% Sigma %*% t(G) %*% y)
    }

    c2 <- sum(y^2)
    A <- matrix(c(t1, t2, t2, n), ncol = 2)
    b <- matrix(c(c1, c2), ncol = 1)
    return(solve(A, b))
}

# G_list: genotype matrices, one per annotation group. Returns the group variance components
# followed by the residual one.
mom_estimator_joint <- function(G_list, y) {
    K <- length(G_list)
    W <- lapply(G_list, function(G) {
        G <- as(G, "dgCMatrix")
        G[is.na(G)] <- 0
        G
    })

    # Moment equations: A[k, l] = tr(G_k G_k' G_l G_l'), A[k, K + 1] = tr(G_k G_k')
    A <- matrix(0, K + 1, K + 1)
    for (k in seq_len(K)) {
        A[k, k] <- sum(crossprod(W[[k]])^2)
        for (l in seq_len(k - 1)) {
            A[k, l] <- A[l, k] <- sum(crossprod(W[[l]], W[[k]])^2)
        }
        A[k, K + 1] <- A[K + 1, k] <- sum(W[[k]]^2)
    }
    A[K + 1, K + 1] <- length(y)

    b <- c(vapply(W, function(Wk) as.numeric(sum(crossprod(Wk, y)^2)), numeric(1)), sum(y^2))
    return(solve(A, matrix(b, ncol = 1)))
}

# calculate_single_blup <- function(G, delta, Sigma, y) {
#     # Henderson Mixed Model Equation: beta = (G^T G + delta * Sigma^-1)^-1 * G^T y
#     G <- as(G, "dgCMatrix")
#     beta <- solve(t(G) %*% G + delta * solve(Sigma)) %*% t(G) %*% y
#     return (beta)
# }

# G_list: genotype matrices, one per annotation group; tau: their variance components
calculate_joint_blup <- function(G_list, tau, psi, y) {
    G <- do.call(cbind, lapply(unname(G_list), as, "dgCMatrix"))
    G[is.na(G)] <- 0

    GtG <- crossprod(G)
    Gty <- crossprod(G, y)

    # (G'G / psi + Sigma^{-1}) where Sigma = bdiag(tau_1*I, ..., tau_K*I)
    C <- GtG / psi
    inv_tau_diag <- rep(1 / tau, vapply(G_list, ncol, numeric(1)))
    diag(C) <- diag(C) + inv_tau_diag

    C_inv <- solve(C)
    beta <- C_inv %*% (Gty / psi)
    # Joint posterior (prediction error) variance: diag of the full joint precision inverse,
    # which (unlike the per-group PEV) accounts for cross-group correlation among variants.
    pev <- diag(C_inv)
    return(list(beta = as.vector(beta), pev = as.numeric(pev)))
}

weight_cal <- function(beta_k, delta = 10^(-5), gamma = 2, q = 0, factor2 = 1) {
	p <- length(beta_k)
	w_out <- rep(0, p)
	idx <- which(abs(beta_k) <= delta)
	if(length(idx)> 0){
		beta_k1<-beta_k[idx]
		b_delta = abs(beta_k1/delta)^{gamma}
		logw1 = (q-2) * log(delta) + (q-2)/gamma* log(1+ b_delta)
		w_out[idx]<-exp(logw1 * factor2)
	}
	idx<-which(abs(beta_k) > delta)
	if(length(idx)> 0){
		beta_k1<-beta_k[idx]
		b_delta_inv = abs(delta/beta_k1)^{gamma}
		logw2 = (q-2) * log(abs(beta_k1)) + (q-2)/gamma* log(1+ b_delta_inv)
		w_out[idx]<-exp(logw2)
	}

	# make sum of all to be p
	a1 = 1/w_out
	a1_out = a1/sum(a1)*p
	w_out = 1/a1_out

	return(list(w_out=w_out))
}

adaptive_ridge <- function(X, y, lambda, q = 0, delta = 1e-5, gamma = 2, max_iter = 100, tol = 0.01, sigma_sq = 1) {
    w <- rep(1, ncol(X))
    beta <- rep(0, ncol(X))

    Xy <- crossprod(X, y)
    XX <- crossprod(X)
    for (k in 1:max_iter) {
        A <- XX
        diag(A) <- diag(A) + lambda * w             # copy-on-write keeps XX intact
        beta_new <- solve(A, Xy)

        w_new <- weight_cal(beta_new, delta = delta, gamma = gamma, q = q)$w_out

        # relative convergence: ||beta_new - beta|| < tol * ||beta||  (both are norms)
        if (sqrt(sum((beta_new - beta)^2)) < sqrt(sum(beta^2)) * tol) {
            break
        }

        beta <- beta_new
        w <- w_new
    }

    A <- XX
    diag(A) <- diag(A) + lambda * w
    A_inv <- chol2inv(chol(A))

    cov_beta <- as.numeric(sigma_sq) * (A_inv %*% XX %*% A_inv)
    se_beta <- sqrt(diag(cov_beta))

    list(beta = beta, weights = w, iterations = k, se_beta = se_beta)
}

# Helper: run FaST-LMM + MoM for a single annotation group
estimate_group <- function(mat, y_vec, sigma_sq) {
    result <- fast_lmm(G = mat, Y = y_vec)
    post_beta <- result[[1]]
    tr_GtG    <- result[[2]]
    delta     <- result[[3]]
    GtG       <- result[[4]]
    tau       <- as.numeric(sigma_sq / delta)
    tau_mom   <- mom_estimator_marginal(G = mat, y = y_vec, GtG = GtG)
    list(post_beta = post_beta, tr_GtG = tr_GtG, delta = delta,
         GtG = GtG, tau = tau, tau_mom = tau_mom)
}

# Helper: compute gene-level heritability for one group
compute_h2 <- function(tau_adj, tr_GtG, sigma_sq, denom_extra) {
    max(tau_adj * tr_GtG / (tau_adj * tr_GtG + sigma_sq * denom_extra), 0)
}

# Helper: compute PEV for one group
compute_pev <- function(GtG, sigma_sq, tau_adj) {
    GtG_scaled <- GtG / as.numeric(sigma_sq)
    diag(GtG_scaled) <- diag(GtG_scaled) + 1 / tau_adj
    diag(solve(GtG_scaled))
}

# groups: annotation labels of the group file to analyze (comma-separated string or character vector).
# collapseGroups: the groups to collapse into one super-variant each (same format, or a named logical
#   vector). collapseLoF, collapsemis and collapsesyn = TRUE add lof, missense and synonymous to it.
run_RareEffect <- function(rdaFile, chrom, geneName, groupFile, traitType, bedFile = "", bimFile = "", famFile = "", macThreshold, collapseLoF = FALSE, collapsemis = FALSE, collapsesyn = FALSE, apply_AR, outputPrefix, pgenPrefix = "", groups = "lof,missense,synonymous", collapseGroups = "") {
    check_RareEffect_geno_args(bedFile, bimFile, famFile, pgenPrefix)
    groups <- parse_groups(groups)
    if (is.logical(collapseGroups)) collapseGroups <- names(which(collapseGroups))
    collapse <- trimws(unlist(strsplit(as.character(collapseGroups), ",")))
    collapse <- c(collapse[collapse != ""], c("lof", "missense", "synonymous")[c(isTRUE(collapseLoF), isTRUE(collapsemis), isTRUE(collapsesyn))])
    if (!all(collapse %in% groups)) {
        stop("Groups to collapse are not in groups: ", paste(setdiff(collapse, groups), collapse = ", "))
    }

    # Load SAIGE step 1 results
    load(rdaFile)

    if (traitType == "binary") {
        # modglmm$residuals <- modglmm$Y - modglmm$linear.predictors
        v <- modglmm$fitted.values * (1 - modglmm$fitted.values)    # v_i = mu_i * (1 - mu_i)
        modglmm$residuals <- sqrt(v) * (1 / (modglmm$fitted.values * (1 - modglmm$fitted.values)) * (modglmm$y - modglmm$fitted.values))
    }
    sigma_sq <- var(modglmm$residuals)

    # Set genotype object
    var_by_func_anno <- read_groupfile(groupFile, geneName, groups)
    if (pgenPrefix != "") {
        sampleID <- read_psam_ids(paste0(pgenPrefix, ".psam"))
        objGeno <- set_pgen_input(pgenPrefix, unlist(var_by_func_anno), sampleID)
    } else {
        # Only column 2 of fam (IID) is needed; bim is not used at R level
        fam <- fread(famFile, select = 2, header = FALSE)
        sampleID <- as.character(fam[[1]])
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
    n_samples <- length(sampleID)

    message("Analysis started")

    for (g in groups) {
        if (length(var_by_func_anno[[g]]) == 0) message(g, " variant does not exist.")
    }

    # Remove variants not in the genotype file
    var_by_func_anno <- lapply(var_by_func_anno, function(x) x[x %in% objGeno$markerInfo$ID])

    # Read genotype matrix of each group
    mat_list <- list()
    flipped_list <- list()
    for (g in groups) {
        is_collapse <- g %in% collapse
        ur_label <- paste0(group_short(g), "_UR")
        res <- collapse_matrix(objGeno, var_by_func_anno[[g]], sampleID, modglmm, if (is_collapse) 0 else macThreshold)
        mat <- res[[1]]
        if (is_collapse && ncol(mat) > 0) {
            mat <- Matrix::Matrix(rowSums(mat), ncol = 1, sparse = TRUE, dimnames = list(rownames(mat), ur_label))
        }
        # Rename the collapsed ultra-rare sentinel column ("UR") to the group-specific label.
        # collapse_matrix only emits this column when the group actually has ultra-rare variants, so
        # groups without any ultra-rare variant produce NO *_UR row (avoids an ambiguous 0-effect row).
        colnames(mat)[colnames(mat) == "UR"] <- ur_label
        mat_list[[g]] <- mat
        flipped_list[[g]] <- res[[2]]
    }

    # Make genotype matrix
    n_col <- vapply(mat_list, ncol, numeric(1))
    if (all(n_col == 0)) {
        stop("No variant to analyze for ", geneName, " in groups ", paste(groups, collapse = ", "),
             ". Check geneName, the annotation labels and the variant IDs in the group file.")
    }
    nonempty <- groups[n_col > 0]
    G <- do.call(cbind, unname(mat_list[nonempty]))
    # Columns of G that belong to each non-empty group
    cols <- split(seq_len(ncol(G)), factor(rep(groups, n_col), levels = nonempty))

    # Obtain residual vector and genotype matrix with the same sample order
    # Use index-based alignment instead of cbind (which coerces numeric to character)
    common_samples <- intersect(modglmm$sampleID, rownames(G))
    model_idx <- match(common_samples, modglmm$sampleID)
    y_vec <- as.numeric(modglmm$residuals[model_idx])
    G_reordered <- G[match(common_samples, rownames(G)), , drop = FALSE]
    if (traitType == "binary") {
        v_ordered <- v[model_idx]
        vG_reordered <- as.vector(sqrt(v_ordered)) * G_reordered    # Sigma_e^(-1/2) G
    }
    n_samples <- nrow(G_reordered)

    # Run FaST-LMM + MoM for each non-empty group
    design <- if (traitType == "binary") vG_reordered else G_reordered
    group_mat <- lapply(cols, function(j) design[, j, drop = FALSE])
    est <- lapply(group_mat, estimate_group, y_vec = y_vec, sigma_sq = sigma_sq)

    # Variance component tau of each group (0 for empty groups)
    tau_adj <- setNames(rep(0, length(groups)), groups)
    tau_adj[nonempty] <- vapply(est, function(e) e$tau, numeric(1))

    # Adjust tau by the joint MoM estimator, only if all groups are non-empty
    if (length(nonempty) == length(groups)) {
        tau_mom_joint <- mom_estimator_joint(group_mat, y_vec)
        for (k in seq_along(groups)) {
            # Only apply ratio correction when both marginal and joint MoM estimates are positive
            tau_mom <- est[[k]]$tau_mom[1]
            if (tau_mom > 0 && tau_mom_joint[k] > 0) {
                tau_adj[k] <- tau_adj[k] * tau_mom_joint[k] / tau_mom
            }
        }
    }

    # Estimate gene-level heritability.
    # Heritability is defined on the working-residual (tilde-y) scale (paper eqs. for h2_j):
    #   h2 = tr(G Sigma G') / (tr(G Sigma G') + psi * sum(1/v_i))   [binary]
    # The numerator tr(G Sigma G') uses the ORIGINAL genotype G. For binary traits the group
    # matrices fed to fast_lmm are the standardized sqrt(v)*G, whose tr is v-weighted (z-scale),
    # which would mix scales with the tilde-y-scale denominator psi*sum(1/v). So recompute the
    # unweighted trace from G_reordered. (For quantitative this equals est$tr_GtG, i.e. no change.)
    h2_denom <- if (traitType == "binary") sum(1/v_ordered) else n_samples
    h2_adj <- setNames(rep(0, length(groups)), groups)
    for (g in nonempty) {
        h2_adj[g] <- compute_h2(tau_adj[[g]], sum(G_reordered[, cols[[g]], drop = FALSE]^2), sigma_sq, h2_denom)
    }

    # Obtain effect size jointly if all groups are non-empty
    used_joint <- all(tau_adj > 0)
    joint_pev <- NULL
    if (used_joint) {
        blup <- calculate_joint_blup(group_mat, tau_adj, psi = as.numeric(sigma_sq), y = y_vec)
        post_beta <- blup$beta
        joint_pev <- blup$pev
    } else {
        # If not, calculate beta marginally
        post_beta <- unlist(lapply(est, function(e) as.vector(e$post_beta)))
    }

    post_beta <- as.vector(post_beta)

    if (isTRUE(apply_AR)) {
        lambda <- as.numeric(sigma_sq) / rep(tau_adj, n_col)
        # Use the same working design as the variance-component / BLUP step:
        # standardized sqrt(v) * G for binary, raw G for quantitative.
        result_AR <- adaptive_ridge(design, y_vec, lambda, q = 0, delta = 1e-5, gamma = 2, max_iter = 5, tol = 0.01, sigma_sq = sigma_sq)
        post_beta <- as.vector(result_AR$beta)
        se_beta <- as.vector(result_AR$se_beta)
        PEV <- se_beta^2
    } else if (used_joint) {
        # post_beta came from the joint BLUP -> use the matching joint PEV (accounts for
        # cross-group covariance, unlike the per-group block-diagonal compute_pev()).
        PEV <- abs(joint_pev)
    } else {
        # Marginal (per-group, block-diagonal) prediction error variance (PEV)
        PEV <- abs(unlist(lapply(nonempty, function(g) compute_pev(est[[g]]$GtG, sigma_sq, tau_adj[[g]]))))
    }

    # Apply Firth bias correction for binary phenotype
    if (traitType == "binary") {
        # Align y and offset to G_reordered sample order
        firth_model_idx <- match(rownames(G_reordered), modglmm$sampleID)
        y_binary_vec <- modglmm$y[firth_model_idx]
        offset1 <- modglmm$linear.predictors[firth_model_idx] - modglmm$coefficients[1]

        beta_firth <- unlist(lapply(nonempty, function(g) {
            Run_Firth_MultiVar_Single(
                as(G_reordered[, cols[[g]], drop = FALSE], "sparseMatrix"), modglmm$obj.noK, y_binary_vec, offset1,
                length(cols[[g]]), l2.var = 1/(2*tau_adj[[g]]),
                Is.Fast = FALSE, Is.Sparse = TRUE)[, 2]
        }))
        effect <- ifelse(abs(post_beta) < log(2), post_beta, beta_firth)
    } else {
        effect <- post_beta
    }

    effect <- as.vector(effect)
    # output related to single-variant effect size
    variant <- colnames(G)

    # Build annotation and is_UR vectors
    anno_vec <- rep(groups, n_col)
    is_UR <- grepl("_UR$", variant)

    # Look up POS and alleles from the PLINK bim (authoritative), rather than parsing them out
    # of the variant ID (IDs may be rs IDs that carry no allele info). With AlleleOrder =
    # "alt-first" the bim's first allele column (5) is ALT = the effect allele = Allele2, and the
    # second (6) is REF = Allele1; this matches how the genotype dosage / BETA / AF are coded.
    # *_UR collapse labels (and any ID absent from the bim) do not match and become NA.
    # For PGEN, REF/ALT are the .pvar columns, already in markerInfo.
    bim_info <- if (pgenPrefix != "") {
        objGeno$markerInfo
    } else {
        data.table::fread(bimFile, header = FALSE, select = c(2, 4, 5, 6),
                          col.names = c("ID", "POS", "ALT", "REF"))
    }
    bidx <- match(variant, bim_info$ID)
    pos_vec <- bim_info$POS[bidx]
    ref_vec <- bim_info$REF[bidx]   # Allele1 (REF / bim A2)
    alt_vec <- bim_info$ALT[bidx]   # Allele2 (ALT / bim A1, effect allele)

    # is_flipped per variant (internally recoded to the minor allele; track which were flipped)
    flipped_var_all <- data.table::rbindlist(flipped_list)
    is_flipped_vec <- variant %in% flipped_var_all[is_flipped == TRUE, ]$var_list

    # Allele count/frequency on the ALT allele (= Allele2 = effect allele).
    # colSums(G_reordered) counts the internally-recoded minor allele, so for flipped
    # variants the ALT count is (2N - minor count).
    minor_AC <- as.numeric(colSums(G_reordered))
    AC_Allele2 <- minor_AC
    AC_Allele2[is_flipped_vec] <- 2 * n_samples - minor_AC[is_flipped_vec]
    AF_Allele2 <- AC_Allele2 / (2 * n_samples)
    AC_Allele2[is_UR] <- NA      # UR rows are collapsed indicators, not single variants
    AF_Allele2[is_UR] <- NA

    SE <- sqrt(PEV)

    # Determine sign of gene-level effect from the reported (Firth-corrected) effect sizes,
    # weighted by allele count (proportional to MAF): sgn(sum_j beta_j * MAF_j).
    # Uses the variants of the first group (lof by default), or all variants if it is empty.
    first <- cols[[groups[1]]]
    if (is.null(first)) {
        message(groups[1], " variant does not exist, so the sign of the effect size is calculated by the sign of other groups.")
        first <- seq_along(effect)
    }
    sgn <- if (length(first) == 1) {
        sign(effect[first])
    } else {
        sign(sum(colSums(G_reordered[, first, drop = FALSE]) * effect[first]))
    }

    # Build effect output data.frame (SAIGE-style single-variant columns)
    # BETA is reported per ALT (Allele2 / effect) allele; internal estimates are on the minor
    # allele (the genotype is recoded to minor for accurate estimation), so negate the flipped
    # ones to express everything on the ref/alt convention used in the summary output.
    beta_alt <- as.numeric(effect)
    beta_alt[is_flipped_vec] <- -beta_alt[is_flipped_vec]

    effect_out <- data.frame(
        gene = geneName,
        CHR = chrom,
        POS = pos_vec,
        MarkerID = variant,
        Allele1 = ref_vec,
        Allele2 = alt_vec,
        annotation = anno_vec,
        is_UR = is_UR,
        AC_Allele2 = AC_Allele2,
        AF_Allele2 = AF_Allele2,
        BETA = beta_alt,
        SE = SE,
        stringsAsFactors = FALSE
    )

    # Build h2 output data.frame (vertical format); group labels match effect_out$annotation
    h2_all <- sum(h2_adj) * sgn
    h2_out <- data.frame(
        gene = geneName,
        CHR = chrom,
        group = c(groups, "all"),
        h2 = c(h2_adj, abs(h2_all)),
        h2_signed = c(h2_adj * sgn, h2_all),
        tau_adj = c(tau_adj, NA),
        n_variants = c(n_col, sum(n_col)),
        stringsAsFactors = FALSE
    )

    effect_outname <- paste0(outputPrefix, "_effect.txt")
    h2_outname <- paste0(outputPrefix, "_h2.txt")

    write.table(effect_out, effect_outname, row.names = FALSE, quote = FALSE, sep = "\t")
    write.table(h2_out, h2_outname, row.names = FALSE, quote = FALSE, sep = "\t")

    message("Analysis completed.")
}
