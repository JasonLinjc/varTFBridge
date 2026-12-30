#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: run_susie.R SUMMARY_TSV LD_FILE OUTPUT_DIR")
}

summary_path <- args[[1]]
ld_path <- args[[2]]
output_dir <- args[[3]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages(library(susieR))
set.seed(as.integer(Sys.getenv("SUSIE_SEED", "20260915")))
dat <- read.delim(summary_path, stringsAsFactors = FALSE, check.names = FALSE)
p <- nrow(dat)
if (p < 2) stop("At least two variants are required")
ld_values <- scan(ld_path, what = double(), quiet = TRUE)
if (length(ld_values) != p * p) {
  stop(sprintf("Expected %d LD values, found %d", p * p, length(ld_values)))
}
R <- matrix(ld_values, nrow = p, ncol = p, byrow = TRUE)
rm(ld_values)
if (any(!is.finite(R))) stop("LD matrix contains non-finite values")
if (max(abs(diag(R) - 1)) > 1e-4) stop("LD diagonal is not one")
if (max(abs(R)) > 1.0001) stop("LD correlations exceed [-1,1]")
if (max(abs(R - t(R))) > 1e-4) stop("LD is not symmetric")
R <- (R + t(R)) / 2
diag(R) <- 1

sample_size <- round(median(dat$n))
max_causal <- min(as.integer(Sys.getenv("MAX_CAUSAL", "10")), p)
fit_args <- list(
  z = dat$z,
  R = R,
  n = sample_size,
  L = max_causal,
  coverage = 0.95,
  min_abs_corr = 0.5,
  estimate_residual_variance = FALSE,
  refine = TRUE,
  max_iter = as.integer(Sys.getenv("SUSIE_MAX_ITER", "1000")),
  verbose = FALSE
)
restart_path <- Sys.getenv("SUSIE_RESTART_RDS", "")
if (nzchar(restart_path)) {
  restart_fit <- readRDS(restart_path)
  if (ncol(restart_fit$alpha) != p || nrow(restart_fit$alpha) != max_causal) {
    stop("Restart dimensions differ from the current variant set or L")
  }
  fit_args$s_init <- restart_fit
}

# Account for uncertainty in the external 24,986-person LD panel when the
# installed SuSiE version supports this option.
if ("R_finite" %in% names(formals(susieR::susie_rss))) {
  fit_args$R_finite <- as.numeric(Sys.getenv("LD_REFERENCE_N", "24986"))
}
fit <- do.call(susieR::susie_rss, fit_args)
saveRDS(fit, file.path(output_dir, "fit.rds"), compress = FALSE)

# Full RSS mismatch diagnostics require an expensive eigendecomposition.
# Record an explicit pending diagnostic on larger matrices, never a false pass.
mismatch_s <- NA_real_
mismatch_status <- "pending_large_locus"
if (p <= 5000 && "estimate_s_rss" %in% getNamespaceExports("susieR")) {
  mismatch_s <- tryCatch(susieR::estimate_s_rss(dat$z, R, n = sample_size),
                        error = function(e) NA_real_)
  mismatch_status <- if (is.finite(mismatch_s)) "computed" else "failed"
}

pip <- data.frame(
  rsid = dat$rsid,
  chromosome = dat$chromosome,
  position = dat$position,
  allele1 = dat$allele1,
  allele2 = dat$allele2,
  beta = dat$beta,
  se = dat$se,
  z = dat$z,
  pip = fit$pip,
  stringsAsFactors = FALSE
)
write.table(
  pip,
  file.path(output_dir, "pip.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

credible_rows <- list()
if (!is.null(fit$sets$cs) && length(fit$sets$cs) > 0) {
  purity <- fit$sets$purity
  cs_names <- names(fit$sets$cs)
  for (i in seq_along(fit$sets$cs)) {
    members <- fit$sets$cs[[i]]
    cs_name <- if (!is.null(cs_names)) cs_names[[i]] else paste0("L", i)
    if (is.na(cs_name) || cs_name == "") cs_name <- paste0("L", i)
    for (member in members) {
      credible_rows[[length(credible_rows) + 1]] <- data.frame(
        credible_set = cs_name,
        rsid = dat$rsid[[member]],
        pip = fit$pip[[member]],
        min_abs_corr = if (!is.null(purity)) purity[i, "min.abs.corr"] else NA_real_,
        mean_abs_corr = if (!is.null(purity)) purity[i, "mean.abs.corr"] else NA_real_,
        median_abs_corr = if (!is.null(purity)) purity[i, "median.abs.corr"] else NA_real_,
        stringsAsFactors = FALSE
      )
    }
  }
}
credible <- if (length(credible_rows)) do.call(rbind, credible_rows) else data.frame(
  credible_set = character(), rsid = character(), pip = numeric(),
  min_abs_corr = numeric(), mean_abs_corr = numeric(), median_abs_corr = numeric()
)
write.table(
  credible,
  file.path(output_dir, "credible_sets.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

diagnostics <- data.frame(
  metric = c(
    "susieR_version", "variants", "gwas_n", "ld_reference_n",
    "max_causal", "converged", "iterations", "credible_sets",
    "external_ld_finite_correction_supported", "rss_mismatch_s", "rss_mismatch_status",
    "causal_limit_review", "boundary_review", "max_iterations", "restart_rds"
  ),
  value = c(
    as.character(packageVersion("susieR")), p, sample_size,
    Sys.getenv("LD_REFERENCE_N", "24986"), max_causal,
    fit$converged, fit$niter, length(fit$sets$cs),
    "R_finite" %in% names(formals(susieR::susie_rss)), mismatch_s, mismatch_status,
    length(fit$sets$cs) >= max_causal,
    any(fit$pip >= 0.1 & (dat$position < min(dat$position) + 100000 |
                           dat$position > max(dat$position) - 100000)),
    fit_args$max_iter, restart_path
  ),
  stringsAsFactors = FALSE
)
write.table(
  diagnostics,
  file.path(output_dir, "diagnostics.tsv"),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
