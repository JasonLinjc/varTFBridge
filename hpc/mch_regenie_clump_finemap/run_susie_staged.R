#!/usr/bin/env Rscript
# Opt-in runner: never modifies the frozen workflow or existing results.

positive_integer <- function(name, default) {
  value <- suppressWarnings(as.integer(Sys.getenv(name, default)))
  if (length(value) != 1 || is.na(value) || value < 1) stop(name, " must be positive")
  value
}

atomic_rds <- function(object, path) {
  temporary <- paste0(path, ".tmp")
  saveRDS(object, temporary, compress = FALSE)
  if (!file.rename(temporary, path)) stop("Cannot install checkpoint: ", path)
}

staged_fit <- function(fit_args, output_dir, context,
                       fit_function = susieR::susie_rss) {
  stage_iterations <- positive_integer("SUSIE_STAGE_ITER", "100")
  max_stages <- positive_integer("SUSIE_MAX_STAGES", "10")
  fit_args$refine <- FALSE
  fit_args$verbose <- TRUE
  fit_args$max_iter <- stage_iterations
  previous <- NULL
  restart <- Sys.getenv("SUSIE_STAGE_RESTART", "")
  if (nzchar(restart)) {
    saved <- readRDS(restart)
    if (!identical(saved$context, context)) stop("Checkpoint inputs/settings differ")
    if (!saved$status %in% c("not_converged", "converged_unrefined")) {
      stop("Checkpoint failed diagnostics; review before restarting")
    }
    previous <- saved$fit
    fit_args$s_init <- previous
  }
  checkpoint_dir <- file.path(output_dir, "stages")
  dir.create(checkpoint_dir)
  records <- list()
  for (stage in seq_len(max_stages)) {
    cat(format(Sys.time()), "START stage", stage, "iteration cap", stage_iterations, "\n")
    flush.console()
    started <- proc.time()[[3]]
    fit <- do.call(fit_function, fit_args)
    valid <- length(fit$pip) == ncol(fit$alpha) &&
      all(is.finite(fit$pip)) && all(fit$pip >= 0 & fit$pip <= 1) &&
      length(fit$elbo) > 0 && all(is.finite(fit$elbo))
    elbo <- tail(fit$elbo, 1)
    previous_elbo <- if (is.null(previous)) NA_real_ else tail(previous$elbo, 1)
    decreased <- any(diff(fit$elbo) < -1e-6) ||
      (!is.na(previous_elbo) && is.finite(elbo) && elbo < previous_elbo - 1e-6)
    safe_convergence <- valid && !decreased && isTRUE(fit$converged)
    status <- if (!valid || decreased) "needs_review" else if (safe_convergence) {
      "converged_unrefined"
    } else "not_converged"
    checkpoint <- file.path(checkpoint_dir, sprintf("stage_%03d.rds", stage))
    # Save every returned fit, including suspect fits; never silently reuse them.
    atomic_rds(list(fit = fit, context = context, status = status), checkpoint)
    if (valid) write.table(data.frame(index = seq_along(fit$pip), pip = fit$pip),
      sub("rds$", "pip.tsv", checkpoint), sep = "\t", row.names = FALSE, quote = FALSE)
    records[[stage]] <- data.frame(stage = stage, iterations = fit$niter,
      seconds = proc.time()[[3]] - started, elbo = elbo,
      elbo_change = elbo - previous_elbo,
      max_pip_change = if (is.null(previous)) NA_real_ else max(abs(fit$pip - previous$pip)),
      converged = isTRUE(fit$converged), status = status, checkpoint = checkpoint)
    write.table(do.call(rbind, records), file.path(output_dir, "stage_diagnostics.tsv"),
      sep = "\t", row.names = FALSE, quote = FALSE)
    cat(format(Sys.time()), "END stage", stage, status, "ELBO", elbo, "\n")
    flush.console()
    if (!valid || decreased) stop("Fit diagnostics require review; checkpoint preserved")
    if (safe_convergence) break
    previous <- fit
    fit_args$s_init <- fit
  }
  writeLines(if (isTRUE(fit$converged)) "converged_unrefined; scientific QC still required" else
    "iteration_budget_exhausted; NOT converged", file.path(output_dir, "staged_status.txt"))
  fit
}

main <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 4) stop("Usage: run_susie_staged.R TEMPLATE_R SUMMARY_TSV LD_FILE NEW_OUTPUT_DIR")
  template <- normalizePath(args[[1]], mustWork = TRUE)
  summary <- normalizePath(args[[2]], mustWork = TRUE)
  ld <- normalizePath(args[[3]], mustWork = TRUE)
  out <- args[[4]]
  if (file.exists(out)) stop("Use a NEW output directory; existing outputs are protected")
  if (nzchar(Sys.getenv("SUSIE_RESTART_RDS", ""))) stop("Use SUSIE_STAGE_RESTART instead")
  if (as.character(utils::packageVersion("susieR")) != "0.14.2") stop("Validate this runner for the installed susieR version first")
  text <- readLines(template)
  replace_line <- function(old, new) {
    where <- which(text == old)
    if (length(where) != 1) stop("Unexpected template; missing/duplicate line: ", old)
    text[where] <<- new
  }
  replace_line("args <- commandArgs(trailingOnly = TRUE)", "args <- staged_args")
  replace_line("  refine = TRUE,", "  refine = FALSE,")
  replace_line("  verbose = FALSE", "  verbose = TRUE")
  replace_line("  max_iter = as.integer(Sys.getenv(\"SUSIE_MAX_ITER\", \"1000\")),",
    "  max_iter = positive_integer(\"SUSIE_STAGE_ITER\", \"100\"),")
  replace_line("fit <- do.call(susieR::susie_rss, fit_args)",
    "fit <- staged_fit(fit_args, output_dir, staged_context)")
  # Both the ordinary template and the oversized template are supported.
  text[text == "p <- nrow(dat)"] <- "p <- as.double(nrow(dat))"
  info <- file.info(ld)
  context <- list(summary_md5 = unname(tools::md5sum(summary)), ld = ld,
    ld_size = info$size, ld_mtime = as.numeric(info$mtime),
    template_md5 = unname(tools::md5sum(template)), susie_version = "0.14.2",
    max_causal = Sys.getenv("MAX_CAUSAL", "10"),
    ld_reference_n = Sys.getenv("LD_REFERENCE_N", "24986"),
    seed = Sys.getenv("SUSIE_SEED", "20260915"), refine = FALSE)
  dir.create(out, recursive = TRUE)
  writeLines(text, file.path(out, "effective_run_susie.R"))
  atomic_rds(context, file.path(out, "input_context.rds"))
  log <- file(file.path(out, "progress.log"), open = "wt")
  sink(log, split = TRUE)
  sink(log, type = "message")
  on.exit({sink(type = "message"); sink(); close(log)}, add = TRUE)
  env <- new.env(parent = environment())
  env$staged_args <- c(summary, ld, out)
  env$staged_context <- context
  eval(parse(text = text), envir = env)
}

if (sys.nframe() == 0) main()
