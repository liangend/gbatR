#' Run the full GBAT trans-eQTL discovery pipeline
#'
#' Starting from a normalized expression matrix, estimates surrogate variables,
#' computes cis-genetic predictors, tests trans associations, and aggregates
#' inter-chromosomal p-values. FDR and hit extraction are separate steps.
#'
#' @param expr Pre-normalized numeric expression matrix (samples x genes).
#'   Row names must be individual IDs and column names must be gene IDs.
#' @param gene_info Data frame of gene annotations. Must contain columns for
#'   chromosome (`"chr"`), TSS position (`"start"`), and gene ID (specified
#'   by `gene_col`). Chromosome values must be in `"chr1"` format.
#' @param covariates Numeric matrix of additional covariates (samples x C),
#'   e.g. genotype PCs, with individual IDs as row names. Pass `NULL` if none.
#' @param genotype_dir Path to the directory containing PLINK bfiles.
#' @param output_dir Directory where intermediate and final results are
#'   written. Created if it does not exist.
#' @param gene_col Name of the gene ID column in `gene_info` (default
#'   `"gene"`). Column values must match column names of `expr`.
#' @param bfile_pattern Glob-style template for the PLINK bfile prefix
#'   within `genotype_dir`. Use `{chr}` as a placeholder for the chromosome.
#'   Default `"chr{chr}_QCed"`. See [run_cvblup()] for examples.
#' @param plink_path Path to PLINK 1.9 executable (default `"plink"`).
#' @param plink_samples Path to a PLINK `--keep` file (FID IID, no header).
#'   If `NULL`, all samples in the bfile are used.
#' @param num_sv Number of SVs to estimate and use (default 20).
#' @param cis_window Cis window around TSS in bp (default 100000).
#' @param chromosomes Integer vector of chromosomes to analyse (default 1:22).
#' @param pseudogenes Optional character vector of gene IDs to exclude.
#' @param verbose Print progress messages (default TRUE).
#' @param return_beta Save beta matrices alongside p-value matrices (default TRUE).
#'
#' @return A list with:
#'   \item{expr}{Expression matrix used (samples x genes).}
#'   \item{gene_info}{Gene annotation.}
#'   \item{svs}{Surrogate variable matrix.}
#'   \item{blup_results}{List of BLUP outputs, one entry per chromosome.}
#'
#' @export
run_gbat <- function(expr,
                     gene_info,
                     covariates      = NULL,
                     genotype_dir,
                     output_dir,
                     gene_col        = "gene",
                     bfile_pattern   = "chr{chr}_QCed",
                     plink_path      = "plink",
                     plink_samples   = NULL,
                     num_sv          = 20,
                     cis_window      = 1e5,
                     chromosomes     = 1:22,
                     pseudogenes     = NULL,
                     verbose         = TRUE,
                     return_beta     = TRUE) {

  if (!is.logical(return_beta) || length(return_beta) != 1L || is.na(return_beta)) {
    stop("return_beta must be TRUE or FALSE.")
  }

  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

  if (!is.matrix(expr) || !is.numeric(expr) ||
      any(!is.finite(expr)) || nrow(expr) < 2L || ncol(expr) < 2L) {
    stop("expr must be a finite, pre-normalized numeric matrix with samples ",
         "in rows and genes in columns.")
  }
  if (is.null(rownames(expr)) || is.null(colnames(expr)) ||
      anyNA(rownames(expr)) || anyNA(colnames(expr)) ||
      any(!nzchar(rownames(expr))) || any(!nzchar(colnames(expr))) ||
      anyDuplicated(rownames(expr)) || anyDuplicated(colnames(expr))) {
    stop("expr must have unique, non-empty individual and gene IDs.")
  }

  covariates <- .align_covariates(covariates, expr)

  # ---- Step 2: Surrogate variable analysis ---------------------------------
  sva_file <- file.path(output_dir, "sva.txt")
  if (verbose) message("[GBAT] Step 2: Computing surrogate variables...")
  svs <- compute_svs(expr, num_sv = num_sv)
  utils::write.table(svs, sva_file, quote = FALSE, row.names = FALSE)

  # ---- Steps 3–5: Per-chromosome processing --------------------------------
  blup_all     <- list()
  pearsonr_all <- list()
  pval_all     <- list()
  h2g_all      <- list()

  for (chr in chromosomes) {
    chr_str <- as.character(chr)
    if (verbose) message("[GBAT] Chr ", chr, ": cvBLUP + trans p-values...")

    # Check bfile exists before running
    pattern_resolved <- gsub("{chr}", chr_str, bfile_pattern, fixed = TRUE)
    bim_check <- Sys.glob(file.path(genotype_dir,
                                    paste0(pattern_resolved, ".bim")))
    if (length(bim_check) == 0) {
      if (verbose) message("  Skipping chr", chr, ": no bfile matching '",
                           pattern_resolved, "' found.")
      next
    }

    blup_out <- run_cvblup(
      chr           = chr,
      gene_pos      = gene_info,
      genotype_dir  = genotype_dir,
      expr          = expr,
      gene_col      = gene_col,
      bfile_pattern = bfile_pattern,
      svs           = svs,
      covariates    = covariates,
      plink_path    = plink_path,
      plink_samples = plink_samples,
      work_dir      = output_dir,
      cis_window    = cis_window
    )

    if (is.null(blup_out$blup) || ncol(blup_out$blup) == 0) {
      if (verbose) message("  Chr ", chr, ": no genes with valid BLUPs — ",
                           "check that cis-SNPs exist within +/-", cis_window,
                           " bp of each gene's TSS and that sample IDs match.")
      blup_all[[chr_str]]     <- NULL
      pearsonr_all[[chr_str]] <- NULL
      pval_all[[chr_str]]     <- NULL
      h2g_all[[chr_str]]      <- blup_out$h2g
      next
    }
    if (verbose) message("  Chr ", chr, ": BLUPs computed for ",
                         ncol(blup_out$blup), " genes.")

    utils::write.table(blup_out$h2g,
                       file.path(output_dir, paste0("chr", chr, "_h2g.txt")),
                       col.names = TRUE, row.names = FALSE,
                       sep = "\t", quote = FALSE)

    pr <- compute_pearson_r(blup_out$blup, expr)
    n_pass_pr <- sum(pr$pearsonR > 0.1, na.rm = TRUE)
    if (verbose) message("  Chr ", chr, ": ", n_pass_pr, " / ",
                         nrow(pr), " genes pass pearsonR > 0.1 threshold.")
    if (n_pass_pr == 0) {
      if (verbose) message("  Chr ", chr, ": skipping trans p-values — ",
                           "no genes with sufficient cis-genetic signal ",
                           "(pearsonR > 0.1). Consider whether h2g is ",
                           "estimable with the current sample size and ",
                           "cis-window.")
      utils::write.table(pr,
                         file.path(output_dir, paste0("pearsonR_chr", chr, ".txt")),
                         row.names = FALSE, quote = FALSE, sep = "\t")
      blup_all[[chr_str]]     <- blup_out$blup
      pearsonr_all[[chr_str]] <- pr
      pval_all[[chr_str]]     <- NULL
      h2g_all[[chr_str]]      <- blup_out$h2g
      next
    }
    utils::write.table(pr,
                       file.path(output_dir, paste0("pearsonR_chr", chr, ".txt")),
                       row.names = FALSE, quote = FALSE, sep = "\t")

    trans <- compute_trans_pvals(expr, blup_out$blup, pr, num_sv = num_sv,
                                 covariates = covariates, return_beta = return_beta)
    pvals <- if (return_beta) trans$pvalues else trans
    if (ncol(pvals) == 0) {
      if (verbose) message("  Chr ", chr, ": trans p-value computation ",
                           "produced no results — SmartSVA may have failed ",
                           "for all genes. Check that num_sv (", num_sv,
                           ") is appropriate for the number of genes (",
                           ncol(expr), ").")
      blup_all[[chr_str]]     <- blup_out$blup
      pearsonr_all[[chr_str]] <- pr
      pval_all[[chr_str]]     <- NULL
      h2g_all[[chr_str]]      <- blup_out$h2g
      next
    }
    utils::write.table(pvals,
                       file.path(output_dir, paste0("cor_chr", chr, ".txt")),
                       row.names = TRUE, col.names = colnames(pvals))

    if (return_beta) {
      utils::write.table(trans$beta,
                         file.path(output_dir, paste0("beta_chr", chr, ".txt")),
                         row.names = TRUE, col.names = colnames(trans$beta))
    }

    blup_all[[chr_str]]     <- blup_out$blup
    pearsonr_all[[chr_str]] <- pr
    pval_all[[chr_str]]     <- pvals
    h2g_all[[chr_str]]      <- blup_out$h2g

    chr_allp <- aggregate_pvals(
      list(pvals), list(blup_out$h2g), gene_info, chr,
      gene_col = gene_col
    )
    if (length(chr_allp) == 0) {
      if (verbose) message("  Chr ", chr, ": no inter-chromosomal p-values ",
                           "after filtering — check that gene_info contains ",
                           "genes on chromosomes other than chr", chr, " and ",
                           "that gene IDs in gene_info match rownames(expr).")
    } else {
      if (verbose) message("  Chr ", chr, ": ", length(chr_allp),
                           " inter-chromosomal p-values aggregated.")
    }
    utils::write.table(
      chr_allp,
      file.path(output_dir,
                paste0("chr", chr, "_allp_h2g_filtered_interchrom.txt")),
      quote = FALSE, row.names = FALSE, col.names = FALSE
    )
  }

  list(
    expr         = expr,
    gene_info    = gene_info,
    svs          = svs,
    blup_results = blup_all
  )
}
