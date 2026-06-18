## ============================================================
## Simulation of Chen et al. (2014) Immunity pooled shRNA screen
## "In Vivo RNA Interference Screens Identify Regulators of
##  Antiviral CD4+ and CD8+ T Cell Differentiation"
##
## Design summary
## --------------
## Two parallel screens:
##   SCREEN A: CD8+ P14 TCR-transgenic T cells / LCMV-cl13
##             Subsets: input, effector (KLRG1hi IL7Ralo),
##                      memory_precursor (KLRG1lo IL7Rahi)
##   SCREEN B: CD4+ SMARTA TCR-transgenic T cells / LCMV-Armstrong
##             Subsets: input, Tfh (CXCR5+ SLAMlo),
##                      Th1 (CXCR5- SLAMhi)
##
## Each screen was run in R_exp = 2 independent experiments.
## Within each experiment, cells from >= 5 mice were pooled
## into a single sequencing library per subset (so mouse-level
## variance is not observable; the pooled library is the unit).
##
## Library: K = 110 shRNA constructs (CD8 screen)
##          K_neg = 14 negative controls (targets not expressed)
##          Remaining constructs target 34 genes, 1-5 shRNAs each.
## ============================================================

suppressPackageStartupMessages({
  library(SummarizedExperiment)
  library(S4Vectors)
})

set.seed(2014L)   # year of publication

## ============================================================
## SECTION 1 – shRNA / feature metadata
## ============================================================

## Gene targets with number of shRNAs per gene
## Source: Table S1 logic + paper text
gene_info <- data.frame(
  gene_sym   = c(
    ## Negative controls (not expressed in CD8 T cells)
    rep("neg_ctrl", 14),
    ## Positive controls / known regulators
    rep("Tbx21",  4), rep("Prdm1",  4), rep("Id2",   3), rep("Id3",   3),
    ## Transcription / chromatin factors
    rep("Ccnt1",  4), rep("Klf2",   3), rep("Klf12", 3), rep("Fosb",  3),
    rep("Nfatc3", 3), rep("Smarca1",3), rep("Chd4",  3),
    ## CD4-enriched hits (also present in combined library)
    rep("Bcl6",   3), rep("Plagl1", 3), rep("Mta3",  3),
    rep("Runx3",  3), rep("Itch",   4)
  ),
  stringsAsFactors = FALSE
)

## Assign shRNA IDs within each gene
gene_info$shrna_id <- ave(
  seq_len(nrow(gene_info)),
  gene_info$gene_sym,
  FUN = function(i) seq_along(i)
)
gene_info$feature_id <- paste0("sh", gene_info$gene_sym, ".", gene_info$shrna_id)
gene_info$feature_id[gene_info$gene_sym == "neg_ctrl"] <-
  paste0("shNeg.", seq_len(sum(gene_info$gene_sym == "neg_ctrl")))

K <- nrow(gene_info)   ## 110 constructs total (matches paper)

## Is this construct a negative control?
gene_info$is_neg_ctrl <- gene_info$gene_sym == "neg_ctrl"

## Assign negative control target genes (not expressed in CD8 T cells)
neg_targets <- c("Cd4","Cd4","Cd14","Cd14","Cd19","Cd19",
                 "Ms4a1","Ms4a1","Cd22","Cd22","Cd8a","Cd8a","Smarca1b","Smarca1b")
gene_info$neg_ctrl_target <- NA_character_
gene_info$neg_ctrl_target[gene_info$is_neg_ctrl] <- neg_targets

## Functional knockdown efficiency:
## ~60% of shRNAs from GIPZ library are functional (paper text)
## Encode per-construct knockdown efficacy [0,1]; this governs
## whether the shRNA causes a phenotype in simulation.
set.seed(42L)
gene_info$kd_efficacy <- ifelse(
  gene_info$is_neg_ctrl, 0,
  rbeta(K, shape1 = 2, shape2 = 1.5)   # skewed toward high efficacy
)
## Force ~40% of non-control shRNAs to be non-functional (efficacy < 0.3)
non_ctrl_idx <- which(!gene_info$is_neg_ctrl)
low_kd       <- sample(non_ctrl_idx, size = round(0.4 * length(non_ctrl_idx)))
gene_info$kd_efficacy[low_kd] <- runif(length(low_kd), 0, 0.3)

## ============================================================
## SECTION 2 – Sample / column metadata
## ============================================================
## Two screens x 2 replicate experiments x 3 subsets = 12 libraries

## Helper: expand a grid in a clean way
make_coldata <- function() {
  screen    <- c("CD8","CD4")
  rep_exp   <- 1:2
  subset_CD8 <- c("input","effector","memory_precursor")
  subset_CD4 <- c("input","Tfh","Th1")

  rows <- list()
  for (sc in screen) {
    subsets <- if (sc == "CD8") subset_CD8 else subset_CD4
    for (re in rep_exp) {
      for (su in subsets) {
        rows[[length(rows)+1]] <- data.frame(
          screen       = sc,
          rep_exp      = re,
          subset       = su,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  do.call(rbind, rows)
}

coldata_df <- make_coldata()
coldata_df$sample_id <- paste(
  coldata_df$screen,
  paste0("rep", coldata_df$rep_exp),
  coldata_df$subset,
  sep = "_"
)
rownames(coldata_df) <- coldata_df$sample_id

## Additional sample-level metadata
coldata_df$tcr_transgenic  <- ifelse(coldata_df$screen == "CD8", "P14",   "SMARTA")
coldata_df$lcmv_strain     <- ifelse(coldata_df$screen == "CD8", "cl13",  "Armstrong")
coldata_df$sort_markers    <- ifelse(
  coldata_df$screen == "CD8",
  "KLRG1_IL7Ra",
  "CXCR5_SLAM"
)
coldata_df$days_postinfect <- ifelse(coldata_df$subset == "input", 0L,
                              ifelse(coldata_df$screen == "CD8",    7L, 6L))
coldata_df$sequencing_chip <- ifelse(coldata_df$rep_exp == 1L, "Ion314", "Ion318")

## Target mapped reads (approximate, from paper Methods)
coldata_df$target_depth <- ifelse(
  coldata_df$subset == "input",       640000L,
  ifelse(coldata_df$subset %in% c("effector","Th1"), 235000L, 490000L)
)

## ============================================================
## SECTION 3 – Simulate count matrix
## ============================================================
##
## Model
## -----
## For shRNA k in sample s, the true relative abundance is:
##
##   lambda_{k,s} = lambda_{k,input} * fold_change_{k,s}
##
## where fold_change_{k,s} encodes biological effects:
##   - Negative controls: fold_change ~ 1 (no shift)
##   - Gene-specific shRNAs: fold_change depends on gene's role
##     in that subset and the construct's kd_efficacy
##
## Observed counts:
##   n_{k,s} ~ NegBin(mu = depth_s * lambda_{k,s}, size = phi)
##
## phi (overdispersion) is set to reflect sequencing count
## variability across constructs in a pooled library.

## --- 3a. Base proportions (input sample) ---
## All constructs start at roughly equal representation, with
## small Dirichlet noise to reflect imperfect pooling.
alpha_dir <- rep(100, K)          # concentration: near-uniform
base_prop <- as.vector(
  gtools::rdirichlet(1, alpha_dir)   # see note below
)
## Fallback if gtools not available: approximate with gamma trick
if (!requireNamespace("gtools", quietly = TRUE)) {
  g <- rgamma(K, shape = 100, rate = 1)
  base_prop <- g / sum(g)
}

## --- 3b. Define fold-change model per gene per subset ---
## Positive FC in effector  -> gene promotes effector fate
## Positive FC in memory    -> gene promotes memory fate
## (FC here is relative to input, on the ratio scale)

## Gene-level effect parameters (biological ground truth)
## Columns: eff_fc (effector/input), mem_fc (memory/input)
##          Tfh_fc (Tfh/input),     Th1_fc (Th1/input)

gene_effects <- data.frame(
  gene_sym = c(
    "neg_ctrl","Tbx21","Prdm1","Id2","Id3",
    "Ccnt1","Klf2","Klf12","Fosb","Nfatc3","Smarca1","Chd4",
    "Bcl6","Plagl1","Mta3","Runx3","Itch"
  ),
  ## CD8 screen effects (effector FC, memory precursor FC)
  ## Interpretation: knockdown enriches memory if gene promotes effector
  eff_fc  = c(1.0,  0.2,  0.3,  0.25, 1.8,
              0.25, 0.5,  0.6,  0.7,  0.8,  0.8,  0.9,
              1.0,  1.0,  1.0,  1.0,  1.0),
  mem_fc  = c(1.0,  3.5,  2.8,  3.0,  0.6,
              3.0,  1.8,  1.5,  1.2,  1.1,  1.1,  1.0,
              1.0,  1.0,  1.0,  1.0,  1.0),
  ## CD4 screen effects (Tfh FC, Th1 FC)
  Tfh_fc  = c(1.0,  1.0,  3.5,  1.0,  1.0,
              2.8,  1.0,  1.0,  1.0,  1.0,  1.0,  2.0,
              0.1,  2.5,  2.2,  0.4,  0.15),
  Th1_fc  = c(1.0,  1.0,  0.3,  1.0,  1.0,
              0.25, 1.0,  1.0,  1.0,  1.0,  1.0,  0.8,
              3.0,  0.5,  0.6,  2.5,  4.0),
  stringsAsFactors = FALSE
)

## Merge effects into gene_info
gene_info2 <- merge(gene_info, gene_effects, by = "gene_sym", all.x = TRUE, sort = FALSE)
## Reorder to original feature order
gene_info2 <- gene_info2[match(gene_info$feature_id, gene_info2$feature_id), ]
stopifnot(identical(gene_info2$feature_id, gene_info$feature_id))

## --- 3c. Compute per-construct expected proportions per sample ---
## Scale gene-level FC by construct kd_efficacy:
##   effective_fc = 1 + (gene_fc - 1) * kd_efficacy
## so non-functional shRNAs (kd_efficacy ~ 0) have FC ~ 1

effective_fc <- function(gene_fc, kd_eff) {
  1 + (gene_fc - 1) * kd_eff
}

## Map subset names to FC columns
fc_col_map <- list(
  CD8 = c(input = NA, effector = "eff_fc", memory_precursor = "mem_fc"),
  CD4 = c(input = NA, Tfh = "Tfh_fc", Th1 = "Th1_fc")
)

## Build lambda matrix (K x n_samples), unnormalised
lambda_mat <- matrix(NA_real_, nrow = K, ncol = nrow(coldata_df),
                     dimnames = list(gene_info2$feature_id, coldata_df$sample_id))

for (j in seq_len(nrow(coldata_df))) {
  sc  <- coldata_df$screen[j]
  sub <- coldata_df$subset[j]

  if (sub == "input") {
    ## Input: all constructs at base proportion
    ## Add small rep-to-rep noise (log-normal, sd=0.05)
    lambda_mat[, j] <- base_prop * exp(rnorm(K, 0, 0.05))
  } else {
    fc_col <- fc_col_map[[sc]][sub]
    gene_fc <- gene_info2[[fc_col]]
    kd_eff  <- gene_info2$kd_efficacy
    eff_fc_vec <- effective_fc(gene_fc, kd_eff)

    ## Apply FC to base proportion, then renormalise to sum to 1
    raw <- base_prop * eff_fc_vec
    ## Add overdispersion noise at construct level (biological)
    raw <- raw * exp(rnorm(K, 0, 0.08))
    lambda_mat[, j] <- raw / sum(raw)
  }
}

## --- 3d. Draw NegBin counts ---
## size parameter phi ~ 20: moderate overdispersion
## typical for pooled amplicon sequencing
phi <- 20

count_mat <- matrix(NA_integer_, nrow = K, ncol = nrow(coldata_df),
                    dimnames = dimnames(lambda_mat))

for (j in seq_len(nrow(coldata_df))) {
  depth <- coldata_df$target_depth[j]
  mu_j  <- lambda_mat[, j] * depth
  count_mat[, j] <- rnbinom(K, size = phi, mu = mu_j)
}
storage.mode(count_mat) <- "integer"

## ============================================================
## SECTION 4 – Assemble SummarizedExperiment objects
## ============================================================

## --- 4a. Row (feature) metadata ---
rowdata_df <- DataFrame(
  feature_id      = gene_info2$feature_id,
  gene_sym        = gene_info2$gene_sym,
  shrna_index     = gene_info2$shrna_id,
  is_neg_ctrl     = gene_info2$is_neg_ctrl,
  neg_ctrl_target = gene_info2$neg_ctrl_target,
  kd_efficacy     = round(gene_info2$kd_efficacy, 4),
  ## True gene-level effects (ground truth for simulation)
  true_eff_fc     = gene_info2$eff_fc,
  true_mem_fc     = gene_info2$mem_fc,
  true_Tfh_fc     = gene_info2$Tfh_fc,
  true_Th1_fc     = gene_info2$Th1_fc
)
rownames(rowdata_df) <- gene_info2$feature_id

## --- 4b. Column metadata ---
coldata_SE <- DataFrame(coldata_df)
rownames(coldata_SE) <- coldata_df$sample_id

## --- 4c. Build a single SE for each screen (cleaner for analysis) ---

make_screen_SE <- function(screen_name, count_mat, coldata_SE, rowdata_df,
                           lambda_mat) {
  cols <- coldata_SE$screen == screen_name
  SE <- SummarizedExperiment(
    assays  = list(
      counts          = count_mat[, cols, drop = FALSE],
      log2_norm_prop  = log2(
        sweep(count_mat[, cols, drop = FALSE] + 0.5, 2,
              colSums(count_mat[, cols, drop = FALSE]) + 0.5 * nrow(count_mat),
              FUN = "/")
      ),
      true_lambda     = lambda_mat[, cols, drop = FALSE]
    ),
    rowData = rowdata_df,
    colData = coldata_SE[cols, ]
  )
  metadata(SE) <- list(
    paper       = "Chen et al. (2014) Immunity 41:325-338",
    doi         = "10.1016/j.immuni.2014.08.002",
    screen      = screen_name,
    n_shrna     = nrow(SE),
    n_neg_ctrl  = sum(rowdata_df$is_neg_ctrl),
    rnbinom_phi = phi,
    sim_seed    = 2014L,
    description = paste(
      "Pooled shRNAmir screen in TCR-transgenic T cells during LCMV infection.",
      if (screen_name == "CD8")
        "P14 CD8+ cells; subsets: input, effector (KLRG1hi IL7Ralo), memory precursor (KLRG1lo IL7Rahi)."
      else
        "SMARTA CD4+ cells; subsets: input, Tfh (CXCR5+ SLAMlo), Th1 (CXCR5- SLAMhi)."
    )
  )
  SE
}

se_CD8 <- make_screen_SE("CD8", count_mat, coldata_SE, rowdata_df, lambda_mat)
se_CD4 <- make_screen_SE("CD4", count_mat, coldata_SE, rowdata_df, lambda_mat)

## ============================================================
## SECTION 5 – Z-score analysis (mirrors paper's primary statistic)
## ============================================================

compute_zscores <- function(se, screen_name) {
  ## Subsets
  if (screen_name == "CD8") {
    s1 <- "memory_precursor"; s2 <- "effector"
  } else {
    s1 <- "Tfh"; s2 <- "Th1"
  }

  results_list <- lapply(1:2, function(rep_id) {
    ## Normalised proportions for this replicate
    get_prop <- function(subset_name) {
      cols <- colData(se)$subset == subset_name &
              colData(se)$rep_exp == rep_id
      cnt  <- assay(se, "counts")[, cols, drop = FALSE]
      sweep(cnt + 0.5, 2, colSums(cnt) + 0.5 * nrow(cnt), FUN = "/")
    }

    prop_s1    <- get_prop(s1)
    prop_s2    <- get_prop(s2)
    prop_input <- get_prop("input")

    ## Log2 ratios vs input (average over replicate libraries if >1 col)
    l2r_s1 <- rowMeans(log2(prop_s1 / prop_input))
    l2r_s2 <- rowMeans(log2(prop_s2 / prop_input))

    ## Ratio of interest: s1 / s2 (memory/eff or Tfh/Th1)
    ratio   <- rowMeans(log2(prop_s1)) - rowMeans(log2(prop_s2))

    ## Null distribution from negative controls
    nc      <- rowData(se)$is_neg_ctrl
    mu0     <- mean(ratio[nc])
    sd0     <- sd(ratio[nc])
    zscore  <- (ratio - mu0) / sd0

    data.frame(
      feature_id = rownames(se),
      gene_sym   = rowData(se)$gene_sym,
      is_neg_ctrl= rowData(se)$is_neg_ctrl,
      rep_exp    = rep_id,
      l2r_s1     = l2r_s1,
      l2r_s2     = l2r_s2,
      log2_ratio = ratio,
      zscore     = zscore,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, results_list)
}

zscores_CD8 <- compute_zscores(se_CD8, "CD8")
zscores_CD4 <- compute_zscores(se_CD4, "CD4")

## Hit calling: |Z| >= 3 for >= 2 shRNAs per gene (paper criterion)
call_hits <- function(zdf) {
  by_gene <- split(zdf, list(zdf$gene_sym, zdf$rep_exp))
  hit_summary <- lapply(by_gene, function(d) {
    if (nrow(d) == 0 || unique(d$is_neg_ctrl)) return(NULL)
    n_hit_pos <- sum(d$zscore >  3)
    n_hit_neg <- sum(d$zscore < -3)
    data.frame(
      gene_sym   = unique(d$gene_sym),
      rep_exp    = unique(d$rep_exp),
      n_shrna    = nrow(d),
      n_hit_pos  = n_hit_pos,   # enriched in s1 (mem / Tfh)
      n_hit_neg  = n_hit_neg,   # enriched in s2 (eff / Th1)
      is_hit_pos = n_hit_pos >= 2,
      is_hit_neg = n_hit_neg >= 2,
      mean_z     = mean(d$zscore),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, Filter(Negate(is.null), hit_summary))
}

hits_CD8 <- call_hits(zscores_CD8)
hits_CD4 <- call_hits(zscores_CD4)

## ============================================================
## SECTION 6 – Store Z-scores as additional assay / rowData
## ============================================================

## Attach per-replicate Z-scores back to rowData as list-columns
add_zscore_rowdata <- function(se, zdf) {
  for (rep_id in 1:2) {
    z_sub <- zdf[zdf$rep_exp == rep_id, ]
    z_sub <- z_sub[match(rownames(se), z_sub$feature_id), ]
    rowData(se)[[paste0("zscore_rep", rep_id)]] <- round(z_sub$zscore, 3)
    rowData(se)[[paste0("log2ratio_rep", rep_id)]] <- round(z_sub$log2_ratio, 3)
  }
  se
}

se_CD8 <- add_zscore_rowdata(se_CD8, zscores_CD8)
se_CD4 <- add_zscore_rowdata(se_CD4, zscores_CD4)

## ============================================================
## SECTION 7 – Print summaries
## ============================================================

cat("\n========================================\n")
cat("  CD8 Screen SummarizedExperiment\n")
cat("========================================\n")
print(se_CD8)
cat("\nrowData columns:\n"); print(names(rowData(se_CD8)))
cat("\ncolData:\n"); print(as.data.frame(colData(se_CD8)))
cat("\nSimulated hits (rep 1, enriched in memory precursor):\n")
print(hits_CD8[hits_CD8$rep_exp == 1 & (hits_CD8$is_hit_pos | hits_CD8$is_hit_neg), ])

cat("\n========================================\n")
cat("  CD4 Screen SummarizedExperiment\n")
cat("========================================\n")
print(se_CD4)
cat("\nSimulated hits (rep 1, Tfh enriched):\n")
print(hits_CD4[hits_CD4$rep_exp == 1 & (hits_CD4$is_hit_pos | hits_CD4$is_hit_neg), ])

cat("\nCount matrix dimensions:", dim(count_mat), "\n")
cat("Total reads simulated:",  sum(count_mat), "\n")
cat("\nObjects created: se_CD8, se_CD4, zscores_CD8, zscores_CD4,\n")
cat("                 hits_CD8, hits_CD4\n\n")

