## ============================================================
## CODEBOOK: chen2014_simulation.R
## Simulation of Chen et al. (2014) Immunity 41:325-338
## ============================================================
##
## Two SummarizedExperiment objects are produced:
##   se_CD8  -- CD8+ P14 T cell screen
##   se_CD4  -- CD4+ SMARTA T cell screen
##
## Both share the same feature (row) set of K = 110 shRNA constructs.
## Columns differ by screen-specific cell subsets.
##
## ============================================================
## A. rowData(se)  -- one row per shRNA construct (K = 110)
## ============================================================

ROWDATA_CODEBOOK <- "
Column             Type      Description
------             ----      -----------
feature_id         chr   Unique construct ID: 'sh<gene>.<index>'
                          e.g. shTbx21.2, shNeg.3
                          Indexes are 1-based within each gene.

gene_sym           chr   HGNC/MGI gene symbol of the intended
                          knockdown target.  'neg_ctrl' for all
                          negative control constructs.

shrna_index        int   Integer index (1..n) of this shRNA within
                          its gene group. Constructs targeting the
                          same gene differ in seed sequence and
                          may differ in knockdown efficacy.

is_neg_ctrl        lgl   TRUE if construct is a negative control
                          (targets a gene not expressed in the
                          relevant T cell type by RNA-seq).

neg_ctrl_target    chr   For neg_ctrl rows: the actual gene targeted
                          (Cd4, Cd14, Cd19, Ms4a1/CD20, Cd22, Cd8a,
                          Smarca1b). NA for non-controls.
                          These genes were confirmed absent from
                          CD8+ or CD4+ T cells by RNA-seq.

kd_efficacy        dbl   Simulated per-construct knockdown efficacy
                          in [0, 1].  Drawn from Beta(2, 1.5) for
                          non-controls; ~40% set to Uniform(0, 0.3)
                          to reflect the ~60% functional rate
                          reported for the GIPZ library.
                          Negative controls fixed at 0.
                          The effective fold-change for construct k
                          is: 1 + (gene_fc - 1) * kd_efficacy.

true_eff_fc        dbl   Ground-truth gene-level fold-change for the
                          effector subset (KLRG1hi IL7Ralo) relative
                          to input in the CD8 screen.
                          FC < 1: knockdown depletes effector cells
                            (gene promotes effector fate).
                          FC > 1: knockdown enriches effector cells
                            (gene suppresses effector fate).
                          Negative controls: 1.0.

true_mem_fc        dbl   Ground-truth FC for memory precursor subset
                          (KLRG1lo IL7Rahi) vs input, CD8 screen.
                          Complementary to true_eff_fc for genes
                          governing the effector/memory binary fate.

true_Tfh_fc        dbl   Ground-truth FC for Tfh subset
                          (CXCR5+ SLAMlo) vs input, CD4 screen.

true_Th1_fc        dbl   Ground-truth FC for Th1 subset
                          (CXCR5- SLAMhi) vs input, CD4 screen.

zscore_rep1        dbl   Empirical Z-score for replicate experiment 1.
zscore_rep2        dbl   Empirical Z-score for replicate experiment 2.
                          Z-score = (ratio - mu0) / sd0, where
                          ratio = mean log2(prop_s1) - mean log2(prop_s2),
                          mu0 and sd0 are estimated from neg_ctrl rows.
                          |Z| >= 3 for >= 2 shRNAs per gene = 'hit'.

log2ratio_rep1     dbl   log2(prop_subset1 / prop_subset2) for rep 1.
log2ratio_rep2     dbl   log2(prop_subset1 / prop_subset2) for rep 2.
                          subset1/subset2:
                            CD8: memory_precursor / effector
                            CD4: Tfh / Th1
"

## ============================================================
## B. colData(se)  -- one row per sequencing library
## ============================================================

COLDATA_CODEBOOK <- "
Column             Type      Description
------             ----      -----------
sample_id          chr   Unique library ID:
                          '<screen>_rep<N>_<subset>'
                          e.g. 'CD8_rep1_effector'

screen             chr   'CD8' or 'CD4'. Identifies which parallel
                          pooled screen this library belongs to.

rep_exp            int   Independent experiment replicate index
                          (1 or 2). Replicates were conducted on
                          separate cohorts of mice with freshly
                          prepared virus stocks and retroviral
                          supernatants.

subset             chr   Sorted cell subset. Values differ by screen:
                          CD8: 'input'            -- Ametrine-hi cells
                                                     sorted before
                                                     adoptive transfer
                               'effector'         -- KLRG1hi IL7Ralo
                                                     P14 CD8+ T cells,
                                                     day 7 post-LCMV
                               'memory_precursor' -- KLRG1lo IL7Rahi
                                                     P14 CD8+ T cells,
                                                     day 7 post-LCMV
                          CD4: 'input'            -- as above
                               'Tfh'              -- CXCR5+ SLAMlo
                                                     SMARTA CD4+ T cells,
                                                     day 6 post-LCMV
                               'Th1'              -- CXCR5- SLAMhi
                                                     SMARTA CD4+ T cells,
                                                     day 6 post-LCMV

tcr_transgenic     chr   TCR transgenic line used as donor.
                          'P14'    -- gp33-41 H2-Db restricted;
                                      Thy1.1+ Blimp1-YFP background
                          'SMARTA' -- gp66-77 IAb restricted;
                                      CD45.1+ background

lcmv_strain        chr   LCMV strain used for infection.
                          'cl13'      -- clone 13; more virulent;
                                         1.5e5 PFU i.p.;
                                         controlled by P14 transfer
                          'Armstrong' -- standard strain; used for
                                         CD4 screen

sort_markers       chr   Flow cytometry markers used to define
                          the sorted population.
                          'KLRG1_IL7Ra' -- CD8 screen subsets
                          'CXCR5_SLAM'  -- CD4 screen subsets

days_postinfect    int   Days after LCMV infection at which cells
                          were harvested. 0 = input (pre-transfer).

sequencing_chip    chr   Ion Torrent PGM chip used for deep
                          sequencing.
                          'Ion314' -- replicate 1 (~314 reads/bead)
                          'Ion318' -- replicate 2 (higher density)
                          Both chips were compared to confirm
                          reproducibility (Figures 2H, 3E).

target_depth       int   Approximate total mapped reads targeted
                          per library, based on reported values:
                            input:            ~640,000
                            effector / Th1:   ~235,000
                            memory / Tfh:     ~490,000
"

## ============================================================
## C. assays(se)
## ============================================================

ASSAY_CODEBOOK <- "
Assay              Description
-----              -----------
counts             Integer matrix (K x n_samples). Simulated read
                   counts for each shRNA construct in each library.
                   Generated as:
                     n_{k,s} ~ NegBin(mu = depth_s * lambda_{k,s},
                                      size = phi)
                   where phi = 20 (overdispersion parameter),
                   depth_s = target_depth for sample s, and
                   lambda_{k,s} = normalised expected proportion
                   of construct k in sample s.

log2_norm_prop     Numeric matrix. Log2 of library-size-normalised
                   proportions with pseudocount of 0.5:
                     log2((n_{k,s} + 0.5) /
                          (sum_k(n_{k,s}) + 0.5*K))
                   Analogous to the normalised read fractions used
                   to compute log2 enrichment ratios in the paper.

true_lambda        Numeric matrix. Ground-truth expected proportions
                   (lambda_{k,s}) used to generate the counts.
                   Useful for evaluating recovery of true signal.
"

## ============================================================
## D. Derived objects
## ============================================================

DERIVED_CODEBOOK <- "
Object             Description
------             -----------
zscores_CD8        data.frame; one row per (shRNA, replicate).
zscores_CD4        Columns:
                     feature_id  -- shRNA construct ID
                     gene_sym    -- gene symbol
                     is_neg_ctrl -- logical
                     rep_exp     -- replicate (1 or 2)
                     l2r_s1      -- log2(prop_s1 / prop_input)
                                    s1 = memory_precursor or Tfh
                     l2r_s2      -- log2(prop_s2 / prop_input)
                                    s2 = effector or Th1
                     log2_ratio  -- l2r_s1 - l2r_s2
                                    (memory/eff or Tfh/Th1)
                     zscore      -- empirical Z-score relative to
                                    neg_ctrl distribution

hits_CD8           data.frame; one row per (gene, replicate).
hits_CD4           Columns:
                     gene_sym    -- gene symbol
                     rep_exp     -- replicate
                     n_shrna     -- number of constructs tested
                     n_hit_pos   -- # shRNAs with Z > +3
                                    (enriched in memory / Tfh)
                     n_hit_neg   -- # shRNAs with Z < -3
                                    (enriched in effector / Th1)
                     is_hit_pos  -- n_hit_pos >= 2 (paper criterion)
                     is_hit_neg  -- n_hit_neg >= 2
                     mean_z      -- mean Z-score across all shRNAs
"

## ============================================================
## E. Key experimental parameters (metadata(se))
## ============================================================

METADATA_CODEBOOK <- "
Key                Description
---                -----------
paper              Full citation string
doi                DOI of source paper
screen             'CD8' or 'CD4'
n_shrna            Total constructs = 110
n_neg_ctrl         Negative control constructs = 14
rnbinom_phi        NegBin size parameter = 20
sim_seed           RNG seed = 2014
description        Free-text description of screen design
"

## Print all codebook sections
cat(ROWDATA_CODEBOOK)
cat(COLDATA_CODEBOOK)
cat(ASSAY_CODEBOOK)
cat(DERIVED_CODEBOOK)
cat(METADATA_CODEBOOK)

