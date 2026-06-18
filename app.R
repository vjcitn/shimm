## ============================================================
## Shiny App: Chen et al. (2014) shRNA Screen Simulator
## ============================================================

suppressPackageStartupMessages({
  library(shiny)
  library(SummarizedExperiment)
  library(S4Vectors)
  library(ggplot2)
  library(DT)
})

## ============================================================
## SIMULATION ENGINE (self-contained function)
## ============================================================

run_simulation <- function(seed = 2014L, phi = 20, bio_noise_sd = 0.08,
                            kd_low_frac = 0.40) {

  set.seed(seed)

  ## --- Feature metadata ---
  gene_info <- data.frame(
    gene_sym = c(
      rep("neg_ctrl", 14),
      rep("Tbx21",4), rep("Prdm1",4), rep("Id2",3), rep("Id3",3),
      rep("Ccnt1",4), rep("Klf2",3), rep("Klf12",3), rep("Fosb",3),
      rep("Nfatc3",3), rep("Smarca1",3), rep("Chd4",3),
      rep("Bcl6",3), rep("Plagl1",3), rep("Mta3",3),
      rep("Runx3",3), rep("Itch",4)
    ), stringsAsFactors = FALSE
  )
  gene_info$shrna_id  <- ave(seq_len(nrow(gene_info)), gene_info$gene_sym,
                              FUN = function(i) seq_along(i))
  gene_info$feature_id <- paste0("sh", gene_info$gene_sym, ".", gene_info$shrna_id)
  neg_rows <- gene_info$gene_sym == "neg_ctrl"
  gene_info$feature_id[neg_rows] <- paste0("shNeg.", seq_len(sum(neg_rows)))
  K <- nrow(gene_info)
  gene_info$is_neg_ctrl <- neg_rows
  neg_targets <- c("Cd4","Cd4","Cd14","Cd14","Cd19","Cd19",
                   "Ms4a1","Ms4a1","Cd22","Cd22","Cd8a","Cd8a","Smarca1b","Smarca1b")
  gene_info$neg_ctrl_target <- NA_character_
  gene_info$neg_ctrl_target[neg_rows] <- neg_targets

  ## Knockdown efficacy
  gene_info$kd_efficacy <- ifelse(
    gene_info$is_neg_ctrl, 0,
    rbeta(K, shape1 = 2, shape2 = 1.5)
  )
  non_ctrl_idx <- which(!gene_info$is_neg_ctrl)
  low_kd <- sample(non_ctrl_idx, size = round(kd_low_frac * length(non_ctrl_idx)))
  gene_info$kd_efficacy[low_kd] <- runif(length(low_kd), 0, 0.3)

  ## --- Sample metadata ---
  make_coldata <- function() {
    rows <- list()
    for (sc in c("CD8","CD4")) {
      subs <- if (sc=="CD8") c("input","effector","memory_precursor") else c("input","Tfh","Th1")
      for (re in 1:2) for (su in subs)
        rows[[length(rows)+1]] <- data.frame(screen=sc, rep_exp=re, subset=su,
                                              stringsAsFactors=FALSE)
    }
    do.call(rbind, rows)
  }
  coldata_df <- make_coldata()
  coldata_df$sample_id <- paste(coldata_df$screen, paste0("rep",coldata_df$rep_exp),
                                  coldata_df$subset, sep="_")
  rownames(coldata_df) <- coldata_df$sample_id
  coldata_df$tcr_transgenic  <- ifelse(coldata_df$screen=="CD8","P14","SMARTA")
  coldata_df$lcmv_strain     <- ifelse(coldata_df$screen=="CD8","cl13","Armstrong")
  coldata_df$sort_markers    <- ifelse(coldata_df$screen=="CD8","KLRG1_IL7Ra","CXCR5_SLAM")
  coldata_df$days_postinfect <- ifelse(coldata_df$subset=="input",0L,
                                ifelse(coldata_df$screen=="CD8",7L,6L))
  coldata_df$sequencing_chip <- ifelse(coldata_df$rep_exp==1L,"Ion314","Ion318")
  coldata_df$target_depth    <- ifelse(coldata_df$subset=="input",640000L,
                                ifelse(coldata_df$subset %in% c("effector","Th1"),235000L,490000L))

  ## --- Gene-level fold changes ---
  gene_effects <- data.frame(
    gene_sym = c("neg_ctrl","Tbx21","Prdm1","Id2","Id3",
                 "Ccnt1","Klf2","Klf12","Fosb","Nfatc3","Smarca1","Chd4",
                 "Bcl6","Plagl1","Mta3","Runx3","Itch"),
    eff_fc = c(1.0,0.2,0.3,0.25,1.8,0.25,0.5,0.6,0.7,0.8,0.8,0.9,1.0,1.0,1.0,1.0,1.0),
    mem_fc = c(1.0,3.5,2.8,3.0,0.6,3.0,1.8,1.5,1.2,1.1,1.1,1.0,1.0,1.0,1.0,1.0,1.0),
    Tfh_fc = c(1.0,1.0,3.5,1.0,1.0,2.8,1.0,1.0,1.0,1.0,1.0,2.0,0.1,2.5,2.2,0.4,0.15),
    Th1_fc = c(1.0,1.0,0.3,1.0,1.0,0.25,1.0,1.0,1.0,1.0,1.0,0.8,3.0,0.5,0.6,2.5,4.0),
    stringsAsFactors = FALSE
  )
  gene_info2 <- merge(gene_info, gene_effects, by="gene_sym", all.x=TRUE, sort=FALSE)
  gene_info2  <- gene_info2[match(gene_info$feature_id, gene_info2$feature_id), ]

  ## --- Base proportions (Dirichlet via gamma) ---
  g <- rgamma(K, shape=100, rate=1)
  base_prop <- g / sum(g)

  ## --- Lambda matrix ---
  eff_fc_fn <- function(gene_fc, kd) 1 + (gene_fc - 1) * kd
  fc_col_map <- list(
    CD8 = c(input=NA, effector="eff_fc", memory_precursor="mem_fc"),
    CD4 = c(input=NA, Tfh="Tfh_fc", Th1="Th1_fc")
  )
  lambda_mat <- matrix(NA_real_, nrow=K, ncol=nrow(coldata_df),
                       dimnames=list(gene_info2$feature_id, coldata_df$sample_id))
  for (j in seq_len(nrow(coldata_df))) {
    sc <- coldata_df$screen[j]; sub <- coldata_df$subset[j]
    if (sub == "input") {
      lambda_mat[,j] <- base_prop * exp(rnorm(K, 0, 0.05))
    } else {
      fc_col <- fc_col_map[[sc]][sub]
      ev <- eff_fc_fn(gene_info2[[fc_col]], gene_info2$kd_efficacy)
      raw <- base_prop * ev * exp(rnorm(K, 0, bio_noise_sd))
      lambda_mat[,j] <- raw / sum(raw)
    }
  }

  ## --- Count matrix (NegBin) ---
  count_mat <- matrix(NA_integer_, nrow=K, ncol=nrow(coldata_df),
                      dimnames=dimnames(lambda_mat))
  for (j in seq_len(nrow(coldata_df)))
    count_mat[,j] <- rnbinom(K, size=phi, mu=lambda_mat[,j]*coldata_df$target_depth[j])
  storage.mode(count_mat) <- "integer"

  ## --- Assemble SEs ---
  rowdata_df <- DataFrame(
    feature_id=gene_info2$feature_id, gene_sym=gene_info2$gene_sym,
    shrna_index=as.integer(gene_info2$shrna_id), is_neg_ctrl=gene_info2$is_neg_ctrl,
    neg_ctrl_target=gene_info2$neg_ctrl_target,
    kd_efficacy=round(gene_info2$kd_efficacy,4),
    true_eff_fc=gene_info2$eff_fc, true_mem_fc=gene_info2$mem_fc,
    true_Tfh_fc=gene_info2$Tfh_fc, true_Th1_fc=gene_info2$Th1_fc
  )
  rownames(rowdata_df) <- gene_info2$feature_id
  coldata_SE <- DataFrame(coldata_df); rownames(coldata_SE) <- coldata_df$sample_id

  make_SE <- function(sc) {
    cols <- coldata_SE$screen == sc
    SummarizedExperiment(
      assays  = list(counts=count_mat[,cols,drop=FALSE], true_lambda=lambda_mat[,cols,drop=FALSE]),
      rowData = rowdata_df, colData = coldata_SE[cols,]
    )
  }
  se_CD8 <- make_SE("CD8"); se_CD4 <- make_SE("CD4")

  ## --- Z-score computation ---
  compute_zscores <- function(se, sc) {
    s1 <- if(sc=="CD8") "memory_precursor" else "Tfh"
    s2 <- if(sc=="CD8") "effector"         else "Th1"
    do.call(rbind, lapply(1:2, function(rep_id) {
      gp <- function(sub) {
        cols <- colData(se)$subset==sub & colData(se)$rep_exp==rep_id
        cnt  <- assay(se,"counts")[,cols,drop=FALSE]
        sweep(cnt+0.5, 2, colSums(cnt)+0.5*nrow(cnt), FUN="/")
      }
      p1 <- gp(s1); p2 <- gp(s2); pi <- gp("input")
      ratio  <- rowMeans(log2(p1)) - rowMeans(log2(p2))
      l2r_s1 <- rowMeans(log2(p1/pi))
      l2r_s2 <- rowMeans(log2(p2/pi))
      nc <- rowData(se)$is_neg_ctrl
      z  <- (ratio - mean(ratio[nc])) / sd(ratio[nc])
      data.frame(feature_id=rownames(se), gene_sym=rowData(se)$gene_sym,
                 is_neg_ctrl=rowData(se)$is_neg_ctrl, rep_exp=rep_id,
                 l2r_s1=round(l2r_s1,4), l2r_s2=round(l2r_s2,4),
                 log2_ratio=round(ratio,4), zscore=round(z,4),
                 kd_efficacy=round(rowData(se)$kd_efficacy,4),
                 stringsAsFactors=FALSE)
    }))
  }
  zs8 <- compute_zscores(se_CD8,"CD8"); zs4 <- compute_zscores(se_CD4,"CD4")

  ## --- Hit calling ---
  call_hits <- function(zdf) {
    do.call(rbind, Filter(Negate(is.null), lapply(
      split(zdf, list(zdf$gene_sym, zdf$rep_exp)), function(d) {
        if (nrow(d)==0 || unique(d$is_neg_ctrl)) return(NULL)
        data.frame(gene_sym=unique(d$gene_sym), rep_exp=unique(d$rep_exp),
                   n_shrna=nrow(d),
                   n_hit_pos=sum(d$zscore>3), n_hit_neg=sum(d$zscore< -3),
                   is_hit_pos=sum(d$zscore>3)>=2, is_hit_neg=sum(d$zscore< -3)>=2,
                   mean_z=round(mean(d$zscore),3), stringsAsFactors=FALSE)
      }
    )))
  }

  list(se_CD8=se_CD8, se_CD4=se_CD4,
       zscores_CD8=zs8, zscores_CD4=zs4,
       hits_CD8=call_hits(zs8), hits_CD4=call_hits(zs4),
       params=list(seed=seed, phi=phi, bio_noise_sd=bio_noise_sd,
                   kd_low_frac=kd_low_frac))
}

## ============================================================
## UI
## ============================================================

ui <- fluidPage(
  tags$head(tags$style(HTML("
    @import url('https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;600&family=IBM+Plex+Sans:wght@300;400;600&display=swap');

    :root {
      --bg:       #0d1117;
      --panel:    #161b22;
      --border:   #30363d;
      --accent:   #58a6ff;
      --accent2:  #f78166;
      --accent3:  #3fb950;
      --text:     #e6edf3;
      --muted:    #8b949e;
      --hit-pos:  #3fb950;
      --hit-neg:  #f78166;
      --ctrl:     #8b949e;
    }

    body { background: var(--bg); color: var(--text);
           font-family: 'IBM Plex Sans', sans-serif; font-size: 14px; margin: 0; }

    .app-header {
      background: var(--panel); border-bottom: 1px solid var(--border);
      padding: 14px 28px; display: flex; align-items: baseline; gap: 18px;
    }
    .app-header h1 {
      font-family: 'IBM Plex Mono', monospace; font-size: 17px;
      font-weight: 600; color: var(--accent); margin: 0; letter-spacing: -0.3px;
    }
    .app-header span { font-size: 12px; color: var(--muted); }

    .nav-tabs { border-bottom: 1px solid var(--border); padding: 0 20px;
                background: var(--panel); }
    .nav-tabs > li > a {
      font-family: 'IBM Plex Mono', monospace; font-size: 12px;
      color: var(--muted); border: none; border-bottom: 2px solid transparent;
      padding: 10px 16px; background: none; border-radius: 0;
    }
    .nav-tabs > li.active > a, .nav-tabs > li > a:hover {
      color: var(--accent); border-bottom-color: var(--accent);
      background: none; border-top: none; border-left: none; border-right: none;
    }
    .tab-content { padding: 0; }

    .sidebar-col {
      background: var(--panel); border-right: 1px solid var(--border);
      padding: 20px 16px; min-height: calc(100vh - 100px);
    }
    .main-col { padding: 20px 24px; }

    .ctrl-label {
      font-family: 'IBM Plex Mono', monospace; font-size: 11px;
      color: var(--muted); text-transform: uppercase; letter-spacing: 0.8px;
      margin-bottom: 4px; margin-top: 14px;
    }
    .ctrl-label:first-child { margin-top: 0; }

    .shiny-input-container { margin-bottom: 0; }
    input[type=number], select, .form-control {
      background: var(--bg); border: 1px solid var(--border); color: var(--text);
      border-radius: 4px; font-family: 'IBM Plex Mono', monospace; font-size: 13px;
      padding: 6px 10px; width: 100%;
    }
    input[type=number]:focus, select:focus, .form-control:focus {
      border-color: var(--accent); outline: none; box-shadow: none;
    }
    .irs--shiny .irs-bar { background: var(--accent); border-color: var(--accent); }
    .irs--shiny .irs-handle { border-color: var(--accent); background: var(--accent); }
    .irs--shiny .irs-from, .irs--shiny .irs-to, .irs--shiny .irs-single {
      background: var(--accent); font-family: 'IBM Plex Mono', monospace; font-size: 11px;
    }
    .irs--shiny .irs-line { background: var(--border); }
    .irs--shiny .irs-grid-text { color: var(--muted); font-size: 10px; }

    .run-btn {
      width: 100%; margin-top: 20px;
      background: var(--accent); color: #0d1117; border: none; border-radius: 4px;
      font-family: 'IBM Plex Mono', monospace; font-weight: 600; font-size: 13px;
      padding: 10px; cursor: pointer; letter-spacing: 0.3px;
    }
    .run-btn:hover { background: #79c0ff; }

    .panel-label {
      font-family: 'IBM Plex Mono', monospace; font-size: 11px;
      color: var(--muted); text-transform: uppercase; letter-spacing: 1px;
      margin-bottom: 10px; padding-bottom: 6px; border-bottom: 1px solid var(--border);
    }
    .screen-row { display: flex; gap: 20px; margin-bottom: 24px; }
    .screen-card {
      flex: 1; background: var(--panel); border: 1px solid var(--border);
      border-radius: 6px; overflow: hidden;
    }
    .screen-card-header {
      font-family: 'IBM Plex Mono', monospace; font-size: 12px; font-weight: 600;
      padding: 8px 14px; display: flex; justify-content: space-between;
      align-items: center;
    }
    .screen-card-header.cd8  { background: #1f2937; border-bottom: 2px solid var(--accent); }
    .screen-card-header.cd4  { background: #1f2937; border-bottom: 2px solid var(--accent2); }
    .screen-card-body { padding: 4px; }
    .hit-badge {
      font-size: 11px; padding: 2px 8px; border-radius: 10px;
      font-weight: 400; color: var(--bg);
    }
    .hit-badge.pos { background: var(--hit-pos); }
    .hit-badge.neg { background: var(--hit-neg); }

    .stat-row { display: flex; gap: 12px; margin-bottom: 20px; }
    .stat-box {
      flex: 1; background: var(--panel); border: 1px solid var(--border);
      border-radius: 6px; padding: 12px 16px; text-align: center;
    }
    .stat-num { font-family: 'IBM Plex Mono', monospace; font-size: 24px;
                font-weight: 600; color: var(--accent); }
    .stat-lbl { font-size: 11px; color: var(--muted); margin-top: 2px; }
    .stat-box.pos .stat-num { color: var(--hit-pos); }
    .stat-box.neg .stat-num { color: var(--hit-neg); }
    .stat-box.cd4 .stat-num { color: var(--accent2); }

    .plot-row { display: flex; gap: 20px; margin-bottom: 20px; }
    .plot-card {
      flex: 1; background: var(--panel); border: 1px solid var(--border);
      border-radius: 6px; overflow: hidden;
    }
    .plot-card-hdr {
      font-family: 'IBM Plex Mono', monospace; font-size: 11px; color: var(--muted);
      text-transform: uppercase; letter-spacing: 0.8px;
      padding: 8px 14px; border-bottom: 1px solid var(--border);
    }
    .plot-card-body { padding: 8px; }

    .seed-display {
      font-family: 'IBM Plex Mono', monospace; font-size: 10px; color: var(--muted);
      margin-top: 12px; text-align: center;
    }

    .about-body { max-width: 860px; padding: 28px 0; }
    .about-body h2 {
      font-family: 'IBM Plex Mono', monospace; font-size: 14px; color: var(--accent);
      border-bottom: 1px solid var(--border); padding-bottom: 6px; margin-top: 28px;
    }
    .about-body h3 { font-family: 'IBM Plex Mono', monospace; font-size: 13px;
                     color: var(--accent2); margin-top: 20px; }
    .about-body p  { line-height: 1.7; color: var(--text); }
    .cb-table { width: 100%; border-collapse: collapse; font-size: 13px;
                font-family: 'IBM Plex Mono', monospace; margin-bottom: 18px; }
    .cb-table th { text-align: left; color: var(--muted); font-size: 11px;
                   text-transform: uppercase; letter-spacing: 0.6px;
                   border-bottom: 1px solid var(--border); padding: 6px 10px; }
    .cb-table td { padding: 5px 10px; vertical-align: top;
                   border-bottom: 1px solid #21262d; }
    .cb-table td:first-child { color: var(--accent); white-space: nowrap; }
    .cb-table td:nth-child(2) { color: var(--accent3); white-space: nowrap; padding: 5px 14px; }
    .cb-table td:last-child { color: var(--muted); line-height: 1.5; }
    code { font-family: 'IBM Plex Mono', monospace; background: var(--panel);
           color: var(--accent2); padding: 1px 5px; border-radius: 3px; font-size: 12px; }

    .dataTables_wrapper { font-size: 12px; font-family: 'IBM Plex Mono', monospace; }
    table.dataTable thead th {
      background: var(--panel); color: var(--muted); border-bottom: 1px solid var(--border);
      font-size: 11px; text-transform: uppercase; letter-spacing: 0.5px;
    }
    table.dataTable tbody tr { background: var(--bg); color: var(--text); }
    table.dataTable tbody tr:hover { background: var(--panel); }
    table.dataTable tbody td { border-bottom: 1px solid #21262d; }
    .dataTables_filter input, .dataTables_length select {
      background: var(--panel); border: 1px solid var(--border);
      color: var(--text); border-radius: 3px;
    }
    .dataTables_info, .dataTables_paginate { color: var(--muted); }
    .paginate_button { color: var(--muted) !important; }
    .paginate_button.current { background: var(--accent) !important;
                                color: var(--bg) !important; border-radius: 3px; }

    .shiny-plot-output { border-radius: 4px; }
    .loading-spinner { text-align: center; padding: 40px; color: var(--muted);
                       font-family: 'IBM Plex Mono', monospace; font-size: 13px; }
  "))),

  ## Header
  div(class="app-header",
    h1("shRNAmir Screen Simulator"),
    span("Chen et al. (2014) Immunity 41:325-338 · doi:10.1016/j.immuni.2014.08.002")
  ),

  tabsetPanel(id="maintabs",

    ## ── SIMULATION TAB ────────────────────────────────────────
    tabPanel("Simulation",
      fluidRow(
        ## Sidebar
        column(2, class="sidebar-col",
          div(class="ctrl-label", "Random seed"),
          numericInput("seed", NULL, value=2014, min=1, max=99999, step=1),

          div(class="ctrl-label", "NegBin overdispersion (φ)"),
          sliderInput("phi", NULL, min=5, max=50, value=20, step=1),

          div(class="ctrl-label", "Biological noise (σ)"),
          sliderInput("bio_noise", NULL, min=0.01, max=0.30, value=0.08, step=0.01),

          div(class="ctrl-label", "Non-functional shRNA fraction"),
          sliderInput("kd_low_frac", NULL, min=0.10, max=0.70, value=0.40, step=0.05),

          div(class="ctrl-label", "Z-score hit threshold"),
          sliderInput("z_thresh", NULL, min=1.5, max=5.0, value=3.0, step=0.5),

          div(class="ctrl-label", "Replicate to display"),
          selectInput("rep_disp", NULL, choices=c("Rep 1"=1,"Rep 2"=2), selected=1),

          actionButton("run_sim", "▶  Run Simulation", class="run-btn"),
          div(class="seed-display", textOutput("seed_echo"))
        ),

        ## Main panel
        column(10, class="main-col",
          ## Summary stats
          uiOutput("stat_boxes"),

          ## Two screen plots side by side
          div(class="plot-row",
            div(class="plot-card",
              div(class="plot-card-hdr", "CD8 screen — Z-score distribution (memory/effector)"),
              div(class="plot-card-body",
                plotOutput("plot_cd8_zscore", height="280px"))
            ),
            div(class="plot-card",
              div(class="plot-card-hdr", "CD4 screen — Z-score distribution (Tfh/Th1)"),
              div(class="plot-card-body",
                plotOutput("plot_cd4_zscore", height="280px"))
            )
          ),

          ## Scatter plots
          div(class="plot-row",
            div(class="plot-card",
              div(class="plot-card-hdr", "CD8 — log₂(effector/input) vs log₂(memory/input)"),
              div(class="plot-card-body",
                plotOutput("plot_cd8_scatter", height="280px"))
            ),
            div(class="plot-card",
              div(class="plot-card-hdr", "CD4 — log₂(Tfh/input) vs log₂(Th1/input)"),
              div(class="plot-card-body",
                plotOutput("plot_cd4_scatter", height="280px"))
            )
          ),

          ## Hit tables
          div(class="panel-label", "Detected hits — both screens (|Z| ≥ threshold, ≥ 2 shRNAs)"),
          DTOutput("hits_table")
        )
      )
    ), # end Simulation tab

    ## ── ABOUT TAB ─────────────────────────────────────────────
    tabPanel("About",
      column(10, offset=1,
        div(class="about-body",
          tags$h2("Source paper"),
          tags$p(HTML("Chen R, Bélanger S, Frederick MA, Li B, Johnston RJ, Xiao N, Liu YC,
            Sharma S, Peters B, Rao A, Crotty S, Pipkin ME.
            <em>In Vivo RNA Interference Screens Identify Regulators of Antiviral
            CD4<sup>+</sup> and CD8<sup>+</sup> T Cell Differentiation.</em>
            <strong>Immunity</strong> 41:325–338 (2014).
            <a href='https://doi.org/10.1016/j.immuni.2014.08.002' style='color:#58a6ff'>
            doi:10.1016/j.immuni.2014.08.002</a>")),

          tags$h2("Experimental design"),
          tags$p(HTML("Two parallel pooled <em>in vivo</em> shRNAmir screens were performed in
            TCR-transgenic T cells during LCMV infection. Each shRNA construct was delivered
            by retroviral transduction and barcodes a cell; representation is quantified
            by deep sequencing of the integrated provirus.")),
          tags$table(class="cb-table",
            tags$thead(tags$tr(tags$th("Screen"), tags$th("Cell type"), tags$th("LCMV strain"),
                                tags$th("Sorted subsets"), tags$th("Day harvested"))),
            tags$tbody(
              tags$tr(tags$td("CD8"), tags$td("P14 TCR-transgenic"), tags$td("clone 13"),
                       tags$td("effector (KLRG1hi IL7Ralo) · memory precursor (KLRG1lo IL7Rahi)"),
                       tags$td("Day 7")),
              tags$tr(tags$td("CD4"), tags$td("SMARTA TCR-transgenic"), tags$td("Armstrong"),
                       tags$td("Tfh (CXCR5+ SLAMlo) · Th1 (CXCR5– SLAMhi)"), tags$td("Day 6"))
            )
          ),

          tags$h2("Statistical analysis"),
          tags$p(HTML("For each shRNA construct <em>k</em> and subset <em>s</em>,
            library-size-normalised proportions p̂<sub>k,s</sub> are computed.
            The ratio of interest is log<sub>2</sub>(p̂<sub>s1</sub>/p̂<sub>s2</sub>),
            where s1/s2 is memory/effector (CD8) or Tfh/Th1 (CD4).
            Z-scores are estimated relative to 14 negative-control shRNAs targeting
            genes confirmed absent by RNA-seq.
            A gene is called a <strong>hit</strong> when ≥ 2 of its shRNAs exceed
            the Z-score threshold in magnitude.")),

          tags$h2("Simulation model"),
          tags$p(HTML("Counts are generated as
            <code>n<sub>k,s</sub> ~ NegBin(μ = depth<sub>s</sub> × λ<sub>k,s</sub>, size = φ)</code>.
            The expected proportion λ<sub>k,s</sub> is derived from base Dirichlet-distributed
            input proportions scaled by a gene-level fold-change attenuated by each
            construct's knockdown efficacy:
            <code>eff_fc = 1 + (gene_fc − 1) × kd_efficacy</code>.")),

          tags$h2("rowData codebook — shRNA / feature metadata (K = 110)"),
          tags$table(class="cb-table",
            tags$thead(tags$tr(tags$th("Column"), tags$th("Type"), tags$th("Description"))),
            tags$tbody(
              tags$tr(tags$td("feature_id"),tags$td("chr"),
                tags$td("Unique construct ID: sh<gene>.<index>, e.g. shTbx21.2, shNeg.3")),
              tags$tr(tags$td("gene_sym"),tags$td("chr"),
                tags$td("MGI gene symbol of the knockdown target. 'neg_ctrl' for negative controls.")),
              tags$tr(tags$td("shrna_index"),tags$td("int"),
                tags$td("1-based index of this shRNA within its gene group.")),
              tags$tr(tags$td("is_neg_ctrl"),tags$td("lgl"),
                tags$td("TRUE if construct targets a gene confirmed absent from T cells by RNA-seq.")),
              tags$tr(tags$td("neg_ctrl_target"),tags$td("chr"),
                tags$td("Actual gene targeted by negative controls (Cd4, Cd14, Cd19, Ms4a1, Cd22, Cd8a, Smarca1b). NA for non-controls.")),
              tags$tr(tags$td("kd_efficacy"),tags$td("dbl"),
                tags$td("[0,1]. Per-construct knockdown efficacy. ~40% of non-controls set to Uniform(0,0.3) to reflect GIPZ library's ~60% functionality rate.")),
              tags$tr(tags$td("true_eff_fc"),tags$td("dbl"),
                tags$td("Ground-truth gene-level fold-change in effector subset vs input (CD8 screen). FC < 1 = gene promotes effector fate.")),
              tags$tr(tags$td("true_mem_fc"),tags$td("dbl"),
                tags$td("Ground-truth FC for memory precursor vs input (CD8 screen).")),
              tags$tr(tags$td("true_Tfh_fc"),tags$td("dbl"),
                tags$td("Ground-truth FC for Tfh subset vs input (CD4 screen).")),
              tags$tr(tags$td("true_Th1_fc"),tags$td("dbl"),
                tags$td("Ground-truth FC for Th1 subset vs input (CD4 screen).")),
              tags$tr(tags$td("zscore_rep1"),tags$td("dbl"),
                tags$td("Empirical Z-score for replicate 1. |Z| ≥ threshold for ≥ 2 shRNAs per gene = hit.")),
              tags$tr(tags$td("zscore_rep2"),tags$td("dbl"),
                tags$td("Empirical Z-score for replicate 2 (Ion318 chip)."))
            )
          ),

          tags$h2("colData codebook — sequencing libraries"),
          tags$table(class="cb-table",
            tags$thead(tags$tr(tags$th("Column"), tags$th("Type"), tags$th("Description"))),
            tags$tbody(
              tags$tr(tags$td("sample_id"),tags$td("chr"),
                tags$td("Unique library ID: <screen>_rep<N>_<subset>, e.g. CD8_rep1_effector")),
              tags$tr(tags$td("screen"),tags$td("chr"),
                tags$td("'CD8' or 'CD4' — identifies which parallel screen.")),
              tags$tr(tags$td("rep_exp"),tags$td("int"),
                tags$td("Independent experiment replicate (1 or 2). Separate mouse cohorts, virus stocks, and retroviral supernatants.")),
              tags$tr(tags$td("subset"),tags$td("chr"),
                tags$td("Sorted cell subset. CD8: input | effector | memory_precursor. CD4: input | Tfh | Th1.")),
              tags$tr(tags$td("tcr_transgenic"),tags$td("chr"),
                tags$td("Donor TCR line. P14 (gp33-41 H2-Db) for CD8; SMARTA (gp66-77 IAb) for CD4.")),
              tags$tr(tags$td("lcmv_strain"),tags$td("chr"),
                tags$td("LCMV strain. cl13 (1.5×10⁵ PFU i.p.) for CD8; Armstrong for CD4.")),
              tags$tr(tags$td("sort_markers"),tags$td("chr"),
                tags$td("Flow markers defining the sorted gate. KLRG1_IL7Ra (CD8) or CXCR5_SLAM (CD4).")),
              tags$tr(tags$td("days_postinfect"),tags$td("int"),
                tags$td("Days post-LCMV at harvest. 0 = input (pre-transfer); 7 (CD8) or 6 (CD4) for subsets.")),
              tags$tr(tags$td("sequencing_chip"),tags$td("chr"),
                tags$td("Ion Torrent PGM chip. Ion314 (rep 1) or Ion318 (rep 2, higher density).")),
              tags$tr(tags$td("target_depth"),tags$td("int"),
                tags$td("Target mapped reads: ~640k (input), ~235k (effector/Th1), ~490k (memory/Tfh)."))
            )
          ),

          tags$h2("assay codebook"),
          tags$table(class="cb-table",
            tags$thead(tags$tr(tags$th("Assay"), tags$th("Type"), tags$th("Description"))),
            tags$tbody(
              tags$tr(tags$td("counts"),tags$td("int"),
                tags$td("Simulated read counts. n_{k,s} ~ NegBin(μ = depth_s × λ_{k,s}, size = φ).")),
              tags$tr(tags$td("true_lambda"),tags$td("dbl"),
                tags$td("Ground-truth expected proportions used to generate counts. Useful for evaluating recovery."))
            )
          ),

          tags$h2("Simulation parameters (sidebar controls)"),
          tags$table(class="cb-table",
            tags$thead(tags$tr(tags$th("Parameter"), tags$th("Default"), tags$th("Effect"))),
            tags$tbody(
              tags$tr(tags$td("seed"),tags$td("2014"),
                tags$td("RNG seed. Change to draw a new random realisation of all stochastic steps.")),
              tags$tr(tags$td("φ (phi)"),tags$td("20"),
                tags$td("NegBin size parameter. Lower = more count overdispersion across constructs.")),
              tags$tr(tags$td("σ (bio_noise)"),tags$td("0.08"),
                tags$td("SD of log-normal biological noise added per construct per sample.")),
              tags$tr(tags$td("kd_low_frac"),tags$td("0.40"),
                tags$td("Fraction of non-control shRNAs assigned low efficacy (Uniform[0,0.3]).")),
              tags$tr(tags$td("Z threshold"),tags$td("3.0"),
                tags$td("Minimum |Z| for a single shRNA to count toward hit calling.")),
              tags$tr(tags$td("Replicate"),tags$td("1"),
                tags$td("Which experiment replicate's Z-scores to display in the bar chart."))
            )
          )
        )
      )
    ) # end About tab
  ) # end tabsetPanel
)

## ============================================================
## SERVER
## ============================================================

DARK_BG    <- "#0d1117"
DARK_PANEL <- "#161b22"
COL_CTRL   <- "#8b949e"
COL_POS    <- "#3fb950"
COL_NEG    <- "#f78166"
COL_NEUT   <- "#30363d"
COL_ACCENT <- "#58a6ff"
COL_ACCT2  <- "#f78166"

dark_theme <- function() {
  theme_minimal(base_family="mono") +
  theme(
    plot.background  = element_rect(fill=DARK_BG,   color=NA),
    panel.background = element_rect(fill=DARK_PANEL, color=NA),
    panel.grid.major = element_line(color="#21262d", linewidth=0.4),
    panel.grid.minor = element_blank(),
    axis.text    = element_text(color="#8b949e", size=10),
    axis.title   = element_text(color="#8b949e", size=11),
    plot.title   = element_text(color="#e6edf3", size=12, face="bold"),
    plot.margin  = margin(10,12,10,12),
    legend.background = element_rect(fill=DARK_PANEL, color=NA),
    legend.text  = element_text(color="#8b949e", size=9),
    legend.title = element_text(color="#8b949e", size=9),
    strip.text   = element_text(color="#8b949e")
  )
}

server <- function(input, output, session) {

  ## Reactive: run simulation on button press (or on app start)
  sim_result <- eventReactive(input$run_sim, {
    run_simulation(
      seed         = input$seed,
      phi          = input$phi,
      bio_noise_sd = input$bio_noise,
      kd_low_frac  = input$kd_low_frac
    )
  }, ignoreNULL = FALSE)

  output$seed_echo <- renderText({
    paste0("seed = ", input$seed)
  })

  ## ── Stat boxes ───────────────────────────────────────────
  output$stat_boxes <- renderUI({
    res <- sim_result(); req(res)
    z <- as.numeric(input$z_thresh); rep_id <- as.integer(input$rep_disp)

    count_hits <- function(zdf, dir) {
      zdf <- zdf[zdf$rep_exp == rep_id & !zdf$is_neg_ctrl, ]
      by_gene <- split(zdf, zdf$gene_sym)
      sum(sapply(by_gene, function(d) {
        if (dir=="pos") sum(d$zscore >  z) >= 2
        else            sum(d$zscore < -z) >= 2
      }))
    }

    n8pos <- count_hits(res$zscores_CD8, "pos")
    n8neg <- count_hits(res$zscores_CD8, "neg")
    n4pos <- count_hits(res$zscores_CD4, "pos")
    n4neg <- count_hits(res$zscores_CD4, "neg")
    total_reads <- sum(assay(res$se_CD8,"counts")) + sum(assay(res$se_CD4,"counts"))

    div(class="stat-row",
      div(class="stat-box pos",
          div(class="stat-num", n8pos + n4pos),
          div(class="stat-lbl", "total genes hit (memory/Tfh enriched)")),
      div(class="stat-box neg",
          div(class="stat-num", n8neg + n4neg),
          div(class="stat-lbl", "total genes hit (effector/Th1 enriched)")),
      div(class="stat-box",
          div(class="stat-num", paste0(n8pos,"/",n8neg)),
          div(class="stat-lbl", "CD8 hits pos/neg")),
      div(class="stat-box cd4",
          div(class="stat-num", paste0(n4pos,"/",n4neg)),
          div(class="stat-lbl", "CD4 hits pos/neg")),
      div(class="stat-box",
          div(class="stat-num", formatC(total_reads, format="d", big.mark=",")),
          div(class="stat-lbl", "total simulated reads"))
    )
  })

  ## ── Z-score bar plots ─────────────────────────────────────
  make_zscore_plot <- function(zdf, z_thresh, rep_id, screen) {
    d <- zdf[zdf$rep_exp == rep_id, ]
    ## Sort by zscore
    d <- d[order(d$zscore), ]
    d$feature_id <- factor(d$feature_id, levels=d$feature_id)
    d$color_cat <- ifelse(d$is_neg_ctrl, "neg_ctrl",
                   ifelse(d$zscore >  z_thresh, "hit_pos",
                   ifelse(d$zscore < -z_thresh, "hit_neg", "neutral")))
    pal <- c(hit_pos="3fb950", hit_neg="f78166", neg_ctrl="8b949e", neutral="30363d")
    pal <- setNames(paste0("#", pal), names(pal))

    ggplot(d, aes(x=feature_id, y=zscore, fill=color_cat)) +
      geom_col(width=0.8) +
      geom_hline(yintercept=c(-z_thresh, z_thresh), color="#58a6ff",
                 linetype="dashed", linewidth=0.5) +
      geom_hline(yintercept=0, color="#30363d", linewidth=0.3) +
      scale_fill_manual(values=pal, guide="none") +
      labs(x=NULL,
           y=if(screen=="CD8") "Z  (memory / effector)" else "Z  (Tfh / Th1)") +
      dark_theme() +
      theme(axis.text.x=element_blank(), axis.ticks.x=element_blank(),
            panel.grid.major.x=element_blank())
  }

  output$plot_cd8_zscore <- renderPlot({
    res <- sim_result(); req(res)
    make_zscore_plot(res$zscores_CD8, as.numeric(input$z_thresh),
                     as.integer(input$rep_disp), "CD8")
  }, bg=DARK_BG)

  output$plot_cd4_zscore <- renderPlot({
    res <- sim_result(); req(res)
    make_zscore_plot(res$zscores_CD4, as.numeric(input$z_thresh),
                     as.integer(input$rep_disp), "CD4")
  }, bg=DARK_BG)

  ## ── Scatter plots (log2 ratios vs input) ─────────────────
  make_scatter <- function(zdf, z_thresh, rep_id, screen) {
    d <- zdf[zdf$rep_exp == rep_id, ]
    d$color_cat <- ifelse(d$is_neg_ctrl, "neg_ctrl",
                   ifelse(d$zscore >  z_thresh, "hit_pos",
                   ifelse(d$zscore < -z_thresh, "hit_neg", "neutral")))
    pal <- c(hit_pos="#3fb950", hit_neg="#f78166", neg_ctrl="#8b949e", neutral="#30363d")
    sizes <- c(hit_pos=2.5, hit_neg=2.5, neg_ctrl=2.0, neutral=1.5)

    ## Label only hits
    d_lab <- d[d$color_cat %in% c("hit_pos","hit_neg"), ]

    xlab <- if(screen=="CD8") "log₂(effector / input)" else "log₂(Th1 / input)"
    ylab <- if(screen=="CD8") "log₂(memory / input)"   else "log₂(Tfh / input)"

    ggplot(d, aes(x=l2r_s2, y=l2r_s1, color=color_cat, size=color_cat)) +
      geom_point(alpha=0.85) +
      geom_text(data=d_lab, aes(label=gene_sym), size=3, color="#e6edf3",
                hjust=-0.15, vjust=0.5, family="mono") +
      scale_color_manual(values=pal, guide="none") +
      scale_size_manual(values=sizes, guide="none") +
      geom_hline(yintercept=0, color="#30363d", linewidth=0.3) +
      geom_vline(xintercept=0, color="#30363d", linewidth=0.3) +
      labs(x=xlab, y=ylab) +
      dark_theme()
  }

  output$plot_cd8_scatter <- renderPlot({
    res <- sim_result(); req(res)
    make_scatter(res$zscores_CD8, as.numeric(input$z_thresh),
                 as.integer(input$rep_disp), "CD8")
  }, bg=DARK_BG)

  output$plot_cd4_scatter <- renderPlot({
    res <- sim_result(); req(res)
    make_scatter(res$zscores_CD4, as.numeric(input$z_thresh),
                 as.integer(input$rep_disp), "CD4")
  }, bg=DARK_BG)

  ## ── Hit table ─────────────────────────────────────────────
  output$hits_table <- renderDT({
    res <- sim_result(); req(res)
    z <- as.numeric(input$z_thresh)

    recompute_hits <- function(zdf) {
      do.call(rbind, Filter(Negate(is.null), lapply(
        split(zdf, list(zdf$gene_sym, zdf$rep_exp)), function(d) {
          if (nrow(d)==0 || unique(d$is_neg_ctrl)) return(NULL)
          data.frame(gene_sym=unique(d$gene_sym), rep_exp=unique(d$rep_exp),
                     n_shrna=nrow(d),
                     n_hit_pos=sum(d$zscore> z), n_hit_neg=sum(d$zscore< -z),
                     is_hit=sum(d$zscore>z)>=2 | sum(d$zscore< -z)>=2,
                     mean_z=round(mean(d$zscore),3),
                     stringsAsFactors=FALSE)
        })))
    }

    h8 <- recompute_hits(res$zscores_CD8); h8$screen <- "CD8"
    h4 <- recompute_hits(res$zscores_CD4); h4$screen <- "CD4"
    all_h <- rbind(h8, h4)
    all_h <- all_h[all_h$is_hit, c("screen","gene_sym","rep_exp",
                                    "n_shrna","n_hit_pos","n_hit_neg","mean_z")]
    all_h <- all_h[order(all_h$screen, -abs(all_h$mean_z)), ]
    colnames(all_h) <- c("Screen","Gene","Rep","# shRNAs","# Z>thr","# Z<−thr","Mean Z")

    datatable(all_h, rownames=FALSE, options=list(
      pageLength=20, dom='ftp', ordering=TRUE,
      columnDefs=list(list(className='dt-center', targets=c(2,3,4,5)))
    )) |>
      formatStyle("Mean Z",
        backgroundColor=styleInterval(c(-z, z),
          c(COL_NEG, DARK_BG, COL_POS)),
        color=styleInterval(c(-z, z), c("#0d1117","#e6edf3","#0d1117")),
        fontWeight="bold")
  })
}

shinyApp(ui, server)

