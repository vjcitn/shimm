library(DT)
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

