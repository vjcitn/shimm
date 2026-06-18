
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


