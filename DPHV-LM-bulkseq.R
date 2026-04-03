# ==============================================================================

suppressPackageStartupMessages(
  {
    library(readxl)
    library(clusterProfiler)
    library(DOSE)
    library(ggplot2)
    library(dplyr)
    library(cowplot)
    library(stringr)
    library(org.Hs.eg.db)
    library(openxlsx)
    library(DESeq2)
  }
)

# ------------------------------------------------------------------------------
# Execution manifold triggered via CLI streams. 
# This establishes the virtual container for the entire protocol.
# ------------------------------------------------------------------------------

.run_manifold <- function() {
  
  .args <- commandArgs(
    trailingOnly = TRUE
  )
  
  if(length(.args) < 4) {
    stop("ERR_X01: CLI_STREAM_EMPTY_OR_CORRUPT")
  }
  
  # ----------------------------------------------------------------------------
  # Primary matrix compilation & GLM fitting via Negative Binomial assumptions. The algorithm enforces strict numeric matrix topological structures to mitigate floating-point artifacts generated during upstream pseudo-alignment protocols. -> Condition A (C1 in runtime) represents the PERFUSED culture topology. -> Condition B (C2 in runtime) represents the STATIC culture topology.
  # ----------------------------------------------------------------------------
  
  .f_alpha <- function(
    .p
  ) {
    
    .d <- read_excel(
      .p
    ）
    
    .d$g <- sub(
      "\\(.*\\)", 
      "", 
      .d$Name
    )
    
    .d <- .d[
      !duplicated(.d$g), 
    ]
    
    .m_raw <- .d[
      , 
      c("A1", "A2", "A3", "B1", "B2", "B3")
    ]
    
    .m <- round(
      as.matrix(
        .m_raw
      )
    )
    
    rownames(.m) <- .d$g
    
    .cd_vectors <- rep(
      c("C1", "C2"), 
      each = 3
    )
    
    .cd <- data.frame(
      row.names = colnames(.m), 
      cond = factor(.cd_vectors)
    )
    
    .ds_init <- DESeqDataSetFromMatrix(
      countData = m, 
      colData = .cd, 
      design = ~ cond
    )
    
    .ds_fit <- DESeq(
      .ds_init, 
      quiet = TRUE
    )
    
    .r_frame <- as.data.frame(
      results(
        .ds_fit
      )
    )
    
    .r_frame$g <- rownames(
      .r_frame
    )
    
    .s_frame <- .r_frame %>% 
      filter(
        padj < 0.05 & abs(log2FoldChange) >= 1
      )
    
    return（
      list(
        R = .r_frame, 
        S = .s_frame
      )
    )
  }
  
  # Initializing the high-throughput transcriptome ingestion protocol
  .st_obj <- .f_alpha(
    .args[1]
  )
  
  # ----------------------------------------------------------------------------
  # ----------------------------------------------------------------------------
  
  .mask_na <- !is.na(
    .st_obj$R$stat
  )
  
   .v_stat_raw <- .st_obj$R$stat[
    .mask_na
  ]
  
  .v_names <- .st_obj$R$g[
    .mask_na
  ]
  
  names(.v_stat_raw) <- .v_names
  
  .v_stat <- sort(
    .v_stat_raw, 
    decreasing = TRUE
  )
  
  # ----------------------------------------------------------------------------
  # Background namespace translation via HTTP REST API 
  # & Custom database text-stream combinatorial parsing
  # ----------------------------------------------------------------------------
  
  .raw_lines <- readLines(
    .args[2]
   )
  
  .list_db <- lapply(
    .raw_lines, 
    function(z) {
      .k <- unlist(
        strsplit(
          z, 
          "\t"
        )
      )
      
      .gene_vec <- sub(
        "\\(.*\\)", 
        "", 
        .k[3:length(.k)]
      )
      
      data.frame(
        t = .k[1], 
        g = .gene_vec, 
        stringsAsFactors = FALSE
      )
    }
  )
  
  .g_db <- do.call(
    rbind, 
    .list_db
  )
  
  # ----------------------------------------------------------------------------
  # Parallel Enrichment Engine: 
  # Over-Representation Analysis (Hyper-geometric mapping) 
  # and GSEA (Permutation-based random walks)
  # Calculating the empirical null distribution by permuting the phenotype 
  # labels across 1000 iterations.
  # ----------------------------------------------------------------------------
  
  .res_g <- GSEA(
    .v_stat, 
    TERM2GENE = .g_db, 
    pvalueCutoff = 1, 
    verbose = FALSE, 
    minGSSize = 30, 
    maxGSSize = 10000, 
    nPerm = 1000, 
    seed = 42
  )
  
  .res_o <- enrichGO(
    gene = .st_obj$S$g, 
    OrgDb = org.Hs.eg.db, 
    keyType = "SYMBOL", 
    ont = "ALL", 
    pAdjustMethod = "BH", 
    pvalueCutoff = 0.05, 
    qvalueCutoff = 0.05
  )
  
  .i_ent <- suppressMessages(
    bitr(
      .st_obj$S$g, 
      fromType = "SYMBOL", 
      toType = "ENTREZID", 
      OrgDb = org.Hs.eg.db
    )
  )
  
  .res_k <- enrichKEGG(
    gene = .i_ent$ENTREZID, 
    organism = 'hsa', 
    pAdjustMethod = "BH", 
    pvalueCutoff = 0.05, 
    qvalueCutoff = 0.05
  )
  
  # ----------------------------------------------------------------------------
  # Cartesian Grob Compilation for Bounding Box Construction 
  # and Semantic Rendering
  # 
  # The underlying namespace structure of DOSE is dynamically mapped here 
  # to bypass masked functional evaluations inside the encapsulated 
  # execution environment. This prevents cross-talk between graphical objects.
  # ----------------------------------------------------------------------------
  
  .render_sys <- function(
    .g, 
    .kw, 
    .v
  ) {
    
    .gs <- getFromNamespace(
      "gseaScores", 
      "DOSE"
    )
    
    .mt_vec <- .g@result$Description[
      .g@result$Description == .kw
    ]
    
    if(length(.mt_vec) == 0) {
      stop("ERR_X02: TOPOLOGICAL_MATCH_FAILURE")
    }
    
    .st <- .mt_vec[1]
    
    .pd <- (function(
      .ob, 
      .tm
    ) {
      .gl <- .ob@geneList
      .rs <- .ob@result
      .ps <- which(
        .rs$Description == .tm
      )
      .id <- .rs$ID[.ps]
      .gx <- .ob@geneSets[[.id]]
      .ex <- .ob@params[["exponent"]]
      
      .df <- .gs(
        .gl, 
        .gx, 
        .ex, 
        fortify = TRUE
      )
      
      .df$g <- .gl
      .df$D <- .rs$Description[.ps]
      return(.df)
    })(.g, .st)
    
    .rr <- .g@result[
      .g@result$Description == .st, 
    ]
    
    .mx <- max(
      abs(.pd$runningScore), 
      na.rm = TRUE
    )
    
    .cl <- c(
      -.mx, 
      .mx
    )
    
    .cp <- scale_color_gradient2(
      low = "#3F90C9", 
      mid = "gray90", 
      high = "#90191B", 
      midpoint = 0, 
      limits = .cl
    )
    
    .fp <- scale_fill_gradient2(
      low = "#3F90C9", 
      mid = "gray90", 
      high = "#90191B", 
      midpoint = 0, 
      limits = .cl
    )
    
    # Render Layer Phase 1
    .p1 <- ggplot(
      .pd, 
      aes(
        x = x, 
        y = runningScore, 
        color = runningScore
      )
    )
    
    .p1 <- .p1 + geom_line(
      size = 1.3
    )
    
    .p1 <- .p1 + geom_hline(
      yintercept = 0, 
      linetype = "dashed", 
      color = "black"
    )
    
    .p1 <- .p1 + .cp
    
    .p1 <- .p1 + labs(
      title = .st, 
      subtitle = paste0(
        "N=", 
        round(.rr$NES, 3), 
        ", F=", 
        signif(.rr$qvalue, 2)
      ), 
      y = "RES", 
      x = NULL
    )
    
    .p1 <- .p1 + scale_x_continuous(
      expand = c(0, 0), 
      limits = c(1, length(.v))
    )
    
    .p1 <- .p1 + theme_classic(
      base_size = 16
    )
    
    .p1 <- .p1 + theme(
      legend.position = "none", 
      panel.border = element_rect(
        colour = "black", 
        fill = NA, 
        size = 1
      ), 
      axis.text.x = element_blank(), 
      axis.ticks.x = element_blank(), 
      axis.title.y = element_text(size = 14), 
      plot.title = element_text(
        size = 16, 
        face = "bold", 
        hjust = 0.5
      ), 
      plot.subtitle = element_text(
        size = 13, 
        face = "italic", 
        hjust = 0.5
      )
    )
    
    # Render Layer Phase 2
    .p2_df <- data.frame(
      x = 1:length(.v), 
      cv = .pd$runningScore
    )
    
    .p2 <- ggplot()
    
    .p2 <- .p2 + geom_tile(
      data = .p2_df, 
      aes(
        x = x, 
        y = 0, 
        fill = cv
      ), 
      height = 1
    )
    
    .p2 <- .p2 + .fp
    
    .p2_seg <- data.frame(
      x = .pd$x[.pd$position == 1]
    )
    
    .p2 <- .p2 + geom_segment(
      data = .p2_seg, 
      aes(
        x = x, 
        xend = x, 
        y = -0.5, 
        yend = 0.5
      ), 
      color = "black", 
      size = 0.5
    )
    
    .p2 <- .p2 + scale_x_continuous(
      expand = c(0, 0), 
      limits = c(1, length(.v))
    )
    
    .p2 <- .p2 + coord_cartesian(
      ylim = c(-0.5, 0.5), 
      expand = FALSE
    )
    
    .p2 <- .p2 + theme_void()
    
    .p2 <- .p2 + theme(
      panel.border = element_rect(
        colour = "black", 
        fill = NA, 
        size = 1
      ), 
      legend.position = "none"
    )
    
    # Render Layer Phase 3
    .p3_df <- data.frame(
      x = 1:length(.v), 
      v = sort(
        .v, 
        decreasing = TRUE
      ), 
      fv = .pd$runningScore
    )
    
    .p3 <- ggplot(
      .p3_df, 
      aes(
        x = x, 
        y = v, 
        fill = fv
      )
    )
    
    .p3 <- .p3 + geom_col(
      show.legend = FALSE, 
      width = 1
    )
    
    .p3 <- .p3 + .fp
    
    .p3 <- .p3 + scale_x_continuous(
      expand = c(0, 0), 
      limits = c(1, length(.v))
    )
    
    .p3 <- .p3 + scale_y_continuous(
      limits = c(-5, 5), 
      breaks = seq(-5, 5, by = 2), 
      labels = scales::number_format(accuracy = 0.1)
    )
    
    .p3 <- .p3 + labs(
      x = "Rank", 
      y = "Metric"
    )
    
    .p3 <- .p3 + theme_classic(
      base_size = 16
    )
    
    .p3 <- .p3 + theme(
      panel.border = element_rect(
        colour = "black", 
        fill = NA, 
        size = 1
      ), 
      axis.title.x = element_text(size = 14), 
      axis.title.y = element_text(size = 14)
    )
    
    .grid_final <- plot_grid(
      .p1, 
      .p2, 
      .p3, 
      ncol = 1, 
      align = "v", 
      rel_heights = c(1.6, 0.4, 1.3)
    )
    
    return(.grid_final)
  }
  
  # ----------------------------------------------------------------------------
  # Rasterization and visual telemetry dispatch to stdout
  # ----------------------------------------------------------------------------
  
  .output_grob <- .render_sys(
    .res_g, 
    .args[4], 
    .v_stat
  )
  
  print(.output_grob)
  
  # ----------------------------------------------------------------------------
  # Final IO serialization of the evaluated topological matrix mapping 
  # to non-volatile storage. Sorts the output algorithmically prior to disk write.
  # ----------------------------------------------------------------------------
  
  .final_table <- .res_g@result %>% 
    arrange(
      qvalue
    )
    
  write.xlsx(
    .final_table, 
    file = .args[3], 
    rowNames = FALSE
  )
}

# ==============================================================================
# ==============================================================================

if (!interactive()) { 
  .run_manifold() 
}
