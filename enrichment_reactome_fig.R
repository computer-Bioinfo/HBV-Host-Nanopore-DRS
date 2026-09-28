rm(list = ls())

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(grid)
  library(ReactomePA)
  library(clusterProfiler)
  library(org.Hs.eg.db)
})


# ============================================================
# Gene-level Reactome pathway enrichment
#
# Formal manuscript version
#
# Analyses:
#   1) All differentially expressed genes      -> Figure 2e
#   2) Upregulated differentially expressed genes
#                                              -> Figure S2a
#   3) Downregulated differentially expressed genes
#                                              -> Figure S2b
#
# DEG definition:
#   adjusted P < 0.05
#   |log2FC| > 1
#
# Reactome significance:
#   adjusted P < 0.05
#
# IMPORTANT:
#   If no pathway reaches adjusted P < 0.05,
#   no formal dotplot will be generated.
# ============================================================



# ============================================================
# 0. User parameters
# ============================================================

## ------------------------------------------------------------
## Gene-level DESeq2 result
## ------------------------------------------------------------

GENE_DE_FILE <- paste0(
  "E:/GXY/HIV-HOST/HBV/trans/deseq_fig/gene_DESeq2_final1-0.05_2/",
  "DESeq2_gene_results_with_volcano_class.tsv"
)

TRANSCRIPT_DE_FILE <- paste0(
  "E:/GXY/HIV-HOST/HBV/trans/deseq_fig/transcript_DESeq2_1-0.05fig_2/",
  "transcript_DESeq2_results_with_volcano_class.tsv"
)


## ------------------------------------------------------------
## Output directory
## ------------------------------------------------------------

OUTDIR <- paste0(
  "E:/GXY/HIV-HOST/HBV/trans/",
  "Reactome_gene_level_final_1-0.05"
)

dir.create(
  OUTDIR,
  recursive = TRUE,
  showWarnings = FALSE
)


## ------------------------------------------------------------
## Differential-expression thresholds
##
## These are used only if volcano_class is absent.
## If volcano_class exists, strict UP / DOWN classes are used.
## ------------------------------------------------------------

LOG2FC_CUTOFF <- 1
PADJ_CUTOFF   <- 0.05


## ------------------------------------------------------------
## Number of significant pathways displayed
## ------------------------------------------------------------

## Figure 2e
TOP_N_ALL <- 15

## Supplementary Figure S2a/b
TOP_N_DIRECTION <- 10


## ------------------------------------------------------------
## Plot parameters
## ------------------------------------------------------------

FIG_WIDTH_MM  <- 200
FIG_HEIGHT_MM <- 190

PATHWAY_WRAP_WIDTH <- 45

FONT_FAMILY <- "sans"

TEXT_COLOR <- "#202833"
AXIS_COLOR <- "#4A4A4A"
GRID_COLOR <- "#E6E6E6"

## Smaller adjusted P = red
## Larger adjusted P  = blue
LOW_PADJ_COLOR  <- "#D95C67"
HIGH_PADJ_COLOR <- "#2C77C4"



# ============================================================
# 1. Utility functions
# ============================================================

clean_label <- function(x) {
  
  x <- as.character(x)
  x <- trimws(x)
  
  x[
    x %in% c(
      "",
      "NA",
      "NaN",
      ".",
      "-",
      "unknown",
      "Unknown",
      "NULL",
      "null"
    )
  ] <- NA_character_
  
  x
}


normalize_id <- function(x) {
  
  x <- as.character(x)
  x <- trimws(x)
  
  ## remove common prefixes
  x <- sub("^gene:", "", x)
  x <- sub("^gene-", "", x)
  
  ## remove information after |
  x <- sub("\\|.*$", "", x)
  
  ## remove Ensembl version suffix
  ## ENSG000001234.5 -> ENSG000001234
  x <- sub("\\.[0-9]+$", "", x)
  
  x[
    x %in% c(
      "",
      "NA",
      "NaN",
      ".",
      "-",
      "unknown",
      "Unknown",
      "NULL",
      "null"
    )
  ] <- NA_character_
  
  x
}


wrap_terms <- function(x, width = 45) {
  
  vapply(
    x,
    function(z) {
      paste(
        strwrap(
          z,
          width = width
        ),
        collapse = "\n"
      )
    },
    character(1)
  )
}


ratio_to_numeric <- function(x) {
  
  vapply(
    strsplit(
      as.character(x),
      "/",
      fixed = TRUE
    ),
    function(z) {
      
      if (length(z) != 2) {
        return(NA_real_)
      }
      
      numerator   <- suppressWarnings(as.numeric(z[1]))
      denominator <- suppressWarnings(as.numeric(z[2]))
      
      if (
        is.na(numerator) ||
        is.na(denominator) ||
        denominator == 0
      ) {
        return(NA_real_)
      }
      
      numerator / denominator
    },
    numeric(1)
  )
}



# ============================================================
# 2. Save publication-quality plots
# ============================================================

save_pub_plot <- function(
    plot_object,
    output_stem,
    width_mm,
    height_mm
) {
  
  ## ----------------------------------------------------------
  ## PDF
  ## ----------------------------------------------------------
  
  ggplot2::ggsave(
    filename = paste0(
      output_stem,
      ".pdf"
    ),
    plot = plot_object,
    width = width_mm,
    height = height_mm,
    units = "mm",
    device = cairo_pdf,
    bg = "white"
  )
  
  
  ## ----------------------------------------------------------
  ## PNG
  ## ----------------------------------------------------------
  
  if (capabilities("cairo")) {
    
    png(
      filename = paste0(
        output_stem,
        ".png"
      ),
      width = width_mm,
      height = height_mm,
      units = "mm",
      res = 600,
      type = "cairo-png",
      bg = "white"
    )
    
  } else {
    
    png(
      filename = paste0(
        output_stem,
        ".png"
      ),
      width = width_mm,
      height = height_mm,
      units = "mm",
      res = 600,
      bg = "white"
    )
  }
  
  print(plot_object)
  dev.off()
  
  
  ## ----------------------------------------------------------
  ## TIFF
  ## ----------------------------------------------------------
  
  if (capabilities("cairo")) {
    
    tiff(
      filename = paste0(
        output_stem,
        ".tiff"
      ),
      width = width_mm,
      height = height_mm,
      units = "mm",
      res = 600,
      compression = "lzw",
      type = "cairo",
      bg = "white"
    )
    
  } else {
    
    tiff(
      filename = paste0(
        output_stem,
        ".tiff"
      ),
      width = width_mm,
      height = height_mm,
      units = "mm",
      res = 600,
      compression = "lzw",
      bg = "white"
    )
  }
  
  print(plot_object)
  dev.off()
}



# ============================================================
# 3. Strict DEG classification
# ============================================================

add_de_direction <- function(df) {
  
  if (!("log2FoldChange" %in% colnames(df))) {
    stop(
      "Input gene table does not contain log2FoldChange."
    )
  }
  
  if (!("padj" %in% colnames(df))) {
    stop(
      "Input gene table does not contain padj."
    )
  }
  
  
  ## ----------------------------------------------------------
  ## Prefer existing volcano_class
  ##
  ## UP / DOWN should already correspond to:
  ## adjusted P < 0.05
  ## |log2FC| > 1
  ## ----------------------------------------------------------
  
  if ("volcano_class" %in% colnames(df)) {
    
    df <- df |>
      dplyr::mutate(
        
        volcano_class =
          as.character(volcano_class),
        
        de_direction =
          dplyr::case_when(
            
            volcano_class == "UP" ~
              "UP",
            
            volcano_class == "DOWN" ~
              "DOWN",
            
            TRUE ~
              "non-DE"
          )
      )
    
  } else {
    
    ## --------------------------------------------------------
    ## Fallback classification
    ## --------------------------------------------------------
    
    df <- df |>
      dplyr::mutate(
        
        de_direction =
          dplyr::case_when(
            
            !is.na(padj) &
              padj < PADJ_CUTOFF &
              is.finite(log2FoldChange) &
              log2FoldChange > LOG2FC_CUTOFF ~
              "UP",
            
            !is.na(padj) &
              padj < PADJ_CUTOFF &
              is.finite(log2FoldChange) &
              log2FoldChange < -LOG2FC_CUTOFF ~
              "DOWN",
            
            TRUE ~
              "non-DE"
          )
      )
  }
  
  df
}



get_de_subset <- function(
    df,
    direction = c(
      "ALL",
      "UP",
      "DOWN"
    )
) {
  
  direction <- match.arg(direction)
  
  if (direction == "ALL") {
    
    df |>
      dplyr::filter(
        de_direction %in% c(
          "UP",
          "DOWN"
        )
      )
    
  } else {
    
    df |>
      dplyr::filter(
        de_direction == direction
      )
  }
}



# ============================================================
# 4. Gene-ID candidate construction
# ============================================================

make_empty_candidate <- function() {
  
  data.frame(
    original_id = character(),
    cleaned_id = character(),
    candidate_type = character(),
    stringsAsFactors = FALSE
  )
}



make_one_candidate <- function(
    ids,
    candidate_type
) {
  
  ids <- clean_label(ids)
  
  ids <- ids[
    !is.na(ids) &
      ids != ""
  ]
  
  if (length(ids) == 0) {
    return(
      make_empty_candidate()
    )
  }
  
  data.frame(
    original_id = ids,
    cleaned_id = ids,
    candidate_type =
      rep(
        candidate_type,
        length(ids)
      ),
    stringsAsFactors = FALSE
  )
}



make_gene_candidate_table <- function(df) {
  
  out <- list()
  
  
  ## ----------------------------------------------------------
  ## 1. gene_name as SYMBOL
  ## ----------------------------------------------------------
  
  if ("gene_name" %in% colnames(df)) {
    
    symbol_from_name <-
      clean_label(
        df$gene_name
      )
    
    symbol_from_name <-
      symbol_from_name[
        !is.na(symbol_from_name) &
          !grepl(
            "^ENSG[0-9]+",
            symbol_from_name
          ) &
          !grepl(
            "^[0-9]+$",
            symbol_from_name
          )
      ]
    
    out[["gene_name_SYMBOL"]] <-
      make_one_candidate(
        ids = symbol_from_name,
        candidate_type = "SYMBOL"
      )
  }
  
  
  ## ----------------------------------------------------------
  ## 2. gene_id:
  ## ENSEMBL / SYMBOL / ENTREZID
  ## ----------------------------------------------------------
  
  if ("gene_id" %in% colnames(df)) {
    
    gene_id_clean <-
      normalize_id(
        df$gene_id
      )
    
    
    ## ENSEMBL
    ensembl_ids <-
      gene_id_clean[
        !is.na(gene_id_clean) &
          grepl(
            "^ENSG[0-9]+",
            gene_id_clean
          )
      ]
    
    
    ## ENTREZID
    entrez_ids <-
      gene_id_clean[
        !is.na(gene_id_clean) &
          grepl(
            "^[0-9]+$",
            gene_id_clean
          )
      ]
    
    
    ## SYMBOL
    symbol_ids <-
      gene_id_clean[
        !is.na(gene_id_clean) &
          !grepl(
            "^ENSG[0-9]+",
            gene_id_clean
          ) &
          !grepl(
            "^[0-9]+$",
            gene_id_clean
          )
      ]
    
    
    out[["gene_id_ENSEMBL"]] <-
      make_one_candidate(
        ids = ensembl_ids,
        candidate_type = "ENSEMBL"
      )
    
    out[["gene_id_SYMBOL"]] <-
      make_one_candidate(
        ids = symbol_ids,
        candidate_type = "SYMBOL"
      )
    
    out[["gene_id_ENTREZID"]] <-
      make_one_candidate(
        ids = entrez_ids,
        candidate_type = "ENTREZID"
      )
  }
  
  
  candidate_df <-
    dplyr::bind_rows(out)
  
  
  if (nrow(candidate_df) == 0) {
    return(
      make_empty_candidate()
    )
  }
  
  
  candidate_df |>
    dplyr::filter(
      !is.na(cleaned_id),
      cleaned_id != ""
    ) |>
    dplyr::distinct(
      cleaned_id,
      candidate_type,
      .keep_all = TRUE
    )
}



# ============================================================
# 5. Safe ID conversion
# ============================================================

safe_bitr <- function(
    ids,
    from_type
) {
  
  ids <- unique(ids)
  
  ids <- ids[
    !is.na(ids) &
      ids != ""
  ]
  
  if (length(ids) == 0) {
    return(
      data.frame()
    )
  }
  
  
  result <- tryCatch(
    
    {
      
      suppressMessages(
        
        clusterProfiler::bitr(
          ids,
          fromType = from_type,
          toType = c(
            "ENTREZID",
            "SYMBOL"
          ),
          OrgDb = org.Hs.eg.db
        )
        
      )
      
    },
    
    error = function(e) {
      
      warning(
        "bitr failed for ",
        from_type,
        ": ",
        conditionMessage(e)
      )
      
      data.frame()
    }
  )
  
  
  if (
    is.null(result) ||
    nrow(result) == 0
  ) {
    return(
      data.frame()
    )
  }
  
  result
}



map_candidates_to_entrez <- function(candidate_df) {
  
  if (nrow(candidate_df) == 0) {
    
    return(
      data.frame(
        cleaned_id = character(),
        candidate_type = character(),
        ENTREZID = character(),
        SYMBOL = character(),
        stringsAsFactors = FALSE
      )
    )
  }
  
  
  mapped_list <- list()
  
  
  ## ----------------------------------------------------------
  ## SYMBOL
  ## ----------------------------------------------------------
  
  symbol_ids <-
    candidate_df |>
    dplyr::filter(
      candidate_type == "SYMBOL"
    ) |>
    dplyr::pull(
      cleaned_id
    ) |>
    unique()
  
  
  mapped_symbol <-
    safe_bitr(
      symbol_ids,
      "SYMBOL"
    )
  
  
  if (nrow(mapped_symbol) > 0) {
    
    mapped_list[["SYMBOL"]] <-
      mapped_symbol |>
      dplyr::mutate(
        candidate_type = "SYMBOL",
        cleaned_id = SYMBOL
      )
  }
  
  
  ## ----------------------------------------------------------
  ## ENSEMBL
  ## ----------------------------------------------------------
  
  ensembl_ids <-
    candidate_df |>
    dplyr::filter(
      candidate_type == "ENSEMBL"
    ) |>
    dplyr::pull(
      cleaned_id
    ) |>
    unique()
  
  
  mapped_ensembl <-
    safe_bitr(
      ensembl_ids,
      "ENSEMBL"
    )
  
  
  if (nrow(mapped_ensembl) > 0) {
    
    mapped_list[["ENSEMBL"]] <-
      mapped_ensembl |>
      dplyr::mutate(
        candidate_type = "ENSEMBL",
        cleaned_id = ENSEMBL
      )
  }
  
  
  ## ----------------------------------------------------------
  ## ENTREZID
  ## ----------------------------------------------------------
  
  entrez_ids <-
    candidate_df |>
    dplyr::filter(
      candidate_type == "ENTREZID"
    ) |>
    dplyr::pull(
      cleaned_id
    ) |>
    unique()
  
  
  if (length(entrez_ids) > 0) {
    
    mapped_list[["ENTREZID"]] <-
      data.frame(
        ENTREZID = entrez_ids,
        SYMBOL = NA_character_,
        candidate_type = "ENTREZID",
        cleaned_id = entrez_ids,
        stringsAsFactors = FALSE
      )
  }
  
  
  mapped <-
    dplyr::bind_rows(
      mapped_list
    )
  
  
  if (nrow(mapped) == 0) {
    
    return(
      data.frame(
        cleaned_id = character(),
        candidate_type = character(),
        ENTREZID = character(),
        SYMBOL = character(),
        stringsAsFactors = FALSE
      )
    )
  }
  
  
  mapped |>
    dplyr::select(
      cleaned_id,
      candidate_type,
      ENTREZID,
      SYMBOL
    ) |>
    dplyr::filter(
      !is.na(ENTREZID),
      ENTREZID != ""
    ) |>
    dplyr::distinct(
      ENTREZID,
      .keep_all = TRUE
    )
}



map_gene_df_to_entrez <- function(
    df,
    output_prefix
) {
  
  candidate_df <-
    make_gene_candidate_table(
      df
    )
  
  mapped_df <-
    map_candidates_to_entrez(
      candidate_df
    )
  
  
  ## ----------------------------------------------------------
  ## Save candidate IDs
  ## ----------------------------------------------------------
  
  readr::write_tsv(
    candidate_df,
    file.path(
      OUTDIR,
      paste0(
        output_prefix,
        "_candidate_gene_ids.tsv"
      )
    )
  )
  
  
  ## ----------------------------------------------------------
  ## Save mapped ENTREZ IDs
  ## ----------------------------------------------------------
  
  readr::write_tsv(
    mapped_df,
    file.path(
      OUTDIR,
      paste0(
        output_prefix,
        "_mapped_entrez_ids.tsv"
      )
    )
  )
  
  
  mapped_df
}



# ============================================================
# 6. Integer Count legend breaks
# ============================================================

make_integer_count_breaks <- function(
    count_vector,
    n_breaks = 4
) {
  
  x <-
    count_vector[
      is.finite(
        count_vector
      )
    ]
  
  if (length(x) == 0) {
    return(NULL)
  }
  
  
  min_count <- min(x)
  max_count <- max(x)
  
  
  if (min_count == max_count) {
    return(
      as.integer(min_count)
    )
  }
  
  
  breaks <-
    round(
      seq(
        min_count,
        max_count,
        length.out = n_breaks
      )
    )
  
  
  sort(
    unique(
      as.integer(breaks)
    )
  )
}



# ============================================================
# 7. Reactome enrichment + dotplot
# ============================================================

run_reactome_enrichment <- function(
    foreground_df,
    background_df,
    output_prefix,
    top_n_show = 10,
    plot_title = NULL
) {
  
  cat(
    "\n============================================================\n"
  )
  
  cat(
    "Running Reactome: ",
    output_prefix,
    "\n",
    sep = ""
  )
  
  cat(
    "============================================================\n"
  )
  
  
  ## ----------------------------------------------------------
  ## Check foreground
  ## ----------------------------------------------------------
  
  if (
    is.null(foreground_df) ||
    nrow(foreground_df) == 0
  ) {
    
    message(
      output_prefix,
      ": foreground is empty; skipped."
    )
    
    return(NULL)
  }
  
  
  ## ----------------------------------------------------------
  ## ID mapping
  ## ----------------------------------------------------------
  
  fg_mapped <-
    map_gene_df_to_entrez(
      df = foreground_df,
      output_prefix =
        paste0(
          output_prefix,
          "_foreground"
        )
    )
  
  
  bg_mapped <-
    map_gene_df_to_entrez(
      df = background_df,
      output_prefix =
        paste0(
          output_prefix,
          "_background"
        )
    )
  
  
  fg_entrez <-
    unique(
      fg_mapped$ENTREZID
    )
  
  bg_entrez <-
    unique(
      bg_mapped$ENTREZID
    )
  
  
  fg_entrez <-
    fg_entrez[
      !is.na(fg_entrez) &
        fg_entrez != ""
    ]
  
  bg_entrez <-
    bg_entrez[
      !is.na(bg_entrez) &
        bg_entrez != ""
    ]
  
  
  ## ----------------------------------------------------------
  ## Strictly restrict foreground to analysis background
  ## ----------------------------------------------------------
  
  fg_before_intersection <-
    length(
      fg_entrez
    )
  
  fg_entrez <-
    intersect(
      fg_entrez,
      bg_entrez
    )
  
  
  message(
    output_prefix,
    ": foreground mapped ENTREZ before background restriction = ",
    fg_before_intersection
  )
  
  message(
    output_prefix,
    ": foreground mapped ENTREZ in background = ",
    length(fg_entrez)
  )
  
  message(
    output_prefix,
    ": background mapped ENTREZ = ",
    length(bg_entrez)
  )
  
  
  ## ----------------------------------------------------------
  ## Minimum usable input
  ## ----------------------------------------------------------
  
  if (length(fg_entrez) < 5) {
    
    warning(
      output_prefix,
      ": fewer than 5 foreground ENTREZ genes after mapping; skipped."
    )
    
    return(NULL)
  }
  
  
  if (length(bg_entrez) < 10) {
    
    warning(
      output_prefix,
      ": fewer than 10 background ENTREZ genes; skipped."
    )
    
    return(NULL)
  }
  
  
  ## ----------------------------------------------------------
  ## Reactome over-representation analysis
  ## ----------------------------------------------------------
  
  enrich_obj <-
    ReactomePA::enrichPathway(
      
      gene = fg_entrez,
      
      universe = bg_entrez,
      
      organism = "human",
      
      ## Keep all raw enrichment results here.
      ## Formal significance is applied below.
      pvalueCutoff = 1,
      
      pAdjustMethod = "BH",
      
      qvalueCutoff = 1,
      
      readable = TRUE
    )
  
  
  enrich_df <-
    as.data.frame(
      enrich_obj
    )
  
  
  ## ----------------------------------------------------------
  ## Save all Reactome results
  ## ----------------------------------------------------------
  
  readr::write_tsv(
    enrich_df,
    file.path(
      OUTDIR,
      paste0(
        output_prefix,
        "_Reactome_enrichment_all.tsv"
      )
    )
  )
  
  
  if (nrow(enrich_df) == 0) {
    
    message(
      output_prefix,
      ": no Reactome enrichment results."
    )
    
    return(NULL)
  }
  
  
  ## ----------------------------------------------------------
  ## Formal significance:
  ## adjusted P < 0.05
  ## ----------------------------------------------------------
  
  enrich_sig_df <-
    enrich_df |>
    dplyr::filter(
      !is.na(p.adjust),
      p.adjust < PADJ_CUTOFF
    ) |>
    dplyr::arrange(
      p.adjust
    )
  
  
  ## ----------------------------------------------------------
  ## Save significant pathways
  ## ----------------------------------------------------------
  
  readr::write_tsv(
    enrich_sig_df,
    file.path(
      OUTDIR,
      paste0(
        output_prefix,
        "_Reactome_enrichment_significant.tsv"
      )
    )
  )
  
  
  message(
    output_prefix,
    ": significant pathways with adjusted P < ",
    PADJ_CUTOFF,
    " = ",
    nrow(enrich_sig_df)
  )
  
  
  ## ----------------------------------------------------------
  ## IMPORTANT:
  ## No significant pathway = no formal dotplot
  ## ----------------------------------------------------------
  
  if (nrow(enrich_sig_df) == 0) {
    
    message(
      output_prefix,
      ": no pathway reached adjusted P < ",
      PADJ_CUTOFF,
      "; formal dotplot was not generated."
    )
    
    return(
      list(
        enrichment_all = enrich_df,
        enrichment_significant = enrich_sig_df,
        plot_data = NULL,
        plot = NULL,
        n_foreground = length(fg_entrez),
        n_background = length(bg_entrez)
      )
    )
  }
  
  
  ## ----------------------------------------------------------
  ## Select top significant pathways
  ##
  ## Ranking criterion:
  ## smallest adjusted P
  ## ----------------------------------------------------------
  
  plot_df <-
    enrich_sig_df |>
    dplyr::slice_head(
      n = top_n_show
    ) |>
    dplyr::mutate(
      
      GeneRatio_num =
        ratio_to_numeric(
          GeneRatio
        ),
      
      Description_wrapped =
        wrap_terms(
          Description,
          width =
            PATHWAY_WRAP_WIDTH
        )
    )
  
  
  ## ----------------------------------------------------------
  ## Plot order
  ##
  ## Keep selected pathways but order vertically according
  ## to Gene Ratio, consistent with the current figure style.
  ## ----------------------------------------------------------
  
  plot_df <-
    plot_df |>
    dplyr::arrange(
      GeneRatio_num
    )
  
  
  plot_df$Description_wrapped <-
    factor(
      plot_df$Description_wrapped,
      levels =
        plot_df$Description_wrapped
    )
  
  
  ## ----------------------------------------------------------
  ## Save exact plotting data
  ## ----------------------------------------------------------
  
  readr::write_tsv(
    plot_df,
    file.path(
      OUTDIR,
      paste0(
        output_prefix,
        "_Reactome_dotplot_data.tsv"
      )
    )
  )
  
  
  ## ----------------------------------------------------------
  ## Integer Count legend
  ## ----------------------------------------------------------
  
  count_breaks <-
    make_integer_count_breaks(
      plot_df$Count,
      n_breaks = 4
    )
  
  
  ## ----------------------------------------------------------
  ## Dotplot
  ## ----------------------------------------------------------
  
  p <-
    ggplot2::ggplot(
      
      plot_df,
      
      ggplot2::aes(
        x = GeneRatio_num,
        y = Description_wrapped
      )
      
    ) +
    
    ggplot2::geom_point(
      
      ggplot2::aes(
        size = Count,
        color = p.adjust
      ),
      
      shape = 16,
      alpha = 0.95
    ) +
    
    ggplot2::scale_color_gradient(
      
      low = LOW_PADJ_COLOR,
      
      high = HIGH_PADJ_COLOR,
      
      name = "p.adjust"
    ) +
    
    ggplot2::scale_size_continuous(
      
      name = "Count",
      
      range = c(
        2.4,
        6.8
      ),
      
      breaks = count_breaks
    ) +
    
    ggplot2::guides(
      
      color =
        ggplot2::guide_colorbar(
          order = 1,
          title.position = "top"
        ),
      
      size =
        ggplot2::guide_legend(
          order = 2,
          title.position = "top",
          override.aes =
            list(
              shape = 16,
              color = "black",
              alpha = 1
            )
        )
    ) +
    
    ggplot2::scale_x_continuous(
      
      expand =
        ggplot2::expansion(
          mult = c(
            0.05,
            0.08
          )
        )
    ) +
    
    ggplot2::labs(
      
      x = "Gene Ratio",
      
      y = NULL,
      
      title = plot_title
    ) +
    
    ggplot2::theme_bw(
      
      base_size = 10,
      
      base_family =
        FONT_FAMILY
    ) +
    
    ggplot2::theme(
      
      plot.title =
        ggplot2::element_text(
          size = 10,
          face = "bold",
          hjust = 0.5,
          color = TEXT_COLOR
        ),
      
      axis.title.x =
        ggplot2::element_text(
          size = 18,
          color = "#111111",
          margin =
            ggplot2::margin(
              t = 5
            )
        ),
      
      axis.text.x =
        ggplot2::element_text(
          size = 10,
          color = TEXT_COLOR
        ),
      
      axis.text.y =
        ggplot2::element_text(
          size = 12,
          color = "#111111",
          lineheight = 0.95
        ),
      
      panel.grid.major =
        ggplot2::element_line(
          color = GRID_COLOR,
          linewidth = 0.35
        ),
      
      panel.grid.minor =
        ggplot2::element_blank(),
      
      panel.border =
        ggplot2::element_rect(
          color = AXIS_COLOR,
          fill = NA,
          linewidth = 0.80
        ),
      
      legend.position =
        "right",
      
      legend.title =
        ggplot2::element_text(
          size = 10,
          color = TEXT_COLOR
        ),
      
      legend.text =
        ggplot2::element_text(
          size = 9,
          color = TEXT_COLOR
        ),
      
      legend.key.height =
        grid::unit(
          4.0,
          "mm"
        ),
      
      legend.key.width =
        grid::unit(
          4.0,
          "mm"
        ),
      
      legend.box.spacing =
        grid::unit(
          5,
          "mm"
        ),
      
      plot.margin =
        ggplot2::margin(
          t = 6,
          r = 10,
          b = 6,
          l = 10,
          unit = "mm"
        )
    )
  
  
  ## ----------------------------------------------------------
  ## Save figure
  ## ----------------------------------------------------------
  
  save_pub_plot(
    
    plot_object = p,
    
    output_stem =
      file.path(
        OUTDIR,
        paste0(
          output_prefix,
          "_Reactome_dotplot"
        )
      ),
    
    width_mm =
      FIG_WIDTH_MM,
    
    height_mm =
      FIG_HEIGHT_MM
  )
  
  
  ## ----------------------------------------------------------
  ## Return results
  ## ----------------------------------------------------------
  
  list(
    
    enrichment_all =
      enrich_df,
    
    enrichment_significant =
      enrich_sig_df,
    
    plot_data =
      plot_df,
    
    plot =
      p,
    
    n_foreground =
      length(fg_entrez),
    
    n_background =
      length(bg_entrez)
  )
}



# ============================================================
# 8. Read gene-level DESeq2 results
# ============================================================

gene_df <-
  readr::read_tsv(
    GENE_DE_FILE,
    show_col_types = FALSE
  )


## ------------------------------------------------------------
## Ensure gene_id column exists
## ------------------------------------------------------------

if (!("gene_id" %in% colnames(gene_df))) {
  
  warning(
    "gene_id was not found; the first column is being renamed to gene_id."
  )
  
  colnames(gene_df)[1] <-
    "gene_id"
}


## ------------------------------------------------------------
## Ensure gene_name exists
## ------------------------------------------------------------

if (!("gene_name" %in% colnames(gene_df))) {
  
  gene_df$gene_name <-
    NA_character_
}


## ------------------------------------------------------------
## Clean and classify
## ------------------------------------------------------------

gene_df <-
  gene_df |>
  dplyr::mutate(
    
    gene_id =
      clean_label(
        gene_id
      ),
    
    gene_name =
      clean_label(
        gene_name
      )
  ) |>
  add_de_direction()



# ============================================================
# 9. Sanity check: DEG classification
# ============================================================

cat(
  "\nGene-level DE classification:\n"
)

print(
  table(
    gene_df$de_direction,
    useNA = "ifany"
  )
)


if ("volcano_class" %in% colnames(gene_df)) {
  
  cat(
    "\nOriginal volcano_class:\n"
  )
  
  print(
    table(
      gene_df$volcano_class,
      useNA = "ifany"
    )
  )
}


## ------------------------------------------------------------
## Save classified gene table
## ------------------------------------------------------------

readr::write_tsv(
  
  gene_df,
  
  file.path(
    OUTDIR,
    "gene_DESeq2_input_with_DE_classification.tsv"
  )
)



# ============================================================
# 10. Define analysis-specific background and foreground
# ============================================================

## ------------------------------------------------------------
## Background
##
## All genes entering the gene-level differential-expression
## result table with an estimable log2FoldChange.
##
## This preserves the analysis-specific gene universe.
## ------------------------------------------------------------

gene_background <-
  gene_df |>
  dplyr::filter(
    !is.na(log2FoldChange),
    is.finite(log2FoldChange)
  )


## ------------------------------------------------------------
## All DEGs
## ------------------------------------------------------------

gene_deg_all <-
  get_de_subset(
    gene_df,
    direction = "ALL"
  )


## ------------------------------------------------------------
## Upregulated DEGs
## ------------------------------------------------------------

gene_deg_up <-
  get_de_subset(
    gene_df,
    direction = "UP"
  )


## ------------------------------------------------------------
## Downregulated DEGs
## ------------------------------------------------------------

gene_deg_down <-
  get_de_subset(
    gene_df,
    direction = "DOWN"
  )



# ============================================================
# 11. Save input gene sets
# ============================================================

readr::write_tsv(
  
  gene_background,
  
  file.path(
    OUTDIR,
    "Gene_background_input.tsv"
  )
)


readr::write_tsv(
  
  gene_deg_all,
  
  file.path(
    OUTDIR,
    "Gene_DEG_all_input.tsv"
  )
)


readr::write_tsv(
  
  gene_deg_up,
  
  file.path(
    OUTDIR,
    "Gene_DEG_up_input.tsv"
  )
)


readr::write_tsv(
  
  gene_deg_down,
  
  file.path(
    OUTDIR,
    "Gene_DEG_down_input.tsv"
  )
)



# ============================================================
# 12. Input summary
# ============================================================

input_summary <-
  data.frame(
    
    set = c(
      "Gene_background",
      "Gene_DEG_all",
      "Gene_DEG_up",
      "Gene_DEG_down"
    ),
    
    input_rows = c(
      nrow(gene_background),
      nrow(gene_deg_all),
      nrow(gene_deg_up),
      nrow(gene_deg_down)
    ),
    
    stringsAsFactors = FALSE
  )


readr::write_tsv(
  
  input_summary,
  
  file.path(
    OUTDIR,
    "Reactome_gene_input_summary.tsv"
  )
)


cat(
  "\nReactome input summary:\n"
)

print(
  input_summary
)



# ============================================================
# 13. Figure 2e
# All differentially expressed genes
# ============================================================

result_gene_all <-
  run_reactome_enrichment(
    
    foreground_df =
      gene_deg_all,
    
    background_df =
      gene_background,
    
    output_prefix =
      "Gene_DEG_all",
    
    ## Figure 2e:
    ## keep 15 pathways unless you decide to reduce it to 10.
    top_n_show =
      TOP_N_ALL,
    
    plot_title =
      NULL
  )



# ============================================================
# 14. Supplementary Figure S2a
# Upregulated DEGs
# ============================================================

result_gene_up <-
  run_reactome_enrichment(
    
    foreground_df =
      gene_deg_up,
    
    background_df =
      gene_background,
    
    output_prefix =
      "Gene_DEG_up",
    
    ## Figure S2a:
    ## top 10 significant pathways
    top_n_show =
      TOP_N_DIRECTION,
    
    plot_title =
      NULL
  )



# ============================================================
# 15. Supplementary Figure S2b
# Downregulated DEGs
# ============================================================

result_gene_down <-
  run_reactome_enrichment(
    
    foreground_df =
      gene_deg_down,
    
    background_df =
      gene_background,
    
    output_prefix =
      "Gene_DEG_down",
    
    ## Figure S2b:
    ## top 10 significant pathways
    top_n_show =
      TOP_N_DIRECTION,
    
    plot_title =
      NULL
  )



# ============================================================
# 16. Final Reactome summary
# ============================================================

get_result_summary <- function(
    result_object,
    set_name
) {
  
  if (is.null(result_object)) {
    
    return(
      data.frame(
        set = set_name,
        mapped_foreground = NA_integer_,
        mapped_background = NA_integer_,
        n_reactome_terms = 0L,
        n_significant_terms = 0L,
        n_terms_shown = 0L,
        stringsAsFactors = FALSE
      )
    )
  }
  
  
  data.frame(
    
    set =
      set_name,
    
    mapped_foreground =
      result_object$n_foreground,
    
    mapped_background =
      result_object$n_background,
    
    n_reactome_terms =
      nrow(
        result_object$enrichment_all
      ),
    
    n_significant_terms =
      nrow(
        result_object$enrichment_significant
      ),
    
    n_terms_shown =
      if (
        is.null(
          result_object$plot_data
        )
      ) {
        0L
      } else {
        nrow(
          result_object$plot_data
        )
      },
    
    stringsAsFactors = FALSE
  )
}


reactome_summary <-
  dplyr::bind_rows(
    
    get_result_summary(
      result_gene_all,
      "Gene_DEG_all"
    ),
    
    get_result_summary(
      result_gene_up,
      "Gene_DEG_up"
    ),
    
    get_result_summary(
      result_gene_down,
      "Gene_DEG_down"
    )
  )


readr::write_tsv(
  
  reactome_summary,
  
  file.path(
    OUTDIR,
    "Reactome_gene_level_final_summary.tsv"
  )
)


cat(
  "\nFinal Reactome summary:\n"
)

print(
  reactome_summary
)



# ============================================================
# 17. Final sanity checks
# ============================================================

cat(
  "\n============================================================\n"
)

cat(
  "Final DEG counts\n"
)

cat(
  "============================================================\n"
)


cat(
  "All DEGs: ",
  nrow(gene_deg_all),
  "\n",
  sep = ""
)

cat(
  "Upregulated DEGs: ",
  nrow(gene_deg_up),
  "\n",
  sep = ""
)

cat(
  "Downregulated DEGs: ",
  nrow(gene_deg_down),
  "\n",
  sep = ""
)


cat(
  "\nCheck: UP + DOWN = "
)

cat(
  nrow(gene_deg_up) +
    nrow(gene_deg_down),
  "\n"
)


if (
  nrow(gene_deg_all) !=
  nrow(gene_deg_up) +
  nrow(gene_deg_down)
) {
  
  warning(
    "DEG count mismatch: Gene_DEG_all is not equal to UP + DOWN."
  )
}



# ============================================================
# 18. Done
# ============================================================

message(
  "Done."
)

message(
  "Output directory: ",
  OUTDIR
)

message(
  ""
)

message(
  "Main manuscript figure:"
)

message(
  "  Figure 2e:"
)

message(
  "  Gene_DEG_all_Reactome_dotplot.pdf/png/tiff"
)

message(
  ""
)

message(
  "Supplementary figures:"
)

message(
  "  Figure S2a:"
)

message(
  "  Gene_DEG_up_Reactome_dotplot.pdf/png/tiff"
)

message(
  "  Figure S2b:"
)

message(
  "  Gene_DEG_down_Reactome_dotplot.pdf/png/tiff"
)

message(
  ""
)

message(
  "Important:"
)

message(
  "Only pathways with adjusted P < 0.05 are eligible for formal plotting."
)

message(
  "If no significant pathway is detected, no dotplot is generated."
)