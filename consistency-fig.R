#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tibble)
  library(ggplot2)
  library(pheatmap)
  library(ggforce)
  library(grid)
})
if (.Platform$OS.type == "windows") {
  grDevices::windowsFonts(
    Arial = grDevices::windowsFont("Arial")
  )
}
## =========================================================
## Figure 1c — 一致性分析投稿版
##
## 与 Figure 1b 统一：
##   1. Mock：#9DBDD9
##   2. HBV： #E6A0A2
##   3. 字体：sans（避免 Windows Arial 字体注册警告）
##   4. 主面板尺寸：120 × 85 mm
##   5. 坐标轴标题 9 pt，刻度 8 pt
##   6. 面板边框 0.62，箱线/点线条统一
##   7. 不在单独面板内添加标题和面板编号
##   8. 同时输出 PDF、600 dpi PNG 和 600 dpi TIFF
##
## 分析逻辑与原脚本一致：
##   - counts + TPM 双重过滤
##   - log2(TPM + 1)
##   - Spearman 相关性热图
##   - PCA
##   - 组内/组间相关性比较
## =========================================================


## =========================================================
## 0. 输入与输出路径
## =========================================================

TRANSCRIPT_TPM_FILE <- paste0(
  "E:/GXY/HIV-HOST/HBV/trans/plc_Mock_vs_HBV/",
  "plc_Mock_vs_HBV/",
  "plc_Mock_vs_HBV.gene_grouped_file_name_tpm.tsv"
)

TRANSCRIPT_COUNT_FILE <- paste0(
  "E:/GXY/HIV-HOST/HBV/trans/plc_Mock_vs_HBV/",
  "plc_Mock_vs_HBV/",
  "plc_Mock_vs_HBV.gene_grouped_file_name_counts.tsv"
)

OUTDIR <- paste0(
  "E:/GXY/HIV-HOST/HBV/trans/",
  "consistency_discoveredgene_level_fig"
)

dir.create(
  OUTDIR,
  showWarnings = FALSE,
  recursive = TRUE
)


## =========================================================
## 1. 样本信息
## =========================================================

## 必须与 IsoQuant 表格中的列名完全一致
sample_cols <- c(
  "mock1",
  "mock2",
  "mock3",
  "HBV-PLC241205",
  "HBV-PLC241230",
  "HBV-PLC250226"
)

group_info <- data.frame(
  sample = sample_cols,
  group = c(
    "Mock", "Mock", "Mock",
    "HBV", "HBV", "HBV"
  ),
  display_label = c(
    "Mock Rep1", "Mock Rep.2", "Mock Rep.3",
    "HBV Rep.1", "HBV Rep.2", "HBV Rep.3"
  ),
  stringsAsFactors = FALSE
)

group_info$group <- factor(
  group_info$group,
  levels = c("Mock", "HBV")
)


## =========================================================
## 2. Figure 1 统一视觉参数
## =========================================================

FONT_FAMILY <- "Arial"

MOCK_COLOR <- "#9DBDD9"
HBV_COLOR  <- "#E6A0A2"

GROUP_COLORS <- c(
  "Mock" = MOCK_COLOR,
  "HBV"  = HBV_COLOR
)

AXIS_COLOR <- "#414141"
TEXT_COLOR <- "#2F3741"
BOX_BORDER_COLOR <- "#404040"
BETWEEN_COLOR <- "#B8B8B8"

## 与 Figure 1b 完全统一的字体和线条规格
AXIS_TITLE_SIZE <- 9.0
AXIS_TEXT_SIZE <- 8.0
PANEL_BORDER_WIDTH <- 1.2
AXIS_TICK_WIDTH <- 0.7
AXIS_TICK_LENGTH_MM <- 1.5

## Figure 1b 主面板规格
MAIN_WIDTH_MM  <- 120
MAIN_HEIGHT_MM <- 85

## 相关性热图近似方形
HEATMAP_WIDTH_MM  <- 112
HEATMAP_HEIGHT_MM <- 100

## 相关性箱线图
COR_BOX_WIDTH_MM  <- MAIN_WIDTH_MM
COR_BOX_HEIGHT_MM <- MAIN_HEIGHT_MM


## =========================================================
## 3. 过滤参数
## =========================================================

MIN_COUNT <- 10
MIN_COUNT_SAMPLES <- 3

MIN_TPM <- 1
MIN_TPM_SAMPLES <- 3

#MIN_COUNT <- 5
#MIN_COUNT_SAMPLES <- 3

#MIN_TPM <- 1
#MIN_TPM_SAMPLES <- 3

## =========================================================
## 4. 投稿版 ggplot 主题
## =========================================================

theme_figure1 <- function() {
  
  theme_classic(
    base_size = 8.5,
    base_family = FONT_FAMILY
  ) +
    
    theme(
      plot.title = element_blank(),
      
      legend.title = element_blank(),
      
      legend.text = element_text(
        family = FONT_FAMILY,
        size = 7.5,
        color = TEXT_COLOR
      ),
      
      legend.position = "none",
      
      axis.title.x = element_text(
        family = FONT_FAMILY,
        face = "plain",
        size = AXIS_TITLE_SIZE,
        color = "#222222",
        margin = margin(t = 5)
      ),
      
      axis.title.y = element_text(
        family = FONT_FAMILY,
        face = "plain",
        size = AXIS_TITLE_SIZE,
        color = "#222222",
        margin = margin(r = 5)
      ),
      
      axis.text.x = element_text(
        family = FONT_FAMILY,
        face = "plain",
        size = AXIS_TEXT_SIZE,
        color = TEXT_COLOR,
        margin = margin(t = 3)
      ),
      
      axis.text.y = element_text(
        family = FONT_FAMILY,
        face = "plain",
        size = AXIS_TEXT_SIZE,
        color = TEXT_COLOR
      ),
      
      axis.line = element_blank(),
      
      axis.ticks = element_line(
        color = AXIS_COLOR,
        linewidth = AXIS_TICK_WIDTH
      ),
      
      axis.ticks.length = grid::unit(
        AXIS_TICK_LENGTH_MM,
        "mm"
      ),
      
      panel.border = element_rect(
        color = AXIS_COLOR,
        fill = NA,
        linewidth = PANEL_BORDER_WIDTH
      ),
      
      panel.grid = element_blank(),
      
      plot.margin = margin(
        t = 4,
        r = 4,
        b = 3,
        l = 4,
        unit = "mm"
      )
    )
}


## =========================================================
## 5. 图形保存函数：不依赖 ragg
## =========================================================

save_ggplot_submission <- function(
    plot_object,
    output_stem,
    width_mm,
    height_mm
) {
  
  pdf_file <- paste0(
    output_stem,
    ".pdf"
  )
  
  png_file <- paste0(
    output_stem,
    ".png"
  )
  
  tiff_file <- paste0(
    output_stem,
    ".tiff"
  )
  
  ## 矢量 PDF
  ggsave(
    filename = pdf_file,
    plot = plot_object,
    width = width_mm,
    height = height_mm,
    units = "mm",
    device = cairo_pdf,
    bg = "white"
  )
  
  ## 600 dpi PNG
  if (capabilities("cairo")) {
    
    grDevices::png(
      filename = png_file,
      width = width_mm,
      height = height_mm,
      units = "mm",
      res = 800,
      type = "cairo-png",
      bg = "white",
      family = FONT_FAMILY
    )
    
  } else {
    
    grDevices::png(
      filename = png_file,
      width = width_mm,
      height = height_mm,
      units = "mm",
      res = 800,
      bg = "white"
    )
  }
  
  print(plot_object)
  invisible(dev.off())
  
  ## 600 dpi TIFF
  if (capabilities("cairo")) {
    
    grDevices::tiff(
      filename = tiff_file,
      width = width_mm,
      height = height_mm,
      units = "mm",
      res = 1200,
      compression = "lzw",
      type = "cairo",
      bg = "white",
      family = FONT_FAMILY
    )
    
  } else {
    
    grDevices::tiff(
      filename = tiff_file,
      width = width_mm,
      height = height_mm,
      units = "mm",
      res = 1200,
      compression = "lzw",
      bg = "white"
    )
  }
  
  print(plot_object)
  invisible(dev.off())
}


save_pheatmap_submission <- function(
    pheatmap_object,
    output_stem,
    width_mm,
    height_mm
) {
  
  width_in <- width_mm / 25.4
  height_in <- height_mm / 25.4
  
  pdf_file <- paste0(
    output_stem,
    ".pdf"
  )
  
  png_file <- paste0(
    output_stem,
    ".png"
  )
  
  tiff_file <- paste0(
    output_stem,
    ".tiff"
  )
  
  ## 矢量 PDF
  grDevices::cairo_pdf(
    filename = pdf_file,
    width = width_in,
    height = height_in,
    family = FONT_FAMILY,
    bg = "white"
  )
  
  grid::grid.newpage()
  grid::grid.draw(pheatmap_object$gtable)
  invisible(dev.off())
  
  ## 600 dpi PNG
  if (capabilities("cairo")) {
    
    grDevices::png(
      filename = png_file,
      width = width_mm,
      height = height_mm,
      units = "mm",
      res = 800,
      type = "cairo-png",
      bg = "white",
      family = FONT_FAMILY
    )
    
  } else {
    
    grDevices::png(
      filename = png_file,
      width = width_mm,
      height = height_mm,
      units = "mm",
      res = 1200,
      bg = "white"
    )
  }
  
  grid::grid.newpage()
  grid::grid.draw(pheatmap_object$gtable)
  invisible(dev.off())
  
  ## 600 dpi TIFF
  if (capabilities("cairo")) {
    
    grDevices::tiff(
      filename = tiff_file,
      width = width_mm,
      height = height_mm,
      units = "mm",
      res = 1200,
      compression = "lzw",
      type = "cairo",
      bg = "white",
      family = FONT_FAMILY
    )
    
  } else {
    
    grDevices::tiff(
      filename = tiff_file,
      width = width_mm,
      height = height_mm,
      units = "mm",
      res = 1200,
      compression = "lzw",
      bg = "white"
    )
  }
  
  grid::grid.newpage()
  grid::grid.draw(pheatmap_object$gtable)
  invisible(dev.off())
}


## =========================================================
## 6. 读取数据
## =========================================================

transcript_tpm <- read_tsv(
  TRANSCRIPT_TPM_FILE,
  show_col_types = FALSE
)

transcript_counts <- read_tsv(
  TRANSCRIPT_COUNT_FILE,
  show_col_types = FALSE
)

## 直接重命名第一列，避免 rename() 被其他包遮蔽，
## 后续 dplyr 动词均显式使用 dplyr:: 前缀，避免 Bioconductor/S4 同名函数冲突
tpm_id_col <- colnames(transcript_tpm)[1]
count_id_col <- colnames(transcript_counts)[1]

if (tpm_id_col != "transcript_id") {
  colnames(transcript_tpm)[1] <- "transcript_id"
}

if (count_id_col != "transcript_id") {
  colnames(transcript_counts)[1] <- "transcript_id"
}

cat(
  "TPM ID column:",
  tpm_id_col,
  "-> transcript_id\n"
)

cat(
  "Count ID column:",
  count_id_col,
  "-> transcript_id\n"
)


## =========================================================
## 7. 检查样本列
## =========================================================

missing_tpm_cols <- setdiff(
  sample_cols,
  colnames(transcript_tpm)
)

missing_count_cols <- setdiff(
  sample_cols,
  colnames(transcript_counts)
)

if (length(missing_tpm_cols) > 0) {
  
  stop(
    "These sample columns are missing in TPM file: ",
    paste(
      missing_tpm_cols,
      collapse = ", "
    )
  )
}

if (length(missing_count_cols) > 0) {
  
  stop(
    "These sample columns are missing in counts file: ",
    paste(
      missing_count_cols,
      collapse = ", "
    )
  )
}


## =========================================================
## 8. 构建 TPM matrix
## =========================================================

tpm_df <- transcript_tpm %>%
  dplyr::select(
    transcript_id,
    all_of(sample_cols)
  ) %>%
  dplyr::group_by(
    transcript_id
  ) %>%
  dplyr::summarise(
    dplyr::across(
      all_of(sample_cols),
      ~ sum(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

expr_mat <- as.data.frame(
  tpm_df
)

rownames(expr_mat) <- expr_mat$transcript_id
expr_mat$transcript_id <- NULL

expr_mat <- as.matrix(
  expr_mat
)

mode(expr_mat) <- "numeric"
expr_mat[is.na(expr_mat)] <- 0


## =========================================================
## 9. 构建 counts matrix
## =========================================================

count_df <- transcript_counts %>%
  dplyr::select(
    transcript_id,
    all_of(sample_cols)
  ) %>%
  dplyr::group_by(
    transcript_id
  ) %>%
  dplyr::summarise(
    dplyr::across(
      all_of(sample_cols),
      ~ sum(.x, na.rm = TRUE)
    ),
    .groups = "drop"
  )

count_mat <- as.data.frame(
  count_df
)

rownames(count_mat) <- count_mat$transcript_id
count_mat$transcript_id <- NULL

count_mat <- as.matrix(
  count_mat
)

mode(count_mat) <- "numeric"
count_mat[is.na(count_mat)] <- 0


## =========================================================
## 10. TPM 和 counts 对齐
## =========================================================

common_ids <- intersect(
  rownames(expr_mat),
  rownames(count_mat)
)

expr_mat <- expr_mat[
  common_ids,
  sample_cols,
  drop = FALSE
]

count_mat <- count_mat[
  common_ids,
  sample_cols,
  drop = FALSE
]

cat(
  "Common transcripts in TPM and counts:",
  length(common_ids),
  "\n"
)


## =========================================================
## 11. counts + TPM 双重过滤
## =========================================================

count_keep <- rowSums(
  count_mat >= MIN_COUNT
) >= MIN_COUNT_SAMPLES

tpm_keep <- rowSums(
  expr_mat >= MIN_TPM
) >= MIN_TPM_SAMPLES

keep <- count_keep & tpm_keep

expr_filt <- expr_mat[
  keep,
  ,
  drop = FALSE
]

count_filt <- count_mat[
  keep,
  ,
  drop = FALSE
]

cat(
  "Transcripts before filter:",
  nrow(expr_mat),
  "\n"
)

cat(
  "Transcripts after filter:",
  nrow(expr_filt),
  "\n"
)

if (nrow(expr_filt) < 2) {
  stop(
    "Fewer than two transcripts remain after filtering."
  )
}

filtered_transcripts <- data.frame(
  transcript_id = rownames(
    expr_filt
  ),
  
  max_count = apply(
    count_filt,
    1,
    max,
    na.rm = TRUE
  ),
  
  max_tpm = apply(
    expr_filt,
    1,
    max,
    na.rm = TRUE
  ),
  
  count_positive_samples = rowSums(
    count_filt >= MIN_COUNT
  ),
  
  tpm_positive_samples = rowSums(
    expr_filt >= MIN_TPM
  )
)

write_tsv(
  filtered_transcripts,
  file.path(
    OUTDIR,
    "filtered_discovered_transcripts.tsv"
  )
)


## =========================================================
## 12. log2(TPM + 1)
## =========================================================

log_expr <- log2(
  expr_filt + 1
)


## =========================================================
## 13. Spearman correlation heatmap
## =========================================================

cor_mat <- cor(
  log_expr,
  method = "spearman",
  use = "pairwise.complete.obs"
)

write.csv(
  cor_mat,
  file.path(
    OUTDIR,
    "discovered_transcript_level_spearman_correlation.csv"
  )
)

## 将热图中的原始样本名改为简洁显示名
display_map <- setNames(
  group_info$display_label,
  group_info$sample
)

cor_mat_display <- cor_mat
rownames(cor_mat_display) <- unname(
  display_map[
    rownames(cor_mat_display)
  ]
)

colnames(cor_mat_display) <- unname(
  display_map[
    colnames(cor_mat_display)
  ]
)

ann <- data.frame(
  Group = group_info$group
)

rownames(ann) <- group_info$display_label

annotation_colors <- list(
  Group = GROUP_COLORS
)

## 使用蓝色顺序色阶；
## 分组颜色仍由顶部/侧边注释条体现
cor_lower <- min(
  cor_mat_display,
  na.rm = TRUE
)

cor_upper <- max(
  cor_mat_display,
  na.rm = TRUE
)

if (!is.finite(cor_lower) ||
    !is.finite(cor_upper) ||
    cor_lower == cor_upper) {
  
  cor_lower <- 0
  cor_upper <- 1
}

cor_breaks <- seq(
  cor_lower,
  cor_upper,
  length.out = 101
)

correlation_colors <- colorRampPalette(
  c(
    "#F7F7F7",
    "#DCE8F3",
    MOCK_COLOR,
    "#527FA9"
  )
)(100)

heatmap_object <- pheatmap(
  cor_mat_display,
  
  color = correlation_colors,
  breaks = cor_breaks,
  
  annotation_col = ann,
  annotation_row = ann,
  annotation_colors = annotation_colors,
  
  display_numbers = TRUE,
  number_format = "%.2f",
  number_color = "#222222",
  fontsize_number = 7.2,
  
  fontsize = 8,
  fontsize_row = 8,
  fontsize_col = 8,
  
  angle_col = 45,
  
  border_color = "white",
  
  ## 保持组别和样本顺序与 Figure 1b 一致
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  
  annotation_names_col = FALSE,
  annotation_names_row = FALSE,
  
  legend = TRUE,
  annotation_legend = FALSE,
  
  main = NA,
  silent = TRUE
)

save_pheatmap_submission(
  pheatmap_object = heatmap_object,
  output_stem = file.path(
    OUTDIR,
    "Fig1c_discovered_transcript_correlation_heatmap_submission"
  ),
  width_mm = HEATMAP_WIDTH_MM,
  height_mm = HEATMAP_HEIGHT_MM
)


## =========================================================
## 14. PCA
## =========================================================

## 删除跨六个样本完全没有变化的转录本，
## 避免 prcomp(scale.=TRUE) 因零方差报错
pca_feature_keep <- apply(
  log_expr,
  1,
  function(x) {
    is.finite(sd(x)) &&
      sd(x) > 0
  }
)

log_expr_pca <- log_expr[
  pca_feature_keep,
  ,
  drop = FALSE
]

cat(
  "Transcripts used for PCA:",
  nrow(log_expr_pca),
  "\n"
)

if (nrow(log_expr_pca) < 2) {
  stop(
    "Fewer than two variable transcripts remain for PCA."
  )
}

pca <- prcomp(
  t(log_expr_pca),
  center = TRUE,
  scale. = TRUE
)

pca_df <- data.frame(
  sample = rownames(
    pca$x
  ),
  
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  
  stringsAsFactors = FALSE
) %>%
  
  dplyr::left_join(
    group_info,
    by = "sample"
  )

pc_var <- summary(
  pca
)$importance[
  2,
  1:2
] * 100

write_tsv(
  pca_df,
  file.path(
    OUTDIR,
    "discovered_transcript_level_PCA_coordinates.tsv"
  )
)

p_pca <- ggplot(
  pca_df,
  aes(
    x = PC1,
    y = PC2
  )
) +
  
  ggforce::geom_mark_ellipse(
    aes(
      group = group,
      fill = group,
      color = group
    ),
    alpha = 0.18,
    linewidth = 0.55,
    expand = grid::unit(
      2.2,
      "mm"
    ),
    show.legend = FALSE
  ) +
  
  geom_point(
    aes(
      fill = group
    ),
    shape = 21,
    size = 3.0,
    stroke = 0.48,
    color = BOX_BORDER_COLOR
  ) +
  
  geom_text(
    aes(
      label = display_label
    ),
    family = FONT_FAMILY,
    size = 2.6,
    color = TEXT_COLOR,
    vjust = -1.15,
    check_overlap = TRUE
  ) +
  
  scale_fill_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +
  
  scale_color_manual(
    values = GROUP_COLORS,
    guide = "none"
  ) +
  
  scale_x_continuous(
    expand = expansion(
      mult = c(0.13, 0.13)
    )
  ) +
  
  scale_y_continuous(
    expand = expansion(
      mult = c(0.16, 0.16)
    )
  ) +
  
  labs(
    x = paste0(
      "PC1 (",
      round(pc_var[1], 1),
      "%)"
    ),
    
    y = paste0(
      "PC2 (",
      round(pc_var[2], 1),
      "%)"
    ),
    
    title = NULL
  ) +
  
  theme_figure1()

save_ggplot_submission(
  plot_object = p_pca,
  output_stem = file.path(
    OUTDIR,
    "Fig1c_discovered_transcript_PCA_submission"
  ),
  width_mm = MAIN_WIDTH_MM,
  height_mm = MAIN_HEIGHT_MM
)


## =========================================================
## 15. 组内与组间相关性
## =========================================================

get_pairwise_cor <- function(
    cor_mat,
    group_info
) {
  
  samples <- colnames(
    cor_mat
  )
  
  result_list <- list()
  result_index <- 1L
  
  for (i in seq_len(
    length(samples) - 1
  )) {
    
    for (j in seq.int(
      i + 1,
      length(samples)
    )) {
      
      sample_1 <- samples[i]
      sample_2 <- samples[j]
      
      group_1 <- as.character(
        group_info$group[
          group_info$sample == sample_1
        ]
      )
      
      group_2 <- as.character(
        group_info$group[
          group_info$sample == sample_2
        ]
      )
      
      pair_type <- if (
        group_1 == group_2
      ) {
        
        paste0(
          group_1,
          "_within"
        )
        
      } else {
        
        "between_group"
      }
      
      result_list[[
        result_index
      ]] <- data.frame(
        sample1 = sample_1,
        sample2 = sample_2,
        group1 = group_1,
        group2 = group_2,
        pair_type = pair_type,
        correlation = cor_mat[
          sample_1,
          sample_2
        ],
        stringsAsFactors = FALSE
      )
      
      result_index <- result_index + 1L
    }
  }
  
  dplyr::bind_rows(
    result_list
  )
}

pair_cor <- get_pairwise_cor(
  cor_mat,
  group_info
)

pair_cor$pair_type <- factor(
  pair_cor$pair_type,
  levels = c(
    "Mock_within",
    "HBV_within",
    "between_group"
  )
)

write_tsv(
  pair_cor,
  file.path(
    OUTDIR,
    "discovered_transcript_level_pairwise_correlations.tsv"
  )
)

PAIR_COLORS <- c(
  "Mock_within" = MOCK_COLOR,
  "HBV_within" = HBV_COLOR,
  "between_group" = BETWEEN_COLOR
)

PAIR_LABELS <- c(
  "Mock_within" = "Mock\nwithin",
  "HBV_within" = "HBV\nwithin",
  "between_group" = "Between\ngroups"
)

p_cor <- ggplot(
  pair_cor,
  aes(
    x = pair_type,
    y = correlation,
    fill = pair_type
  )
) +
  
  geom_boxplot(
    width = 0.55,
    linewidth = 0.70,
    color = BOX_BORDER_COLOR,
    outlier.shape = NA,
    alpha = 1
  ) +
  
  geom_jitter(
    aes(
      fill = pair_type
    ),
    shape = 21,
    width = 0.09,
    height = 0,
    size = 2.2,
    stroke = 0.48,
    color = BOX_BORDER_COLOR
  ) +
  
  scale_fill_manual(
    values = PAIR_COLORS,
    labels = PAIR_LABELS,
    guide = "none"
  ) +
  
  scale_x_discrete(
    labels = PAIR_LABELS
  ) +
  
  scale_y_continuous(
    name = "Spearman correlation",
    breaks = scales::pretty_breaks(
      n = 4
    ),
    expand = expansion(
      mult = c(0.05, 0.08)
    )
  ) +
  
  labs(
    x = NULL,
    title = NULL
  ) +
  
  theme_figure1() +
  
  theme(
    axis.text.x = element_text(
      family = FONT_FAMILY,
      size = AXIS_TEXT_SIZE,
      color = TEXT_COLOR,
      lineheight = 0.95,
      margin = margin(t = 3)
    )
  )

save_ggplot_submission(
  plot_object = p_cor,
  output_stem = file.path(
    OUTDIR,
    "discovered_transcript_within_between_correlation_submission"
  ),
  width_mm = COR_BOX_WIDTH_MM,
  height_mm = COR_BOX_HEIGHT_MM
)


## =========================================================
## 16. 输出过滤参数记录
## =========================================================

filter_summary <- data.frame(
  parameter = c(
    "MIN_COUNT",
    "MIN_COUNT_SAMPLES",
    "MIN_TPM",
    "MIN_TPM_SAMPLES",
    "transcripts_before_filter",
    "transcripts_after_filter",
    "transcripts_used_for_PCA"
  ),
  
  value = c(
    MIN_COUNT,
    MIN_COUNT_SAMPLES,
    MIN_TPM,
    MIN_TPM_SAMPLES,
    nrow(expr_mat),
    nrow(expr_filt),
    nrow(log_expr_pca)
  )
)

write_tsv(
  filter_summary,
  file.path(
    OUTDIR,
    "filter_summary.tsv"
  )
)


## =========================================================
## 17. 完成
## =========================================================

cat(
  "\n[DONE] Discovered transcript-level consistency analysis\n"
)

cat(
  "Output directory:",
  OUTDIR,
  "\n"
)

cat(
  "Filter used:\n"
)

cat(
  "counts >=",
  MIN_COUNT,
  "in at least",
  MIN_COUNT_SAMPLES,
  "samples\n"
)

cat(
  "TPM >=",
  MIN_TPM,
  "in at least",
  MIN_TPM_SAMPLES,
  "samples\n"
)

cat(
  "\nFigure 1 unified colors:\n"
)

cat(
  "Mock:",
  MOCK_COLOR,
  "\n"
)

cat(
  "HBV:",
  HBV_COLOR,
  "\n"
)