suppressPackageStartupMessages({
  library(DESeq2)
  library(readr)
  library(ggplot2)
  library(ggrepel)
  library(grid)
  library(patchwork)
})
if (.Platform$OS.type == "windows") {
  grDevices::windowsFonts(
    Arial = grDevices::windowsFont("Arial")
  )
}
# ============================================================
# 0. 用户参数
# ============================================================

COUNT_FILE <- paste0(
  "E:/GXY/HIV-HOST/HBV/trans/plc_Mock_vs_HBV/",
  "plc_Mock_vs_HBV/",
  "plc_Mock_vs_HBV.gene_grouped_file_name_counts.tsv"
)

TPM_FILE <- paste0(
  "E:/GXY/HIV-HOST/HBV/trans/plc_Mock_vs_HBV/",
  "plc_Mock_vs_HBV/",
  "plc_Mock_vs_HBV.gene_grouped_file_name_tpm.tsv"
)


GTF_FILE <- paste0(
  "E:/GXY/HIV-HOST/HBV/trans/plc_Mock_vs_HBV/",
  "plc_Mock_vs_HBV/",
  "plc_Mock_vs_HBV.extended_annotation.gtf"
)

OUTDIR <- "E:/GXY/HIV-HOST/HBV/trans/gene_DESeq2_final7.0"
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

# 样本列顺序
SAMPLE_COLS <- c(
  "mock1","mock2","mock3", "HBV-PLC241205","HBV-PLC241230","HBV-PLC250226"
)

CONDITION <- c("Mock", "Mock", "Mock", "HBV", "HBV", "HBV")

# 过滤阈值
MIN_TOTAL_COUNT <- 20
MIN_COUNT_PER_SAMPLE <- 10
MIN_GROUP_SAMPLES_WITH_COUNT <- 3
MIN_MAX_GROUP_MEAN_TPM <- 1

# 差异阈值
LOG2FC_CUTOFF <- 1
PADJ_CUTOFF   <- 0.05

# 标注基因数
N_LABEL_UP   <- 8
N_LABEL_DOWN <- 8

# 画图尺寸
FIG_WIDTH_MM        <- 160
TOP_HIST_HEIGHT_MM  <- 24
VOLCANO_HEIGHT_MM   <-130
COMBINED_HEIGHT_MM  <- TOP_HIST_HEIGHT_MM + VOLCANO_HEIGHT_MM

## 上方柱状图仅用于展示log2FC分布。
## TRUE时使用平方根坐标压缩中央灰色高峰，使两侧彩色区域更清楚。
## 柱状图不显示坐标轴，因此不会出现变换后的刻度。
HISTOGRAM_USE_SQRT_SCALE <- TRUE

USE_FIXED_VOLCANO_LIMITS <- TRUE
VOLCANO_X_LIMITS <- c(-4.5, 4.5)
USE_FIXED_Y_LIMITS <- FALSE
VOLCANO_Y_LIMITS <- c(0, 32)

## 保证最终选出的8个上调和8个下调标签都落在绘图范围内。
## 若某个被标注基因超出预设范围，代码会自动扩展上下两图的共同x轴。
ENSURE_ALL_LABELS_VISIBLE <- TRUE
LABEL_X_MARGIN <- 0.60
LABEL_Y_MARGIN <- 1.00

# 颜色
UP_SIG_COLOR      <- "#D95C67"   # 上调显著：深红
UP_LIGHT_COLOR    <- "#E6A0A2"   # 上调：仅adjusted P-value显著，浅红
DOWN_SIG_COLOR    <- "#2C77C4"   # 下调显著：深蓝
DOWN_LIGHT_COLOR  <- "#9DBDD9"   # 下调：仅adjusted P-value显著，浅蓝
NS_COLOR          <- "#CFCFCF"   # 非显著：灰色

AXIS_COLOR <- "#3F3F3F"
TEXT_COLOR <- "#2F3741"
FONT_FAMILY <- "Arial"

# ============================================================
# 1. 工具函数
# ============================================================

clean_label <- function(x) {
  x <- as.character(x)
  x[x %in% c("", "NA", "NaN", ".", "-", "unknown", "Unknown")] <- NA_character_
  x
}

normalize_gene_id <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x <- sub("^gene:", "", x)
  x <- sub("^gene-", "", x)
  x <- sub("\\|.*$", "", x)
  x <- sub("\\.[0-9]+$", "", x)
  x[x %in% c("", "NA", ".", "-")] <- NA_character_
  x
}

extract_gtf_attribute <- function(attribute_text, key) {
  pattern <- paste0(key, ' "([^"]+)"')
  m <- regexec(pattern, attribute_text)
  regmatches(attribute_text, m) |>
    lapply(function(z) if (length(z) >= 2) z[2] else NA_character_) |>
    unlist(use.names = FALSE)
}

save_pub_plot <- function(plot_object, output_stem, width_mm, height_mm) {
  ggsave(
    filename = paste0(output_stem, ".pdf"),
    plot = plot_object,
    width = width_mm,
    height = height_mm,
    units = "mm",
    device = cairo_pdf,
    bg = "white"
  )
  
  if (capabilities("cairo")) {
    png(
      filename = paste0(output_stem, ".png"),
      width = width_mm,
      height = height_mm,
      units = "mm",
      res = 600,
      type = "cairo-png",
      bg = "white"
    )
  } else {
    png(
      filename = paste0(output_stem, ".png"),
      width = width_mm,
      height = height_mm,
      units = "mm",
      res = 600,
      bg = "white"
    )
  }
  print(plot_object)
  dev.off()
  
  if (capabilities("cairo")) {
    tiff(
      filename = paste0(output_stem, ".tiff"),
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
      filename = paste0(output_stem, ".tiff"),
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

theme_pub <- function() {
  ggplot2::theme_classic(base_size = 9.5, base_family = FONT_FAMILY) +
    ggplot2::theme(
      plot.title = ggplot2::element_blank(),
      plot.subtitle = ggplot2::element_blank(),
      
      axis.title.x = ggplot2::element_text(
        size = 12.5, color = "#222222",
        margin = ggplot2::margin(t = 5)
      ),
      axis.title.y = ggplot2::element_text(
        size = 12.5, color = "#222222",
        margin = ggplot2::margin(r = 5)
      ),
      axis.text.x = ggplot2::element_text(
        size = 9.5, color = TEXT_COLOR,
        margin = ggplot2::margin(t = 3)
      ),
      axis.text.y = ggplot2::element_text(size = 9.5, color = TEXT_COLOR),
      
      axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_line(
        color = AXIS_COLOR, linewidth = 0.55
      ),
      axis.ticks.length = grid::unit(1.5, "mm"),
      
      panel.border = ggplot2::element_rect(
        color = AXIS_COLOR, fill = NA, linewidth = 0.8
      ),
      panel.grid = ggplot2::element_blank(),
      
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      legend.text = ggplot2::element_text(size = 11.5, color = TEXT_COLOR),
      legend.key.height = grid::unit(3.0, "mm"),
      legend.key.width  = grid::unit(4.0, "mm"),
      legend.spacing.x  = grid::unit(0.8, "mm"),
      
      plot.margin = ggplot2::margin(
        t = 3, r = 4, b = 3, l = 4, unit = "mm"
      )
    )
}

# ============================================================
# 2. 读取输入
# ============================================================

count_df <- readr::read_tsv(COUNT_FILE, show_col_types = FALSE)
tpm_df   <- readr::read_tsv(TPM_FILE, show_col_types = FALSE)

id_col_count <- colnames(count_df)[1]
id_col_tpm   <- colnames(tpm_df)[1]

if (!all(SAMPLE_COLS %in% colnames(count_df))) {
  stop("COUNT_FILE 缺少部分 SAMPLE_COLS，请检查样本列名。")
}
if (!all(SAMPLE_COLS %in% colnames(tpm_df))) {
  stop("TPM_FILE 缺少部分 SAMPLE_COLS，请检查样本列名。")
}

count_df <- count_df |>
  dplyr::rename(gene_id = !!id_col_count)

tpm_df <- tpm_df |>
  dplyr::rename(gene_id = !!id_col_tpm)

# ============================================================
# 3. 基于 GTF 追加 gene_name
# ============================================================

gtf_raw <- readr::read_tsv(
  GTF_FILE,
  comment = "#",
  col_names = FALSE,
  show_col_types = FALSE
)

if (ncol(gtf_raw) < 9) {
  stop("GTF 文件格式异常，至少应有9列。")
}

colnames(gtf_raw)[1:9] <- c(
  "seqname", "source", "feature", "start", "end",
  "score", "strand", "frame", "attribute"
)

gtf_gene <- gtf_raw |>
  dplyr::filter(feature == "gene") |>
  dplyr::transmute(
    gene_id_raw = extract_gtf_attribute(attribute, "gene_id"),
    gene_name_gtf = dplyr::coalesce(
      extract_gtf_attribute(attribute, "gene_name"),
      extract_gtf_attribute(attribute, "gene_symbol"),
      extract_gtf_attribute(attribute, "gene"),
      extract_gtf_attribute(attribute, "Name")
    )
  ) |>
  dplyr::filter(!is.na(gene_id_raw)) |>
  dplyr::mutate(
    gene_id_norm = normalize_gene_id(gene_id_raw),
    gene_name_gtf = clean_label(gene_name_gtf)
  ) |>
  dplyr::distinct(gene_id_norm, .keep_all = TRUE)

gene_annot <- count_df |>
  dplyr::select(gene_id) |>
  dplyr::distinct() |>
  dplyr::mutate(
    gene_id_norm = normalize_gene_id(gene_id)
  ) |>
  dplyr::left_join(
    gtf_gene |>
      dplyr::select(gene_id_norm, gene_name_gtf),
    by = "gene_id_norm"
  ) |>
  dplyr::mutate(
    annotation_match = dplyr::case_when(
      !is.na(gene_name_gtf) ~ "matched_gene_name",
      gene_id_norm %in% gtf_gene$gene_id_norm ~ "gene_id_in_GTF_but_name_missing",
      TRUE ~ "gene_id_not_found_in_GTF"
    )
  ) |>
  dplyr::rename(gene_name = gene_name_gtf)

readr::write_tsv(
  gene_annot,
  file.path(OUTDIR, "gene_id_to_gene_name_from_GTF.tsv")
)

unmatched_gene_df <- gene_annot |>
  dplyr::filter(annotation_match != "matched_gene_name")

readr::write_tsv(
  unmatched_gene_df,
  file.path(OUTDIR, "gene_ids_without_matched_gene_name.tsv")
)

diag_df <- gene_annot |>
  dplyr::count(annotation_match, name = "n_genes")

readr::write_tsv(
  diag_df,
  file.path(OUTDIR, "gene_name_annotation_diagnosis.tsv")
)

message("Annotation diagnosis:")
print(diag_df)

# ============================================================
# 4. 过滤并构建 DESeq2 输入
# ============================================================

count_mat0 <- count_df |>
  dplyr::left_join(gene_annot, by = "gene_id")

tpm_mat0 <- tpm_df |>
  dplyr::left_join(gene_annot, by = "gene_id")

# 合并同 gene_id（极少数情况下防止重复）
count_mat <- count_mat0 |>
  dplyr::group_by(gene_id, gene_name) |>
  dplyr::summarise(
    dplyr::across(
      dplyr::all_of(SAMPLE_COLS),
      ~ sum(as.numeric(.x), na.rm = TRUE)
    ),
    .groups = "drop"
  )

tpm_mat <- tpm_mat0 |>
  dplyr::group_by(gene_id, gene_name) |>
  dplyr::summarise(
    dplyr::across(
      dplyr::all_of(SAMPLE_COLS),
      ~ sum(as.numeric(.x), na.rm = TRUE)
    ),
    .groups = "drop"
  )

mock_cols <- SAMPLE_COLS[CONDITION == "Mock"]
hbv_cols  <- SAMPLE_COLS[CONDITION == "HBV"]

filter_df <- count_mat |>
  dplyr::select(gene_id, gene_name, dplyr::all_of(SAMPLE_COLS)) |>
  dplyr::left_join(
    tpm_mat |>
      dplyr::select(gene_id, dplyr::all_of(SAMPLE_COLS)) |>
      dplyr::rename_with(~ paste0(.x, "_TPM"), dplyr::all_of(SAMPLE_COLS)),
    by = "gene_id"
  ) |>
  dplyr::mutate(
    total_count_all = rowSums(as.matrix(dplyr::across(dplyr::all_of(SAMPLE_COLS))), na.rm = TRUE),
    
    n_mock_count_ge_threshold = rowSums(
      as.matrix(dplyr::across(dplyr::all_of(mock_cols))) >= MIN_COUNT_PER_SAMPLE,
      na.rm = TRUE
    ),
    n_hbv_count_ge_threshold = rowSums(
      as.matrix(dplyr::across(dplyr::all_of(hbv_cols))) >= MIN_COUNT_PER_SAMPLE,
      na.rm = TRUE
    ),
    
    mean_mock_tpm = rowMeans(as.matrix(dplyr::across(dplyr::all_of(paste0(mock_cols, "_TPM")))), na.rm = TRUE),
    mean_hbv_tpm  = rowMeans(as.matrix(dplyr::across(dplyr::all_of(paste0(hbv_cols, "_TPM")))), na.rm = TRUE),
    max_group_mean_tpm = pmax(mean_mock_tpm, mean_hbv_tpm, na.rm = TRUE),
    
    pass_total_count = total_count_all >= MIN_TOTAL_COUNT,
    pass_sample_count = n_mock_count_ge_threshold >= MIN_GROUP_SAMPLES_WITH_COUNT |
      n_hbv_count_ge_threshold >= MIN_GROUP_SAMPLES_WITH_COUNT,
    pass_tpm = max_group_mean_tpm >= MIN_MAX_GROUP_MEAN_TPM,
    pass_all_filters = pass_total_count & pass_sample_count & pass_tpm
  )

readr::write_tsv(
  filter_df,
  file.path(OUTDIR, "gene_filter_summary.tsv")
)

keep_gene_ids <- filter_df |>
  dplyr::filter(pass_all_filters) |>
  dplyr::pull(gene_id)

count_mat_filt <- count_mat |>
  dplyr::filter(gene_id %in% keep_gene_ids)

count_matrix <- count_mat_filt |>
  dplyr::select(dplyr::all_of(SAMPLE_COLS)) |>
  as.data.frame()

rownames(count_matrix) <- count_mat_filt$gene_id
count_matrix[] <- lapply(count_matrix, function(x) as.integer(round(as.numeric(x))))

coldata <- data.frame(
  row.names = SAMPLE_COLS,
  condition = factor(CONDITION, levels = c("Mock", "HBV"))
)

dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = coldata,
  design = ~ condition
)

dds <- DESeq2::DESeq(dds)

res <- DESeq2::results(
  dds,
  contrast = c("condition", "HBV", "Mock"),
  alpha = PADJ_CUTOFF
)

res_df <- as.data.frame(res)
res_df$gene_id <- rownames(res_df)

res_df <- res_df |>
  dplyr::left_join(
    gene_annot |>
      dplyr::select(gene_id, gene_name, annotation_match),
    by = "gene_id"
  )

# ============================================================
# 5. 整理火山图数据
# ============================================================

res_df2 <- res_df |>
  dplyr::mutate(
    gene_id = as.character(gene_id),
    gene_name = clean_label(gene_name),
    
    ## gene_name为空，或gene_name本身仍是ENSG编号，
    ## 均视为“没有正式gene symbol”
    has_official_gene_name = !is.na(gene_name) &
      gene_name != "" &
      !grepl("^ENSG[0-9]+", gene_name),
    
    ## 有正式symbol时显示symbol；否则保留gene_id，
    ## 因此无名称基因仍会保留在火山图及标注中
    label = dplyr::if_else(
      has_official_gene_name,
      gene_name,
      gene_id
    ),
    
    padj_plot = ifelse(is.na(padj) | padj <= 0, NA, padj),
    neg_log10_padj = -log10(padj_plot),
    
    pass_fc = is.finite(log2FoldChange) &
      abs(log2FoldChange) >= LOG2FC_CUTOFF,
    
    pass_p = !is.na(padj_plot) &
      padj_plot < PADJ_CUTOFF,
    
    point_side = dplyr::case_when(
      log2FoldChange > 0 ~ "up",
      log2FoldChange < 0 ~ "down",
      TRUE ~ "neutral"
    ),
    
    volcano_class = dplyr::case_when(
      ## 同时满足 adjusted P-value 和 |log2FC|：深色
      pass_fc & pass_p & point_side == "up"   ~ "UP",
      pass_fc & pass_p & point_side == "down" ~ "DOWN",
      
      ## 仅满足 adjusted P-value、但未达到 |log2FC| 阈值：浅色
      !pass_fc & pass_p & point_side == "up"   ~ "SIG_UP",
      !pass_fc & pass_p & point_side == "down" ~ "SIG_DOWN",
      
      ## adjusted P-value 不显著，包括仅满足 |log2FC| 的基因
      TRUE ~ "NS"
    )
  )

res_df2$neg_log10_padj[is.na(res_df2$neg_log10_padj)] <- 0
res_df2$volcano_class <- factor(
  res_df2$volcano_class,
  levels = c("NS", "SIG_DOWN", "SIG_UP", "DOWN", "UP")
)

# 输出所有没有匹配到 gene_name 的差异结果
res_no_name <- res_df2 |>
  dplyr::filter(!has_official_gene_name) |>
  dplyr::arrange(padj, dplyr::desc(abs(log2FoldChange)))

readr::write_tsv(
  res_no_name,
  file.path(OUTDIR, "DESeq2_results_without_gene_name.tsv")
)

# 输出真正进入标注候选但仍无 gene_name 的基因
candidate_missing_up <- res_df2 |>
  dplyr::filter(
    volcano_class == "UP",
    !has_official_gene_name
  ) |>
  dplyr::arrange(padj, dplyr::desc(abs(log2FoldChange)))

readr::write_tsv(
  candidate_missing_up,
  file.path(OUTDIR, "Upregulated_genes_without_gene_name.tsv")
)

candidate_missing_down <- res_df2 |>
  dplyr::filter(
    volcano_class == "DOWN",
    !has_official_gene_name
  ) |>
  dplyr::arrange(padj, dplyr::desc(abs(log2FoldChange)))

readr::write_tsv(
  candidate_missing_down,
  file.path(OUTDIR, "Downregulated_genes_without_gene_name.tsv")
)

# ============================================================
# 6. 选择标注基因：上调8个 + 下调8个
#
# 不再排除没有正式gene_name的基因。
# 直接按padj和|log2FC|排序选择，因此显著性最高的ENSG基因
# 若进入前8名，会继续显示在火山图中。
# ============================================================

label_df_up <- res_df2 |>
  dplyr::filter(
    volcano_class == "UP"
  ) |>
  dplyr::arrange(
    padj_plot,
    dplyr::desc(abs(log2FoldChange))
  ) |>
  dplyr::slice_head(
    n = N_LABEL_UP
  )

label_df_down <- res_df2 |>
  dplyr::filter(
    volcano_class == "DOWN"
  ) |>
  dplyr::arrange(
    padj_plot,
    dplyr::desc(abs(log2FoldChange))
  ) |>
  dplyr::slice_head(
    n = N_LABEL_DOWN
  )

label_df <- dplyr::bind_rows(
  label_df_up,
  label_df_down
) |>
  dplyr::mutate(
    label_source = dplyr::if_else(
      has_official_gene_name,
      "gene_name",
      "gene_id"
    )
  )

readr::write_tsv(
  label_df,
  file.path(
    OUTDIR,
    "Volcano_labeled_genes_top8_up_top8_down.tsv"
  )
)

## 专门输出进入最终标注、但没有正式gene symbol的基因
label_df_without_official_name <- label_df |>
  dplyr::filter(
    !has_official_gene_name
  )

readr::write_tsv(
  label_df_without_official_name,
  file.path(
    OUTDIR,
    "Volcano_labeled_genes_without_official_gene_name.tsv"
  )
)

# ============================================================
# 7. 坐标范围与计数
# ============================================================

if (USE_FIXED_VOLCANO_LIMITS) {
  x_limits <- VOLCANO_X_LIMITS
} else {
  xmax <- max(abs(res_df2$log2FoldChange), na.rm = TRUE)
  xmax <- ceiling(xmax * 1.01)
  x_limits <- c(-xmax, xmax)
}

if (USE_FIXED_Y_LIMITS) {
  y_limits <- VOLCANO_Y_LIMITS
} else {
  ymax <- max(res_df2$neg_log10_padj, na.rm = TRUE)
  ymax <- ceiling(ymax * 1.08)
  y_limits <- c(0, ymax)
}

## 之前上调只显示6个的主要原因：
## scale_x_continuous(limits = x_limits) 会直接删除范围外的数据。
## 若8个候选中的两个 log2FC 超出 -4.5~4.5，它们在进入ggrepel前就被删除。
## 这里根据最终label_df自动扩大范围，且柱状图同步使用同一个x_limits。
if (
  ENSURE_ALL_LABELS_VISIBLE &&
  nrow(label_df) > 0
) {
  
  label_x_min <- min(
    label_df$log2FoldChange,
    na.rm = TRUE
  )
  
  label_x_max <- max(
    label_df$log2FoldChange,
    na.rm = TRUE
  )
  
  label_y_max <- max(
    label_df$neg_log10_padj,
    na.rm = TRUE
  )
  
  x_limits <- c(
    min(
      x_limits[1],
      label_x_min - LABEL_X_MARGIN
    ),
    max(
      x_limits[2],
      label_x_max + LABEL_X_MARGIN
    )
  )
  
  y_limits <- c(
    0,
    max(
      y_limits[2],
      label_y_max + LABEL_Y_MARGIN
    )
  )
}

n_up <- sum(res_df2$volcano_class == "UP", na.rm = TRUE)
n_down <- sum(res_df2$volcano_class == "DOWN", na.rm = TRUE)
n_sig_up <- sum(res_df2$volcano_class == "SIG_UP", na.rm = TRUE)
n_sig_down <- sum(res_df2$volcano_class == "SIG_DOWN", na.rm = TRUE)
n_ns <- sum(res_df2$volcano_class == "NS", na.rm = TRUE)

label_count_summary <- data.frame(
  direction = c("UP", "DOWN"),
  requested_labels = c(
    N_LABEL_UP,
    N_LABEL_DOWN
  ),
  available_significant_genes = c(
    n_up,
    n_down
  ),
  selected_labels = c(
    nrow(label_df_up),
    nrow(label_df_down)
  ),
  stringsAsFactors = FALSE
)

print(label_count_summary)

readr::write_tsv(
  label_count_summary,
  file.path(
    OUTDIR,
    "Volcano_label_count_summary.tsv"
  )
)

if (
  n_up >= N_LABEL_UP &&
  nrow(label_df_up) != N_LABEL_UP
) {
  warning(
    "上调显著基因数量足够，但选出的标签不是 ",
    N_LABEL_UP,
    " 个，请检查数据。"
  )
}

if (
  n_down >= N_LABEL_DOWN &&
  nrow(label_df_down) != N_LABEL_DOWN
) {
  warning(
    "下调显著基因数量足够，但选出的标签不是 ",
    N_LABEL_DOWN,
    " 个，请检查数据。"
  )
}

# ============================================================
# 8. 上方柱状图
#
# 设计原则：
# 1) 与火山图使用完全相同的x_limits和分箱边界；
# 2) 各类别先统一分箱，再堆叠，避免灰色和彩色柱重叠；
# 3) 不显示横轴、纵轴、刻度、标题和边框；
# 4) 可使用平方根坐标压缩中央灰色峰，使两侧彩色柱更明显；
# 5) 拼图时由patchwork自动对齐两个面板的绘图区。
# ============================================================

hist_binwidth <- diff(x_limits) / 60

hist_breaks <- seq(
  from = x_limits[1],
  to = x_limits[2] + hist_binwidth,
  by = hist_binwidth
)

hist_count_list <- lapply(
  levels(res_df2$volcano_class),
  function(current_class) {
    
    current_values <- res_df2$log2FoldChange[
      res_df2$volcano_class == current_class &
        is.finite(res_df2$log2FoldChange) &
        res_df2$log2FoldChange >= x_limits[1] &
        res_df2$log2FoldChange <= x_limits[2]
    ]
    
    current_hist <- hist(
      current_values,
      breaks = hist_breaks,
      plot = FALSE,
      include.lowest = TRUE,
      right = FALSE
    )
    
    data.frame(
      volcano_class = current_class,
      bin_left = head(current_hist$breaks, -1),
      bin_right = tail(current_hist$breaks, -1),
      bin_mid = current_hist$mids,
      count = current_hist$counts,
      stringsAsFactors = FALSE
    )
  }
)

hist_count_df <- dplyr::bind_rows(
  hist_count_list
) |>
  dplyr::mutate(
    volcano_class = factor(
      volcano_class,
      levels = c(
        "NS",
        "SIG_DOWN",
        "SIG_UP",
        "DOWN",
        "UP"
      )
    )
  )

p_hist_top <- ggplot2::ggplot(
  hist_count_df,
  ggplot2::aes(
    x = bin_mid,
    y = count,
    fill = volcano_class
  )
) +
  
  ## 统一分箱后的堆叠柱，不会相互覆盖
  ggplot2::geom_col(
    width = hist_binwidth,
    position = "stack",
    color = NA,
    alpha = 1
  ) +
  
  ggplot2::scale_fill_manual(
    values = c(
      "NS" = NS_COLOR,
      "SIG_DOWN" = DOWN_LIGHT_COLOR,
      "SIG_UP" = UP_LIGHT_COLOR,
      "DOWN" = DOWN_SIG_COLOR,
      "UP" = UP_SIG_COLOR
    ),
    drop = FALSE
  ) +
  
  ## 与火山图完全相同的横坐标范围和expand
  ggplot2::scale_x_continuous(
    limits = x_limits,
    expand = ggplot2::expansion(
      mult = c(0, 0)
    )
  ) +
  
  ggplot2::labs(
    x = NULL,
    y = "Count",
    fill = NULL
  ) +
  
  ggplot2::theme_classic(
    base_size = 8.5,
    base_family = FONT_FAMILY
  ) +
  
  ggplot2::theme(
    legend.position = "none",
    
    ## 不显示横坐标轴及横坐标文字
    axis.title.x = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_blank(),
    axis.ticks.x = ggplot2::element_blank(),
    axis.line.x = ggplot2::element_blank(),
    
    ## 纵坐标仅显示 Count、200、400、600
    ## Count 字体与火山图坐标轴标题一致
    axis.title.y = ggplot2::element_text(
      family = FONT_FAMILY,
      face = "plain",
      size = 9,
      color = "#222222",
      margin = ggplot2::margin(r = 4)
    ),
    axis.text.y = ggplot2::element_text(
      family = FONT_FAMILY,
      size = 9,
      color = TEXT_COLOR
    ),
    
    ## 不显示纵轴线和纵轴刻度线
    axis.ticks.y = ggplot2::element_blank(),
    axis.line.y = ggplot2::element_blank(),
    
    ## 仅保留200、400、600对应的浅灰色水平参考线
    panel.grid.major.y = ggplot2::element_line(
      color = "#E4E4E4",
      linewidth = 0.35
    ),
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major.x = ggplot2::element_blank(),
    
    panel.background = ggplot2::element_rect(
      fill = "white",
      color = NA
    ),
    plot.background = ggplot2::element_rect(
      fill = "white",
      color = NA
    ),
    
    ## 上下拼接时几乎不留空隙
    plot.margin = ggplot2::margin(
      t = 0,
      r = 4,
      b = 0,
      l = 4,
      unit = "mm"
    )
  )

## 压缩中央灰色高峰，但不截断任何柱子
if (HISTOGRAM_USE_SQRT_SCALE) {
  p_hist_top <- p_hist_top +
    ggplot2::scale_y_sqrt(
      breaks = c(0,50, 500),
      labels = c("0","50","500"),
      minor_breaks = NULL,
      expand = ggplot2::expansion(
        mult = c(0, 0.03)
      )
    )
} else {
  p_hist_top <- p_hist_top +
    ggplot2::scale_y_continuous(
      breaks = c(0,50, 500),
      labels = c("0","50","500"),
      minor_breaks = NULL,
      expand = ggplot2::expansion(
        mult = c(0, 0.03)
      )
    )
}

# ============================================================
# 9. 火山图（单独输出）
# ============================================================

p_volcano <- ggplot2::ggplot(
  res_df2,
  ggplot2::aes(x = log2FoldChange, y = neg_log10_padj)
) +
  ggplot2::annotate(
    "rect",
    xmin = x_limits[1],
    xmax = -LOG2FC_CUTOFF,
    ymin = -log10(PADJ_CUTOFF),
    ymax = y_limits[2],
    fill = DOWN_LIGHT_COLOR,
    alpha = 0.10
  ) +
  ggplot2::annotate(
    "rect",
    xmin = LOG2FC_CUTOFF,
    xmax = x_limits[2],
    ymin = -log10(PADJ_CUTOFF),
    ymax = y_limits[2],
    fill = UP_LIGHT_COLOR,
    alpha = 0.10
  ) +
  ggplot2::geom_point(
    data = res_df2 |>
      dplyr::filter(volcano_class == "NS"),
    ggplot2::aes(color = volcano_class),
    alpha = 0.65, size = 1.25, stroke = 0
  ) +
  ggplot2::geom_point(
    data = res_df2 |>
      dplyr::filter(volcano_class == "SIG_DOWN"),
    ggplot2::aes(color = volcano_class),
    alpha = 0.85, size = 1.45, stroke = 0
  ) +
  ggplot2::geom_point(
    data = res_df2 |>
      dplyr::filter(volcano_class == "SIG_UP"),
    ggplot2::aes(color = volcano_class),
    alpha = 0.85, size = 1.45, stroke = 0
  ) +
  ggplot2::geom_point(
    data = res_df2 |>
      dplyr::filter(volcano_class == "DOWN"),
    ggplot2::aes(color = volcano_class),
    alpha = 0.95, size = 1.85, stroke = 0
  ) +
  ggplot2::geom_point(
    data = res_df2 |>
      dplyr::filter(volcano_class == "UP"),
    ggplot2::aes(color = volcano_class),
    alpha = 0.95, size = 1.85, stroke = 0
  ) +
  ggplot2::geom_vline(
    xintercept = c(-LOG2FC_CUTOFF, LOG2FC_CUTOFF),
    linetype = "dashed", linewidth = 0.45, color = "#666666"
  ) +
  ggplot2::geom_hline(
    yintercept = -log10(PADJ_CUTOFF),
    linetype = "dashed", linewidth = 0.45, color = "#666666"
  ) +
  ggrepel::geom_label_repel(
    data = label_df,
    ggplot2::aes(label = label),
    family = FONT_FAMILY,
    fontface = "italic",
    size = 3.5,
    color = "#1F1F1F",
    fill = "white",
    label.size = 0.25,
    label.r = grid::unit(0.10, "lines"),
    label.padding = grid::unit(0.08, "lines"),
    box.padding = 0.30,
    point.padding = 0.12,
    min.segment.length = 0,
    segment.color = "#666666",
    segment.size = 0.28,
    max.overlaps = Inf,
    seed = 123,
    show.legend = FALSE
  ) +
  ggplot2::scale_color_manual(
    values = c(
      "NS" = NS_COLOR,
      "SIG_DOWN" = DOWN_LIGHT_COLOR,
      "SIG_UP" = UP_LIGHT_COLOR,
      "DOWN" = DOWN_SIG_COLOR,
      "UP" = UP_SIG_COLOR
    ),
    breaks = c(
      "NS",
      "SIG_DOWN",
      "SIG_UP",
      "DOWN",
      "UP"
    ),
    labels = c(
      "NS" = paste0("NS (n=", n_ns, ")"),
      "SIG_DOWN" = paste0("Padj-only down (n=", n_sig_down, ")"),
      "SIG_UP" = paste0("Padj-only up (n=", n_sig_up, ")"),
      "DOWN" = paste0("Down (n=", n_down, ")"),
      "UP" = paste0("Up (n=", n_up, ")")
    )
  ) +
  ggplot2::scale_x_continuous(
    limits = x_limits,
    expand = ggplot2::expansion(
      mult = c(0.015, 0.015)
    )
  ) +
  ggplot2::scale_y_continuous(
    limits = y_limits,
    expand = ggplot2::expansion(
      mult = c(0, 0.025)
    )
  ) +
  ggplot2::labs(
    x = expression(log[2] * "(Fold Change)"),
    y = expression(-log[10] * "(adjusted " * italic(P) * "-value)")
  ) +
  ggplot2::guides(
    color = ggplot2::guide_legend(
      override.aes = list(size = 2.8, alpha = 1),
      nrow = 1, byrow = TRUE
    )
  ) +
  theme_pub() +
  ggplot2::theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.box.just = "center",
    
    legend.title = ggplot2::element_blank(),
    
    legend.text = ggplot2::element_text(
      size = 9.5,
      color = TEXT_COLOR
    ),
    
    legend.key.width = grid::unit(3.5, "mm"),
    legend.key.height = grid::unit(3.5, "mm"),
    
    legend.spacing.x = grid::unit(2.0, "mm"),
    legend.spacing.y = grid::unit(1.0, "mm"),
    
    legend.margin = ggplot2::margin(
      t = 1,
      r = 1,
      b = 1,
      l = 1,
      unit = "mm"
    ),
    
    legend.box.margin = ggplot2::margin(
      t = 2,
      r = 0,
      b = 0,
      l = -10,
      unit = "mm"
    ),
    
    plot.margin = ggplot2::margin(
      t = 2,
      r = 6,
      b = 10,
      l = 6,
      unit = "mm"
    )
  )
# ============================================================
# 9.1 输出柱状图统一分箱计数
# ============================================================

readr::write_tsv(
  hist_count_df,
  file.path(
    OUTDIR,
    "Volcano_top_histogram_bin_counts.tsv"
  )
)

# ============================================================
# 10. 拼接：上方柱状图 + 下方火山图
#
# patchwork会按同一列对齐两个panel。
# 柱状图与火山图使用同一x_limits，因此灰色和彩色区域上下对应。
# ============================================================

p_volcano_combined <- patchwork::wrap_plots(
  p_hist_top,
  p_volcano,
  ncol = 1,
  heights = c(
    TOP_HIST_HEIGHT_MM,
    VOLCANO_HEIGHT_MM
  ),
  guides = "keep"
)

# ============================================================
# 11. 保存输出
# ============================================================

## 单独保存上方柱状图
save_pub_plot(
  plot_object = p_hist_top,
  output_stem = file.path(
    OUTDIR,
    "Volcano_top_histogram_only"
  ),
  width_mm = FIG_WIDTH_MM,
  height_mm = TOP_HIST_HEIGHT_MM
)

## 单独保存火山图
save_pub_plot(
  plot_object = p_volcano,
  output_stem = file.path(
    OUTDIR,
    "Volcano_main_only"
  ),
  width_mm = FIG_WIDTH_MM,
  height_mm = VOLCANO_HEIGHT_MM
)

## 保存已经上下对齐并拼好的完整图
## 即使只运行本段代码，也不会因为 COMBINED_HEIGHT_MM 未定义而报错
combined_height_mm <- get0(
  "COMBINED_HEIGHT_MM",
  ifnotfound = get0(
    "TOP_HIST_HEIGHT_MM",
    ifnotfound = 24
  ) + get0(
    "VOLCANO_HEIGHT_MM",
    ifnotfound = 100
  )
)

save_pub_plot(
  plot_object = p_volcano_combined,
  output_stem = file.path(
    OUTDIR,
    "Volcano_histogram_combined_submission"
  ),
  width_mm = get0(
    "FIG_WIDTH_MM",
    ifnotfound = 120
  ),
  height_mm = combined_height_mm
)

# 结果总表
readr::write_tsv(
  res_df2,
  file.path(
    OUTDIR,
    "DESeq2_gene_results_with_volcano_class.tsv"
  )
)

message("Done.")
message(
  "拼接图输出：",
  file.path(
    OUTDIR,
    "Volcano_histogram_combined_submission.pdf/png/tiff"
  )
)
message(
  "柱状图采用统一分箱和堆叠显示，不会再出现灰色和彩色柱覆盖。"
)
message(
  "HISTOGRAM_USE_SQRT_SCALE = TRUE 时，仅压缩柱高显示，不改变原始分箱计数。"
)