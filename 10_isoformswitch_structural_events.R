library(readr)
library(dplyr)
library(tibble)
library(stringr)
library(IsoformSwitchAnalyzeR)

sample_info <- tibble::tribble(
  ~sampleID,        ~condition,
  "mock1",          "Mock",
  "mock2",          "Mock",
  "mock3",          "Mock",
  "HBV-PLC241205",  "HBV",
  "HBV-PLC241230",  "HBV",
  "HBV-PLC250226",  "HBV"
)

counts <- read_tsv(
  "/mnt/gxy/host-virus/HIV-CEll/hbv-plc/trans/plc_Mock_vs_HBV/plc_Mock_vs_HBV/plc_Mock_vs_HBV.transcript_grouped_file_name_counts.tsv",
  show_col_types = FALSE
)

tpm <- read_tsv(
  "/mnt/gxy/host-virus/HIV-CEll/hbv-plc/trans/plc_Mock_vs_HBV/plc_Mock_vs_HBV/plc_Mock_vs_HBV.transcript_grouped_file_name_tpm.tsv",
  show_col_types = FALSE
)

colnames(counts)[1] <- "isoform_id"
colnames(tpm)[1] <- "isoform_id"

count_matrix <- counts %>%
  dplyr::select(
    isoform_id,
    all_of(sample_info$sampleID)
  ) %>%
  mutate(
    across(
      all_of(sample_info$sampleID),
      as.numeric
    )
  )

tpm_matrix <- tpm %>%
  dplyr::select(
    isoform_id,
    all_of(sample_info$sampleID)
  ) %>%
  mutate(
    across(
      all_of(sample_info$sampleID),
      as.numeric
    )
  )

design_matrix <- sample_info

gtf_file <- "/mnt/gxy/host-virus/HIV-CEll/hbv-plc/trans/plc_Mock_vs_HBV/plc_Mock_vs_HBV/plc_Mock_vs_HBV.extended_annotation.gtf"

filtered_gtf_file <- "/mnt/gxy/host-virus/HIV-CEll/hbv-plc/trans/plc_Mock_vs_HBV/plc_Mock_vs_HBV/plc_Mock_vs_HBV.extended_annotation.quantified_only.gtf"

count_tx <- unique(count_matrix$isoform_id)
tpm_tx   <- unique(tpm_matrix$isoform_id)
quant_tx <- intersect(count_tx, tpm_tx)

gtf_lines <- readLines(gtf_file)

gtf_tx_in_line <- str_match(
  gtf_lines,
  'transcript_id "([^"]+)"'
)[, 2]

gtf_tx <- unique(gtf_tx_in_line)
gtf_tx <- gtf_tx[!is.na(gtf_tx) & gtf_tx != ""]

overlap_tx <- intersect(quant_tx, gtf_tx)

cat("\nID matching before filtering:\n")
cat("count isoforms:", length(count_tx), "\n")
cat("TPM isoforms:", length(tpm_tx), "\n")
cat("quant isoforms:", length(quant_tx), "\n")
cat("GTF isoforms:", length(gtf_tx), "\n")
cat("overlap:", length(overlap_tx), "\n")
cat("quant only:", length(setdiff(quant_tx, gtf_tx)), "\n")
cat("GTF only:", length(setdiff(gtf_tx, quant_tx)), "\n")

keep_line <- grepl("^#", gtf_lines) |
  (!is.na(gtf_tx_in_line) & gtf_tx_in_line %in% quant_tx)

writeLines(
  gtf_lines[keep_line],
  filtered_gtf_file
)

filtered_lines <- readLines(filtered_gtf_file)

filtered_tx <- str_match(
  filtered_lines,
  'transcript_id "([^"]+)"'
)[, 2]

filtered_tx <- unique(filtered_tx)
filtered_tx <- filtered_tx[!is.na(filtered_tx) & filtered_tx != ""]

cat("\nAfter filtering:\n")
cat("filtered GTF isoforms:", length(filtered_tx), "\n")
cat("filtered GTF - quant overlap:", length(intersect(filtered_tx, quant_tx)), "\n")

switch_list <- importRdata(
  isoformCountMatrix   = as.data.frame(count_matrix),
  isoformRepExpression = as.data.frame(tpm_matrix),
  designMatrix         = design_matrix,
  isoformExonAnnoation = filtered_gtf_file,
  ignoreAfterPeriod    = FALSE,
  ignoreAfterBar       = TRUE,
  ignoreAfterSpace     = TRUE
)
switch_list <- preFilter(
  switchAnalyzeRlist = switch_list,
  geneExpressionCutoff = 0,
  isoformExpressionCutoff = 0,
  removeSingleIsoformGenes = TRUE
)

switch_list_splicing <- analyzeAlternativeSplicing(
  switchAnalyzeRlist = switch_list,
  onlySwitchingGenes = FALSE
)

as_event <- switch_list_splicing$AlternativeSplicingAnalysis

write_tsv(
  as_tibble(as_event),
  "/mnt/gxy/host-virus/HIV-CEll/hbv-plc/trans/09_IsoQuant_transcript_structural_AS_events.tsv"
)

message("Done.")
message("Generated: 09_IsoQuant_transcript_structural_AS_events.tsv")