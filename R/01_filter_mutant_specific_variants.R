#!/usr/bin/env Rscript
# =============================================================================
# 01_filter_mutant_specific_variants.R
#
# Extract variants specific to each resistant clone (absent from the parental
# line) from the wide variant table produced by pipeline/RNA_Varcall_v2.0.sh
# (rna_varcall_tgondii/report/combined.wide.tsv).
#
# A variant is retained for clone X when:
#   - clone X carries an alternate allele         (GT_X in 1, 2, 3)
#   - the parental line is reference or no-call   (GT_WT in 0, ".")
#   - read depth is >= DP_MIN in both             (DP_WT >= DP_MIN & DP_X >= DP_MIN)
#
# Usage:
#   Rscript R/01_filter_mutant_specific_variants.R \
#       <combined.wide.tsv> [output_dir=results] [dp_min=5] [parental=WT]
#
# Outputs (in output_dir):
#   variants_specific_WT_vs_mutants.xlsx  one sheet per clone, all columns
#   <clone>_specific.tsv                  chrom, pos, gene, effect (grouped)
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(openxlsx)
})

args     <- commandArgs(trailingOnly = TRUE)
in_file  <- if (length(args) >= 1) args[1] else "combined.wide.tsv"
out_dir  <- if (length(args) >= 2) args[2] else "results"
dp_min   <- if (length(args) >= 3) as.numeric(args[3]) else 5
parental <- if (length(args) >= 4) args[4] else "WT"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# -----------------------------------------------------------------------------
# Load table. Every column is read as text so that comma-separated fields
# (e.g. AD = "0,100") are never coerced to numbers; DP is converted explicitly.
# -----------------------------------------------------------------------------
data <- read_tsv(in_file, col_types = cols(.default = col_character()),
                 na = character(), progress = FALSE)

# Gene IDs in the SnpEff output carry the transcript suffix of the ToxoDB GTF
# (e.g. TGGT1_249530-t26_1). Strip it to report gene IDs (TGGT1_249530).
data <- data %>% mutate(gene = str_remove_all(gene, "-t\\d+_\\d+"))

dp_cols <- grep("^DP_", names(data), value = TRUE)
data <- data %>%
  mutate(across(all_of(dp_cols), ~ suppressWarnings(as.numeric(.x))))

# Clones = every sample with a GT_ column other than the parental line
clones <- setdiff(sub("^GT_", "", grep("^GT_", names(data), value = TRUE)), parental)
message("Parental line: ", parental, " | clones: ", paste(clones, collapse = ", "),
        " | DP_MIN = ", dp_min)

filter_clone <- function(df, clone) {
  gt_c <- df[[paste0("GT_", clone)]]
  gt_p <- df[[paste0("GT_", parental)]]
  dp_c <- df[[paste0("DP_", clone)]]
  dp_p <- df[[paste0("DP_", parental)]]
  keep <- gt_c %in% c("1", "2", "3") &
          gt_p %in% c("0", ".") &
          !is.na(dp_c) & !is.na(dp_p) &
          dp_c >= dp_min & dp_p >= dp_min
  df[keep, , drop = FALSE]
}

# -----------------------------------------------------------------------------
# Group SnpEff effect terms for display
# -----------------------------------------------------------------------------
recode_effect <- function(effect) {
  case_when(
    effect %in% c("downstream_gene_variant", "upstream_gene_variant",
                  "intergenic_region", "intron_variant") ~ "non_coding_variant",
    effect %in% c("splice_donor_variant&intron_variant",
                  "splice_acceptor_variant&intron_variant") ~ "splicing_variant",
    effect %in% c("stop_gained", "frameshift_variant") ~ "stop_frameshift_variant",
    TRUE ~ effect
  )
}

# -----------------------------------------------------------------------------
# Write outputs
# -----------------------------------------------------------------------------
wb <- createWorkbook()
summary_tab <- data.frame(clone = character(), n_specific = integer())

for (cl in clones) {
  filtered <- filter_clone(data, cl)
  sheet <- paste0(cl, "_specific")
  addWorksheet(wb, sheet)
  writeData(wb, sheet, filtered)

  short <- filtered %>%
    transmute(chrom  = str_remove(chrom, "^TGGT1_chr"),
              pos,
              gene,
              effect = recode_effect(effect))
  write_tsv(short, file.path(out_dir, paste0(sheet, ".tsv")))

  summary_tab <- rbind(summary_tab, data.frame(clone = cl, n_specific = nrow(filtered)))
}

saveWorkbook(wb, file.path(out_dir, "variants_specific_WT_vs_mutants.xlsx"),
             overwrite = TRUE)
print(summary_tab, row.names = FALSE)
message("Done. Outputs written to ", normalizePath(out_dir))
