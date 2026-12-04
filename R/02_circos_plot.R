#!/usr/bin/env Rscript
# =============================================================================
# 02_circos_plot.R
#
# Circular genome plot of clone-specific variants (output of
# 01_filter_mutant_specific_variants.R) on the 14 nuclear chromosomes of
# Toxoplasma gondii GT1.
#
# Tracks (outside -> inside):
#   1. selected genes of interest (label + tick)
#   2. scale (Mb)
#   3. chromosomes
#   4. one track per resistant clone; points = variants coloured by effect
#
# Only variants on the chromosomes listed in the size table and belonging to
# the four effect classes below are drawn (variants on unassembled contigs,
# synonymous, in-frame and splice-region variants are not shown).
#
# Usage:
#   Rscript R/02_circos_plot.R [results_dir=results] [data_dir=data] [out_prefix=results/circos_plot]
# =============================================================================

suppressPackageStartupMessages({
  library(circlize)
  library(readr)
  library(dplyr)
})

args        <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args) >= 1) args[1] else "results"
data_dir    <- if (length(args) >= 2) args[2] else "data"
out_prefix  <- if (length(args) >= 3) args[3] else file.path(results_dir, "circos_plot")

chr_file <- file.path(data_dir, "chromosome_sizes_GT1.tsv")
ess_file <- file.path(data_dir, "essential_genes_with_TgXPO1.csv")
clones   <- LETTERS[1:7]
variant_files <- setNames(file.path(results_dir, paste0(clones, "_specific.tsv")), clones)

# --- Chromosome sizes (first row = blank "spacer" sector used for track labels)
chr_sizes <- read.table(chr_file, header = TRUE, sep = "\t", quote = "",
                        stringsAsFactors = FALSE, strip.white = TRUE,
                        check.names = FALSE)
names(chr_sizes) <- c("chrom", "size")
chr_sizes$chrom[is.na(chr_sizes$chrom) | chr_sizes$chrom == ""] <- "Spacer"
chr_levels <- chr_sizes$chrom

# --- Genes of interest
ess <- read_csv(ess_file, show_col_types = FALSE) %>%
  mutate(mid = (start + end) / 2)

# --- Clone-specific variants
variants <- bind_rows(lapply(names(variant_files), function(id) {
  f <- variant_files[[id]]
  if (!file.exists(f)) stop("Cannot find file: ", f)
  read_tsv(f, col_types = cols(chrom = "c", pos = "d", gene = "c", effect = "c")) %>%
    mutate(sample = id)
}))

effect_colors <- c(
  non_coding_variant      = "#999999",
  splicing_variant        = "#e7298a",
  stop_frameshift_variant = "#7570b3",
  missense_variant        = "#ff7f00"
)

variants <- variants %>%
  filter(chrom %in% chr_levels, effect %in% names(effect_colors)) %>%
  mutate(col = unname(effect_colors[effect]))
message("Variants drawn: ", nrow(variants))

chrom_colors <- setNames(c(
  "#f0f0f0",                                   # Spacer
  "#8b0000", "#692c4e", "#48599d", "#2685eb",  # Ia, Ib, II, III
  "#1795d9", "#0e9ca6", "#05a373", "#27a04c",  # IV, V, VI, VIIa
  "#769430", "#c48815", "#ff8900", "#ffb000",  # VIIb, VIII, IX, X
  "#ffd800", "#ffff00"                         # XI, XII
), chr_levels)

draw_circos <- function() {
  circos.clear()
  par(mar = c(1, 1, 1, 1))
  circos.par(start.degree = 90, gap.degree = 2,
             track.margin = c(0.01, 0.01), cell.padding = c(0, 0, 0, 0))
  circos.initialize(sectors = chr_sizes$chrom, xlim = cbind(0, chr_sizes$size))

  # 1. Genes of interest
  circos.trackPlotRegion(ylim = c(0, 1), track.height = 0.12, bg.border = NA,
    panel.fun = function(x, y) {
      s <- CELL_META$sector.index
      if (s == "Spacer") return()
      d <- ess[ess$chrom == s, , drop = FALSE]
      for (i in seq_len(nrow(d))) {
        circos.segments(d$mid[i], 0, d$mid[i], 0.3, col = "black", lwd = 0.4)
        circos.text(d$mid[i], 0.8, labels = d$description[i],
                    facing = "bending.outside", niceFacing = TRUE,
                    cex = 0.7, adj = c(0.5, 0.5))
      }
    })

  # 2. Scale (Mb)
  circos.trackPlotRegion(ylim = c(0, 1), track.height = 0.03, bg.border = NA,
    panel.fun = function(x, y) {
      if (CELL_META$sector.index == "Spacer") return()
      at <- pretty(CELL_META$xlim, n = 4)
      circos.axis(h = "bottom", major.at = at, labels = at / 1e6,
                  labels.cex = 0.4, labels.niceFacing = TRUE,
                  major.tick.length = mm_y(0.5), minor.ticks = 0)
    })

  # 3. Chromosomes
  circos.trackPlotRegion(ylim = c(0, 1), track.height = 0.05, bg.border = NA,
    bg.col = chrom_colors[chr_levels],
    panel.fun = function(x, y) {
      s <- CELL_META$sector.index
      if (s != "Spacer")
        circos.text(mean(CELL_META$xlim), 0.5, labels = s,
                    facing = "bending.inside", niceFacing = TRUE, cex = 0.7)
    })

  # 4. One track per clone
  for (id in clones) {
    sd <- variants[variants$sample == id, , drop = FALSE]
    circos.trackPlotRegion(ylim = c(0, 1), track.height = 0.06,
      bg.border = NA, bg.col = "#f0f0f0",
      panel.fun = function(x, y) {
        s <- CELL_META$sector.index
        if (s == "Spacer") {
          circos.text(mean(CELL_META$xlim), 0.5, labels = id,
                      facing = "downward", niceFacing = TRUE, cex = 0.8)
          return()
        }
        d <- sd[sd$chrom == s, , drop = FALSE]
        if (nrow(d) > 0)
          circos.points(d$pos, rep(0.5, nrow(d)), pch = 16, cex = 0.9, col = d$col)
      })
  }

  par(xpd = TRUE)
  legend("topleft", legend = names(effect_colors), col = unname(effect_colors),
         pch = 16, bty = "n", cex = 0.8)
  circos.clear()
}

pdf(paste0(out_prefix, ".pdf"), width = 9, height = 9)
draw_circos(); invisible(dev.off())
svg(paste0(out_prefix, ".svg"), width = 9, height = 9)
draw_circos(); invisible(dev.off())
message("Written: ", out_prefix, ".pdf / .svg")
