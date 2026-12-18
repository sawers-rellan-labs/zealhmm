#!/usr/bin/env Rscript
# Guadalajara (JAL) QTL scans: new informative-marker cross vs original RTIGER mosaic.
# Taxon-covariate model, 1,000-permutation 5% thresholds, peakdrop = 5 peaks, B73 v5 positions.
# In:  results/sim/zeal/rqtl_informative, results/sim/zeal/rqtl_jal_old
# Out: results/sim/zeal/rqtl_informative/jal_peaks_new_vs_old.csv, results/sim/zeal/figures/jal_lod_new_vs_old_{1,2}.png
# Run: Rscript scripts/zeal_jal_compare.R
suppressPackageStartupMessages({
  library(data.table)
  library(here)
  library(ggplot2)
})
source(here("scripts/detect_peaks_peakdrop.R"))
R <- here("results/sim/zeal")
SET <- c(new = "rqtl_informative", old = "rqtl_jal_old")
LAB <- c(new = "New genotypes", old = "Original genotypes")
TR <- c(
  dta_jal = "Days to anthesis", dts_jal = "Days to silking", ph_jal = "Plant height", eh_jal = "Ear height",
  en_jal = "Ear number", fw_jal = "Field weight", inc_jal = "Disease incidence", sev_jal = "Disease severity"
)
so <- list()
pk <- list()
for (s in names(SET)) {
  run_peakdrop(names(TR), rq = file.path(R, SET[s]))
  for (t in names(TR)) {
    d <- fread(file.path(R, SET[s], sprintf("zeal_%s_scanone_taxon.csv", t)))
    d[, mb := bp_interp(.SD)(pos) / 1e6, by = chr, .SDcols = c("marker", "pos")]
    thr <- as.numeric(summary(readRDS(file.path(R, SET[s], sprintf("zeal_%s_perms_taxon.rds", t))), alpha = 0.05))[1]
    so[[paste(s, t)]] <- d[, .(set = s, trait = t, chr, mb, lod, thr)]
    p <- peakdrop_peaks(d[, .(marker, chr, pos, lod)], thr)
    if (nrow(p)) pk[[paste(s, t)]] <- p[, .(set = s, trait = t, chr, mb = pos_mb, lod, thr = thresh, lo = ci_left / 1e6, hi = ci_right / 1e6)]
  }
}
so <- rbindlist(so)
pk <- rbindlist(pk)
# LOD of the other scan at each peak's interval, and whether the other scan has a peak overlapping it
other <- function(i) {
  r <- pk[i]
  o <- setdiff(names(SET), r$set)
  hit <- pk[set == o & trait == r$trait & chr == r$chr & lo <= r$hi & hi >= r$lo]
  x <- so[set == o & trait == r$trait & chr == r$chr & mb >= r$lo - 0.5 & mb <= r$hi + 0.5]
  list(other_peak = nrow(hit) > 0, other_lod = if (nrow(x)) max(x$lod) else NA_real_)
}
pk[, c("other_peak", "other_lod") := rbindlist(lapply(.I, other))]
fwrite(pk[order(trait, chr, mb)], file.path(R, SET["new"], "jal_peaks_new_vs_old.csv"))
options(width = 160)
print(pk[order(match(trait, names(TR)), set, -lod)], nrows = 200, digits = 3)

len <- so[, .(L = max(mb)), by = chr][order(chr)]
len[, off := cumsum(shift(L + 12, fill = 0))]
so[len, x := mb + i.off, on = "chr"]
so[, `:=`(Trait = factor(TR[trait], TR), Genotypes = factor(LAB[set], LAB))]
th <- unique(so[, .(Trait, Genotypes, thr)])
for (k in 1:2) {
  use <- TR[if (k == 1) 1:4 else 5:8]
  g <- ggplot(so[Trait %in% use], aes(x, lod, color = Genotypes, group = interaction(Genotypes, chr))) +
    geom_hline(data = th[Trait %in% use], aes(yintercept = thr, color = Genotypes), linetype = "dashed", linewidth = 0.5, show.legend = FALSE) +
    geom_line(data = ~ .x[Genotypes == LAB["old"]], linewidth = 0.7) +
    geom_line(data = ~ .x[Genotypes == LAB["new"]], linewidth = 0.7) +
    facet_wrap(~Trait, ncol = 1, scales = "free_y") +
    scale_color_manual(values = c("New genotypes" = "#0072B2", "Original genotypes" = "#E69F00"), limits = unname(LAB)) +
    scale_x_continuous(breaks = len$off + len$L / 2, labels = len$chr, expand = c(0.01, 0)) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(c(0, 0.08))) +
    labs(
      title = "LOD profiles for ZEAL traits in Guadalajara, 2024",
      subtitle = "Haley-Knott interval mapping, taxon covariate; dashed lines: 5% genome-wide thresholds (1,000 permutations)\nNew genotypes: n = 1,309-1,335 lines; original genotypes: n = 934-952 lines",
      x = "Chromosome (B73 v5 position)", y = "LOD", color = NULL
    ) +
    theme_bw(base_size = 18) +
    theme(
      legend.position = "top", panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
      plot.subtitle = element_text(size = 14), strip.background = element_rect(fill = "white")
    )
  ggsave(file.path(R, "figures", sprintf("jal_lod_new_vs_old_%d.png", k)), g, width = 14, height = 14, dpi = 130, bg = "white")
}
