#!/usr/bin/env Rscript
# Are the new Guadalajara peaks driven by ZeaL-V2 (PV24 seed, separate library batch) vs earlier lines?
# LOD at each new peak interval under: taxon; taxon + batch; earlier lines only; ZeaL-V2 lines only. No permutations.
# In: results/sim/zeal/rqtl_informative (cross, peaks). Out: rqtl_informative/jal_batch_check.csv
suppressPackageStartupMessages({
  library(qtl)
  library(data.table)
  library(here)
})
R <- here("results/sim/zeal/rqtl_informative")
cr <- readRDS(file.path(R, "zeal_dta_jal_cross.rds"))
v2 <- fread(here("data/zeal/zealv2_manifest.csv"))[Library_pool != "" & grepl("^Z", Pedigree), Pedigree]
ped <- as.character(cr$pheno$id)
b <- as.integer(ped %in% v2)
tx <- substr(ped, 1, 2)
X <- model.matrix(~tx)[, -1]
tr <- grep("_JAL$", names(cr$pheno), value = TRUE)
options(width = 170)
cat("lines: earlier", sum(b == 0), " ZeaL-V2", sum(b == 1), "\n")
print(table(tx, b))
print(rbindlist(lapply(tr, function(t) {
  y <- cr$pheno[[t]]
  k <- tx %in% c("Zv", "Zx")
  s <- summary(lm(y ~ tx + b, subset = k))$coefficients["b", ]
  data.table(trait = t, mean_earlier = mean(y[k & b == 0], na.rm = TRUE), mean_V2 = mean(y[k & b == 1], na.rm = TRUE), diff_adj = s[1], p = s[4])
})), digits = 3)
g <- pull.geno(cr)
cat("genotype fractions (Zv, Zx lines)\n")
for (i in 0:1) print(round(prop.table(table(factor(g[b == i & tx %in% c("Zv", "Zx"), ], 1:3, c("A", "H", "B")))), 3))
cr <- calc.genoprob(cr, step = 1, error.prob = 0.01, map.function = "haldane")
pc <- match(tr, names(cr$pheno))
sc <- function(cross, cov) scanone(cross, pheno.col = pc, method = "hk", addcovar = cov)
drop0 <- function(M) M[, apply(M, 2, sd) > 0, drop = FALSE]
S <- list(
  taxon = sc(cr, X), taxon_batch = sc(cr, cbind(X, b)),
  earlier = sc(subset(cr, ind = b == 0), X[b == 0, ]), v2only = sc(subset(cr, ind = b == 1), drop0(X[b == 1, ]))
)
pk <- fread(file.path(R, "jal_peaks_new_vs_old.csv"))[set == "new"]
mb <- as.numeric(sub(".*_", "", rownames(S$taxon))) / 1e6
mb[!grepl("^S[0-9]+_", rownames(S$taxon))] <- NA
gb <- function(r) { # frequency of any teosinte allele at the peak marker, by batch
  w <- which(!is.na(mb) & as.character(S$taxon$chr) == r$chr)
  m <- rownames(S$taxon)[w[which.min(abs(mb[w] - r$mb))]]
  k <- tx %in% c("Zv", "Zx")
  c(mean(g[k & b == 0, m] > 1, na.rm = TRUE), mean(g[k & b == 1, m] > 1, na.rm = TRUE))
}
res <- rbindlist(lapply(seq_len(nrow(pk)), function(i) {
  r <- pk[i]
  w <- which(as.character(S$taxon$chr) == r$chr & !is.na(mb) & mb >= r$lo - 0.01 & mb <= r$hi + 0.01)
  f <- gb(r)
  c(list(trait = r$trait, chr = r$chr, mb = r$mb, old = r$other_lod), lapply(S, function(s) max(s[w, toupper(r$trait)])), list(teo_earlier = f[1], teo_V2 = f[2]))
}))
fwrite(res, file.path(R, "jal_batch_check.csv"))
print(res[order(trait, -taxon)], digits = 3)
cat("genome-wide max LOD, taxon + batch\n")
print(sapply(tr, function(t) round(max(S$taxon_batch[[t]]), 2)))
