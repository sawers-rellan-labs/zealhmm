#!/usr/bin/env Rscript
# ZEAL R/qtl cross on the informative set: one 0.1 cM grid shared by all donors, each line's RTIGER segments read at it.
#
# Grid: the informative sites (Zx/Zv donors' own markers, run 2026-11-16, plus the Zd/Zl/Zh taxon union markers),
# placed on nilHMM's bundled v5 map (bp_to_cm) and thinned to markers >= MIN_CM apart by the greedy sweep (sort by cM,
# keep the first, skip all within MIN_CM), as zealgt bin/write_ancestry_grid.R does on the all-donor union. Each line's
# segments are read at the grid; a marker between two segments is missing.
# Cross: bcsft BC2S3 (as scripts/zeal_rqtl_scan.R), genotypes A = B73/B73 (state 0), H = het (1), B = donor/donor (2);
# pheno = id (zealgt sample_id, unique per sequenced sample), nil_id (short line id, for plots; 3 lines were sequenced in
# two wells and share it), pedigree (the key of the phenotype files), donor, taxon (the covariates), the last three
# looked up in zealgt meta/samples.csv (ZEALGT, default ~/repos/zealgt); map in cM, marker names chr<N>_<bp> (v5).
#
# In:  IN_DIR (default data/zeal/informative_cross/) from scripts/zeal_informative_collect.sbatch:
#      informative_sites.tsv.gz, segments.tsv.gz, contigs.txt, pipeline_grid/{chr<N>.grid.tsv, chr10_rqtl_headers.csv}
# Out: OUT_DIR (default results/zeal/informative_cross/): zeal_informative_cross.rds, zeal_informative_grid.tsv,
#      zeal_informative.ancestry.vcf.gz (+ .tbi; written from the cross, same calls), zeal_informative.segments.bed.gz
#      (+ .tbi; the segments the cross was read from, with nil_id)
# Run: Rscript scripts/zeal_informative_cross.R 2>&1 | tee agent/zeal_informative_cross_<YYYYMMDDHHMMSS>_<PID>.log
suppressPackageStartupMessages({
  library(data.table)
  library(qtl)
  library(nilHMM)
  library(here)
})
source(here("scripts/logging.R"))

IN_DIR <- Sys.getenv("IN_DIR", here("data/zeal/informative_cross"))
OUT_DIR <- Sys.getenv("OUT_DIR", here("results/zeal/informative_cross"))
MIN_CM <- as.numeric(Sys.getenv("MIN_CM", "0.1"))
ZEALGT <- Sys.getenv("ZEALGT", path.expand("~/repos/zealgt"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

# markers at least min_cm apart: sort by cM, keep a marker iff it lies min_cm past the last one kept
thin_grid <- function(sites, min_cm) {
  sites <- sites[order(cM, pos)]
  keep <- logical(nrow(sites))
  last <- -Inf
  for (i in seq_len(nrow(sites))) {
    if (sites$cM[i] - last >= min_cm) {
      keep[i] <- TRUE
      last <- sites$cM[i]
    }
  }
  sites[keep]
}

# ---- informative sites on the v5 map, thinned per chromosome ----------------
sites <- fread(file.path(IN_DIR, "informative_sites.tsv.gz"))
log_info("informative sites: %d (distinct chrom, pos, ref, alt)", nrow(sites))
sites <- unique(sites[, .(chrom, pos)])
log_info("distinct positions: %d", nrow(sites))
v5 <- load_map("v5")
to_cm <- bp_to_cm(v5)
sites[, chr := as.integer(sub("^chr", "", chrom))]
sites[, cM := to_cm(as.character(chr), pos)]
if (anyNA(sites$cM)) log_warn("%d sites without a cM, dropped", sum(is.na(sites$cM)))
sites <- sites[!is.na(cM)]
grid <- sites[, thin_grid(.SD, MIN_CM), by = chr][order(chr, cM)]
grid[, marker := sprintf("%s_%d", chrom, pos)]
span <- grid[, .(markers = .N, cm_span = max(cM) - min(cM)), by = chr][, bound := floor(cm_span / MIN_CM) + 1L]
log_info("grid: %d markers >= %.2f cM apart (%s)", nrow(grid), MIN_CM, paste(span$markers, collapse = "/"))
stopifnot(span$markers <= span$bound)

# ---- each line's state at the grid markers ----------------------------------
seg <- fread(file.path(IN_DIR, "segments.tsv.gz"), colClasses = list(character = c("donor", "chrom", "line")))
ld <- unique(seg[, .(line, donor)])
stopifnot(!anyDuplicated(ld$line)) # a line belongs to one donor
setorder(ld, donor, line)
log_info("segments: %d rows, %d lines, %d donors", nrow(seg), nrow(ld), uniqueN(ld$donor))
# short id and pedigree of each sample, from the zealgt sample sheet the genotypes were run from
ss <- fread(file.path(ZEALGT, "meta/samples.csv"))[, .(line = sample_id, nil_id, pedigree, ss_donor = donor)]
ld <- ss[ld, on = "line"]
stopifnot(!anyNA(ld$nil_id), all(ld$nil_id != ""), all(ld$pedigree != ""), identical(ld$ss_donor, ld$donor))
zealgt_commit <- system(sprintf("git -C %s log -1 --format=%%h -- meta/samples.csv", shQuote(ZEALGT)), intern = TRUE)
log_info(
  "ids: %d samples, %d nil_id (%d shared by two wells), zealgt meta/samples.csv at %s",
  nrow(ld), uniqueN(ld$nil_id), sum(duplicated(ld$nil_id)), zealgt_commit
)
# the segment holding each marker (0-based BED start), per line
calls <- seg[grid,
  on = .(chrom, start < pos, end >= pos), nomatch = NULL,
  .(line, marker = i.marker, state)
]
stopifnot(!anyDuplicated(calls, by = c("line", "marker"))) # segments of a line do not overlap
G <- matrix(NA_integer_, nrow(ld), nrow(grid), dimnames = list(ld$line, grid$marker))
G[cbind(match(calls$line, ld$line), match(calls$marker, grid$marker))] <- calls$state
log_info("calls: %d of %d missing (%.2f %%)", sum(is.na(G)), length(G), 100 * mean(is.na(G)))

# ---- checks against the pipeline outputs ------------------------------------
# the same lines per donor as the pipeline's chr10 R/qtl files
hdr <- readLines(file.path(IN_DIR, "pipeline_grid/chr10_rqtl_headers.csv"))
pl <- rbindlist(lapply(strsplit(hdr, ","), function(x) data.table(donor = x[1], line = x[-(1:4)])))
stopifnot(setequal(paste(pl$donor, pl$line), paste(ld$donor, ld$line)))
log_info("lines per donor match the pipeline's chr10 R/qtl files (%d lines)", nrow(pl))
# the local nilHMM v5 map against the pipeline's grid cM
pg <- rbindlist(lapply(Sys.glob(file.path(IN_DIR, "pipeline_grid/chr*.grid.tsv")), fread))
pg[, cm_local := to_cm(sub("^chr", "", chrom), bp)]
log_info(
  "v5 map: max |cM local - cM pipeline| = %.2e over %d pipeline grid markers",
  max(abs(pg$cm_local - pg$cM)), nrow(pg)
)
stopifnot(max(abs(pg$cm_local - pg$cM)) < 1e-6)

# ---- the cross (written as csvs and read back, so read.cross builds it) ------
tmp <- tempfile("zeal_cross")
dir.create(tmp)
gc <- matrix(c("A", "H", "B")[G + 1L], nrow(G))
gc[is.na(gc)] <- "-"
gen <- rbind(
  c("id", grid$marker),
  c("", as.character(grid$chr)),
  c("", sprintf("%.6f", grid$cM)),
  cbind(ld$line, gc)
)
fwrite(as.data.table(gen), file.path(tmp, "geno.csv"), col.names = FALSE, quote = FALSE)
fwrite(
  data.table(id = ld$line, nil_id = ld$nil_id, pedigree = ld$pedigree, donor = ld$donor, taxon = sub("\\..*", "", ld$donor)),
  file.path(tmp, "pheno.csv")
)
cross <- read.cross(
  format = "csvs", dir = tmp, genfile = "geno.csv", phefile = "pheno.csv",
  genotypes = c("A", "H", "B"), alleles = c("A", "B"), na.strings = "-",
  estimate.map = FALSE, BC.gen = 2, F.gen = 3, crosstype = "bcsft"
)
commit <- system("git rev-parse --short HEAD", intern = TRUE)
attr(cross, "zeal") <- list(
  built = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
  zealhmm_commit = commit,
  markers = sprintf("informative set (Zx/Zv own markers, run 2026-11-16; Zd/Zl/Zh taxon union), %d sites", nrow(sites)),
  grid = sprintf("greedy >= %.2f cM on nilHMM %s v5 map", MIN_CM, packageVersion("nilHMM")),
  genotypes = "A = B73/B73, H = het, B = donor/donor (RTIGER segments, zealgt)",
  covariates = "pheno$donor (family), pheno$taxon",
  ids = sprintf(
    "id = zealgt sample_id; nil_id (plots) and pedigree (phenotype join) from zealgt meta/samples.csv at %s",
    zealgt_commit
  )
)
saveRDS(cross, file.path(OUT_DIR, "zeal_informative_cross.rds"))
fwrite(grid[, .(marker, chr, bp = pos, cM)], file.path(OUT_DIR, "zeal_informative_grid.tsv"), sep = "\t")
log_info(
  "cross: %s | %d lines, %d markers, %d chr | %s", paste(class(cross), collapse = "/"),
  nind(cross), totmar(cross), nchr(cross), file.path(OUT_DIR, "zeal_informative_cross.rds")
)
print(table(cross$pheno$taxon))

# ---- VCF from the cross itself (same calls), on the informative site's REF/ALT ------------------------------------
stamp <- attr(cross, "zeal")
cg <- pull.geno(cross) # lines x markers, 1 = A, 2 = H, 3 = B
stopifnot(identical(colnames(cg), grid$marker), identical(as.character(cross$pheno$id), ld$line))
alleles <- unique(fread(file.path(IN_DIR, "informative_sites.tsv.gz"))[, .(chrom, pos, ref, alt)], by = c("chrom", "pos"))
vg <- alleles[grid, on = .(chrom, pos)]
stopifnot(!anyNA(vg$ref))
gt <- matrix(c("0/0", "0/1", "1/1")[t(cg)], ncol(cg))
gt[is.na(gt)] <- "./."
vcf <- file.path(OUT_DIR, "zeal_informative.ancestry.vcf")
writeLines(c(
  "##fileformat=VCFv4.2",
  readLines(file.path(IN_DIR, "contigs.txt")),
  sprintf("##zeal_build=%s; zealhmm %s; %s; %s", stamp$built, stamp$zealhmm_commit, stamp$markers, stamp$grid),
  "##INFO=<ID=CM,Number=1,Type=Float,Description=\"Position on the B73 v5 consensus map (cM), as in the R/qtl cross\">",
  paste0(
    "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Ancestry dosage from RTIGER segments: 0/0 B73/B73, ",
    "0/1 het, 1/1 donor/donor (the line's donor); on the informative site's REF/ALT, not the line's bases\">"
  ),
  paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", ld$line), collapse = "\t")
), vcf)
body <- data.table(
  vg$chrom, vg$pos, vg$marker, vg$ref, vg$alt, ".", ".", sprintf("CM=%.4f", vg$cM), "GT",
  as.data.table(gt)
)
fwrite(body, vcf, sep = "\t", col.names = FALSE, append = TRUE, quote = FALSE)
system2("bgzip", c("-f", vcf))
system2("tabix", c("-f", "-p", "vcf", paste0(vcf, ".gz")))
log_info("VCF: %d markers x %d lines | %s.gz", nrow(vg), length(ld$line), vcf)

# ---- segments BED: the intervals the cross was read from ----------------------------------------------------------
bed <- file.path(OUT_DIR, "zeal_informative.segments.bed")
writeLines(c(
  sprintf("# zeal_build=%s; zealhmm %s; RTIGER segments (zealgt), 0-based start", stamp$built, stamp$zealhmm_commit),
  "#chrom\tstart\tend\tline\tstate\tdonor\tnil_id"
), bed)
sb <- seg[, .(chrom, start, end, line, state, donor)][, k := as.integer(sub("^chr", "", chrom))]
sb[ld, nil_id := i.nil_id, on = "line"]
stopifnot(!anyNA(sb$nil_id))
setorder(sb, k, start, end, line)
fwrite(sb[, !"k"], bed, sep = "\t", col.names = FALSE, append = TRUE, quote = FALSE)
system2("bgzip", c("-f", bed))
system2("tabix", c("-f", "-p", "bed", paste0(bed, ".gz")))
log_info("BED: %d segments | %s.gz (state 0 B73/B73, 1 het, 2 donor/donor)", nrow(sb), bed)
