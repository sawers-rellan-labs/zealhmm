#!/usr/bin/env Rscript
# Guadalajara seed origin -> ZEAL pedigree, from the Genealogia2 column of the field book.
# Replaces gdl_lineid_attempt.csv, which left 444 ZEAL lines (408 PV24, 36 PV23) without a pedigree.
# In:  data/zeal/gdl/GDL BZea evals CUCBA.csv
# Out: data/zeal/gdl/gdl_lineid_genealogia2.csv (origen, genealogia, line_id_from_genealogia)
# Run: Rscript scripts/zeal_gdl_ids.R
suppressPackageStartupMessages({
  library(data.table)
  library(here)
})
d <- fread(here("data/zeal/gdl/GDL BZea evals CUCBA.csv"), colClasses = "character")
setnames(d, 5:6, c("genealogia", "line_id_from_genealogia")) # Genealogia, Genealogia2
x <- unique(d[, .(origen = Origen, genealogia, line_id_from_genealogia)])
x[!grepl("^Z[a-z][.][0-9]{4}_P", line_id_from_genealogia), line_id_from_genealogia := ""]
z <- x[line_id_from_genealogia != ""]
stopifnot(!anyDuplicated(z$origen), !anyDuplicated(z$line_id_from_genealogia))
fwrite(x, here("data/zeal/gdl/gdl_lineid_genealogia2.csv"))
cat("origins with a ZEAL pedigree:", nrow(z), "\n")
