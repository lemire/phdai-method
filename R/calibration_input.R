# Build the calibration table from original passages and their revisions
# (R twin of python/calibration_input.py).
#
#   Rscript R/calibration_input.R PASSAGES.csv REVISED.jsonl [REVISED.jsonl ...] OUT.csv
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: PASSAGES.csv REVISED.jsonl [...] OUT.csv")
out <- args[length(args)]
p <- fread(args[1], colClasses = "character", na.strings = NULL, encoding = "UTF-8")
if (!"type" %in% names(p)) p[, type := "all"]
rows <- p[, .(doc_id = paste0(pair, "|original"), lang, type, pair,
              role = "original", model = "", prompt = "", source_id, text)]
for (f in args[2:(length(args) - 1)]) {
  v <- stream_in(file(f), verbose = FALSE)
  setDT(v)
  o <- p[match(v$pair, p$pair)]
  rows <- rbind(rows, data.table(doc_id = paste(v$pair, v$model, v$prompt, sep = "|"),
                                 lang = o$lang, type = o$type, pair = v$pair, role = "revised",
                                 model = v$model, prompt = v$prompt, source_id = o$source_id,
                                 text = v$text))
}
if (anyDuplicated(rows$doc_id)) stop("duplicate (pair, model, prompt)")
fwrite(rows, out)
cat(nrow(p), "passages,", nrow(rows) - nrow(p), "revisions ->", out, "\n")
