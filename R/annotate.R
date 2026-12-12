# Step 1 in R: texts -> lemma tables, with UDPipe (package udpipe).
#
#   Rscript R/annotate.R CONFIG INPUT.csv[.gz] WORKDIR [CORES]
#
# Same input and the same four output tables as python/annotate.py (see its
# header), with the same token rules.  The lemmatiser differs (UDPipe models
# from cfg$udpipe_models instead of spaCy), so the lemmas differ slightly:
# analyse a corpus with the tables of one annotator only.  The models are
# downloaded once into the folder named by the environment variable
# LEXCESS_MODELS (default: ./models).

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: Rscript R/annotate.R CONFIG INPUT WORKDIR [CORES]")
.file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(.file)), "lexcess.R"))
suppressPackageStartupMessages(library(udpipe))

cfg <- load_config(args[1])
input <- args[2]; workdir <- args[3]
cores <- if (length(args) >= 4) as.integer(args[4]) else 1L
col <- cfg$columns
dir.create(workdir, recursive = TRUE, showWarnings = FALSE)
model_dir <- Sys.getenv("LEXCESS_MODELS", "models")
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)

LETTERS_ <- "A-Za-zÀ-ÖØ-öø-ɏ"
WORDLIKE <- sprintf("^[%s]+(?:['\\-][%s]+)*'?$", LETTERS_, LETTERS_)
ACRONYM <- "^.[^a-zà-ÿ]*[A-ZÀ-Þ]"
ELIDED <- c("d'" = "de", "l'" = "le", "n'" = "ne", "s'" = "se", "c'" = "ce", "ç'" = "ce",
            "j'" = "je", "m'" = "me", "t'" = "te", "qu'" = "que", "lorsqu'" = "lorsque",
            "puisqu'" = "puisque", "jusqu'" = "jusque", "quelqu'" = "quelque",
            "quoiqu'" = "quoique", "presqu'" = "presque")
LETTER_WORDS <- c("à", "a", "y", "ô", "i", "o")
SKIP_POS <- c("PUNCT", "SPACE", "SYM", "NUM", "X")

md5_half <- function(x) vapply(x, function(s) strtoi(substr(
  digest::digest(s, algo = "md5", serialize = FALSE), 1, 2), 16L) %% 2L, integer(1),
  USE.NAMES = FALSE)

df <- fread(input, colClasses = list(character = col$id), na.strings = "", encoding = "UTF-8")
if (!(col$time %in% names(df))) df[[col$time]] <- 0L
if (anyDuplicated(df[[col$id]])) stop("ids are not unique")
langs <- if (!is.null(col$lang)) df[[col$lang]] else rep(cfg$default_lang, nrow(df))
texts <- df[[col$text]]; texts[is.na(texts)] <- ""

tok_all <- list()
for (lang in csort(unique(langs))) {
  mname <- cfg$udpipe_models[[lang]]
  if (is.null(mname)) { message("no UDPipe model for ", lang, ": skipped"); next }
  hit <- list.files(model_dir, pattern = paste0("^", mname, ".*\\.udpipe$"), full.names = TRUE)
  mfile <- if (length(hit)) hit[1] else
    udpipe_download_model(mname, model_dir = model_dir)$file_model
  model <- udpipe_load_model(mfile)
  idx <- which(langs == lang)
  message(lang, ": ", length(idx), " texts")
  a <- udpipe(data.frame(doc_id = df[[col$id]][idx], text = texts[idx]), model,
              parallel.cores = cores, tagger = "default", parser = "none")
  setDT(a)
  a <- a[!is.na(upos), .(doc_id, token, lemma, upos)]
  a[, lang := lang]
  tok_all[[lang]] <- a
}
tok <- rbindlist(tok_all)

# token rules (same as python/annotate.py, lemma_of)
tok[, text := gsub("’", "'", token, fixed = TRUE)]
tok <- tok[!(upos %in% SKIP_POS) & grepl(WORDLIKE, text, perl = TRUE)]
tok <- tok[!(nchar(text) <= 4 & grepl(ACRONYM, text, perl = TRUE))]
tok[, lem := tolower(gsub("’", "'", lemma, fixed = TRUE))]
tok[is.na(lem), lem := tolower(text)]
tok[lang == "fr" & lem %in% names(ELIDED), lem := ELIDED[lem]]
tok <- tok[grepl(WORDLIKE, lem, perl = TRUE) & !(nchar(lem) == 1 & !(lem %in% LETTER_WORDS))]
for (lg in names(cfg$lemma_fix)) {
  fx <- unlist(cfg$lemma_fix[[lg]])
  tok[lang == lg & lem %in% names(fx), lem := fx[lem]]
}

nw <- tok[, .(n_words = .N), by = doc_id]
inc <- tok[upos != "PROPN", .(n = .N), by = .(doc_id, lemma = lem)][
  order(doc_id, lemma, method = "radix")]
lpos <- tok[, .(n = .N), by = .(lang, lemma = lem, pos = upos)][
  order(lang, lemma, pos, method = "radix")]
forms <- tok[upos != "PROPN", .(n = .N), by = .(lang, lemma = lem, form = tolower(text))][
  order(lang, lemma, form, method = "radix")]

meta <- copy(df)[, (col$text) := NULL]
setnames(meta, c(col$id, col$time), c("doc_id", "time"))
if (!is.null(col$lang) && col$lang != "lang") setnames(meta, col$lang, "lang")
if (is.null(col$lang)) meta[, lang := cfg$default_lang]
if (!is.null(col$type) && col$type != "type") setnames(meta, col$type, "type")
if (is.null(col$type)) meta[, type := "all"]
if (!("half" %in% names(meta))) meta[, half := md5_half(doc_id)]
meta[, n_words := nw$n_words[match(doc_id, nw$doc_id)]]
meta[is.na(n_words), n_words := 0L]
meta <- meta[langs %in% names(tok_all)]

fwrite(meta, file.path(workdir, "docs.csv"))
tmp <- tempfile(fileext = ".csv"); fwrite(inc, tmp)
con <- gzfile(file.path(workdir, "incidence.csv.gz"), "w")
writeLines(readLines(tmp, encoding = "UTF-8"), con); close(con); unlink(tmp)
fwrite(lpos, file.path(workdir, "lemma_pos.csv"))
fwrite(forms, file.path(workdir, "lemma_forms.csv"))
message("annotated ", nrow(meta), " texts, ", sum(meta$n_words), " words")
