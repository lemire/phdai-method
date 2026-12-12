# Excess vocabulary and a cross-fitted lower bound on the share of texts
# written or revised with a language model.  R twin of python/lexcess.py:
# every function has the same name and computes the same thing.  Point
# estimates agree with Python to about 1e-8 (tests/compare.py); bootstrap
# intervals agree only in distribution (different random number generators).
#
# Packages: data.table, jsonlite.  METHOD.md explains every step and default.

suppressPackageStartupMessages({
  library(data.table)
  library(jsonlite)
})

ROUND <- 10   # scores are rounded so that R and Python compare them identically

.this_dir <- function() {
  f <- sys.frames()
  for (i in rev(seq_along(f))) {
    of <- f[[i]]$ofile
    if (!is.null(of)) return(dirname(normalizePath(of)))
  }
  args <- commandArgs(trailingOnly = FALSE)
  m <- grep("^--file=", args, value = TRUE)
  if (length(m)) return(dirname(normalizePath(sub("^--file=", "", m[1]))))
  getwd()
}
LEXCESS_DIR <- .this_dir()

# ---------------------------------------------------------------- config, data

.merge <- function(a, b) {
  for (k in names(b)) {
    v <- b[[k]]
    if (is.list(v) && !is.null(names(v)) && is.list(a[[k]]) && !is.null(names(a[[k]]))) {
      a[[k]] <- .merge(a[[k]], v)
    } else {
      a[k] <- list(v)
    }
  }
  a
}

read_json_file <- function(path) fromJSON(path, simplifyVector = TRUE, simplifyDataFrame = FALSE,
                                          simplifyMatrix = FALSE)

load_config <- function(path) {
  defaults <- read_json_file(file.path(LEXCESS_DIR, "..", "defaults.json"))
  user <- read_json_file(path)
  user <- user[!startsWith(names(user), "_")]
  cfg <- .merge(defaults, user)
  cfg$config_dir <- dirname(normalizePath(path))
  for (k in c("baseline", "post")) if (is.null(cfg[[k]])) stop("config: '", k, "' is required")
  for (k in c("baseline", "post", "transition")) cfg[[k]] <- as.integer(unlist(cfg[[k]]))
  cfg
}

per_lang <- function(d, typ, lang, default = NULL) {
  for (k in c(paste0(typ, "/", lang), lang, typ, "*")) if (!is.null(d[[k]])) return(d[[k]])
  default
}

load_work <- function(workdir) {
  docs <- fread(file.path(workdir, "docs.csv"), colClasses = list(character = "doc_id"),
                na.strings = "", encoding = "UTF-8")
  docs[, time := as.integer(time)]
  docs[, type := as.character(type)]
  inc <- fread(file.path(workdir, "incidence.csv.gz"),
               colClasses = list(character = c("doc_id", "lemma")), na.strings = NULL,
               encoding = "UTF-8")
  lpos <- fread(file.path(workdir, "lemma_pos.csv"), colClasses = list(character = "lemma"),
                na.strings = NULL, encoding = "UTF-8")
  setkey(inc, doc_id)
  check_halves(docs)
  list(docs = docs, inc = inc, lpos = lpos, token = new_token())
}

.TOKEN <- new.env()
new_token <- function() {
  .TOKEN$n <- if (is.null(.TOKEN$n)) 1L else .TOKEN$n + 1L
  .TOKEN$n
}

lexcess_warn <- function(msg) message("warning: ", msg)

check_halves <- function(docs) {
  bad <- is.na(docs$half) | !(docs$half %in% c(0, 1))
  if (any(bad)) stop(sprintf("half must be 0 or 1: %d texts have another value (e.g. '%s')",
                             sum(bad), docs$doc_id[which(bad)[1]]))
}

# The same corpus with another fold assignment (named vector doc_id -> 0 or 1).
with_halves <- function(work, halves) {
  d <- copy(work$docs)
  d[, half := as.integer(halves[doc_id])]
  check_halves(d)
  list(docs = d, inc = work$inc, lpos = work$lpos, token = new_token())
}

csort <- function(x) sort(x, method = "radix")      # byte (code point) order, as in Python

text_types <- function(work) {
  t <- unique(work$docs[, .(type, lang)])
  t <- t[order(type, lang, method = "radix")]
  lapply(seq_len(nrow(t)), function(i) c(t$type[i], t$lang[i]))
}

all_times <- function(cfg) {
  ts <- c(cfg$baseline, cfg$post, cfg$transition)
  for (d in cfg$designs) ts <- c(ts, unlist(d$baseline), unlist(d$post))
  seq(min(ts), max(ts))
}

eligible <- function(work, cfg, typ, lang) {
  mw <- per_lang(cfg$min_words, typ, lang, 0)
  ts <- all_times(cfg)
  D <- work$docs
  lang_ <- lang
  d <- D[D$type == typ & D$lang == lang_ & D$n_words >= mw & D$time %in% ts]
  d[order(doc_id, method = "radix")]
}

dropped_lemmas <- function(work, cfg, typ, lang, exclusions = TRUE) {
  LP <- work$lpos
  lang_ <- lang
  lp <- LP[LP$lang == lang_]
  tot <- lp[, .(tot = sum(n)), by = lemma]
  prop <- lp[pos == "PROPN", .(prop = sum(n)), by = lemma]
  m <- merge(prop, tot, by = "lemma")
  names <- m[prop / tot > cfg$names_share, lemma]
  if (!exclusions) return(names)
  ex <- cfg$exclude_lemmas
  extra <- character(0)
  for (k in c("*", lang, typ, paste0(typ, "/", lang)))
    if (!is.null(ex[[k]]) && length(ex[[k]])) extra <- c(extra, names(read_word_list(ex[[k]], cfg)))
  unique(c(names, extra))
}

majority_pos <- function(work, lang) {
  LP <- work$lpos
  lang_ <- lang
  lp <- LP[LP$lang == lang_]
  lp <- lp[order(lemma, -n, pos, method = "radix")]
  first <- lp[!duplicated(lemma)]
  setNames(first$pos, first$lemma)
}

pos_of <- function(pos, l) { v <- pos[l]; v[is.na(v)] <- NA_character_; unname(v) }

# ---------------------------------------------------------------- excess test

docfreq <- function(work, docs, times, min_docs, drop) {
  sub <- work$inc[J(docs$doc_id), nomatch = NULL]
  sub <- sub[!(lemma %chin% drop)]
  sub <- merge(sub, docs[, .(doc_id, time)], by = "doc_id")
  tot <- sub[, .N, by = lemma]
  keep <- csort(tot[N >= min_docs, lemma])
  sub <- sub[lemma %chin% keep]
  ct <- sub[, .N, by = .(lemma, time)]
  K <- matrix(0, nrow = length(keep), ncol = length(times))
  K[cbind(match(ct$lemma, keep), match(ct$time, times))] <- ct$N
  nt <- docs[, .N, by = time]
  N <- as.numeric(nt$N[match(times, nt$time)])
  N[is.na(N)] <- 0
  list(lemmas = keep, K = K, N = N)
}

bh <- function(p) {
  n <- length(p)
  if (n == 0) return(p)
  o <- order(p, method = "radix")
  ranked <- p[o] * n / seq_len(n)
  ranked <- rev(cummin(rev(ranked)))
  out <- numeric(n)
  out[o] <- pmin(ranked, 1)
  out
}

excess_test <- function(K, N, times, base, post, estimate_phi = TRUE, trend = TRUE,
                        step = NULL) {
  b <- match(base, times); b <- b[N[b] > 0]
  a <- match(post, times); a <- a[N[a] > 0]
  Nb <- N[b]; Na <- N[a]
  x <- as.numeric(times)
  xb <- x[b]
  xbar <- sum(Nb * xb) / sum(Nb)
  x0 <- sum(Na * x[a]) / sum(Na)
  row <- function(xx) {
    r <- list(rep(1, length(xx)))
    if (trend) r[[length(r) + 1]] <- xx - xbar
    if (!is.null(step)) r[[length(r) + 1]] <- as.numeric(xx >= step)
    do.call(cbind, r)
  }
  X <- row(xb)
  X0 <- as.numeric(row(x0))
  Ainv <- solve(t(X) %*% (Nb * X))
  P <- K / matrix(ifelse(N > 0, N, 1), nrow(K), ncol(K), byrow = TRUE)
  Pb <- P[, b, drop = FALSE]
  beta <- (Pb * matrix(Nb, nrow(K), length(b), byrow = TRUE)) %*% X %*% Ainv
  fit <- beta %*% t(X)
  pbar <- rowSums(K[, b, drop = FALSE]) / sum(Nb)
  v <- pmax(pbar * (1 - pbar), 1 / sum(Nb))
  dof <- length(b) - ncol(X)
  if (estimate_phi && dof > 0) {
    chi2 <- rowSums(matrix(Nb, nrow(K), length(b), byrow = TRUE) * (Pb - fit)^2) / v
    phi <- pmax(1, chi2 / dof)
  } else {
    phi <- rep(1, nrow(K))
  }
  q <- pmin(pmax(as.numeric(beta %*% X0), 1e-6), 1)
  p <- rowSums(K[, a, drop = FALSE]) / sum(Na)
  var_q <- phi * v * as.numeric(t(X0) %*% Ainv %*% X0)
  var_p <- phi * pmax(p * (1 - p), 1 / sum(Na)) / sum(Na)
  z <- (p - q) / sqrt(var_q + var_p)
  pval <- 2 * pnorm(abs(z), lower.tail = FALSE)
  list(p = p, q = q, delta = p - q, ratio = p / q, z = z, pval = pval, qval = bh(pval),
       phi = phi, pbar_base = pbar,
       slope = if (trend) as.numeric(beta[, 2]) else rep(0, nrow(K)))
}

is_excess <- function(res, th) {
  (res$qval < th$alpha) & (res$ratio >= th$min_ratio) & (res$delta >= th$min_gap)
}

excess_designs <- function(cfg) {
  c(list(main = list(baseline = cfg$baseline, post = cfg$post)), cfg$designs)
}

run_excess <- function(work, cfg) {
  times <- all_times(cfg)
  rows <- list(); summ <- list(); roll <- list()
  for (tl in text_types(work)) {
    typ <- tl[1]; lang <- tl[2]
    docs <- eligible(work, cfg, typ, lang)
    if (nrow(docs) == 0) next
    tables <- list(
      yes = docfreq(work, docs, times, cfg$excess$min_docs, dropped_lemmas(work, cfg, typ, lang, TRUE)),
      no = docfreq(work, docs, times, cfg$excess$min_docs, dropped_lemmas(work, cfg, typ, lang, FALSE)))
    pos <- majority_pos(work, lang)
    des <- excess_designs(cfg)
    for (name in names(des)) {
      d <- des[[name]]
      tb <- if (isFALSE(d$exclusions)) tables$no else tables$yes
      res <- excess_test(tb$K, tb$N, times, unlist(d$baseline), unlist(d$post),
                         trend = if (is.null(d$trend)) TRUE else d$trend, step = d$step)
      ex <- is_excess(res, cfg$excess)
      ps <- pos_of(pos, tb$lemmas)
      rows[[length(rows) + 1]] <- data.table(
        type = typ, lang = lang, design = name, lemma = tb$lemmas, pos = ps,
        pbar_base = res$pbar_base, q = res$q, p = res$p, delta = res$delta, ratio = res$ratio,
        z = res$z, pval = res$pval, qval = res$qval, phi = res$phi, slope = res$slope,
        excess = ex)
      summ[[length(summ) + 1]] <- data.table(
        type = typ, lang = lang, design = name,
        n_base = sum(tb$N[match(unlist(d$baseline), times)]),
        n_post = sum(tb$N[match(unlist(d$post), times)]),
        n_tested = length(tb$lemmas), n_excess = sum(ex),
        n_excess_style = sum(ex & ps %in% c("VERB", "ADJ", "ADV")))
    }
    tb <- tables$yes
    w <- cfg$rolling$window
    start <- if (is.null(cfg$rolling$from)) times[1] + w else cfg$rolling$from
    for (t in seq(start, times[length(times)])) {
      res <- excess_test(tb$K, tb$N, times, seq(t - w, t - 1), t, estimate_phi = FALSE,
                         trend = FALSE)
      roll[[length(roll) + 1]] <- data.table(type = typ, lang = lang, time = t,
                                             n_docs = tb$N[match(t, times)],
                                             n_tested = length(tb$lemmas),
                                             n_excess = sum(is_excess(res, cfg$excess)))
    }
  }
  list(lemmas = rbindlist(rows), summary = rbindlist(summ), rolling = rbindlist(roll))
}

# ---------------------------------------------------------------- markers, scores

select_markers <- function(work, cfg, docs, typ, lang, base, post) {
  mk <- cfg$markers
  times <- all_times(cfg)
  tb <- docfreq(work, docs, times, cfg$excess$min_docs, dropped_lemmas(work, cfg, typ, lang))
  if (!length(tb$lemmas)) return(numeric(0))
  res <- excess_test(tb$K, tb$N, times, base, post)
  keep <- is_excess(res, mk)
  pos <- pos_of(majority_pos(work, lang), tb$lemmas)
  ok <- keep & !(pos %in% unlist(mk$exclude_pos))
  if (isTRUE(mk$style_only)) ok <- ok & pos %in% unlist(mk$style_pos)
  setNames(log(pmin(res$ratio[ok], mk$max_ratio)), tb$lemmas[ok])
}

forced_markers <- function(work, cfg, docs, typ, lang, base, post, k) {
  times <- all_times(cfg)
  tb <- docfreq(work, docs, times, cfg$excess$min_docs, dropped_lemmas(work, cfg, typ, lang))
  res <- excess_test(tb$K, tb$N, times, base, post)
  pos <- pos_of(majority_pos(work, lang), tb$lemmas)
  z <- res$z; z[is.na(z)] <- -Inf
  o <- order(-z, seq_along(z), method = "radix")
  out <- numeric(0)
  for (i in o) {
    if (length(out) >= k) break
    if (res$delta[i] > 0 && res$ratio[i] > 1 && !(pos[i] %in% unlist(cfg$markers$exclude_pos)))
      out[tb$lemmas[i]] <- log(min(res$ratio[i], cfg$markers$max_ratio))
  }
  out
}

score_mode <- function(cfg, docs) {
  if (cfg$score != "auto") return(cfg$score)
  if (median(docs$n_words) >= cfg$density_min_words) "density" else "presence"
}

scores <- function(work, docs, weights, mode) {
  w <- data.table(lemma = names(weights), w = as.numeric(weights))
  sub <- work$inc[J(docs$doc_id), nomatch = NULL]
  sub <- merge(sub, w, by = "lemma")
  sub <- sub[order(doc_id, lemma, method = "radix")]
  s <- if (mode == "presence") sub[, .(s = sum(w)), by = doc_id] else
    sub[, .(s = sum(w * n)), by = doc_id]
  out <- s$s[match(docs$doc_id, s$doc_id)]
  out[is.na(out)] <- 0
  if (mode == "density") out <- out / docs$n_words * 1e4
  round(out, ROUND)
}

quantile7 <- function(x, q) {
  x <- sort(x)
  h <- (length(x) - 1) * q
  lo <- floor(h)
  hi <- min(lo + 1, length(x) - 1)
  x[lo + 1] + (h - lo) * (x[hi + 1] - x[lo + 1])
}

# ---------------------------------------------------------------- counterfactual

dummies <- function(docs, columns) {
  cols <- list()
  for (c in columns) {
    v <- as.character(docs[[c]]); v[is.na(v)] <- "NA"
    for (lev in csort(unique(v))[-1]) cols[[length(cols) + 1]] <- as.numeric(v == lev)
  }
  if (length(cols)) do.call(cbind, cols) else matrix(0, nrow(docs), 0)
}

counterfactual <- function(I, t, is_base, trend, Z) {
  tb <- t[is_base]
  X <- matrix(1, length(t), 1)
  if (trend) X <- cbind(X, t - mean(tb))
  if (ncol(Z)) X <- cbind(X, Z[, colSums(Z[is_base, , drop = FALSE]) > 0, drop = FALSE])
  X <- X[, independent_columns(X[is_base, , drop = FALSE]), drop = FALSE]
  beta <- qr.coef(qr(X[is_base, , drop = FALSE], LAPACK = FALSE), I[is_base])
  beta[is.na(beta)] <- 0
  pmin(pmax(as.numeric(X %*% beta), 0), 0.999)
}

independent_columns <- function(X) {
  keep <- integer(0)
  tol <- 1e-8 * max(1, abs(X))
  for (j in seq_len(ncol(X))) {
    sv <- svd(X[, c(keep, j), drop = FALSE], nu = 0, nv = 0)$d
    if (sum(sv > tol) == length(keep) + 1) keep <- c(keep, j)
  }
  keep
}

fit_h <- function(I, t, fit_times, units, folds, Z, trend, min_base) {
  h <- rep(NA_real_, length(I))
  for (f in sort(unique(folds))) for (u in csort(unique(units))) {
    m <- folds == f & units == u
    is_base <- t[m] %in% fit_times
    if (sum(is_base) < min_base) next
    h[m] <- counterfactual(I[m], t[m], is_base, trend, Z[m, , drop = FALSE])
  }
  h
}

bound <- function(I, h) {
  den <- sum(1 - h)
  if (den > 0) (sum(I) - sum(h)) / den else NA_real_
}

unit_array <- function(cfg, docs) {
  if (is.null(cfg$unit)) return(rep("all", nrow(docs)))
  v <- as.character(docs[[cfg$unit]]); v[is.na(v)] <- "NA"; v
}

choose_threshold <- function(cfg, s, t, units, Z, base, post) {
  th <- cfg$threshold
  is_base <- t %in% base
  cands <- csort(unique(c(0, sapply(unlist(th$quantiles),
                                    function(q) round(quantile7(s[is_base], q), ROUND)))))
  best <- -Inf; best_c <- NULL
  folds <- rep(0L, length(s))
  for (c in cands) {
    I <- as.numeric(s > c)
    hb <- mean(I[is_base])
    if (hb > th$max_baseline_pass) next
    h <- fit_h(I, t, base, units, folds, Z, TRUE, cfg$min_unit_baseline)
    is_post <- t %in% post & is.finite(h)
    if (!any(is_post)) next
    b <- bound(I[is_post], h[is_post])
    p <- mean(I[is_post]); hp <- mean(h[is_post])
    se <- sqrt(p * (1 - p) / sum(is_post) + hp * (1 - hp) / sum(is_base)) / (1 - hp)
    b <- b - th$z * se
    if (b > best) { best <- b; best_c <- c }
  }
  best_c
}

model_columns <- function(cfg, extra = character(0)) {
  cols <- unlist(cfg$covariates)
  for (c in extra) if (!is.null(c) && !is.na(c) && !(c %in% cols)) cols <- c(cols, c)
  as.character(cols)
}

.POOL <- new.env()

read_word_list <- function(spec, cfg) {
  if (is.list(spec) && !is.null(names(spec))) {
    w <- vapply(spec, as.numeric, numeric(1))
  } else if (is.list(spec) || length(spec) != 1 || !grepl("\\.txt$", spec)) {
    w <- setNames(rep(1, length(unlist(spec))), unlist(spec))
  } else {
    path <- file.path(if (is.null(cfg$config_dir)) "." else cfg$config_dir, spec)
    lines <- trimws(sub("#.*$", "", readLines(path, encoding = "UTF-8")))
    lines <- lines[nzchar(lines)]
    parts <- strsplit(lines, "[[:space:]]+")
    w <- setNames(vapply(parts, function(p) if (length(p) > 1) as.numeric(p[2]) else 1, 0),
                  vapply(parts, `[`, "", 1))
  }
  names(w) <- tolower(gsub("\u2019", "'", names(w)))
  w
}

handwritten_markers <- function(work, cfg, typ, lang) {
  spec <- per_lang(cfg$markers$lists, typ, lang)
  if (is.null(spec)) return(numeric(0))
  w <- read_word_list(spec, cfg)
  w <- w[!(names(w) %in% dropped_lemmas(work, cfg, typ, lang))]
  w[csort(names(w))]
}

markers_for <- function(work, cfg, typ, lang, train_half, base, post, docs_all = NULL) {
  src <- cfg$markers$source
  hand <- if (src %in% c("list", "union")) handwritten_markers(work, cfg, typ, lang) else numeric(0)
  if (src == "list") return(hand)
  sel <- selected_markers(work, cfg, typ, lang, train_half, base, post, docs_all)
  if (src == "union") {
    w <- sel
    for (l in names(hand)) w[l] <- max(if (is.na(w[l])) 0 else w[l], hand[[l]])
    return(w[csort(names(w))])
  }
  sel
}

selected_markers <- function(work, cfg, typ, lang, train_half, base, post, docs_all = NULL) {
  if (!isTRUE(cfg$markers$pool_types)) {
    d <- if (is.null(docs_all)) eligible(work, cfg, typ, lang) else docs_all
    return(select_markers(work, cfg, d[half == train_half], typ, lang, base, post))
  }
  key <- paste(work$token, lang, train_half, paste(base, collapse = ","),
               paste(post, collapse = ","))
  if (is.null(.POOL[[key]])) {
    w <- numeric(0)
    for (tl in text_types(work)) {
      if (tl[2] != lang) next
      d <- eligible(work, cfg, tl[1], tl[2])
      m <- select_markers(work, cfg, d[half == train_half], tl[1], tl[2], base, post)
      for (l in names(m)) w[l] <- max(if (is.na(w[l])) 0 else w[l], m[[l]])
    }
    .POOL[[key]] <- w[csort(names(w))]
  }
  .POOL[[key]]
}

cross_fit <- function(work, cfg, typ, lang, base = NULL, post = NULL, fit_times = NULL,
                      markers_fn = NULL, docs = NULL) {
  if (is.null(base)) base <- cfg$baseline
  if (is.null(post)) post <- cfg$post
  if (is.null(fit_times)) fit_times <- base
  if (is.null(docs)) docs <- eligible(work, cfg, typ, lang)
  check_halves(docs)
  if (isTRUE(cfg$markers$pool_types) && is.null(markers_fn)) {
    ref <- work$docs$half[match(docs$doc_id, work$docs$doc_id)]
    if (any(ref != docs$half)) stop("pool_types: docs must carry the folds of work (use with_halves)")
  }
  mode <- score_mode(cfg, docs)
  cols <- model_columns(cfg)
  parts <- list(); mks <- list()
  for (train_half in 0:1) {
    train <- docs[half == train_half]
    test <- copy(docs[half == 1L - train_half])
    w <- if (!is.null(markers_fn)) markers_fn(train_half, train) else
      markers_for(work, cfg, typ, lang, train_half, base, post, docs)
    if (!length(w)) {
      lexcess_warn(sprintf("%s/%s: no marker on training fold %d: no bound", typ, lang, train_half))
      return(NULL)
    }
    w <- w[csort(names(w))]
    s_tr <- scores(work, train, w, mode)
    c <- choose_threshold(cfg, s_tr, as.numeric(train$time), unit_array(cfg, train),
                          dummies(train, cols), fit_times, post)
    if (is.null(c)) {
      lexcess_warn(sprintf("%s/%s: no admissible threshold on training fold %d: no bound",
                           typ, lang, train_half))
      return(NULL)
    }
    test[, score := scores(work, test, w, mode)]
    test[, I := as.numeric(score > c)]
    test[, fold := 1L - train_half]
    test[, threshold := c]
    parts[[length(parts) + 1]] <- test
    mks[[length(mks) + 1]] <- data.table(lemma = names(w), weight = as.numeric(w),
                                         train_half = train_half, threshold = c, mode = mode)
  }
  df <- rbindlist(parts)
  df <- df[order(doc_id, method = "radix")]
  list(df = df, markers = rbindlist(mks))
}

h_of <- function(cfg, df, fit_times, trend = TRUE, extra = character(0)) {
  fit_h(df$I, as.numeric(df$time), fit_times, unit_array(cfg, df), df$fold,
        dummies(df, model_columns(cfg, extra)), trend, cfg$min_unit_baseline)
}

# ---------------------------------------------------------------- periods, bootstrap

periods <- function(cfg, df, post) {
  pc <- cfg$periods
  t <- df$time
  in_post <- t %in% post
  out <- list(list("pooled", "post", in_post))
  for (y in sort(unique(t))) out[[length(out) + 1]] <- list("time", as.character(y), t == y)
  for (c in unlist(cfg$covariates)) {
    v <- as.character(df[[c]]); v[is.na(v)] <- "NA"
    for (lev in csort(unique(v))) {
      m <- in_post & v == lev
      if (sum(m) >= pc$min_docs) out[[length(out) + 1]] <- list(c, lev, m)
    }
  }
  if (!is.null(cfg$unit)) {
    u <- unit_array(cfg, df)
    for (lev in csort(unique(u))) {
      m <- in_post & u == lev
      if (sum(m) >= pc$min_docs) out[[length(out) + 1]] <- list("unit", lev, m)
      for (y in sort(unique(t))) {
        m <- u == lev & t == y
        if (sum(m) >= pc$min_docs_year)
          out[[length(out) + 1]] <- list("unit_time", paste0(lev, "|", y), m)
      }
    }
  }
  out
}

strata_index <- function(cfg, df) {
  key <- paste(unit_array(cfg, df), df$time, df$fold, sep = "|")
  lapply(csort(unique(key)), function(k) which(key == k))
}

bootstrap <- function(cfg, df, stat_fn, n = NULL) {
  idx_by <- strata_index(cfg, df)
  if (is.null(n)) n <- cfg$bootstrap
  lapply(seq_len(n), function(i) {
    idx <- unlist(lapply(idx_by, function(ix) ix[sample.int(length(ix), length(ix), TRUE)]))
    stat_fn(idx)
  })
}

.ci <- function(boots, key) {
  arr <- vapply(boots, function(b) b[[key]], numeric(1))
  arr <- arr[is.finite(arr)]
  if (length(arr)) as.numeric(quantile(arr, c(0.025, 0.975))) else c(NA_real_, NA_real_)
}

estimate <- function(cfg, df, post, fit_times, trend = TRUE) {
  pers <- periods(cfg, df, post)
  keys <- vapply(pers, function(p) paste(p[[1]], p[[2]], sep = "\t"), "")
  stat <- function(idx) {
    sub <- df[idx]
    I <- df$I[idx]
    h <- h_of(cfg, sub, fit_times, trend)
    ok <- is.finite(h)
    res <- list()
    for (i in seq_along(pers)) {
      mm <- pers[[i]][[3]][idx] & ok
      res[[keys[i]]] <- if (any(mm)) bound(I[mm], h[mm]) else NA_real_
    }
    res
  }
  h <- h_of(cfg, df, fit_times, trend)
  ok <- is.finite(h)
  point <- stat(seq_len(nrow(df)))
  boots <- bootstrap(cfg, df, stat)
  rows <- list()
  for (i in seq_along(pers)) {
    mm <- pers[[i]][[3]] & ok
    if (!any(mm)) next
    ci <- .ci(boots, keys[i])
    rows[[length(rows) + 1]] <- data.table(
      kind = pers[[i]][[1]], label = pers[[i]][[2]], n = sum(mm), observed = mean(df$I[mm]),
      expected = mean(h[mm]), bound = point[[keys[i]]], lo = ci[1], hi = ci[2])
  }
  rbindlist(rows)
}

# ---------------------------------------------------------------- group comparison

compare <- function(cfg, df) {
  cc <- cfg$compare
  col <- cc$column; a <- cc$levels[[1]]; b <- cc$levels[[2]]
  strat <- cc$strata
  min_cell <- if (is.null(cc$min_cell)) 20 else cc$min_cell
  post <- cfg$post
  g <- as.character(df[[col]]); g[is.na(g)] <- "NA"
  s <- if (is.null(strat)) rep("all", nrow(df)) else as.character(df[[strat]])
  s[is.na(s)] <- "NA"
  t <- df$time
  in_post <- t %in% post
  weights <- numeric(0)
  for (v in csort(unique(s[in_post]))) {
    na <- sum(in_post & s == v & g == a); nb <- sum(in_post & s == v & g == b)
    if (na >= min_cell && nb >= min_cell) weights[v] <- na + nb
  }
  times <- sort(unique(t))
  extra <- c(col, if (is.null(strat)) character(0) else strat)
  stat <- function(idx) {
    sub <- df[idx]
    I <- df$I[idx]; gg <- g[idx]; ss <- s[idx]; tt <- t[idx]
    h <- h_of(cfg, sub, cfg$baseline, TRUE, extra)
    ok <- is.finite(h)
    pp <- tt %in% post & ok
    bd <- function(m) if (any(m)) bound(I[m], h[m]) else NA_real_
    res <- list()
    for (lev in c(a, b)) {
      res[[paste("group", lev, sep = "\t")]] <- bd(pp & gg == lev)
      for (y in times) res[[paste("group_time", paste0(lev, "|", y), sep = "\t")]] <-
        bd(ok & tt == y & gg == lev)
      for (v in names(weights)) res[[paste("group_stratum", paste0(lev, "|", v), sep = "\t")]] <-
        bd(pp & gg == lev & ss == v)
    }
    res[["gap\tcrude"]] <- res[[paste("group", a, sep = "\t")]] - res[[paste("group", b, sep = "\t")]]
    num <- 0; den <- 0
    for (v in names(weights)) {
      d <- res[[paste("group_stratum", paste0(a, "|", v), sep = "\t")]] -
        res[[paste("group_stratum", paste0(b, "|", v), sep = "\t")]]
      if (is.finite(d)) { num <- num + weights[[v]] * d; den <- den + weights[[v]] }
    }
    res[["gap\tstandardised"]] <- if (den > 0) num / den else NA_real_
    res
  }
  point <- stat(seq_len(nrow(df)))
  boots <- bootstrap(cfg, df, stat)
  rbindlist(lapply(names(point), function(k) {
    ci <- .ci(boots, k)
    kl <- strsplit(k, "\t", fixed = TRUE)[[1]]
    data.table(kind = kl[1], label = kl[2], bound = point[[k]], lo = ci[1], hi = ci[2])
  }))
}

# ---------------------------------------------------------------- planning

plan_halfwidth <- function(n_base_by_time, n_post_by_time, h, b, z = 1.96) {
  tb <- rep(as.numeric(names(n_base_by_time)), n_base_by_time)
  tp <- rep(as.numeric(names(n_post_by_time)), n_post_by_time)
  X <- cbind(1, tb - mean(tb))
  x0 <- c(1, mean(tp) - mean(tb))
  var_h <- h * (1 - h) * as.numeric(t(x0) %*% solve(t(X) %*% X) %*% x0)
  p <- h + b * (1 - h)
  var_p <- p * (1 - p) / length(tp)
  z * sqrt(var_h + var_p) / (1 - h)
}
