# Command line for the method (R).  Same commands and outputs as python/run.py.
#
#   Rscript R/run.R excess     CONFIG WORKDIR OUTDIR
#   Rscript R/run.R prevalence CONFIG WORKDIR OUTDIR
#   Rscript R/run.R validate   CONFIG WORKDIR OUTDIR
#   Rscript R/run.R calibrate  CONFIG WORKDIR CALWORK OUTDIR
#   Rscript R/run.R kwic       CONFIG INPUT LEMMA LANG [N]
#   Rscript R/run.R plan       N_BASE_PER_TIME N_POST_PER_TIME [H] [B]
#
# Every output is an aggregate: no score or verdict for an individual text.

args <- commandArgs(trailingOnly = TRUE)
.file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(.file)), "lexcess.R"))

out_dir <- function(p) { dir.create(p, recursive = TRUE, showWarnings = FALSE); p }
wcsv <- function(x, path) {                            # 15 significant digits
  if (!grepl("\\.gz$", path)) return(fwrite(x, path, na = "NA"))
  tmp <- tempfile(fileext = ".csv")
  fwrite(x, tmp, na = "NA")
  con <- gzfile(path, "w")
  writeLines(readLines(tmp, encoding = "UTF-8"), con)
  close(con)
  unlink(tmp)
}
fmt <- function(x) formatC(x, format = "f", digits = 3)

cmd_excess <- function(cfg_path, workdir, outdir) {
  cfg <- load_config(cfg_path); work <- load_work(workdir); od <- out_dir(outdir)
  r <- run_excess(work, cfg)
  wcsv(r$lemmas, file.path(od, "excess_lemmas.csv.gz"))
  wcsv(r$summary, file.path(od, "excess_summary.csv"))
  wcsv(r$rolling, file.path(od, "excess_rolling.csv"))
  ex <- r$lemmas[design == "main" & excess == TRUE][order(type, lang, -delta, method = "radix")]
  wcsv(ex[, .(type, lang, lemma, pos, pbar_base, q, p, delta, ratio, qval)],
       file.path(od, "excess_list.csv"))
  print(r$summary)
  cov <- list_coverage(cfg, work, r$lemmas)
  if (!is.null(cov)) {
    wcsv(cov, file.path(od, "list_coverage.csv"))
    for (g in split(cov, by = c("type", "lang")))
      cat(sprintf("%s/%s handwritten list: %d lemmas, %d excluded, %d tested, %d excess in the main design\n",
                  g$type[1], g$lang[1], nrow(g), sum(g$excluded), sum(g$tested), sum(g$excess)))
  }
}

list_coverage <- function(cfg, work, lem) {
  rows <- list()
  for (tl in text_types(work)) {
    typ <- tl[1]; lang_ <- tl[2]
    spec <- per_lang(cfg$markers$lists, typ, lang_)
    if (is.null(spec)) next
    w <- read_word_list(spec, cfg)
    drop <- dropped_lemmas(work, cfg, typ, lang_)
    m <- lem[lem$type == typ & lem$lang == lang_ & lem$design == "main"]
    k <- csort(names(w))
    i <- match(k, m$lemma)
    rows[[length(rows) + 1]] <- data.table(
      type = typ, lang = lang_, lemma = k, weight = as.numeric(w[k]), excluded = k %in% drop,
      tested = !is.na(i), pbar_base = m$pbar_base[i], p = m$p[i], ratio = m$ratio[i],
      qval = m$qval[i], excess = !is.na(i) & m$excess[i] %in% TRUE)
  }
  if (length(rows)) rbindlist(rows) else NULL
}

prevalence_all <- function(cfg, work) {
  rows <- list(); mks <- list(); frames <- list()
  for (tl in text_types(work)) {
    typ <- tl[1]; lang <- tl[2]
    cf <- cross_fit(work, cfg, typ, lang)
    if (is.null(cf)) next
    frames[[paste(typ, lang, sep = "/")]] <- cf$df
    est <- estimate(cfg, cf$df, cfg$post, cfg$baseline)
    est[, design := "main"]
    for (sp in cfg$sensitivity) {
      e2 <- estimate(cfg, cf$df, cfg$post, unlist(sp$fit),
                     trend = if (is.null(sp$trend)) TRUE else sp$trend)
      e2 <- e2[kind %in% c("pooled", "time")]
      e2[, design := sp$name]
      p2 <- e2[kind == "pooled"]
      cat(sprintf("%s/%s [%s]: bound %s [%s, %s]\n", typ, lang, sp$name, fmt(p2$bound),
                  fmt(p2$lo), fmt(p2$hi)))
      est <- rbind(est, e2)
    }
    est[, `:=`(type = typ, lang = lang)]
    setcolorder(est, c("type", "lang", "design"))
    rows[[length(rows) + 1]] <- est
    mk <- cf$markers[, `:=`(type = typ, lang = lang)]
    setcolorder(mk, c("type", "lang"))
    mks[[length(mks) + 1]] <- mk
    p <- est[kind == "pooled" & design == "main"]
    cat(sprintf("%s/%s: %d+%d markers, bound %s [%s, %s] (n=%d)\n", typ, lang,
                sum(mk$train_half == 0), sum(mk$train_half == 1), fmt(p$bound), fmt(p$lo),
                fmt(p$hi), p$n))
  }
  list(est = rbindlist(rows), markers = rbindlist(mks), frames = frames)
}

cmd_prevalence <- function(cfg_path, workdir, outdir) {
  cfg <- load_config(cfg_path); work <- load_work(workdir); od <- out_dir(outdir)
  set.seed(cfg$seed)
  r <- prevalence_all(cfg, work)
  wcsv(r$est, file.path(od, "prevalence.csv"))
  wcsv(r$markers, file.path(od, "markers.csv"))
  if (!is.null(cfg$compare)) {
    out <- list()
    for (k in names(r$frames)) {
      tl <- strsplit(k, "/", fixed = TRUE)[[1]]
      c <- compare(cfg, r$frames[[k]])
      c[, `:=`(type = tl[1], lang = tl[2])]
      setcolorder(c, c("type", "lang"))
      out[[length(out) + 1]] <- c
      for (i in which(c$kind == "gap"))
        cat(sprintf("%s gap %s: %s [%s, %s]\n", k, c$label[i], fmt(c$bound[i]), fmt(c$lo[i]),
                    fmt(c$hi[i])))
    }
    wcsv(rbindlist(out), file.path(od, "compare.csv"))
  }
}

pooled_bound <- function(cfg, df, post, fit_times, trend = TRUE) {
  h <- h_of(cfg, df, fit_times, trend)
  m <- df$time %in% post & is.finite(h)
  bound(df$I[m], h[m])
}

cmd_validate <- function(cfg_path, workdir, outdir) {
  cfg <- load_config(cfg_path); work <- load_work(workdir); od <- out_dir(outdir)
  val <- cfg$validation
  set.seed(cfg$seed + 1)
  rows <- list()
  add <- function(test, typ, lang, est, n_markers = NA) {
    e <- est[kind %in% c("pooled", "time")]
    rows[[length(rows) + 1]] <<- data.table(test = test, type = typ, lang = lang,
                                            kind = e$kind, label = e$label, bound = e$bound,
                                            lo = e$lo, hi = e$hi, n = e$n, n_markers = n_markers)
  }
  for (tl in text_types(work)) {
    typ <- tl[1]; lang <- tl[2]
    docs <- eligible(work, cfg, typ, lang)
    main_w <- lapply(0:1, function(h) markers_for(work, cfg, typ, lang, h, cfg$baseline,
                                                   cfg$post, docs))
    cf <- cross_fit(work, cfg, typ, lang, docs = docs)
    if (is.null(cf)) next
    real <- pooled_bound(cfg, cf$df, cfg$post, cfg$baseline)
    rows[[length(rows) + 1]] <- data.table(test = "main", type = typ, lang = lang,
                                           kind = "pooled", label = "post", bound = real,
                                           n_markers = length(main_w[[1]]) + length(main_w[[2]]))
    # 1. fake breaks with forced selection
    for (fb in val$fake_breaks) {
      fbb <- unlist(fb$baseline); fbp <- unlist(fb$post)
      fn <- function(h, train) forced_markers(work, cfg, train, typ, lang, fbb, fbp,
                                              length(main_w[[h + 1]]))
      f2 <- cross_fit(work, cfg, typ, lang, base = fbb, post = fbp, markers_fn = fn, docs = docs)
      if (is.null(f2)) next
      est <- estimate(cfg, f2$df, fbp, fbb)
      add(fb$name, typ, lang, est[label %in% c("post", as.character(fbp))], nrow(f2$markers))
    }
    # 2. forecast
    fc <- val$forecast
    if (!is.null(fc)) {
      est <- estimate(cfg, cf$df, unlist(fc$test), unlist(fc$fit))
      est[kind == "pooled", label := "test"]
      add("forecast", typ, lang, est[label %in% c("test", as.character(unlist(fc$test)))])
    }
    # 3. random markers matched on baseline document frequency
    times <- all_times(cfg)
    pos <- majority_pos(work, lang)
    prep <- lapply(0:1, function(h) {
      tb <- docfreq(work, docs[half == h], times, cfg$excess$min_docs,
                    dropped_lemmas(work, cfg, typ, lang))
      bi <- match(cfg$baseline, times)
      f <- rowSums(tb$K[, bi, drop = FALSE]) / max(sum(tb$N[bi]), 1)
      nb <- val$frequency_bins
      edges <- sapply(seq(0, 1, length.out = nb + 1)[-c(1, nb + 1)], function(q) quantile7(f, q))
      b <- findInterval(f, edges)          # same as numpy searchsorted(side="right")
      ok <- !(tb$lemmas %in% names(main_w[[h + 1]])) &
        !(pos_of(pos, tb$lemmas) %in% unlist(cfg$markers$exclude_pos))
      list(lemmas = tb$lemmas, b = b, ok = ok)
    })
    draws <- numeric(0)
    for (d in seq_len(val$random_draws)) {
      ws <- lapply(0:1, function(h) {
        p <- prep[[h + 1]]; w <- numeric(0); used <- integer(0)
        for (l in names(main_w[[h + 1]])) {
          i <- match(l, p$lemmas)
          if (is.na(i)) next
          pool <- setdiff(which(p$b == p$b[i] & p$ok), used)
          if (!length(pool)) next
          j <- pool[sample.int(length(pool), 1)]
          used <- c(used, j)
          w[p$lemmas[j]] <- main_w[[h + 1]][[l]]
        }
        w[csort(names(w))]
      })
      f2 <- cross_fit(work, cfg, typ, lang, markers_fn = function(h, t) ws[[h + 1]], docs = docs)
      draws <- c(draws, if (is.null(f2)) NA else pooled_bound(cfg, f2$df, cfg$post, cfg$baseline))
    }
    arr <- draws[is.finite(draws)]
    q <- quantile(arr, c(0.025, 0.975), names = FALSE)
    rows[[length(rows) + 1]] <- data.table(test = "random_markers", type = typ, lang = lang,
                                           kind = "summary", label = "draws", bound = median(arr),
                                           lo = q[1], hi = q[2], n = length(arr), max = max(arr),
                                           share_above_real = mean(arr >= real))
    # 4. repeated random splits
    bs <- numeric(0)
    for (k in seq_len(val$resplits)) {
      # a new fold for every text of the corpus (all text types: pooled markers
      # and the texts of one document must follow the same split)
      ids <- csort(work$docs$doc_id)
      w2 <- with_halves(work, setNames(sample.int(2, length(ids), replace = TRUE) - 1L, ids))
      f2 <- cross_fit(w2, cfg, typ, lang)
      bs <- c(bs, if (is.null(f2)) NA else pooled_bound(cfg, f2$df, cfg$post, cfg$baseline))
    }
    bs <- bs[is.finite(bs)]
    q <- quantile(bs, c(0.025, 0.975), names = FALSE)
    rows[[length(rows) + 1]] <- data.table(test = "resplit", type = typ, lang = lang,
                                           kind = "summary", label = "splits", bound = median(bs),
                                           lo = q[1], hi = q[2], n = length(bs), sd = sd(bs))
  }
  res <- rbindlist(rows, fill = TRUE)
  for (i in which(res$kind %in% c("pooled", "summary")))
    cat(sprintf("%s/%s %-15s %-6s %s%s\n", res$type[i], res$lang[i], res$test[i], res$label[i],
                fmt(res$bound[i]),
                if (!is.null(res$lo) && is.finite(res$lo[i])) sprintf(" [%s, %s]", fmt(res$lo[i]),
                                                                      fmt(res$hi[i])) else ""))
  wcsv(res, file.path(od, "validation.csv"))
}

md5_half <- function(x) {
  vapply(x, function(s) strtoi(substr(digest::digest(s, algo = "md5", serialize = FALSE), 1, 2),
                               16L) %% 2L, integer(1), USE.NAMES = FALSE)
}

cmd_calibrate <- function(cfg_path, workdir, calwork, outdir) {
  cfg <- load_config(cfg_path); work <- load_work(workdir); od <- out_dir(outdir)
  cal <- load_work(calwork)
  cc <- cfg$calibration
  set.seed(cfg$seed + 2)
  out <- list()
  for (tl in text_types(work)) {
    typ <- tl[1]; lang <- tl[2]
    lang_ <- lang
    cd <- cal$docs[cal$docs$type == typ & cal$docs$lang == lang_]
    if (!nrow(cd)) next
    cf <- cross_fit(work, cfg, typ, lang)
    if (is.null(cf)) next
    df <- cf$df; mk <- cf$markers
    mode <- mk$mode[1]
    W <- lapply(0:1, function(h) { m <- mk[train_half == h]; setNames(m$weight, m$lemma) })
    C <- sapply(0:1, function(h) mk[train_half == h, threshold][1])
    orig <- cd[role == "original"]
    src_half <- work$docs$half[match(as.character(orig$source_id), work$docs$doc_id)]
    src_half[is.na(src_half)] <- md5_half(as.character(orig$pair[is.na(src_half)]))
    train_of <- setNames(1L - src_half, orig$pair)
    s <- numeric(0)
    for (h in 0:1) {
      d <- cd[train_of[as.character(pair)] == h]
      if (nrow(d)) s[d$doc_id] <- scores(cal, d, W[[h + 1]], mode)
    }
    hh <- h_of(cfg, df, cfg$baseline)
    pm <- df$time %in% cfg$post & is.finite(hh)
    obs <- mean(df$I[pm]); exp <- mean(hh[pm])
    ref <- df[time %in% unlist(cc$reference_times)]
    rv <- cd[role == "revised"]
    rv[, s1 := s[doc_id]]
    rv[, s0 := s[orig$doc_id[match(pair, orig$pair)]]]
    rv[, c := C[train_of[as.character(pair)] + 1]]
    rv[, delta := s1 - s0]
    a_of <- function(mm, frac) {
      if (mode == "presence") return(mean(mm$s1 > mm$c))
      mean(ref$score + frac * mean(mm$delta) > ref$threshold)
    }
    for (model in c(csort(unique(rv$model)), "all")) {
      mod_ <- model
      m <- if (model == "all") rv else rv[rv$model == mod_]
      pairs <- csort(unique(as.character(m$pair)))
      fracs <- if (mode == "presence") 1 else unlist(cc$fractions)
      for (frac in fracs) {
        a <- a_of(m, frac)
        ba <- replicate(cc$bootstrap, {
          pick <- pairs[sample.int(length(pairs), length(pairs), TRUE)]
          a_of(rbindlist(lapply(pick, function(p) m[pair == p])), frac)
        })
        a_lo <- quantile(ba, 0.025, names = FALSE); a_hi <- quantile(ba, 0.975, names = FALSE)
        # alpha is identified only if revisions pass the threshold clearly more often
        # than untouched texts are expected to (a > h, interval included)
        ident <- a_lo > exp
        alpha <- if (ident) (obs - exp) / (a - exp) else NA_real_
        bal <- ifelse(ba > exp, (obs - exp) / pmax(ba - exp, 1e-12), Inf)
        al <- if (ident) quantile(bal, c(0.025, 0.975), type = 1, names = FALSE) else c(NA, NA)
        out[[length(out) + 1]] <- data.table(
          type = typ, lang = lang, model = model, fraction = frac, mode = mode,
          n_passages = length(pairs), n_revisions = nrow(m), orig_pass = mean(m$s0 > m$c),
          delta_mean = mean(m$delta), share_up = mean(m$delta > 0), a = a,
          a_lo = a_lo, a_hi = a_hi, observed = obs, expected = exp,
          bound = (obs - exp) / (1 - exp), identified = ident,
          alpha = alpha, alpha_lo = al[1], alpha_hi = al[2])
        cat(sprintf("%s/%s %-12s f=%.2f originals %.2f revised a=%.2f [%.2f, %.2f] h=%.2f bound %s -> share %s\n",
                    typ, lang, model, frac, mean(m$s0 > m$c), a, a_lo, a_hi, exp,
                    fmt((obs - exp) / (1 - exp)),
                    if (ident) fmt(alpha) else "not identified (a not above h)"))
      }
    }
  }
  wcsv(rbindlist(out), file.path(od, "calibration.csv"))
}

cmd_kwic <- function(cfg_path, input, lemma, lang, n = "20") {
  cfg <- load_config(cfg_path); col <- cfg$columns
  forms <- fread(file.path(dirname(cfg_path), "work", "lemma_forms.csv"), na.strings = NULL)
  lem_ <- lemma; lang_ <- lang
  fs <- forms[forms$lemma == lem_ & forms$lang == lang_, form]
  if (!length(fs)) stop("no form of ", lemma, " in ", lang)
  rx <- paste0("(?i)\\b(", paste(fs[order(-nchar(fs))], collapse = "|"), ")\\b")
  df <- fread(input, encoding = "UTF-8", na.strings = NULL)
  if (!is.null(col$lang)) df <- df[df[[col$lang]] == lang_]
  set.seed(0)
  for (per in list(list("baseline", cfg$baseline), list("post", cfg$post))) {
    txt <- df[get(col$time) %in% per[[2]], get(col$text)]
    hit <- txt[grepl(rx, txt, perl = TRUE)]
    cat(sprintf("== %s: %d of %d texts\n", per[[1]], length(hit), length(txt)))
    for (t in hit[sample.int(length(hit), min(length(hit), as.integer(n)))]) {
      m <- regexpr(rx, t, perl = TRUE)
      a <- max(1, m - 70); b <- m + attr(m, "match.length") + 70
      cat("  …", substr(t, a, m - 1), " [", regmatches(t, m), "] ",
          substr(t, m + attr(m, "match.length"), b), "…\n", sep = "")
    }
  }
}

cmd_plan <- function(n_base, n_post, h = "0.5", b = "0.5") {
  parse <- function(s) {
    p <- strsplit(s, ":", fixed = TRUE)[[1]]
    span <- as.integer(strsplit(p[1], "-", fixed = TRUE)[[1]])
    ts <- seq(span[1], span[length(span)])
    setNames(rep(as.integer(p[2]), length(ts)), ts)
  }
  hw <- plan_halfwidth(parse(n_base), parse(n_post), as.numeric(h), as.numeric(b))
  cat(sprintf("half-width of the 95%% interval: ±%.3f (h=%s, true bound %s)\n", hw, h, b))
}

cmds <- list(excess = cmd_excess, prevalence = cmd_prevalence, validate = cmd_validate,
             calibrate = cmd_calibrate, kwic = cmd_kwic, plan = cmd_plan)
if (!length(args) || !(args[1] %in% names(cmds))) stop("usage: see the header of R/run.R")
do.call(cmds[[args[1]]], as.list(args[-1]))
