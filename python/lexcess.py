"""Excess vocabulary and a cross-fitted lower bound on the share of texts
written or revised with a language model.  Library used by run.py; METHOD.md
gives the reasoning behind every step and every default.

Inputs are the tables written by annotate.py (docs.csv, incidence.csv.gz,
lemma_pos.csv).  Nothing here depends on a particular corpus: the periods,
the units, the covariates and the thresholds come from the config.

Every function has a twin of the same name in R/lexcess.R.  Point estimates
must agree to about 1e-8 (tests/compare.py checks it); bootstrap intervals
agree only in distribution, since the random number generators differ.
"""

from __future__ import annotations

import copy
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

# defaults.json is shared with R/lexcess.R; METHOD.md explains every value
DEFAULTS = json.loads((Path(__file__).resolve().parent.parent / "defaults.json")
                      .read_text(encoding="utf-8"))

def warn(msg: str) -> None:
    import sys
    print(f"warning: {msg}", file=sys.stderr)


ROUND = 10          # scores are rounded so that R and Python compare them identically


# ---------------------------------------------------------------- config, data

def _merge(a: dict, b: dict) -> dict:
    out = copy.deepcopy(a)
    for k, v in b.items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _merge(out[k], v)
        else:
            out[k] = v
    return out


def load_config(path: str | Path) -> dict:
    with open(path, encoding="utf-8") as f:
        user = json.load(f)
    cfg = _merge(DEFAULTS, {k: v for k, v in user.items() if not k.startswith("_")})
    cfg["config_dir"] = str(Path(path).resolve().parent)
    for key in ("baseline", "post"):
        if cfg[key] is None:
            raise SystemExit(f"config: '{key}' is required")
    return cfg


def per_lang(d: dict, typ: str, lang: str, default=None):
    """Value of a {key: value} option for a text type: keys 'type/lang', 'lang', 'type', '*'."""
    for k in (f"{typ}/{lang}", lang, typ, "*"):
        if k in d:
            return d[k]
    return default


_TOKENS = iter(range(1, 1 << 62))


def check_halves(docs: pd.DataFrame) -> None:
    """Every text must be in fold 0 or 1 (a missing or other value would be
    scored twice or never)."""
    bad = ~docs["half"].isin([0, 1])
    if bad.any():
        raise SystemExit(f"half must be 0 or 1: {int(bad.sum())} texts have another value "
                         f"(e.g. {docs.loc[bad, 'doc_id'].iloc[0]!r})")


class Work:
    """The tables of one annotated corpus.  ``token`` identifies the corpus and
    its fold assignment in caches."""

    def __init__(self, workdir: str | Path | None = None):
        self.token = next(_TOKENS)
        if workdir is None:
            return
        w = Path(workdir)
        self.docs = pd.read_csv(w / "docs.csv", dtype={"doc_id": str}, keep_default_na=False,
                                na_values=[""])
        self.docs["time"] = self.docs["time"].astype(int)
        self.docs["type"] = self.docs["type"].astype(str)
        self.inc = pd.read_csv(w / "incidence.csv.gz", dtype={"doc_id": str, "lemma": str},
                               keep_default_na=False)
        self.lpos = pd.read_csv(w / "lemma_pos.csv", dtype={"lemma": str},
                                keep_default_na=False)
        check_halves(self.docs)


def with_halves(work: Work, halves: dict) -> Work:
    """The same corpus with another fold assignment ({doc_id: 0 or 1} for every text)."""
    w = Work()
    w.inc, w.lpos = work.inc, work.lpos
    w.docs = work.docs.copy()
    w.docs["half"] = w.docs["doc_id"].map(halves)
    check_halves(w.docs)
    return w


def text_types(work: Work) -> list[tuple[str, str]]:
    t = work.docs[["type", "lang"]].drop_duplicates()
    return sorted(map(tuple, t.to_numpy().tolist()))


def all_times(cfg: dict) -> list[int]:
    ts = set(cfg["baseline"]) | set(cfg["post"]) | set(cfg["transition"])
    for d in cfg["designs"].values():
        ts |= set(d["baseline"]) | set(d["post"])
    return list(range(min(ts), max(ts) + 1))


def eligible(work: Work, cfg: dict, typ: str, lang: str) -> pd.DataFrame:
    d = work.docs
    mw = per_lang(cfg["min_words"], typ, lang, 0)
    ts = all_times(cfg)
    m = (d["type"] == typ) & (d["lang"] == lang) & (d["n_words"] >= mw) & d["time"].isin(ts)
    return d[m].sort_values("doc_id").reset_index(drop=True)


def dropped_lemmas(work: Work, cfg: dict, typ: str, lang: str,
                   exclusions: bool = True) -> set[str]:
    """Proper names (tagged PROPN in most occurrences) and, if ``exclusions``,
    the configured exclusions."""
    lp = work.lpos[work.lpos["lang"] == lang]
    tot = lp.groupby("lemma")["n"].sum()
    prop = lp[lp["pos"] == "PROPN"].groupby("lemma")["n"].sum()
    share = (prop / tot.reindex(prop.index))
    names = set(share[share > cfg["names_share"]].index)
    if not exclusions:
        return names
    ex = cfg["exclude_lemmas"]
    extra = set()
    for k in ("*", lang, typ, f"{typ}/{lang}"):
        if k in ex:     # a list of lemmas, or a .txt file (same format as marker lists)
            extra |= set(read_word_list(ex[k], cfg))
    return names | extra


def majority_pos(work: Work, lang: str) -> dict[str, str]:
    """Most frequent part of speech of each lemma; ties go to the first name in sort order."""
    lp = work.lpos[work.lpos["lang"] == lang].sort_values(["lemma", "n", "pos"],
                                                          ascending=[True, False, True])
    first = lp.drop_duplicates("lemma")
    return dict(zip(first["lemma"], first["pos"]))


# ---------------------------------------------------------------- excess test

def docfreq(work: Work, docs: pd.DataFrame, times: list[int], min_docs: int,
            drop: set[str]):
    """Lemma x time matrix K of document counts, vector N of documents per time."""
    sub = work.inc[work.inc["doc_id"].isin(docs["doc_id"])]
    sub = sub[~sub["lemma"].isin(drop)]
    sub = sub.merge(docs[["doc_id", "time"]], on="doc_id")
    tot = sub.groupby("lemma").size()
    keep = sorted(tot[tot >= min_docs].index)
    sub = sub[sub["lemma"].isin(keep)]
    ct = sub.groupby(["lemma", "time"]).size().unstack(fill_value=0)
    ct = ct.reindex(index=keep, columns=times, fill_value=0)
    nt = docs.groupby("time").size().reindex(times, fill_value=0)
    return keep, ct.to_numpy(dtype=float), nt.to_numpy(dtype=float)


def bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values."""
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p, kind="stable")
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(ranked, 1.0)
    return out


def excess_test(K, N, times, base, post, estimate_phi=True, trend=True, step=None) -> dict:
    """Observed document frequency in ``post`` against a counterfactual fitted
    on ``base`` by weighted least squares (weights: documents per time): a
    level, plus a linear trend if ``trend``, plus a level shift from ``step``.
    The fit is extrapolated to the document-weighted mean post time.  The
    binomial variance is inflated by an overdispersion factor phi >= 1
    estimated from the baseline residuals."""
    ti = {t: i for i, t in enumerate(times)}
    b = [ti[t] for t in base if N[ti[t]] > 0]
    a = [ti[t] for t in post if N[ti[t]] > 0]
    Nb, Na = N[b], N[a]
    x = np.array(times, dtype=float)
    xb = x[b]
    xbar = (Nb * xb).sum() / Nb.sum()
    x0 = (Na * x[a]).sum() / Na.sum()

    def row(xx):
        r = [np.ones_like(xx)]
        if trend:
            r.append(xx - xbar)
        if step is not None:
            r.append((xx >= step).astype(float))
        return np.stack(r, axis=-1)

    X = row(xb)
    X0 = row(np.array([x0]))[0]
    Ainv = np.linalg.inv(X.T @ (Nb[:, None] * X))
    P = K / np.where(N > 0, N, 1)
    Pb = P[:, b]
    beta = (Pb * Nb) @ X @ Ainv
    fit = beta @ X.T
    pbar = K[:, b].sum(axis=1) / Nb.sum()
    v = np.maximum(pbar * (1 - pbar), 1.0 / Nb.sum())
    dof = len(b) - X.shape[1]
    if estimate_phi and dof > 0:
        chi2 = (Nb * (Pb - fit) ** 2).sum(axis=1) / v
        phi = np.maximum(1.0, chi2 / dof)
    else:
        phi = np.ones(K.shape[0])
    q = np.clip(beta @ X0, 1e-6, 1.0)
    p = K[:, a].sum(axis=1) / Na.sum()
    var_q = phi * v * float(X0 @ Ainv @ X0)
    var_p = phi * np.maximum(p * (1 - p), 1.0 / Na.sum()) / Na.sum()
    z = (p - q) / np.sqrt(var_q + var_p)
    pval = 2 * stats.norm.sf(np.abs(z))
    return {"p": p, "q": q, "delta": p - q, "ratio": p / q, "z": z, "pval": pval,
            "qval": bh(pval), "phi": phi, "pbar_base": pbar,
            "slope": beta[:, 1] if trend else np.zeros(K.shape[0])}


def is_excess(res: dict, th: dict) -> np.ndarray:
    return (res["qval"] < th["alpha"]) & (res["ratio"] >= th["min_ratio"]) \
        & (res["delta"] >= th["min_gap"])


def excess_designs(cfg: dict) -> dict:
    """The main design plus the configured controls."""
    out = {"main": {"baseline": cfg["baseline"], "post": cfg["post"]}}
    out.update(cfg["designs"])
    return out


def run_excess(work: Work, cfg: dict) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """(lemma-level results, summary counts, rolling yearly counts)."""
    times = all_times(cfg)
    rows, summ, roll = [], [], []
    for typ, lang in text_types(work):
        docs = eligible(work, cfg, typ, lang)
        if docs.empty:
            continue
        tables = {ex: docfreq(work, docs, times, cfg["excess"]["min_docs"],
                              dropped_lemmas(work, cfg, typ, lang, ex)) for ex in (True, False)}
        lemmas, K, N = tables[True]
        pos = majority_pos(work, lang)
        for name, d in excess_designs(cfg).items():
            # a positive control tests the vocabulary of its own event: exclusions off
            lemmas, K, N = tables[d.get("exclusions", True)]
            res = excess_test(K, N, times, d["baseline"], d["post"],
                              trend=d.get("trend", True), step=d.get("step"))
            ex = is_excess(res, cfg["excess"])
            df = pd.DataFrame({"type": typ, "lang": lang, "design": name, "lemma": lemmas,
                               "pos": [pos.get(l) for l in lemmas],
                               **{k: res[k] for k in ("pbar_base", "q", "p", "delta", "ratio",
                                                      "z", "pval", "qval", "phi", "slope")},
                               "excess": ex})
            rows.append(df)
            summ.append({"type": typ, "lang": lang, "design": name,
                         "n_base": int(N[[times.index(t) for t in d["baseline"]]].sum()),
                         "n_post": int(N[[times.index(t) for t in d["post"]]].sum()),
                         "n_tested": len(lemmas), "n_excess": int(ex.sum()),
                         "n_excess_style": int(sum(ex[i] and pos.get(l) in ("VERB", "ADJ", "ADV")
                                                   for i, l in enumerate(lemmas)))})
        lemmas, K, N = tables[True]
        w = cfg["rolling"]["window"]
        start = cfg["rolling"]["from"] or times[0] + w
        for t in range(start, times[-1] + 1):
            res = excess_test(K, N, times, list(range(t - w, t)), [t], estimate_phi=False,
                              trend=False)
            roll.append({"type": typ, "lang": lang, "time": t,
                         "n_docs": int(N[times.index(t)]), "n_tested": len(lemmas),
                         "n_excess": int(is_excess(res, cfg["excess"]).sum())})
    return pd.concat(rows, ignore_index=True), pd.DataFrame(summ), pd.DataFrame(roll)


# ---------------------------------------------------------------- markers, scores

def select_markers(work, cfg, docs, typ, lang, base, post) -> dict[str, float]:
    """Excess lemmas at the looser marker thresholds; weight log(min(ratio, max_ratio))."""
    mk = cfg["markers"]
    lemmas, K, N = docfreq(work, docs, all_times(cfg), cfg["excess"]["min_docs"],
                           dropped_lemmas(work, cfg, typ, lang))
    if not lemmas:
        return {}
    res = excess_test(K, N, all_times(cfg), base, post)
    keep = is_excess(res, mk)
    pos = majority_pos(work, lang)
    out = {}
    for i, l in enumerate(lemmas):
        if not keep[i] or pos.get(l) in mk["exclude_pos"]:
            continue
        if mk["style_only"] and pos.get(l) not in mk["style_pos"]:
            continue
        out[l] = float(math.log(min(res["ratio"][i], mk["max_ratio"])))
    return out


def forced_markers(work, cfg, docs, typ, lang, base, post, k) -> dict[str, float]:
    """The k lemmas with the largest positive z (no q-value cut): what a fishing
    expedition could extract.  Used by the fake-break test."""
    lemmas, K, N = docfreq(work, docs, all_times(cfg), cfg["excess"]["min_docs"],
                           dropped_lemmas(work, cfg, typ, lang))
    res = excess_test(K, N, all_times(cfg), base, post)
    pos = majority_pos(work, lang)
    order = np.lexsort((np.arange(len(lemmas)), -np.nan_to_num(res["z"], nan=-np.inf)))
    out = {}
    for i in order:
        if len(out) >= k:
            break
        l = lemmas[i]
        if res["delta"][i] > 0 and res["ratio"][i] > 1 and pos.get(l) not in \
                cfg["markers"]["exclude_pos"]:
            out[l] = float(math.log(min(res["ratio"][i], cfg["markers"]["max_ratio"])))
    return out


def score_mode(cfg, docs: pd.DataFrame) -> str:
    if cfg["score"] != "auto":
        return cfg["score"]
    return "density" if docs["n_words"].median() >= cfg["density_min_words"] else "presence"


def scores(work: Work, docs: pd.DataFrame, weights: dict[str, float], mode: str) -> np.ndarray:
    """Presence: sum of the weights of the markers present.  Density: weighted
    marker occurrences per 10,000 words."""
    w = pd.Series(weights, dtype=float)
    sub = work.inc[work.inc["doc_id"].isin(docs["doc_id"]) & work.inc["lemma"].isin(w.index)]
    sub = sub.sort_values(["doc_id", "lemma"])
    if mode == "presence":
        val = sub["lemma"].map(w)
    else:
        val = sub["lemma"].map(w) * sub["n"]
    s = val.groupby(sub["doc_id"]).sum()
    out = s.reindex(docs["doc_id"], fill_value=0.0).to_numpy(dtype=float)
    if mode == "density":
        out = out / docs["n_words"].to_numpy(dtype=float) * 1e4
    return np.round(out, ROUND)


def quantile7(x: np.ndarray, q: float) -> float:
    """Linear-interpolation quantile (R type 7), written out so that R and Python agree."""
    x = np.sort(x)
    h = (len(x) - 1) * q
    lo = math.floor(h)
    hi = min(lo + 1, len(x) - 1)
    return float(x[lo] + (h - lo) * (x[hi] - x[lo]))


# ---------------------------------------------------------------- counterfactual

def dummies(docs: pd.DataFrame, columns: list[str]) -> np.ndarray:
    """Indicator columns of every level but the first (sorted) of each column."""
    cols = []
    for c in columns:
        v = docs[c].fillna("NA").astype(str).to_numpy()
        for lev in sorted(set(v.tolist()))[1:]:
            cols.append((v == lev).astype(float))
    return np.stack(cols, axis=1) if cols else np.zeros((len(docs), 0))


def counterfactual(I, t, is_base, trend, Z) -> np.ndarray:
    """Linear probability model fitted on the baseline texts: level, linear
    trend in time, covariate effects (a dummy absent from the baseline gets no
    effect).  Returns the fitted probability for every text, in [0, 0.999]."""
    tb = t[is_base]
    cols = [np.ones_like(t)]
    if trend:
        cols.append(t - tb.mean())
    X = np.stack(cols, axis=1)
    if Z.shape[1]:
        X = np.concatenate([X, Z[:, Z[is_base].sum(axis=0) > 0]], axis=1)
    X = X[:, independent_columns(X[is_base])]
    beta, *_ = np.linalg.lstsq(X[is_base], I[is_base], rcond=None)
    return np.clip(X @ beta, 0.0, 0.999)


def independent_columns(X) -> list[int]:
    """Columns kept left to right when they raise the rank: collinear dummies
    (a level that coincides with another in the baseline) get no effect."""
    keep: list[int] = []
    for j in range(X.shape[1]):
        if np.linalg.matrix_rank(X[:, keep + [j]], tol=1e-8 * max(1.0, np.abs(X).max())) \
                == len(keep) + 1:
            keep.append(j)
    return keep


def fit_h(I, t, fit_times, units, folds, Z, trend, min_base) -> np.ndarray:
    """Counterfactual separately for every (fold, unit); NaN for a unit with
    fewer than ``min_base`` baseline texts."""
    h = np.full(len(I), np.nan)
    for f in np.unique(folds):
        for u in np.unique(units):
            m = (folds == f) & (units == u)
            is_base = np.isin(t[m], fit_times)
            if is_base.sum() < min_base:
                continue
            h[m] = counterfactual(I[m], t[m], is_base, trend, Z[m])
    return h


def bound(I, h) -> float:
    """Lower bound on the share of touched texts: (sum I - sum h) / sum (1 - h)."""
    den = float((1 - h).sum())
    return float((I.sum() - h.sum()) / den) if den > 0 else float("nan")


def unit_array(cfg, docs) -> np.ndarray:
    u = cfg["unit"]
    return docs[u].fillna("NA").astype(str).to_numpy() if u else np.array(["all"] * len(docs))


def choose_threshold(cfg, s, t, units, Z, base, post) -> float:
    """Threshold c on the training fold: among 0 and baseline quantiles, the
    one that maximises the one-sided lower confidence limit of the pooled post
    bound, with at most ``max_baseline_pass`` of baseline texts above it."""
    th = cfg["threshold"]
    is_base = np.isin(t, base)
    cands = sorted(set([0.0] + [round(quantile7(s[is_base], q), ROUND)
                                for q in th["quantiles"]]))
    best, best_c = -np.inf, None
    folds = np.zeros(len(s), dtype=int)
    for c in cands:
        I = (s > c).astype(float)
        hb = I[is_base].mean()
        if hb > th["max_baseline_pass"]:
            continue
        h = fit_h(I, t, base, units, folds, Z, True, cfg["min_unit_baseline"])
        is_post = np.isin(t, post) & np.isfinite(h)
        if not is_post.any():
            continue
        b = bound(I[is_post], h[is_post])
        p, hp = I[is_post].mean(), h[is_post].mean()
        se = math.sqrt(p * (1 - p) / is_post.sum() + hp * (1 - hp) / is_base.sum()) / (1 - hp)
        b -= th["z"] * se
        if b > best:
            best, best_c = b, c
    return best_c          # None: no admissible threshold


def model_columns(cfg, extra=()) -> list[str]:
    cols = list(cfg["covariates"])
    for c in extra:
        if c and c not in cols:
            cols.append(c)
    return cols


_POOL: dict = {}


def read_word_list(spec, cfg) -> dict[str, float]:
    """A handwritten list: a {lemma: weight} object, a list of lemmas (weight 1),
    or the path (relative to the config, ending in .txt) of a text file with one
    lemma per line, optionally followed by a weight; '#' starts a comment."""
    if isinstance(spec, dict):
        items = [(k, float(v)) for k, v in spec.items()]
    elif isinstance(spec, list) or not str(spec).endswith(".txt"):
        items = [(k, 1.0) for k in ([spec] if isinstance(spec, str) else spec)]
    else:
        items = []
        path = Path(cfg.get("config_dir", ".")) / spec
        for line in path.read_text(encoding="utf-8").splitlines():
            line = line.split("#", 1)[0].strip()
            if not line:
                continue
            parts = line.split()
            items.append((parts[0], float(parts[1]) if len(parts) > 1 else 1.0))
    return {k.replace("’", "'").lower(): v for k, v in items}


def handwritten_markers(work, cfg, typ, lang) -> dict[str, float]:
    """The handwritten marker list of a text type (``markers.lists``, keys as in
    ``min_words``), minus names and exclusions."""
    spec = per_lang(cfg["markers"]["lists"], typ, lang)
    if spec is None:
        return {}
    drop = dropped_lemmas(work, cfg, typ, lang)
    return dict(sorted((k, v) for k, v in read_word_list(spec, cfg).items() if k not in drop))


def markers_for(work, cfg, typ, lang, train_half, base, post, docs_all=None):
    """Markers of one training fold, by ``markers.source``: ``selected`` (excess
    lemmas of the fold), ``list`` (the handwritten list, the same for both folds)
    or ``union`` (both; a lemma in both gets the larger weight)."""
    src = cfg["markers"]["source"]
    hand = handwritten_markers(work, cfg, typ, lang) if src in ("list", "union") else {}
    if src == "list":
        return hand
    sel = selected_markers(work, cfg, typ, lang, train_half, base, post, docs_all)
    if src == "union":
        w = dict(sel)
        for k, v in hand.items():
            w[k] = max(w.get(k, 0.0), v)
        return dict(sorted(w.items()))
    return sel


def selected_markers(work, cfg, typ, lang, train_half, base, post, docs_all=None):
    """Markers learned on one fold; with ``pool_types``, the union over the text
    types of the language (largest weight), so short texts borrow power."""
    if not cfg["markers"]["pool_types"]:
        d = eligible(work, cfg, typ, lang) if docs_all is None else docs_all
        return select_markers(work, cfg, d[d["half"] == train_half], typ, lang, base, post)
    key = (work.token, lang, train_half, tuple(base), tuple(post), id(cfg))
    if key not in _POOL:
        w: dict[str, float] = {}
        for typ2, lang2 in text_types(work):
            if lang2 != lang:
                continue
            d = eligible(work, cfg, typ2, lang2)
            for l, x in select_markers(work, cfg, d[d["half"] == train_half], typ2, lang2,
                                       base, post).items():
                w[l] = max(w.get(l, 0.0), x)
        _POOL[key] = dict(sorted(w.items()))
    return _POOL[key]


def cross_fit(work, cfg, typ, lang, base=None, post=None, fit_times=None,
              markers_fn=None, docs=None):
    """Markers and threshold learned on one fold, indicator I computed on the
    other, then the folds swapped.  Returns (table of every eligible text with
    its fold, score and I; marker table), or (None, None) if either fold yields
    no marker or no admissible threshold: every text must be measured once."""
    base = base or cfg["baseline"]
    post = post or cfg["post"]
    fit_times = fit_times or base
    docs = eligible(work, cfg, typ, lang) if docs is None else docs
    check_halves(docs)
    if cfg["markers"]["pool_types"] and markers_fn is None:
        # pooled markers are selected on the folds of ``work``: ``docs`` must agree
        ref = work.docs.set_index("doc_id")["half"]
        if (docs["doc_id"].map(ref) != docs["half"]).any():
            raise SystemExit("pool_types: docs must carry the folds of work (use with_halves)")
    mode = score_mode(cfg, docs)
    cols = model_columns(cfg)
    parts, mks = [], []
    for train_half in (0, 1):
        train = docs[docs["half"] == train_half].reset_index(drop=True)
        test = docs[docs["half"] == 1 - train_half].reset_index(drop=True)
        w = markers_fn(train_half, train) if markers_fn else \
            markers_for(work, cfg, typ, lang, train_half, base, post, docs)
        if not w:
            warn(f"{typ}/{lang}: no marker on training fold {train_half}: no bound")
            return None, None
        s_tr = scores(work, train, w, mode)
        c = choose_threshold(cfg, s_tr, train["time"].to_numpy(float), unit_array(cfg, train),
                             dummies(train, cols), fit_times, post)
        if c is None:
            warn(f"{typ}/{lang}: no admissible threshold on training fold {train_half}: no bound")
            return None, None
        te = test.copy()
        te["score"] = scores(work, test, w, mode)
        te["I"] = (te["score"] > c).astype(float)
        te["fold"] = 1 - train_half
        te["threshold"] = c
        parts.append(te)
        mks.append(pd.DataFrame({"lemma": list(w), "weight": list(w.values()),
                                 "train_half": train_half, "threshold": c, "mode": mode}))
    df = pd.concat(parts, ignore_index=True).sort_values("doc_id").reset_index(drop=True)
    return df, pd.concat(mks, ignore_index=True)


def h_of(cfg, df, fit_times, trend=True, extra=()) -> np.ndarray:
    return fit_h(df["I"].to_numpy(float), df["time"].to_numpy(float), fit_times,
                 unit_array(cfg, df), df["fold"].to_numpy(), dummies(df, model_columns(cfg, extra)),
                 trend, cfg["min_unit_baseline"])


# ---------------------------------------------------------------- periods, bootstrap

def periods(cfg, df, post) -> list[tuple[str, str, np.ndarray]]:
    """Every reported subset: pooled post period, each time, each covariate
    level and unit in the post period, each unit x time."""
    pc = cfg["periods"]
    t = df["time"].to_numpy()
    in_post = np.isin(t, post)
    out = [("pooled", "post", in_post)]
    for y in sorted(set(t.tolist())):
        out.append(("time", str(y), t == y))
    for c in cfg["covariates"]:
        v = df[c].fillna("NA").astype(str).to_numpy()
        for lev in sorted(set(v.tolist())):
            m = in_post & (v == lev)
            if m.sum() >= pc["min_docs"]:
                out.append((c, lev, m))
    if cfg["unit"]:
        u = unit_array(cfg, df)
        for lev in sorted(set(u.tolist())):
            m = in_post & (u == lev)
            if m.sum() >= pc["min_docs"]:
                out.append(("unit", lev, m))
            for y in sorted(set(t.tolist())):
                m = (u == lev) & (t == y)
                if m.sum() >= pc["min_docs_year"]:
                    out.append(("unit_time", f"{lev}|{y}", m))
    return out


def strata_index(cfg, df) -> list[np.ndarray]:
    """Bootstrap strata: (unit, time, fold)."""
    key = pd.Series(unit_array(cfg, df)) + "|" + df["time"].astype(str) + "|" + \
        df["fold"].astype(str)
    key = key.to_numpy()
    return [np.flatnonzero(key == k) for k in sorted(set(key.tolist()))]


def bootstrap(cfg, df, stat_fn, rng, n=None) -> list:
    """Resample texts within (unit, time, fold); ``stat_fn(idx)`` recomputes the
    statistics, refitting the counterfactual; markers and thresholds stay fixed."""
    idx_by = strata_index(cfg, df)
    out = []
    for _ in range(cfg["bootstrap"] if n is None else n):
        idx = np.concatenate([rng.choice(ix, size=len(ix), replace=True) for ix in idx_by])
        out.append(stat_fn(idx))
    return out


def estimate(cfg, df, post, fit_times, rng, trend=True) -> pd.DataFrame:
    I_all = df["I"].to_numpy(float)
    pers = periods(cfg, df, post)

    def stat(idx):
        sub = df.iloc[idx].reset_index(drop=True)
        I = I_all[idx]
        h = h_of(cfg, sub, fit_times, trend)
        ok = np.isfinite(h)
        res = {}
        for k, l, m in pers:
            mm = m[idx] & ok
            res[(k, l)] = bound(I[mm], h[mm]) if mm.any() else np.nan
        return res

    h = h_of(cfg, df, fit_times, trend)
    ok = np.isfinite(h)
    point = stat(np.arange(len(df)))
    boots = bootstrap(cfg, df, stat, rng)
    rows = []
    for k, l, m in pers:
        mm = m & ok
        if not mm.any():
            continue
        arr = np.array([b[(k, l)] for b in boots], dtype=float)
        arr = arr[np.isfinite(arr)]
        lo, hi = (np.quantile(arr, [0.025, 0.975]) if len(arr) else (np.nan, np.nan))
        rows.append({"kind": k, "label": l, "n": int(mm.sum()), "observed": float(I_all[mm].mean()),
                     "expected": float(h[mm].mean()), "bound": point[(k, l)],
                     "lo": float(lo), "hi": float(hi)})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- group comparison

def compare(cfg, df, rng) -> pd.DataFrame:
    """Bound by group (column ``compare.column``), each group against its own
    baseline (the column enters the counterfactual), the crude gap between two
    levels, and the gap standardised over ``compare.strata``: the mean of the
    within-stratum gaps weighted by the number of post texts of the stratum
    (strata with fewer than ``min_cell`` post texts in a level are left out)."""
    cc = cfg["compare"]
    col, (a, b) = cc["column"], cc["levels"]
    strat = cc.get("strata")
    min_cell = cc.get("min_cell", 20)
    post = cfg["post"]
    g = df[col].fillna("NA").astype(str).to_numpy()
    s = df[strat].fillna("NA").astype(str).to_numpy() if strat else np.array(["all"] * len(df))
    t = df["time"].to_numpy()
    in_post = np.isin(t, post)
    weights = {}
    for v in sorted(set(s[in_post].tolist())):
        na = int((in_post & (s == v) & (g == a)).sum())
        nb = int((in_post & (s == v) & (g == b)).sum())
        if na >= min_cell and nb >= min_cell:
            weights[v] = float(na + nb)
    times = sorted(set(t.tolist()))
    extra = (col, strat)
    I_all = df["I"].to_numpy(float)

    def stat(idx):
        sub = df.iloc[idx].reset_index(drop=True)
        I, gg, ss, tt = I_all[idx], g[idx], s[idx], t[idx]
        h = h_of(cfg, sub, cfg["baseline"], True, extra)
        ok = np.isfinite(h)
        pp = np.isin(tt, post) & ok

        def bd(m):
            return bound(I[m], h[m]) if m.any() else np.nan

        res = {}
        for lev in (a, b):
            res[("group", lev)] = bd(pp & (gg == lev))
            for y in times:
                res[("group_time", f"{lev}|{y}")] = bd(ok & (tt == y) & (gg == lev))
            for v in weights:
                res[("group_stratum", f"{lev}|{v}")] = bd(pp & (gg == lev) & (ss == v))
        res[("gap", "crude")] = res[("group", a)] - res[("group", b)]
        num = den = 0.0
        for v, w in weights.items():
            d = res[("group_stratum", f"{a}|{v}")] - res[("group_stratum", f"{b}|{v}")]
            if np.isfinite(d):
                num += w * d
                den += w
        res[("gap", "standardised")] = num / den if den else np.nan
        return res

    point = stat(np.arange(len(df)))
    boots = bootstrap(cfg, df, stat, rng)
    rows = []
    for key, val in point.items():
        arr = np.array([bb[key] for bb in boots], dtype=float)
        arr = arr[np.isfinite(arr)]
        lo, hi = (np.quantile(arr, [0.025, 0.975]) if len(arr) else (np.nan, np.nan))
        rows.append({"kind": key[0], "label": key[1], "bound": val, "lo": float(lo),
                     "hi": float(hi)})
    out = pd.DataFrame(rows)
    out.attrs["weights"] = weights
    return out


# ---------------------------------------------------------------- planning

def plan_halfwidth(n_base_by_time: dict, n_post_by_time: dict, h: float, b: float,
                   z: float = 1.96) -> float:
    """Approximate half-width of the confidence interval of the bound for a
    group with the given numbers of baseline and post texts, a counterfactual
    rate h and a true bound b, when the counterfactual is a linear trend fitted
    on the baseline texts of the group (and of one test fold: pass the counts
    of one fold, i.e. half of the texts, if the bound is cross-fitted)."""
    tb = np.concatenate([[t] * n for t, n in n_base_by_time.items()]).astype(float)
    tp = np.concatenate([[t] * n for t, n in n_post_by_time.items()]).astype(float)
    X = np.stack([np.ones_like(tb), tb - tb.mean()], axis=1)
    x0 = np.array([1.0, tp.mean() - tb.mean()])
    var_h = h * (1 - h) * float(x0 @ np.linalg.inv(X.T @ X) @ x0)
    p = h + b * (1 - h)
    var_p = p * (1 - p) / len(tp)
    return z * math.sqrt(var_h + var_p) / (1 - h)
