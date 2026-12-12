"""Command line for the method (Python).  See AGENT.md for the order of the steps.

    python run.py excess     CONFIG WORKDIR OUTDIR   excess vocabulary, controls, rolling counts
    python run.py prevalence CONFIG WORKDIR OUTDIR   cross-fitted lower bound (+ group comparison)
    python run.py validate   CONFIG WORKDIR OUTDIR   falsification tests and repeated splits
    python run.py calibrate  CONFIG WORKDIR CALWORK OUTDIR
                                                     response of the indicator to revisions
    python run.py kwic       CONFIG INPUT LEMMA LANG [N]  concordance of a lemma, for curation
    python run.py plan       N_BASE_PER_TIME N_POST_PER_TIME [H] [B]
                                                     precision of a bound before collecting data

Every output is an aggregate (per lemma, per period, per group): no score or
verdict for an individual text is written.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lexcess as L  # noqa: E402


def out_dir(p) -> Path:
    d = Path(p)
    d.mkdir(parents=True, exist_ok=True)
    return d


def cmd_excess(cfg_path, workdir, outdir):
    cfg, work, od = L.load_config(cfg_path), L.Work(workdir), out_dir(outdir)
    lem, summ, roll = L.run_excess(work, cfg)
    lem.to_csv(od / "excess_lemmas.csv.gz", index=False, float_format="%.10g")
    summ.to_csv(od / "excess_summary.csv", index=False)
    roll.to_csv(od / "excess_rolling.csv", index=False)
    # the lists to inspect (METHOD.md, section 5): excess lemmas of the main design
    ex = lem[(lem["design"] == "main") & lem["excess"]].sort_values(
        ["type", "lang", "delta"], ascending=[True, True, False])
    ex[["type", "lang", "lemma", "pos", "pbar_base", "q", "p", "delta", "ratio", "qval"]].to_csv(
        od / "excess_list.csv", index=False, float_format="%.6g")
    print(summ.to_string(index=False))
    cov = list_coverage(cfg, work, lem)
    if cov is not None:
        cov.to_csv(od / "list_coverage.csv", index=False, float_format="%.6g")
        for (typ, lang), g in cov.groupby(["type", "lang"]):
            print(f"{typ}/{lang} handwritten list: {len(g)} lemmas, "
                  f"{int(g['excluded'].sum())} excluded, {int(g['tested'].sum())} tested, "
                  f"{int(g['excess'].sum())} excess in the main design")


def list_coverage(cfg, work, lem):
    """For each handwritten marker list: is every lemma excluded, tested (found in
    enough texts), excess in the main design?  To check a list against the
    annotator's lemmas (a list of surface forms finds nothing)."""
    rows = []
    for typ, lang in L.text_types(work):
        spec = L.per_lang(cfg["markers"]["lists"], typ, lang)
        if spec is None:
            continue
        w = L.read_word_list(spec, cfg)
        drop = L.dropped_lemmas(work, cfg, typ, lang)
        m = lem[(lem["type"] == typ) & (lem["lang"] == lang) & (lem["design"] == "main")]
        m = m.set_index("lemma")
        for k in sorted(w):
            r = {"type": typ, "lang": lang, "lemma": k, "weight": w[k], "excluded": k in drop,
                 "tested": k in m.index}
            for c in ("pbar_base", "p", "ratio", "qval"):
                r[c] = m.at[k, c] if k in m.index else float("nan")
            r["excess"] = bool(m.at[k, "excess"]) if k in m.index else False
            rows.append(r)
    return pd.DataFrame(rows) if rows else None


def _prevalence(cfg, work, rng):
    rows, mks, frames = [], [], {}
    for typ, lang in L.text_types(work):
        df, mk = L.cross_fit(work, cfg, typ, lang)
        if df is None:
            continue
        frames[(typ, lang)] = df
        est = L.estimate(cfg, df, cfg["post"], cfg["baseline"], rng)
        est.insert(0, "design", "main")
        sens = []
        for sp in cfg["sensitivity"]:
            e2 = L.estimate(cfg, df, cfg["post"], sp["fit"], rng, trend=sp.get("trend", True))
            e2 = e2[e2["kind"].isin(["pooled", "time"])]
            e2.insert(0, "design", sp["name"])
            sens.append(e2)
            p2 = e2[e2["kind"] == "pooled"].iloc[0]
            print(f"{typ}/{lang} [{sp['name']}]: bound {p2.bound:.3f} [{p2.lo:.3f}, {p2.hi:.3f}]")
        est = pd.concat([est] + sens, ignore_index=True)
        est.insert(0, "lang", lang)
        est.insert(0, "type", typ)
        rows.append(est)
        mk.insert(0, "lang", lang)
        mk.insert(0, "type", typ)
        mks.append(mk)
        p = est[(est["kind"] == "pooled") & (est["design"] == "main")].iloc[0]
        print(f"{typ}/{lang}: {len(mk[mk.train_half == 0])}+{len(mk[mk.train_half == 1])} "
              f"markers, bound {p.bound:.3f} [{p.lo:.3f}, {p.hi:.3f}] (n={p.n})")
    return pd.concat(rows, ignore_index=True), pd.concat(mks, ignore_index=True), frames


def cmd_prevalence(cfg_path, workdir, outdir):
    cfg, work, od = L.load_config(cfg_path), L.Work(workdir), out_dir(outdir)
    rng = np.random.default_rng(cfg["seed"])
    est, mks, frames = _prevalence(cfg, work, rng)
    est.to_csv(od / "prevalence.csv", index=False, float_format="%.10g")
    mks.to_csv(od / "markers.csv", index=False, float_format="%.10g")
    if cfg["compare"]:
        out = []
        for (typ, lang), df in frames.items():
            c = L.compare(cfg, df, rng)
            c.insert(0, "lang", lang)
            c.insert(0, "type", typ)
            out.append(c)
            g = c[c["kind"] == "gap"]
            for _, r in g.iterrows():
                print(f"{typ}/{lang} gap {r.label}: {r.bound:.3f} [{r.lo:.3f}, {r.hi:.3f}]")
        pd.concat(out, ignore_index=True).to_csv(od / "compare.csv", index=False,
                                                 float_format="%.10g")


def _pooled(cfg, df, post, fit_times, trend=True):
    h = L.h_of(cfg, df, fit_times, trend)
    m = np.isin(df["time"].to_numpy(), post) & np.isfinite(h)
    return L.bound(df["I"].to_numpy(float)[m], h[m])


def cmd_validate(cfg_path, workdir, outdir):
    cfg, work, od = L.load_config(cfg_path), L.Work(workdir), out_dir(outdir)
    val = cfg["validation"]
    rng = np.random.default_rng(cfg["seed"] + 1)
    rows = []

    def add(test, typ, lang, est, n_markers=None):
        for _, r in est[est["kind"].isin(["pooled", "time"])].iterrows():
            rows.append({"test": test, "type": typ, "lang": lang, "kind": r.kind,
                         "label": r.label, "bound": r.bound, "lo": r.lo, "hi": r.hi, "n": r.n,
                         "n_markers": n_markers})

    for typ, lang in L.text_types(work):
        docs = L.eligible(work, cfg, typ, lang)
        main_w = {h: L.markers_for(work, cfg, typ, lang, h, cfg["baseline"], cfg["post"], docs)
                  for h in (0, 1)}
        df_main, _ = L.cross_fit(work, cfg, typ, lang, docs=docs)
        if df_main is None:
            continue
        real = _pooled(cfg, df_main, cfg["post"], cfg["baseline"])
        rows.append({"test": "main", "type": typ, "lang": lang, "kind": "pooled",
                     "label": "post", "bound": real,
                     "n_markers": len(main_w[0]) + len(main_w[1])})

        # 1. fake breaks, with forced selection of as many markers as the main design
        for fb in val["fake_breaks"]:
            def fn(h, train, fb=fb):
                return L.forced_markers(work, cfg, train, typ, lang, fb["baseline"], fb["post"],
                                        len(main_w[h]))
            df, mk = L.cross_fit(work, cfg, typ, lang, base=fb["baseline"], post=fb["post"],
                                 markers_fn=fn, docs=docs)
            if df is None:
                continue
            est = L.estimate(cfg, df, fb["post"], fb["baseline"], rng)
            add(fb["name"], typ, lang, est[est["label"].isin(
                ["post"] + [str(t) for t in fb["post"]])], len(mk))

        # 2. forecast: main markers and thresholds, counterfactual fitted on early
        #    baseline years only, bound on later baseline years (should be about 0)
        fc = val["forecast"]
        if fc:
            est = L.estimate(cfg, df_main, fc["test"], fc["fit"], rng)
            est.loc[est["kind"] == "pooled", "label"] = "test"
            add("forecast", typ, lang, est[est["label"].isin(
                ["test"] + [str(t) for t in fc["test"]])])

        # 3. random markers matched on baseline document frequency
        prep = {}
        for h in (0, 1):
            train = docs[docs["half"] == h]
            lemmas, K, N = L.docfreq(work, train, L.all_times(cfg), cfg["excess"]["min_docs"],
                                     L.dropped_lemmas(work, cfg, typ, lang))
            times = L.all_times(cfg)
            bi = [times.index(t) for t in cfg["baseline"]]
            f = K[:, bi].sum(axis=1) / max(N[bi].sum(), 1)
            nb = val["frequency_bins"]
            edges = [L.quantile7(f, q) for q in np.linspace(0, 1, nb + 1)[1:-1]]
            b = np.searchsorted(edges, f, side="right")
            pos = L.majority_pos(work, lang)
            ok = np.array([l not in main_w[h] and pos.get(l) not in cfg["markers"]["exclude_pos"]
                           for l in lemmas])
            prep[h] = (lemmas, {l: i for i, l in enumerate(lemmas)}, b, ok)
        draws = []
        for d in range(val["random_draws"]):
            ws = {}
            for h in (0, 1):
                lemmas, idx, b, ok = prep[h]
                w, used = {}, set()
                for l, x in main_w[h].items():
                    if l not in idx:
                        continue
                    pool = [i for i in np.flatnonzero((b == b[idx[l]]) & ok) if i not in used]
                    if not pool:
                        continue
                    j = int(rng.choice(pool))
                    used.add(j)
                    w[lemmas[j]] = x
                ws[h] = dict(sorted(w.items()))
            df, _ = L.cross_fit(work, cfg, typ, lang, markers_fn=lambda h, _t, ws=ws: ws[h],
                                docs=docs)
            draws.append(_pooled(cfg, df, cfg["post"], cfg["baseline"]) if df is not None
                         else np.nan)
        arr = np.array(draws, dtype=float)
        arr = arr[np.isfinite(arr)]
        rows.append({"test": "random_markers", "type": typ, "lang": lang, "kind": "summary",
                     "label": "draws", "bound": float(np.median(arr)),
                     "lo": float(np.quantile(arr, 0.025)), "hi": float(np.quantile(arr, 0.975)),
                     "n": len(arr), "max": float(arr.max()),
                     "share_above_real": float((arr >= real).mean())})

        # 4. repeated random splits: the whole procedure on new folds
        bs = []
        for k in range(1, val["resplits"] + 1):
            # a new fold for every text of the corpus (all text types: pooled markers
            # and the texts of one document must follow the same split)
            r2 = np.random.default_rng([cfg["seed"], k])
            ids = sorted(work.docs["doc_id"])
            w2 = L.with_halves(work, dict(zip(ids, r2.integers(0, 2, len(ids)).tolist())))
            df, _ = L.cross_fit(w2, cfg, typ, lang)
            bs.append(_pooled(cfg, df, cfg["post"], cfg["baseline"]) if df is not None
                      else np.nan)
        arr = np.array(bs, dtype=float)
        arr = arr[np.isfinite(arr)]
        rows.append({"test": "resplit", "type": typ, "lang": lang, "kind": "summary",
                     "label": "splits", "bound": float(np.median(arr)),
                     "lo": float(np.quantile(arr, 0.025)), "hi": float(np.quantile(arr, 0.975)),
                     "n": len(arr), "sd": float(arr.std(ddof=1))})
        for r in rows:
            if r["type"] == typ and r["lang"] == lang and r["kind"] in ("pooled", "summary"):
                print(f"{typ}/{lang} {r['test']:15s} {r['label']:6s} {r['bound']:.3f}"
                      + (f" [{r['lo']:.3f}, {r['hi']:.3f}]" if r.get("lo") is not None
                         and np.isfinite(r.get("lo", np.nan)) else ""))
    pd.DataFrame(rows).to_csv(od / "validation.csv", index=False, float_format="%.10g")


def cmd_calibrate(cfg_path, workdir, calwork, outdir):
    """CALWORK is annotate.py's output for a CSV of passages with the columns
    pair (passage id), role ('original' or 'revised'), model, prompt and,
    optionally, source_id (doc_id of the corpus text the passage comes from)."""
    cfg, work, od = L.load_config(cfg_path), L.Work(workdir), out_dir(outdir)
    cal = L.Work(calwork)
    cc = cfg["calibration"]
    rng = np.random.default_rng(cfg["seed"] + 2)
    out = []
    for typ, lang in L.text_types(work):
        cd = cal.docs[(cal.docs["type"] == typ) & (cal.docs["lang"] == lang)]
        if cd.empty:
            continue
        df, mk = L.cross_fit(work, cfg, typ, lang)
        if df is None:
            continue
        mode = mk["mode"].iloc[0]
        W = {h: dict(zip(g["lemma"], g["weight"])) for h, g in mk.groupby("train_half")}
        C = {h: float(g["threshold"].iloc[0]) for h, g in mk.groupby("train_half")}
        halves = dict(zip(work.docs["doc_id"], work.docs["half"]))
        # a passage is scored by the markers learned on the fold that does not hold its source
        orig = cd[cd["role"] == "original"].set_index("pair")
        rev = cd[cd["role"] == "revised"]
        train_of = {p: int(halves.get(str(r.get("source_id")), L_half(p)))
                    for p, r in orig.iterrows()}
        train_of = {p: 1 - h for p, h in train_of.items()}  # markers of the other fold
        s = {}
        for h in (0, 1):
            d = cd[cd["pair"].map(train_of) == h]
            s.update(dict(zip(d["doc_id"], L.scores(cal, d, W[h], mode))))
        h_all = L.h_of(cfg, df, cfg["baseline"])
        post = np.isin(df["time"].to_numpy(), cfg["post"]) & np.isfinite(h_all)
        obs, exp = float(df["I"].to_numpy()[post].mean()), float(h_all[post].mean())
        ref = df[df["time"].isin(cc["reference_times"])]
        s_ref, c_ref = ref["score"].to_numpy(), ref["threshold"].to_numpy()
        rv = rev.assign(s1=rev["doc_id"].map(s),
                        s0=rev["pair"].map(lambda p: s[orig.loc[p, "doc_id"]]),
                        c=rev["pair"].map(lambda p: C[train_of[p]]))
        rv["delta"] = rv["s1"] - rv["s0"]
        models = sorted(set(rv["model"])) + ["all"]
        for model in models:
            m = rv if model == "all" else rv[rv["model"] == model]
            pairs = np.array(sorted(set(m["pair"])))

            def a_of(mm, frac):
                if mode == "presence":       # whole short texts: the revision replaces the text
                    return float((mm["s1"] > mm["c"]).mean())
                return float((s_ref + frac * mm["delta"].mean() > c_ref).mean())

            fracs = [1.0] if mode == "presence" else cc["fractions"]
            for frac in fracs:
                a = a_of(m, frac)
                boots = []
                for _ in range(cc["bootstrap"]):
                    pick = rng.choice(pairs, size=len(pairs), replace=True)
                    boots.append(a_of(pd.concat([m[m["pair"] == p] for p in pick]), frac))
                ba = np.array(boots)
                a_lo, a_hi = np.quantile(ba, [0.025, 0.975])
                # alpha is identified only if revisions pass the threshold clearly more
                # often than untouched texts are expected to (a > h, interval included)
                ident = a_lo > exp
                alpha = (obs - exp) / (a - exp) if ident else np.nan
                bal = np.where(ba > exp, (obs - exp) / np.maximum(ba - exp, 1e-12), np.inf)
                al_lo, al_hi = (np.quantile(bal, [0.025, 0.975], method="inverted_cdf")
                                if ident else (np.nan, np.nan))
                out.append({"type": typ, "lang": lang, "model": model, "fraction": frac,
                            "mode": mode, "n_passages": len(pairs), "n_revisions": len(m),
                            "orig_pass": float((m["s0"] > m["c"]).mean()),
                            "delta_mean": float(m["delta"].mean()),
                            "share_up": float((m["delta"] > 0).mean()),
                            "a": a, "a_lo": float(a_lo), "a_hi": float(a_hi),
                            "observed": obs, "expected": exp,
                            "bound": (obs - exp) / (1 - exp), "identified": bool(ident),
                            "alpha": alpha, "alpha_lo": float(al_lo), "alpha_hi": float(al_hi)})
                print(f"{typ}/{lang} {model:12s} f={frac:.2f} originals {(m['s0'] > m['c']).mean():.2f}"
                      f" revised a={a:.2f} [{a_lo:.2f}, {a_hi:.2f}] h={exp:.2f} bound "
                      f"{(obs - exp) / (1 - exp):.3f} -> share "
                      + (f"{alpha:.3f}" if ident else "not identified (a not above h)"))
    pd.DataFrame(out).to_csv(od / "calibration.csv", index=False, float_format="%.10g")


def L_half(pair) -> int:
    import hashlib
    return hashlib.md5(str(pair).encode("utf-8")).digest()[0] % 2


def cmd_kwic(cfg_path, input_path, lemma, lang, n="20"):
    """Concordance lines of a lemma's surface forms, before and after the break,
    to decide whether a rising lemma is style, topic or artifact."""
    cfg = L.load_config(cfg_path)
    col = cfg["columns"]
    workdir = Path(cfg_path).parent / "work"
    forms = pd.read_csv(workdir / "lemma_forms.csv", keep_default_na=False)
    fs = forms[(forms["lemma"] == lemma) & (forms["lang"] == lang)]["form"].tolist()
    if not fs:
        raise SystemExit(f"no form of {lemma!r} in {lang}")
    rx = re.compile(r"\b(" + "|".join(map(re.escape, sorted(fs, key=len, reverse=True)))
                    + r")\b", re.I)
    df = pd.read_csv(input_path, keep_default_na=False)
    if col.get("lang"):
        df = df[df[col["lang"]] == lang]
    rng = np.random.default_rng(0)
    for label, ts in (("baseline", cfg["baseline"]), ("post", cfg["post"])):
        sub = df[df[col["time"]].isin(ts)]
        hits = [(t, m) for t in sub[col["text"]] for m in [rx.search(t)] if m]
        print(f"== {label}: {len(hits)} of {len(sub)} texts; forms {', '.join(fs[:12])}")
        for i in rng.permutation(len(hits))[:int(n)]:
            t, m = hits[i]
            a, b = max(0, m.start() - 70), m.end() + 70
            print("  …" + t[a:m.start()].replace("\n", " ").rjust(70) + " [" + m.group(0)
                  + "] " + t[m.end():b].replace("\n", " ") + "…")


def cmd_plan(n_base, n_post, h="0.5", b="0.5"):
    """N_BASE_PER_TIME like 2015-2022:50 (50 texts per year in the group, both folds
    together), N_POST_PER_TIME like 2024-2026:30.  Approximation: a linear trend
    without covariates; it overstated the bootstrap half-width by about a third
    in the example (METHOD.md, section 2.4)."""
    def parse(s):
        span, n = s.split(":")
        a, z = (span.split("-") + [span])[:2]
        return {t: int(n) for t in range(int(a), int(z) + 1)}
    hw = L.plan_halfwidth(parse(n_base), parse(n_post), float(h), float(b))
    print(f"half-width of the 95% interval: ±{hw:.3f} (h={h}, true bound {b})")


if __name__ == "__main__":
    cmds = {"excess": cmd_excess, "prevalence": cmd_prevalence, "validate": cmd_validate,
            "calibrate": cmd_calibrate, "kwic": cmd_kwic, "plan": cmd_plan}
    if len(sys.argv) < 2 or sys.argv[1] not in cmds:
        raise SystemExit(__doc__)
    cmds[sys.argv[1]](*sys.argv[2:])
