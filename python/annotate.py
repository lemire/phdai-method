"""Step 1: texts -> lemma tables (spaCy).

    python annotate.py CONFIG INPUT.csv[.gz] WORKDIR

INPUT has one row per text unit (a document, or one section of a document in
one language). Column names come from the ``columns`` block of the config:
``id`` (unique), ``time`` (integer period, usually the year), ``text``,
``lang`` (ISO 639-1 code with a spaCy model in ``spacy_models``) and
optionally ``type`` (text type, e.g. abstract, body, acknowledgements). Every
other column (unit, covariates, ``half``) is copied to ``docs.csv``.

Writes to WORKDIR:

    docs.csv            doc_id, time, lang, type, half, n_words + other columns
    incidence.csv.gz    doc_id, lemma, n          (word lemmas, proper nouns excluded)
    lemma_pos.csv       lang, lemma, pos, n       (every word token, proper nouns included)
    lemma_forms.csv     lang, lemma, form, n      (surface forms, for concordances)

The token rules are in ``lemma_of`` below and in METHOD.md, section 3.
"""

from __future__ import annotations

import hashlib
import re
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lexcess import load_config  # noqa: E402

LETTERS = "A-Za-zÀ-ÖØ-öø-ɏ"
WORDLIKE = re.compile(rf"^[{LETTERS}]+(?:['\-][{LETTERS}]+)*'?$")
# acronyms and units of up to four characters with a capital after the first
ACRONYM = re.compile(r"^.[^a-zà-ÿ]*[A-ZÀ-Þ]")
ELIDED = {"d'": "de", "l'": "le", "n'": "ne", "s'": "se", "c'": "ce", "ç'": "ce",
          "j'": "je", "m'": "me", "t'": "te", "qu'": "que", "lorsqu'": "lorsque",
          "puisqu'": "puisque", "jusqu'": "jusque", "quelqu'": "quelque",
          "quoiqu'": "quoique", "presqu'": "presque"}
LETTER_WORDS = {"à", "a", "y", "ô", "i", "o"}
SKIP_POS = {"PUNCT", "SPACE", "SYM", "NUM", "X"}


def half_of(doc_id: str) -> int:
    """Default fold: parity of the first byte of the MD5 digest of the id."""
    return hashlib.md5(str(doc_id).encode("utf-8")).digest()[0] % 2


def lemma_of(tok, lang: str, fix: dict) -> str | None:
    """Normalised lemma of a word token, or None if the token is not a word."""
    if tok.is_space or tok.pos_ in SKIP_POS:
        return None
    text = tok.text.replace("’", "'")
    if not WORDLIKE.match(text):
        return None
    if len(text) <= 4 and ACRONYM.match(text):
        return None
    lem = tok.lemma_.replace("’", "'").lower()
    if lang == "fr":
        lem = ELIDED.get(lem, lem)
    if not WORDLIKE.match(lem):
        return None
    if len(lem) == 1 and lem not in LETTER_WORDS:
        return None
    return fix.get(lem, lem)


def main(cfg_path: str, input_path: str, workdir: str) -> None:
    import spacy

    cfg = load_config(cfg_path)
    col = cfg["columns"]
    df = pd.read_csv(input_path, dtype={col["id"]: str}, keep_default_na=False,
                     na_values=[""])
    out = Path(workdir)
    out.mkdir(parents=True, exist_ok=True)
    if col["time"] not in df.columns:          # e.g. calibration passages: time unused
        df[col["time"]] = 0
    if df[col["id"]].duplicated().any():
        raise SystemExit("ids are not unique")
    lang_col = col.get("lang")
    langs = df[lang_col] if lang_col else pd.Series([cfg["default_lang"]] * len(df))
    types = df[col["type"]] if col.get("type") else pd.Series(["all"] * len(df))
    fix_all = cfg["lemma_fix"]

    inc_rows, pos_c, form_c, n_words = [], Counter(), Counter(), []
    texts = df[col["text"]].fillna("").astype(str).tolist()
    ids = df[col["id"]].tolist()
    for lang in sorted(set(langs)):
        if lang not in cfg["spacy_models"]:
            print(f"no spaCy model for language {lang!r}: its texts are skipped",
                  file=sys.stderr)
            continue
        nlp = spacy.load(cfg["spacy_models"][lang], exclude=["ner", "parser"])
        idx = [i for i in range(len(df)) if langs.iloc[i] == lang]
        docs = nlp.pipe((texts[i] for i in idx), batch_size=64,
                        n_process=cfg["annotate_processes"])
        for k, (i, doc) in enumerate(zip(idx, docs), 1):
            counts, nw = Counter(), 0
            for tok in doc:
                lem = lemma_of(tok, lang, fix_all.get(lang, {}))
                if lem is None:
                    continue
                nw += 1
                pos_c[(lang, lem, tok.pos_)] += 1
                if tok.pos_ == "PROPN":
                    continue
                counts[lem] += 1
                form_c[(lang, lem, tok.text.lower().replace("’", "'"))] += 1
            n_words.append((i, nw))
            for lem in sorted(counts):
                inc_rows.append((ids[i], lem, counts[lem]))
            if k % 2000 == 0:
                print(f"{lang}: {k}/{len(idx)}", file=sys.stderr)

    nw = dict(n_words)
    keep = [i for i in range(len(df)) if i in nw]
    meta = df.drop(columns=[col["text"]]).iloc[keep].copy()
    meta = meta.rename(columns={col["id"]: "doc_id", col["time"]: "time"})
    if lang_col and lang_col != "lang":
        meta = meta.rename(columns={lang_col: "lang"})
    if not lang_col:
        meta["lang"] = cfg["default_lang"]
    if col.get("type") and col["type"] != "type":
        meta = meta.rename(columns={col["type"]: "type"})
    if not col.get("type"):
        meta["type"] = "all"
    if "half" not in meta.columns:
        meta["half"] = [half_of(x) for x in meta["doc_id"]]
    meta["n_words"] = [nw[i] for i in keep]
    meta.to_csv(out / "docs.csv", index=False)
    pd.DataFrame(inc_rows, columns=["doc_id", "lemma", "n"]).to_csv(
        out / "incidence.csv.gz", index=False)
    pd.DataFrame([(*k, v) for k, v in sorted(pos_c.items())],
                 columns=["lang", "lemma", "pos", "n"]).to_csv(out / "lemma_pos.csv", index=False)
    pd.DataFrame([(*k, v) for k, v in sorted(form_c.items())],
                 columns=["lang", "lemma", "form", "n"]).to_csv(out / "lemma_forms.csv",
                                                                index=False)
    print(f"annotated {len(keep)} texts, {sum(nw.values())} words", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
