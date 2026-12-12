"""Build the calibration table from original passages and their revisions.

    python calibration_input.py PASSAGES.csv REVISED.jsonl [REVISED.jsonl ...] OUT.csv

PASSAGES.csv: pair (passage id), source_id (doc_id of the corpus text it was
taken from; may be empty), lang, [type], text.  Each REVISED.jsonl line:
{"pair", "model", "prompt", "text"}.  OUT.csv has one row per text (the
originals and every revision), ready for annotate.py with the columns
doc_id, lang, type, pair, role, model, prompt, source_id, text.
"""
import json
import sys

import pandas as pd


def main(passages, *rest):
    *revised, out = rest
    p = pd.read_csv(passages, dtype=str, keep_default_na=False)
    if "type" not in p.columns:
        p["type"] = "all"
    rows = [{"doc_id": f"{r.pair}|original", "lang": r.lang, "type": r.type,
             "pair": r.pair, "role": "original", "model": "", "prompt": "",
             "source_id": r.source_id, "text": r.text} for r in p.itertuples()]
    known = {r.pair: r for r in p.itertuples()}
    for path in revised:
        for line in open(path, encoding="utf-8"):
            if not line.strip():
                continue
            v = json.loads(line)
            o = known[v["pair"]]
            rows.append({"doc_id": f"{v['pair']}|{v['model']}|{v['prompt']}",
                         "lang": o.lang, "type": o.type, "pair": v["pair"], "role": "revised",
                         "model": v["model"], "prompt": v["prompt"], "source_id": o.source_id,
                         "text": v["text"]})
    df = pd.DataFrame(rows)
    if df["doc_id"].duplicated().any():
        raise SystemExit("duplicate (pair, model, prompt)")
    df.to_csv(out, index=False)
    print(f"{len(p)} passages, {len(df) - len(p)} revisions -> {out}")


if __name__ == "__main__":
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
