# Notes for agents

This repository describes and implements a method to measure how much a
dated collection of texts was written or revised with large language models
after their release: excess vocabulary, then a cross-fitted lower bound on
the share of touched texts, with controls, falsification tests and
calibration. It applies to any collection of dated texts (abstracts,
theses, essays, reports, press releases).

Read `METHOD.md` before doing anything: it explains every step and every
default, and its section numbers are used below and in the code. This file
tells you what to run, in what order, what to check, and when to stop and
ask the human.

## Layout

| Path | What |
|---|---|
| `METHOD.md` | the method: design, preparation, tests, bound, validation, reporting |
| `defaults.json` | default parameters, shared by R and Python (METHOD.md §13) |
| `python/annotate.py` | texts → lemma tables (spaCy) |
| `python/lexcess.py` | the library |
| `python/run.py` | commands: `excess`, `prevalence`, `validate`, `calibrate`, `kwic`, `plan` |
| `python/calibration_input.py` | originals + LLM revisions → calibration table |
| `R/annotate.R`, `R/lexcess.R`, `R/run.R`, `R/calibration_input.R` | the same in R (UDPipe for annotation) |
| `tests/compare.py` | checks that R and Python give identical point estimates |
| `example/` | a worked example on 14,400 thesis abstracts (see `example/README.md`) |
| `run_example.sh` | reproduces the example end to end |

## Setup

Python 3.10+:

    uv venv .venv && uv pip install -p .venv -r python/requirements.txt
    .venv/bin/python -m spacy download en_core_web_md
    .venv/bin/python -m spacy download fr_core_news_md

R 4.2+ with `data.table`, `jsonlite`, `digest`, and `udpipe` for `R/annotate.R`.
UDPipe models are downloaded into `$LEXCESS_MODELS` (default `./models`).

Python and R implement the same functions with the same names
(`lexcess.py` / `lexcess.R`). Use whichever the human prefers; when you
change one, change the other and run `tests/compare.py`.

## Workflow

Each step writes files; nothing is kept in memory between steps. Replace
`python python/run.py` by `Rscript R/run.R` for R.

0. **Design (METHOD.md §2, §12).** With the human, settle: the question
   and null hypothesis, text types and languages, the date and the break,
   baseline / transition / post years, units, covariates, groups to compare,
   sample sizes. Check precision with
   `python python/run.py plan 2015-2022:N_BASE 2024-2026:N_POST [h] [b]`
   (texts per year in the smallest group to be interpreted). Write the
   config (copy `example/config.json`). **Stop and ask** if any of these is
   not given: they cannot be inferred from the data without biasing the
   result.

1. **Input.** One CSV row per text: id, time, language, text, optional type,
   unit, covariates, `half`. One language per row: split bilingual texts
   (METHOD.md §3.1). Check: counts per year and unit, text length per year
   (a jump means a format change), share excluded.

2. **Annotate.** `python python/annotate.py CONFIG INPUT.csv WORKDIR`
   (or `Rscript R/annotate.R CONFIG INPUT.csv WORKDIR CORES`). Use one
   annotator for the whole corpus.

3. **Excess vocabulary.** `python python/run.py excess CONFIG WORKDIR OUT`.
   Check `excess_summary.csv`: the placebo design should find ~0 excess
   lemmas and the positive control should find its event's words;
   `excess_rolling.csv` should be ~0 before the break.

4. **Curate (METHOD.md §5).** Read `OUT/excess_list.csv`. For any lemma that
   is not plainly a style word, read concordances:
   `python python/run.py kwic CONFIG INPUT.csv LEMMA LANG` (expects the
   annotation in `work/` next to the config). Classify each as style, topical,
   social/editorial trend or artifact; exclude or fix the last three in the
   config, with the reason in `_exclusion_reasons`. Rerun step 3. Rules:
   exclude by category, never because of the effect on the bound; same rules
   in every language; record everything. When the category of a word is
   genuinely uncertain, keep it and tell the human. Exclusions can live in
   `.txt` files (one lemma per line, `#` comments): METHOD.md §5.

   **Handwritten marker lists.** If the human gives a list of marker words
   (from a published study, another corpus, their own judgement), put it in
   `markers.lists` (or a `.txt` file) and set `markers.source` to `list` (the
   list only) or `union` (list + selected markers). Convert every word to the
   annotator's lemma (*underscores* → *underscore*), then read
   `list_coverage.csv` after `excess`: entries that are excluded or not tested
   do nothing. Fix the list before looking at the bound.

5. **Bound.** `python python/run.py prevalence CONFIG WORKDIR OUT` →
   `prevalence.csv` (bound, interval, observed and expected rates for every
   period, covariate level, unit), `markers.csv`, and `compare.csv` if
   `compare` is set. Check: the bounds of the baseline years are near zero;
   the sensitivity counterfactuals (`design` ≠ `main`) are close to the main
   one.

6. **Validate.** `python python/run.py validate CONFIG WORKDIR OUT` →
   `validation.csv`: fake breaks (≤ ~0), forecast (~0), random markers (far
   below the real bound), repeated splits (spread). See the table in
   METHOD.md §8 for what to do when a check fails. Report failures; do not
   tune the method until they pass.

7. **Calibrate (METHOD.md §8.8).** Sample pre-break texts or passages, have
   several LLMs revise them with plausible requests, then
   `python python/calibration_input.py PASSAGES.csv REVISED*.jsonl CAL.csv`,
   `python python/annotate.py CONFIG CAL.csv CALWORK`,
   `python python/run.py calibrate CONFIG WORKDIR CALWORK OUT`.
   The revisions must be genuine LLM outputs to realistic requests; record
   models and prompts. You may produce revisions yourself (you are an LLM)
   and with other models the human gives you access to; say which.

8. **Check R against Python** when both were run:
   `python tests/compare.py OUT_PYTHON OUT_R`.

9. **Report (METHOD.md §9).**

## Rules

- **Aggregates only.** Never print, save in a shared place, or publish a
  score, an indicator value or a verdict for an individual text or author.
  The commands write only aggregates; keep `WORKDIR` (per-text tables) on
  the analysis machine.
- **Lower bound.** Write "at least X% of texts bear the imprint of an LLM",
  never "X% were written by AI". Give the interval, the observed and
  counterfactual rates, and the calibration if available.
- **No tuning on the result.** Periods, thresholds, exclusions and
  covariates are fixed before the bound is looked at, or changed only for a
  reason stated independently of the result, and then reported as a
  deviation with both results.
- **Report all checks**, including failed ones and the sensitivity analyses.
- **Do not change defaults silently.** A changed parameter goes in the
  config and in the report.
- **Respect the sources.** Harvest through official interfaces, slowly, with
  an honest user agent; never circumvent a refusal; do not use the texts to
  train models.
- **Numbers in text come from files.** When writing a report, take every
  number from the output CSVs; regenerate rather than retype.

## When to ask the human

- before fixing any design choice of step 0 that they have not stated;
- when a validation check fails (step 6) or a control does not behave as
  expected (step 3);
- before excluding a lemma whose category is uncertain;
- before harvesting from a source whose terms are unclear;
- before publishing anything.
