# Worked example: 14,400 thesis abstracts, 2015–2026

This example applies the whole method (METHOD.md) to the abstracts of
master's and doctoral theses deposited at six Quebec universities. It shows
what every output looks like and what the checks give on real data. It is a
demonstration of the method on a small sample, not a study: the
numbers below describe these 14,400 abstracts, not the universities.

Reproduce it with `./run_example.sh` from the repository root (about ten
minutes).

## Data

`data/abstracts.csv.gz` (12 MB): one row per abstract and language.

| Column | Content |
|---|---|
| `doc_id` | sequential id (`en00001`...); no link to the source record |
| `year` | year of deposit, 2015–2026 (2026 incomplete) |
| `lang` | `en` or `fr` |
| `university` | `concordia`, `laval`, `mcgill`, `udem`, `uqam`, `usherbrooke` |
| `degree` | `master` or `phd` |
| `field` | OECD broad field from the program name: `engineering`, `health`, `humanities`, `natural`, `social`, `unknown` |
| `text` | the abstract |

How it was built. The abstracts come from the public metadata of the
universities' institutional repositories (harvested through OAI-PMH and
bulk exports). Each abstract was split into sentences, the language of each
sentence detected (`lingua`, French or English), and the French and English
parts kept as separate texts; keyword lines and labels such as "Résumé:"
were dropped and HTML entities decoded. Texts of at least 60 words were
kept. 600 texts were drawn at random per year and language (seed
20261212), whatever their university: the mix of universities, degrees
and fields varies by year as in the repositories, which is why they are
covariates. Author names, titles and record identifiers are not included.

The sample is not stratified by university or field, so small cells (a
university in French, a field in a year) are imprecise; this is on purpose,
to show what the method does with them.

## Configuration

`config.json`: baseline 2015–2022, transition 2023, post 2024–2026;
counterfactual per university (`unit`), with degree and field as
covariates; positive control (COVID-19: baseline 2015–2019, post 2021–2023,
exclusions off) and placebo (2015–2017 vs 2018–2019); comparison of PhD and
master's abstracts standardised over fields; sensitivity counterfactual
`level_recent` (2020–2022 level, no trend); exclusions decided a priori
(tool names and pandemic words) with reasons; one lemmatiser fix found
during curation (French *demeure* → *demeurer*).

## Results (Python; R gives the same point estimates)

All files are in `results/python/` and `results/R/`;
`tests/compare.py` checks that every deterministic number agrees.

### Excess vocabulary (`excess_summary.csv`, `excess_list.csv`)

| | Lemmas tested | Main design | Positive control | Placebo |
|---|---|---|---|---|
| English | 4,800 | 25 excess lemmas (20 verbs, adjectives, adverbs) | 1: *pandemic* | 0 |
| French | 4,869 | 15 (10) | 1: *pandémie* | 0 |

Excess lemmas, with the share of abstracts containing them (baseline mean →
2024–2026, %):

* English: *finding* (12.5 → 29.4), *through* (30.0 → 43.4), *reveal*
  (14.8 → 26.3), *particularly* (7.8 → 20.2), *demonstrate* (21.3 → 32.4),
  *across* (8.0 → 21.8), *highlight* (10.1 → 27.0), *address* (11.5 →
  24.4), *remain* (13.4 → 27.1), *enhance* (6.6 → 16.6), *enable* (6.5 →
  15.9), *framework* (10.5 → 21.3), *offer* (9.5 → 20.1), *shape* (5.3 →
  11.1), *underscore* (0.7 → 7.3), *insight* (5.7 → 13.2), *comprehensive*
  (2.7 → 7.2), *employ* (5.0 → 10.3), *traditional* (4.8 → 8.7),
  *additionally* (3.8 → 10.4), *incorporate* (4.2 → 7.7), *complementary*
  (1.6 → 4.3), *align* (1.0 → 4.6), *exceed* (0.9 → 2.6), *underexplored*
  (0.0 → 1.2).
* French: *mettre* (27.3 → 39.2, *mettre en évidence*), *approche* (22.8 →
  35.5), *demeurer* (7.4 → 15.1), *évidence* (7.6 → 16.4), *examiner* (15.1
  → 23.3), *notamment* (13.6 → 26.0), *stratégie* (12.3 → 19.4), *essentiel*
  (8.8 → 17.1), *souligner* (6.3 → 17.7), *voie* (9.1 → 14.3), *intégrer*
  (7.3 → 16.8), *tandis* (6.1 → 13.5), *marquer* (3.6 → 8.5), *nécessité*
  (2.6 → 7.7), *orienter* (2.7 → 5.6).

Rolling counts (`excess_rolling.csv`, each year against the three before
it): zero excess lemmas every year from 2018 to 2023 in both languages;
then 9, 22, 11 (English) and 2, 3, 42 (French) in 2024, 2025, 2026.

Curation. Concordances (`run.py kwic`) were read for the words that were
not plainly style words. *Exceed* ("significantly exceeding the values
previously reported") and *traditional* are style; *demeure* was the verb
*demeurer* left unlemmatised by spaCy (fixed with `lemma_fix`). No other
exclusion was needed beyond the a priori list.

### Share of touched abstracts (`prevalence.csv`)

Markers per fold: 13 and 10 in English, 2 and 5 in French (`markers.csv`).
Presence score (short texts).

| | Bound 2024–2026 [95% CI] | Observed | Counterfactual | Recent level (sensitivity) |
|---|---|---|---|---|
| English | **0.40** [0.33, 0.46] | 0.71 | 0.51 | 0.42 [0.37, 0.47] |
| French | **0.19** [0.13, 0.24] | 0.43 | 0.30 | 0.22 [0.19, 0.26] |

By year (bound, main design):

| Year | 2015–2022 | 2023 | 2024 | 2025 | 2026 |
|---|---|---|---|---|---|
| English | −0.09 to 0.05 | 0.08 | 0.33 | 0.38 | 0.49 |
| French | −0.03 to 0.05 | 0.05 | 0.09 | 0.15 | 0.33 |

The baseline years are near zero, as they should be (the fit is checked
on the data it was fitted on); 2023 is slightly above, consistent with a
transition year.

By field, 2024–2026 (English / French): engineering 0.57 / 0.27, social
sciences 0.49 / 0.24, health 0.43 / 0.20, natural sciences 0.33 / 0.18,
humanities 0.13 / −0.03 (intervals in `prevalence.csv`). By university the
intervals are wide (French cells of 100–550 abstracts): they illustrate
METHOD.md §2.4 on cell sizes.

### PhD versus master's (`compare.csv`)

| | PhD | Master's | Crude gap | Gap standardised over fields |
|---|---|---|---|---|
| English | 0.44 | 0.38 | 0.06 [−0.05, 0.16] | 0.04 [−0.09, 0.14] |
| French | 0.20 | 0.18 | 0.02 [−0.06, 0.10] | 0.00 [−0.07, 0.08] |

No difference is detectable with this sample.

### Validation (`validation.csv`)

| Test | English | French | Expected |
|---|---|---|---|
| Fake break 2018 (forced selection) | −0.24 [−0.50, −0.04] | 0.03 [−0.06, 0.07] | ≤ ~0 |
| Fake break 2019 | −0.03 [−0.13, 0.05] | −0.01 [−0.09, 0.06] | ≤ ~0 |
| Forecast 2020–2022 (trend fitted on 2015–2019) | **0.12 [0.04, 0.20]** | −0.09 [−0.18, −0.02] | ~0 |
| Random markers, 100 draws (median, 95% range) | 0.00 [−0.05, 0.05] | 0.00 [−0.02, 0.05] | far below the real bound |
| Real bound above every random draw | yes | yes | yes |
| Repeated splits, 20 (median, 95% range) | 0.42 [0.36, 0.47] | 0.19 [0.13, 0.28] (19 splits) | close to the main bound |

Reading. The procedure does not manufacture bounds from ordinary drift
(fake breaks, random markers). The forecast test is the one that fails in
English: a linear trend fitted on five years and extrapolated three years
was off by about +0.12. The trend assumption therefore carries an
uncertainty of the order of ten points with samples of this size; the
recent-level counterfactual, which does not extrapolate a trend, gives a
similar bound (0.42), which is reassuring for the main result, but this
uncertainty belongs in any report. The fake break 2018 in English is
strongly negative for the same reason (a three-year trend extrapolated).
In French, one of the 20 random splits selected no marker on one training
fold and gave no bound: with 2 to 5 markers per fold, the French indicator is
close to the limit of what this sample supports.

### Calibration (`calibration.csv`, `calibration/`)

30 English and 30 French abstracts of 2021–2022 were each revised by two
LLMs, Claude Haiku and Claude Sonnet, with the request "Improve the writing
of my thesis abstract" ("Améliore la rédaction du résumé de mon mémoire"),
and scored with the markers and threshold of the fold that does not hold
the source abstract.

| | Originals above threshold | Revisions above threshold (*a*) | Counterfactual *h* | Revisions raising the score |
|---|---|---|---|---|
| English, Haiku | 0.43 | 0.50 [0.33, 0.67] | 0.51 | 23% |
| English, Sonnet | 0.43 | 0.43 [0.27, 0.60] | 0.51 | 27% |
| French, Haiku | 0.27 | 0.23 [0.10, 0.40] | 0.29 | 0% |
| French, Sonnet | 0.27 | 0.30 [0.13, 0.47] | 0.29 | 3% |

These two models barely use the markers: their revisions pass the threshold
no more often than the originals, so *a* is not above *h* and the share
α cannot be estimated from them (`identified` = false). In other words, the
bound in this example counts essentially none of the abstracts revised with
these two models: it reflects tools whose style the markers capture. This
is the limitation of METHOD.md §10 made concrete. A useful calibration needs
revisions by the tools authors actually use (add `revised_<model>.jsonl`
files from other vendors' models and rerun the calibration lines of
`run_example.sh`).

### Annotator sensitivity (`results/R_udpipe/`)

The whole analysis rerun on UDPipe lemmas (`R/annotate.R`) instead of spaCy:
nearly the same excess lists (*finding*, *particularly*, *across*,
*highlight*, *underscore*...), bounds 0.44 [0.38, 0.49] in English and
0.12 [0.06, 0.17] in French (spaCy: 0.40 and 0.19). The French bound rests
on few markers (2 + 5 with spaCy, 1 + 7 with UDPipe), so it moves with
the annotator: use one annotator for a whole study and report which.

## Files

* `data/abstracts.csv.gz`: the input.
* `config.json`: every choice above.
* `calibration/passages.csv`, `calibration/revised_*.jsonl`: originals and
  revisions (texts written by the models named in the file).
* `results/python/`, `results/R/`: outputs of the two implementations;
  `results/R_udpipe/`: the UDPipe rerun.
* `work/` (not versioned): per-text lemma tables written by the annotator.
