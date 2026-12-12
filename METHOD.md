# Measuring the imprint of language models on a collection of texts

This document describes a method to measure how much a collection of dated
texts was written or revised with large language models (LLMs) after their
public release. It applies to any collection with a date on every text:
theses, article abstracts, grant applications, course essays, reports,
press releases. It needs no LLM detector and no labelled data: it compares
the vocabulary of the texts after the release with what the vocabulary would
have been without it, extrapolated from the years before.

The method produces two kinds of results:

1. **Excess vocabulary.** The words whose use rose after the release far
   beyond their earlier trend (Kobak et al., 2025). This list is the
   signature of the change and the raw material of what follows.
2. **A lower bound on the share of texts touched by an LLM**, overall and by
   year, group, unit or field, with confidence intervals. "Touched" means
   written or revised with an LLM enough to leave a lexical trace. It is a
   bound on a share: never a verdict on any single text.

Every step is implemented twice, in Python (`python/`) and in R (`R/`), with
identical point estimates. `AGENT.md` gives the commands in order; this
document gives the reasons. Section numbers are referred to from the code.

Contents:

1. Principle
2. Study design (question, periods, units and groups, sampling, precision)
3. Data preparation (texts, languages, lemmas)
4. Excess vocabulary
5. Lemma selection and curation
6. Lower bound on the share of touched texts
7. Comparing groups
8. Validation
9. Reporting
10. Limitations
11. Project steps
12. Decisions to settle before starting
13. Parameters and defaults
14. References

---

## 1. Principle

LLMs favour some words. After ChatGPT's release (30 November 2022), words
such as *delve*, *underscore*, *intricate*, *pivotal*, *showcase* in
English, *souligner*, *notamment*, *essentiel*, *approfondi* in French, rose
in scientific prose far faster than anything seen before (Kobak et al., 2025;
Liang et al., 2025). A text revised by an LLM is more likely to contain them.

Let *I* be any indicator of "this text looks LLM-like" (for instance: it
contains several of those words). Suppose a share *α* of the texts of a
period were touched by an LLM and the others behave as they would have
without LLMs. If untouched texts trigger *I* with probability *h* (the
**counterfactual rate**, extrapolated from the years before the release) and
touched texts with probability *a* ≤ 1, then

    E[I] = (1 − α) h + α a ≤ (1 − α) h + α,     so     α ≥ (E[I] − h) / (1 − h).

The right-hand side is the **lower bound**. It holds whatever the indicator,
as long as *h* is right; it is tight when touched texts almost always
trigger *I* (*a* near 1) and untouched ones rarely do (*h* small). Most of
the method is about making *I* sharp without letting the selection of the
words inflate the bound (cross-fitting, section 6), estimating *h* well
(section 6.5), and checking both (section 8). Calibration (section 8.8)
estimates *a*, which turns the bound into an estimate of *α* under stated
assumptions.

What the method sees: words kept in the final text. What it does not see:
LLM use for searching, summarising, translating into a language the text is
not in, planning, coding, or text that was revised so heavily by the author
afterwards that the words are gone.

---

## 2. Study design

Write these decisions down (in the config file and in the report) before
looking at any result after the break.

### 2.1 Question and hypotheses

State the question as a comparison of shares, for instance "What share of
the master's and doctoral abstracts deposited in 2024–2026 bear the imprint
of an LLM, and does it differ between fields?". For group comparisons
(section 7), state the null hypothesis (no difference between groups once
each is compared with its own past, at equal composition) and whether a
direction is predicted. When plausible arguments point both ways, say so
and do not predict a direction.

### 2.2 Text units and text types

A **text** is the unit that gets a date and an indicator: an abstract, an
acknowledgement section, the body of a thesis, a press release. Analyse
different kinds of text separately (**text types**: abstract, body,
acknowledgements...), and each language separately: the excess words of
French abstracts are not those of English bodies. A document with an English
and a French abstract contributes two texts. Choose text types by what LLMs
would plausibly touch and by length: very short texts (under about 50
words) carry too few markers.

Exclude from a text what its author did not write: quotations, block
quotes, references, tables, code, formulas, appendices of data, forms
filled from templates.

### 2.3 Periods

* **Break**: the public release of the tool whose effect is measured
  (ChatGPT: 30 November 2022).
* **Baseline**: the years before the break used to estimate the trend of
  every word. Use at least six years, ideally eight or more, so that a
  linear trend can be told from noise. Avoid baseline years that are known
  to be abnormal for the texts (a change of template, of file format, of
  submission system) or model the change (section 4.5).
* **Transition**: years excluded from both periods because their texts were
  mostly written before the break although dated after it. The lag between
  writing and the date on the text matters: an abstract submitted to a
  journal is written weeks before; a thesis is written over months or years
  and deposited months after its defence. For theses dated by deposit, 2023
  is a transition year.
* **Post**: the years whose share of touched texts is measured.
* **Time step**: the year is the default. A finer step (month, term) is
  possible only if every step has enough texts and the dates are reliable;
  seasonal effects (texts deposited in some months differ) can be added as
  covariates (section 6.5).

The last year is often incomplete: report it, but say so, and make sure
that the texts available early in a year are not systematically different
(e.g. fast deposits).

### 2.4 Units, groups, strata and sampling

* **Unit**: a source with its own history (a university, a journal, a
  department). The counterfactual is fitted separately per unit (option
  `unit`), so that each unit is compared with its own past.
* **Covariates**: variables whose levels differ in their baseline rate of
  the indicator (field, degree, text length class). They enter the
  counterfactual as fixed effects (option `covariates`), so that a shift in
  the mix of fields after the break is not read as an LLM effect.
* **Groups**: the categories compared in section 7 (e.g. prestige groups,
  degree, gender of the author when it can be inferred ethically). A group
  comparison is meaningful only if markers and thresholds are common to the
  groups (section 6) and composition is equalised (section 7).

**Sampling.** If the collection is too large to process, draw a random
sample stratified by the cells that will be reported (unit × field, for
instance), with as many texts before as after the break in each cell (e.g.
half from the baseline, half from the post period). Draw from the full list
of eligible records (the **sampling frame**), not from what is easiest to
fetch. When a cell has fewer texts than the target, take them all and
report it. Record the inclusion probability of each text if the cells are
not sampled proportionally, and weight the pooled estimates accordingly, or
report by cell only.

**Access bias.** If only part of a unit's texts are available (embargoes,
optional open-access deposit, restricted full text), measure the share
available per unit and year; a change in that share around the break is a
threat to the comparison. Exclude units with low availability (e.g. under
60%) or report them separately.

**Precision before collecting.** The half-width of the 95% interval of a
bound for one group is approximately

    1.96 · sqrt( Var(ĥ) + p(1 − p)/n_post ) / (1 − h),     p = h + b(1 − h),

where *b* is the true bound, *h* the counterfactual rate, *n_post* the
number of post texts, and Var(ĥ) = h(1 − h)·x₀ᵀ(XᵀX)⁻¹x₀ the variance of a
linear trend fitted on the baseline texts and extrapolated to the mean post
time. `run.py plan` / `run.R plan` computes it (counts per year for the
group, both folds together). With *h* = 0.5 and *b* = 0.5:

| Texts per year, baseline (8 years) | Texts per year, post (3 years) | Half-width |
|---|---|---|
| 6 | 17 | ±0.88 |
| 25 | 50 | ±0.44 |
| 50 | 100 | ±0.31 |
| 100 | 200 | ±0.22 |
| 300 | 600 | ±0.13 |
| 600 | 600 | ±0.09 |

The formula ignores covariates and is conservative: in the example (600
abstracts per year and language) it gives ±0.095 where the bootstrap gives
about ±0.065. A cell with a few dozen texts per period gives a bound
too imprecise to interpret alone: report such cells only within pooled or
standardised estimates (section 7). Choose sample sizes so that every
estimate that will be interpreted has a half-width under about ±0.10.

### 2.5 Ethics and data handling

The texts and the per-text indicators are personal data when the authors
are identifiable. Keep the per-text tables on the analysis machine; publish
only aggregates, the list of documents (if their metadata are public) and
the lemma lists. Respect the terms of use of the sources: harvest through
official interfaces (OAI-PMH, bulk exports), at most a few requests per
second, with an honest user agent, never circumventing a refusal. Do not use
the texts to train models.

---

## 3. Data preparation

### 3.1 Texts

1. **Extraction.** Get the text from the best available source (structured
   metadata, then born-digital PDF text layer; OCR only if unavoidable).
   Flag and exclude scanned documents whose text layer is unusable and
   garbled extractions (high share of non-words).
2. **Segmentation.** Split documents into text types (section 2.2) and
   remove what the author did not write.
3. **Language.** Detect the language of each paragraph or sentence (e.g.
   `lingua`), not of the document: a French thesis may contain English
   articles and an English abstract. A text = the paragraphs of one text
   type in one language.
4. **Clean-up.** Undo HTML entities (`&apos;`), normalise apostrophes,
   join words split at line ends when the joined form is a word, drop
   one-word stamps added by software ("Internal", "Confidential"), drop the
   keyword line of an abstract if its format changed over time.
5. **Minimum length** per text type (`min_words`): texts shorter than this
   are not analysed. 50–80 words for abstracts, 50 for acknowledgements,
   2,000 for bodies.

The input of the method is a CSV file with one row per text: id, time,
language, text type (optional), text, and any unit or covariate columns.

### 3.2 Tokens and lemmas

Each text is tokenised, tagged and lemmatised (`annotate.py` with spaCy, or
`annotate.R` with UDPipe; use one annotator for the whole corpus). A token
counts as a **word** if:

* its part of speech is not punctuation, symbol, number or "other";
* it is made of letters, with internal apostrophes or hyphens allowed
  (Latin script; extend the class for other scripts);
* it is not an acronym or unit of at most four characters with a capital
  after the first (CER, kJ);
* its lemma, lower-cased, with ’ replaced by ', and French elided forms
  mapped to the full word (l' → le, qu' → que), is still a word, and a
  single letter only if it is a real word (à, a, y, ô, i, o).

Proper nouns are counted in the length of the text (`n_words`) but not as
lemmas. A lemma tagged as a proper noun in more than half of its
occurrences in the corpus (`names_share`) is treated as a name everywhere
("Li" in "Li et al."). Lemmatiser errors found during curation are fixed by
a per-language map (`lemma_fix`, e.g. French *demeure* → *demeurer*: spaCy
leaves the verb form as its own lemma).

Outputs: `docs.csv` (one row per text, with `n_words` and the fold
`half`), `incidence.csv.gz` (text, lemma, occurrences), `lemma_pos.csv`
(part-of-speech counts of each lemma) and `lemma_forms.csv` (surface forms,
for concordances).

**Folds.** Every text gets a fold, 0 or 1, independent of its content: the
parity of the first byte of the MD5 digest of its id, or a `half` column
supplied in the input (e.g. the parity of a repository record number). Every
text must be in fold 0 or 1: any other or missing value is refused. If a
document contributes several texts (abstract and body), give them the same
fold (a `half` column computed from the document id, not the text id), so that
no document is used both to choose markers and to measure them.

---

## 4. Excess vocabulary

### 4.1 Document frequency

For a text type, a lemma *w* and a time *t*, the **document frequency**
*p_t(w)* is the share of texts of time *t* that contain *w* at least once.
Presence rather than counts: a word repeated by one author should not
weigh more than a word used once by many. Lemmas found in fewer than
`min_docs` = 20 texts over all years are not tested.

### 4.2 Counterfactual and test

For each lemma, a straight line is fitted to the baseline frequencies by
weighted least squares (weight: number of texts in the year) and
extrapolated to the text-weighted mean time of the post period, giving the
expected frequency *q*. The observed post frequency is *p* (all post texts
pooled). The variance is binomial, inflated by an overdispersion factor φ ≥ 1
estimated per lemma from the baseline residuals (χ²/df, floored at 1), which
absorbs year-to-year swings larger than sampling noise:

    Var(q̂) = φ · v · x₀ᵀ (Xᵀ W X)⁻¹ x₀,    v = max(p̄(1 − p̄), 1/N_base)
    Var(p̂) = φ · max(p(1 − p), 1/N_post) / N_post
    z = (p − q) / sqrt(Var(p̂) + Var(q̂)),   two-sided normal p-value.

The p-values of all lemmas tested are adjusted by Benjamini–Hochberg
(q-value). Kobak et al. (2025) extrapolate from the two years before each
target year; with yearly samples one to three orders of magnitude smaller
than PubMed, the whole baseline is needed to estimate a trend.

### 4.3 Excess lemmas

A lemma is an **excess lemma** if q-value < 0.01, excess ratio *r = p/q* ≥
1.25 and excess gap *δ = p − q* ≥ 0.005 (half a percentage point). The ratio
catches rare words that multiply (*underscore*: ×9); the gap catches common
words that rise by a few points (*across*, *notamment*); the q-value keeps
the false discovery rate at 1%.

### 4.4 Designs

The same test is run with other periods, each with a role:

| Design | Baseline | Post | Expectation |
|---|---|---|---|
| `main` | all pre-break years | post years | excess lemmas, mostly style words |
| positive control | years before a known event | years when it shows in the texts | the event's own words (e.g. *pandemic*) and few others |
| placebo | early baseline years | later baseline years | no excess lemma |
| rolling (`excess_rolling.csv`) | the 3 years before each year | that year | about zero before the break, a jump after |

**Positive control.** It shows that the test detects a real, dated change in
this collection, and how late it shows (the lag between an event and the
texts). For COVID-19 (March 2020), thesis abstracts show *pandemic* only
from 2021. Run it with the topical exclusions off (`"exclusions": false`),
since the event's words are excluded from the main analysis.

**Placebo.** Two periods before the break: any excess lemma here is a false
discovery, a drift the linear trend misses, or a change of format. Zero (or
a handful compatible with a 1% false discovery rate) is expected.

**Rolling counts.** For each year, the number of excess lemmas against the
three years before it (no trend). It dates the change: in the example, zero
in every year to 2023, then 9, 22 and 11 in English and 2, 3 and 42 in
French in 2024–2026.

### 4.5 Changes of format

If the texts changed in another way at a known date (scanned documents
replaced by born-digital ones, a new template, a new submission system), the
trend can be broken by that change. Two remedies, both available as designs
or sensitivity analyses: a **step** (a level shift from the date of the
change, `"step": 2020`), or a **recent level** (the counterfactual is the
mean of the last few baseline years after the change, `"trend": false`).
Report the main result with both.

---

## 5. Lemma selection and curation

The excess list mixes four kinds of lemmas. Only the first measures how
texts are written; the others must be removed before the bound is computed.

1. **Style words**: verbs, adjectives, adverbs, connectives and abstract
   nouns favoured by LLMs (*underscore*, *highlight*, *comprehensive*,
   *particularly*, *across*, *notamment*, *souligner*, *essentiel*). Keep.
2. **Topical words**: their rise reflects what the texts are about, not how
   they are written: the tools themselves (*ChatGPT*, *AI*, *generative*,
   *LLM*), contemporaneous events (*pandemic*, *lockdown*, *telework*), new
   subjects of research (*cybersecurity*, *decarbonisation*). Exclude
   (`exclude_lemmas`), in every language.
3. **Social or editorial trends** unrelated to LLMs: inclusive writing
   (French *iel*, *celleux*), a spelling reform, a change in the
   institutional template (e.g. *keywords* line added), a new mandatory
   statement (land acknowledgement, data availability). Exclude.
4. **Artifacts**: lemmatiser errors (fix with `lemma_fix` when the right
   lemma exists, exclude otherwise), fragments of words split at line ends,
   names tagged as common nouns, OCR debris. Fix or exclude.

**Procedure.**

1. Run the excess test (`excess`) and read `excess_list.csv`, the main
   design's excess lemmas sorted by gap, with their part of speech.
2. For every lemma that is not obviously a style word, read concordance
   lines before and after the break (`kwic`): is it used in the same sense
   and context? *Exceed* ("significantly exceeding the values reported")
   is style; *pandemic* is topic; *demeure* used as a verb is a lemmatiser
   error for *demeurer*.
3. Add the decision to the config: the lemma in `exclude_lemmas` (or
   `lemma_fix`) and the reason in `_exclusion_reasons`, by category.
4. Rerun until the list contains only style words, or words whose category
   is genuinely uncertain (keep those, and report them).

**Handwritten lists.** Two kinds of lists are written by hand, in the
config or in text files next to it:

* **Exclusion lists** (`exclude_lemmas`): words removed from every test,
  such as the tool names and the vocabulary of events (*chatgpt*, *ia*,
  *pandémie*, *confinement*). Keys: `*` (all text types and languages), a
  language (`fr`), a text type (`abstract`) or both (`abstract/fr`). Values:
  a JSON list of lemmas or the name of a `.txt` file. Write the reason of
  every entry in `_exclusion_reasons` (or as a `#` comment in the file).
* **Marker lists** (`markers.lists`, same keys): words fixed in advance to
  serve as markers in section 6, for instance the words reported by earlier
  studies (Kobak et al., 2025; Liang et al., 2025) or found in another
  corpus. Values: a list of lemmas (weight 1), a `{lemma: weight}` object,
  or a `.txt` file.

A `.txt` list has one lemma per line, optionally followed by a weight
(default 1); `#` starts a comment:

    # markers decided before the analysis, from Kobak et al. (2025)
    delve       2
    underscore  2
    intricate
    pivotal
    showcase

Entries must be **lemmas as the annotator produces them** (lower case,
*underscore* not *underscores*, French *souligner* not *souligne*): a surface
form never matches. `excess` writes `list_coverage.csv`, which says for every
listed marker whether it was excluded, tested (found in at least `min_docs`
texts) and excess in the main design; check it before using a list. Write
the list before looking at the post period, and report it in full.

**Guarding against researcher degrees of freedom.** Exclusions remove a word
because of what it is, never because of its effect on the bound. Decide by
category, apply the same rule in every language and text type, and decide
before computing the bound (or on the training fold only). Report the full
exclusion list with reasons, and a sensitivity analysis without the
optional exclusions (categories 2–3 beyond the tool names). Never remove a
style word because it is "too strong".

**Parts of speech.** A lemma's part of speech is its most frequent tag in
the corpus. `n_excess_style` counts excess verbs, adjectives and adverbs;
the share of style words among the excess lemmas is itself a result
(LLM-driven change is mostly in style words; topical change is mostly in
nouns). The markers of section 6 can be restricted to style parts of speech
(`markers.style_only`) as a robustness check.

---

## 6. Lower bound on the share of touched texts

### 6.1 Cross-fitting

If the markers and the threshold were chosen on the same texts as the bound
is measured on, chance rises would be selected and the bound inflated. The
texts are split into two folds (section 3.2):

1. on fold A, select the markers (6.2) and the threshold (6.4);
2. on fold B, compute the indicator with them and the counterfactual (6.5);
3. swap the folds, and pool the two held-out folds: every text is measured
   exactly once, by markers and a threshold chosen without it. If either
   training fold yields no marker or no admissible threshold (6.4), no bound
   is computed for that text type (a warning says why): a bound on half the
   texts would not be the bound of the collection.

When groups are compared (section 7), markers and thresholds are common to
all groups (one selection on the pooled training fold); otherwise a
difference between groups could come from different indicators.

### 6.2 Markers

Markers are the excess lemmas of the main design on the training fold, at
looser thresholds than the excess lists (more words, a sharper indicator):
q-value < 0.05, ratio ≥ 1.2, gap ≥ 0.002, any part of speech except proper
nouns, numbers, symbols and "other", minus the exclusions of section 5.
Each marker gets the weight log(min(r, 10)): a word that multiplies by five
counts more than one that rises by 20%; the cap keeps a rare word from
dominating.

`markers.source` chooses where markers come from: `selected` (default, as
above), `list` (the handwritten marker list of section 5, identical in both
folds, with its own weights), or `union` (both; a word in both gets the
larger weight). A handwritten list is not selected on the data, so it cannot
inflate the bound through selection; the threshold is still chosen on the
training fold. It is the natural choice to compare collections or periods
with one fixed instrument, or to replicate a published list; the selected
markers are usually sharper for one collection. With weights of 1 and the
presence score, the score is the number of distinct listed words in the
text. Option `pool_types`: the markers of all text types of a language
are pooled (largest weight), so that short texts borrow the power of long
ones.

### 6.3 Score

* **Presence** (short texts, median under 1,000 words): the sum of the
  weights of the markers present.
* **Density** (long texts): weighted marker occurrences per 10,000 words.

### 6.4 Threshold

The indicator is *I* = 1 if the score exceeds a threshold *c*. Candidates:
0 and the 50th, 60th, 70th, 80th, 85th, 90th, 93rd, 95th, 97th, 98th and
99th percentiles of the baseline scores of the training fold. A candidate is
admissible if between 0% and 50% of the baseline texts exceed it (when *h* is
close to 1 the division by 1 − *h* amplifies noise, and markers selected on
the training fold make low thresholds look better there than on held-out
texts). A candidate that no baseline text exceeds (0%) is admissible. If no
candidate is admissible, there is no threshold and no bound (6.1). Among
admissible candidates, choose the one that maximises the
one-sided 95% lower confidence limit of the pooled post bound on the training
fold (bound − 1.645 × its approximate standard error), so that the choice
favours precise as well as large bounds.

### 6.5 Counterfactual rate

On the held-out fold, a linear probability model is fitted on the baseline
texts:

    P(I = 1) = β₀ + β₁ (t − t̄_base) + Σ γ_k · covariate dummies,

separately for each fold and each unit (a unit with fewer than 10 baseline
texts in a fold gets no estimate and is left out of every bound). The
fitted value, clipped to [0, 0.999], is the counterfactual *h* of each text,
baseline or post. Dummies absent from the baseline get no effect, and
dummies collinear with earlier columns in the baseline are dropped
(left-to-right rank rule, identical in R and Python). Covariates make each
subgroup compare with its own pre-break level; units each get their own
level and trend.

### 6.6 Bound and periods

For any set *S* of held-out texts,

    bound(S) = (Σ_{i∈S} I_i − Σ_{i∈S} h_i) / Σ_{i∈S} (1 − h_i).

It is computed for the pooled post period, each year (baseline years
included: they should be near zero, a direct check of the fit), each level
of each covariate in the post period, each unit, and each unit × year with
enough texts (`periods.min_docs` = 30, `min_docs_year` = 15).

### 6.7 Confidence intervals

Bootstrap (400 replicates): texts are resampled with replacement within
(unit, year, fold), the counterfactual is refitted in every replicate, and
the bound recomputed for every period; the interval is the 2.5th–97.5th
percentile. Markers and thresholds stay fixed in the bootstrap; the
variation due to the split itself is measured by repeated splits (8.6).

### 6.8 Interpretation

The bound is the share of texts that *must* have been touched for the
indicator to be as frequent as it is, if untouched texts follow the
pre-break trend. The true share is larger whenever touched texts can fail
to trigger the indicator (*a* < 1). It is a statement about a population of
texts, not about any text: a text above the threshold may be untouched (a
share *h* of untouched texts are), and a text below it may be touched.

---

## 7. Comparing groups

To compare groups (option `compare`: a column, two levels, an optional
stratum column):

1. Use the indicator of section 6 (common markers and thresholds).
2. Add the group (and the stratum) to the counterfactual's covariates, so
   that each group is compared with its own pre-break level.
3. Compute the bound for each group in the post period, by year, and within
   each stratum.
4. **Crude gap**: bound(A) − bound(B).
5. **Standardised gap**: the mean over strata of the within-stratum gaps,
   weighted by the number of post texts in the stratum, over strata with at
   least `min_cell` (20) post texts in each group. This removes differences
   of composition (e.g. one group has more engineering theses, and
   engineering is more touched).
6. Bootstrap both gaps as in 6.7.

Report the gap with its interval and say whether it excludes zero; do not
interpret individual strata with small cells. Groups that differ in other
ways (share of authors writing in a second language, access to paid models,
local policies) are compared descriptively: the method measures a
difference, not its cause. Calibration (8.8) by group checks that the
indicator responds equally to LLM revision in both groups' kinds of text.

---

## 8. Validation

Every step can fail silently. These checks are part of the method, not
optional extras. Expected results and what to do when a check fails:

| # | Check | Command | Pass | If it fails |
|---|---|---|---|---|
| 8.1 | Positive control | `excess` | the event's words are found, few others | the test lacks power, or the lag is wrong: adjust periods or sample size |
| 8.2 | Placebo design | `excess` | ~0 excess lemmas | drift or format change in the baseline: find it (rolling counts), model it (4.5) |
| 8.3 | Rolling counts | `excess` | ~0 before the break | same |
| 8.4 | Fake breaks with forced selection | `validate` | bound ≤ ~0 | the procedure manufactures bounds: check cross-fitting, folds, thresholds |
| 8.5 | Forecast | `validate` | bound ~0 on held-out baseline years | the linear trend is fragile: report the sensitivity counterfactuals (8.7) |
| 8.6 | Random markers; repeated splits | `validate` | real bound far above random ones; split spread small | weak signal; the split matters: report the spread |
| 8.7 | Sensitivity counterfactuals | `prevalence` | bound similar with a recent level / a step | report both; do not choose the larger |
| 8.8 | Calibration with LLM revisions | `calibrate` | revised texts pass the threshold more often than originals | the indicator is blind to some tools: report by model |
| 8.9 | R and Python agree | `tests/compare.py` | identical point estimates | a bug in one implementation |
| 8.10 | Numbers in the report | by hand | every number traced to an output file | fix the text |

### 8.4 Fake breaks with forced selection

The whole procedure (selection on one fold, threshold, held-out bound) is
rerun with a fictitious break inside the baseline (e.g. baseline 2015–2017,
post 2018–2019). With a fictitious break the regular selection finds too
few markers to compute anything, which proves little; so the selection is
*forced*: as many lemmas as the main design selects in that fold, the most
significant rises whatever their q-value, with the same weights. This is the
most a fishing expedition could extract from ordinary drift. The held-out
bound should be about zero or negative. A negative bound means the
extrapolated trend overshoots, which happens with short baselines.

### 8.5 Forecast

The main markers and thresholds, unchanged, with the counterfactual fitted
on the early baseline years only (e.g. 2015–2019) and extrapolated to the
later baseline years (2020–2022), before the break. The bound should be
about zero: this tests the main assumption, that the pre-break trend
extrapolates. (The markers were selected against the whole baseline, so the
test years are not fully independent of them.) In the example, it gave
+0.12 [0.04, 0.20] for English abstracts: the linear trend can be off by
about ten points over three years, which is why the main result is reported
with a recent-level counterfactual too (8.7), which gave 0.42 against 0.40.

### 8.6 Random markers and repeated splits

**Random markers**: every marker is replaced by a random lemma of the same
text type with about the same baseline document frequency (same twentieth
of the distribution), weights unchanged, the threshold chosen anew; 100
draws. The random bounds show how much "excess" any vocabulary of that size
shows; the real bound should be far above all of them (`share_above_real`
= 0).

**Repeated splits**: the whole procedure is rerun on 20 (or more) random
splits of the whole corpus into folds (every text type follows the same
split). The spread of the pooled bound across splits is the uncertainty the
bootstrap leaves out; report its median and 95% range beside the main
result, and the number of splits that gave a bound (`n`): a split in which
a training fold yields no marker gives none (6.1), and many such splits mean
the signal is too weak to rely on.

### 8.7 Sensitivity counterfactuals

`sensitivity` lists other counterfactuals applied to the same indicators:
a recent level without trend (`{"fit": [2020, 2021, 2022], "trend":
false}`), a step, a shorter baseline. Report them all.

### 8.8 Calibration

The bound assumes touched texts trigger the indicator (*a* = 1). Calibration
estimates *a*:

1. Sample 30 or more pre-break texts (or passages of 250–450 words from
   long texts) per language, from the last baseline years, spread over units
   and fields.
2. Have each revised by several LLMs (different companies, current models),
   with requests an author would plausibly send ("Improve the writing of my
   thesis abstract", "Correct the English", "Make this more academic").
   Keep the prompts and model names.
3. Score originals and revisions with the markers and threshold of the fold
   that does not hold the source text (`calibration_input`, `annotate`,
   `calibrate`).
4. For whole short texts (presence score): *a* = share of revisions above
   the threshold; compare with the share of originals above it. For
   passages of long texts (density score): the mean score shift Δ of a
   revision is added to the scores of real baseline texts, fully (*f* = 1)
   or for a fraction *f* of their prose (1/2, 1/4), and *a(f)* is the share
   of them that then pass the threshold.
5. The share of touched texts is then estimated as α = (E[I] − h)/(a − h),
   with a bootstrap over passages. This estimate assumes that the revisions
   resemble real use; report it beside the bound, by model, never instead
   of it.

Calibration also reveals tools the indicator barely sees: a model whose
revisions rarely pass the threshold contributes little to the bound, so a
low bound may reflect the tools used rather than less use.

---

## 9. Reporting

* Report the bound as "at least X% of texts", with its interval, the
  counterfactual rate *h* and the observed rate, never as "X% of texts were
  written by AI".
* Never publish a score, an indicator value or a verdict for an individual
  text, author or identifiable small group. Publish aggregates, the lemma
  lists (excess lemmas, markers, exclusions with reasons), the list of
  documents if their metadata are public, and the config.
* Report every validation result (section 8), including those that are not
  flattering, and every sensitivity analysis.
* Report the numbers of texts per year, unit and group, and the exclusions
  (scanned, too short, wrong language).
* Give the version of the lemmatiser models and of the code.
* Trace every number in the text to an output file (generate the tables
  and number macros from the outputs rather than typing them).

---

## 10. Limitations

* **Lower bound.** Touched texts that do not use the markers are not counted.
  The bound depends on the tools: in the example's calibration, abstracts
  revised by two Claude models passed the threshold no more often than the
  originals, so the bound counts almost none of them. A lower bound in one
  group may mean other tools rather than less use.
* **Counterfactual.** Everything rests on the extrapolated trend. Forecast
  tests and sensitivity counterfactuals measure how much it matters; they
  cannot rule out a coincident change in writing norms.
* **Diffusion of style.** Authors may adopt LLM-favoured words from reading
  LLM-touched texts, without using an LLM. The bound counts them. This
  contamination grows with time.
* **Composition.** Covariates absorb measured composition changes; unmeasured
  ones (more authors writing in a second language) are not absorbed.
* **Access.** Texts available may not be a random subset of texts written
  (embargoes, optional deposit).
* **Lag.** For long texts the date is late relative to the writing: early
  post years mix texts written before and after the break.
* **Unseen uses.** Search, summarising, planning and translation leave no
  lexical trace.
* **Short texts.** Few markers per text: indicators are noisy, bounds are
  smaller and less precise than with long texts.

---

## 11. Project steps

1. **Inventory of sources**: access (API, OAI-PMH, export), share of texts
   available in full, counts per year, presence of the needed metadata
   (date, field, degree), terms of use. Drop or replace sources with poor
   availability.
2. **Design** (section 2), written in the config: periods, units,
   covariates, groups, sample sizes from the precision table.
3. **Collection**: metadata first (the sampling frame), then sampling, then
   texts; politely, resumably, with checksums.
4. **Preparation** (section 3) and its quality checks: share of texts
   excluded, language detection, text length by year (a jump in length is a
   format change).
5. **Excess vocabulary and curation** (sections 4–5), with the controls.
6. **Bound, comparisons, validation** (sections 6–8).
7. **Calibration** (8.8).
8. **Report** (section 9), with a second person (or agent) checking every
   number against the outputs.

Compute: annotation is the only heavy step (spaCy `md` models: about 50,000
words per second on 4 cores; 5 million words take 2 minutes, 500 million
words a few hours on a server). The analysis of 15,000 texts takes
seconds; validation a few minutes.

---

## 12. Decisions to settle before starting

* Which text types (abstract, body, acknowledgements) and languages?
* Which date: writing, submission, defence, deposit? Which transition years?
* Which units, and how are fields classified (publish the mapping)?
* Which covariates and which group comparisons, with which null hypothesis?
* Sampling: whole collection or stratified sample; cell sizes from the
  precision table.
* Which exclusions are decided a priori (tool names, known events)?
* Which LLMs and prompts for calibration?
* Who checks the numbers, and where do the texts stay?

---

## 13. Parameters and defaults

All parameters live in a JSON config; `defaults.json` holds the defaults,
shared by R and Python. Keys starting with `_` are comments.

| Key | Default | Role (section) |
|---|---|---|
| `columns` | id, year, text, lang, type | input column names (3.1) |
| `spacy_models`, `udpipe_models` | `md` spaCy models; UDPipe EWT/GSD | annotators (3.2) |
| `lemma_fix` | {} | per-language lemma corrections (3.2, 5) |
| `min_words` | 50 | minimum text length, per type/language (3.1) |
| `baseline`, `transition`, `post` | required | periods (2.3) |
| `unit` | none | separate counterfactual per unit (2.4, 6.5) |
| `covariates` | [] | fixed effects in the counterfactual, reported breakdowns (6.5) |
| `exclude_lemmas` | {} | exclusions: lists or `.txt` files, keys `*`, language, type (5) |
| `names_share` | 0.5 | share of proper-noun tags that makes a lemma a name (3.2) |
| `excess` | q < 0.01, r ≥ 1.25, δ ≥ 0.005, ≥ 20 texts | excess lemmas (4.3) |
| `designs` | {} | controls: baseline, post, `trend`, `step`, `exclusions` (4.4) |
| `rolling.window` | 3 | rolling counts (4.4) |
| `markers` | q < 0.05, r ≥ 1.2, δ ≥ 0.002, weight cap 10 | markers (6.2) |
| `markers.source`, `markers.lists` | `selected`, {} | handwritten marker lists (5, 6.2) |
| `score` | auto (presence under 1,000 words) | score (6.3) |
| `threshold` | percentiles 50–99, ≤ 50% of baseline, z = 1.645 | threshold (6.4) |
| `min_unit_baseline` | 10 | baseline texts per unit and fold (6.5) |
| `periods` | 30 texts (15 per unit-year) | reported subsets (6.6) |
| `sensitivity` | [] | other counterfactuals (8.7) |
| `compare` | none | group comparison (7) |
| `bootstrap`, `seed` | 400, 20261212 | intervals (6.7) |
| `validation` | fake breaks, forecast, 100 random draws, 20 splits | section 8 |
| `calibration` | reference years, fractions 1, ½, ¼, 2,000 replicates | 8.8 |

---

## 14. References

* Kobak, D., González-Márquez, R., Horvát, E.-Á. and Lause, J. (2025).
  Delving into LLM-assisted writing in biomedical publications through
  excess vocabulary. *Science Advances*, 11(27), eadt3813.
  https://doi.org/10.1126/sciadv.adt3813
* Liang, W. et al. (2025). Quantifying large language model usage in
  scientific papers. *Nature Human Behaviour*, 9, 2599–2609.
  https://doi.org/10.1038/s41562-025-02273-8
* Benjamini, Y. and Hochberg, Y. (1995). Controlling the false discovery
  rate: a practical and powerful approach to multiple testing. *Journal of
  the Royal Statistical Society B*, 57(1), 289–300.
* Chernozhukov, V. et al. (2018). Double/debiased machine learning for
  treatment and structural parameters. *The Econometrics Journal*, 21(1),
  C1–C68 (cross-fitting).
* Manski, C. F. (2003). *Partial Identification of Probability
  Distributions*. Springer (bounds under weak assumptions).
