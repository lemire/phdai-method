# Excess vocabulary and the share of texts touched by language models

A method to measure how much a dated collection of texts (theses, article
abstracts, essays, reports...) was written or revised with large language
models after their release, without an AI detector:

1. **excess vocabulary**: words whose use rose far beyond their pre-release
   trend, tested lemma by lemma with a false discovery rate;
2. **a cross-fitted lower bound** on the share of texts that bear the
   imprint of a language model, by year, unit, field or group, with
   bootstrap intervals, group comparisons at equal composition;
3. **validation**: positive and negative controls, fake release dates,
   forecasts of held-out pre-release years, random markers, repeated
   splits, sensitivity counterfactuals, and calibration with texts revised
   by language models.

* [`METHOD.md`](METHOD.md): the method in full (design, sampling and
  precision, preparation, lemma selection and curation, tests, bound,
  comparisons, validation, reporting, limitations, project steps).
* [`AGENT.md`](AGENT.md): how to apply it, step by step (written for AI
  agents; humans may find it useful too).
* [`example/`](example/README.md): a worked example on 14,400 thesis
  abstracts in English and French, 2015–2026, with every output.
* `python/` and `R/`: two implementations with identical point estimates
  (`tests/compare.py`).

Quick start (Python):

    uv venv .venv && uv pip install -p .venv -r python/requirements.txt
    .venv/bin/python -m spacy download en_core_web_md
    .venv/bin/python -m spacy download fr_core_news_md
    ./run_example.sh

The method builds on Kobak et al. (2025), *Delving into LLM-assisted writing
in biomedical publications through excess vocabulary*, Science Advances 11,
eadt3813.
