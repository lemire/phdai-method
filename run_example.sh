#!/bin/sh
# Reproduce the worked example (example/README.md) in Python and in R, and
# check that both give the same point estimates.  About 10 minutes, plus
# about 5 minutes for the optional UDPipe annotation (set UDPIPE=1).
set -e
cd "$(dirname "$0")"
PY=${PY:-.venv/bin/python}
CFG=example/config.json
DATA=example/data/abstracts.csv.gz

$PY python/annotate.py $CFG $DATA example/work
for lang in python R; do
  if [ $lang = python ]; then RUN="$PY python/run.py"; else RUN="Rscript R/run.R"; fi
  OUT=example/results/$lang
  $RUN excess $CFG example/work $OUT
  $RUN prevalence $CFG example/work $OUT
  $RUN validate $CFG example/work $OUT
done
$PY tests/compare.py example/results/python example/results/R

# calibration: originals and their LLM revisions (example/calibration/)
$PY python/calibration_input.py example/calibration/passages.csv \
  example/calibration/revised_haiku.jsonl example/calibration/revised_sonnet.jsonl \
  example/calibration/calibration.csv
$PY python/annotate.py $CFG example/calibration/calibration.csv example/calibration/work
$PY python/run.py calibrate $CFG example/work example/calibration/work example/results/python
Rscript R/run.R calibrate $CFG example/work example/calibration/work example/results/R

# optional: the whole analysis on UDPipe lemmas (annotator sensitivity)
if [ -n "$UDPIPE" ]; then
  Rscript R/annotate.R $CFG $DATA example/work_udpipe 4
  Rscript R/run.R excess $CFG example/work_udpipe example/results/R_udpipe
  Rscript R/run.R prevalence $CFG example/work_udpipe example/results/R_udpipe
fi
