#!/usr/bin/env bash
# WS-C end to end, from the repo root in Git Bash. ~25 min on 32 threads, ~4 GB of downloads.
# WSC_DATE=YYYY-MM-DD fixes the date in the result file names.
set -euo pipefail
PY=.venv/Scripts/python.exe
SP1="ERR13828567 ERR13828555 SRR35862876 SRR35862950 SRR35862961 SRR22455143"
bash src/acquire/01_download.sh
$PY src/acquire/02_screen.py $SP1 SRR12108688
$PY src/acquire/03_nucl_recruit.py data/SRR12108688_276365.fa sp2 $SP1
$PY src/acquire/05_core.py
$PY src/acquire/03_nucl_recruit.py data/logan/recruit/core.fa r2 $SP1
$PY src/acquire/06_finalize.py
$PY src/acquire/07_checks.py
rm -rf data/logan/recruit/cand data/logan/final data/logan/checks
