#!/bin/sh
# Regenerate everything from the repo root (a few hours on 32 threads). Finished IQ-TREE runs are skipped; delete data/tree/run to redo them.
export PYTHONIOENCODING=utf-8 PYTHONPATH=src
PY=.venv/Scripts/python.exe
[ "$1" = "trees" ] || { $PY src/tree/01_pieces.py && $PY src/tree/02_align.py || exit 1; }
$PY src/tree/03_trees.py && $PY src/tree/03b_extra.py && $PY src/tree/04_tests.py && $PY src/tree/05_figure.py && $PY src/tree/06_summary.py && $PY src/tree/07_tables.py
$PY src/tree/08_merged.py  # merged relative A; needs the runs above
