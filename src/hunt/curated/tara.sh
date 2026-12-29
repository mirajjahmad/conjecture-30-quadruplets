#!/bin/bash
# Tara Oceans contigs >= 2.5 kb, one file per region, searched at >= 4 kb as the files arrive (two searches of 4 threads). usage: tara.sh A|B  (two workers)
cd "$(dirname "$0")/../../.." || exit 1; export NSEARCH=1 MINLEN=4000 PYTHONIOENCODING=utf-8; D=data/hunt/curated/big/tara2
A="AON ARC PSW ION SOC"; B="AOS RED MED PON PSE IOS"
for r in ${!1}; do
  until ls $D/TARA_${r}_*.ok >/dev/null 2>&1; do sleep 10; done
  f=$(ls $D/TARA_${r}_*.fa); printf "$(basename $f)\t$f\tnt\n" > data/hunt/curated/meta/tara_$1.lst
  .venv/Scripts/python.exe src/hunt/curated/scan.py tara data/hunt/curated/meta/tara_$1.lst 1 4 >> data/hunt/curated/logs/tara_$1.log 2>&1
done
