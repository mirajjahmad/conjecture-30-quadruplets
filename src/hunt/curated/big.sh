#!/bin/bash
# Large single archives: resume-able download to data/hunt/curated/big/, then scan. usage: big.sh dl|scan
cd "$(dirname "$0")/../../.." || exit 1; B=data/hunt/curated/big;
L=src/hunt/curated/big.lst  # name kind url; '-' = made by get_genbank.py. Re-read on every pass.
get(){ [ -f "$B/$1.ok" ] || { curl -sSL -A python-urllib --retry 20 --retry-all-errors --retry-delay 10 -C - -o "$B/$1" "$3" && touch "$B/$1.ok" && echo "got $1 $(stat -c %s $B/$1)"; } || echo "DOWNLOAD FAILED $1"; }
case $1 in
dl) cat $L | grep -v " -$" | grep -v genoscope | while read -r n k u; do [ -n "$n" ] && get $n $k $u; done & cat $L | grep genoscope | while read -r n k u; do [ -n "$n" ] && get $n $k $u; done; wait; touch $B/ALL.ok;;
scan) while :; do fin=0; [ -f $B/ALL.ok ] && fin=1; cat $L | while read -r n k u; do [ -n "$n" ] && [ -f "$B/$n.ok" ] && [ ! -f "data/hunt/curated/scan/big/$n.done" ] && printf "$n\t$B/$n\t$k\n" > data/hunt/curated/meta/big_one.lst && NSEARCH=1 .venv/Scripts/python.exe src/hunt/curated/scan.py big data/hunt/curated/meta/big_one.lst 1 4; done; [ $fin = 1 ] && break; sleep 20; done;;
esac
