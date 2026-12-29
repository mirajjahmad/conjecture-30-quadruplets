#!/bin/bash
# All ENA set lists, most relevant first; finished sets are skipped, so it can be stopped and restarted.
cd "$(dirname "$0")/../../.." || exit 1; export NSEARCH=${NSEARCH:-1}
for s in ${@:-tsa_stramenopiles wgs_bigyra tsa_meta_sea wgs_meta_sea wgs_protists tsa_marine_hosts wgs_seaweed_sponge tsa_protists wgs_stramenopiles}; do
  .venv/Scripts/python.exe src/hunt/curated/batch.py $s data/hunt/curated/meta/$s.lst 4 12 >> data/hunt/curated/logs/$s.log 2>&1; echo "$s finished $(date)"; done
