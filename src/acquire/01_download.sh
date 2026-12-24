#!/usr/bin/env bash
# WS-C step 1: fetch Logan contigs + MMseqs2 (win64) into data/logan/ (gitignored).
# Run from the repo root in Git Bash.
set -euo pipefail
RAW=data/logan/raw; TOOLS=data/logan/tools
mkdir -p "$RAW" "$TOOLS"
for a in ERR13828567 SRR35862876 SRR35862950 SRR35862961 ERR13828555 SRR22455143 SRR12108688; do
  url="https://logan-pub.s3.amazonaws.com/c/$a/$a.contigs.fa.zst"
  want=$(curl -sIf "$url" | tr -d '\r' | awk 'tolower($1)=="content-length:"{print $2}')
  have=$(stat -c %s "$RAW/$a.contigs.fa.zst" 2>/dev/null || echo 0)
  if [ "$want" != "$have" ]; then curl -sf --retry 5 -C - -o "$RAW/$a.contigs.fa.zst" "$url"; fi
  echo "$a expected=$want got=$(stat -c %s "$RAW/$a.contigs.fa.zst")"
done
if [ ! -f "$TOOLS/mmseqs/mmseqs.bat" ]; then
  curl -sfL -o "$TOOLS/mmseqs-win64.zip" https://github.com/soedinglab/MMseqs2/releases/latest/download/mmseqs-win64.zip
  powershell.exe -NoProfile -Command "Expand-Archive -Force '$TOOLS/mmseqs-win64.zip' '$TOOLS'"
fi
ls "$TOOLS/mmseqs"
