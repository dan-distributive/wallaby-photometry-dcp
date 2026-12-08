#!/bin/bash
# Per-galaxy Pyodide slice (Node 22, Pyodide 0.29), cached cutouts, one Node process per galaxy.
# Usage: bash bench-pyodide.sh <out dir> <wallaby_phot dir> [ids...]   (writes <out>/<id>.json and <out>/bench.tsv)
cd "$(dirname "$0")"
OUT=$(cd "$1" 2>/dev/null || mkdir -p "$1"; cd "$1" && pwd); MOD=$(cd "$2" && pwd); shift 2
IDS=${@:-$(ls datum-*.json | sed 's/datum-//; s/.json//')}
: > "$OUT/bench.tsv"
for g in $IDS; do
  WALLABY_LOCAL=../data/raw WALLABY_MODULE_DIR="$MOD" WALLABY_OUT="$OUT" /usr/bin/time -l /opt/homebrew/opt/node@22/bin/node work.js datum-$g.json > "$OUT/log-$g.txt" 2> "$OUT/time-$g.err"
  py=$(grep -v "^Loading\|^Loaded\|^Didn't\|^Package" "$OUT/log-$g.txt" | python3 -c "import json,sys; d=json.loads(sys.stdin.read()); s=d['seconds']; print('%.1f\t%.1f' % (d['init_s'], s['total']))" 2>/dev/null)
  rss=$(awk '/maximum resident set size/ {printf "%.0f", $1/1e6}' "$OUT/time-$g.err")
  wall=$(awk '/real/ {print $1}' "$OUT/time-$g.err")
  printf "%s\t%s\t%s\t%s\n" "$g" "$wall" "${py:-ERR}" "$rss" >> "$OUT/bench.tsv"
done
awk -F'\t' '{w+=$2; c+=$4; if ($5>m) m=$5} END {printf "wall %.0f s, compute %.0f s (mean %.1f), max RSS %d MB over %d galaxies\n", w, c, c/NR, m, NR}' "$OUT/bench.tsv"
