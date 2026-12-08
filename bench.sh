#!/bin/bash
# Per-galaxy wall time and peak RSS of the port, one process per galaxy, one thread.
# Usage: bash bench.sh <out dir> [names...]   (writes <out dir>/*.json and <out dir>/bench.tsv)
OUT=$1; shift
mkdir -p "$OUT"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
NAMES=${@:-$(tail -n +2 data/run/CAAPR_Source_Table.csv | cut -d, -f1)}
: > "$OUT/bench.tsv"
for n in $NAMES; do
  /usr/bin/time -l .venv/bin/python -I run_local.py data/run "$OUT" "$n" > /dev/null 2> "$OUT/time-$n.err"
  wall=$(awk '/real/ {print $1}' "$OUT/time-$n.err")
  rss=$(awk '/maximum resident set size/ {printf "%.0f", $1/1e6}' "$OUT/time-$n.err")
  printf "%s\t%s\t%s\n" "$n" "$wall" "$rss" >> "$OUT/bench.tsv"
done
awk -F'\t' '{w+=$2; if ($3>m) m=$3} END {printf "total %.1f s, mean %.1f s, max RSS %d MB over %d galaxies\n", w, w/NR, m, NR}' "$OUT/bench.tsv"
