#!/bin/bash
# Parallel-load check: N ΔG°3 series runs at once (target molecule = Other, first 2,590 nt of the E. coli
# 23S reference, frame 2550–2588, probe length 20: about 211 s alone on mathfish-1), plus one short ΔG°1
# series 30 s in. Prints each request's time, HTTP code, probe count and whether the time-limit warning shows.
# Runs against production: each long run keeps one of mathfish-1's 3 CPUs busy for about 3.5 min.
# usage: bash tests/run_parallel_load.sh <N> <outdir>   (SKIP_SHORT=1 leaves out the short request)
# Results 2026-12-07: internal/docs/2026-12-07_parallel-runs.md
N=$1; OUT=$2; mkdir -p "$OUT"
REPO=$(cd "$(dirname "$0")/.." && pwd)
SEQ=$(tr -d ' \r\n' < $REPO/web/inputFiles/ref-blsu.txt | cut -c1-2590)
echo "seqlen=${#SEQ}"
BASE=${BASE:-https://mathfish.wei.wisc.edu}
one() { # name page args...
  local name=$1 page=$2; shift 2
  local t0=$(python3 -c 'import time;print(time.time())')
  local code=$(curl -sS -m 400 -o "$OUT/$name.html" -w '%{http_code}' "$@" "$BASE/$page")
  local t1=$(python3 -c 'import time;print(time.time())')
  local probes=$(grep -o -E 'A total of [0-9]+ probes' "$OUT/$name.html" | head -1)
  local warn=$(grep -c 'Time limit reached' "$OUT/$name.html")
  local err=$(grep -c -E 'Error encountered|ERROR:' "$OUT/$name.html")
  python3 -c "import sys;print(f'{sys.argv[1]} start={float(sys.argv[2]):.1f} secs={float(sys.argv[3])-float(sys.argv[2]):.1f} http={sys.argv[4]} [{sys.argv[5]}] timelimit_warn={sys.argv[6]} error={sys.argv[7]}')" "$name" "$t0" "$t1" "$code" "$probes" "$warn" "$err" >> "$OUT/results.txt"
}
long=(--data-urlencode T=46 --data-urlencode NA=1 --data-urlencode "organism=$SEQ" --data-urlencode ts1=2550 --data-urlencode ts2=2588 --data-urlencode pl=20 --data-urlencode targetmolecule=other)
short=(--data-urlencode T=46 --data-urlencode NA=1 --data-urlencode "organism=$SEQ" --data-urlencode ts1=2550 --data-urlencode ts2=2588 --data-urlencode pl=20)
date -u +"begin %H:%M:%SZ"
for ((i=1;i<=N;i++)); do one "long$i" dg3.php "${long[@]}" & done
[ "${SKIP_SHORT:-0}" = 1 ] || { sleep 30; one short dg1.php "${short[@]}" & }
wait
date -u +"end %H:%M:%SZ"
sort "$OUT/results.txt"
