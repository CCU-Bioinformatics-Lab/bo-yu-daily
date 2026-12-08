#!/usr/bin/env bash
# Time the same 80 haploclone runs (11-20 baseline inputs, read-only) at several --jobs values.
# Each task = one `haploclone run` with the batch script's settings; its trace is deleted after
# timing. Output: OUT/summary.tsv (jobs, wall seconds, load before/after) and OUT/runs_J.tsv.
set -euo pipefail
IN=/bip8_disk/boyu114/pure_tumor_baseline_2026-11-20/work
HC=/bip8_disk/boyu114/haploclone/target/release/haploclone
OUT="$(cd "$(dirname "$0")" && pwd)"
TMP=/bip8_disk/boyu114/jobs_timing_tmp_2026-12-06
mkdir -p "$TMP"

tasks() {
  for s in $(seq 1 20); do for m in base a1; do for h in 1 2; do echo "$s $m $h"; done; done; done
}

one() {
  local s=$1 m=$2 h=$3 J=$4
  local f=$IN/in$s/data.tsv
  [ "$m" = a1 ] && f=$IN/in$s/data_hp.tsv
  local run=$TMP/j${J}_s${s}_${m}_h${h}
  local t0=$(date +%s.%N)
  $HC --hp-mode $m run -i $f -o $run -d binomial -b 1000 -n 3000 --num-chains 4 --seed $h > /dev/null 2>&1
  local t1=$(date +%s.%N)
  rm -rf "$run"
  printf '%s\t%s\t%s\t%.1f\n' "$s" "$m" "$h" "$(echo "$t1 - $t0" | bc)"
}
export -f one; export IN HC TMP

printf 'jobs\twall_s\tload_before\tload_after\tstart\n' > "$OUT/summary.tsv"
for J in "$@"; do
  lb=$(cut -d' ' -f1 /proc/loadavg); start=$(date '+%F %T')
  t0=$(date +%s)
  tasks | xargs -P "$J" -L 1 bash -c 'one $0 $1 $2 '"$J" > "$OUT/runs_$J.tsv"
  t1=$(date +%s)
  la=$(cut -d' ' -f1 /proc/loadavg)
  printf '%s\t%s\t%s\t%s\t%s\n' "$J" "$((t1 - t0))" "$lb" "$la" "$start" >> "$OUT/summary.tsv"
done
rmdir "$TMP"
