#!/usr/bin/env bash
# 2026-12-07: 20 trees (11-20 baseline inputs, read-only) x base x seed 1 x 4 float variants,
# the 11-20 run settings. Tasks run shuffled so the variants share the same server load.
# Keeps iterations.tsv, trees.tsv, meta.json and the MAP outputs; deletes assignments/datapoints.
# Output: E/work/run_s{tree}_{variant}_h1*, E/times.tsv (tree, variant, seconds).
set -euo pipefail
IN=/bip8_disk/boyu114/pure_tumor_baseline_2026-11-20/work
E=/bip8_disk/boyu114/float_variants_2026-12-07
HC=$E/bin/haploclone   # built from haploclone branch exp/float-variants
JOBS=${JOBS:-20}
mkdir -p "$E/work"
for s in $(seq 1 20); do ln -sfn "$IN/in$s" "$E/work/in$s"; done

one() {
  local s=$1 v=$2 run=$E/work/run_s$1_$2_h1
  local t0=$(date +%s.%N)
  HAPLOCLONE_FLOAT_VARIANT=$v $HC --hp-mode base run -i "$IN/in$s/data.tsv" -o "$run" -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > "$run.log" 2>&1
  local t1=$(date +%s.%N)
  HAPLOCLONE_FLOAT_VARIANT=$v $HC --hp-mode base map -i "$run" -o "${run}_map.tsv" -t "${run}_map.nwk" > "${run}_map.log" 2>&1
  rm -f "$run"/assignments.tsv "$run"/datapoints.tsv
  printf '%s\t%s\t%.1f\n' "$s" "$v" "$(echo "$t1 - $t0" | bc)"
}
export -f one; export IN E HC
printf 'tree\tvariant\tseconds\n' > "$E/times.tsv"
for s in $(seq 1 20); do for v in default memo_unordered fast_math fft_all; do echo "$s $v"; done; done \
  | shuf --random-source=<(yes) | xargs -P "$JOBS" -L 1 bash -c 'one $0 $1' >> "$E/times.tsv"
echo done
