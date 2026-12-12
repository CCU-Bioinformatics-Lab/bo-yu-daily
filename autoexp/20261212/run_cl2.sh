#!/bin/bash
# Clustering-only runner v2 (autoexp 20261212): + O8 (oracle true params, one E-step), O8e (oracle init then EM). Based on 20261211c/run_g4.sh, no tree building.
# usage: run_cl.sh <cfg> <seed_off> "<diplosim flags>" "<features>"   (env COV, DESIGN with SEED, PAR)
# seeds off+1..off+20 (1-10: 3 clones, 11-20: 5 clones). Keeps in/ (inputs) and <feat>/clusters/; deletes sim/raw.
set -u
CFG=$1; OFF=$2; SIMF=$3; FEATS=$4
D=/bip8_disk/boyu114/autoexp_20261212_data; W=$D/grid/$CFG; mkdir -p $W/sim $W/raw $W/in
B=$D/bin/diplosim_main; PV=/bip8_disk/boyu114/autoexp_20261211_data/venv_pyclone/bin/pyclone-vi
A=/bip8_disk/boyu114/main_work/autoexp/20261211; C=/bip8_disk/boyu114/main_work/autoexp/20261212
CONV=/bip8_disk/boyu114/main_work/autoexp/20261211b/convert4.py
export DESIGN COV B PV W SIMF A C OFF FEATS CONV D NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
one() {
  s=$1; i=$((s-OFF)); if [ $i -le 10 ]; then n=3; else n=5; fi; q=0.$(( s*7919%81 + 10 ))
  I=$W/in/in$s
  if [ ! -s $I/data_hp.tsv ]; then
    if [ -n "${DESIGN:-}" ]; then [ -s ${DESIGN//SEED/$s} ] || python3 $C/gen_design.py $s $n ${DESIGN//SEED/$s}; SZ="--design ${DESIGN//SEED/$s}"; else SZ="--n-clones $n --n-snv 1000 --prop-truncal-snvs 0.6"; fi
    $B $SZ --coverage ${COV:-40} --prop-snv-before-gain $q $SIMF --seed $s --out $W/sim/s$s > /dev/null 2>&1 || { echo "sim fail $s"; return; }
    python3 $CONV $W/sim/s$s $W/raw/in$s > /dev/null 2>&1 || { echo "conv fail $s"; return; }
    mkdir -p $I; cp $W/raw/in$s/truth.tsv $W/raw/in$s/truth_tree.tsv $I/
    for f in data.tsv data_hp.tsv; do awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="alt_counts") c=i; print; next} $c>0' $W/raw/in$s/$f > $I/$f; done
    [ -s $W/raw/in$s/pairs.tsv ] && cp $W/raw/in$s/pairs.tsv $I/ 2>/dev/null
    rm -rf $W/sim/s$s $W/raw/in$s
  fi
  for F in $FEATS; do
    R=$W/$F/run; O=$W/$F/clusters; mkdir -p $R $O; T=$R/t$s.tsv
    [ -s $O/clusters_s$s.tsv ] && continue
    case $F in
      F0b) $PV fit -i $I/data.tsv -o $R/pv_s$s.h5 -c 10 -d binomial -r 10 --seed 1 > $R/pv_s$s.log 2>&1
           $PV write-results-file -i $R/pv_s$s.h5 -o $R/pv_s$s.tsv >> $R/pv_s$s.log 2>&1
           cut -f1-3 $R/pv_s$s.tsv > $O/clusters_s$s.tsv ;;
      T8s) python3 $C/mclust8s.py $I/data_hp.tsv $O/clusters_s$s.tsv > $R/m$s.log 2>&1 ;;
      T9s) python3 $A/nohp.py $I/data_hp.tsv $T && python3 $C/mclust9s.py $T $O/clusters_s$s.tsv > $R/m$s.log 2>&1 ;;
      O8) ORACLE=$I python3 $C/mclust8o.py $I/data_hp.tsv $O/clusters_s$s.tsv > $R/m$s.log 2>&1 ;;
      O8e) ORACLE=$I ORACLE_EM=1 python3 $C/mclust8o.py $I/data_hp.tsv $O/clusters_s$s.tsv > $R/m$s.log 2>&1 ;;
      *) [ -n "${EXTCL:-}" ] && bash -c "$EXTCL" _ $I $O/clusters_s$s.tsv $R $F > $R/x_s$s.log 2>&1 ;;
    esac
    rm -f $T
  done
}
export -f one
seq $((OFF+1)) $((OFF+20)) | xargs -P ${PAR:-20} -I{} bash -c 'one {}'
for F in $FEATS; do rm -rf $W/$F/run; done
rmdir $W/sim $W/raw 2>/dev/null
echo "done $CFG"
