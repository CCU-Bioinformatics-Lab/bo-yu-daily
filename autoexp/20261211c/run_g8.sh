#!/bin/bash
# runner v8 (= v7; features ending upr / tau add --prior uniform-partition / --prior-tau 0.5 to the tree build). v7 (= v6; features ending w2p / w4p add --pair-weight 2 / 4). v6 (= v5; env PSW: build the pair tree from pairs with a share PSW turned into switch-error trans patterns, perturb_pairs.py). v5 (= v4 without any file deletion; intermediates stay in $W for the user to remove). v4 (= v3; features ending in "p" build the tree with haploclone C4 read pairs: --pairs in/pairs.tsv --hp-data in/data_hp_seg.tsv --segments in/segments_cn.tsv from mkseg.py). v3 (= v2; DESIGN may contain the word SEED, replaced by the tree seed: per-seed random designs). v2: keeps MAP tree: $W/$F/maps/r_s<seed>_map.{tsv,nwk}); based on run_g.sh = (20261211c copy of 20261211b/run_g5.sh; data dir + default simulator changed).
# usage: run_g.sh <cfg> <seed_off> "<diplosim flags>" [features, default "F0b F1 F0m2 F1m2"]
# seeds off+1..off+10: 3 clones; off+11..off+20: 5 clones (same layout as 20261211). Deletes run/ and sim/ after scoring (keeps in/, clusters/, score.tsv).
set -u
CFG=$1; OFF=$2; SIMF=$3; FEATS=${4:-F0b F1 F0m2 F1m2}
D=/bip8_disk/boyu114/autoexp_20261211c_data; W=$D/${GRID:-grid}/$CFG; mkdir -p $W/sim $W/raw $W/in
B=${DSIM:-$D/bin/diplosim_main}; H=$D/bin/haploclone_base; PV=/bip8_disk/boyu114/autoexp_20261211_data/venv_pyclone/bin/pyclone-vi
A=/bip8_disk/boyu114/main_work/autoexp/20261211
export CONV DESIGN COV B H PV W SIMF A OFF FEATS HXF NUMBA_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
one() {
  s=$1; i=$((s-OFF)); if [ $i -le 10 ]; then n=3; else n=5; fi; q=0.$(( s*7919%81 + 10 ))
  I=$W/in/in$s
  if [ ! -s $I/data_hp.tsv ]; then
    if [ -n "${DESIGN:-}" ]; then SZ="--design ${DESIGN//SEED/$s}"; else SZ="--n-clones $n --n-snv 1000 --prop-truncal-snvs 0.6"; fi
    $B $SZ --coverage ${COV:-40} --prop-snv-before-gain $q $SIMF \
       --seed $s --out $W/sim/s$s > /dev/null 2>&1 || { echo "sim fail $s"; return; }
    python3 ${CONV:-$A/convert2.py} $W/sim/s$s $W/raw/in$s > /dev/null 2>&1 || { echo "conv fail $s"; return; }
    mkdir -p $I; cp $W/raw/in$s/truth.tsv $W/raw/in$s/truth_tree.tsv $I/
    for f in data.tsv data_hp.tsv; do awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="alt_counts") c=i; print; next} $c>0' $W/raw/in$s/$f > $I/$f; done
    [ -s $W/raw/in$s/pairs.tsv ] && cp $W/raw/in$s/pairs.tsv $W/raw/in$s/segments.tsv $I/ 2>/dev/null
  fi
  for F in $FEATS; do
    R=$W/$F/run; C=$W/$F/clusters; mkdir -p $R $C; IN=$I/data.tsv
    case $F in
      F0b) $PV fit -i $I/data.tsv -o $R/pv_s$s.h5 -c 10 -d binomial -r 10 --seed 1 > $R/pv_s$s.log 2>&1
           $PV write-results-file -i $R/pv_s$s.h5 -o $R/pv_s$s.tsv >> $R/pv_s$s.log 2>&1
           cut -f1-3 $R/pv_s$s.tsv > $C/clusters_s$s.tsv ;;
      F0m2) python3 $A/nohp.py $I/data_hp.tsv $R/nohp_s$s.tsv && python3 $A/mclust2.py $R/nohp_s$s.tsv $C/clusters_s$s.tsv > $R/m_s$s.log 2>&1 ;;
      F1m2) python3 $A/mclust2.py $I/data_hp.tsv $C/clusters_s$s.tsv > $R/m_s$s.log 2>&1 ;;
      F1) ;;
      F1sr*) python3 $A/phase_block.py 0.${F#F1sr} $I/data_hp.tsv $R/hp_s$s.tsv ;;
      *) [ -n "${EXTCL:-}" ] && bash -c "$EXTCL" _ $I $C/clusters_s$s.tsv $R > $R/x_s$s.log 2>&1 ;;
    esac
    if [ $F = F1 ] || [ ${F:0:4} = F1sr ]; then HPIN=$I/data_hp.tsv; [ $F != F1 ] && HPIN=$R/hp_s$s.tsv
      RAYON_NUM_THREADS=1 $H run -i $HPIN ${HXF:-} -o $R/r_s$s -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $R/r_s$s.log 2>&1
      cp $R/r_s$s.precluster.tsv $C/clusters_s$s.tsv
    else
      PR=""; case $F in *upr) PR="--prior uniform-partition";; *tau) PR="--prior-tau 0.5";; esac
      PX="$PR"; [ "${F: -1}" = p ] && [ -s $I/pairs.tsv ] && { [ -s $I/segments_cn.tsv ] || python3 /bip8_disk/boyu114/main_work/autoexp/20261211c/mkseg.py $I; PF=$I/pairs.tsv; [ -n "${PSW:-}" ] && { PF=$I/pairs_sw$PSW.tsv; [ -s $PF ] || python3 /bip8_disk/boyu114/main_work/autoexp/20261211c/perturb_pairs.py $I/pairs.tsv $PF $PSW; }; PW=""; case $F in *w2p) PW="--pair-weight 2";; *w4p) PW="--pair-weight 4";; esac; PX="$PR $PW --pairs $PF --hp-data $I/data_hp_seg.tsv --segments $I/segments_cn.tsv"; }
      RAYON_NUM_THREADS=1 $H run -i $IN -c $C/clusters_s$s.tsv $PX -o $R/r_s$s -d binomial -b 1000 -n 3000 --num-chains 4 --seed 1 > $R/r_s$s.log 2>&1
    fi
    $H map -i $R/r_s$s -o $R/r_s${s}_map.tsv -t $R/r_s${s}_map.nwk >> $R/r_s$s.log 2>&1
    mkdir -p $W/$F/maps; cp $R/r_s${s}_map.tsv $R/r_s${s}_map.nwk $W/$F/maps/ 2>/dev/null
  done
}
export -f one
seq $((OFF+1)) $((OFF+20)) | xargs -P ${PAR:-15} -I{} bash -c 'one {}'
for F in $FEATS; do python3 $A/eval_grid.py $W $F $OFF > $W/$F/score.tsv; cp $W/$F/run/r_s*_map.nwk $W/$F/clusters/ 2>/dev/null; done   # no deletion (not permitted this session)
# (no deletion of sim/raw: not permitted this session)
echo "done $CFG"
