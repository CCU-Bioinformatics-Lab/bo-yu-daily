#!/bin/bash
# EXTCL for M1 (20261211c). Feature name = <CN source><clusterer>: CN source T (truth) / L (LR cncall) / S (SR cncall);
# clusterer 8 = mclust8 (HP path), 9 = mclust9 on nohp (total reads, major-CN cap). env: COV, LMB (segment Mb), CNSEED.
I=$1; O=$2; R=$3; F=$(basename $(dirname $R)); W=$(dirname $(dirname $R)); s=$(basename $O .tsv); s=${s#clusters_s}
A=/bip8_disk/boyu114/main_work/autoexp/20261211; B=/bip8_disk/boyu114/main_work/autoexp/20261211b; C=/bip8_disk/boyu114/main_work/autoexp/20261211c
if [ $F = TC ]; then awk -F'\t' 'FNR==NR{if(FNR>1) k[$1]=1; next} FNR==1{print "mutation_id\tsample_id\tcluster_id"; next} ($1 in k){print $1"\tS1\t"$2}' $I/data.tsv $I/truth.tsv > $O; exit 0; fi   # TC = true clusters
# K<feat> = reuse the clusters of feature <feat> (to rebuild and keep its MAP tree with run_g2.sh)
if [ ${F:0:1} = K ]; then G=${F:1}; G=${G%p}; G=${G%%sw*}; G=${G%%w[0-9]*}; G=${G%upr}; G=${G%tau}; cp $W/$G/clusters/clusters_s$s.tsv $O; exit 0; fi   # trailing p = same clusters, tree with pairs (run_g4)
# H8 / H9 = haploclone --precluster-segstate pre-clusters (H1 branch) on data_hp (HP) / nohp (total reads); short MCMC, clusters only
if [ $F = H8 ] || [ $F = H9 ] || [ $F = H8r ] || [ $F = H9r ]; then [ ${F: -1} = r ] && HRHO=${HRHO:-0.01}; HS=/bip8_disk/boyu114/autoexp_20261211c_data/bin/haploclone_segstate; IN=$I/data_hp.tsv
  [ ${F:0:2} = H9 ] && { python3 $A/nohp.py $I/data_hp.tsv $R/h9_$s.tsv; IN=$R/h9_$s.tsv; }
  RAYON_NUM_THREADS=1 $HS run -i $IN --precluster-segstate ${HRHO:+--precluster-rho $HRHO} -o $R/hs_$s -d binomial -b 10 -n 10 --num-chains 1 --seed 1 > $R/hs_$s.log 2>&1
  cp $R/hs_$s.precluster.tsv $O; exit 0; fi
# Z<feat> = <feat> clusters split by same-read pairs (split_pairs.py, T4c)
if [ ${F:0:1} = Z ]; then python3 $C/split_pairs.py $I/data_hp.tsv $I/pairs.tsv $W/${F:1}/clusters/clusters_s$s.tsv $O; exit 0; fi
# P1v = PyClone-VI (binomial, 10 clusters, 10 restarts) on own-HP reads (pv_hp.py, T7)
if [ $F = P1v ]; then PV=/bip8_disk/boyu114/autoexp_20261211_data/venv_pyclone/bin/pyclone-vi; python3 $C/pv_hp.py $I/data_hp.tsv $R/pvin_$s.tsv
  $PV fit -i $R/pvin_$s.tsv -o $R/pv_$s.h5 -c 10 -d binomial -r 10 --seed 1 > $R/pv_$s.log 2>&1; $PV write-results-file -i $R/pv_$s.h5 -o $R/pvo_$s.tsv >> $R/pv_$s.log 2>&1
  cut -f1-3 $R/pvo_$s.tsv > $O; exit 0; fi
src=${F:0:1}; cl=${F:1}; mkdir -p $W/seglog; T=$R/cn.$$.tsv
# U = LR CN, then 10% of SNVs (block-like, by id hash) unphased: realistic long-read phasing (redteam1 #2)
case $src in T) cp $I/data_hp.tsv $T ;; L) python3 $C/cncall.py $I/data_hp.tsv $T LR ${COV:-40} ${LMB:-5} $(( ${CNSEED:-1}*100000 + s )) $W/seglog/${F}_s$s.tsv ;;
             U) python3 $C/cncall.py $I/data_hp.tsv $T.u LR ${COV:-40} ${LMB:-5} $(( ${CNSEED:-1}*100000 + s )) && python3 $A/phase_block.py ${UNPH:-0.1} $T.u $T ;;
             S) python3 $C/cncall.py $I/data_hp.tsv $T SR ${COV:-40} ${LMB:-5} $(( ${CNSEED:-1}*100000 + s )) $W/seglog/${F}_s$s.tsv ;; esac
case $cl in 8) python3 $B/mclust8.py $T $O ;;
            8s) python3 $C/mclust8s.py $T $O ;;
            8e) python3 $C/mclust8e.py $T $O ;;
            9e) python3 $A/nohp.py $T $T.n && python3 $C/mclust9e.py $T.n $O ;;
            9s) python3 $A/nohp.py $T $T.n && python3 $C/mclust9s.py $T.n $O ;;
            9) python3 $A/nohp.py $T $T.n && python3 $B/mclust9.py $T.n $O ;; esac
# (temp files kept: no deletion this session)
