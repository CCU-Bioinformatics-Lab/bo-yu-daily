#!/usr/bin/env bash
# answered clone count and posterior of the true count per layout
cd "$(dirname "$0")"
printf 'seed\tK\tgap'; for a in focus rev uni; do printf '\t%s_ans\t%s_pTrue' $a $a; done; echo
while IFS=$'\t' read -r s k g n; do printf '%s\t%s\t%s' "$s" "$k" "$g"; for a in focus rev uni; do f=run/$s.$a/t1; if [ -s $f/clusters.tsv ]; then printf '\t%s\t%s' "$(tail -n +2 $f/clusters.tsv | cut -f2 | sort -u | wc -l)" "$(awk -v k="$k" '$1==k{print $4}' $f/post.tsv)"; else printf '\t-\t-'; fi; done; echo; done < trees.tsv
