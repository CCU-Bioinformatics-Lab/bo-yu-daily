"""usage: python3 seen.py <set> <cond> ...   what each data set holds: called loss, and SNVs seen (>= 1 alt read) on the lost haplotype by true clone (0 = fake)"""
import collections, csv, glob, sys
D = '/bip8_disk/boyu114/autoexp_runs/data/loss_model3_20261222'; t = lambda p: list(csv.DictReader(open(p), delimiter='\t'))
def held(I):
    tc = {x['mutation_id']: x['clone'] for x in t(I + '/truth.tsv')}; n = collections.Counter(); sh = {}
    for x in t(I + '/data_hp.tsv'):
        if 'cnm_hp1' not in x: continue
        for h in '12':
            s = 1 - float(x['cnm_hp' + h])
            if s > .05: sh[x['segment_id'] + ':HP' + h] = round(s, 3)
            if s > .05 and x['snv_hp'] == 'HP' + h and int(x['alt_hp' + h]) > 0: n[x['segment_id'] + ':HP' + h, tc[x['mutation_id']]] += 1
    return sh, n
if __name__ == '__main__':
    for c in sys.argv[2:]:
        for I in sorted(glob.glob(f'{D}/{sys.argv[1]}/hg8r/{c}/s*/r*/in')):
            sh, n = held(I); print(c, I.split('/')[-3], {k: (v, {q[1]: w for q, w in sorted(n.items()) if q[0] == k}) for k, v in sh.items()})
