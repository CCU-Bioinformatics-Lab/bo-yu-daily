"""Per tree, draw 0: true clones (parent, CCF, seen SNVs, share in own-HP CN 1 clonal segments) and how arm int groups them. usage: python3 why.py > why.txt"""
import csv, collections
D='/bip8_disk/boyu114/cn_fix_20261222_data'; t=lambda p:list(csv.DictReader(open(p),delimiter='\t'))
for T in t('N1.tsv'):
    s=T['seed']; I=f'{D}/sets_cl/N1/s{s}/r0'; O=f'{D}/runs/int/N1/s{s}/r0'
    tr={x['mutation_id']:x['clone'] for x in t(I+'/in/truth.tsv')}; a={x['mutation_id']:x for x in t(O+'/a1.tsv')}; m={x['mutation_id']:x['clone_id'] for x in t(O+'/map.tsv')}
    old={x['mutation_id']:x for x in t(I+'/in_legacy/data_hp.tsv')}; new=t(I+'/in/data_hp.tsv')
    ch=sum((x['cn_hp1'],x['cn_hp2'])!=(old[x['mutation_id']]['cn_hp1'],old[x['mutation_id']]['cn_hp2']) for x in new); sub=sum(float(x.get('cnm_hp1',1))%1>0 or float(x.get('cnm_hp2',1))%1>0 for x in new)
    print(f"\n{s} wgd={T['wgd']} purity={T['purity']}  integer CN changed by the fix {ch}/{len(new)}, in subclonal segments {sub}/{len(new)}")
    for c in t(I+'/in/truth_tree.tsv'):
        k=collections.Counter(m.get(i,'-') for i in a if tr[i]==c['clone'])
        print(f"  clone {c['clone']} parent {c['parent']} ccf {c['true_ccf']} SNVs {sum(k.values())} -> answer clusters {dict(k.most_common(5))}")
    k=collections.Counter(m.get(i,'-') for i in a if tr[i]=='0'); print('  artefacts',sum(k.values()),dict(k.most_common(4)))
