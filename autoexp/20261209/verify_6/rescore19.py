import sys, re, os
sys.path.insert(0,'autoexp/20261208b'); import score_clusters as S
B='autoexp/20261209'; D='/bip8_disk/boyu114/autoexp_20261209_data'
G=[('leak_r0.006/c3','l06c3',951,'run_try15_l06c3'),('leak_r0.006/c5','l06c5',951,'run_try15_l06c5'),
   ('leak_r0.012/c3','l12c3',951,'run_try15_l12c3'),('leak_r0.012/c5','l12c5',951,'run_try15_l12c5'),
   ('conf_leak_r0.006/c3','cl06c3',971,'run_try15c_gated_leak_r0.006_c3'),('conf_leak_r0.006/c5','cl06c5',971,'run_try15c_gated_leak_r0.006_c5'),
   ('conf_leak_r0.012/c3','cl12c3',971,'run_try15c_gated_leak_r0.012_c3'),('conf_leak_r0.012/c5','cl12c5',971,'run_try15c_gated_leak_r0.012_c5'),
   ('conf_clean2/c3','cc3',971,'run_try15c_gated_clean2_c3'),('conf_clean2/c5','cc5',971,'run_try15c_gated_clean2_c5')]
def gate(d,s):
    f=f'{d}/r_s{s}.gate'; return open(f).read().startswith('gate on') if os.path.exists(f) else None
for i,tag,s0,old in G:
    I=f'{D}/{i}'; new=f'{B}/run_try19_{tag}'; old=f'{B}/{old}'
    a=[S.score(I,old,s) for s in range(s0,s0+20)]; b=[S.score(I,new,s) for s in range(s0,s0+20)]
    t=lambda R,k: sum(r[k] for r in R)
    ch=[(s0+j,a[j]['k_pre'],b[j]['k_pre'],a[j]['detect_ok'],b[j]['detect_ok']) for j in range(20) if a[j]['detect_ok']!=b[j]['detect_ok']]
    go=sum(bool(gate(old,s)) for s in range(s0,s0+20)); gn=sum(bool(gate(new,s)) for s in range(s0,s0+20))
    under=lambda R: sum(r['k_pre']<r['k_detect'] for r in R)
    print(f"{tag}: gate {t(a,'detect_ok')}/{t(a,'compat_ok')} -> floor {t(b,'detect_ok')}/{t(b,'compat_ok')}; gate-on {go}->{gn}; under {under(a)}->{under(b)}; det changes (seed,kold,knew,detold,detnew) {ch}")
