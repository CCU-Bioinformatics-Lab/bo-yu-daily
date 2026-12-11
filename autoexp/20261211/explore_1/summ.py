"""Summarise per CN state. Input: standardised per-SNV frame (see std columns). Used for real and sim."""
import numpy as np, pandas as pd
def summarize(d, min_n=150):
    rows=[]
    ref11=d[d.state=='1+1'].depth.median() if (d.state=='1+1').sum()>50 else np.nan
    for st,g in d.groupby('state'):
        if len(g)<min_n: continue
        maj,mnr=int(st.split('+')[0]),int(st.split('+')[1])
        r={'state':st,'n':len(g),'frac':len(g)/len(d)}
        r['dep_rel11']=g.depth.median()/ref11 if ref11==ref11 else np.nan
        r['exp_dep_rel']=(maj+mnr)/2
        r['f_alt0']=(g.alt_count==0).mean()
        r['f_noPhAlt']=(g.phased_alt==0).mean()
        r['unph_frac']=g.unph_frac.mean()
        r['f_altboth']=((g.alt_oth>=2)&(g.alt_own>=2)).mean()
        if maj!=mnr:
            ok=g.phased_alt>=2
            r['share_on_major']=g[ok].own_major.mean()
            r['locfrac_own_major']=g[ok&g.own_major].loc_ownfrac.median()
            r['locfrac_own_minor']=g[ok&~g.own_major].loc_ownfrac.median()
            r['exp_majfrac']=maj/(maj+mnr)
        q=g[(g.dep_own>=10)&(g.alt_own>=2)]
        for side,qq in (('maj',q[q.own_major|(maj==mnr)]),('min',q[(~q.own_major)&(maj!=mnr)])):
            c=maj if side=='maj' else mnr
            if len(qq)<30 or c==0: continue
            h=qq.hvaf.values
            r[f'{side}_n']=len(h); r[f'{side}_c']=c
            r[f'{side}_hq']='/'.join(f'{x:.2f}' for x in np.quantile(h,[.1,.25,.5,.75,.9]))
            modes=np.arange(1,c+1)/c
            dist=np.abs(h[:,None]-modes[None,:]).min(1)
            r[f'{side}_inmode']=(dist<=0.08).mean()
            # mass per multiplicity window
            r[f'{side}_mfrac']='/'.join(f'{((h>(m-0.5)/c)&(h<=(m+0.5)/c)).mean():.2f}' for m in range(1,c+1))
            r[f'{side}_lowsub']=(h<0.5/c).mean()
            r[f'{side}_drat']=np.median(qq.dep_own/qq.dep_oth.clip(lower=0.5))
        rows.append(r)
    return pd.DataFrame(rows).sort_values('n',ascending=False)
