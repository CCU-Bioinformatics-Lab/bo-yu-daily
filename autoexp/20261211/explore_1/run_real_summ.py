import pandas as pd, sys
sys.path.insert(0,'/bip8_disk/boyu114/main_work/autoexp/20261211/explore_1')
from summ import summarize
W='/bip8_disk/boyu114/main_work/autoexp/20261211/explore_1/work/'
pd.set_option('display.width',250); pd.set_option('display.max_columns',40)
out=[]
for line in ['H1437','H2009','HCC1395','HCC1937','HCC1954']:
    d=pd.read_csv(W+f'real_{line}.tsv.gz',sep='\t')
    d['unph_frac']=(d.unphased_ref+d.unphased_alt)/d.depth.clip(lower=1)
    s=summarize(d); s.insert(0,'line',line); out.append(s)
    print(s.to_string(index=False,float_format=lambda x:f'{x:.3f}'))
pd.concat(out).to_csv(W+'real_state_summary.tsv',sep='\t',index=False)
