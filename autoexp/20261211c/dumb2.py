# dumb2.py = dumb.py with source feature as 3rd arg (default L8s).
# copied from verify_5 (subagent), frozen for T8.
# DUMB baseline: no reads beyond L8s clusters+its MAP CCFs; build tree preferring branching (attach to the highest-CCF node whose residual capacity fits; else the node with largest residual).
import csv,sys,os,glob,re,collections
cell,out=sys.argv[1],sys.argv[2]; SRC=sys.argv[3] if len(sys.argv)>3 else 'L8s'; os.makedirs(out+'/maps',exist_ok=True)
for mp in glob.glob(f'{cell}/{SRC}/maps/r_s*_map.tsv'):
    s=re.search(r'r_s(\d+)_map',mp).group(1)
    rows=list(csv.DictReader(open(mp),delimiter='\t'))
    cc=collections.defaultdict(list)
    for r in rows: cc[r['cluster_id']].append(float(r['ccf']))
    ccf={c:sum(v)/len(v) for c,v in cc.items()}
    order=sorted(ccf,key=lambda c:-ccf[c])
    par={order[0]:'root'}; res={order[0]:ccf[order[0]]}
    for c in order[1:]:
        fit=[p for p in par if res[p]>=ccf[c]-1e-9]
        p=max(fit,key=lambda p:ccf[p]) if fit else max(par,key=lambda p:res[p])
        par[c]=p; res[p]-=ccf[c]; res[c]=ccf[c]
    with open(f'{out}/maps/r_s{s}_map.tsv','w') as o:
        o.write('mutation_id\tclone_id\tcluster_id\n')
        for r in rows: o.write(f"{r['mutation_id']}\t{r['cluster_id']}\t{r['cluster_id']}\n")
    ch=collections.defaultdict(list)
    for c,p in par.items(): ch[p].append(c)
    def nw(n): return ('('+','.join(nw(x) for x in ch[n])+')' if ch[n] else '')+n
    open(f'{out}/maps/r_s{s}_map.nwk','w').write(nw('root')+';\n')
