import sys; sys.path.insert(0,'/bip8_disk/boyu114/main_work/autoexp/20261214/bin')
from score import score
D='/bip8_disk/boyu114/autoexp_20261214_data/tune'
for S,arms in (('ontbadf',('sc7','a5','a1','a4')),('ontbad',('sc7','a5')),('pbfull',('sc7','a5'))):
    R={a:[score(f'{D}/{S}/s{s}',a) for s in range(3001,3121)] for a in arms}
    print(S,' '.join(f"{a} exact {sum(r['exact'] for r in R[a])} K {sum(r['k'] for r in R[a])}" for a in arms),
      '| a5 vs sc7 up', sum(x['exact']>y['exact'] for x,y in zip(R['a5'],R['sc7'])),'down',sum(x['exact']<y['exact'] for x,y in zip(R['a5'],R['sc7'])))
    with open(f'/bip8_disk/boyu114/autoexp_20261214_data/verify_a5/off_{S}.tsv','w') as f:
        for i,s in enumerate(range(3001,3121)): f.write(f"{s}\t"+'\t'.join(f"{R[a][i]['kt']}\t{R[a][i]['ki']}\t{R[a][i]['exact']}" for a in arms)+'\n')
