import sys, collections
sys.path.insert(0, 'autoexp/20261213b/bin')
from score import score
S = "1 2 3 4 10 11 13 14 15 16 17 20 21 23 24 25 27 28 29 30 31 33 37 38 39 5 6 7 8 9 12 18 19 22 26 32 34 35 36 41 42 45 47 51 60 63 71 72 75 77".split()
D = '/bip8_disk/boyu114/autoexp_20261213b_data/r1/L36'
tot = collections.Counter(); b = c = 0; rows = []
for s in S:
    W = f'{D}/s{s}'
    me = score(W, 'scratch'); bs = [score(W, f'base_h{h}') for h in (1, 4, 5)]
    base = int(sum(x['exact'] for x in bs) >= 2)
    tot['me_exact'] += me['exact']; tot['me_k'] += me['k']; tot['me_o2o'] += me['o2o']; tot['base_exact'] += base
    tot['base_k'] += int(sum(x['k'] for x in bs) >= 2); tot['base_o2o'] += int(sum(x['o2o'] for x in bs) >= 2)
    b += me['exact'] > base; c += me['exact'] < base
    rows.append(f"s{s} me k{me['ki']} o2o{me['o2o']} exact{me['exact']} ari{me['ari']:.3f} | base ki{[x['ki'] for x in bs]} exact{[x['exact'] for x in bs]}->{base}")
print('\n'.join(rows)); print(dict(tot)); print(f'me right & base wrong {b} ; base right & me wrong {c}')
