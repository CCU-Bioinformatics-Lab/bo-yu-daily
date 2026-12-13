"""usage: python3 summarize.py /bip8_disk/boyu114/autoexp_20261213b_data/c1/results.jsonl"""
import json, sys
rows = [json.loads(l) for l in open(sys.argv[1])]
for grp, sel in (('MERGED (baseline K=2, truth 3)', lambda r: r['kmaj'] == 2), ('CONTROL (baseline K=3=truth)', lambda r: r['kmaj'] == 3)):
    print(grp); print('seed merged_pair(clone:ccf) emp_vaf sizes | 2v3 LR p_no p_or null95 fit3 o2o_no o2o_or | 3v4 LR p')
    sig = sig_or = fp = 0; rr = [r for r in rows if sel(r)]
    for r in rr:
        a, b = r['K2v3'], r['K3v4']
        sig += a['p_no'] < .05; sig_or += a['p_or'] < .05; fp += b['p_no'] < .05
        print(r['seed'], r['merged'] or '-', r['emp_vaf'], r['sizes'], '|', a['lr_no'], a['p_no'], a['p_or'], a['null95'], a['pK1_no'],
              a['o2o_no'], a['o2o_or'], '|', b['lr_no'], b['p_no'])
    print(f'  2v3 p<.05: {sig}/{len(rr)} (with oracle start {sig_or}/{len(rr)});  3v4 p<.05 (false positive): {fp}/{len(rr)}')
