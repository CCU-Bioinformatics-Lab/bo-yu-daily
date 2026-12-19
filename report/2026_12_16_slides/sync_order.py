"""Follow a page order changed online: python3 sync_order.py <online deck.json>
Old order = local project/deck.json. Copies the online index, then updates slidekit ORDER, every footer (n / N) and every 「第 N 頁」 in the slides and in the
gen_*.py bodies (docstrings are left alone), mapping each old page number to where that slide is now. A reference to a deleted slide is reported, not changed."""
import json, re, sys, glob
new = json.load(open(sys.argv[1])); old = json.load(open('project/deck.json'))['order']; o = new['order']
bad = []
def ref(t, where):
    def f(m):
        n = int(m[1]); x = old[n - 1] if n <= len(old) else None
        if x not in o: bad.append((where, m[0], x)); return m[0]
        return f'第 {o.index(x) + 1} 頁'
    return re.sub(r'第 (\d+) 頁', f, t)
for x in o:
    p = f'project/slides/{x}.html'; s = open(p).read(); t = ref(s, p); t, n = re.subn(r'>\d+ / \d+<', f'>{o.index(x) + 1} / {len(o)}<', t); assert n == 1, p
    if t != s: open(p, 'w').write(t); print('slide', o.index(x) + 1, x)
for p in glob.glob('gen_*.py'):
    s = open(p).read(); i = s.index('"""', s.index('"""') + 3) + 3; t = s[:i] + ref(s[i:], p)
    if t != s: open(p, 'w').write(t); print('script', p)
s = open('slidekit.py').read(); s, n = re.subn(r'^ORDER = \[.*?\]$', 'ORDER = ' + json.dumps(o), s, flags=re.M); assert n == 1; open('slidekit.py', 'w').write(s)
open('project/deck.json', 'w').write(open(sys.argv[1]).read()); print('not changed:', bad)
