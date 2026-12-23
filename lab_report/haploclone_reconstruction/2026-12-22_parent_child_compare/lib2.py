"""Read one Rust joint run: K, LR and p of 2 -> 3, fitted CCFs and sizes, whole tree right or not (score_tree.py rules)."""
import contextlib, io, os, re, sys
import lib
sys.path.insert(0, lib.J)
with contextlib.redirect_stdout(io.StringIO()):
    import score_tree as T
def fit(W):
    p = W + '/tree/run_rust_joint.log'
    if not os.path.exists(W + '/tree/rust_joint.nwk'): return None
    s = open(p).read(); m = re.search(r'pre-clustering \((\d+) pairs\): (\d+) clusters, CCF \[([^\]]*)\], sizes \[([^\]]*)\]', s); e = re.search(r'2 -> 3 LR ([\d.e+-]+) p ([\d.e+-]+)', s)
    return dict(K=int(m[2]), ccf=[float(x) for x in m[3].split(',')], size=[int(x) for x in m[4].split(',')], LR=float(e[1]), p=float(e[2]))
def tree_ok(W):
    t = T.tree(W, 'rust_joint'); sh = {T.shape(T.truth(W, 5)), T.shape(T.truth(W, 1))}; return T.shape(t) in sh, T.NAME.get(T.shape(t), T.shape(t))
