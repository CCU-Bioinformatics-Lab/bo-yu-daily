def parse_newick(text):   # same as summarize_ofat.parse_newick (that module runs on import)
    text = text.strip().rstrip(";")
    parent, i, kids = {}, 0, [[]]
    while i < len(text):
        ch = text[i]
        if ch == "(":
            kids.append([]); i += 1
        elif ch in ",)":
            i += 1
            if ch == ")":
                j = i
                while j < len(text) and text[j] not in ",()":
                    j += 1
                name = text[i:j]; i = j
                for k in kids.pop():
                    parent[k] = name
                kids[-1].append(name)
        else:
            j = i
            while j < len(text) and text[j] not in ",()":
                j += 1
            kids[-1].append(text[i:j]); i = j
    return parent


def match(true_ccf, rec_ccf):
    """Order-preserving one-to-one matching (optimal for 1-D |diff|) of min(n, m) pairs. Returns {true: rec}."""
    T = sorted(true_ccf, key=true_ccf.get)
    R = sorted(rec_ccf, key=rec_ccf.get)
    swap = len(T) > len(R)
    A, B, ca, cb = (R, T, rec_ccf, true_ccf) if swap else (T, R, true_ccf, rec_ccf)
    n, m = len(A), len(B)   # n <= m: every A gets one B
    INF = float("inf")
    f = [[INF] * (m + 1) for _ in range(n + 1)]
    f[0] = [0.0] * (m + 1)
    for i in range(1, n + 1):
        for j in range(i, m + 1):
            f[i][j] = min(f[i][j - 1], f[i - 1][j - 1] + abs(ca[A[i - 1]] - cb[B[j - 1]]))
    pairs, i, j = {}, n, m
    while i > 0:
        if j > i and f[i][j] == f[i][j - 1]:
            j -= 1
        else:
            pairs[A[i - 1]] = B[j - 1]; i -= 1; j -= 1
    return {b: a for a, b in pairs.items()} if swap else pairs


def score(true_ccf, tparent, rec_ccf, rparent=None):
    mp = match(true_ccf, rec_ccf)
    found = {c for c, r in mp.items() if abs(true_ccf[c] - rec_ccf[r]) <= TOL}
    count_ok = len(rec_ccf) == len(true_ccf)
    tree_ok = None
    if rparent is not None:
        tree_ok = count_ok and len(found) == len(true_ccf) and all(
            rparent.get(mp[c]) == ("root" if tparent[c] == "root" else mp[tparent[c]]) for c in true_ccf)
    return len(found), count_ok, tree_ok


def em(k, n, scale, init, iters=300):
    """Binomial mixture over CCF; returns (loglik, ccfs)."""
    f = np.array(init, float)
    w = np.full(len(f), 1 / len(f))
    lc = np.array([math.lgamma(a + 1) for a in n]) - np.array([math.lgamma(a + 1) for a in k]) \
        - np.array([math.lgamma(a + 1) for a in n - k])
    prev = -np.inf
    for _ in range(iters):
        p = np.clip(scale[:, None] * f[None, :], ERR, 1 - ERR)
        ll = lc[:, None] + k[:, None] * np.log(p) + (n - k)[:, None] * np.log1p(-p) + np.log(w + 1e-300)[None, :]
        mx = ll.max(1, keepdims=True)
        tot = mx[:, 0] + np.log(np.exp(ll - mx).sum(1))
        cur = tot.sum()
        r = np.exp(ll - tot[:, None])
        w = r.mean(0)
        num, den = (r * k[:, None]).sum(0), (r * (n * scale)[:, None]).sum(0)
        f = np.clip(np.where(den > 0, num / np.maximum(den, 1e-300), f), 0.0, 1.0)
        if cur - prev < 1e-6:
            break
        prev = cur
    return cur, f


def best_em(k, n, scale, K, extra=None):
    starts = [np.sort(rng.uniform(0.02, 1.0, K)) for _ in range(N_RAND)] + ([extra] if extra is not None else [])
    return max((em(k, n, scale, s) for s in starts), key=lambda x: x[0])


