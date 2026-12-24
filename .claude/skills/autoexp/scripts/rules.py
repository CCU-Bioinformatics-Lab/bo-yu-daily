"""autoexp 的狀態與規則。gate（登記與判定）、flow（自動流程）、hook（Claude Code hook）共用這一份；數字門檻在 ../limits.conf。
所有路徑相對於專案根目錄。紀錄只追加在 <執行資料夾>/gates/events.jsonl。"""
import csv, glob, hashlib, json, math, os, random, re, shlex, statistics, time

HERE = os.path.dirname(os.path.realpath(__file__))
ACTIVE, CONF, IDEAS, BLOCKED = "autoexp/.active", "autoexp/sources.conf", "autoexp/ideas.tsv", "autoexp/blocked_params.conf"
FREE = ("pre-", "diag-", "ctl-", "aud-")
LINES = ["主線", "第二線", "探索"]
TYPES = ["採用", "升級", "機制錯", "瓶頸判斷錯", "證據沒用到", "未觸發", "資訊上限", "實作或資源", "只量了上限"]
ACTIONS = ["深入", "換表示", "相鄰問題", "換方向"]
IDEA_COLS = ["id", "idea", "mech", "status", "deferred", "note"]
EXT = r"\.(?:py|R|r|ipynb|pl|jl)"
INTERP = re.compile(r"(?<![^\s\"'`(|;&=])(?:[^\s\"'`(|;&=]*/)?(?:python[\d.]*|pypy[\d.]*|ipython[\d.]*|jupyter|Rscript|R|perl|julia)(?=$|[\s\"'`);|&])")
SCRIPT = re.compile(r"[^\s\"'`(|;&=]+" + EXT + r"(?=$|[\s\"'`);|&])")
PLOT = re.compile(r"(?:^|/)plot_[^/\s]*" + EXT + "$")


class Stop(Exception):
    """規則沒過；訊息要寫出現在該做什麼。"""


def limits():
    out = {}
    for l in open(os.path.join(HERE, "..", "limits.conf")):
        l = l.split("#")[0].strip()
        if l:
            k, v = (x.strip() for x in l.split("=", 1))
            out[k] = float(v) if re.fullmatch(r"[\d.]+", v) else v.split()
    return out


L = limits()
num = lambda x: f"{x:g}"


def to_root():
    """指令可能從別的資料夾下；裝在專案裡時，一律切回專案根目錄。"""
    if not os.path.isdir("autoexp") and "/.claude/skills/" in HERE:
        os.chdir(HERE.split("/.claude/skills/")[0])


def active():
    try: return json.load(open(ACTIVE))
    except (OSError, ValueError): return None


def run_dir():
    if os.environ.get("AUTOEXP_RUN"): return os.environ["AUTOEXP_RUN"].rstrip("/")
    if os.environ.get("AUTOEXP_JOBS"): return os.path.dirname(os.environ["AUTOEXP_JOBS"].rstrip("/")) or "."
    if active(): return active()["run"]
    d = sorted(glob.glob("autoexp/*/"))
    if not d: raise Stop("找不到 autoexp/<日期>/ → flow open <日期>")
    return d[-1].rstrip("/")


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest() if os.path.isfile(p) else None


def log(run, **e):
    os.makedirs(f"{run}/gates", exist_ok=True)
    with open(f"{run}/gates/events.jsonl", "a") as f:
        f.write(json.dumps({"t": time.time(), **e}, ensure_ascii=False) + "\n")


def note_block(run, rule, what):
    """每次擋下都記一筆，收尾時就知道哪些規則真的有用。"""
    os.makedirs(f"{run}/gates", exist_ok=True)
    with open(f"{run}/gates/blocked.tsv", "a") as f:
        f.write(f"{time.strftime('%F %T')}\t{rule}\t{' '.join(what.split())[:160]}\n")


# ---------- 逐單位結果表 ----------
def read_trace(path, attempt=False):
    """表頭 unit outcome mid [group]；嘗試另外要 evidence where。outcome 是 ok／wrong，mid 是連續的中間量，group 是獨立單位（例如同一棵樹的多次重抽）。"""
    if not os.path.isfile(path): raise Stop(f"沒有檔案 {path}")
    rows = list(csv.DictReader(open(path), delimiter="\t")); need = {"unit", "outcome", "mid"} | ({"evidence", "where"} if attempt else set())
    if not rows or not need <= set(rows[0]): raise Stop(f"{path} 需要表頭 {' '.join(sorted(need))}，至少一列（exp/ 的 write_trace 會寫這個格式）")
    out = {}
    for r in rows:
        if r["outcome"] not in ("ok", "wrong"): raise Stop(f"{path}：outcome 只能是 ok 或 wrong（{r['unit']}）")
        try: r["mid"] = float(r["mid"]); r["evidence"] = float(r.get("evidence") or 0)
        except ValueError: raise Stop(f"{path}：mid 與 evidence 要是數字（{r['unit']}）")
        if not math.isfinite(r["mid"]): raise Stop(f"{path}：{r['unit']} 的 mid 不是有限的數；中間量要每個單位都算得出來")
        if r["unit"] in out: raise Stop(f"{path}：{r['unit']} 重複")
        r["group"] = r.get("group") or r["unit"]; out[r["unit"]] = r
    return out


n_ok = lambda t: sum(r["outcome"] == "ok" for r in t.values())
mean_mid = lambda t: statistics.fmean(r["mid"] for r in t.values())


def sign_p(up, down):
    n = up + down
    return min(1.0, 2 * sum(math.comb(n, k) for k in range(min(up, down) + 1)) / 2 ** n) if n else 1.0


def compare(a, b, better):
    """逐單位配對比較 a（這次）與 b（對照）；檢定以獨立單位 group 計。"""
    if set(a) - set(b): raise Stop(f"有 {len(set(a) - set(b))} 個評估單位在對照裡找不到（例如 {sorted(set(a) - set(b))[0]}）；要用同一批單位配對比較")
    g, sgn = {}, 1 if better == "high" else -1
    for u, r in a.items():
        x = g.setdefault(r["group"], [0, 0.0]); x[0] += (r["outcome"] == "ok") - (b[u]["outcome"] == "ok"); x[1] += sgn * (r["mid"] - b[u]["mid"])
    c = lambda i: (sum(x[i] > 0 for x in g.values()), sum(x[i] < 0 for x in g.values()))
    return {"d": sum(x[0] for x in g.values()), "up": c(0)[0], "down": c(0)[1], "p": sign_p(*c(0)), "mid": sum(x[1] for x in g.values()) / len(a), "p_mid": sign_p(*c(1)),
            "only": sum(r["outcome"] == "ok" and b[u]["outcome"] == "wrong" for u, r in a.items())}


# ---------- 程式語言與參數 ----------
def refs(w, here):
    """一個字串指到哪些檔案；$HERE/arms/$A.sh：開頭的變數當成這支腳本的資料夾，其他變數比對任何字。"""
    v = r"\$(?:\{[^}]*\}|\w+)"
    if "$" not in w: return [f for f in (w, os.path.join(here, w)) if os.path.isfile(f)][:1]
    return [f for f in glob.glob(re.sub(v, "*", re.sub("^" + v + "/", lambda _: glob.escape(here) + "/", w))) if os.path.isfile(f)] if w.endswith(".sh") else []


WORD = re.compile(r"[^\s\"'`(|;&=<>]+")


def lang_hits(text, allowed, here=".", seen=None):
    """指令（含它啟動的 shell 腳本）裡，執行了不是 Rust 或 shell 的東西的那幾段。"""
    seen, out = set() if seen is None else seen, []
    for line in re.sub(r"\\\n", " ", text).splitlines():
        if line.lstrip().startswith("#"): continue
        for part in re.split(r"&&|\|\||[;|]", line):
            code = SCRIPT.findall(part); ok = any(t in part for t in allowed)
            if (code or INTERP.search(part)) and not (code and all(PLOT.search(x) for x in code)) and not ok: out.append(part.strip()[:120])
            for f in (f for w in WORD.findall(part) for f in refs(w, here)):
                if os.path.realpath(f) in seen: continue
                seen.add(os.path.realpath(f)); head = open(f, "rb").readline(200).decode("latin-1")
                if head.startswith("#!") and INTERP.search(head[2:]) and not code and not ok: out.append(part.strip()[:120])
                elif f.endswith(".sh") or re.match(r"#!.*\b(?:ba|z|k|da)?sh\b", head): out += [f"{os.path.basename(f)}: {x}" for x in lang_hits(open(f, errors="replace").read(), allowed, os.path.dirname(f) or ".", seen)]
    return list(dict.fromkeys(out))


def shell_texts(text, here=".", seen=None):
    """指令本身，加上它用到的每一支 shell 腳本：(名稱, 內容)。"""
    seen = set() if seen is None else seen
    yield "指令", text
    for f in (f for w in WORD.findall(text) if w.endswith(".sh") for f in refs(w, here)):
        if os.path.realpath(f) in seen: continue
        seen.add(os.path.realpath(f))
        for i, (n, t) in enumerate(shell_texts(open(f, errors="replace").read(), os.path.dirname(f) or ".", seen)): yield (f if i == 0 else n), t


def blocked_params(cmd, run):
    """已更正的錯誤設定（autoexp/blocked_params.conf）還出現在指令、shell 腳本或這次的 Rust 原始碼裡。"""
    if not os.path.isfile(BLOCKED): return []
    rules, out = [l.rstrip("\n").split("\t", 1) for l in open(BLOCKED) if l.strip() and not l.startswith("#")], []
    for r in rules:
        try: assert len(r) == 2; re.compile(r[0])
        except (AssertionError, re.error): raise Stop(f"{BLOCKED} 有一行格式不對（要 正則<TAB>訊息）：{r[0][:60]}")
    texts = [*shell_texts(cmd), *((f, open(f, errors="replace").read()) for f in glob.glob(f"{run}/exp/src/**/*.rs", recursive=True))]
    for name, t in texts:
        lines = [l for l in t.splitlines() if "blocked-ok:" not in l and not l.lstrip().startswith(("#", "//"))]
        out += [f"{name}：{m.group(0).strip()[:60]} → {msg}" for rx, msg in rules for m in [re.search(rx, "\n".join(lines))] if m]
    return list(dict.fromkeys(out))


# ---------- 探勘來源與跨次點子 ----------
def sources(run):
    """{路徑: [類別, 以前幾次執行打開過, 說明第一行]}；打開過＝登記過探勘，或名稱出現在那次的紀錄裡。"""
    if not os.path.isfile(CONF): raise Stop(f"沒有 {CONF}。每行一個來源：<類別><TAB><路徑，可用 *>，例如 data、paper、experiment")
    out, texts = {}, []
    for d in sorted(glob.glob("autoexp/*/")):
        if os.path.realpath(d) == os.path.realpath(run): continue
        ev = f"{d}gates/events.jsonl"
        texts.append("\n".join(open(f, errors="replace").read() for f in [*glob.glob(d + "*.md"), *([ev] if os.path.exists(ev) else [])]).lower())
    for l in open(CONF):
        if l.strip() and not l.startswith("#"):
            k, pat = l.split("#")[0].split(None, 1)
            for f in sorted(glob.glob(pat.strip())):
                if os.path.basename(f) in ("README.md", "index.md", "INDEX.md"): continue
                f = f.rstrip("/")
                if os.path.realpath(f).startswith(os.path.realpath(run) + "/"): continue
                head = next((x for x in [f + "/README.md", f + "/summary.md", f] if os.path.isfile(x)), None)
                txt = next((x.strip("# \n") for x in open(head, errors="replace") if x.strip("#= \n")), "") if head and head.endswith((".md", ".txt")) else "、".join(sorted(os.listdir(f))[:6]) if os.path.isdir(f) else ""
                out[f] = [k, 0, txt[:110]]
    parts = {f: set(f.lower().split("/")) for f in out}
    for f, v in out.items():   # 名稱也出現在別的來源路徑裡時，要連上層資料夾一起比
        up, name = f.lower().split("/")[-2:] if "/" in f else ("", f.lower())
        key = f"{up}/{name}" if any(name in q for g, q in parts.items() if g != f and not g.startswith(f + "/")) else name
        v[1] = sum(key in x for x in texts)
    return out


def read_ideas():
    return list(csv.DictReader(open(IDEAS), delimiter="\t")) if os.path.isfile(IDEAS) else []


def write_ideas(rows):
    with open(IDEAS + ".tmp", "w") as f:
        w = csv.DictWriter(f, IDEA_COLS, delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    os.replace(IDEAS + ".tmp", IDEAS)


def add_idea(run, idea, mech, note):
    rows = read_ideas(); i = f"I{max([int(r['id'][1:]) for r in rows], default=0) + 1}"
    write_ideas(rows + [dict(zip(IDEA_COLS, [i, " ".join(idea.split()), " ".join(mech.split()), "待做", 0, " ".join(note.split())]))])
    log(run, e="idea", id=i, decide="新增"); return i


# ---------- 狀態 ----------
class State:
    def __init__(s, run):
        s.run, s.input, s.iv, s.fields, s.exact = run, None, None, set(), {}
        s.factors, s.comps, s.pipe, s.mid, s.meas = [], [], [], None, {}
        s.issues, s.att, s.alias, s.tools, s.scouts, s.outers, s.ideas, s.mjobs = {}, {}, {}, {}, {}, [], {}, {}
        s.t0 = s.start = None; s.comp_adds = 0
        p = f"{run}/gates/events.jsonl"
        for e in map(json.loads, open(p)) if os.path.exists(p) else []:
            k = e["e"]; s.t0 = s.t0 or e["t"]
            if k == "input":
                s.input = e
                if e["ok"]: s.fields |= set(e["fields"]); s.iv = hashlib.sha256(json.dumps(e["files"], sort_keys=True).encode()).hexdigest()[:12]
            elif k == "exact": s.exact[e["field"]] = e["reason"]
            elif k == "factors": s.factors += [f for f in e["names"] if f not in s.factors]
            elif k == "components": s.pipe += [c for c in e["pipeline"] if c not in s.pipe]; s.comps += [c for c in e["pipeline"] + e["other"] if c not in s.comps]; s.comp_adds += bool(s.att)
            elif k == "mid": s.mid = e
            elif k == "measure": s.meas[e["what"]] = e
            elif k == "mjob": s.mjobs[e["what"]] = e
            elif k == "issue": s.issues[e["id"]] = {**s.issues.get(e["id"], {}), **e}
            elif k == "scout": s.scouts[e["path"]] = e
            elif k == "outer": s.outers.append(e)
            elif k == "idea": s.ideas[e["id"]] = e
            elif k == "start": s.start = e
            elif k == "new": s.att[e["id"]] = e
            elif k == "close": s.att[e["id"]]["closed"] = e
            elif k == "merge": s.alias[e["a"]] = e["b"]
            elif k == "lang": s.tools[e["tool"]] = e["reason"]

    # 輸入
    def input_problem(s):
        if not s.input: return "還沒有做輸入逐欄核對 → gate input --files <轉檔程式> --bad '<弄壞的輸入>' -- <檢查指令>"
        if not s.input["ok"]: return "最近一次輸入核對沒過：" + "；".join(s.input["bad"]) + " → 修好後重跑 gate input"
        ch = [p for p, h in s.input["files"].items() if sha(p) != h]
        return f"輸入核對過期，檔案在核對後改過：{'、'.join(ch)} → 重跑 gate input" if ch else None

    # 量測：flow measure 登記的逐單位結果
    def required(s):
        """開場要量的每一列；名稱就是 measure.tsv 第一欄。"""
        return ["base", *(f"base:r{i + 1}" for i in range(int(L["base_reps"]))), "floor", "oracle", *(f"factor:{f}{x}" for f in s.factors for x in ("", ":oracle")),
                *(f"stage:{c}" for c in s.pipe), *(f"leak:{f}" for f in sorted(s.fields - set(s.exact)))]

    def missing(s, extra=()):
        return [w for w in [*s.required(), *extra] if w not in s.meas or s.meas[w]["iv"] != s.iv or (s.mid and s.meas[w]["mid_name"] != s.mid["name"])]

    def trace(s, who):
        """who：量測名稱或嘗試 ID → 逐單位結果。"""
        return read_trace(f"{s.run}/gates/trace/{(s.meas.get(who) or s.att[who]['closed'])['file']}")

    def spread(s):
        """基線重跑的 SD：（對的單位數, 中間量平均）。"""
        reps = [s.meas[w] for w in s.meas if w == "base" or w.startswith("base:r")]
        return (statistics.stdev(m["ok"] for m in reps), statistics.stdev(m["mid"] for m in reps)) if len(reps) > 1 else (0.0, 0.0)

    def adopt(s):
        return max(int(L["adopt_min"]), math.ceil(L["adopt_sd"] * s.spread()[0] - 1e-9))

    def best(s):
        """目前最好的做法：同一份輸入下最後一個採用的嘗試，沒有就是基線。"""
        return next((i for i, v in reversed(s.att.items()) if v.get("closed", {}).get("type") == "採用" and v["closed"].get("iv") == s.iv), "base")

    def losses(s):
        """只把某一段換成真值能多對幾個單位，由大到小。"""
        return sorted(((s.meas[f"stage:{c}"]["ok"] - s.meas["base"]["ok"], c) for c in s.pipe if f"stage:{c}" in s.meas and "base" in s.meas), reverse=True)

    def leaks(s, who="base", at=""):
        """輸入欄位加上真實誤差後分數掉超過採用門檻的：分數靠的是輸入裡太準的欄位。"""
        ok = s.meas["base"]["ok"] if who == "base" else s.att[who].get("closed", {}).get("ok", 0) if not at else at
        tail = "" if who == "base" else f"@{who}"; m = {f: s.meas.get(f"leak:{f}{tail}") for f in s.fields - set(s.exact)}
        return [f"{f}（{ok} → {v['ok']}）" for f, v in sorted(m.items()) if v and ok - v["ok"] >= s.adopt()]

    def undecided(s):
        return [r for r in read_ideas() if r["status"] == "待做" and r["id"] not in s.ideas]

    def problems(s):
        out = [s.input_problem()]
        out += [f"輸入錯誤 {i} 還沒從源頭修好（{v['file']}：{v['desc']}）→ 改好它、重跑 gate input，再 gate issue close {i}" for i, v in s.issues.items() if v["state"] == "open"]
        if len(s.pipe) < 2: out.append("還沒宣告元件 → gate components --pipeline <流程的每一段，例如 分群似然 群數 排樹> --other <輸入 模擬器 …>")
        if len(s.factors) < 2: out.append("還沒宣告評估資料的困難因素（至少 2 項）→ gate factors <purity 拷貝數 …>")
        if not s.mid: out.append("還沒定中間量（連續、每個單位都有、比總分靈敏）→ gate mid <名稱> --better high|low")
        if not out[0] and s.pipe and s.factors:
            miss = s.missing()
            if miss: out.append(f"還沒量（或輸入改過要重量）：{'、'.join(miss)} → flow measure --template 產生表格，填好指令後 flow measure")
            elif not s.spread()[1]: out.append("基線重跑的中間量完全相同，量不到雜訊（換 seed 沒有作用，或沒有重抽讀數）→ base:r1、base:r2 改成重抽資料，flow measure --redo base:r1 base:r2")
            elif s.leaks(): out.append(f"輸入欄位太準，加上真實誤差後基線就垮：{'、'.join(s.leaks())} → 把誤差加進轉檔，重跑 gate input 與 flow measure")
        if s.undecided(): out.append(f"跨次點子還有 {len(s.undecided())} 條沒處理（{'、'.join(r['id'] for r in s.undecided()[:8])}…）→ gate ideas；gate idea <ID…> --decide 排入|延後|不做 --reason <理由>")
        return [x for x in out if x]

    # 廣度
    def root(s, c):
        while c in s.alias: c = s.alias[c]
        return c

    def good(s, a):
        c = a.get("closed", {})
        return c.get("type") in ("採用", "升級") or c.get("progress", False)

    def share_problem(s, comp):
        """同一元件上失敗或進行中的嘗試；採用、升級、中間量有進步的不算原地打轉。"""
        comp = s.root(comp); live = [a for a in s.att.values() if not s.good(a)]
        n, tot = sum(s.root(a["component"]) == comp for a in live) + 1, len(live) + 1
        if n > L["same_component"] and n / tot > L["same_share"]:
            return f"元件「{comp}」會變成 {n}/{tot} 個沒有進步的嘗試（超過 {num(L['same_component'])} 個時不得過半）→ 改別的元件，或 flow outer 換方向"

    def scout_problem(s):
        src = sources(s.run); kinds = {v[0] for v in src.values()}; got = {e["type"] for e in s.scouts.values()}
        if kinds - got: return f"這次還沒探勘過：{'、'.join(sorted(kinds - got))} → gate sources --pick 2，實際打開、算出數字後 gate scout"
        if any(not v[1] for v in src.values()) and not any(e["before"] == 0 for e in s.scouts.values()): return "探勘的都是以前用過的來源；至少要有 1 個從沒用過的 → gate sources --pick 2"
        h = (time.time() - max(e["t"] for e in s.scouts.values())) / 3600
        if h > L["scout_h"]: return f"距離上次探勘已 {h:.1f} 小時（上限 {num(L['scout_h'])}）→ gate sources --pick 2，看完 gate scout"

    def surprises(s):
        p = f"{s.run}/SURPRISES.md"; t = open(p, errors="replace").read() if os.path.isfile(p) else ""
        return {f"S{a or b}" for a, b in re.findall(r"^(?:#+\s*S(\d+)|\|\s*S?(\d+)\s*\|)", t, re.M)}

    def outer_due(s):
        if not s.start: return None
        last = s.outers[-1] if s.outers else s.start; closed = sorted((a for a in s.att.values() if a["line"] != "探索" and a.get("closed", {}).get("t", 0) > last["t"] and a["closed"]["type"] != "實作或資源"), key=lambda a: a["closed"]["t"])
        n = 0
        for a in reversed(closed):
            if s.good(a): break
            n += 1
        if n >= L["fail_streak"]: return f"主線連續 {n} 個嘗試沒有進步"
        h = (time.time() - last["t"]) / 3600
        if h > L["outer_h"]: return f"距離上次外圈（或開場）已 {h:.1f} 小時"
        k = len(s.surprises()) - last.get("surprises", 0)
        if k >= L["new_surprises"]: return f"累積 {k} 條新意外"

    def groups(s):
        """各元件的嘗試數，由多到少。"""
        c = {}
        for a in s.att.values(): c.setdefault(s.root(a["component"]), []).append(a)
        return sorted(c.items(), key=lambda x: -len(x[1]))

    def waiting(s):
        """升級了但還沒有人接手的試探。"""
        kids = {a.get("parent") for a in s.att.values()}
        return [i for i, a in s.att.items() if a.get("closed", {}).get("type") == "升級" and i not in kids]

    def near(s):
        """探索線：沒成功，但和目前最好的差距在雜訊內，還沒改良過一輪。"""
        kids = {a.get("parent") for a in s.att.values()}
        return [i for i, a in s.att.items() if a["line"] == "探索" and a.get("closed", {}).get("near") and i not in kids]

    def open_att(s): return [i for i, a in s.att.items() if "closed" not in a]

    def jobs(s):
        """{工作名稱: run|ok|fail}"""
        out = {}
        for f in glob.glob(f"{s.run}/jobs/*.start"):
            b = f[:-6]; pid = open(b + ".pid").read().strip() if os.path.exists(b + ".pid") else ""
            out[os.path.basename(b)] = ("ok" if open(b + ".exit").read().strip() == "0" else "fail") if os.path.exists(b + ".exit") else "run" if pid and os.path.exists(f"/proc/{pid}") else "fail"
        return out

    def left(s): return (s.start["until"] - time.time()) / 3600 if s.start else None


def explore_due(s):
    n, ex = len(s.att) + 1, sum(a["line"] == "探索" for a in s.att.values())
    return f"探索線只有 {ex}/{n} 個嘗試（每 {num(L['explore_every'])} 個至少 1 個）→ 先開一個 --line 探索" if ex < n // int(L["explore_every"]) else None


def next_step(s):
    """（階段, 現在該做的事）。gate、flow next、各個 hook 都用這一份，說法才會一致。"""
    if not s.start:
        p = s.problems() or [x for x in [s.scout_problem()] if x]
        return "開場", p or ["量測都完成 → 填好 README、PROTOCOL、protected.sha256，問使用者一則訊息，再 flow start --until '<截止時間>'"]
    if s.left() <= 0: return "收尾", [*(f"嘗試 {i} 還沒結案 → gate close {i} …" for i in s.open_att()), "照 SKILL「收尾」寫 REVIEW（flow metrics 給數字）→ flow close"]
    out = s.problems(); j = s.jobs()
    done = [i for i in s.open_att() if (mine := [v for k, v in j.items() if re.sub(r"-A\d+$", "", k) == i]) and "run" not in mine]
    out += [f"嘗試 {i} 的工作都結束了 → 看中間量，寫逐單位結果表，gate close {i} …" for i in done]
    if s.outer_due(): out.append(f"要做外圈：{s.outer_due()} → flow outer")
    if s.waiting(): out.append(f"試探 {'、'.join(s.waiting())} 已升級、還沒接手 → gate new <ID> --line 主線 --parent {s.waiting()[0]} …")
    if s.near(): out.append(f"試探 {'、'.join(s.near())} 和目前最好的差距在雜訊內 → 針對它最弱的地方再改良一輪（gate new <ID> --line 探索 --parent {s.near()[0]} …），改良後仍沒縮小才放棄")
    if not out:
        if s.scout_problem(): out.append(s.scout_problem())
        elif explore_due(s): out.append(explore_due(s))
        elif s.open_att(): out.append(f"等 {'、'.join(s.open_att())} 的工作；等待時做診斷，或 ScheduleWakeup")
        else: out.append(f"開新嘗試；真值換掉後多對最多的是「{s.losses()[0][1]}」（+{s.losses()[0][0]}）→ gate new <ID> --line 主線 --component {s.losses()[0][1]} --parent {s.best()} …")
    return "續跑", out


def tree(s):
    """嘗試的親代樹：從哪個做法改來、各自的結果。"""
    kids = {}
    for i, a in s.att.items(): kids.setdefault(a["parent"], []).append(i)
    def show(i, pre):
        for n, k in enumerate(kids.get(i, [])):
            a, c = s.att[k], s.att[k].get("closed", {}); end = n == len(kids[i]) - 1
            r = f"{c['ok']}/{c['n']}（{c['d']:+d}）" if "ok" in c else ""
            yield f"{pre}{'`' if end else '|'}-- {k} [{a['line']}・{s.root(a['component'])}] {a['mech'][:40]}：{c.get('type', '進行中')} {r}{' 中間量有進步' if c.get('progress') else ''}"
            yield from show(k, pre + ("    " if end else "|   "))
    b = s.meas.get("base"); return [f"base {b['ok']}/{b['n']}" if b else "base（未量）", *show("base", "")]
