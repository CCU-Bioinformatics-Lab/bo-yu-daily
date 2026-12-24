"""把 autoexp 的規則接到 Claude Code：在工具執行前擋下走偏的動作，並告訴 agent 正確的指令。只管綁定的那個 session（含它的 subagent）。
程式本身出錯時放行並留紀錄（gates/hook_errors.log），不會讓整晚卡住。"""
import json, os, re, shlex, sys, time, traceback
sys.path.insert(0, os.path.dirname(os.path.realpath(__file__)))
os.chdir(os.environ.get("CLAUDE_PROJECT_DIR") or os.getcwd())
from rules import *

S = ".claude/skills/autoexp/scripts/"
SHELLS = {"bash", "sh", "zsh", "dash"}
WRAP = {"nohup", "setsid", "nice", "ionice", "time", "env", "xargs", "stdbuf", "timeout", "exec", "command", "sudo", "taskset", "then", "do", "else", "elif", "if", "while", "until", "!", "{"}
LIGHT = {"sleep", "tail", "echo", "true", "false", "wait", "test", "[", "[[", "date", "cat", "grep", "done", "fi", "}", "for", "job", "flow", "gate", "printf", "break"}


def commands(text):
    """把一段 shell 拆成一個個指令：[(argv, 寫入的檔案, 是否丟到背景)]。heredoc 的內容不是指令，先拿掉。"""
    text = re.sub(r"(<<-?\s*(['\"]?)(\w+)\2[^\n]*\n)(?:.*?\n)??[ \t]*\3(?=\n|$)", r"\1", text, flags=re.S).replace("\\\n", " ")
    lx = shlex.shlex(text, posix=True, punctuation_chars="();<>|&\n"); lx.whitespace = " \t\r"; lx.whitespace_split = True; lx.commenters = ""
    try: toks = list(lx)
    except ValueError: toks = re.findall(r"[;|&\n<>()]+|[^\s;|&<>()]+", text)
    out, cur, outs, red, skip = [], [], [], False, False
    def end(bg):
        if cur: out.append((cur[:], outs[:], bg))
        cur.clear(); outs.clear()
    for t in toks:
        if t and set(t) <= set("();<>|&\n"):
            if "\n" in t: skip = False
            if ">" in t: red = True
            elif "<" in t: red = None
            else: end(t.strip("\n();") == "&"); red = False
        elif skip: pass
        elif t.startswith("#") and not cur: skip = True
        elif red:
            if not re.fullmatch(r"\d", t): outs.append(t)
            red = False
        elif red is None: red = False
        else: cur.append(t)
    end(False); return out


def strip(argv):
    """去掉 VAR=x、timeout 9、nohup 這類外層，留下真正執行的程式。"""
    bg = False
    while argv:
        h = os.path.basename(argv[0])
        if re.match(r"\w+=", argv[0]): argv = argv[1:]; continue
        if h not in WRAP: break
        bg |= h in ("nohup", "setsid"); argv = argv[1:]
        while argv and (argv[0].startswith("-") or re.fullmatch(r"[\d.]+[smhd]?|0x[0-9a-f]+", argv[0])): argv = argv[1:]
    return argv, bg


class Deny(Exception):
    def __init__(x, rule, msg): super().__init__(msg); x.rule = rule


def protected(p, s, append=False):
    """執行期間不能改的檔案 → 理由。"""
    r = os.path.realpath(os.path.expanduser(p)); root = os.path.realpath("."); rel = os.path.relpath(r, root); run = os.path.relpath(os.path.realpath(s.run), root)
    if rel.startswith(f"{run}/gates/"): return "gates/ 是關卡的紀錄，只能由 gate／flow 寫"
    if rel in (ACTIVE, "autoexp/.unattended_until"): return "由 flow 管理"
    if rel == BLOCKED and not append: return "已更正的錯誤清單只能追加（cat >> …）；要放寬由使用者改"
    if rel.startswith(".claude/") or any(r == d or r.startswith(d + "/") for d in map(os.path.realpath, L.get("protect", []))): return "執行期間不改 skill、門檻與 hook；要改的寫進 REVIEW「這次的規則」"
    if s.start and rel == f"{run}/PROTOCOL.md" and not append: return "PROTOCOL 已鎖定，只能在檔尾追加並寫時間與理由（cat >> …）"
    if s.start and rel == f"{run}/protected.sha256" and not append: return "protected.sha256 只能追加"
    if s.start and os.path.isfile(f"{s.run}/protected.sha256"):
        names = {os.path.realpath(l[66:].strip()) for l in open(f"{s.run}/protected.sha256", errors="replace") if len(l) > 66}
        if r in names: return "受保護的評估檔（protected.sha256）；評估真的有錯，在 PROTOCOL 檔尾追加說明，另存新檔"


def check_bash(text, bg, s, depth=0):
    cmds = [(strip(a), outs, b) for a, outs, b in commands(text)]
    heavy = [a for (a, _), _, _ in cmds if a and os.path.basename(a[0]) not in LIGHT and "=" not in a[0]]
    if (bg and heavy) or any((b or w) and a and os.path.basename(a[0]) not in LIGHT for (a, w), _, b in cmds):
        raise Deny("背景執行", f"長工作一律用 job run，才有登記、關卡與狀態：{S}job run <名稱> -- <指令>（嘗試用 <ID>-A01；診斷 diag-…）。等待用 ScheduleWakeup 加 job status")
    for (a, _), outs, _ in cmds:
        for f in outs:
            why = f not in ("/dev/null", "/dev/stderr", "/dev/stdout") and protected(f, s, append=bool(re.search(r">>\s*['\"]?" + re.escape(f), text)))
            if why: raise Deny("受保護的檔案", f"{f}：{why}")
        if not a: continue
        h, rest = os.path.basename(a[0]), a[1:]; args = [x for x in rest if not x.startswith("-")]
        if h in ("job", "gate", "flow") and ("autoexp" in a[0] or "/" not in a[0]):
            if h == "flow" and args[:1] in (["off"], ["resume"]): raise Deny("停用 hook", "停用 hook 只能由使用者做；使用者可在輸入列打 ! " + S + "flow off")
            continue
        if h in SHELLS | {"eval"}:
            c = rest[rest.index("-c") + 1] if "-c" in rest[:-1] else " ".join(rest) if h == "eval" else None
            if c and depth < 4: check_bash(c, bg, s, depth + 1); continue
            f = args[0] if args else None
        else: f = a[0] if a[0].endswith(".sh") or a[0].startswith(("./", "/")) else None
        if f and os.path.isfile(f) and os.path.getsize(f) < 200_000:
            body = open(f, "rb").read(); head = body[:200].split(b"\n")[0].decode("latin-1"); body = body.decode("utf-8", "replace")
            if head.startswith("#!") and INTERP.search(head[2:]) and not any(t in " ".join(a) for t in s.tools): h = "python3"; args = [f]
            elif (h in SHELLS or f.endswith(".sh")) and re.search(r"target/(release|debug)/|\bcargo run\b|(^|[\s/])(" + "|".join(L["tracked"]) + r")\s", body):
                raise Deny("沒登記的實驗", f"{f} 會跑實驗程式 → {S}job run [-w] <名稱> -- bash {f}（-w 會等它跑完並印結果）")
            elif h in SHELLS or f.endswith(".sh"):
                hit = lang_hits(body, s.tools, os.path.dirname(f) or ".")
                if hit: raise Deny("不是 Rust", f"{f} 裡有 {hit[0]} → 實驗與計算一律用 Rust（exp/src/bin/）")
        if INTERP.fullmatch(h) or re.search(EXT + "$", a[0]):
            code = [x for x in args if re.search(EXT + "$", x)][:1]
            if not (code and PLOT.search(code[0])) and not any(t in " ".join(a) for t in s.tools):
                raise Deny("不是 Rust", "執行期間不用 Python／R：實驗、計算、統計寫成 exp/src/bin/<步驟>.rs，再 cargo build --release；看檔案用 jq、awk、grep；畫圖的檔名用 plot_ 開頭；不能改寫的第三方工具先 gate lang")
        ver = {"--help", "-h", "--version", "-V", "help"} & set(rest)
        if not ver and (re.search(r"target/(release|debug)/[^/]+$", a[0]) or h in L["tracked"] or (h == "cargo" and args[:1] == ["run"])):
            raise Deny("沒登記的實驗", f"實驗程式要經過 job run 才有登記與關卡 → {S}job run [-w] <名稱> -- {' '.join(a)[:120]}（-w 會等它跑完並印結果；嘗試用 <ID>-A01，診斷 diag-…，基線 pre-…）")
        if h in ("pkill", "killall") or (h == "pgrep" and any(re.match(r"-\w*f", x) for x in rest)): raise Deny("用字串比對程序", f"字串比對會比對到自己或別人的程序 → {S}job status 看狀態，job kill <名稱> 停止")
        if h == "git" and args[:1] == ["push"]: raise Deny("對外發表", "執行期間不 push；留給使用者決定")
        if h == "git" and "commit" in args[:3] and os.path.isfile(f"{s.run}/protected.sha256") and s.start:
            import subprocess
            r = subprocess.run(["sha256sum", "-c", "--quiet", f"{s.run}/protected.sha256"], capture_output=True, text=True)
            if r.returncode: raise Deny("評估檔被改過", f"[PROTECTED] {r.stdout.strip()[:300]} → 還原檔案，受影響的嘗試作廢（LOG 記 [PROTECTED]），再 commit")
        edit = args if h in ("tee", "truncate", "touch", "chmod", "dd") or (h in ("sed", "perl") and any(re.match(r"-\w*i", x) for x in rest)) else args[-1:] if h in ("cp", "mv", "ln", "install") else []
        for f in [*edit, *(args[:-1] if h == "mv" else [])]:
            if h == "chmod" and "a-w" in rest: break
            why = protected(f, s, append=h == "tee" and "-a" in rest)
            if why: raise Deny("受保護的檔案", f"{f}：{why}")
        if any(os.path.realpath(a[0]).startswith(os.path.realpath(d) + "/") for d in L.get("protect", [])) and h == "install.sh": raise Deny("受保護的檔案", "執行期間不更新 skill")


def check_file(tool, i, s):
    f = i.get("file_path") or i.get("notebook_path") or ""; old = open(f, errors="replace").read() if os.path.isfile(f) else ""
    if tool == "Edit":
        a, b = i.get("old_string", ""), i.get("new_string", ""); new = old.replace(a, b) if i.get("replace_all") else old.replace(a, b, 1)
    else: new = i.get("content", old)
    rel = os.path.relpath(os.path.realpath(f), os.path.realpath(".")); run = os.path.relpath(os.path.realpath(s.run), os.path.realpath("."))
    why = protected(f, s, append=bool(old) and new.startswith(old))
    if why: raise Deny("受保護的檔案", f"{f}：{why}")
    if rel.startswith(run + "/") and re.search(EXT + "$", f) and not PLOT.search(f): raise Deny("不是 Rust", f"{os.path.basename(f)}：實驗與測試一律用 Rust → {run}/exp/src/bin/；畫圖的檔名用 plot_ 開頭")
    if rel == f"{run}/LOG.md":
        heads = lambda t: re.findall(r"^#{2,4} .{0,12}?(\d{1,2}):(\d{2})", t, re.M); prev = heads(old); now = time.localtime()
        for h, m in heads(new):
            if (h, m) in prev: continue
            d = abs(int(h) * 60 + int(m) - now.tm_hour * 60 - now.tm_min); d = min(d, 1440 - d)
            if d > L["log_minutes"]: raise Deny("時間寫錯", f"標題寫 {h}:{m}，現在是 {time.strftime('%H:%M')} → 用 {S}flow log '<標題>' 加標題，時間由程式填")


def main():
    ev = sys.argv[1]; d = json.load(sys.stdin); act = active()
    if not act: return
    mine = not act["session"] or d.get("session_id") == act["session"]; s = State(act["run"])
    if not mine:
        if ev == "start": print(f"[autoexp] {act['run']} 由另一個 session 進行中，它的檔案與 branch 不要動。使用者要這個 session 接手時才下 {S}flow attach")
        return
    if ev == "pre":
        t, i = d.get("tool_name"), d.get("tool_input") or {}
        try: check_bash(i.get("command", ""), bool(i.get("run_in_background")), s) if t == "Bash" else check_file(t, i, s)
        except Deny as x:
            note_block(s.run, f"hook {x.rule}", i.get("command") or i.get("file_path") or "")
            print(json.dumps({"hookSpecificOutput": {"hookEventName": "PreToolUse", "permissionDecision": "deny", "permissionDecisionReason": f"[autoexp・{x.rule}] {x}"}}, ensure_ascii=False))
    elif ev == "post":   # ScheduleWakeup：記下預定的喚醒時間，stop 用
        i = d.get("tool_input") or {}
        open(f"{s.run}/gates/wake", "w").write("0" if i.get("stop") else str(time.time() + min(3600, max(60, float(i.get("delaySeconds") or 0)))))
    elif ev in ("start", "prompt"):
        if ev == "prompt" and "/autoexp" not in (d.get("prompt") or ""): return
        stage, todo = next_step(s); print(f"[autoexp {os.path.basename(s.run)}] 階段：{stage}。現在做：{todo[0]}" + "".join(f"\n之後：{x}" for x in todo[1:5]) + f"\n（隨時用 {S}flow next 看下一步；先讀 {s.run}/ 的 README、PROTOCOL、SURPRISES、LOG 尾段）")
    elif ev == "stop" and s.start and not d.get("stop_hook_active"):
        w = f"{s.run}/gates/wake"
        if os.path.isfile(w) and float(open(w).read() or 0) > time.time(): return
        stage, todo = next_step(s)
        print(json.dumps({"decision": "block", "reason": f"[autoexp] 還在{stage}，而且沒有排下一次喚醒，停下來就不會再繼續。現在做：{todo[0]}。真的只是在等工作時，先用 ScheduleWakeup（prompt 照 /loop 給的）再停"}, ensure_ascii=False))


try: main()
except Exception:
    try:
        r = active()["run"]; os.makedirs(f"{r}/gates", exist_ok=True); open(f"{r}/gates/hook_errors.log", "a").write(f"{time.strftime('%F %T')} {sys.argv[1:]}\n{traceback.format_exc()}\n")
    except Exception: pass
    print("autoexp hook 出錯，已放行；見 gates/hook_errors.log", file=sys.stderr); sys.exit(1)
