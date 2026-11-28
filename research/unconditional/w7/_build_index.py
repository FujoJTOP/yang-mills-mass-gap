import os, re, io, json, time
DOCS = "docs"
rows = []
for fn in sorted(os.listdir(DOCS)):
    if not fn.endswith(".md"): continue
    p = os.path.join(DOCS, fn)
    try:
        with io.open(p, encoding="utf-8", errors="replace") as f:
            head = f.read(6000)
        with io.open(p, encoding="utf-8", errors="replace") as f:
            whole = f.read()
    except Exception as e:
        rows.append(dict(file=fn, title="", goal="", date="", retract="?", correction="?", lines=0, note="READ-ERR"))
        continue
    # title = first '# ' heading
    m = re.search(r'^#\s+(.+)$', head, re.M)
    title = m.group(1).strip()[:90] if m else ""
    g = re.search(r'goal-[0-9a-f]{8}', head)
    goal = g.group(0) if g else ""
    retr = bool(re.search(r'撤回|RETRACT|retract', whole))
    corr = bool(re.search(r'更正|CORRECTION|correction', whole))
    nlines = whole.count("\n") + 1
    mt = time.strftime("%Y-%m-%d %H:%M", time.localtime(os.path.getmtime(p)))
    rows.append(dict(file=fn, title=title, goal=goal, date=mt,
                     retract=("Y" if retr else ""), correction=("Y" if corr else ""),
                     lines=nlines, note=""))
# write TSV
with io.open("docs/INDEX-ALL-DOCS.tsv", "w", encoding="utf-8") as f:
    f.write("file\tdate\tgoal\tretract\tcorrection\tlines\ttitle\n")
    for r in rows:
        f.write("\t".join([r["file"], r["date"], r["goal"], r["retract"], r["correction"], str(r["lines"]), r["title"]]) + "\n")
# summary by goal
from collections import Counter, defaultdict
gc = Counter(r["goal"] or "(no-goal)" for r in rows)
with io.open("docs/INDEX-BY-GOAL.txt", "w", encoding="utf-8") as f:
    f.write("=== docs 按 goal 分组（813 个 .md 的机器扫描，%s）===\n\n" % time.strftime("%Y-%m-%d %H:%M"))
    for g, c in gc.most_common():
        f.write("%-12s %4d 个文件\n" % (g, c))
        for r in rows:
            if (r["goal"] or "(no-goal)") == g:
                f.write("    %-62s %s %s%s  %s\n" % (r["file"], r["date"], 
                        "[撤回]" if r["retract"] else "", "[更正]" if r["correction"] else "", r["title"]))
        f.write("\n")
print("[wrote docs/INDEX-ALL-DOCS.tsv  (%d rows)]" % len(rows))
print()
print("=== 按 goal 分组 ===")
for g, c in gc.most_common():
    print("  %-12s %4d" % (g, c))
print()
print("=== 撤回文件 %d 个 / 更正文件 %d 个 ===" % (
    sum(1 for r in rows if r["retract"]), sum(1 for r in rows if r["correction"])))
