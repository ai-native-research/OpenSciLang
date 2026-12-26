import json, sys, re
from collections import Counter
sys.stdout.reconfigure(encoding="utf-8")
c = json.load(open(sys.argv[1], encoding="utf-8"))
for t in sys.argv[2:]:
    cnt = {"H": Counter(), "HD": Counter()}
    for p, ls in c:
        for l in ls:
            for i, ch in enumerate(l):
                if ch == t:
                    cnt["HD" if p.startswith("HD") else "H"][l[i-1] if i else "^"] += 1
    print(t, {k: dict(v.most_common(6)) for k, v in cnt.items()})
