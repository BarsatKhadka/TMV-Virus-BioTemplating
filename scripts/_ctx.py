import re
import sys
f, *toks = sys.argv[1:]
t = re.sub(r"\s+", " ", open(f, encoding="utf-8").read())
for tok in toks:
    for m in re.finditer(tok, t):
        a, b = max(0, m.start() - 330), min(len(t), m.end() + 330)
        print("#####", tok, "@", m.start())
        print(t[a:b])
        print()
