import sys, collections
D = collections.defaultdict(dict)
for f in sys.argv[1:]:
    for l in open(f):
        t = l.split()
        if len(t) > 9: D[t[1], float(t[4]), float(t[6])][t[0]] = float(t[9])
for g, k in sorted({(a, b) for a, b, c in D}): print(g, k, " ".join(f"{b:g}:{D[g,k,b].get('hot', 9):.3f}/{D[g,k,b].get('cold', 9):.3f}" for a, kk, b in sorted(D) if (a, kk) == (g, k)))
