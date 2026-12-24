#!/usr/bin/env python3
"""Stage 26 job lists. (A) better crystals for 2O, 2I, Sigma(36x3): longer second coolings of the three lowest states per r, slow hot coolings on 4^4, other periods (3, 5, 6). Output in stage25/gs, read by heff_ground.py ana.
(B) flux-rich state of 2O, 2I on 12^4 and 16^4: hot and crystal starts across the first jump and the crystal line, with structure factors. Output in stage26/."""
import glob, re, random
d = "stage25/gs"; RS = {"2O": [2, 2.5, 3, 3.5, 4, 4.5, 5, 5.7, 6.3], "2I": [0, .5, 1, 2, 3, 4, 5, 5.7], "S108": [0, .5, 1, 1.3, 1.6, 2, 2.4]}
def job(g, L, r, s, ramp, start, sw): n = f"{g}_L{L}_r{r:g}_s{s}"; return f"{n}|1|HE_B1={r:g} HE_B2=1 HE_RAMP={ramp} HE_STRUCT=1 HE_SAVE={d}/{n}.cfg build/heff {g} {L} 1 1 {start} {sw} 50 {9000+s}"
A, O = [], []
for g, rs in RS.items():
    P = []; su2 = g[0] == "2"; hot = "0.4:4" if su2 else "1.2:5"; T0 = [.6, .75, .9, 1.1] if su2 else [1.7, 2.1, 2.5, 3]
    for f in glob.glob(f"{d}/{g}_L4_r*_s*.out"):
        t = open(f).read()
        if "ms/sweep" in t and glob.glob(f[:-4]+".cfg"): v = [float(x) for x in next(l for l in t.split("\n") if re.match(r"-?\d", l)).split()]; P.append((round(v[0], 3), round(v[3], 3), f[:-4]))
    for r in rs:
        best, seen = [], set()
        for a, x, c in sorted(P, key=lambda p: r*p[0]-p[1]):
            if (a, x) not in seen and a > .1: seen.add((a, x)); best.append(c)
        for i, c in enumerate(best[:3]):
            for j, t in enumerate(T0): A.append(job(g, 4, r, 500+10*i+j, f"{t}:{2.5*t:g}", c+".cfg", 200000))
        for s in range(600, 608): A.append(job(g, 4, r, s, hot, "hot", 300000 if su2 else 200000))
        for s in range(600, 606): O.append((job(g, 3, r, s, hot, "hot", 100000), "s"))
        for s in range(600, 604): O.append((job(g, 5, r, s, hot, "hot", 150000), "s")); O.append((job(g, 6, r, s, hot, "hot", 200000), "l"))
random.seed(1); random.shuffle(A); random.shuffle(O)
J = {"2O": [(.293, 2.468, 2.96), (.473, 3.24, 3.81), (.675, 4.04, 4.38), (1.0, 5.237, 5.19)], "2I": [(.139, 2.476, 3.08), (.263, 3.58, 4.34), (.375, 4.56, 5.5), (.65, 6.908, 8.07)]}; B = []
for g, js in J.items():
    for k, j, c in js:
        for L, bs, sw in ((12, [j*f for f in (.96, .98, .99, 1, 1.01, 1.02, 1.04, 1.07)]+[c*.99, c*1.03], 8000), (16, [j*f for f in (.98, 1, 1.02, 1.05)], 6000)):
            if L == 16 and k in (.473, .263, 1.0, .65): continue
            for b in bs:
                for s, w in (("hot", "hot"), ("cry", f"stage25/cryb/{g}_c2.cfg")): B.append((L, f"f_{g}_L{L}_k{k:g}_b{b:.3f}_{s}|1|HE_TS=250 HE_STAG=20 build/heff {g} {L} {k:g} {b:.3f} {w} 1000 {sw} 61"))
B = [b for _, b in sorted(B, key=lambda t: t[0])]
w = lambda n, l: (open(n, "w").write("\n".join(l)+"\n"), print(n, len(l)))
w("p26_cool4.jobs", A); w("p26_cool6.jobs", [o for o, t in O if t == "l"]); w("p26_cool35.jobs", [o for o, t in O if t == "s"]); w("p26_flux.jobs", B)
