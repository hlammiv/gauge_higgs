#!/usr/bin/env python3
"""Free energy of cooled ordered states at coupling scale 1, per site, without the gauge factor ln|H|: E(inf) + int_1^inf (E(inf)-E(s)) ds, E = sum c n <O>; runs <prefix>_<scale>.out started from the cooled state.  crystal_fe.py <unfrozen value> <prefixes>"""
import sys, glob, re, numpy as np
nk = np.repeat([6., 12., 48., 16.], 5); ref = float(sys.argv[1])
for p in sys.argv[2:]:
    P = []
    for f in glob.glob(p+"_[0-9]*.out"):
        t = open(f).read()
        if "ms/sweep" not in t: continue
        s, c = re.search(r"beta=(\S+) c=(\S+)", t).groups(); c = np.array(c.split(","), float); X = np.array([l.split()[1:21] for l in t.split("\n") if l.startswith("OPS")], float); P.append((float(s), (X @ (c*nk)).mean()))
    s, E = np.array(sorted(P)).T; Em = E.max(); I = np.sum(np.diff(s)*((Em-E[1:])+(Em-E[:-1]))/2); print(f"{p.split('/')[-1]:12s} E(1) {E[0]:.2f} E(inf) {Em:.2f} entropy part {I:.2f}  total {Em+I:.2f}  unfrozen - crystal {ref-Em-I:+.2f}   E(s):", E.round(2))
