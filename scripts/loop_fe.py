#!/usr/bin/env python3
"""Free energy of the unfrozen state against the frozen one, per site, for a loop action: 3 ln|H| + int_0^1 ds sum c n <O>(s) - sum c n O(frozen). Positive: unfrozen wins.
Frozen side without its excitations (their contribution favours the frozen state).  loop_fe.py <|H|> <name> (stage29/<name>_<scale>.out, LA_OPS runs)"""
import sys, glob, re, numpy as np
nh, nm = int(sys.argv[1]), sys.argv[2]; nk = np.repeat([6., 12., 48., 16.], 5); fr = np.tile([1., 1., 0., 1., 1.], 4); P = []
for f in glob.glob(f"stage29/{nm}_*.out"):
    t = open(f).read()
    if "ms/sweep" not in t: continue
    s, c = re.search(r"beta=(\S+) c=(\S+)", t).groups(); c = np.array(c.split(","), float); c = np.append(c, np.zeros(20-len(c))); X = np.array([l.split()[1:21] for l in t.split("\n") if l.startswith("OPS")], float); e = X @ (c*nk); P.append((float(s), e.mean(), e.std()/len(e)**.5, X[:, 0].mean()))
P.sort(); s, e, d, p = map(np.array, zip(*P)); s = np.append(0, s); e = np.append(0, e)
# value at s = 0 from random elements: only |tr|^2 and delta terms survive
e[0] = 2*e[1]-e[2] if len(e) > 2 else 0; S = c@(nk*fr); from_ = np.concatenate([[0], np.cumsum(np.diff(s)*(e[1:]+e[:-1])/2)])
for a, b, g, q in zip(s[1:], e[1:], from_[1:], p): print("scale %.2f plaq %.3f E %.3f  unfrozen - frozen %+.3f per site" % (a, q, b, 3*np.log(nh)+g-a*S))
