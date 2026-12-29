#!/usr/bin/env python3
"""comp_build.py <group> <gap known> <gap cooled>: ordered states for loop_opt.py LO_X from the stage36 K_/A_ runs: averages of the 20 terms (last half) of every state that is still ordered (plaquette above the hot run by .03); a known state is taken at the smallest strength where it survives."""
import sys, glob, numpy as np
g, gk, gc = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
def ops(f): x = np.array([l.split()[1:21] for l in open(f) if l.startswith("OPS")], float); return x[len(x)//2:].mean(0) if len(x) else None
hot = ops(f"stage36/H_{g}.out"); out = {}
for f in sorted(glob.glob(f"stage36/K_{g}_*.out")+glob.glob(f"stage36/A_{g}_*.out")):
    o = ops(f); n = f.split("/")[-1][:-4]; k = n.rsplit("_", 1)[0] if n[0] == "K" else n; ok = o is not None and o[0] > hot[0]+.03
    print(n, "plaq", None if o is None else round(o[0], 3), "ordered" if ok else "melted", "hot %.3f" % hot[0], file=sys.stderr)
    if ok and k not in out: out[k] = (gk if n[0] == "K" else gc, o)
open(f"stage36/comp_{g}.txt", "w").writelines(" ".join(["%.3f" % d]+["%.6f" % x for x in o])+"\n" for d, o in out.values()); print(g, len(out), "competitors:", *out)
