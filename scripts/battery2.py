#!/usr/bin/env python3
"""Strict checks. battery2.py <group> <tag> <coupling file> <strengths a,b,c> <seed cfg files ...> -> p29_<tag>.jobs
SA: fresh coolings (3^4, 4^4), annealed on the doubled lattice from 2 to 1.2, then strength 1 (after BACK). SO: given ordered states at strength 1. HN: long unfrozen runs, 8^4 and 12^4."""
import sys, os, numpy as np
G, t, f, ss = sys.argv[1:5]; c = open(f).read().strip(); j = []; h = "build/la/heff"
for s in ss.split(","): j += [f"HN12_{t}_{s}|1|OC_TS=200 OC_LOOPS=5 {h} {G} 12 {c} {s} hot 600 800 6\n", f"HN_{t}_{s}|1|OC_TS=500 OC_LOOPS=5 {h} {G} 8 {c} {s} hot 1000 4000 6\n"]
for x in sys.argv[5:]: L = int(np.fromfile(x, np.int32, 2)[0]); j.append(f"SO_{t}_{os.path.basename(x)[:-4]}|1|OC_TS=300 {h} {G} {L if L > 4 else 2*L} {c} 1 {x} 0 3000 5\n")
for L, n, k in ((3, 20000, 3), (4, 9000, 3)):
    for s in range(1, k+1): b = f"stage29/SA_{t}_L{L}_s{s}"; j.append(f"SA_{t}_L{L}_s{s}|1|LA_RAMP=0.8:4 OC_SAVE={b}.c.cfg {h} {G} {L} {c} 1 hot {n} 10 {s}; LA_RAMP=2:1.2 OC_SAVE={b}.cfg {h} {G} {2*L} {c} 1 {b}.c.cfg 1500 20 4; echo BACK; OC_TS=300 {h} {G} {2*L} {c} 1 {b}.cfg 0 2400 4\n")
open(f"p29_{t}.jobs", "w").writelines(j); print(len(j), "jobs")
