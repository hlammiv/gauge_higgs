#!/usr/bin/env python3
"""Checks of a tuned action. battery.py <group> <tag> <couplings> -> p29_<tag>.jobs: b on 8^4 at three strengths, slow coolings on 3^4, 4^4 (two each doubled lattice melting runs with term averages), hot runs at 1.04, free energy."""
import sys
G, t, c = sys.argv[1:4]; j = []
for s in (.96, 1, 1.03): j.append(f"QN_{t}_{s}|1|OC_TS=200 OC_LOOPS=4 build/la/heff {G} 8 {c} {s} hot 150 1000 6\n")
for L, n, k in ((4, 12000, 6), (3, 30000, 4)):
    for s in range(1, k+1): j.append(f"QX_{t}_L{L}_s{s}|1|LA_OPS=1 OC_LOOPS=10 LA_RAMP=0.8:4 OC_SAVE=stage29/QX_{t}_L{L}_s{s}.cfg build/la/heff {G} {L} {c} 1 hot {n} 40 {s} && LA_OPS=1 OC_LOOPS=10 OC_TS=150 build/la/heff {G} {2*L} {c} 1 stage29/QX_{t}_L{L}_s{s}.cfg 600 900 {s}\n")
j += [f"FQ{t}_{s}|1|LA_OPS=1 OC_LOOPS=3 build/la/heff {G} 6 {c} {s} hot 60 90 7\n" for s in (.05, .1, .2, .3, .4, .5, .6, .7, .8, .9, 1, 1.03)]
open(f"p29_{t}.jobs", "w").writelines(j)
