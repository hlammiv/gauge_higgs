#!/usr/bin/env python3
"""battery39.py <out folder>: checks of the reduced actions T10, P6, P4 (stage39/*.txt) for Sigma(72x3), jobs on stdout: hot 12^4 (three Creutz ratios), known ordered states, half ordered lattices, fresh coolings."""
import sys
h, d = "build/la/heff", "stage39"
for t in ("P4", "P6", "T10"):
    c = open(f"{d}/{t}.txt").read().strip(); o = "OC_TS=500"; assert float(c.split(",")[5]) > 0
    for s in (.9, 1, 1.08, 1.16): print(f"R_{t}_hot12_{s}|1|{o} OC_LOOPS=5 {h} S216 12 {c} {s} hot 1000 2000 6")
    for s in (1, 1.08, 1.16, 1.2): print(f"R_{t}_ordL4_{s}|1|{o} OC_LOOPS=5 {h} S216 8 {c} {s} stage29/EM_S216_QX_b36_L4_s6.h.cfg 0 5000 6")
    for s in (1, 1.16): print(f"R_{t}_ordL3_{s}|1|{o} {h} S216 6 {c} {s} stage29/EM_S216_QX_b36_L3_s2.h.cfg 0 5000 6")
    for s in (1.08, 1.2): print(f"R_{t}_half_{s}|1|{o} {h} S216 8 {c} {s} stage36/hh1.cfg 0 3600 6")
    for L, n in ((3, 20000), (4, 9000)):
        for a in (1, 2, 3): x = f"{d}/C_{t}_L{L}_{a}"; print(f"R_{t}_cool_L{L}_{a}|1|LA_RAMP=0.8:4 OC_SAVE={x}.c.cfg {h} S216 {L} {c} 1 hot {n} 10 {a}; LA_RAMP=2:1.2 OC_SAVE={x}.cfg {h} S216 {2*L} {c} 1 {x}.c.cfg 1500 20 4; echo BACK; {o} {h} S216 {2*L} {c} 1 {x}.cfg 0 5000 4")
