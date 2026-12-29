#!/usr/bin/env python3
"""battery39b.py: 4-term action (stage39/P4.txt). (1) Sigma(72x3): cold crystals held at s = 1.08, 1.2 without a ramp; free-energy series on 6^4. (2) the same couplings on S108, S648, S1080: hot 8^4 over strengths, known ordered states."""
h = "build/la/heff"; c = open("stage39/P4.txt").read().strip(); o = "OC_TS=250"
for L in (3, 4):
    for a in (1, 2, 3):
        for s in (1.08, 1.2): print(f"Q_cry_L{L}_{a}_{s}|1|{o} {h} S216 {2*L} {c} {s} stage39/C_P4_L{L}_{a}.c.cfg 0 2500 5")
for g, S in (("S108", (.9, 1, 1.08, 1.16)), ("S648", (.9, 1, 1.1, 1.2, 1.3)), ("S1080", (.9, 1, 1.1, 1.2, 1.3))):
    for s in S: print(f"Q_{g}_hot8_{s}|1|{o} OC_LOOPS=5 {h} {g} 8 {c} {s} hot 500 1200 6")
    e = "QX_b36_L4_s6.cfg" if g == "S108" else f"EM_{g}_QX_b36_L4_s6.h.cfg"
    for s in S[1::2]: print(f"Q_{g}_ord4_{s}|1|{o} {h} {g} 8 {c} {s} stage29/{e} 0 2500 6")
for i in range(1, 25): s = round(.05*i, 2); print(f"N216P4_{s}|1|LA_OPS=1 OC_LOOPS=4 {h} S216 6 {c} {s} hot 400 1200 3")
