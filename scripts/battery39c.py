#!/usr/bin/env python3
"""battery39c.py: 4-term action (stage39/P4.txt) on S648 and S1080: 12^4 ratios, fresh crystals held without a ramp, known 3^4 state, free-energy series."""
h = "build/la/heff"; c = open("stage39/P4.txt").read().strip(); o = "OC_TS=250"
G = (("S648", (.85, .95, 1.03, 1.1, 1.17), (1, 1.17, 1.3)), ("S1080", (.8, .9, 1, 1.1), (1, 1.2, 1.4)))
for g, S, H in G:
    for s in S: print(f"U_{g}_hot12_{s}|1|{o} OC_LOOPS=5 {h} {g} 12 {c} {s} hot 800 1700 6")
for g, S, H in G:
    print(f"U_{g}_ordL3|1|{o} {h} {g} 6 {c} {H[1]} stage29/EM_{g}_QX_b36_L3_s2.h.cfg 0 3000 6"); print(f"U_{g}_ordL4|1|{o} {h} {g} 8 {c} {H[2]} stage29/EM_{g}_QX_b36_L4_s6.h.cfg 0 2500 6")
    for L, n in ((3, 20000), (4, 9000)):
        for a in (1, 2, 3): x = f"stage39/U_{g}_L{L}_{a}.c.cfg"; print(f"U_{g}_cry_L{L}_{a}|1|LA_RAMP=0.8:4 OC_SAVE={x} {h} {g} {L} {c} 1 hot {n} 10 {a}; for s in {' '.join(map(str, H))}; do echo BACK $s; {o} {h} {g} {2*L} {c} $s {x} 0 1500 5; done")
    for i in range(1, 13): s = round(.1*i, 2); print(f"N{g}P4_{s}|1|LA_OPS=1 OC_LOOPS=4 {h} {g} 6 {c} {s} hot 300 800 3")
