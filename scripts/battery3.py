#!/usr/bin/env python3
"""battery3.py <opt log> <tag> <iterations a,b,c>: checks of tuning steps for Sigma(36x3), jobs on stdout: hot 12^4 at three strengths (three Creutz ratios), known ordered states and two fresh coolings on 8^4. A negative linear rectangle is refused."""
import sys, re
h = "build/la/heff"; I = {}
for l in open(sys.argv[1]):
    m = re.match(r"IT (\d+) .* C (\S+)", l)
    if m and "FROZEN" not in l: I[int(m[1])] = m[2]
t = sys.argv[2]
for i in map(int, sys.argv[3].split(",")):
    if i not in I or float(I[i].split(",")[5]) < 0: continue
    c = I[i]; n = f"{t}{i}"; o = "OC_TS=500"
    for s in (.94, 1, 1.06): print(f"B_{n}_hot12_{s}|1|{o} OC_LOOPS=5 {h} S108 12 {c} {s} hot 2000 3000 6")
    print(f"B_{n}_ordL4|1|{o} {h} S108 8 {c} 1 stage29/QX_b36_L4_s6.cfg 0 6000 6"); print(f"B_{n}_ordL3|1|{o} {h} S108 6 {c} 1 stage29/QX_b36_L3_s2.cfg 0 6000 6")
    for a in (1, 2): x = f"stage38/C_{n}_{a}"; print(f"B_{n}_cool{a}|1|LA_RAMP=0.8:4 OC_SAVE={x}.c.cfg {h} S108 4 {c} 1 hot 9000 10 {a}; LA_RAMP=2:1.2 OC_SAVE={x}.cfg {h} S108 8 {c} 1 {x}.c.cfg 1500 20 4; echo BACK; {o} {h} S108 8 {c} 1 {x}.cfg 0 5000 4")
