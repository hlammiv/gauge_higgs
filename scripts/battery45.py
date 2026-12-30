#!/usr/bin/env python3
"""battery45.py: starts from deconfined lattices for T = 8, and T = 5 for Sigma(72x3) with the 4-term action. Writes p45_lenore.jobs (small deconfined lattices, rest of p44, T = 5), p41_a_lenore.jobs (third and fourth copy at T = 8 now deconfined starts), p42_a_lenore.jobs (16-term action, 16 deconfined starts)."""
import re
P = open("stage39/P4.txt").read().strip(); F = open("stage36/FINAL_S216.txt").read().strip(); h = "build/la/heff"; o = []
for g, l, c, s in (("S216p", "15x5", P, 1.05), ("S216p", "12x8", P, 1.2), ("S216n", "12x8", F, 1.2), ("S648p", "12x8", P, 1.03), ("S1080p", "12x8", P, 1.02)):
    for k in (1, 2): n = f"sd_{g}_{l}_{k}"; o.append(f"{n}|1|OC_POLY=4 OC_SAVE=stage41/{n}.cfg {h} {g[:-1]} {l} {c} {s} hot 1000 1000 {450+k}")
o += [l.strip() for l in open("p44_lenore.jobs") if "_1.006_" in l]
w = lambda sd: f"while [ ! -s {sd} ]; do sleep 10; done; sleep 2; "
for r, st in ((1, "r"), (2, "r"), (1, "c"), (2, "c")):
    for s in ("0.92", "0.935", "0.95", "0.965", "0.98"):
        n = f"D_S216p_15x5_{s}_{st}{r}"; sd = f"stage41/sd_S216p_15x5_{r}.cfg"; o.append(f"{n}|1|{w(sd) if st == 'c' else ''}OC_POLY=4 {h} S216 15x5 {P} {s} {sd if st == 'c' else 'hot'} 1500 12000 {460+r+10*(st == 'c')}")
for r in range(1, 7):
    for s in ("0.935", "0.965"): o.append(f"T_S216p_12_{s}_r{r}|1|OC_TOR=4 OC_TORN=4,12,25 OC_GLB=1 {h} S216 12 {P} {s} hot 2000 8000 {480+r}")
open("p45_lenore.jobs", "w").write("\n".join(o)+"\n")
t = []
for l in open("p41_a_lenore.jobs"):
    m = re.match(r"D_(S\d+p)_24x8_([\d.]+)_r([34])\|", l)
    if m: g, s, r = m.groups(); sd = f"stage41/sd_{g}_12x8_{int(r)-2}.cfg"; l = l.replace(f"_r{r}|", f"_c{r}|").replace(f"_r{r}.cfg", f"_c{r}.cfg").replace(" hot ", f" {sd} ").replace("|1|", "|1|"+w(sd))
    t.append(l)
open("p41_a_lenore.jobs", "w").write("".join(t)); o = []
for r in range(1, 5):
    for s in ("1.06", "1.075", "1.09", "1.11"): n = f"D_S216n_24x8_{s}_c{r}"; o.append(f"{n}|1|OC_POLY=4 OC_SAVE=stage42/{n}.cfg {h} S216 24x8 {F} {s} stage41/sd_S216n_12x8_{(r-1)%2+1}.cfg 1500 8000 {490+r}")
open("p42_a_lenore.jobs", "w").write("\n".join(o)+"\n")
