#!/usr/bin/env python3
"""List for scripts/pool.py: every group at four spacings in a small (L sqrt(sigma) about 3.4) and a large box (about 4.2), 20 chains per point -> stage44/pool.jobs, table stage44/points.txt.
Thermalisation = first parts of each chain (drop sweeps), then 20000 to 30000 measured sweeps per chain."""
P4 = open("stage39/P4.txt").read().strip(); S16 = open("stage29/FINAL_S108.txt").read().strip(); T2 = open("stage30/FINAL_2T.txt").read().strip()
G = {"2T": ("2T", T2, 17.5, 3300, 20000, -.15), "2O": ("2O", "1", 5.2, 3300, 20000, -.15), "2I": ("2I", "1", 6.7, 3300, 20000, -.15), "S108": ("S108", S16, 37, 6000, 30000, 0), "S216p": ("S216", P4, 33, 4000, 24000, 0), "S648p": ("S648", P4, 54, 5000, 28000, 0), "S1080p": ("S1080", P4, 57, 2500, 20000, 0)}
# strength, a sqrt(sigma) (measured or estimated ~), small box, large box; 0 = already covered by other runs
PT = {"2T": ((".98", .327, 10, 13), ("1.03", .269, 0, 16), ("1.1", .232, 0, 18), ("1.24", .186, 0, 23)),
      "2O": (("2.37", .280, 0, 15), ("2.42", .234, 0, 0), ("2.5", .1746, 0, 24), ("2.6", .133, 24, 32)),
      "2I": (("2.37", .288, 0, 15), ("2.43", .238, 0, 18), ("2.51", .179, 0, 24), ("2.6", .137, 24, 32)),
      "S108": ((".95", .341, 10, 13), (".98", .295, 12, 14), ("1.02", .270, 13, 16), ("1.06", .25, 14, 17)),
      "S216p": ((".95", .30, 11, 14), (".9864", .269, 13, 16), ("1.0171", .233, 14, 18), ("1.1008", .208, 16, 20)),
      "S648p": ((".865", .31, 11, 14), (".8843", .280, 12, 15), (".9009", .2576, 13, 16), (".9434", .22, 15, 19)),
      "S1080p": ((".8753", .286, 12, 15), (".89", .2554, 13, 16), (".9259", .2255, 15, 19), (".9418", .201, 17, 21))}
out, tab, seed, tot = [], [], 1000, 0
for f, a in (("p48_2O_old.jobs", "1453414"), ("p48_2T_old.jobs", "")):   # chains prepared earlier, stage43, names and seeds unchanged
    for l in open(f):
        c = l.split("chain.sh ")[1].split(); us = G[c[1]][2]; out.append(f"stage43 {c[0]} {c[1]} {c[2]} {c[3]} {c[4]} {c[5]} {int(c[6])*int(c[7])} {c[6]} {c[8]} {c[9]} -.3 {us} {a}")
for g, pts in PT.items():
    grp, cp, us, th, ms, pr = G[g]
    for s, a, *Ls in pts:
        sm = "8,24,50" if a < .16 else "5,14,30" if a < .26 else "4,12,25"; s = s if s[0] != "." else "0"+s; h = int(th*(1.4 if a < .16 else 1))
        for L in Ls:
            if not L: continue
            sec = us*1e-6*L**4; spp = max(480, min(5000, int(1.7*3600/sec)//80*80)); spp = spp//80*80; n = f"G_{g}_{L}_{s}"; T = (h+ms+79)//80*80; ch = T*sec/3600*20; tot += ch
            tab.append(f"{n:22s} L {L:2d} a_sqrt_sigma {a:.3f} box {a*L:.2f} drop_sweeps {h} sweeps {T} part {spp} core_h {ch:.0f}")
            for i in range(1, 21): seed += 1; out.append(f"stage44 {n}_x{i} {grp} {L} {cp} {s} 0 {T} {spp} {seed} {sm} {pr} {us}")
open("stage44/pool.jobs", "w").write("\n".join(out)+"\n"); open("stage44/points.txt", "w").write("\n".join(tab)+f"\ntotal {tot:.0f} core h\n"); print("\n".join(tab)); print("total %.0f core h, %d chains" % (tot, len(out)))
