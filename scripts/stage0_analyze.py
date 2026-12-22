#!/usr/bin/env python3
"""Stage 0 gate: which Higgs orbit does each branch sit on?  stage0_analyze.py <dir with s0_*.out>
V2_n8 = 0 on the 2T orbit, 4/21 on the m=0 (U(1)) orbit. slope = plaq/beta at beta=0.4 (1/4 finite H, 1/2 U(1))."""
import glob, os, re, sys
d = sys.argv[1]; U1 = 4 / 21
def orbit(v): return "U1" if abs(v - U1) < .02 else "2T" if v < .02 else "??"
R = {}
for f in glob.glob(d + "/s0_*.out"):
    m = re.match(r"s0_L(\d+)_k(\d+)_(\w+)_(cold|hot)", os.path.basename(f))
    rows = [list(map(float, l.split())) for l in open(f) if l[:1].isdigit()]
    R[int(m[1]), int(m[2]), m[3], m[4]] = (sorted(rows), "ANNEAL DONE" in open(f).read())
for k, (rows, done) in sorted(R.items()):
    print(f"\nL={k[0]} kappa={k[1]} pot={k[2]} start={k[3]}" + ("" if done else "   ** INCOMPLETE **"))
    print("  beta   plaq(err)        tau   L_link   V2_n8(err)       orbit")
    for r in rows:
        print(f"  {r[0]:.1f}  {r[1]:.4f}({r[5]:.4f})  {r[6]:5.1f}  {r[2]:.4f}  {r[11]:.4f}({r[12]:.4f})  {orbit(r[11])}")
print("\nSUMMARY  orbit by beta (low->high) and low-beta slope")
for k, (rows, _) in sorted(R.items()):
    s = f"{rows[0][1] / rows[0][0]:.3f}" if rows and rows[0][0] == .4 else "  -  "
    print(f"  L={k[0]} k={k[1]:2d} {k[2]:3s} {k[3]:4s} slope={s}  " + " ".join(orbit(r[11]) for r in rows))
