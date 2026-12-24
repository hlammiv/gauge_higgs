#!/usr/bin/env python3
"""One-link cluster action: hot/cold scans around the freezing line of the full Higgs theory. oneclu_scan.py jobs <L> <therm> <meas> | ana <L>"""
import sys, csv, glob, re, numpy as np
NM = {"S108": "Sigma(36x3)", "S216": "Sigma(72x3)", "S648": "Sigma(216x3)", "S1080": "Sigma(360x3)"}; KS = {"S108": [5, 4, 3.5, 3, 2.5], "S216": [5, 4, 3.5, 3], "S648": [5, 4, 3.5, 3], "S1080": [6, 5, 4, 3.5]}
full = {}
for z in csv.DictReader(open("results/betac_all.csv")): full.setdefault((z["group"], float(z["kappa"])), []).append(float(z["beta_c"]))
fc = lambda g, k: np.mean(full[NM[g], k]) if (NM[g], k) in full else np.nan
r = lambda g, k: float(re.search(r"# r (\S+)", open(f"stage28/r_{g}_k{k:g}.out").read())[1])
if __name__ == "__main__":
    L = int(sys.argv[2])
    if sys.argv[1] == "jobs":
        for f in np.arange(.8, 1.21, .04):
            for g in KS:
                for k in KS[g]:
                    for s in ("hot", "cold"): b = fc(g, k)*f; print(f"o_{g}_L{L}_k{k:g}_b{b:.3f}_{s}|1|build/oneclu {g} {L} {k:g} {r(g, k)} {b:.3f} {s} {sys.argv[3]} {sys.argv[4]} 5")
    else:
        for g in KS:
            for k in KS[g]:
                d = {}
                for f in glob.glob(f"stage28/o_{g}_L{L}_k{k:g}_b*.out"):
                    m = re.search(r"_b([\d.]+)_(hot|cold)", f); l = [x for x in open(f) if x[0].isdigit()]
                    if l: d.setdefault(float(m[1]), {})[m[2]] = float(l[0].split()[0])
                print(f"{g} kappa {k:g}, full theory freezes at {fc(g, k):.3f}: beta a_hot/a_cold", " ".join(f"{b:.2f}:{v.get('hot', np.nan):.2f}/{v.get('cold', np.nan):.2f}" for b, v in sorted(d.items())))
