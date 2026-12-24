#!/usr/bin/env python3
"""All measured freezing couplings of the locked models, regenerated from raw output -> results/betac_all.csv, results/betac_infinity.csv. See docs/matching_reference.md.
Values marked source=docs are read from the named stage document because their analysis is spread over several passes."""
import csv, os, re, subprocess
def run(*a, **e): return subprocess.run(["python3", *a], capture_output=True, text=True, env=dict(os.environ, **e)).stdout
N = {"2T": "2T", "2O": "2O", "2I": "2I", "S108": "Sigma(36x3)", "S216": "Sigma(72x3)", "S648": "Sigma(216x3)", "S1080": "Sigma(360x3)"}; R = []; F = []
num = r"([\d.]+)\(([\d.]+)\)"
def add(g, k, L, b, s, m, src): R.append((N[g], float(k), L, float(b), float(s), m, src))
def inf(g, o, src):
    m = re.search(r"quartic ([\d.]+) \+- ([\d.]+) \[fit ([\d.]+), \|quartic-cubic\| ([\d.]+), L ([\d.]+)\] c=([\d.]+).*RESULT", o); F.append((N[g], "Higgs, kappa->infinity", "8^4", *m.groups(), src))
for g, d, p, b0 in (("2T", "stage10", "s10", "6"), ("2O", "stage12", "s12", "8.8"), ("S108", "stage15", "S108", "6"), ("S216", "stage15", "S216", "6.5"), ("S648", "stage15", "S648", "8")):
    o = run("scripts/global_analyze.py", g, d, p, b0); inf(g, o, "scripts/global_analyze.py")
    for L, k, b, s in re.findall(r"L=(\d) kappa=([\d.]+) .*?beta_c="+num, o):
        if float(k) >= 8: add(g, k, f"{L}^4", b, s, "free energy", f"global_analyze.py {g} {d} {p} {b0}")
o = run("scripts/stage7b_analyze.py"); inf("S1080", o, "scripts/stage7b_analyze.py")
for L, k, b, s in re.findall(r"L=(\d) kappa=([\d.]+) .*?beta_c="+num, o): add("S1080", k, f"{L}^4", b, s, "free energy", "stage7b_analyze.py")
for L, k, b, s in re.findall(r"L=(\d) kappa=([\d.]+) .*?beta_c="+num, run("scripts/stage10_low.py")): add("2T", k, f"{L}^4", b, s, "free energy", "stage10_low.py")
for blk in re.split(r"(?=L=\d nodes)", run("scripts/stage16_line.py")):
    if blk[:2] == "L=":
        for k, b, s in re.findall(r"k=([\d.]+) .*?beta_c="+num, blk): add("2O", k, f"{blk[2]}^4", b, s, "free energy", "stage16_line.py")
for L in "68":
    for g, k, b, s in re.findall(r"^(S\d+) kappa=([\d.]+) .*?beta_c="+num, run("scripts/stage18_analyze.py", **({"LL": "8"} if L == "8" else {})), re.M):
        if float(k) < 8: add(g, k, f"{L}^4", b, s, "free energy", f"stage18_analyze.py LL={L}")
    if L == "8" or os.path.exists("stage21/analysis.txt"):
        for g, k, b, s in re.findall(r"^(S\d+) kappa=([\d.]+) .*?beta_c="+num, run("scripts/stage20_analyze.py", LL=L), re.M): add(g, k, f"{L}^4", b, s, "free energy, beta0=100", f"stage20_analyze.py LL={L}")
for k, L, b, s, src in ((3, 6, 10.84, .05, "stage13"), (3.5, 6, 8.536, .02, "stage13"), (4, 8, 7.196, .02, "stage13"), (4.5, 8, 6.344, .005, "stage13"), (5, 8, 5.76857, .0033, "stage7_blind"), (6, 8, 5.15729, .00145, "stage7_blind")): add("S1080", k, f"{L}^4", b, s, "free energy", f"docs/{src}_result.md")
for L, k, b, s in re.findall(r"^L=(\d+) +k=([\d.]+) .*?-> "+num, run("scripts/stage6_analyze.py", "stage6", "stage6_len", "stage6_lor"), re.M): add("2I", k, f"{L}^3x{2*int(L)}", b, s, "mixed phase", "stage6_analyze.py")
for L, V in (("8", ((3, 2.639, .031), (4, 2.481, .033), (6, 2.3381, .0018), (8, 2.2829, .0015), (12, 2.2361, .0011), (20, 2.2013, .0009))), ("12", ((3, 2.677, .029), (4, 2.4806, .0004), (6, 2.3390, .0003), (8, 2.2844, .0003), (12, 2.2359, .0002), (20, 2.2013, .0001), (40, 2.17743, .00008), (80, 2.16583, .00042)))):
    for k, b, s in V: add("2T", k, f"{L}^3x{2*int(L)}", b, s, "mixed phase", "docs/stage3_blind_result.md")
for k, b, s in ((8, 3.3756, .0088), (20, 3.2542, .0004), (40, 3.2187, .0006)): add("2O", k, "8^3x16", b, s, "mixed phase", "docs/stage16_2O_result.md")
F.append((N["2I"], "Higgs, kappa->infinity", "12^3x24", "5.65988", "0.00693", "0.00079", "0.00679", "0.00114", "0.395", "stage6_analyze.py (cubic; order term = |cubic-quadratic|)"))
for g, f in (("2T", "pure2T_fe"), ("2O", "pure2O"), ("S108", "stage15"), ("S216", "stage15"), ("S648", "stage15"), ("S1080", "pure1080")):
    import glob
    fs = [x for x in (sorted(glob.glob(f"{f}/*")) if f else []) if x.endswith(".out") and re.search(rf"^pure {g} L=", open(x).read(), re.M)]
    for x in fs:
        m = re.search(rf"pure {g} L=(\d+).*beta_c="+num, open(x).read()); F.append((N[g], "pure group", f"{m[1]}^4", m[2], m[3], "", "", "", "", x))
for L, b, s, src in (("6^4", 2.15493, .00016, "docs/stage7_rules.md, free energy (raw output not kept)"), ("8^4", 2.15463, .00015, "docs/stage7_rules.md, free energy (raw output not kept)"), ("12^3x24", 2.15458, .00020, "docs/stage4_5_result.md, mixed phase"), ("16^3x32", 2.15471, .00010, "docs/stage4_5_result.md, mixed phase")): F.append((N["2T"], "pure group", L, b, s, "", "", "", "", src))
for L, b, s in (("8^3x16", 5.66115, .00066), ("12^3x24", 5.66143, .00038)): F.append((N["2I"], "pure group", L, b, s, "", "", "", "", "docs/stage6_result.md, mixed phase"))
os.makedirs("results", exist_ok=True); I = list(N.values())
for fn, h, rows in (("betac_all", "group kappa lattice beta_c error method source", sorted(R, key=lambda r: (I.index(r[0]), r[1], r[2]))), ("betac_infinity", "group kind lattice beta_c error err_fit err_order err_volume slope_c source", sorted(F, key=lambda r: (I.index(r[0]), r[1])))):
    w = csv.writer(open(f"results/{fn}.csv", "w")); w.writerow(h.split()); w.writerows(rows); print(fn, len(rows))
