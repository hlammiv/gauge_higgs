#!/usr/bin/env python3
"""Side-by-side 2T / 2I phase diagram -> phase_diagram_2T_2I.png. Inputs: mixed-phase beta_c (stage3*, stage6*), ramps (phased*, phase2I*), slab-start endpoints (spin_slab)."""
import re, subprocess, glob, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
run = lambda *a: subprocess.run(["python3", *a], capture_output=True, text=True).stdout
def mixed(t): return np.array([[float(x) for x in m] for m in re.findall(r"^L=12 +k=([\d.]+) .*-> ([\d.]+)\(([\d.]+)\)", t, re.M)])
def ramps(t, L): return np.array([[float(x) for x in m] for m in re.findall(rf"^ *{L} +([\d.]+) \|.*?\|.*?\| ([\d.]+) ([\d.]+) \|", t, re.M)])
A = mixed(run("scripts/stage3_analyze.py", *glob.glob("stage3*/"))); A = A[A[:, 2] < .05]; B = mixed(run("scripts/stage6_analyze.py", "stage6", "stage6_len", "stage6_lor"))
B = B[B[:, 2] < .02]   # drops kappa=2, which has no plateau
ra = ramps(run("scripts/phase_analyze.py", "pd", "phased", "phased_len", "phased_lor"), 12); rb = ramps(run("scripts/phase_analyze.py", "pi", "phase2I_len", "phase2Ib_len", "phase2I_lor", "phase2Ib_lor"), 8)
X, Y = lambda b: b/(b+4), lambda k: k/(k+2); INK, MUT = "#191919", "#666666"; plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK, "xtick.color": MUT, "ytick.color": MUT, "axes.edgecolor": "#bbbbbb"})
fig, ax = plt.subplots(1, 2, figsize=(12, 5.6), sharey=True)
for a, name, M, r, kc, binf, lab in ((ax[0], "SU(2) + spin-3 Higgs → 2T", A, ra, .5065, 2.1545, "2.1545(28) from Higgs runs\n2.1547(1) pure 2T"), (ax[1], "SU(2) + spin-6 Higgs → 2I", B, rb, .5485, 5.6599, "5.660(7) from Higgs runs\npure 2I not yet run")):
    r = r[~((r[:, 0] <= 4) & (name.endswith("2T")) & (r[:, 0] < 3))]; p = np.array(sorted([(1.0, Y(kc))] + [(X(b), Y(k)) for b, k, e in r] + [(X(b), Y(k)) for k, b, e in M] + [(X(binf), 1.0)], key=lambda t: t[1]))
    a.fill_betweenx(p[:, 1], p[:, 0], 1, color="#257de0", alpha=.12, lw=0); a.plot(p[:, 0], p[:, 1], color=INK, lw=1.2, zorder=2)
    a.errorbar(X(M[:, 1]), Y(M[:, 0]), fmt="o", ms=8, color="#257de0", mec="white", mew=1, zorder=4, label="mixed-phase β_c, 12³×24 (errors smaller than points)")
    a.errorbar(X(r[:, 0]), Y(r[:, 1]), yerr=[Y(r[:, 1])-Y(r[:, 1]-r[:, 2]), Y(r[:, 1]+r[:, 2])-Y(r[:, 1])], fmt="s", ms=7, color="#f47230", mec="white", mew=1, lw=1.5, zorder=3, label="κ ramps: middle of hot–cold interval")
    a.plot([1], [Y(kc)], "D", ms=9, color="#00b894", mec="white", clip_on=False, zorder=5, label="β = ∞ spin model, half-ordered starts"); a.plot([X(binf)], [1], "*", ms=15, color=INK, mec="white", clip_on=False, zorder=5, label="extrapolated to κ = ∞")
    a.annotate(f"κ = {kc:.4f}(10)", (1, Y(kc)), (-10, -18), textcoords="offset points", ha="right", color=MUT, fontsize=10); a.annotate(lab, (X(binf), 1), (12, -34), textcoords="offset points", color=MUT, fontsize=10)
    a.text(.14, .42, "confined\n(SU(2)-like)", fontsize=13); a.text(.81, .64 if name.endswith("2I") else .70, f"frozen, deconfined\n{name[-2:]} gauge theory", fontsize=13, ha="center")
    bt, kt = [0, 1, 2, 3, 4, 6, 8, 12, 24], [0, .5, 1, 2, 3, 4, 6, 8, 12, 20, 40]; a.set_xticks([X(b) for b in bt]+[1], [str(b) for b in bt]+["∞"]); a.set_yticks([Y(k) for k in kt]+[1], [f"{k:g}" for k in kt]+["∞"])
    a.set_xlim(0, 1); a.set_ylim(0, 1); a.set_xlabel("β (gauge coupling)"); a.set_title(name, loc="left", fontsize=13, color=INK, pad=12); a.grid(color="#eeeeee", lw=.8); a.set_axisbelow(True); [a.spines[s].set_visible(False) for s in ("top", "right")]
ax[0].set_ylabel("κ (Higgs coupling)"); h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc="lower center", ncol=2, frameon=False, fontsize=10); fig.tight_layout(rect=(0, .1, 1, 1)); fig.savefig("phase_diagram_2T_2I.png", dpi=150)
