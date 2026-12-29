#!/usr/bin/env python3
"""Direct tuning of the discrete-loop action for scaling (docs/stage29_tuned.md): lowers chi(2,2) at fixed free-energy distance to the frozen state.
loop_opt.py <group> <start couplings with commas> <mask 20 digits> <replicas> <iterations> <goal chi22> <tag>       (run in the campaign folder; uses build/la/heff; LO_L = lattice size, default 8)
LO_BOTH=<gain>: steers chi22 to the goal and chi23 to LO_G23 (.32) together with the shortest step, the distance to the frozen state changing by <gain> per step; LO_X = file of competing ordered states (distance at the start, 20 averages of the terms): the gain then refers to the closest of them, frozen state included, and stops at LO_DMAX (3).
LO_D0 = distance at the start (loop_fe.py): the two ratios are only held until the distance is above 1.
LO_G33 = target for chi33 as a fourth condition (0 = off); LO_TH, LO_MS = sweeps before and during the measurement of each iteration (50, 200).
LO_CMIN = chi22 below which a lattice counts as frozen (.28).
LO_MARGIN=1: instead raises the distance to the frozen state while chi22 is steered to the goal.
dchi22/dc from covariances with the terms; d(F_unfrozen - S_frozen)/dc = n_k (<O> - O(frozen)); step = steepest descent in the metric Cov, with the distance to freezing not allowed to shrink."""
import sys, os, subprocess, numpy as np
g, c0, mask, nr, nit, goal, tag = sys.argv[1], np.array(sys.argv[2].split(","), float), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6]), sys.argv[7]
c0 = np.resize(np.append(c0, np.zeros(20)), 20) if len(c0) < 20 else c0; on = np.array([m == "1" for m in mask]); L = int(os.environ.get('LO_L', 8)); MARGIN = 'LO_MARGIN' in os.environ; V = L**4
nk = np.repeat([6., 12., 48., 16.], 5); nk[10:15] = 48; nk[15:] = 16; froz = np.tile([1., 1., 0., 1., 1.], 4)     # loops per site: 6 plaquettes, 12 rectangles, 48 chairs, 16 parallelograms
D = f"opt_{tag}"; os.makedirs(D, exist_ok=True); env = dict(os.environ, LA_OPS="1", OC_LOOPS="4", OMP_NUM_THREADS="1")
chi22 = lambda w: -np.log(w[..., 4]*w[..., 0]/(w[..., 1]*w[..., 3])); chi23 = lambda w: -np.log(w[..., 5]*w[..., 1]/(w[..., 2]*w[..., 4])); chi33 = lambda w: -np.log(w[..., 8]*w[..., 4]/(w[..., 5]*w[..., 7])); TH, MS = int(os.environ.get('LO_TH', 50)), int(os.environ.get('LO_MS', 200)); G33 = float(os.environ.get('LO_G33', 0))
def run(c, it, start, therm, meas):
    P = []; s = ",".join("%.5f" % x for x in c)
    for r in range(nr): P.append(subprocess.Popen(["nice", "-n", "19", "build/la/heff", g, str(L), s, "1", start(r), str(therm), str(meas), str(1000*it+r+1)], stdout=subprocess.PIPE, text=True, env=dict(env, OC_SAVE=f"{D}/new{r}.cfg")))
    X = [np.array([l.split()[1:] for l in p.communicate()[0].split("\n") if l.startswith("OPS")], float) for p in P]; assert all(p.returncode == 0 for p in P); return X
c = c0.copy(); good = c.copy(); start = lambda r: "hot"; eps = .04; margin = 0.; Gd = 0.; Hb = 0; gb = 0; g3b = 0; h3b = 0; wb = 0; step = True
for it in range(nit):
    X = run(c, it, start, max(200, 4*TH) if it == 0 else TH, MS); pl = np.array([x[-10:, 0].mean() for x in X]); pf = np.array([x[:10, 0].mean() for x in X]); A = np.concatenate(X); m = A.mean(0)
    frozen = pl.max() > np.median(pf)+.06 or pl.max() > np.median(pl)+.06 or ("LO_BOTH" in os.environ and chi22(m[20:]) < float(os.environ.get("LO_CMIN", .28)))
    J = np.array([[f(np.concatenate(X[:i]+X[i+1:])[:, 20:].mean(0)) for f in (chi22, chi23, chi33)] for i in range(nr)]); e = ((nr-1)*((J-J.mean(0))**2).mean(0))**.5
    print("IT %d plaq %.4f (max %.4f) chi22 %.4f(%.4f) chi23 %.4f(%.4f) dist %+.3f eps %.3f %s chi33 %.4f(%.4f) C %s" % (it, m[0], pl.max(), chi22(m[20:]), e[0], chi23(m[20:]), e[1], Gd, eps, "FROZEN" if frozen else "", chi33(m[20:]), e[2], ",".join("%.4f" % x for x in c)), flush=True)
    if frozen:
        if it == 0: sys.exit("frozen at the start")
        c = good.copy(); Gd = Gg; eps *= .5; margin += .01; step = None
    else:
        for r in range(nr): os.replace(f"{D}/new{r}.cfg", f"{D}/r{r}.cfg")
        start = lambda r: f"{D}/r{r}.cfg"; good = c.copy(); Gg = Gd
        if not MARGIN and "LO_BOTH" not in os.environ and chi22(m[20:]) < goal: print("GOAL"); break
        Z = np.concatenate([x-x.mean(0) for x in X]); N = V*nk; n = len(Z); O = Z[:, :20]*N; w = Z[:, 20:]/m[20:]; dl = w.T @ O/n; gr = -(dl[4]+dl[0]-dl[1]-dl[3]); gr3 = -(dl[5]+dl[1]-dl[2]-dl[4]); g33 = -(dl[8]+dl[4]-dl[5]-dl[7]); H = O.T @ O/n/V; g3b = .7*g3b+.3*gr3; h3b = .7*h3b+.3*g33
        Hb = .7*Hb+.3*H; gb = .7*gb+.3*gr; wb = .7*wb+.3; eps = min(eps*1.1, .08)
    H = (Hb/wb)[np.ix_(on, on)]; gr = (gb/wb)[on]; a = (nk*(m[:20]-froz))[on]; s = np.sqrt(np.diag(H)); K = H/np.outer(s, s); K += .03*np.eye(len(K)); K = K*np.outer(s, s); hg = np.linalg.solve(K, gr); ha = np.linalg.solve(K, a)
    if "LO_BOTH" in os.environ:
        if "LO_X" in os.environ:
            if it == 0 or 'XC' not in globals(): XC = np.loadtxt(os.environ["LO_X"], ndmin=2); XD = np.append(XC[:, 0], float(os.environ.get("LO_D0", 10))); XO = np.vstack([XC[:, 1:], froz]); XG = XD.copy()
            if frozen: XD = XG.copy()
            else: XG = XD.copy()
            AX = (nk*(m[:20]-XO))[:, on]; iw = int(np.argmin(XD)); a = AX[iw]; print("   closest competitor %d at %.2f" % (iw, XD[iw]))
        A = np.array([gr, (g3b/wb)[on], a]); r = np.array([.5*(goal-chi22(m[20:])), .5*(float(os.environ.get("LO_G23", .32))-chi23(m[20:])), float(os.environ["LO_BOTH"])]); X = "LO_X" in os.environ; DX = XD.min() if X else float(os.environ.get("LO_D0", 99))+Gd; hold = DX < 1 and not X; r[2] = 0 if X and DX > float(os.environ.get("LO_DMAX", 3)) else r[2]; r = r*np.array([0, 0, 1]) if hold else r; q = float(os.environ.get("LO_STEP", .15))*min(1, eps/.04)
        s3 = chi23(m[20:]); sg = 1/max(1, (e[1]/.03)**2) if np.isfinite(s3) and np.isfinite(e[1]) else 0          # chi23 only counts when it is measured well
        W = [0, 2] if sg < .05 else [0, 1, 2]; A = A[W]; r = r[W]; r = r*np.array([1, sg, 1])[W];
        if G33 and np.isfinite(e[2]): s33 = 1/max(1, (e[2]/.03)**2); A = np.vstack([A, (h3b/wb)[on]]); r = np.append(r, 0 if hold else .5*s33*(G33-chi33(m[20:]))); W = list(W)+[3]
        Ki = np.linalg.solve(K, A.T); d = Ki @ np.linalg.solve(A @ Ki+1e-9*np.eye(len(W)), r); d *= min(1, q/np.sqrt(d @ K @ d), .3/np.abs(d).max())
        c[on] += d; Gd += a @ d; step = True
        if X: XD = XD+AX @ d
        continue
    if MARGIN:                                                                          # steepest ascent of the distance at fixed chi22, plus a correction towards the goal; length in the metric <= LO_STEP
        d = ha - (gr @ ha)/(gr @ hg)*hg; q = float(os.environ.get("LO_STEP", .15)) if step else .02; d *= q*min(1, eps/.04)/np.sqrt(d @ K @ d); u = (goal-chi22(m[20:]))*.5/(gr @ hg)*hg; un = np.sqrt(u @ K @ u); d += u*min(1, q/un)
        d *= min(1, .3/np.abs(d).max()); c[on] += d; Gd += a @ d; step = True; continue
    d = -hg; mu = max(0., (margin-a @ d/max(1e-9, abs(gr @ hg))*eps)/(a @ ha)) if a @ d < 0 else 0.; d = -(hg - (gr @ ha)/(a @ ha)*ha) if a @ d < 0 else d
    d *= min(eps/max(1e-9, -gr @ d), .25/np.abs(d).max()); d += margin*ha/(a @ ha); c[on] += d; Gd += a @ d
