#!/usr/bin/env python3
"""Single-link moments of exp(2 kappa W) for 2T, 2O, 2I (spin 3, 4, 6), as src/link_moments.cpp. W(U) = average over H of chi_j(h U)."""
import sys, numpy as np; R = np.random.default_rng(3)
P = (1+5**.5)/2
def mul(a, b): return np.stack([a[..., 0]*b[..., 0]-(a[..., 1:]*b[..., 1:]).sum(-1), *(a[..., 0]*b[..., i]+a[..., i]*b[..., 0]+a[..., 1+i%3]*b[..., 1+(i+1)%3]-a[..., 1+(i+1)%3]*b[..., 1+i%3] for i in (1, 2, 3))], -1)
def close(gen):
    G = [np.array([1., 0, 0, 0])]
    for x in G:
        for s in gen:
            y = mul(x, np.array(s))
            if min(np.abs(np.array(G)-y).max(1)) > 1e-6: G.append(y)
    return np.array(G)
gen = {"2T": [(.5, .5, .5, .5), (0, 1, 0, 0)], "2O": [(.5, .5, .5, .5), (.5**.5, .5**.5, 0, 0)], "2I": [(.5, .5, .5, .5), (P/2, 1/(2*P), .5, 0)]}
for g, j, C2 in (("2T", 3, 12), ("2O", 4, 20), ("2I", 6, 42)):
    H = close(gen[g]); assert len(H) == int({"2T": 24, "2O": 48, "2I": 120}[g]); c0 = .75*3/C2
    def W(u): t = np.arccos(np.clip(u@H.T, -1, 1)); s = np.sin(t); return np.where(s < 1e-7, 2*j+1, np.sin((2*j+1)*t)/np.where(s < 1e-7, 1, s)).mean(1)
    with open(f"stage27/mom_{g}_a.txt", "w") as f:
        for k in (60, 40, 20, 12, 8, 6, 5, 4, 3.5, 3, 2.5, 2, 1.75, 1.5, 1.25, 1):
            A = S = Z = far = 0
            sg = min(1.2, 2.5*(3/(2*k*C2))**.5)   # flat proposal in a ball around 1 plus exact cell cut; the ball covers the cell when 1.2 is reached
            for _ in range(12):
                n = R.normal(size=(20000, 3)); n /= np.linalg.norm(n, axis=1)[:, None]; w = sg*2.2*R.random(20000)**(1/3); w = np.minimum(w, 2*np.pi); u = np.c_[np.cos(w/2), np.sin(w/2)[:, None]*n]
                ok = (u@H.T).argmax(1) == 0; J = np.where(w > 1e-6, (np.sin(w/2)/(w/2))**2, 1)*ok*np.exp(2*k*(W(u)-1)); A += (J*u[:, 0]).sum(); S += (J*(u[:, 1:]**2).sum(1)).sum(); Z += J.sum()
            A /= Z; S /= Z; f.write(f"{k:6.2f}  {1-c0/k:.4f}  {A**4:.4f} | {S*A**6/(9/(8*k*C2)):.4f} | 0\n")
