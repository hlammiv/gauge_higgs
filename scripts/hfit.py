#!/usr/bin/env python3
"""Couplings of a short-ranged discrete action from full-theory configurations of nearest elements: maximum of the product of single-link conditional probabilities.
exponent = sum_i c_i O_i. O: Re Tr/3 of loops by shape (each loop once), and functions of single plaquettes. hfit.py <group> <prefix of configs> <max loop length 4|6|8>"""
import sys, glob, itertools, numpy as np
L = 8
def load(f, el):
    q = np.fromfile(f, dtype=np.uint16, offset=8); assert np.fromfile(f, np.int32, 2)[0] == L
    return el[q].reshape(L**4, 4, 3, 3), q.reshape(L**4, 4)
def elements(g):
    t = np.loadtxt(f"stage29/el_{g}.txt"); E = np.zeros((2048, 3, 3), complex); ids = t[:, 0].astype(int); E[ids] = (t[:, 1:10]+1j*t[:, 10:]).reshape(-1, 3, 3); return ids, E
c = np.indices((L,)*4).reshape(4, -1)[::-1]                       # c[i] = coordinate i of site x0 + L x1 + ...
site = lambda x: x[0]+L*(x[1]+L*(x[2]+L*x[3]))
def shift(i, d): y = c.copy(); y[i] = (y[i]+d) % L; return site(y)
fw = [shift(i, 1) for i in range(4)]; bw = [shift(i, -1) for i in range(4)]
S8 = [(p, s) for p in itertools.permutations(range(4)) for s in itertools.product((1, -1), repeat=4)]
def canon(w, memo={}):
    if w in memo: return memo[w]
    best = None; n = len(w); rv = tuple(-x for x in reversed(w))
    for v in (w, rv):
        for k in range(n):
            u = v[k:]+v[:k]; m = {}; o = []                       # relabel directions in order of appearance: canonical under the hypercubic group
            for x in u:
                a = abs(x)
                if a not in m: m[a] = (len(m)+1, 1 if x > 0 else -1)
                o.append(m[a][0]*m[a][1]*(1 if x > 0 else -1))
            o = tuple(o); best = o if best is None or o < best else best
    memo[w] = best; return best
def walks(n, first):
    out = []
    def rec(w, pos):
        left = n-len(w)
        if sum(map(abs, pos)) > left: return
        if left == 0:
            if w[-1] != -w[0]: out.append(tuple(w))
            return
        for a in range(1, 5):
            for s in (1, -1):
                if s*a != -w[-1]: p = list(pos); p[a-1] += s; rec(w+[s*a], p)
    p = [0]*4; p[first-1] = 1; rec([first], p); return out
def single(w):                                                    # the first link is used only once
    pos = [0]*4; seen = []
    for x in w:
        a = abs(x)-1; q = tuple(pos)
        if x > 0: seen.append((q, a)); pos[a] += 1
        else: pos[a] -= 1; seen.append((tuple(pos), a))
    return seen.count(seen[0]) == 1
def loops(U, nmax, only=None):
    """K[shape][site, m]: sum over loops of that shape through the link of the product of the other links"""
    K = {}
    for m in range(4):
        for n in range(4, nmax+1, 2):
            pre = {}
            for w in walks(n, m+1):
                sh = canon(w)
                if (only is not None and sh not in only) or not single(w): continue
                P, pos = None, fw[m]
                for i in range(1, n):
                    key = w[1:i+1]
                    if key in pre: P, pos = pre[key]; continue
                    a = abs(w[i])-1
                    if w[i] > 0: M = U[pos, a]; np_ = fw[a][pos]
                    else: np_ = bw[a][pos]; M = U[np_, a].conj().swapaxes(-1, -2)
                    P = M if P is None else P@M; pos = np_
                    if i < n-2 and n <= 6 or i <= 3: pre[key] = (P, pos)
                K.setdefault(sh, np.zeros((L**4, 4, 3, 3), complex))[:, m] += P
    return K
def plaq(U):
    out = np.zeros((L**4, 4, 6, 3, 3), complex)
    for m in range(4):
        for j, w in enumerate(walks(4, m+1)):
            P, pos = None, fw[m]
            for x in w[1:]:
                a = abs(x)-1
                if x > 0: M = U[pos, a]; pos = fw[a][pos]
                else: pos = bw[a][pos]; M = U[pos, a].conj().swapaxes(-1, -2)
                P = M if P is None else P@M
            out[:, m, j] = P
    return out
def feats(U, ids, E, nmax, rng, nl, only=None):
    sel = rng.choice(4*L**4, nl, replace=False); H = E[ids].reshape(len(ids), 9); T = lambda K: (K.swapaxes(-1, -2).reshape(-1, 9)@H.T)   # Tr(h K)
    F, names = [], []
    for sh, K in sorted(loops(U, nmax, only).items(), key=lambda t: (len(t[0]), t[0])): F.append(T(K.reshape(-1, 3, 3)[sel]).real/3); names.append(sh)
    p = plaq(U).reshape(-1, 6, 3, 3)[sel]; t = np.stack([T(p[:, j]) for j in range(6)], 1)/3
    for n, f in (("Re2", t.real**2), ("Im2", t.imag**2), ("Re3", t.real**3)): F.append(f.sum(1)); names.append(n)
    return sel, np.stack(F, -1), names
def fit(F, y, it=30):
    c0 = np.zeros(F.shape[-1]); n = len(y); ll = None
    for _ in range(it):
        e = F@c0; e -= e.max(1, keepdims=True); p = np.exp(e); p /= p.sum(1, keepdims=True); mu = np.einsum("lh,lhf->lf", p, F); g = (F[np.arange(n), y]-mu).sum(0)
        Hs = np.einsum("lh,lhf,lhg->fg", p, F, F, optimize=True)-mu.T@mu; d = np.linalg.solve(Hs+1e-6*np.eye(len(g))*np.trace(Hs)/len(g), g); c0 += d*min(1, 3/np.abs(d).max())
        if np.abs(d).max() < 1e-5: break
    return c0, np.sqrt(np.diag(np.linalg.inv(Hs)))
def score(F, y, c0): e = F@c0; e -= e.max(1, keepdims=True); return float(np.mean(-e[np.arange(len(y)), y]+np.log(np.exp(e).sum(1))))   # -ln p per link
if __name__ == "__main__":
    g, pre, nmax = sys.argv[1], sys.argv[2], int(sys.argv[3]); nl = int(sys.argv[4]) if len(sys.argv) > 4 else 2500; ids, E = elements(g); inv = np.zeros(2048, int); inv[ids] = np.arange(len(ids)); rng = np.random.default_rng(1); D = []
    for f in sorted(glob.glob(pre+"_s?.cfg")): U, q = load(f, E); sel, F, names = feats(U, ids, E, nmax, rng, nl); D.append((F, inv[q.reshape(-1)[sel]]))
    tr = [np.concatenate([D[i][j] for i in range(len(D)//2)]) for j in (0, 1)]; te = [np.concatenate([D[i][j] for i in range(len(D)//2, len(D))]) for j in (0, 1)]
    six = [i for i, n in enumerate(names) if isinstance(n, tuple) and len(n) <= 6]; pl = [i for i, n in enumerate(names) if isinstance(n, str)]; allw = [i for i, n in enumerate(names) if isinstance(n, tuple)]
    print(f"{pre}: -ln p per link on unused configurations (no action: {np.log(len(ids)):.3f})")
    for t, S in (("plaquette", [0]), ("plaquette function", [0]+pl), ("loops <= 6", six), ("loops <= 6 + function", six+pl), (f"loops <= {nmax}", allw), (f"loops <= {nmax} + function", allw+pl)):
        c0, er = fit(tr[0][..., S], tr[1]); print(f"  {t:24s} {score(te[0][..., S], te[1], c0):.4f}  ", " ".join(f"{''.join(map(str, names[i])) if isinstance(names[i], tuple) else names[i]}:{a:+.3f}({b:.3f})" for i, a, b in zip(S, c0, er)) if len(S) < 12 else "largest: "+" ".join(f"{''.join(map(str, names[S[i]]))}:{c0[i]:+.3f}({er[i]:.3f})" for i in np.argsort(-abs(c0))[:12]))
