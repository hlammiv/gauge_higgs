"""Independent check of heff2: F^2, S2hat[F], sum(1 - X(U')), Tr Mh^2 of one configuration (python, matrices, no tables)."""
import sys, numpy as np
fn, L, N, C2, kap, beta = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]); sys.path.insert(0, "docs/note_inverse_kappa"); import check as c
a = np.fromfile(fn, np.float32).astype(float).reshape(L, L, L, L, 4, 2, N, N).transpose(3, 2, 1, 0, 4, 5, 6, 7); U = a[..., 0, :, :]+1j*a[..., 1, :, :]; T = c.gens(N); dG = N*N-1; D = lambda x: np.conj(np.swapaxes(x, -1, -2)); sh = lambda x, m, d: np.roll(x, -d, m)
def plaq(U):   # sum of Re Tr P/N
    return sum(np.einsum("xyztij,xyztji->", U[..., m, :, :]@sh(U[..., n, :, :], m, 1), D(U[..., n, :, :]@sh(U[..., m, :, :], n, 1))).real/N for m in range(4) for n in range(m+1, 4))
F = np.zeros((L,)*4+(4, dG)); Q = np.zeros((L,)*4+(4, N, N), complex)
for m in range(4):
    for n in range(4):
        if n == m: continue
        u, v = U[..., m, :, :], U[..., n, :, :]; Q[..., m, :, :] += u@sh(v, m, 1)@D(v@sh(u, n, 1)) + u@D(sh(sh(v, m, 1), n, -1))@D(sh(u, n, -1))@sh(v, n, -1)
F = np.einsum("aij,...ji->...a", T, Q).imag/N; print("A", 6*L**4-plaq(U), "X", (F**2).sum())
f = lambda s: -plaq(c.ex(s*np.tensordot(F, T, 1))@U); e = .02; print("S2hat[F]", (-f(2*e)+16*f(e)-30*f(0)+16*f(-e)-f(-2*e))/(12*e*e)/2, " relaxed", 6*L**4+f(-beta*dG/(2*C2*kap)))
R = (np.einsum("aij,bjk,...ki->...ab", T, T, Q)+np.einsum("bij,ajk,...ki->...ab", T, T, Q)).real/2/N; t = (R**2).sum()
for m in range(4):   # off-diagonal blocks, brute force: links a b c d of P = a b c^+ d^+, insertion left of each forward link
    for n in range(m+1, 4):
        A, B, Cc, Dd = U[..., m, :, :], sh(U[..., n, :, :], m, 1), sh(U[..., m, :, :], n, 1), U[..., n, :, :]; I = np.broadcast_to(np.eye(N), A.shape); pos = [I, A, A@B@D(Cc), A@B@D(Cc)@D(Dd)]; P = pos[3]   # insertion points in the loop
        for i in range(4):
            for j in range(i+1, 4): K = np.einsum("aij,...jk,bkl,...li->...ab", T, D(pos[i])@pos[j], T, D(pos[j])@P@pos[i]).real/N; t += 2*(K**2).sum()
print("TrM2", t)
