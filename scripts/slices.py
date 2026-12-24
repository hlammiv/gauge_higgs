#!/usr/bin/env python3
"""Plaquette (Re Tr/3) and fraction of plaquettes = 1 slice by slice along the last direction, and the classes present.  slices.py <group> <cfg files>"""
import sys, numpy as np; from collections import Counter
sys.path.insert(0, "scripts"); from hfit import elements
E = elements(sys.argv[1])[1]
for f in sys.argv[2:]:
    L = np.fromfile(f, np.int32, 2)[0]; q = np.fromfile(f, np.uint16, offset=8).reshape(L, L, L, L, 4); U = E[q]; ax = lambda m: 3-m; P = {}
    for m in range(4):
        for n in range(m+1, 4): A, B = U[..., m, :, :], U[..., n, :, :]; p = A @ np.roll(B, -1, ax(m)) @ np.conj(np.swapaxes(np.roll(A, -1, ax(n)), -1, -2)) @ np.conj(np.swapaxes(B, -1, -2)); P[m, n] = np.trace(p, axis1=-2, axis2=-1)/3
    a = np.array(list(P.values())); print(f.split("/")[-1], "Re by slice", a.real.mean((0, 2, 3, 4)).round(3), "=1:", (a.real > .999).mean((0, 2, 3, 4)).round(3)); c = Counter(np.round(a.ravel()*3, 2)); print("   ", " ".join("%s:%.3f" % (k, v/a.size) for k, v in c.most_common(8)))
