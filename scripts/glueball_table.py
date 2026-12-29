#!/usr/bin/env python3
"""glueball_table.py [skip]: all stage35 points against SU(2), SU(3) of hep-lat/0404008 (m/sqrt(sigma), linear in a sqrt(sigma) between their points)."""
import sys, os, glob, re, numpy as np
if len(sys.argv) > 1: os.environ["GB_SKIP"] = sys.argv[1]
sys.path.insert(0, 'scripts'); import glueball as G
R3 = np.array([(.3970,.941,.025,2.01,.14),(.3933,.969,.018,1.97,.12),(.3148,.909,.015,1.52,.05),(.3133,.945,.021,1.57,.06),(.2607,.795,.013,1.279,.022),(.19466,.648,.011,.922,.013),(.1293,.448,.011,.636,.012)])
R2 = np.array([(.3667,1.212,.022,1.95,.09),(.2879,.994,.018,1.56,.05),(.2879,1.015,.013,1.562,.029),(.2388,.834,.013,1.340,.027),(.1768,.658,.010,.954,.013)])
def ref(g, s, k): R = R3 if g[0] == 'S' else R2; R = R[np.argsort(R[:, 0])]; x = R[:, 0]; w = np.abs(x-s) < .09; return np.polyval(np.polyfit(x[w], R[w, k]/x[w], 1, w=x[w]/R[w, k+1]), s)
for p in sorted(set(re.sub(r'_r\d+\.out', '', f) for f in glob.glob('stage35/G_*.out'))):
    fs = "+".join(sorted(glob.glob(p+'_r*.out'))); g, L, LT, s, n, o = G.analyse(fs); q = o['sig'][0]
    print(f"{g:6s}{L:3d}^4 s {s:<7g} sqrt(sigma) {q:.4f}({o['sig'][1]:.4f})  "+"   ".join(f"{c}: " + " ".join("d%d %.2f(%.2f)" % (t, o[c][2][t], o[c][3][t]) for t in (1, 2))+" SU(N) %.2f" % ref(g, q, k) for c, k in (('0++', 1), ('2++', 3))), flush=True)
