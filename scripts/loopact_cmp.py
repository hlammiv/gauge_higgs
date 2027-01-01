#!/usr/bin/env python3
"""loopact_cmp.py <out 1> <out 2>: compares two outputs of build/la/heff (src/loopact.cpp): all lines but TOR/GLB/GLO must be identical (the time per sweep is left out), the measured values are compared as numbers."""
import sys, numpy as np
a, b = sys.argv[1:3]
def rd(f):
    num = {}; oth = []
    for l in open(f, errors='replace'):
        w = l.split()
        if w and w[0] in ('TOR', 'GLB', 'GLO'): num.setdefault(w[0], []).extend(float(x) for x in w[1:])
        elif l.startswith('#'): oth.append(l)
        elif w and all(c in '0123456789.-+e ' for c in l.strip()) and len(w) == 5: oth.append(' '.join(w[:4]))   # last line: without the time
        else: oth.append(l)
    return num, oth
na, oa = rd(a); nb, ob = rd(b)
res = ['other lines ' + ('identical (%d)' % len(oa) if oa == ob else 'DIFFER')]
for k in na:
    x, y = np.array(na[k]), np.array(nb.get(k, [])); 
    if len(x) != len(y): res.append(k + ' LENGTH'); continue
    m = np.abs(x-y).max() if len(x) else 0; res.append('%s %d values, max diff %.1e' % (k, len(x), m))
print('; '.join(res))
