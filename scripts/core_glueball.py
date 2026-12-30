"""Recover the correlators of a loopact run (OC_TOR, OC_GLB) from a core file written with gcore while it was running.
usage: core_glueball.py <core> <LT> <sweeps/block/OC_TOR = measurements per block> [out]
Finds the malloc chunks of tc (20*LT*9 doubles), gc (20*LT*162), go (180) and the counter tn[20]; writes the TOR / GLO / GLB lines exactly as loopact, complete blocks only."""
import sys, re, struct
import numpy as np
b = open(sys.argv[1], 'rb').read(); LT = int(sys.argv[2]); nb = int(sys.argv[3])
def chunks(n):                                                    # heap chunks and mmapped chunks with room for n doubles
    sz = (8*n+8+15)//16*16; res = []
    for h in (sz | 1, sz | 5, ((8*n+16+4095)//4096*4096) | 2):
        pat = struct.pack('<Q', h); i = b.find(pat)
        while i >= 0:
            if i % 4 == 0 and i+8+8*n <= len(b): res.append((i, np.frombuffer(b, "<f8", n, i+8)))   # gcore segments start at 4 mod 8
            i = b.find(pat, i+1)
    return res
one = struct.pack('<i', nb); tn = []
for m in re.finditer(re.escape(one*5), b):
    i = m.start()
    if i % 4: continue
    q = np.frombuffer(b, '<i4', 20, i); k = int((q == nb).cumprod().sum())
    if (k == 20 or (0 <= q[k] < nb and (q[k+1:] == 0).all())) and (i < 4 or struct.unpack('<i', b[i-4:i])[0] != nb): tn.append(tuple(q))
tn = set(tn)
if len(tn) != 1: sys.exit(f'{sys.argv[1]}: counters {tn}')
tn = tn.pop(); full = sum(x == nb for x in tn)
def good(a, per):                                                 # finite, filled for complete blocks, zero for untouched ones
    a = a.reshape(20, -1); used = sum(x > 0 for x in tn)
    return np.isfinite(a).all() and (np.abs(a[:full]).max(1) > 0).all() and np.abs(a).max() < 1e6 and (a[used:] == 0).all() and a[:full, 0].min() > 1e-9   # denormal numbers are pointers or indices
def sym(a, n, step):                                              # equal-time matrices are symmetric
    m = a.reshape(20, -1)[:full, :n*n].reshape(full, n, n); return np.allclose(m, m.transpose(0, 2, 1), rtol=1e-9, atol=1e-12)
T = [a for _, a in chunks(20*LT*9) if good(a, 0) and sym(a, 3, 0)]; g = [a for _, a in chunks(20*LT*162) if good(a, 0) and sym(a, 9, 0)]; o = [a for _, a in chunks(180) if good(a, 0)]
if not (len(T) == len(g) == len(o) == 1): sys.exit(f'{sys.argv[1]}: found {len(T)} {len(g)} {len(o)}, counters {tn}')
T, g, o = T[0], g[0], o[0]; f = open(sys.argv[4], 'w') if len(sys.argv) > 4 else sys.stdout
print(f'# recovered from a core file: {full} complete blocks of {nb} measurements', file=f)
for k in range(full):
    for d in range(LT//2+1): print('TOR', k, d, *('%.8g' % (x/nb) for x in T[9*(LT*k+d):][:9]), file=f)
for k in range(full):
    print('GLO', k, *('%.13g' % (x/nb) for x in o[9*k:][:9]), file=f)
    for d in range(min(LT//2, 6)+1):
        for c in range(2): print('GLB', k, d, c, *('%.13g' % (x/nb) for x in g[162*(LT*k+d)+81*c:][:81]), file=f)
print(sys.argv[1], 'counters', tn, file=sys.stderr)
