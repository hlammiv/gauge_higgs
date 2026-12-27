#!/usr/bin/env python3
"""half.py <a.cfg> <b.cfg> <out.cfg>: lattice with a in the lower half of direction 3 and b in the upper half (loopact configurations, same L)."""
import sys, numpy as np
A, B = (open(f, "rb").read() for f in sys.argv[1:3]); assert A[:8] == B[:8]; a, b = (np.frombuffer(x[8:], np.uint16) for x in (A, B)); n = len(a)//2
assert np.mean(a[:n] != b[:n]) > .5; open(sys.argv[3], "wb").write(A[:8]+a[:n].tobytes()+b[n:].tobytes())
