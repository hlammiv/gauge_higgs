#!/usr/bin/env python3
"""poly_hist.py "<glob of D_*.out>": |P| in 12 consecutive parts of every run; shows chains that start confined and switch later. Look at this BEFORE trusting a chi peak of hot starts."""
import re,glob,sys,numpy as np
for f in sorted(glob.glob(sys.argv[1])):
    a=np.array([l.split()[1:3] for l in open(f) if l.startswith("PL") and len(l.split())==4],float)
    if len(a)<100: continue
    print(f.split("D_")[1][:-4],len(a)," ".join("%.3f"%x.mean() for x in np.array_split(np.hypot(*a.T),12)))
