#!/usr/bin/env python3
"""Diagnostic (written AFTER the pre-set kappa>=2 quadratic rule failed for q=3): is the miss the truncation of the 1/kappa series?
Scans order and kmin on L=12; prints pulls, so that every variant is visible, not only good ones."""
import subprocess, re, sys, numpy as np
from collections import defaultdict
ex={2:.5*np.log(1+2**.5),3:2/3*np.log(1+3**.5),4:np.log(1+2**.5)}
o=subprocess.run([sys.executable,'scripts/stage2_analyze.py','stage2','stage2b','stage2c'],capture_output=True,text=True).stdout
import importlib.util
D=defaultdict(list)
for l in o.split('\n'):
    m=re.match(r'L=12 q=(\d) k=([\d.]+).*-> ([\d.]+)\(([\d.]+)\).*?@e',l)
    if m:
        # recompute mean and error at full precision from the same three e0 points
        e=float(l.split('@e=')[1]); q,k=int(m[1]),float(m[2]); p=[]
        import glob
        for d in ('stage2','stage2b','stage2c'):
            for f in glob.glob(f'{d}/s2_L12_q{q}_k{k:g}_e*.out'):
                for r in open(f):
                    if r[:1].isdigit():
                        r=list(map(float,r.split()))
                        if abs(r[4]-e)<.051: p.append((r[5],r[6]))
        b,s=np.array(p).T; w=s**-2; mu=(w*b).sum()/w.sum(); c2=(((b-mu)/s)**2).sum()/2
        D[q].append((k,mu,np.hypot(w.sum()**-.5*max(1,c2**.5),np.ptp(b)/2)))
for q in (2,3,4):
    k,b,s=np.array(sorted(D[q])).T; print(f"q={q} exact {ex[q]:.5f}; errors", np.array2string(s,precision=5))
    for n in (2,3,4):
        for km in (1.5,2,3,5,8):
            i=k>=km
            if q==4 and km==1.5: continue
            if i.sum()<=n: continue
            A=np.vander(1/k[i],n,increasing=True)/s[i,None]; C=np.linalg.inv(A.T@A); x=C@A.T@(b[i]/s[i]); dof=i.sum()-n
            c2=((A@x-b[i]/s[i])**2).sum()/dof; e=C[0,0]**.5*max(1,c2**.5)
            print(f"   order {n-1} kmin={km:<3g} dof={dof} b_inf={x[0]:.5f}({e:.5f}) c={x[1]/x[0]:.3f} chi2/dof={c2:.1f}  diff={100*(x[0]/ex[q]-1):+.3f}% {(x[0]-ex[q])/e:+.1f}s")
