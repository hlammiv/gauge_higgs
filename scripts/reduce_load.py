import glob,re,numpy as np,itertools
nk=np.repeat([6.,12.,48.,16.],5); nm=[a+":"+b for a in("plaq","rect","chair","para") for b in("x","x2","y2","x3","d")]
F={k:np.array(open(p).read().strip().split(","),float) for k,p in dict(S108="stage29/FINAL_S108.txt",S216="stage36/FINAL_S216.txt",S648="stage29/FINAL_S648.txt",S1080="stage29/FINAL_S1080.txt",T2="stage30/FINAL_2T.txt").items()}
D={}
for f in glob.glob("stage29/*.out")+glob.glob("stage30/*.out")+glob.glob("stage36/*.out"):
    t=open(f).read()
    if "\nOPS" not in t: continue
    m=re.search(r"beta=(\S+) c=(\S+)",t); 
    if not m: continue
    s=float(m[1]); c=np.array(m[2].split(","),float); c=np.append(c,np.zeros(20-len(c)))[:20]; h=t.split("\n")[:3]
    X=np.array([l.split()[1:21] for l in t.split("\n") if l.startswith("OPS")],float)
    g=[k for k in F if np.abs(c-F[k]).max()<2e-3]
    if not g or not .9<=s<=1.3: continue
    grp=re.search(r"\b(S\d+|2T)\b",t); D[f]=(g,grp and grp[1],s,X,c)
for f,(g,gr,s,X,c) in sorted(D.items()): print(f,g,gr,s,X.shape,"plaq %.3f->%.3f"%(X[:30,0].mean(),X[-30:,0].mean()))
import pickle; pickle.dump(D,open(__import__("os").environ["CLAUDE_JOB_DIR"]+"/tmp/D.pkl","wb"))
