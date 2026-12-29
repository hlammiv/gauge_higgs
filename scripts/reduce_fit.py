import pickle,os,itertools,numpy as np
D=pickle.load(open(os.environ["CLAUDE_JOB_DIR"]+"/tmp/D.pkl","rb")); nk=np.repeat([6.,12.,48.,16.],5); V=256
fs=[f"stage36/N216_{s}.out" for s in("0.95","1.0","1.05","1.1","1.15")]; X=[D[f][3] for f in fs]; c=D[fs[0]][4]
Z=np.concatenate([x-x.mean(0) for x in X])*nk; C=V*Z.T@Z/(len(Z)-len(X))/1.    # per site, terms per site
m=D["stage36/N216_1.0.out"][3].mean(0); fr=np.tile([1.,1.,0.,1.,1.],4)
Q=np.loadtxt("stage36/comp_S216.txt",ndmin=2); O=[("frozen",fr)]+[("comp%d"%i,q[1:]) for i,q in enumerate(Q)]
G=np.array([nk*(o-m) for _,o in O]); 
nm=[a+":"+b for a in("plaq","rect","chair","para") for b in("x","x2","y2","x3","d")]
print("full: energy gap to states",(G@c).round(3))
def fit(A,con):
    A=list(A); H=C[np.ix_(A,A)]+1e-7*np.diag(C.diagonal()[A]); b=C[A]@c
    if con is None: x=np.linalg.solve(H,b)
    else:
        g=G[con][:,A]; r=G[con]@c; n=len(r); M=np.block([[H,g.T],[g,np.zeros((n,n))]]); x=np.linalg.lstsq(M,np.r_[b,r],rcond=1e-11)[0][:len(A)]
    v=np.zeros(20); v[A]=x; d=v-c; return v,d@C@d
def show(t,A,con): 
    v,r=fit(A,con); print("\n%s: residual/site %.4f of %.3f; gaps %s"%(t,r,c@C@c,(G@v).round(2))); print("  ",{nm[i]:round(v[i],3) for i in A}); return v
ten=[0,1,2,5,10,11,12,15,16,17]
show("ten free",ten,None); show("ten, all gaps",ten,list(range(len(O))))
for k in(4,5,6):
    for con in(None,[0],list(range(min(len(O),3)))):
        if con and k<=len(con)+1: continue
        R=sorted((fit(a,con)[1],a) for a in itertools.combinations([0,1,2,5,10,11,12,15,16,17],k) if fit(a,con)[0][5]>=0)[:2]
        for r,a in R: show(f"{k} con={con}",a,con)
print("\n#### known ordered states of S108 (subgroup)")
S=np.vstack([np.loadtxt("stage36/comp_S108.txt",ndmin=2),np.loadtxt("stage36/compC_S108.txt",ndmin=2)])[:,1:]; S=np.unique(S.round(6),axis=0)
g=nk*(S-m); print("full",(g@c).round(2)); sets={"T10":ten,"P6":[0,5,10,11,15,16],"P4":[0,5,10,11]}
for t,A in sets.items():
    v,r=fit(A,[0]); print(t,"resid",round(r,4),"ordered",(g@v).round(2),"frozen",(G@v).round(2)); open(f"stage39/{t}.txt","w").write(",".join("%.4f"%q for q in v)+"\n")
