import pickle,os,itertools,numpy as np
D=pickle.load(open(os.environ["CLAUDE_JOB_DIR"]+"/tmp/D.pkl","rb")); nk=np.repeat([6.,12.,48.,16.],5)
nm=[a+":"+b for a in("plaq","rect","chair","para") for b in("x","x2","y2","x3","d")]
V=256
def ana(fs,tag):
    X=[D[f][3] for f in fs]; c=D[fs[0]][4]; on=[i for i in range(20) if abs(c[i])>0]; Z=np.concatenate([x-x.mean(0) for x in X])[:,on]*nk[on]*V; n=len(Z); C=Z.T@Z/(n-len(X)); sd=C.diagonal()**.5; R=C/np.outer(sd,sd); N=[nm[i] for i in on]; cc=c[on]
    print("\n==",tag,"samples",n,"active",len(on)); print("     "+" ".join("%8s"%a[-8:] for a in N)); 
    for a,r in zip(N,R): print("%9s"%a," ".join("%8.2f"%v for v in r))
    w=np.linalg.eigvalsh(R)[::-1]; print("eigenvalues of correlation",w.round(3)); print("cumulative",(np.cumsum(w)/len(w)).round(3))
    print("R^2 of each term from the others:",{a:round(1-1/v,3) for a,v in zip(N,np.linalg.inv(R).diagonal())})
    S=Z@cc; vS=S.var(); print("Var S/site %.3f"%(vS/V)); 
    m=len(on); res=lambda sub:(lambda A:(cc@C@cc-(C[A]@cc)@np.linalg.solve(C[np.ix_(A,A)],C[A]@cc))/V)(list(sub))
    for k in range(1,7):
        b=sorted((res(q),q) for q in itertools.combinations(range(m),k))[:3]; print(k,[("%.4f"%r,round(r*V/(cc@C@cc),4),[N[i] for i in q]) for r,q in b])
    for t,q in (("x of all shapes",[i for i in range(m) if N[i].endswith(":x")]),("plaquette only",[i for i in range(m) if N[i][:4]=="plaq"]),("no delta",[i for i in range(m) if not N[i].endswith(":d")]),("no x3",[i for i in range(m) if not N[i].endswith("x3")]),("no x3,no y2",[i for i in range(m) if N[i][-2:] not in("x3","y2")])): print(t,"unexplained var/site %.4f fraction %.4f"%(res(q),res(q)*V/(cc@C@cc)))
ana([f"stage36/N216_{s}.out" for s in("0.95","1.0","1.05","1.1","1.15")],"S216")
ana(["stage30/FQb12_1.out","stage30/FQb12_1.16.out"],"2T (few samples)")
