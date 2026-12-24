import glob,re,subprocess,sys
S={}
for f in glob.glob("stage25/line/*_jmpcold.done"):
    m=re.match(r"(\w+?)_L(\d)_k([\d.]+)_b([\d.]+)_jmpcold",f.split("/")[-1]); S.setdefault((m[1],float(m[3]),int(m[2])),[]).append((m[3],m[4]))
for (g,k,L),v in sorted(S.items()):
    if L==4: continue
    for ks,b in v:
        r=subprocess.run(["python3","scripts/heff_betac.py","ana",g,str(L),ks,b,"1","stage25/line"],capture_output=True,text=True).stdout.split("\n")
        if len(r)>1: h=re.search(r"\| a at b\* (\S+) (\S+)",r[1]); print(r[0],"| hot/cold a",h[1][:5],h[2][:5])
