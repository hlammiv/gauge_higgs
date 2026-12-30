#!/usr/bin/env python3
"""pool.py <list>: work pool for glueball chains, 40 workers per node, any number of nodes on the same list (python 3.6, standard library only).
List line: dir name group L couplings strength therm1 sweeps_total sweeps_per_part seed smearing prio usec_per_site_sweep [after_jobid]
A chain is a series of parts <dir>/<name>_p<k>.out (20 blocks each, also the thermalisation: dropped in the analysis) with the lattice in <dir>/<name>.cfg.<k>; <dir>/<name>_p<k>.done holds "sweeps seconds".
Every free worker takes the free chain with the smallest finished fraction + prio whose next part fits before the end of the job; if no full part fits, a shorter one (>= 320 sweeps). Lock files carry the Slurm job id; locks of dead jobs are removed."""
import os, sys, time, subprocess, threading, random
END = time.time()+float(os.environ.get("POOL_SEC", 7*3600+42*60)); NW = int(os.environ.get("POOL_N", 40)); JOB = os.environ.get("SLURM_JOB_ID", "local%d" % os.getpid()); LK = "stage44/lock"; MU = threading.Lock(); DONE = {}; T0 = time.time(); BUSY = [0.]
class C: pass
def read(fn):
    R = []
    for l in open(fn):
        a = l.split()
        if len(a) < 13 or l[0] == "#": continue
        c = C(); c.dir, c.name, c.g, c.L, c.cp, c.s = a[0], a[1], a[2], int(a[3]), a[4], a[5]; c.th, c.tot, c.spp, c.seed, c.sm, c.pr, c.us = int(a[6]), int(a[7]), int(a[8]), int(a[9]), a[10], float(a[11]), float(a[12]); c.after = a[13] if len(a) > 13 else None; R.append(c)
    return R
def jobs():
    try: return set(subprocess.check_output(["squeue", "-h", "-u", os.environ.get("USER", ""), "-o", "%i"], universal_newlines=True).split())
    except Exception: return None
def clean():
    try: os.mkdir(LK+"/cleaning")
    except OSError:
        time.sleep(30)
        try:
            if time.time()-os.path.getmtime(LK+"/cleaning") > 300: os.rmdir(LK+"/cleaning")
        except OSError: pass
        return
    J = jobs()
    if J is not None:
        for f in os.listdir(LK):
            if f == "cleaning": continue
            try:
                p = os.path.join(LK, f); j = open(p).read().strip()
                if j and j not in J and j != JOB: os.remove(p)
            except OSError: pass
    os.rmdir(LK+"/cleaning")
def state(L):                                                     # finished parts of every chain: {name: {k: (sweeps, seconds)}}
    S = {}
    for d in set(c.dir for c in L):
        for f in os.listdir(d):
            if f.endswith(".done") and "_p" in f:
                p = d+"/"+f
                if p not in DONE:
                    try: q = open(p).read().split(); DONE[p] = (int(q[0]), float(q[1])) if len(q) == 2 else (0, 0.)
                    except (OSError, ValueError): continue
                n, k = f[:-5].rsplit("_p", 1)
                if k.isdigit(): S.setdefault((d, n), {})[int(k)] = DONE[p]
    return S
def info(c, S):
    q = S.get((c.dir, c.name), {}); k = 0; n = 0
    while k+1 in q: k += 1; n += q[k][0] or c.spp
    tm = [q[i][1]/(q[i][0]+(c.th if i == 1 else 0)) for i in q if q[i][0] and q[i][1] > 0]; return k, n, (max(tm)*1.05 if tm else c.us*1e-6*c.L**4*1.2)
def pick(L):
    with MU:
        S = state(L); left = END-time.time(); A = []; J = None; more = False
        locked = set(os.listdir(LK))
        for c in L:
            k, n, sec = info(c, S)
            if n >= c.tot: continue
            more = True
            if c.name in locked: continue
            if c.after:
                if J is None: J = jobs() or set()
                if c.after in J: continue
            A.append((float(n)/c.tot+c.pr, -sec*(c.tot-n), random.random(), c, k, n, sec))
        A.sort(key=lambda z: z[:3])
        for full in (True, False):
            for z in A:
                c, k, n, sec = z[3:]; th = c.th if k == 0 else 0; m = min(c.spp, max(320, (c.tot-n+79)//80*80))
                if not full: m = min(m, int((left/sec-th)//80*80))
                if m < 320 or (th+m)*sec > left: continue
                try: fd = os.open(os.path.join(LK, c.name), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
                except OSError: continue
                os.write(fd, (JOB+"\n").encode()); os.close(fd)
                if os.path.exists("%s/%s_p%d.done" % (c.dir, c.name, k+1)): os.remove(os.path.join(LK, c.name)); continue      # another node was faster
                return c, k+1, th, m
        return more
def run(c, k, th, m):
    f = "%s/%s_p%d" % (c.dir, c.name, k); cfg = "%s/%s.cfg." % (c.dir, c.name); e = dict(os.environ, OMP_NUM_THREADS="1", OC_SAVE=f+".new", OC_TOR="4", OC_TORN=c.sm, OC_GLB="1"); t = time.time()
    r = subprocess.call(["build/la/heff", c.g, str(c.L), c.cp, c.s, "hot" if k == 1 else cfg+str(k-1), str(th), str(m), str(c.seed*1000+k)], env=e, stdout=open(f+".out", "w"), stderr=open(f+".err", "w")); t = time.time()-t; BUSY[0] += t
    if r == 0 and os.path.getsize(f+".new") > 0:
        os.rename(f+".new", cfg+str(k)); open(f+".tmp", "w").write("%d %.1f\n" % (m, t)); os.rename(f+".tmp", f+".done"); os.remove(f+".err")
        if k > 1:
            try: os.remove(cfg+str(k-1))
            except OSError: pass
    else: print("FAILED", f, "exit", r, flush=True); time.sleep(60)
    os.remove(os.path.join(LK, c.name)); return r == 0
def work(L, i):
    time.sleep(.05*i); bad = 0
    while time.time() < END-60 and bad < 3:
        z = pick(L)
        if z is False: break
        if z is True: time.sleep(60); continue
        try: bad = 0 if run(*z) else bad+1
        except Exception as x: print("ERROR", z[0].name, x, flush=True); bad += 1
if __name__ == "__main__":
    if not os.path.isdir(LK): os.makedirs(LK)
    clean(); L = read(sys.argv[1]); print(time.ctime(), JOB, os.uname()[1], len(L), "chains", flush=True); W = [threading.Thread(target=work, args=(L, i)) for i in range(NW)]; [w.start() for w in W]; [w.join() for w in W]
    S = state(L); print(time.ctime(), "finished fraction %.3f" % (sum(min(1., float(info(c, S)[1])/c.tot) for c in L)/len(L)), "| cores in use %.1f %%" % (100*BUSY[0]/NW/(time.time()-T0)), flush=True)
