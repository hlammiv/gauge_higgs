#!/usr/bin/env python3
"""battery46.py: T = 8 runs of Sigma(360x3), Sigma(72x3) (both actions) cut to fit into two LQ nodes of 8 h (40 runs each). Sigma(360x3): part 1 of 2, lattices saved."""
import re
sd = [l.strip() for l in open("p45_lenore.jobs") if re.match(r"sd_\w+_12x8", l)]; m = [l.strip() for l in open("p41_a_lenore.jobs")]; n16 = [l.strip() for l in open("p42_a_lenore.jobs")]
W = lambda l: re.sub(r"\|1\|(OC_POLY\S+ OC_SAVE=\S+ .* (stage41/sd_\S+) )", lambda q: f"|1|while [ ! -s {q[2]} ]; do sleep 10; done; sleep 2; {q[1]}", l) if "while" not in l else l
def cut(l, th, ms, sfx=""): 
    n = l.split("|")[0]; l = re.sub(r"(hot|stage41/sd_\S+) \d+ \d+ (\d+)$", rf"\1 {th} {ms} \2", l)
    if sfx: l = l.replace(n+"|", n+sfx+"|", 1).replace(n+".cfg", n+sfx+".cfg"); n += sfx
    return l if "OC_SAVE" in l else l.replace("OC_TOR=4", f"OC_SAVE=stage41/{n}.cfg OC_TOR=4")
def runs(g, D, T, sfx=""): return [cut(l, *D, sfx) for l in m if l.startswith(f"D_{g}p_24x8")]+[cut(l, *T, sfx) for l in m if l.startswith(f"T_{g}p_18")]
n16 = [cut(W(l), 1500, 6500) for l in n16]; pick = lambda *g: [l for l in sd if any(l.startswith("sd_"+x) for x in g)]
a = runs("S1080", (1500, 2200), (2500, 1700), "_p1")+n16[:8]; b = runs("S216", (1500, 6500), (2500, 4500))+n16[8:]
for f, s, j in (("p46_S1080_lq.jobs", pick("S1080p"), a), ("p46_S216_lq.jobs", pick("S216p", "S216n"), b)): open(f, "w").write("\n".join(j)+"\n"); open(f.replace("p46", "p46s"), "w").write("\n".join(s)+"\n"); print(f, len(j), "seeds", len(s))
