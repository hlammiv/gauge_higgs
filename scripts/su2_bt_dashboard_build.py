#!/usr/bin/env python3
"""Build the live phase-diagram dashboard HTML (embeds the contour PNG as a data URI + meta-refresh).
  usage: su2_bt_dashboard_build.py <png> <out.html> <dir1> [dir2 ...]
"""
import sys, glob, re, os, base64, datetime

png, out = sys.argv[1], sys.argv[2]
dirs = sys.argv[3:]
# stats from the data: finished (has chi_plaq) vs started-but-running (has kappa= header only)
pts = set(); ks = set(); bs = set(); started = 0; finished = 0
for d in dirs:
    for fn in glob.glob(os.path.join(d, '**', 'g_*.out'), recursive=True) + glob.glob(os.path.join(d, 'g_*.out')):
        t = ''
        try: t = open(fn).read()
        except Exception: continue
        mk = re.search(r'kappa=([\d.]+)', t); mb = re.search(r'beta=([\d.]+)', t)
        if not (mk and mb): continue
        started += 1
        if 'chi_plaq =' in t:   # run completed -> observables written
            finished += 1
            k, b = float(mk.group(1)), float(mb.group(1)); pts.add((k, b)); ks.add(k); bs.add(b)
inflight = max(0, started - finished)
npts, nk, nb = len(pts), len(ks), len(bs)
klo, khi = (min(ks), max(ks)) if ks else (0, 0)
blo, bhi = (min(bs), max(bs)) if bs else (0, 0)
calib_done = any('DONE phase1_calib' in open(f).read()
                 for f in glob.glob('su2_bt_B/phase1_calib/run.log')) if os.path.exists('su2_bt_B/phase1_calib') else False
grid_pts = len(glob.glob('su2_bt_B/phase1_grid/**/g_*.out', recursive=True)) if os.path.exists('su2_bt_B/phase1_grid') else 0
phase = 'GRID' if grid_pts > 0 else ('CALIBRATION (sizing stats)' if not calib_done else 'CALIBRATION done — grid pending')
# in-progress run bars from runs_status.raw (PROC|etimes|beta|kappa|ntherm|nmeas ; PROG|file|# PROGRESS phase d/t)
EST_PER_TRAJ = 1.3   # s/traj estimate for L=6 (calib; exact # PROGRESS supersedes it for the grid)
prog_files = {}; procs = []
rs = 'su2_bt_B/runs_status.raw'
if os.path.exists(rs):
    for ln in open(rs):
        p = ln.rstrip('\n').split('|')
        if p[0] == 'PROC' and len(p) >= 6:
            try: procs.append((float(p[1]), float(p[2]), float(p[3]), int(float(p[4])), int(float(p[5]))))
            except Exception: pass
        elif p[0] == 'PROG' and len(p) >= 3:
            mf = re.search(r'k([\d.]+)_b([\d.]+)', p[1]); mp = re.search(r'PROGRESS (\w+) (\d+)/(\d+)', p[2])
            if mf and mp:
                prog_files[p[1]] = (float(mf.group(1)), float(mf.group(2)), mp.group(1), int(mp.group(2)), int(mp.group(3)),
                                    'cold' if 'cold' in p[1] else ('hot' if 'hot' in p[1] else ''))
def ntherm_of(kk):   # grid rule from su2_bt_phase1_grid.sh (no proc-matching / stale defaults)
    return 400 if kk <= 3 else (700 if kk <= 6 else 1000)
runbars = []
for fn, (k, b, phase_, done, tot, st) in sorted(prog_files.items()):
    # `tot` from the PROGRESS line IS the current phase total; the other phase comes from the grid rule.
    if phase_ == 'therm':
        nth, nms = tot, 2500; overall = done / (nth + nms)
    else:                                   # meas
        nth, nms = ntherm_of(k), tot; overall = (nth + done) / (nth + nms)
    runbars.append((f'κ{k:g} β{b:g} {st}', min(0.999, overall), f'{phase_} {done}/{tot}', True))
if not runbars:  # fall back to elapsed-time estimate for the (old-binary) calibration
    seen = {}
    for et, b, k, nth, nms in procs:
        key = (k, b)
        seen[key] = max(seen.get(key, 0), et)
    for (k, b), et in sorted(seen.items()):
        tot = 13000  # ntherm+nmeas for calib
        pct = min(0.99, et / (EST_PER_TRAJ * tot))
        runbars.append((f'κ{k:g} β{b:g}', pct, f'~{et/60:.0f} min elapsed (est.)', False))

b64 = base64.b64encode(open(png, 'rb').read()).decode()
stamp = datetime.datetime.now().strftime('%Y-%m-%d %H:%M')

def chip(label, val):
    return (f'<div class="chip"><span class="chip-k">{label}</span>'
            f'<span class="chip-v">{val}</span></div>')

TARGET_K, TARGET_B = 12, 13   # grid target from su2_bt_phase1_grid.sh (12 kappa x 13 beta)
chips = (chip('grid target', f'{TARGET_K}κ × {TARGET_B}β') +
         chip('points done', f'{npts}/{TARGET_K*TARGET_B}') + chip('runs in flight', f'{inflight}') +
         chip('κ done', f'{klo:g}–{khi:g}') + chip('β done', f'{blo:g}–{bhi:g}') +
         chip('republished', stamp) + chip('phase', phase))

legend = [
    ('chi_plaq', 'SU(2) specific heat', 'freezing line + β_X ridge'),
    ('|P_fund|', 'Z₂-center Polyakov', 'deconfinement'),
    ('L_link', 'matter hopping', 'localization crossover'),
    ('chi_link', 'matter susceptibility', 'localization / matter transition'),
]
leg_html = ''.join(
    f'<div class="leg"><code>{n}</code><b>{t}</b><span>{s}</span></div>' for n, t, s in legend)

if runbars:
    exact = runbars[0][3]
    rows = ''.join(
        f'<div class="run"><span class="run-l">{lab}</span>'
        f'<span class="run-bar"><span class="run-fill{"" if ex else " est"}" style="width:{pct*100:.1f}%"></span></span>'
        f'<span class="run-p">{pct*100:.0f}%</span><span class="run-d">{det}</span></div>'
        for lab, pct, det, ex in runbars)
    prog_panel = (f'<div class="progwrap"><div class="progh">Runs in progress '
                  f'<span class="progn">{len(runbars)}</span>'
                  f'{"" if exact else "<span class=est-tag>elapsed-time estimate — exact bars once grid runs</span>"}</div>'
                  f'<div class="runs">{rows}</div></div>')
else:
    prog_panel = ''

html = f'''<meta http-equiv="refresh" content="90">
<style>
:root {{
  --bg:#0d1017; --panel:#151a23; --ink:#e6ebf2; --muted:#8792a3;
  --accent:#4db8c4; --live:#d98a3d; --line:rgba(255,255,255,.09); --line2:rgba(255,255,255,.05);
}}
@media (prefers-color-scheme: light) {{
  :root {{ --bg:#f5f7fa; --panel:#ffffff; --ink:#1a2130; --muted:#5a6472;
    --accent:#2b8a96; --live:#b9701f; --line:rgba(0,0,0,.10); --line2:rgba(0,0,0,.05); }}
}}
:root[data-theme="dark"] {{ --bg:#0d1017; --panel:#151a23; --ink:#e6ebf2; --muted:#8792a3;
  --accent:#4db8c4; --live:#d98a3d; --line:rgba(255,255,255,.09); --line2:rgba(255,255,255,.05); }}
:root[data-theme="light"] {{ --bg:#f5f7fa; --panel:#ffffff; --ink:#1a2130; --muted:#5a6472;
  --accent:#2b8a96; --live:#b9701f; --line:rgba(0,0,0,.10); --line2:rgba(0,0,0,.05); }}
* {{ box-sizing:border-box; }}
body {{ margin:0; background:var(--bg); color:var(--ink);
  font-family:ui-sans-serif,system-ui,-apple-system,"Segoe UI",Helvetica,Arial,sans-serif;
  line-height:1.5; -webkit-font-smoothing:antialiased; }}
.wrap {{ max-width:1120px; margin:0 auto; padding:34px 22px 60px; }}
.eyebrow {{ font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace; font-size:12px;
  letter-spacing:.16em; text-transform:uppercase; color:var(--accent); display:flex; align-items:center; gap:9px; }}
.dot {{ width:8px; height:8px; border-radius:50%; background:var(--live);
  box-shadow:0 0 0 0 var(--live); animation:pulse 2.4s ease-out infinite; }}
@keyframes pulse {{ 0%{{box-shadow:0 0 0 0 color-mix(in srgb,var(--live) 55%,transparent);}}
  70%{{box-shadow:0 0 0 9px transparent;}} 100%{{box-shadow:0 0 0 0 transparent;}} }}
@media (prefers-reduced-motion: reduce) {{ .dot {{ animation:none; }} }}
h1 {{ font-size:clamp(22px,3.4vw,32px); font-weight:640; letter-spacing:-.01em; margin:.35em 0 .15em;
  text-wrap:balance; }}
.sub {{ color:var(--muted); font-size:15px; max-width:66ch; margin:0; }}
.bar {{ display:flex; flex-wrap:wrap; gap:8px; margin:22px 0 18px; }}
.chip {{ display:flex; flex-direction:column; gap:1px; padding:7px 13px; background:var(--panel);
  border:1px solid var(--line); border-radius:9px;
  font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace; font-variant-numeric:tabular-nums; }}
.chip-k {{ font-size:10px; letter-spacing:.1em; text-transform:uppercase; color:var(--muted); }}
.chip-v {{ font-size:14px; color:var(--ink); }}
.figure {{ background:var(--panel); border:1px solid var(--line); border-radius:14px; padding:12px;
  overflow-x:auto; }}
.figure img {{ display:block; width:100%; height:auto; border-radius:7px; }}
.progwrap {{ margin-top:16px; background:var(--panel); border:1px solid var(--line); border-radius:12px; padding:14px 16px; }}
.progh {{ font-size:12px; letter-spacing:.08em; text-transform:uppercase; color:var(--muted);
  display:flex; align-items:center; gap:10px; flex-wrap:wrap; margin-bottom:11px; }}
.progn {{ font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace; color:var(--accent);
  background:color-mix(in srgb,var(--accent) 14%,transparent); padding:1px 8px; border-radius:20px; font-size:12px; }}
.est-tag {{ text-transform:none; letter-spacing:0; color:var(--live); font-size:11.5px; }}
.runs {{ display:grid; gap:7px; }}
.run {{ display:grid; grid-template-columns:118px 1fr 42px auto; align-items:center; gap:11px;
  font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace; font-variant-numeric:tabular-nums; font-size:12.5px; }}
.run-l {{ color:var(--ink); }}
.run-bar {{ height:9px; background:var(--line2); border-radius:6px; overflow:hidden; }}
.run-fill {{ display:block; height:100%; background:var(--accent); border-radius:6px; transition:width .6s ease; }}
.run-fill.est {{ background:repeating-linear-gradient(45deg,var(--live),var(--live) 5px,transparent 5px,transparent 10px);
  opacity:.85; }}
.run-p {{ text-align:right; color:var(--ink); }}
.run-d {{ color:var(--muted); font-size:11.5px; }}
.legend {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(220px,1fr)); gap:10px; margin-top:16px; }}
.leg {{ background:var(--panel); border:1px solid var(--line2); border-radius:10px; padding:11px 13px;
  display:flex; flex-direction:column; gap:2px; }}
.leg code {{ font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace; font-size:12.5px;
  color:var(--accent); }}
.leg b {{ font-size:13.5px; font-weight:600; }}
.leg span {{ font-size:12.5px; color:var(--muted); }}
.foot {{ margin-top:24px; padding-top:16px; border-top:1px solid var(--line2); color:var(--muted);
  font-size:12.5px; display:flex; flex-wrap:wrap; gap:6px 18px; }}
.foot code {{ font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace; color:var(--ink); }}
</style>
<div class="wrap">
  <div class="eyebrow"><span class="dot"></span> live &middot; lattice monte carlo</div>
  <h1>SU(2) + spin-3 Higgs &rarr; 2T &mdash; (&beta;, &kappa;) phase diagram</h1>
  <p class="sub">Mapping the plane as data lands: the freezing line, the &beta;<sub>X</sub> ridge, the
  localization crossover, and the reduced-2T deconfinement. White markers trace each &kappa;'s
  susceptibility maximum &mdash; the ridge loci.</p>
  <div class="bar">{chips}</div>
  <div class="figure"><img src="data:image/png;base64,{b64}" alt="beta-kappa phase-diagram contour panels"></div>
  {prog_panel}
  <div class="legend">{leg_html}</div>
  <div class="foot">
    <span>cold branch shown; hot&equiv;cold gate flags metastability at the freezing line</span>
    <span>new points appear as runs <b>finish</b> (L=6 runs write results at the end, ~2&ndash;3h);
    the map is <b>republished every ~30 min</b></span>
    <span>&kappa;&rarr;&infin; extrapolated, compared to 2T &mdash; never anchored</span>
  </div>
</div>'''
open(out, 'w').write(html)
print(f'wrote {out}  ({npts} points, phase={phase})')
