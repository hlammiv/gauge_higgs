# Where the data for the figures are (checked 12-29)
All figure scripts of the matching campaign were run from the stored data without writing (12-29): all seven complete.
| figure | script | data |
|---|---|---|
| phase_diagram_scaling.png | scripts/phase_figure2.py | stage6-9, 12-18, 23, 24, phase* |
| phase_diagram_2T_2I.png | scripts/phase_figure.py | phase*, stage6, stage9 |
| phase_diagram_LO_all.png, _S1080.png | scripts/heff_figure_all.py, heff_figure.py | stage25 (also .done files), stage23, 24 |
| stage3_matching.png | scripts/stage3_figure.py | stage3* |
| glueball_SU3.png | scripts/glueball_plot_su3.py | stage35, stage40, stage41 |
| glueball_S1080.png | scripts/glueball_plot_S1080.py | stage35, stage40, stage41 |
| glueball_meff_SU2_0pp.png, _2pp.png | scripts/glueball_meff_su2.py | stage35, stage38, stage42 |
| glueball_SU2.png | scripts/glueball_plot_su2.py | stage35, stage38, stage42 |
| glueball_2T.png, glueball_2T_meff.png | scripts/glueball_plot_2T.py, glueball_meff_plot.py (after glueball_fit.py) | stage35, stage38 |
| tables: T_c / sqrt(sigma), windows, tunings, reduced action | poly_fss.py, torelon.py, glueball_table.py, reduce_*.py | stage29-41, stage39/corr_S216.pkl |
Copies: (1) this repository, small outputs and tables; (2) desktop, all raw outputs, about 100 MB outside git (stage22-29, 35, 38, 40 mainly); (3) lenore `~/higgs_matching/backup`, made with `scripts/backup_campaign.sh`: compressed archive of everything of the campaign outside git, and the commits not yet on GitHub, checksums verified. Run it again after stages 37, 38, 41, 42.
`remote_only/<host>/`: outputs that existed only on lenore, loranne, LQ or were longer there (partly the same runs under the folder names *_len, *_lor).
Kept per run: Polyakov loop and action histories every 4 sweeps; torelon and glueball correlators as 20 block averages per run (t up to 6, three smearings, three loops). NOT kept: the gauge lattices of most runs; another observable or another smearing means new runs.

12-30: `glueball_SU2.png`, `glueball_SU3.png` and `tc_continuum.png` now come from `scripts/continuum_plots.py` (replaces glueball_plot_su2.py, _su3.py, _S1080.py), masses from `scripts/continuum_points.py` -> `stage43/continuum_points.json` (errors: larger of between runs and between blocks), fit results `stage43/continuum_fits.txt`, T_c table inside the script.
