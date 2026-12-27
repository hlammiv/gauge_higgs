# Stage 33 (12-26/27): from the Higgs theory to the tuned discrete actions
RESULT: for all seven groups the discrete action with a scaling window is connected to the Higgs theory at finite kappa (2T 5, 36x3 2.5, 72x3 3, 216x3 3.5, 360x3 4) by a path of actions inside the scaling region without a transition (2O, 2I: plain action = kappa infinite). Short-distance differences are large for the SU(3) groups: relative entropy 1.7-2.7 per link (upper bound, constant-beta paths), .14 for 2T.
Limits: 8^4, three or four points on 12^4; one path per group; the absence of a transition = no metastability, equal results from both starts, fluctuation of D per volume not growing. Sigma(36x3) at kappa 2.5 has a long-lived ordered state for t = .25-.5 (section D). The path itself is a tool (it contains the continuous links), not a discrete action.
## A. Window of the Sigma(216x3) action above s = 1.2 (`p33_a_lenore.jobs`)
s = 1.25, 1.3, 1.35: the 4^4 and 3^3 crystals carried over from Sigma(36x3) melt in all 12 runs (within 600 sweeps). Half-frozen 6^4 lattices do not move in 8000 sweeps (pinned wall, as at s = 1-1.1): no information.
Frozen state: its exponent per site is -2.63 s, that of the unfrozen state +17.1 s at s = 1.2 (18^3 x 6 runs), and at s = 1 the unfrozen state is better by 28 per site; since d(difference)/ds = <S>_unfrozen + 2.63 > 0, its advantage GROWS with s. Freezing does not limit the window from above. b on 12^4 (2x2 / 2x3, 4000 + 5000 sweeps): s = 1.25 5.964(2)/5.981(3), 1.3 5.987(2)/6.000(3), 1.35 6.011(4)/6.022(6). RESULT: window extended from 1-1.20 to 1-1.35, b 5.78-6.02; the T = 6 transition (s 1.2-1.25) lies inside.
## B. Path from the Higgs theory to the tuned actions
`loopact` with OC_BR=kappa:beta:t (head of src/loopact.cpp): exponent (1-t) beta sum Re Tr P(hM)/N + t S(h) + 2 kappa sum W(M). t = 0: full Higgs theory at finite kappa; t = 1: tuned discrete action (M decoupled). 2O, 2I use the plain action = the Higgs theory at kappa = infinity, nothing to do.
Tests: output without OC_BR bit-identical; t = 0 reproduces the earlier Sigma(36x3) runs (h plaquette .2086(10), .2075 on 12^4) and su2_loops for 2T (U .5741 / .5748, h .5087 / .5088); t = 1 reproduces 2T alone (.6058 / .6061).
Scan `p33_b_*.jobs`: 8^4, hot, beta 5.8 (2T 2.35), kappa 5, 2.5, 3, 3.5, 4 for 2T, 36x3, 72x3, 216x3, 360x3; t = 0, .1, ..., 1.

### First scan (constant beta and s, so b not constant)
```
2T     t 0.00 hot   h plaq 0.6275  b 2.481(0.001)  2.484(0.002)  D/site    0.017(0.001) var*V    1.6  halves 0.018 0.016  Re Tr M/N 0.9886
2T     t 0.10 hot   h plaq 0.6154  b 2.410(0.004)  2.411(0.005)  D/site    0.164(0.001) var*V    1.3  halves 0.163 0.164  Re Tr M/N 0.9887
2T     t 0.20 hot   h plaq 0.6097  b 2.380(0.002)  2.382(0.003)  D/site    0.286(0.001) var*V    1.2  halves 0.286 0.285  Re Tr M/N 0.9887
2T     t 0.30 hot   h plaq 0.6063  b 2.362(0.001)  2.363(0.002)  D/site    0.397(0.000) var*V    1.1  halves 0.397 0.397  Re Tr M/N 0.9888
2T     t 0.40 hot   h plaq 0.6044  b 2.347(0.001)  2.348(0.001)  D/site    0.504(0.001) var*V    1.0  halves 0.503 0.504  Re Tr M/N 0.9888
2T     t 0.50 hot   h plaq 0.6034  b 2.340(0.001)  2.341(0.001)  D/site    0.607(0.000) var*V    1.0  halves 0.607 0.608  Re Tr M/N 0.9888
2T     t 0.60 hot   h plaq 0.6034  b 2.336(0.001)  2.337(0.001)  D/site    0.710(0.000) var*V    1.0  halves 0.710 0.710  Re Tr M/N 0.9888
2T     t 0.70 hot   h plaq 0.6037  b 2.336(0.001)  2.338(0.002)  D/site    0.813(0.000) var*V    1.0  halves 0.813 0.813  Re Tr M/N 0.9888
2T     t 0.80 hot   h plaq 0.6043  b 2.341(0.002)  2.342(0.002)  D/site    0.916(0.001) var*V    1.0  halves 0.916 0.916  Re Tr M/N 0.9887
2T     t 0.90 hot   h plaq 0.6048  b 2.344(0.002)  2.345(0.002)  D/site    1.019(0.000) var*V    1.1  halves 1.019 1.019  Re Tr M/N 0.9886
2T     t 1.00 hot   h plaq 0.6056  b 2.350(0.001)  2.350(0.002)  D/site    1.124(0.000) var*V    1.0  halves 1.125 1.124  Re Tr M/N 0.9885
   2T: relative entropy per link, Higgs->tuned 0.145, tuned->Higgs 0.131
S108   t 0.00 hot   h plaq 0.2153  b 5.808(0.009)  5.833(0.018)  D/site  -18.118(0.004) var*V   22.4  halves -18.124 -18.112  Re Tr M/N 0.7749
S108   t 0.10 hot   h plaq 0.2256  b 5.499(0.004)  5.518(0.013)  D/site  -15.495(0.006) var*V   26.6  halves -15.502 -15.487  Re Tr M/N 0.7804
S108   t 0.20 hot   h plaq 0.2321  b 5.217(0.011)  5.252(0.032)  D/site  -13.142(0.003) var*V   21.5  halves -13.142 -13.142  Re Tr M/N 0.7837
S108   t 0.30 hot   h plaq 0.2498  b 5.059(0.009)  5.060(0.033)  D/site  -11.153(0.003) var*V   19.0  halves -11.151 -11.154  Re Tr M/N 0.7863
S108   t 0.40 hot   h plaq 0.2764  b 5.051(0.008)  5.062(0.033)  D/site   -9.233(0.002) var*V   19.1  halves -9.238 -9.229  Re Tr M/N 0.7883
S108   t 0.50 hot   h plaq 0.3129  b 5.157(0.004)  5.140(0.013)  D/site   -7.244(0.002) var*V   22.1  halves -7.243 -7.244  Re Tr M/N 0.7895
S108   t 0.60 hot   h plaq 0.3593  b 5.344(0.003)  5.329(0.007)  D/site   -5.108(0.003) var*V   23.4  halves -5.107 -5.110  Re Tr M/N 0.7896
S108   t 0.70 hot   h plaq 0.4050  b 5.496(0.002)  5.497(0.003)  D/site   -2.889(0.004) var*V   22.6  halves -2.895 -2.883  Re Tr M/N 0.7880
S108   t 0.80 hot   h plaq 0.4392  b 5.604(0.003)  5.603(0.003)  D/site   -0.745(0.003) var*V   21.2  halves -0.738 -0.753  Re Tr M/N 0.7844
S108   t 0.90 hot   h plaq 0.4612  b 5.706(0.003)  5.703(0.005)  D/site    1.257(0.004) var*V   18.5  halves 1.263 1.252  Re Tr M/N 0.7794
S108   t 1.00 hot   h plaq 0.4742  b 5.796(0.004)  5.793(0.004)  D/site    3.086(0.004) var*V   16.6  halves 3.087 3.084  Re Tr M/N 0.7739
   S108: relative entropy per link, Higgs->tuned 2.748, tuned->Higgs 2.553
S216   t 0.00 hot   h plaq 0.2482  b 5.805(0.006)  5.793(0.006)  D/site  -17.747(0.006) var*V   18.8  halves -17.754 -17.741  Re Tr M/N 0.8113
S216   t 0.10 hot   h plaq 0.2511  b 5.526(0.004)  5.549(0.004)  D/site  -15.551(0.006) var*V   21.5  halves -15.550 -15.553  Re Tr M/N 0.8158
S216   t 0.20 hot   h plaq 0.2485  b 5.280(0.005)  5.325(0.015)  D/site  -13.529(0.002) var*V   18.5  halves -13.528 -13.530  Re Tr M/N 0.8187
S216   t 0.30 hot   h plaq 0.2539  b 5.122(0.006)  5.154(0.013)  D/site  -11.834(0.002) var*V   17.0  halves -11.838 -11.830  Re Tr M/N 0.8207
S216   t 0.40 hot   h plaq 0.2660  b 5.062(0.008)  5.048(0.026)  D/site  -10.239(0.002) var*V   14.1  halves -10.240 -10.238  Re Tr M/N 0.8220
S216   t 0.50 hot   h plaq 0.2846  b 5.112(0.006)  5.093(0.016)  D/site   -8.619(0.002) var*V   16.4  halves -8.619 -8.619  Re Tr M/N 0.8227
S216   t 0.60 hot   h plaq 0.3128  b 5.254(0.003)  5.257(0.014)  D/site   -6.860(0.003) var*V   19.1  halves -6.862 -6.857  Re Tr M/N 0.8227
S216   t 0.70 hot   h plaq 0.3510  b 5.422(0.001)  5.420(0.005)  D/site   -4.859(0.003) var*V   21.3  halves -4.856 -4.863  Re Tr M/N 0.8219
S216   t 0.80 hot   h plaq 0.3876  b 5.572(0.001)  5.575(0.002)  D/site   -2.700(0.003) var*V   21.8  halves -2.703 -2.697  Re Tr M/N 0.8195
S216   t 0.90 hot   h plaq 0.4118  b 5.690(0.001)  5.698(0.002)  D/site   -0.599(0.005) var*V   19.8  halves -0.592 -0.605  Re Tr M/N 0.8157
S216   t 1.00 hot   h plaq 0.4263  b 5.808(0.004)  5.838(0.004)  D/site    1.356(0.003) var*V   20.4  halves 1.357 1.355  Re Tr M/N 0.8111
   S216: relative entropy per link, Higgs->tuned 2.362, tuned->Higgs 2.414
S1080  t 0.00 hot   h plaq 0.3682  b 5.812(0.003)  5.818(0.005)  D/site   -7.320(0.003) var*V   16.3  halves -7.315 -7.325  Re Tr M/N 0.8964
S1080  t 0.10 hot   h plaq 0.3792  b 5.642(0.002)  5.648(0.003)  D/site   -5.769(0.004) var*V   16.3  halves -5.775 -5.763  Re Tr M/N 0.9000
S1080  t 0.20 hot   h plaq 0.3823  b 5.513(0.002)  5.514(0.002)  D/site   -4.294(0.002) var*V   13.7  halves -4.295 -4.293  Re Tr M/N 0.9026
S1080  t 0.30 hot   h plaq 0.3891  b 5.425(0.001)  5.423(0.004)  D/site   -3.006(0.002) var*V   11.4  halves -3.005 -3.006  Re Tr M/N 0.9044
S1080  t 0.40 hot   h plaq 0.4007  b 5.391(0.001)  5.388(0.003)  D/site   -1.827(0.001) var*V   11.0  halves -1.829 -1.825  Re Tr M/N 0.9054
S1080  t 0.50 hot   h plaq 0.4165  b 5.393(0.002)  5.383(0.003)  D/site   -0.678(0.001) var*V   10.9  halves -0.677 -0.678  Re Tr M/N 0.9058
S1080  t 0.60 hot   h plaq 0.4361  b 5.432(0.001)  5.420(0.003)  D/site    0.484(0.002) var*V   11.8  halves 0.488 0.481  Re Tr M/N 0.9055
S1080  t 0.70 hot   h plaq 0.4606  b 5.501(0.001)  5.495(0.002)  D/site    1.716(0.002) var*V   12.4  halves 1.719 1.713  Re Tr M/N 0.9045
S1080  t 0.80 hot   h plaq 0.4891  b 5.586(0.001)  5.578(0.002)  D/site    3.051(0.003) var*V   13.7  halves 3.052 3.050  Re Tr M/N 0.9026
S1080  t 0.90 hot   h plaq 0.5164  b 5.689(0.001)  5.682(0.002)  D/site    4.483(0.001) var*V   13.7  halves 4.483 4.484  Re Tr M/N 0.8999
S1080  t 1.00 hot   h plaq 0.5371  b 5.803(0.003)  5.793(0.002)  D/site    5.941(0.002) var*V   13.9  halves 5.945 5.936  Re Tr M/N 0.8963
   S1080: relative entropy per link, Higgs->tuned 1.667, tuned->Higgs 1.648
```
No jump in D and no peak in its fluctuation; both Creutz ratios agree throughout. But b dips in the middle (5.05 for 36x3, 72x3; 5.39 for 360x3), i.e. leaves the scaling region: repeated at constant b with beta and s multiplied by x(t) (`p33_e_*.jobs`, Q_*).
Relative entropies are those of (h, M) jointly: upper bounds for h alone.

Sigma(216x3), same scan (b never below 5.68):
```
S648   t 0.00 hot   h plaq 0.3340  b 5.811(0.005)  5.811(0.008)  D/site   -9.859(0.002) var*V   22.3  halves -9.854 -9.864  Re Tr M/N 0.8740
S648   t 0.10 hot   h plaq 0.3708  b 5.767(0.002)  5.774(0.005)  D/site   -7.749(0.002) var*V   21.9  halves -7.746 -7.751  Re Tr M/N 0.8793
S648   t 0.20 hot   h plaq 0.3995  b 5.733(0.003)  5.741(0.003)  D/site   -5.876(0.002) var*V   17.7  halves -5.879 -5.874  Re Tr M/N 0.8830
S648   t 0.30 hot   h plaq 0.4210  b 5.703(0.003)  5.712(0.004)  D/site   -4.171(0.003) var*V   16.9  halves -4.175 -4.168  Re Tr M/N 0.8853
S648   t 0.40 hot   h plaq 0.4369  b 5.685(0.002)  5.692(0.002)  D/site   -2.563(0.002) var*V   15.8  halves -2.558 -2.568  Re Tr M/N 0.8865
S648   t 0.50 hot   h plaq 0.4489  b 5.676(0.002)  5.682(0.003)  D/site   -0.995(0.002) var*V   15.3  halves -0.998 -0.993  Re Tr M/N 0.8865
S648   t 0.60 hot   h plaq 0.4584  b 5.679(0.002)  5.689(0.002)  D/site    0.567(0.002) var*V   15.4  halves 0.567 0.567  Re Tr M/N 0.8856
S648   t 0.70 hot   h plaq 0.4661  b 5.689(0.002)  5.698(0.002)  D/site    2.150(0.002) var*V   15.2  halves 2.150 2.151  Re Tr M/N 0.8837
S648   t 0.80 hot   h plaq 0.4722  b 5.720(0.002)  5.730(0.003)  D/site    3.766(0.002) var*V   16.9  halves 3.764 3.768  Re Tr M/N 0.8810
S648   t 0.90 hot   h plaq 0.4771  b 5.759(0.002)  5.770(0.003)  D/site    5.403(0.002) var*V   16.4  halves 5.399 5.406  Re Tr M/N 0.8777
S648   t 1.00 hot   h plaq 0.4808  b 5.816(0.003)  5.836(0.005)  D/site    7.063(0.003) var*V   16.4  halves 7.067 7.059  Re Tr M/N 0.8738
   S648: relative entropy per link, Higgs->tuned 2.193, tuned->Higgs 2.037
```
Constant b for this group: `p33_f_desk.jobs`.

## C. Path at constant coupling (12-27): beta and s both multiplied by x(t), b = 5.75-5.8 (`scripts/bridge_q.py <tag> <group>`)
Tags: Q, R = scans in x; H = hot starts at the chosen x(t); C = frozen (cold) starts; V = 12^4.
Sigma(72x3), Sigma(216x3), Sigma(360x3): at all 11 steps hot and frozen starts give the same plaquette, b and D (33 of 33 frozen starts melt), 12^4 at t = .3, .5, .7 agrees with 8^4, fluctuation of D per volume does not grow. So: Higgs theory at finite kappa and tuned action are connected inside the scaling region without a transition. Creutz ratios differ by up to .04 for 72x3 at t = .1-.2, otherwise by .02 or less.
Sigma(36x3): hot starts scale at every t (x = 1.09-1.11 in the middle; freezes at x about 1.145 for t = .3-.4), 12^4 agrees at t = .3-.6; frozen starts melt at t <= .2 and >= .6 but at t = .25-.5 stay in a partly ordered state (h plaquette .52-.54). Half/half lattices show it is only metastable, see section D.
```
H: S108   t 0.00 1.000 h plaq 0.2151  b 5.812(0.009)  5.790(0.012)  D/site  -18.105(0.005) var*V   23.5  halves -18.105 -18.104  M 0.7750
H: S108   t 0.10 1.055 h plaq 0.2706  b 5.809(0.006)  5.850(0.011)  D/site  -17.481(0.004) var*V   23.7  halves -17.480 -17.481  M 0.7832
H: S108   t 0.20 1.090 h plaq 0.3412  b 5.818(0.007)  5.877(0.010)  D/site  -15.681(0.004) var*V   27.5  halves -15.678 -15.684  M 0.7926
H: S108   t 0.25 1.092 h plaq 0.3697  b 5.792(0.005)  5.853(0.009)  D/site  -14.343(0.004) var*V   26.9  halves -14.342 -14.344  M 0.7962
H: S108   t 0.30 1.095 h plaq 0.3984  b 5.810(0.006)  5.854(0.008)  D/site  -13.054(0.005) var*V   28.3  halves -13.053 -13.056  M 0.7991
H: S108   t 0.35 1.095 h plaq 0.4184  b 5.794(0.004)  5.827(0.008)  D/site  -11.755(0.004) var*V   24.3  halves -11.753 -11.756  M 0.8007
H: S108   t 0.40 1.094 h plaq 0.4355  b 5.796(0.005)  5.813(0.008)  D/site  -10.479(0.005) var*V   25.8  halves -10.482 -10.475  M 0.8014
H: S108   t 0.45 1.095 h plaq 0.4457  b 5.769(0.007)  5.778(0.007)  D/site   -9.243(0.003) var*V   22.8  halves -9.246 -9.241  M 0.8011
H: S108   t 0.50 1.094 h plaq 0.4502  b 5.730(0.005)  5.732(0.006)  D/site   -7.980(0.003) var*V   23.2  halves -7.984 -7.975  M 0.7999
H: S108   t 0.60 1.110 h plaq 0.4781  b 5.796(0.004)  5.796(0.005)  D/site   -5.687(0.003) var*V   24.3  halves -5.689 -5.685  M 0.7979
H: S108   t 0.70 1.100 h plaq 0.4820  b 5.780(0.005)  5.771(0.004)  D/site   -3.105(0.003) var*V   24.3  halves -3.100 -3.111  M 0.7926
H: S108   t 0.80 1.083 h plaq 0.4836  b 5.782(0.003)  5.774(0.005)  D/site   -0.686(0.004) var*V   21.5  halves -0.680 -0.691  M 0.7864
H: S108   t 0.90 1.050 h plaq 0.4813  b 5.794(0.003)  5.789(0.004)  D/site    1.442(0.003) var*V   21.0  halves 1.442 1.442  M 0.7800
H: S108   t 1.00 1.000 h plaq 0.4751  b 5.809(0.005)  5.803(0.007)  D/site    3.098(0.004) var*V   15.6  halves 3.095 3.102  M 0.7739
C: S108   t 0.00 1.000 h plaq 0.2154  b 5.811(0.009)  5.859(0.025)  D/site  -18.109(0.008) var*V   25.5  halves -18.102 -18.115  M 0.7750
C: S108   t 0.10 1.055 h plaq 0.2708  b 5.799(0.005)  5.866(0.020)  D/site  -17.468(0.006) var*V   23.2  halves -17.457 -17.479  M 0.7832
C: S108   t 0.20 1.090 h plaq 0.3419  b 5.816(0.006)  5.882(0.009)  D/site  -15.676(0.004) var*V   27.7  halves -15.675 -15.678  M 0.7928
C: S108   t 0.25 1.092 h plaq 0.5234  b 10.000(0.000)  10.000(0.000)  D/site  -13.595(0.005) var*V   20.5  halves -13.588 -13.603  M 0.8141
C: S108   t 0.30 1.095 h plaq 0.5377  b 10.000(0.000)  10.000(0.000)  D/site  -12.656(0.005) var*V   19.0  halves -12.657 -12.654  M 0.8143
C: S108   t 0.35 1.095 h plaq 0.5414  b 10.000(0.000)  10.000(0.000)  D/site  -11.652(0.005) var*V   21.5  halves -11.660 -11.644  M 0.8132
C: S108   t 0.40 1.094 h plaq 0.5347  b 10.000(0.000)  10.000(0.000)  D/site  -10.537(0.005) var*V   22.8  halves -10.542 -10.532  M 0.8107
C: S108   t 0.45 1.095 h plaq 0.5330  b 10.000(0.000)  10.000(0.000)  D/site   -9.421(0.006) var*V   20.8  halves -9.417 -9.426  M 0.8085
C: S108   t 0.50 1.094 h plaq 0.5263  b 8.980(0.064)  10.000(0.017)  D/site   -8.166(0.005) var*V   24.2  halves -8.174 -8.159  M 0.8058
C: S108   t 0.60 1.110 h plaq 0.4843  b 5.892(0.033)  5.917(0.050)  D/site   -5.695(0.006) var*V   26.0  halves -5.697 -5.692  M 0.7983
C: S108   t 0.70 1.100 h plaq 0.4826  b 5.795(0.006)  5.796(0.008)  D/site   -3.111(0.003) var*V   27.0  halves -3.110 -3.111  M 0.7926
C: S108   t 0.80 1.083 h plaq 0.4833  b 5.785(0.004)  5.777(0.006)  D/site   -0.692(0.002) var*V   23.7  halves -0.691 -0.693  M 0.7864
C: S108   t 0.90 1.050 h plaq 0.4818  b 5.815(0.007)  5.806(0.010)  D/site    1.443(0.007) var*V   22.2  halves 1.434 1.451  M 0.7800
C: S108   t 1.00 1.000 h plaq 0.4751  b 5.810(0.008)  5.813(0.010)  D/site    3.098(0.005) var*V   16.7  halves 3.090 3.106  M 0.7739
V: S108   t 0.30 1.095 h plaq 0.3979  b 5.799(0.002)  5.841(0.003)  D/site  -13.059(0.002) var*V   26.8  halves -13.061 -13.056  M 0.7991
V: S108   t 0.40 1.094 h plaq 0.4337  b 5.781(0.002)  5.794(0.002)  D/site  -10.478(0.001) var*V   27.0  halves -10.479 -10.477  M 0.8013
V: S108   t 0.50 1.094 h plaq 0.4530  b 5.750(0.002)  5.755(0.002)  D/site   -7.984(0.001) var*V   23.9  halves -7.986 -7.981  M 0.8002
V: S108   t 0.60 1.110 h plaq 0.4791  b 5.805(0.001)  5.802(0.002)  D/site   -5.689(0.002) var*V   27.0  halves -5.692 -5.686  M 0.7980
```
```
H: S216   t 0.00 1.000 h plaq 0.2478  b 5.788(0.005)  5.777(0.010)  D/site  -17.736(0.005) var*V   17.6  halves -17.742 -17.730  M 0.8113
H: S216   t 0.10 1.045 h plaq 0.2854  b 5.784(0.006)  5.808(0.011)  D/site  -17.172(0.005) var*V   21.4  halves -17.160 -17.184  M 0.8171
H: S216   t 0.20 1.083 h plaq 0.3273  b 5.791(0.006)  5.831(0.010)  D/site  -16.061(0.006) var*V   22.1  halves -16.063 -16.060  M 0.8230
H: S216   t 0.30 1.107 h plaq 0.3626  b 5.769(0.002)  5.792(0.004)  D/site  -14.363(0.004) var*V   21.4  halves -14.373 -14.354  M 0.8278
H: S216   t 0.40 1.125 h plaq 0.3922  b 5.766(0.003)  5.784(0.005)  D/site  -12.406(0.002) var*V   22.9  halves -12.405 -12.408  M 0.8307
H: S216   t 0.50 1.146 h plaq 0.4163  b 5.780(0.003)  5.786(0.003)  D/site  -10.360(0.005) var*V   25.3  halves -10.349 -10.371  M 0.8316
H: S216   t 0.60 1.152 h plaq 0.4304  b 5.777(0.003)  5.782(0.004)  D/site   -7.943(0.003) var*V   27.2  halves -7.938 -7.949  M 0.8301
H: S216   t 0.70 1.143 h plaq 0.4378  b 5.786(0.002)  5.791(0.003)  D/site   -5.303(0.003) var*V   27.6  halves -5.300 -5.307  M 0.8267
H: S216   t 0.80 1.105 h plaq 0.4362  b 5.780(0.002)  5.786(0.003)  D/site   -2.664(0.004) var*V   24.6  halves -2.665 -2.662  M 0.8216
H: S216   t 0.90 1.048 h plaq 0.4297  b 5.781(0.002)  5.791(0.002)  D/site   -0.423(0.002) var*V   20.2  halves -0.425 -0.422  M 0.8161
H: S216   t 1.00 1.000 h plaq 0.4262  b 5.811(0.003)  5.841(0.005)  D/site    1.353(0.004) var*V   17.1  halves 1.351 1.355  M 0.8111
C: S216   t 0.00 1.000 h plaq 0.2492  b 5.813(0.014)  5.877(0.014)  D/site  -17.766(0.008) var*V   18.9  halves -17.782 -17.750  M 0.8114
C: S216   t 0.10 1.045 h plaq 0.2855  b 5.778(0.010)  5.804(0.016)  D/site  -17.167(0.009) var*V   21.3  halves -17.181 -17.153  M 0.8171
C: S216   t 0.20 1.083 h plaq 0.3281  b 5.794(0.004)  5.837(0.017)  D/site  -16.045(0.005) var*V   21.1  halves -16.052 -16.039  M 0.8231
C: S216   t 0.30 1.107 h plaq 0.3636  b 5.783(0.005)  5.806(0.018)  D/site  -14.364(0.009) var*V   22.0  halves -14.371 -14.357  M 0.8279
C: S216   t 0.40 1.125 h plaq 0.3926  b 5.773(0.006)  5.793(0.008)  D/site  -12.415(0.009) var*V   24.0  halves -12.427 -12.404  M 0.8306
C: S216   t 0.50 1.146 h plaq 0.4172  b 5.786(0.004)  5.790(0.005)  D/site  -10.367(0.004) var*V   24.7  halves -10.364 -10.369  M 0.8316
C: S216   t 0.60 1.152 h plaq 0.4310  b 5.782(0.005)  5.781(0.004)  D/site   -7.942(0.005) var*V   21.4  halves -7.936 -7.948  M 0.8301
C: S216   t 0.70 1.143 h plaq 0.4384  b 5.792(0.005)  5.807(0.007)  D/site   -5.293(0.006) var*V   19.5  halves -5.288 -5.299  M 0.8266
C: S216   t 0.80 1.105 h plaq 0.4371  b 5.789(0.003)  5.801(0.006)  D/site   -2.648(0.004) var*V   24.5  halves -2.645 -2.651  M 0.8216
C: S216   t 0.90 1.048 h plaq 0.4298  b 5.778(0.004)  5.789(0.003)  D/site   -0.433(0.007) var*V   19.2  halves -0.422 -0.444  M 0.8162
C: S216   t 1.00 1.000 h plaq 0.4266  b 5.829(0.004)  5.854(0.010)  D/site    1.379(0.006) var*V   17.6  halves 1.386 1.373  M 0.8111
V: S216   t 0.30 1.107 h plaq 0.3629  b 5.770(0.002)  5.797(0.002)  D/site  -14.361(0.002) var*V   23.9  halves -14.359 -14.363  M 0.8278
V: S216   t 0.50 1.146 h plaq 0.4163  b 5.775(0.002)  5.784(0.002)  D/site  -10.361(0.002) var*V   26.1  halves -10.362 -10.359  M 0.8316
V: S216   t 0.70 1.143 h plaq 0.4376  b 5.782(0.001)  5.787(0.002)  D/site   -5.306(0.001) var*V   23.7  halves -5.306 -5.306  M 0.8267
```
```
H: S648   t 0.00 1.000 h plaq 0.3339  b 5.810(0.005)  5.818(0.011)  D/site   -9.859(0.004) var*V   19.6  halves -9.857 -9.861  M 0.8740
H: S648   t 0.10 1.003 h plaq 0.3725  b 5.782(0.003)  5.785(0.004)  D/site   -7.781(0.003) var*V   18.4  halves -7.780 -7.783  M 0.8793
H: S648   t 0.20 1.011 h plaq 0.4061  b 5.785(0.003)  5.796(0.004)  D/site   -5.979(0.003) var*V   17.9  halves -5.981 -5.977  M 0.8832
H: S648   t 0.30 1.025 h plaq 0.4327  b 5.786(0.002)  5.793(0.004)  D/site   -4.378(0.003) var*V   16.8  halves -4.375 -4.381  M 0.8858
H: S648   t 0.40 1.036 h plaq 0.4508  b 5.779(0.002)  5.787(0.003)  D/site   -2.800(0.004) var*V   18.1  halves -2.799 -2.801  M 0.8871
H: S648   t 0.50 1.047 h plaq 0.4637  b 5.770(0.003)  5.775(0.003)  D/site   -1.206(0.003) var*V   17.1  halves -1.208 -1.203  M 0.8873
H: S648   t 0.60 1.050 h plaq 0.4715  b 5.751(0.001)  5.761(0.003)  D/site    0.467(0.003) var*V   15.2  halves 0.466 0.468  M 0.8863
H: S648   t 0.70 1.050 h plaq 0.4767  b 5.745(0.002)  5.757(0.004)  D/site    2.186(0.004) var*V   16.7  halves 2.185 2.187  M 0.8843
H: S648   t 0.80 1.030 h plaq 0.4780  b 5.749(0.003)  5.761(0.004)  D/site    3.877(0.003) var*V   18.0  halves 3.877 3.878  M 0.8814
H: S648   t 0.90 1.008 h plaq 0.4783  b 5.767(0.004)  5.776(0.003)  D/site    5.460(0.003) var*V   17.2  halves 5.461 5.458  M 0.8777
H: S648   t 1.00 1.000 h plaq 0.4807  b 5.804(0.003)  5.823(0.005)  D/site    7.058(0.003) var*V   16.7  halves 7.060 7.056  M 0.8737
C: S648   t 0.00 1.000 h plaq 0.3351  b 5.815(0.008)  5.844(0.011)  D/site   -9.858(0.004) var*V   26.6  halves -9.852 -9.864  M 0.8741
C: S648   t 0.10 1.003 h plaq 0.3722  b 5.781(0.009)  5.778(0.011)  D/site   -7.786(0.005) var*V   18.7  halves -7.785 -7.788  M 0.8793
C: S648   t 0.20 1.011 h plaq 0.4055  b 5.775(0.004)  5.791(0.004)  D/site   -5.984(0.006) var*V   20.4  halves -5.978 -5.989  M 0.8832
C: S648   t 0.30 1.025 h plaq 0.4327  b 5.788(0.004)  5.796(0.006)  D/site   -4.379(0.002) var*V   18.6  halves -4.376 -4.381  M 0.8858
C: S648   t 0.40 1.036 h plaq 0.4510  b 5.788(0.005)  5.792(0.006)  D/site   -2.804(0.006) var*V   16.2  halves -2.799 -2.808  M 0.8871
C: S648   t 0.50 1.047 h plaq 0.4636  b 5.763(0.002)  5.776(0.005)  D/site   -1.215(0.005) var*V   16.4  halves -1.221 -1.209  M 0.8873
C: S648   t 0.60 1.050 h plaq 0.4715  b 5.754(0.004)  5.762(0.004)  D/site    0.461(0.005) var*V   20.8  halves 0.465 0.457  M 0.8863
C: S648   t 0.70 1.050 h plaq 0.4769  b 5.759(0.004)  5.781(0.003)  D/site    2.187(0.005) var*V   17.4  halves 2.185 2.189  M 0.8843
C: S648   t 0.80 1.030 h plaq 0.4780  b 5.757(0.006)  5.772(0.008)  D/site    3.873(0.007) var*V   14.7  halves 3.865 3.882  M 0.8814
C: S648   t 0.90 1.008 h plaq 0.4783  b 5.763(0.006)  5.783(0.007)  D/site    5.459(0.005) var*V   16.8  halves 5.464 5.454  M 0.8777
C: S648   t 1.00 1.000 h plaq 0.4812  b 5.816(0.008)  5.837(0.010)  D/site    7.056(0.007) var*V   15.8  halves 7.048 7.064  M 0.8738
V: S648   t 0.30 1.025 h plaq 0.4327  b 5.785(0.001)  5.793(0.002)  D/site   -4.378(0.001) var*V   15.5  halves -4.379 -4.377  M 0.8858
V: S648   t 0.50 1.047 h plaq 0.4637  b 5.765(0.001)  5.773(0.001)  D/site   -1.204(0.002) var*V   15.2  halves -1.201 -1.207  M 0.8873
V: S648   t 0.70 1.050 h plaq 0.4769  b 5.747(0.002)  5.760(0.002)  D/site    2.188(0.002) var*V   18.5  halves 2.187 2.188  M 0.8844
```
```
H: S1080  t 0.00 1.000 h plaq 0.3679  b 5.806(0.007)  5.806(0.008)  D/site   -7.316(0.002) var*V   13.6  halves -7.316 -7.316  M 0.8964
H: S1080  t 0.10 1.025 h plaq 0.4013  b 5.790(0.003)  5.792(0.005)  D/site   -6.173(0.004) var*V   15.2  halves -6.177 -6.169  M 0.9004
H: S1080  t 0.20 1.047 h plaq 0.4336  b 5.776(0.004)  5.781(0.004)  D/site   -4.923(0.004) var*V   14.5  halves -4.924 -4.922  M 0.9039
H: S1080  t 0.30 1.062 h plaq 0.4634  b 5.782(0.003)  5.789(0.003)  D/site   -3.579(0.003) var*V   13.9  halves -3.576 -3.582  M 0.9066
H: S1080  t 0.40 1.070 h plaq 0.4860  b 5.773(0.004)  5.775(0.004)  D/site   -2.180(0.002) var*V   13.2  halves -2.179 -2.180  M 0.9082
H: S1080  t 0.50 1.076 h plaq 0.5069  b 5.783(0.003)  5.779(0.004)  D/site   -0.786(0.004) var*V   14.1  halves -0.792 -0.780  M 0.9088
H: S1080  t 0.60 1.072 h plaq 0.5186  b 5.773(0.002)  5.767(0.002)  D/site    0.637(0.002) var*V   14.9  halves 0.640 0.634  M 0.9080
H: S1080  t 0.70 1.060 h plaq 0.5250  b 5.759(0.003)  5.751(0.003)  D/site    2.042(0.002) var*V   15.2  halves 2.039 2.046  M 0.9062
H: S1080  t 0.80 1.045 h plaq 0.5313  b 5.772(0.002)  5.762(0.003)  D/site    3.419(0.002) var*V   14.9  halves 3.418 3.421  M 0.9036
H: S1080  t 0.90 1.020 h plaq 0.5321  b 5.772(0.003)  5.760(0.004)  D/site    4.693(0.004) var*V   15.3  halves 4.688 4.698  M 0.9001
H: S1080  t 1.00 1.000 h plaq 0.5369  b 5.803(0.004)  5.793(0.004)  D/site    5.940(0.003) var*V   13.8  halves 5.940 5.940  M 0.8963
C: S1080  t 0.00 1.000 h plaq 0.3676  b 5.805(0.007)  5.800(0.011)  D/site   -7.311(0.006) var*V   14.3  halves -7.312 -7.311  M 0.8964
C: S1080  t 0.10 1.025 h plaq 0.4008  b 5.783(0.005)  5.787(0.005)  D/site   -6.161(0.006) var*V   12.1  halves -6.158 -6.163  M 0.9004
C: S1080  t 0.20 1.047 h plaq 0.4334  b 5.766(0.003)  5.765(0.005)  D/site   -4.906(0.006) var*V   15.5  halves -4.910 -4.902  M 0.9039
C: S1080  t 0.30 1.062 h plaq 0.4628  b 5.777(0.004)  5.781(0.007)  D/site   -3.576(0.005) var*V   13.4  halves -3.576 -3.576  M 0.9066
C: S1080  t 0.40 1.070 h plaq 0.4870  b 5.782(0.003)  5.788(0.003)  D/site   -2.177(0.006) var*V   15.1  halves -2.172 -2.182  M 0.9082
C: S1080  t 0.50 1.076 h plaq 0.5066  b 5.777(0.005)  5.773(0.004)  D/site   -0.783(0.005) var*V   14.2  halves -0.780 -0.785  M 0.9087
C: S1080  t 0.60 1.072 h plaq 0.5191  b 5.778(0.005)  5.772(0.006)  D/site    0.644(0.006) var*V   13.8  halves 0.642 0.646  M 0.9080
C: S1080  t 0.70 1.060 h plaq 0.5250  b 5.758(0.003)  5.752(0.004)  D/site    2.044(0.005) var*V   16.0  halves 2.045 2.044  M 0.9062
C: S1080  t 0.80 1.045 h plaq 0.5309  b 5.765(0.003)  5.754(0.004)  D/site    3.425(0.006) var*V   13.7  halves 3.426 3.425  M 0.9035
C: S1080  t 0.90 1.020 h plaq 0.5319  b 5.765(0.002)  5.752(0.003)  D/site    4.681(0.004) var*V   15.7  halves 4.688 4.674  M 0.9002
C: S1080  t 1.00 1.000 h plaq 0.5371  b 5.807(0.005)  5.796(0.006)  D/site    5.938(0.005) var*V   15.1  halves 5.942 5.934  M 0.8963
V: S1080  t 0.30 1.062 h plaq 0.4632  b 5.780(0.002)  5.782(0.001)  D/site   -3.574(0.002) var*V   14.4  halves -3.571 -3.578  M 0.9066
V: S1080  t 0.50 1.076 h plaq 0.5068  b 5.782(0.001)  5.778(0.001)  D/site   -0.780(0.001) var*V   13.5  halves -0.778 -0.782  M 0.9088
V: S1080  t 0.70 1.060 h plaq 0.5247  b 5.757(0.002)  5.747(0.002)  D/site    2.043(0.001) var*V   13.8  halves 2.042 2.045  M 0.9062
```

## D. Sigma(36x3): the ordered state is only metastable (12-27)
Half/half lattices (HH_*, 8^4, lower half from a frozen start after 1500 sweeps, upper half from a hot start, `scripts/half.py`), kappa 2.5, t = .25, .3, .35, .4, .45, .5 at x(t) of section C, three runs each, 6000 sweeps: all 18 go to the scaling state within 250-1000 sweeps and stay there. So the partly ordered state of the frozen starts is not the equilibrium state.
Weaker coupling, kappa 2.5 (K_*, frozen starts, 3500 sweeps): x = 1.07, 1.08 still partly ordered at some t (b 5.63-5.73 where melted).
kappa = 2 (Lh hot, Lc frozen starts): at t = .2-.6, x = 1.05, 1.08, 1.11 all 15 frozen starts melt and agree with hot starts; b = 5.67-5.79 at x = 1.11. A route without any ordered state.
```
K_S108_t0.25_x1.070    plaq 0.338 0.337 0.344 0.342 0.343 0.339 |  chi22 0.397(0.004) b 5.669(0.005) chi23 0.331(0.006) b 5.689(0.007)
K_S108_t0.25_x1.080    plaq 0.356 0.356 0.353 0.354 0.354 0.357 |  chi22 0.358(0.002) b 5.729(0.004) chi23 0.288(0.003) b 5.763(0.005)
K_S108_t0.30_x1.070    plaq 0.362 0.359 0.352 0.355 0.356 0.352 |  chi22 0.429(0.006) b 5.628(0.008) chi23 0.370(0.007) b 5.645(0.008)
K_S108_t0.30_x1.080    plaq 0.515 0.515 0.516 0.513 0.519 0.521 |  chi22 0.077(0.001) b 10.000(0.000) chi23 0.044(0.001) b 10.000(0.000)
K_S108_t0.40_x1.070    plaq 0.514 0.514 0.514 0.516 0.515 0.516 |  chi22 0.096(0.002) b 9.335(0.096) chi23 0.057(0.001) b 10.000(0.000)
K_S108_t0.40_x1.080    plaq 0.526 0.526 0.524 0.526 0.527 0.523 |  chi22 0.083(0.001) b 10.000(0.000) chi23 0.049(0.001) b 10.000(0.000)
K_S108_t0.50_x1.070    plaq 0.421 0.423 0.421 0.422 0.419 0.424 |  chi22 0.436(0.003) b 5.619(0.004) chi23 0.387(0.005) b 5.625(0.005)
K_S108_t0.50_x1.080    plaq 0.510 0.510 0.497 0.478 0.454 0.439 |  chi22 0.199(0.026) b 6.523(0.308) chi23 0.125(0.020) b 6.969(0.431)
Lc_S108_t0.20_x1.110   plaq 0.310 0.309 0.309 0.310 0.309 0.311 0.310 0.310 |  chi22 0.331(0.002) b 5.782(0.004) chi23 0.245(0.004) b 5.868(0.012)
Lc_S108_t0.30_x1.110   plaq 0.358 0.359 0.360 0.360 0.359 0.359 0.360 0.357 |  chi22 0.375(0.003) b 5.697(0.004) chi23 0.302(0.002) b 5.737(0.004)
Lc_S108_t0.40_x1.110   plaq 0.405 0.400 0.402 0.404 0.400 0.401 0.399 0.402 |  chi22 0.384(0.003) b 5.686(0.004) chi23 0.323(0.003) b 5.699(0.004)
Lc_S108_t0.50_x1.110   plaq 0.435 0.431 0.431 0.432 0.430 0.436 0.434 0.432 |  chi22 0.390(0.003) b 5.678(0.004) chi23 0.335(0.003) b 5.686(0.003)
Lc_S108_t0.60_x1.110   plaq 0.459 0.454 0.456 0.457 0.458 0.461 0.458 0.455 |  chi22 0.369(0.003) b 5.708(0.005) chi23 0.315(0.003) b 5.713(0.006)
Lh_S108_t0.20_x1.110   plaq 0.311 0.312 0.311 0.309 0.309 0.309 0.310 0.311 |  chi22 0.329(0.001) b 5.785(0.002) chi23 0.248(0.005) b 5.858(0.016)
Lh_S108_t0.30_x1.110   plaq 0.362 0.362 0.363 0.359 0.360 0.359 0.356 0.357 |  chi22 0.370(0.003) b 5.705(0.007) chi23 0.298(0.004) b 5.745(0.007)
Lh_S108_t0.40_x1.110   plaq 0.400 0.401 0.404 0.404 0.404 0.403 0.403 0.402 |  chi22 0.383(0.002) b 5.687(0.003) chi23 0.319(0.004) b 5.705(0.007)
Lh_S108_t0.50_x1.110   plaq 0.435 0.434 0.431 0.432 0.429 0.432 0.433 0.431 |  chi22 0.393(0.003) b 5.674(0.003) chi23 0.339(0.004) b 5.680(0.004)
Lh_S108_t0.60_x1.110   plaq 0.458 0.457 0.457 0.458 0.459 0.460 0.460 0.457 |  chi22 0.367(0.002) b 5.711(0.004) chi23 0.318(0.002) b 5.708(0.005)
```

## E. 2T with frozen starts and 12^4 (kappa 5, beta 2.23, x = 1)
```
C 2T     t 0.00 1.000 h plaq 0.5776  b 2.288(0.003)  2.291(0.003)  D/site    0.554(0.001) var*V    1.2  halves 0.554 0.554  M 0.9886
C 2T     t 0.10 1.000 h plaq 0.5798  b 2.288(0.002)  2.287(0.003)  D/site    0.656(0.001) var*V    1.0  halves 0.658 0.655  M 0.9887
C 2T     t 0.20 1.000 h plaq 0.5824  b 2.288(0.002)  2.289(0.003)  D/site    0.758(0.001) var*V    0.9  halves 0.756 0.760  M 0.9887
C 2T     t 0.30 1.000 h plaq 0.5858  b 2.287(0.003)  2.290(0.003)  D/site    0.857(0.001) var*V    1.0  halves 0.857 0.857  M 0.9888
C 2T     t 0.40 1.000 h plaq 0.5887  b 2.291(0.002)  2.294(0.002)  D/site    0.953(0.001) var*V    0.9  halves 0.953 0.952  M 0.9888
C 2T     t 0.50 1.000 h plaq 0.5920  b 2.297(0.002)  2.294(0.003)  D/site    1.051(0.001) var*V    1.1  halves 1.050 1.053  M 0.9888
C 2T     t 0.60 1.000 h plaq 0.5949  b 2.305(0.003)  2.299(0.003)  D/site    1.148(0.001) var*V    1.0  halves 1.147 1.150  M 0.9888
C 2T     t 0.70 1.000 h plaq 0.5982  b 2.318(0.003)  2.316(0.004)  D/site    1.246(0.001) var*V    0.8  halves 1.246 1.246  M 0.9887
C 2T     t 0.80 1.000 h plaq 0.6010  b 2.331(0.003)  2.336(0.004)  D/site    1.342(0.001) var*V    0.9  halves 1.344 1.341  M 0.9887
C 2T     t 0.90 1.000 h plaq 0.6035  b 2.345(0.003)  2.349(0.003)  D/site    1.443(0.001) var*V    1.2  halves 1.443 1.443  M 0.9886
C 2T     t 1.00 1.000 h plaq 0.6063  b 2.356(0.003)  2.364(0.003)  D/site    1.539(0.002) var*V    1.1  halves 1.539 1.540  M 0.9885
H 2T     t 0.00 1.000 h plaq 0.5771  b 2.288(0.004)  2.288(0.005)  D/site    0.551(0.001) var*V    1.0  halves 0.551 0.551  M 0.9886
H 2T     t 0.10 1.000 h plaq 0.5795  b 2.285(0.003)  2.282(0.004)  D/site    0.654(0.001) var*V    1.0  halves 0.654 0.654  M 0.9887
H 2T     t 0.20 1.000 h plaq 0.5820  b 2.285(0.004)  2.284(0.004)  D/site    0.757(0.001) var*V    0.9  halves 0.757 0.757  M 0.9887
H 2T     t 0.30 1.000 h plaq 0.5854  b 2.288(0.003)  2.292(0.004)  D/site    0.857(0.001) var*V    1.0  halves 0.856 0.858  M 0.9888
H 2T     t 0.40 1.000 h plaq 0.5886  b 2.297(0.002)  2.296(0.003)  D/site    0.953(0.001) var*V    1.1  halves 0.952 0.955  M 0.9888
H 2T     t 0.50 1.000 h plaq 0.5919  b 2.298(0.002)  2.300(0.004)  D/site    1.053(0.002) var*V    0.9  halves 1.055 1.051  M 0.9888
H 2T     t 0.60 1.000 h plaq 0.5954  b 2.307(0.003)  2.307(0.005)  D/site    1.147(0.001) var*V    0.9  halves 1.146 1.148  M 0.9888
H 2T     t 0.70 1.000 h plaq 0.5974  b 2.318(0.003)  2.316(0.003)  D/site    1.245(0.001) var*V    1.1  halves 1.244 1.245  M 0.9887
H 2T     t 0.80 1.000 h plaq 0.6003  b 2.324(0.003)  2.326(0.005)  D/site    1.345(0.002) var*V    1.0  halves 1.342 1.347  M 0.9887
H 2T     t 0.90 1.000 h plaq 0.6032  b 2.340(0.003)  2.338(0.003)  D/site    1.441(0.001) var*V    1.0  halves 1.441 1.442  M 0.9886
H 2T     t 1.00 1.000 h plaq 0.6056  b 2.349(0.002)  2.350(0.004)  D/site    1.541(0.002) var*V    1.1  halves 1.540 1.541  M 0.9885
V 2T     t 0.30 1.000 h plaq 0.5853  b 2.287(0.001)  2.287(0.001)  D/site    0.855(0.001) var*V    1.1  halves 0.856 0.855  M 0.9888
V 2T     t 0.50 1.000 h plaq 0.5917  b 2.297(0.001)  2.297(0.002)  D/site    1.051(0.000) var*V    0.8  halves 1.050 1.051  M 0.9888
V 2T     t 0.70 1.000 h plaq 0.5977  b 2.315(0.001)  2.318(0.002)  D/site    1.245(0.001) var*V    1.1  halves 1.245 1.246  M 0.9887
```
All 11 frozen starts melt; 12^4 agrees with 8^4; b 2.29-2.35.
