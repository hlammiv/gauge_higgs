# Stage 33 (12-26, in progress)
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
