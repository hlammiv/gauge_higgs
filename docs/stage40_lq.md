# Stage 40: Fermilab LQ, opportunistic CPU nodes (12-29)
Account quai.lq1_cpu, QoS opp (no hours of its own; 8 h limit; whole nodes, 40 cores), user's approval: up to 4 nodes at a time. Folder `~/higgs_matching` there. Maintenance Wed 12-30 9:00 to Thu 12-31 noon.
Test job 1451134 (`stage40/lq_test.sh`): PASS. S216 12^4 s = 1, 16 seeds: chi22 .277-.279, chi23 .221-.224 (own machines .2780, .2222). Full node: 433 ms/sweep there (468 idle on lenore). Glueball runs: S1080 18^4 6.2, S648 16^4 3.3, 2T 18^4 2.1 s/sweep.
Moved from lenore's stage 38 queue (stopped there) and from the desktop (stage 39 checks not yet run):
| job | content |
|---|---|
| tuneD, tuneE (`lq_tune.sh`) | Sigma(36x3) tunings D, E on 12^4, 40 replicas instead of 26, then battery3 |
| mix (`lq_mix.sh`) | 2T glueballs 18^4 s = 1.24 (10), Sigma(216x3) with the 16-term actions of S108 and S1080 (22), 4-term checks of S648, S1080 (22) |
| glue1, glue2 (`p40_g1/g2.jobs`) | glueballs S1080 18^4 1.087 and S648 16^4 1.3, 20 replicas each, second part continues from the saved lattices |
