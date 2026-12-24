# crystal branch in beta on 4^4 from the annealed crystal. cry.sh <parallel> <meas>
export OMP_NUM_THREADS=1
while read k bs; do for b in $bs; do echo $k $b; done; done <<'K' | xargs -P $1 -L1 bash -c 'o=stage25/cry/c_k$0_b$1; HE_TS='$(($2/5))' nice -n19 build/heff_new S1080 4 $0 $1 stage25/crystal_S1080_L4.cfg '$(($2/4))' '$2' 31 > $o.out'
0.8 4 4.2 4.4 4.6 5 5.5 6 7 8
1 4.2 4.4 4.6 4.8 5 5.5 6 7 8
1.25 4.5 4.7 4.9 5.1 5.3 5.5 6 7 8
1.5 4.8 5 5.2 5.4 5.6 6 6.5 7 8 10
2 5.4 5.6 5.8 6 6.2 6.5 7 8 10
2.5 5.8 6 6.2 6.4 6.6 7 7.5 8 10 12
2.9 6.2 6.4 6.6 6.8 7 7.5 8 9 10 12
3.2 6.4 6.8 7 7.2 7.5 8 9 10 12
4 8 9 10 11 12 14
5 11 12 13 14 16
K
