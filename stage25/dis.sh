# F of the disordered phase at small kappa: hot starts in beta. dis.sh <L> <parallel> <meas>
export OMP_NUM_THREADS=1; mkdir -p stage25/dis
for k in 0.8 1 1.25 1.5 2 2.5; do for b in 0 0.5 1 1.5 2 2.5 3 3.5 3.75 4 4.25 4.5 4.75 5 5.25 5.5 5.75 6 6.25 6.5 6.75 7 7.5 8; do echo $k $b; done; done | xargs -P $2 -L1 bash -c 'o=stage25/dis/d_L'$1'_k$0_b$1; HE_TS='$(($3/10))' nice -n19 build/heff_new S1080 '$1' $0 $1 hot '$(($3/4))' '$3' 77 > $o.out'
