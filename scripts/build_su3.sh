F="-std=c++20 -O3 -march=native -funroll-loops -fopenmp -fno-trapping-math -fno-math-errno -Isrc -DNDIM=4 -DNCOL=3 -Wall -Wno-misleading-indentation -Wno-unused"
g++ $F scripts/test_orbit3.cpp -o build/test_orbit3 & g++ $F src/orbit_mixed_su3.cpp -o build/orbit_mixed_su3 & wait
g++ $F -ffinite-math-only -fcx-limited-range src/orbit_pot_su3.cpp -o build/orbit_pot_su3
g++ $F src/orbit_scan_su3.cpp -o build/orbit_scan_su3; g++ $F src/orbit_spin_su3.cpp -o build/orbit_spin_su3
g++ $F src/su3_loops.cpp -o build/su3_loops
