#!/usr/bin/env bash
# End-to-end reproduction script for PC-003806 (<= 3 CPU cores, ~45-55 min total)
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-3}"

echo "=== Compiling C++/OpenMP solvers ==="
g++ -O3 -fopenmp -std=c++17 -o fp2d_solver fp2d_solver.cpp
g++ -O3 -fopenmp -std=c++17 -o mcrt2d mcrt2d.cpp
g++ -O3 -fopenmp -std=c++17 -o rhd2d rhd2d.cpp

echo "=== Stage 2A: 1D benchmarks, 2D MCRT kinematics, 2D FP grids & convergence ==="
python3 run_2a_grid.py
python3 fix_2a_warns.py

echo "=== Stage 2B: Spitzer D-type convergence & 2D RHD trapped-HII suite (n_env=1e12) ==="
python3 run_2b_rhd.py

echo "=== Stage 2B (continued): Lighter envelopes (n_env=3e11, 1e11) & fast tenuous jet ==="
mkdir -p data
./rhd2d --mode disk --Nr 48 --Nt 20 --r_in_au 2.0 --r_out_au 500 --t_end_kyr 0.25 --M_star 60 --n_mid_1au 1e13 --n_env_1au 1e12 --eps_ff 0.5 --euv 1 --lya_mode 0 --jet_mdot 3e-4 --jet_v 400 --max_steps 600000 --dump_final data/snap_jet3e4.csv
./rhd2d --mode disk --Nr 48 --Nt 20 --r_in_au 2.0 --r_out_au 500 --t_end_kyr 0.25 --M_star 60 --n_mid_1au 3e12 --n_env_1au 3e11 --eps_ff 0.5 --euv 1 --lya_mode 0 --jet_mdot 0 --max_steps 600000 --dump_ts data/rhd_ne3e11_euv.csv
./rhd2d --mode disk --Nr 48 --Nt 20 --r_in_au 2.0 --r_out_au 500 --t_end_kyr 0.25 --M_star 60 --n_mid_1au 3e12 --n_env_1au 3e11 --eps_ff 0.5 --euv 1 --lya_mode 2 --lya_leak 1.0 --jet_mdot 0 --max_steps 600000 --dump_ts data/rhd_ne3e11_lya_cal.csv
./rhd2d --mode disk --Nr 48 --Nt 20 --r_in_au 2.0 --r_out_au 500 --t_end_kyr 0.25 --M_star 60 --n_mid_1au 3e12 --n_env_1au 3e11 --eps_ff 0.5 --euv 1 --lya_mode 1 --lya_MF 50 --jet_mdot 0 --max_steps 600000 --dump_ts data/rhd_ne3e11_lya_f50.csv
./rhd2d --mode disk --Nr 48 --Nt 20 --r_in_au 2.0 --r_out_au 500 --t_end_kyr 0.25 --M_star 60 --n_mid_1au 1e12 --n_env_1au 1e11 --eps_ff 0.5 --euv 1 --lya_mode 0 --jet_mdot 0 --max_steps 600000 --dump_ts data/rhd_ne1e11_euv.csv
./rhd2d --mode disk --Nr 48 --Nt 20 --r_in_au 2.0 --r_out_au 500 --t_end_kyr 0.25 --M_star 60 --n_mid_1au 1e12 --n_env_1au 1e11 --eps_ff 0.5 --euv 1 --lya_mode 2 --lya_leak 1.0 --jet_mdot 0 --max_steps 600000 --dump_ts data/rhd_ne1e11_lya_cal.csv
./rhd2d --mode disk --Nr 48 --Nt 20 --r_in_au 2.0 --r_out_au 500 --t_end_kyr 0.25 --M_star 60 --n_mid_1au 1e12 --n_env_1au 1e11 --eps_ff 0.5 --euv 1 --lya_mode 1 --lya_MF 50 --jet_mdot 0 --max_steps 600000 --dump_ts data/rhd_ne1e11_lya_f50.csv
./rhd2d --mode disk --Nr 48 --Nt 20 --r_in_au 2.0 --r_out_au 500 --t_end_kyr 0.25 --M_star 60 --n_mid_1au 1e12 --n_env_1au 1e11 --eps_ff 0.5 --euv 1 --lya_mode 0 --jet_mdot 3e-5 --jet_v 400 --max_steps 600000 --dump_ts data/rhd_ne1e11_jet3e5.csv
./rhd2d --mode disk --Nr 48 --Nt 20 --r_in_au 2.0 --r_out_au 500 --t_end_kyr 0.25 --M_star 60 --n_mid_1au 1e12 --n_env_1au 1e11 --eps_ff 0.5 --euv 1 --lya_mode 0 --jet_mdot 1e-5 --jet_v 1000 --max_steps 900000 --dump_ts data/rhd_ne1e11_fastjet.csv
./rhd2d --mode disk --Nr 48 --Nt 20 --r_in_au 2.0 --r_out_au 500 --t_end_kyr 0.25 --M_star 60 --n_mid_1au 1e12 --n_env_1au 1e11 --eps_ff 0.5 --euv 1 --lya_mode 2 --lya_leak 0.5 --jet_mdot 1e-5 --jet_v 1000 --max_steps 900000 --dump_ts data/rhd_ne1e11_fastjet_lya.csv
./rhd2d --mode disk --Nr 48 --Nt 20 --r_in_au 2.0 --r_out_au 500 --t_end_kyr 0.25 --M_star 60 --n_mid_1au 3e12 --n_env_1au 3e11 --eps_ff 0.5 --euv 1 --lya_mode 0 --jet_mdot 1e-5 --jet_v 1000 --max_steps 900000 --dump_ts data/rhd_ne3e11_fastjet.csv
./rhd2d --mode disk --Nr 48 --Nt 20 --r_in_au 2.0 --r_out_au 500 --t_end_kyr 0.25 --M_star 60 --n_mid_1au 3e12 --n_env_1au 3e11 --eps_ff 0.5 --euv 1 --lya_mode 2 --lya_leak 0.5 --jet_mdot 1e-5 --jet_v 1000 --max_steps 900000 --dump_ts data/rhd_ne3e11_fastjet_lya.csv
./rhd2d --mode disk --Nr 48 --Nt 20 --r_in_au 2.0 --r_out_au 500 --t_end_kyr 0.25 --M_star 60 --n_mid_1au 1e13 --n_env_1au 1e12 --eps_ff 0.5 --euv 1 --lya_mode 0 --jet_mdot 1e-5 --jet_v 1000 --max_steps 900000 --dump_ts data/rhd_ne1e12_fastjet.csv
./rhd2d --mode disk --Nr 48 --Nt 20 --r_in_au 2.0 --r_out_au 500 --t_end_kyr 0.25 --M_star 60 --n_mid_1au 1e13 --n_env_1au 1e12 --eps_ff 0.5 --euv 1 --lya_mode 2 --lya_leak 0.5 --jet_mdot 1e-5 --jet_v 1000 --max_steps 900000 --dump_ts data/rhd_ne1e12_fastjet_lya.csv

echo "=== Generating figures ==="
python3 make_figures.py
echo "=== Done ==="
