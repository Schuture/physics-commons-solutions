#!/bin/sh
# Run from the directory containing the Makefile. The commands below are printed by
# python3 generate.py --show --out regenerated
set -eu
make gen_aqs
./gen_aqs --model KA2D --N 400 --seed_start 0 --n_cfg 38 --stream 1 --rho 1.2 --Tp 0.45 --sweeps 500 --swap 0 --dgamma 0.001 --gamma_max 0.05 --gamma_fixed 0.03 --dsig_th 0.004 --return_th 1e-5 --d2_rcut 2.5 --ftol 1e-7 --outdir regenerated/KA2D
./gen_aqs --model KAWCA2D --N 400 --seed_start 0 --n_cfg 55 --stream 2 --rho 1.2 --Tp 0.45 --sweeps 500 --swap 0 --dgamma 0.001 --gamma_max 0.05 --gamma_fixed 0.03 --dsig_th 0.004 --return_th 1e-5 --d2_rcut 2.5 --ftol 1e-7 --outdir regenerated/KAWCA2D
./gen_aqs --model PIPL2D --N 400 --seed_start 0 --n_cfg 50 --stream 3 --rho 1 --Tp 0.50 --sweeps 500 --swap 0 --dgamma 0.001 --gamma_max 0.05 --gamma_fixed 0.03 --dsig_th 0.004 --return_th 1e-5 --d2_rcut 2.5 --ftol 1e-7 --outdir regenerated/PIPL_hi
./gen_aqs --model PIPL2D --N 400 --seed_start 0 --n_cfg 55 --stream 4 --rho 1 --Tp 0.06 --sweeps 2400 --swap 0.25 --dgamma 0.001 --gamma_max 0.05 --gamma_fixed 0.03 --dsig_th 0.004 --return_th 1e-5 --d2_rcut 2.5 --ftol 1e-7 --outdir regenerated/PIPL_lo
./gen_aqs --model HARM2D --N 400 --seed_start 0 --n_cfg 87 --stream 5 --rho 0.88 --Tp 0.005 --sweeps 500 --swap 0 --dgamma 0.0005 --gamma_max 0.06 --gamma_fixed 0.03 --dsig_th 0.0004 --return_th 1e-5 --d2_rcut 2.8 --ftol 1e-8 --outdir regenerated/HARM2D
./gen_aqs --model PIPL2D --N 1024 --seed_start 0 --n_cfg 12 --stream 6 --rho 1 --Tp 0.06 --sweeps 2400 --swap 0.25 --dgamma 0.001 --gamma_max 0.05 --gamma_fixed 0.03 --dsig_th 0.004 --return_th 1e-5 --d2_rcut 2.5 --ftol 1e-7 --outdir regenerated/PIPL_lo_1024
./gen_aqs --model HARM2D --N 1024 --seed_start 0 --n_cfg 20 --stream 7 --rho 0.88 --Tp 0.005 --sweeps 500 --swap 0 --dgamma 0.001 --gamma_max 0.05 --gamma_fixed 0.03 --dsig_th 0.0004 --return_th 1e-5 --d2_rcut 2.8 --ftol 1e-7 --outdir regenerated/HARM_1024
./gen_aqs --model KAWCA2D --N 1024 --seed_start 0 --n_cfg 6 --stream 8 --rho 1.2 --Tp 0.45 --sweeps 500 --swap 0 --dgamma 0.001 --gamma_max 0.05 --gamma_fixed 0.03 --dsig_th 0.004 --return_th 1e-5 --d2_rcut 2.5 --ftol 1e-7 --outdir regenerated/KAWCA_1024
