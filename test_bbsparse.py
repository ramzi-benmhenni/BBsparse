import sys
import os

# Add build directory to python path to load the compiled module
sys.path.append(os.path.abspath("build"))

import numpy as np
import bbsparse

# Load dataset
data_dir = "data/N100Q100SA_SNR3_rho0.8_K3_instance1"
A = np.loadtxt(os.path.join(data_dir, "H.dat"))
y = np.loadtxt(os.path.join(data_dir, "y.dat"))

print(f"Loaded A matrix of shape {A.shape} and y vector of shape {y.shape}")

# Initialize Solver Options
options = bbsparse.SolverOptions()
options.time_limit = 1000.0

# Initialize Solver
solver = bbsparse.BBSparseSolver(options)

print("\n--- Testing L2-L0 Constrained Solver (solve_l2l0) ---")
res_l2l0 = solver.solve_l2l0(A, y, 3)
print(f"Status: {res_l2l0.status}")
print(f"Opt value: {res_l2l0.opt_val:.5f}")
print(f"Nodes explored: {res_l2l0.BBNodenum}")
active_idx = np.where(np.abs(res_l2l0.x_opt) > 1e-5)[0]
print(f"Active indices: {active_idx}")
print(f"Active values: {res_l2l0.x_opt[active_idx]}")

print("\n--- Testing L2-L0 Penalized Solver (solve_l2pl0) ---")
res_l2pl0 = solver.solve_l2pl0(A, y, 0.89648)
print(f"Status: {res_l2pl0.status}")
print(f"Opt value (relative to norm y^2): {res_l2pl0.opt_val:.5f}")
print(f"Nodes explored: {res_l2pl0.BBNodenum}")
active_idx_pl0 = np.where(np.abs(res_l2pl0.x_opt) > 1e-5)[0]
print(f"Active indices: {active_idx_pl0}")
print(f"Active values: {res_l2pl0.x_opt[active_idx_pl0]}")

print("\n--- Testing L0-L2 Constrained Solver (solve_l0l2) ---")
res_l0l2 = solver.solve_l0l2(A, y, 1.43759)
print(f"Status: {res_l0l2.status}")
print(f"Opt value: {res_l0l2.opt_val:.5f}")
print(f"Nodes explored: {res_l0l2.BBNodenum}")
active_idx_l0l2 = np.where(np.abs(res_l0l2.x_opt) > 1e-5)[0]
print(f"Active indices: {active_idx_l0l2}")
print(f"Active values: {res_l0l2.x_opt[active_idx_l0l2]}")
