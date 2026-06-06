import sys
import os
import time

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

# Initialize Solvers
solver_opt = bbsparse.BBSparseSolver(options)
solver_leg = bbsparse.legacy.BBSparseSolver(options)

def verify_results(res_opt, res_leg, name):
    print(f"\n--- Comparing {name} ---")
    print(f"Legacy - Status: {res_leg.status}, OptVal: {res_leg.opt_val:.5f}, Nodes: {res_leg.BBNodenum}")
    print(f"Optimized - Status: {res_opt.status}, OptVal: {res_opt.opt_val:.5f}, Nodes: {res_opt.BBNodenum}")
    
    # Assertions
    assert res_opt.status == res_leg.status, f"Status mismatch: {res_opt.status} vs {res_leg.status}"
    assert np.allclose(res_opt.opt_val, res_leg.opt_val, atol=1e-5), f"Opt val mismatch: {res_opt.opt_val} vs {res_leg.opt_val}"
    assert res_opt.BBNodenum == res_leg.BBNodenum, f"BBNodeNum mismatch: {res_opt.BBNodenum} vs {res_leg.BBNodenum}"
    assert np.allclose(res_opt.x_opt, res_leg.x_opt, atol=1e-5), "x_opt mismatch"
    print("Verification PASSED: Results are mathematically identical.")

# 1. Test L2-L0 Constrained Solver
t0 = time.perf_counter()
res_leg_l2l0 = solver_leg.solve_l2l0(A, y, 3)
t1 = time.perf_counter()
t_leg_l2l0 = t1 - t0

t0 = time.perf_counter()
res_opt_l2l0 = solver_opt.solve_l2l0(A, y, 3)
t1 = time.perf_counter()
t_opt_l2l0 = t1 - t0

verify_results(res_opt_l2l0, res_leg_l2l0, "L2-L0 Constrained Solver (solve_l2l0)")
print(f"Time - Legacy: {t_leg_l2l0:.4f}s | Optimized: {t_opt_l2l0:.4f}s | Speedup: {t_leg_l2l0/t_opt_l2l0:.2f}x")

# 2. Test L2-L0 Penalized Solver
t0 = time.perf_counter()
res_leg_l2pl0 = solver_leg.solve_l2pl0(A, y, 0.89648)
t1 = time.perf_counter()
t_leg_l2pl0 = t1 - t0

t0 = time.perf_counter()
res_opt_l2pl0 = solver_opt.solve_l2pl0(A, y, 0.89648)
t1 = time.perf_counter()
t_opt_l2pl0 = t1 - t0

verify_results(res_opt_l2pl0, res_leg_l2pl0, "L2-L0 Penalized Solver (solve_l2pl0)")
print(f"Time - Legacy: {t_leg_l2pl0:.4f}s | Optimized: {t_opt_l2pl0:.4f}s | Speedup: {t_leg_l2pl0/t_opt_l2pl0:.2f}x")

# 3. Test L0-L2 Constrained Solver
t0 = time.perf_counter()
res_leg_l0l2 = solver_leg.solve_l0l2(A, y, 1.43759)
t1 = time.perf_counter()
t_leg_l0l2 = t1 - t0

t0 = time.perf_counter()
res_opt_l0l2 = solver_opt.solve_l0l2(A, y, 1.43759)
t1 = time.perf_counter()
t_opt_l0l2 = t1 - t0

verify_results(res_opt_l0l2, res_leg_l0l2, "L0-L2 Constrained Solver (solve_l0l2)")
print(f"Time - Legacy: {t_leg_l0l2:.4f}s | Optimized: {t_opt_l0l2:.4f}s | Speedup: {t_leg_l0l2/t_opt_l0l2:.2f}x")
