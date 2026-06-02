# BBsparse: Global Optimization for Sparse Least Squares

`BBsparse` is a high-performance, thread-safe C++ library equipped with native Python/NumPy bindings. It implements global optimization algorithms for solving sparse least-squares problems under $\ell_0$ (cardinality) constraints or penalties.

These algorithms find the **exact global solution** to NP-hard sparse estimation problems, bypassing heuristic approximations (like OMP or LASSO) to guarantee optimality.

This library is a production-grade, refactored modernization of the code associated with the paper:
> **Global Optimization for Sparse Solution of Least Squares Problems**  
> *Ramzi Ben Mhenni, Sébastien Bourguignon, Jordan Ninin (2019)*.  
> [HAL Link](https://hal.archives-ouvertes.fr/hal-02066368/document)

---

## 💡 Key Formulations

`BBsparse` solves three primary optimization problems:

1. **$\ell_2-\ell_0$ Constrained Formulation ($P_{2/0}$):**
   $$\min_{x \in \mathbb{R}^Q} \frac{1}{2} \|y - Ax\|_2^2 \quad \text{subject to} \quad \|x\|_0 \le K$$

2. **$\ell_2+\lambda\ell_0$ Penalized Formulation ($P_{2+\lambda 0}$):**
   $$\min_{x \in \mathbb{R}^Q} \frac{1}{2} \|y - Ax\|_2^2 + \lambda \|x\|_0$$

3. **$\ell_0-\ell_2$ Constrained Formulation ($P_{0/2}$):**
   $$\min_{x \in \mathbb{R}^Q} \|x\|_0 \quad \text{subject to} \quad \frac{1}{2} \|y - Ax\|_2^2 \le \epsilon$$

---

## 🚀 Architectural Modernizations & Updates

The codebase has undergone a complete modernization from its original academic implementation:

*   **Thread-Safety & OOP Design:** All global variables have been removed. The solver state is now local to each execution context via the `BBSparseSolver` class, enabling concurrent multithreaded runs.
*   **Decoupled CPLEX Dependency:** IBM ILOG CPLEX is now completely optional (enabled via `-DUSE_CPLEX=ON` in CMake). A lightweight **Projected Gradient Descent (PGD)** QP solver serves as the default fallback.
*   **Sign Error Correction:** Corrected the sign error in the homotopy step size calculation (Equation 27 in the paper: changed to `e = cc / (vv2 - vv1)`).
*   **CMake & Ninja Build System:** Replaced linux-specific debug makefiles with a modern, cross-platform CMake build configuration.
*   **Python/NumPy Bindings (`pybind11`):** High-performance C++ classes are mapped directly to Python. NumPy arrays are converted to Armadillo matrices/vectors inside memory-safe wrappers, matching C++ speed with Python convenience.

---

## 🛠️ Installation & Setup (Windows / Conda-Forge)

The environment has been tested and configured under Windows utilizing Miniconda and Clang (`clang++-19` with MinGW target).

### 1. Environment Setup

Create and activate the Conda environment containing compilation tools, Armadillo, and NumPy:

```bash
# Create the environment (from your terminal)
conda create -n bbsparse_env -c conda-forge cmake ninja clangxx_win-64 armadillo numpy pybind11 -y

# Activate the environment
conda activate bbsparse_env
```

### 2. Compilation

Configure and build the library, C++ test executable, and Python shared module using CMake and Ninja:

```bash
# Configure the build directory
cmake -S . -B build -G Ninja

# Build all targets (Static Library, Benchmark CLI, Python Module)
cmake --build build
```

This will output:
*   `build/libbbsparse.a`: The static C++ library.
*   `build/bbsparse_homotopy.exe`: C++ verification executable.
*   `build/bbsparse.cp*.pyd`: Python shared binary module.

---

## 💻 Quickstart Guides

### C++ Usage

```cpp
#include <bbsparse/bbsparse.h>
#include <armadillo>
#include <iostream>

int main() {
    arma::mat A = arma::randu<arma::mat>(100, 100);
    arma::vec y = arma::randu<arma::vec>(100);
    
    // Set solver options
    bbsparse::SolverOptions options;
    options.time_limit = 500.0; // timeout in seconds
    options.branching_rule = 1;  // max variable branching
    
    bbsparse::BBSparseSolver solver(options);
    
    // Solve L2L0 constrained (with sparsity K = 3)
    bbsparse::SolverResults results = solver.solve_l2l0(A, y, 3);
    
    std::cout << "Solver Status: " << results.status << std::endl;
    std::cout << "Optimal Value: " << results.opt_val << std::endl;
    results.x_opt.t().print("Optimal Solution:");
    
    return 0;
}
```

### Python Usage

```python
import sys
import os
sys.path.append(os.path.abspath("build")) # Load compiled .pyd file

import numpy as np
import bbsparse

# Generate dummy problem
np.random.seed(42)
A = np.random.randn(100, 100)
y = np.random.randn(100)

# Configure Options
options = bbsparse.SolverOptions()
options.time_limit = 1000.0
options.opt_relaxation_with_hom = True

# Create Solver
solver = bbsparse.BBSparseSolver(options)

# Solve constraint: L2-L0 with cardinality K = 3
results = solver.solve_l2l0(A, y, 3)

print("Status:", results.status)
print("Optimum Objective Value:", results.opt_val)
print("Nodes Explored:", results.BBNodenum)
active_idx = np.where(np.abs(results.x_opt) > 1e-5)[0]
print("Selected Support Indices:", active_idx)
print("Values:", results.x_opt[active_idx])
```

---

## 🔍 Validation & Testing

Verify C++ and Python executions using the simulation dataset in `data/`:

```bash
# Run the C++ verification executable
conda run -n bbsparse_env build\bbsparse_homotopy.exe data/N100Q100SA_SNR3_rho0.8_K3_instance1/ 1 1000 3

# Run the Python verification script
conda run -n bbsparse_env python test_bbsparse.py
```

Expected output support indexes: `[0, 33, 67]` with active coordinate values `~[1.143, 0.986, 1.079]`.

---

## 🔮 Future Roadmap (A venir)

Planned enhancements for future releases:

1.  **Multi-threaded Tree Traversal:** Parallelize the Branch-and-Bound branch evaluations using standard C++ parallel queues (task/work-stealing schedulers) to dramatically speed up complex instances.
2.  **GPU Acceleration:** Integrate CUDA/OpenCL routines for active-set projection updates and matrix operations during homotopy solver sweeps on huge dictionaries.
3.  **Advanced Branching Heuristics:** Implement look-ahead and pseudo-cost branching strategies to prune the BnB search tree earlier.
4.  **PyPI Packaging:** Automate multi-platform compiler wheels generation (Windows, Linux, macOS) for streamlined `pip install bbsparse` distribution.
