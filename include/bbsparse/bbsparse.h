#ifndef BBSPARSE_H
#define BBSPARSE_H

#include <armadillo>
#include <vector>
#include <string>

namespace bbsparse {

/**
 * @brief Configuration options for the BBSparse solver.
 */
struct SolverOptions {
    double time_limit = 1000.0;            ///< Maximum solver time limit in seconds (TimeBBMax)
    double gap = 1e-8;                     ///< Optimality gap tolerance
    double eps_binary = 1e-8;              ///< Tolerance to consider a variable binary
    double err_x = 1e-4;                   ///< Optimization coordinate tolerance
    int branching_rule = 1;                ///< Branching strategy: 1 (max_xj), 2 (score), 3 (binary deviation)
    bool warm_restart = true;             ///< Enable active set warm starting
    bool non_elag_hom = false;            ///< Allow non-pruning homotopy steps
    bool use_cplex = false;                ///< Force global CPLEX solver for comparison (requires CPLEX build)
    bool opt_relaxation_with_cplex = false;///< Use CPLEX relaxation at each node (requires CPLEX build)
    bool opt_relaxation_with_hom = true;   ///< Use homotopy-based node evaluator (default)
    bool opt_relaxation_with_actset = false;///< Use active-set node evaluator (for l2pl0)
};

/**
 * @brief Summary statistics of the solver execution.
 */
struct SolverResults {
    arma::vec x_opt;                       ///< Optimal sparse solution vector
    double opt_val = 0.0;                  ///< Optimal objective value found
    int BBNodenum = 0;                     ///< Total number of branch-and-bound nodes explored
    int BestNodenum = 0;                   ///< The node number where the best solution was found
    double T_best_Bsupp = 0.0;             ///< Time in seconds when the best upper bound was updated
    double T_homo = 0.0;                   ///< Total time in seconds spent in the homotopy solver
    double T_model = 0.0;                  ///< Total time in seconds spent in model creation (CPLEX only)
    int nbr_update_Bsupp = 0;              ///< Number of times the upper bound was updated
    std::string status = "Unknown";        ///< Status message ("Optimal", "Timeout", etc.)
};

/**
 * @brief Thread-safe global optimization solver for sparse least-squares problems.
 */
class BBSparseSolver {
public:
    /**
     * @brief Construct a new BBSparseSolver with the given options.
     */
    explicit BBSparseSolver(const SolverOptions& options = SolverOptions());

    /**
     * @brief Set solver configuration options.
     */
    void set_options(const SolverOptions& options);

    /**
     * @brief Retrieve current solver options.
     */
    SolverOptions get_options() const;

    /**
     * @brief Solve the L2-L0 constrained problem:
     *        min  0.5 * ||y - A*x||_2^2   s.t.  ||x||_0 <= k
     * 
     * @param A Dict matrix (size N x Q)
     * @param y Observation vector (size N)
     * @param k Sparsity level (cardinality limit)
     * @return SolverResults 
     */
    SolverResults solve_l2l0(const arma::mat& A, const arma::vec& y, int k);

    /**
     * @brief Solve the L2-L0 penalized problem (L2pL0):
     *        min  0.5 * ||y - A*x||_2^2  +  lambda * ||x||_0
     * 
     * @param A Dict matrix (size N x Q)
     * @param y Observation vector (size N)
     * @param lambda Penalization parameter
     * @return SolverResults 
     */
    SolverResults solve_l2pl0(const arma::mat& A, const arma::vec& y, double lambda);

    /**
     * @brief Solve the L0-L2 constrained problem (L0L2):
     *        min  ||x||_0  s.t.  0.5 * ||y - A*x||_2^2 <= epsilon
     * 
     * @param A Dict matrix (size N x Q)
     * @param y Observation vector (size N)
     * @param epsilon Feasibility tolerance
     * @return SolverResults 
     */
    SolverResults solve_l0l2(const arma::mat& A, const arma::vec& y, double epsilon);

private:
    SolverOptions options_;
};

namespace legacy {

class BBSparseSolver {
public:
    explicit BBSparseSolver(const SolverOptions& options = SolverOptions());
    void set_options(const SolverOptions& options);
    SolverOptions get_options() const;
    SolverResults solve_l2l0(const arma::mat& A, const arma::vec& y, int k);
    SolverResults solve_l2pl0(const arma::mat& A, const arma::vec& y, double lambda);
    SolverResults solve_l0l2(const arma::mat& A, const arma::vec& y, double epsilon);

private:
    SolverOptions options_;
};

} // namespace legacy

} // namespace bbsparse

#endif // BBSPARSE_H
