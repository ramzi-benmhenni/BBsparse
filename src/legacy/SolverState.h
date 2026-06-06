#ifndef BB_LEGACY_SOLVERSTATE_H
#define BB_LEGACY_SOLVERSTATE_H

#include "bbsparse/bbsparse.h"
#include <vector>
#include <chrono>

namespace bbsparse {
namespace legacy {

/**
 * @brief Represents a node in the Branch-and-Bound tree.
 */
struct Node {
    int num = 0;
    double born_inf = 0.0;
    std::vector<int> vec_Qv;
    std::vector<int> vec_Q1;
    std::vector<int> vec_Q0;

    arma::vec x_relache;
    arma::vec b_relache;
    arma::vec score;

    bool is_solution = false;
    bool is_feasible = false;

    int branch = 0;
    int qj_parent = -1;

    arma::mat invAAQ1;
    arma::mat invAAQ1_parent;

    arma::mat invAAQv_in;
    arma::mat invAAQv_in_parent;
};

/**
 * @brief Execution state for a single run of the BBSparse solver.
 */
struct SolverState {
    const arma::mat& A;
    const arma::vec& y;
    arma::mat AA;
    arma::sp_mat eyeN;
    double norm2carre_y = 0.0;
    double BigM = 0.0;
    double born_sup = 1e10;
    int BBNodenum = 0;
    int BestNodenum = 0;
    double T_homo = 0.0;
    double T_model = 0.0;
    double T_best_Bsupp = 0.0;
    double T_test = 0.0;
    int nbr_update_Bsupp = 0;
    arma::vec x_opt;
    const SolverOptions& options;
    std::chrono::steady_clock::time_point start_time;
};

// ----------------------------------------------------
// Common Utility Functions
// ----------------------------------------------------
arma::uword arg_min_p(const arma::uvec& J, const arma::vec& e, double* val, int* i1, double eps);
arma::uword arg_max_p(const arma::uvec& J, const arma::vec& e, double* val, int* i1, double eps);
arma::uword deplacer(arma::uword u1, arma::uvec* v1, arma::uvec* v2);
arma::uvec vec_add_val(arma::uvec I, arma::uword i1);
arma::mat inversion_rec_add_P(arma::mat B, const arma::vec& HPv, const arma::mat& vPv);
arma::mat inversion_rec_del_P(arma::mat B, arma::uword pos);
int norm_zero(const arma::vec& x, double err_x);
bool is_binary(const arma::vec& b, double eps_binary);
int branching_rules(Node* node, const arma::vec& x_relache, int branching_rule);

// ----------------------------------------------------
// Fallback QP Solver
// ----------------------------------------------------
arma::vec optim_QP_bigM(const arma::mat& H, const arma::vec& y, double bigM, double eps_binary);

arma::vec optim_withCplex_model_bigM_l2l0(const arma::mat& A, const arma::vec& y, int k, double bigM, const arma::uvec& Q1, const arma::uvec& Q0);
arma::vec optim_withCplex_model_bigM_l2pl0(Node* node, const arma::mat& A, const arma::vec& y, double lambda, double bigM, const arma::uvec& Q1, const arma::uvec& Q0);
arma::vec optim_withCplex_model_bigM_l0l2(const arma::mat& A, const arma::vec& y, double epsilon, double bigM, const arma::uvec& Q1, const arma::uvec& Q0);


// ----------------------------------------------------
// Homotopy Solvers
// ----------------------------------------------------
arma::vec mixed_BigM_homotopytemps_l2l0(const arma::mat& B, arma::vec* w, arma::mat* H,
                                        const arma::uvec& uQ1, const arma::uvec& uQv,
                                        const arma::vec& y, double M, double Tau,
                                        arma::vec* score, SolverState& state);

arma::vec homotopy_onecol_l2l0(arma::mat* BB, arma::vec* Bz, double Tau, SolverState& state);

arma::vec mixed_BigM_homotopytemps_l2pl0(const arma::mat& B, arma::vec* w, arma::mat* H,
                                         const arma::uvec& uQ1, const arma::uvec& uQv,
                                         const arma::vec& y, double M, double Tau,
                                         arma::vec* score, SolverState& state);

arma::vec homotopy_onecol_l2pl0(arma::mat* BB, arma::vec* Bz, double Tau, SolverState& state);

arma::vec mixed_BigM_homotopytemps_l0l2(const arma::mat& B, arma::vec* w, arma::mat* H,
                                        const arma::uvec& uQ1, const arma::uvec& uQv,
                                        const arma::vec& y, double M, double epsilon,
                                        arma::vec* score, SolverState& state);

arma::vec homotopy_onecol_l0l2(arma::mat* BB, arma::vec* Bz, double Tau, SolverState& state);

// ----------------------------------------------------
// Active Set Solvers
// ----------------------------------------------------
arma::vec mixed_BigM_featuresign_l2pl0(const arma::mat& B, arma::vec* w, arma::mat* H,
                                       arma::vec x, const arma::uvec& uQ1, const arma::uvec& uQv,
                                       const arma::vec& y, double M, double lambda,
                                       Node* node, SolverState& state);

} // namespace legacy
} // namespace bbsparse

#endif // BB_LEGACY_SOLVERSTATE_H
