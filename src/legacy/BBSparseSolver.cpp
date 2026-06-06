#include "bbsparse/bbsparse.h"
#include "SolverState.h"
#include <iostream>
#include <cmath>
#include <algorithm>
#include <chrono>

namespace bbsparse {
namespace legacy {

using namespace arma;

// ----------------------------------------------------
// Private Solver Helpers for L2L0
// ----------------------------------------------------
namespace {

vec relaxation_l2l0(Node* node, SolverState& state, int k) {
    uvec Q1, Q0, Qv;
    vec x_Qv, x, w, b, score;
    mat A_Q1, A_Qv;

    x = zeros(state.A.n_cols);
    score = x;
    b = zeros(state.A.n_cols);

    double Tau = (k - node->vec_Q1.size()) * state.BigM;

    Q1 = conv_to<uvec>::from(node->vec_Q1);
    Q0 = conv_to<uvec>::from(node->vec_Q0);
    Qv = conv_to<uvec>::from(node->vec_Qv);

    b(Q1) = ones(Q1.n_elem);

    if (state.options.opt_relaxation_with_cplex) {
        x = optim_withCplex_model_bigM_l2l0(state.A, state.y, k, state.BigM, Q1, Q0);

        if (Qv.n_elem)
            b(Qv) = abs(x(Qv)) / state.BigM;

        node->x_relache = x;
        node->b_relache = b;
        node->score = abs(x);
        return x;
    }

    A_Q1 = state.A.cols(Q1);
    A_Qv = state.A.cols(Qv);

    if (node->branch == 0) {
        node->invAAQ1 = node->invAAQ1_parent;
    } else {
        node->invAAQ1 = inv(state.AA.submat(Q1, Q1));
    }

    w = node->invAAQ1 * (A_Q1.t() * state.y);

    if (!w.is_empty()) {
        if (state.BigM < max(abs(w))) {
            w = optim_QP_bigM(A_Q1, state.y, state.BigM, state.options.eps_binary);
        }
    }

    if (node->vec_Q1.size() < static_cast<size_t>(k)) {
        vec score_tmp;
        auto th = std::chrono::steady_clock::now();
        x_Qv = mixed_BigM_homotopytemps_l2l0(A_Q1, &w, &A_Qv, Q1, Qv, state.y, state.BigM, Tau, &score_tmp, state);
        auto thf = std::chrono::steady_clock::now();
        state.T_homo += std::chrono::duration<double>(thf - th).count();
        x(Qv) = x_Qv;
        score(Qv) = score_tmp;
    }
    x(Q1) = w;

    if (Qv.n_elem)
        b(Qv) = abs(x(Qv)) / state.BigM;

    node->x_relache = x;
    node->b_relache = b;
    node->score = score;

    return x;
}

vec evaluation_l2l0(Node* node, SolverState& state, int k) {
    vec x_relache = zeros(state.A.n_cols);
    x_relache = relaxation_l2l0(node, state, k);

    if (!x_relache.empty()) {
        node->is_solution = false;
        node->is_feasible = true;
        node->born_inf = pow(norm(state.y - state.A * x_relache, 2), 2);
    }

    if (is_binary(node->b_relache, state.options.eps_binary)) {
        node->is_solution = true;
    }

    return x_relache;
}

vec BranchandBound_l2l0(SolverState& state, int k) {
    std::vector<Node> nodeList;
    Node currentnode;
    vec x_opt = zeros<vec>(state.A.n_cols);
    vec x_relache;
    int qj;
    int iter = 0;

    Node rootNode;
    rootNode.born_inf = -1e10;
    rootNode.vec_Q0.clear();
    rootNode.vec_Q1.clear();
    for (unsigned int i = 0; i < state.A.n_cols; i++)
        rootNode.vec_Qv.push_back(i);
    rootNode.qj_parent = -1;

    nodeList.push_back(rootNode);

    while (!nodeList.empty()) {
        iter++;
        currentnode = nodeList.back();
        nodeList.pop_back();

        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - state.start_time).count();
        if (elapsed > state.options.time_limit) {
            state.BBNodenum = iter;
            return state.x_opt;
        }

        x_relache = evaluation_l2l0(&currentnode, state, k);

        if (currentnode.is_solution && currentnode.born_inf < state.born_sup) {
            state.x_opt = x_relache;
            state.born_sup = currentnode.born_inf;
            state.BestNodenum = iter;
            state.T_best_Bsupp = elapsed;
            state.nbr_update_Bsupp++;
        } else {
            if (currentnode.is_feasible && currentnode.born_inf < state.born_sup) {
                qj = branching_rules(&currentnode, x_relache, state.options.branching_rule);

                Node filsNodeUp, filsNodeDown;
                filsNodeUp.branch = 1;
                filsNodeUp.num = 2 * currentnode.num;
                filsNodeUp.vec_Q1 = currentnode.vec_Q1;
                filsNodeUp.vec_Q1.push_back(qj);
                filsNodeUp.vec_Q0 = currentnode.vec_Q0;
                filsNodeUp.vec_Qv = currentnode.vec_Qv;
                filsNodeUp.vec_Qv.erase(
                    std::remove(filsNodeUp.vec_Qv.begin(), filsNodeUp.vec_Qv.end(), qj),
                    filsNodeUp.vec_Qv.end());

                filsNodeDown.num = 2 * currentnode.num + 1;
                filsNodeDown.vec_Q1 = currentnode.vec_Q1;
                filsNodeDown.vec_Q0 = currentnode.vec_Q0;
                filsNodeDown.vec_Q0.push_back(qj);
                filsNodeDown.vec_Qv = filsNodeUp.vec_Qv;
                filsNodeDown.invAAQ1_parent = currentnode.invAAQ1;

                nodeList.push_back(filsNodeDown);
                nodeList.push_back(filsNodeUp);
            }
        }
    }

    state.BBNodenum = iter;
    return state.x_opt;
}

// ----------------------------------------------------
// Private Solver Helpers for L2pL0
// ----------------------------------------------------

vec relaxation_l2pl0(Node* node, SolverState& state, double lambda) {
    uvec Q1, Q0, Qv;
    vec x_Qv, x, b, w, score;
    mat A_Q1, A_Qv;

    x = zeros(state.A.n_cols);
    score = x;
    b = zeros(state.A.n_cols);

    Q1 = conv_to<uvec>::from(node->vec_Q1);
    Q0 = conv_to<uvec>::from(node->vec_Q0);
    Qv = conv_to<uvec>::from(node->vec_Qv);

    b(Q1) = ones(Q1.n_elem);

    A_Q1 = state.A.cols(Q1);
    A_Qv = state.A.cols(Qv);

    if (node->branch == 0) {
        node->invAAQ1 = node->invAAQ1_parent;
    } else {
        node->invAAQ1 = inv(state.AA.submat(Q1, Q1));
    }

    w = node->invAAQ1 * (A_Q1.t() * state.y);

    if (!w.is_empty()) {
        if (state.BigM < max(abs(w))) {
            w = optim_QP_bigM(A_Q1, state.y, state.BigM, state.options.eps_binary);
        }
    }

    double local_born_supp;
    if (Q1.n_elem > 0) {
        local_born_supp = pow(norm(state.y - A_Q1 * w, 2), 2) + lambda * Q1.n_elem - state.norm2carre_y;
        if (local_born_supp < state.born_sup) {
            state.born_sup = local_born_supp;
            state.x_opt.zeros();
            state.x_opt(Q1) = w;
            state.nbr_update_Bsupp++;
            state.T_best_Bsupp = std::chrono::duration<double>(std::chrono::steady_clock::now() - state.start_time).count();
        }
    }

    if (state.options.opt_relaxation_with_cplex) {
        x = optim_withCplex_model_bigM_l2pl0(node, state.A, state.y, lambda, state.BigM, Q1, Q0);
        if (Qv.n_elem)
            b(Qv) = abs(x(Qv)) / state.BigM;
        node->x_relache = x;
        node->b_relache = b;
        node->score = abs(x);
        return x;
    }

    auto th = std::chrono::steady_clock::now();
    vec score_tmp;

    if (state.options.opt_relaxation_with_hom) {
        x_Qv = mixed_BigM_homotopytemps_l2pl0(A_Q1, &w, &A_Qv, Q1, Qv, state.y, state.BigM, lambda / (2.0 * state.BigM), &score_tmp, state);
        score(Qv) = score_tmp;
    } else {
        vec x_Qv0;
        x_Qv0.reset();
        if (state.options.warm_restart) {
            x_Qv0 = node->x_relache(Qv);
        }
        if (state.options.opt_relaxation_with_actset) {
            x_Qv = mixed_BigM_featuresign_l2pl0(A_Q1, &w, &A_Qv, x_Qv0, Q1, Qv, state.y, state.BigM, lambda / (2.0 * state.BigM), node, state);
        }
        score(Qv) = x_Qv;
    }

    auto thf = std::chrono::steady_clock::now();
    state.T_homo += std::chrono::duration<double>(thf - th).count();

    x(Qv) = x_Qv;
    x(Q1) = w;
    b(Qv) = abs(x(Qv)) / state.BigM;

    node->x_relache = x;
    node->b_relache = b;
    node->score = score;

    return x;
}

vec evaluation_l2pl0(Node* node, SolverState& state, double lambda) {
    vec x_relache = zeros(state.A.n_cols);
    x_relache = relaxation_l2pl0(node, state, lambda);

    if (!x_relache.empty()) {
        node->is_solution = false;
        node->is_feasible = true;
        node->born_inf = pow(norm(state.y - state.A * node->x_relache, 2), 2) + lambda * sum(node->b_relache) - state.norm2carre_y;
    }

    if (is_binary(node->b_relache, state.options.eps_binary)) {
        node->is_solution = true;
    }

    return x_relache;
}

vec BranchandBound_l2pl0(SolverState& state, double lambda, vec x0) {
    std::vector<Node> nodeList;
    Node currentnode;
    state.x_opt = x0;
    vec x_relache;
    int qj;
    int iter = 0;

    Node rootNode;
    rootNode.born_inf = -1e10;
    rootNode.vec_Q0.clear();
    rootNode.vec_Q1.clear();
    for (unsigned int i = 0; i < state.A.n_cols; i++)
        rootNode.vec_Qv.push_back(i);
    rootNode.qj_parent = -1;
    rootNode.x_relache = zeros(state.A.n_cols);
    rootNode.b_relache = zeros(state.A.n_cols);

    nodeList.push_back(rootNode);

    while (!nodeList.empty()) {
        iter++;
        currentnode = nodeList.back();
        nodeList.pop_back();

        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - state.start_time).count();
        if (elapsed > state.options.time_limit) {
            state.BBNodenum = iter;
            return state.x_opt;
        }

        x_relache = evaluation_l2pl0(&currentnode, state, lambda);

        if (currentnode.is_solution && currentnode.born_inf <= state.born_sup) {
            state.x_opt = x_relache;
            state.born_sup = currentnode.born_inf;
            state.nbr_update_Bsupp++;
            state.T_best_Bsupp = elapsed;
            state.BestNodenum = iter;
        } else {
            if (currentnode.is_feasible && currentnode.born_inf < state.born_sup) {
                qj = branching_rules(&currentnode, x_relache, state.options.branching_rule);

                Node filsNodeUp, filsNodeDown;
                filsNodeUp.branch = 1;
                filsNodeUp.num = 2 * currentnode.num;
                filsNodeUp.vec_Q1 = currentnode.vec_Q1;
                filsNodeUp.vec_Q1.push_back(qj);
                filsNodeUp.vec_Q0 = currentnode.vec_Q0;
                filsNodeUp.vec_Qv = currentnode.vec_Qv;
                filsNodeUp.vec_Qv.erase(
                    std::remove(filsNodeUp.vec_Qv.begin(), filsNodeUp.vec_Qv.end(), qj),
                    filsNodeUp.vec_Qv.end());

                filsNodeUp.x_relache = currentnode.x_relache;
                filsNodeUp.b_relache = currentnode.b_relache;

                filsNodeDown.branch = 0;
                filsNodeDown.num = 2 * currentnode.num + 1;
                filsNodeDown.vec_Q1 = currentnode.vec_Q1;
                filsNodeDown.vec_Q0 = currentnode.vec_Q0;
                filsNodeDown.vec_Q0.push_back(qj);
                filsNodeDown.vec_Qv = filsNodeUp.vec_Qv;
                filsNodeDown.invAAQ1_parent = currentnode.invAAQ1;
                filsNodeDown.x_relache = currentnode.x_relache;
                filsNodeDown.b_relache = currentnode.b_relache;

                nodeList.push_back(filsNodeDown);
                nodeList.push_back(filsNodeUp);
            }
        }
    }

    state.BBNodenum = iter;
    return state.x_opt;
}

// ----------------------------------------------------
// Private Solver Helpers for L0L2
// ----------------------------------------------------

vec relaxation_l0l2(Node* node, SolverState& state, double epsilon) {
    uvec Q1, Q0, Qv;
    vec x_Qv, x, b, w, score;
    mat A_Q1, A_Qv;

    x = zeros(state.A.n_cols);
    score = x;
    b = zeros(state.A.n_cols);

    Q1 = conv_to<uvec>::from(node->vec_Q1);
    Q0 = conv_to<uvec>::from(node->vec_Q0);
    Qv = conv_to<uvec>::from(node->vec_Qv);

    b(Q1) = ones(Q1.n_elem);
    A_Q1 = state.A.cols(Q1);
    A_Qv = state.A.cols(Qv);

    if (state.options.opt_relaxation_with_cplex) {
        x = optim_withCplex_model_bigM_l0l2(state.A, state.y, epsilon, state.BigM, Q1, Q0);
        if (norm(state.y - A_Q1 * x(Q1), 2) <= epsilon) {
            x(Qv).zeros();
            node->born_inf = Q1.size();
            node->is_solution = true;
            return x;
        }

        if (Qv.n_elem) {
            node->born_inf = norm(x(Qv), 1) / state.BigM + Q1.size();
            node->is_feasible = true;
        } else {
            node->is_feasible = false;
        }
        return x;
    }

    if (node->branch == 0) {
        node->invAAQ1 = node->invAAQ1_parent;
    } else {
        node->invAAQ1 = inv(state.AA.submat(Q1, Q1));
    }

    w = node->invAAQ1 * (A_Q1.t() * state.y);

    if (!w.is_empty()) {
        if (state.BigM < max(abs(w))) {
            w = optim_QP_bigM(A_Q1, state.y, state.BigM, state.options.eps_binary);
        }
    }

    if (norm(state.y - A_Q1 * w, 2) <= epsilon) {
        x(Q1) = w;
        node->born_inf = Q1.size();
        node->is_solution = true;
        return x;
    }

    vec score_tmp;
    auto th = std::chrono::steady_clock::now();
    x_Qv = mixed_BigM_homotopytemps_l0l2(A_Q1, &w, &A_Qv, Q1, Qv, state.y, state.BigM, epsilon, &score_tmp, state);
    score(Qv) = score_tmp;
    auto thf = std::chrono::steady_clock::now();
    state.T_homo += std::chrono::duration<double>(thf - th).count();

    x(Qv) = x_Qv;
    x(Q1) = w;

    if (Qv.n_elem)
        b(Qv) = abs(x(Qv)) / state.BigM;

    node->x_relache = x;
    node->b_relache = b;
    node->score = score;
    node->born_inf = sum(b);
    node->is_feasible = true;

    return x;
}

vec evaluation_l0l2(Node* node, SolverState& state, double epsilon) {
    return relaxation_l0l2(node, state, epsilon);
}

vec BranchandBound_l0l2(SolverState& state, double epsilon) {
    std::vector<Node> nodeList;
    Node currentnode;
    state.x_opt = zeros<vec>(state.A.n_cols);
    vec x_relache;
    int qj;
    int iter = 0;

    Node rootNode;
    rootNode.born_inf = 1e10;
    rootNode.vec_Q0.clear();
    rootNode.vec_Q1.clear();
    for (unsigned int i = 0; i < state.A.n_cols; i++)
        rootNode.vec_Qv.push_back(i);
    rootNode.qj_parent = -1;

    nodeList.push_back(rootNode);

    while (!nodeList.empty()) {
        iter++;
        currentnode = nodeList.back();
        nodeList.pop_back();

        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - state.start_time).count();
        if (elapsed > state.options.time_limit) {
            state.BBNodenum = iter;
            return state.x_opt;
        }

        x_relache = evaluation_l0l2(&currentnode, state, epsilon);

        if (currentnode.is_solution && currentnode.born_inf < state.born_sup) {
            state.x_opt = x_relache;
            state.born_sup = currentnode.born_inf;
            state.BestNodenum = iter;
            state.T_best_Bsupp = elapsed;
            state.nbr_update_Bsupp++;
        } else {
            if (currentnode.is_feasible && currentnode.born_inf <= state.born_sup - 1.0) { // Using 1.0 instead of global 'cut'
                qj = branching_rules(&currentnode, x_relache, state.options.branching_rule);

                Node filsNodeUp, filsNodeDown;
                filsNodeUp.branch = 1;
                filsNodeUp.num = 2 * currentnode.num;
                filsNodeUp.vec_Q1 = currentnode.vec_Q1;
                filsNodeUp.vec_Q1.push_back(qj);
                filsNodeUp.vec_Q0 = currentnode.vec_Q0;
                filsNodeUp.vec_Qv = currentnode.vec_Qv;
                filsNodeUp.vec_Qv.erase(
                    std::remove(filsNodeUp.vec_Qv.begin(), filsNodeUp.vec_Qv.end(), qj),
                    filsNodeUp.vec_Qv.end());

                filsNodeDown.num = 2 * currentnode.num + 1;
                filsNodeDown.vec_Q1 = currentnode.vec_Q1;
                filsNodeDown.vec_Q0 = currentnode.vec_Q0;
                filsNodeDown.vec_Q0.push_back(qj);
                filsNodeDown.vec_Qv = filsNodeUp.vec_Qv;
                filsNodeDown.invAAQ1_parent = currentnode.invAAQ1;

                nodeList.push_back(filsNodeDown);
                nodeList.push_back(filsNodeUp);
            }
        }
    }

    state.BBNodenum = iter;
    return state.x_opt;
}

} // anonymous namespace

// ----------------------------------------------------
// Public BBSparseSolver Methods
// ----------------------------------------------------

BBSparseSolver::BBSparseSolver(const SolverOptions& options)
    : options_(options) {}

void BBSparseSolver::set_options(const SolverOptions& options) {
    options_ = options;
}

SolverOptions BBSparseSolver::get_options() const {
    return options_;
}

SolverResults BBSparseSolver::solve_l2l0(const arma::mat& A, const arma::vec& y, int k) {
    auto start = std::chrono::steady_clock::now();

    SolverState state{
        A,
        y,
        A.t() * A,
        arma::eye<arma::sp_mat>(A.n_rows, A.n_rows),
        std::pow(arma::norm(y, 2), 2),
        1.1 * arma::max(arma::abs(A.t() * y)) / std::pow(arma::norm(A.col(1)), 2),
        1e10,
        0,
        0,
        0.0,
        0.0,
        0.0,
        0.0, // T_test
        0,
        arma::zeros<arma::vec>(A.n_cols),
        options_,
        start
    };

    arma::vec sol = BranchandBound_l2l0(state, k);

    auto end = std::chrono::steady_clock::now();
    double total_time = std::chrono::duration<double>(end - start).count();

    SolverResults results{
        sol,
        state.born_sup,
        state.BBNodenum,
        state.BestNodenum,
        state.T_best_Bsupp,
        state.T_homo,
        state.T_model,
        state.nbr_update_Bsupp,
        (total_time > options_.time_limit) ? "Timeout" : "Optimal"
    };

    return results;
}

SolverResults BBSparseSolver::solve_l2pl0(const arma::mat& A, const arma::vec& y, double lambda) {
    auto start = std::chrono::steady_clock::now();

    SolverState state{
        A,
        y,
        A.t() * A,
        arma::eye<arma::sp_mat>(A.n_rows, A.n_rows),
        std::pow(arma::norm(y, 2), 2),
        1.1 * arma::max(arma::abs(A.t() * y)) / std::pow(arma::norm(A.col(1)), 2),
        1e10,
        0,
        0,
        0.0,
        0.0,
        0.0,
        0.0, // T_test
        0,
        arma::zeros<arma::vec>(A.n_cols),
        options_,
        start
    };

    arma::vec x0 = arma::zeros<arma::vec>(A.n_cols);
    arma::vec sol = BranchandBound_l2pl0(state, lambda, x0);

    auto end = std::chrono::steady_clock::now();
    double total_time = std::chrono::duration<double>(end - start).count();

    SolverResults results{
        sol,
        state.born_sup,
        state.BBNodenum,
        state.BestNodenum,
        state.T_best_Bsupp,
        state.T_homo,
        state.T_model,
        state.nbr_update_Bsupp,
        (total_time > options_.time_limit) ? "Timeout" : "Optimal"
    };

    return results;
}

SolverResults BBSparseSolver::solve_l0l2(const arma::mat& A, const arma::vec& y, double epsilon) {
    auto start = std::chrono::steady_clock::now();

    SolverState state{
        A,
        y,
        A.t() * A,
        arma::eye<arma::sp_mat>(A.n_rows, A.n_rows),
        std::pow(arma::norm(y, 2), 2),
        1.1 * arma::max(arma::abs(A.t() * y)) / std::pow(arma::norm(A.col(1)), 2),
        1e10,
        0,
        0,
        0.0,
        0.0,
        0.0,
        0.0, // T_test
        0,
        arma::zeros<arma::vec>(A.n_cols),
        options_,
        start
    };

    arma::vec sol = BranchandBound_l0l2(state, epsilon);

    auto end = std::chrono::steady_clock::now();
    double total_time = std::chrono::duration<double>(end - start).count();

    SolverResults results{
        sol,
        state.born_sup,
        state.BBNodenum,
        state.BestNodenum,
        state.T_best_Bsupp,
        state.T_homo,
        state.T_model,
        state.nbr_update_Bsupp,
        (total_time > options_.time_limit) ? "Timeout" : "Optimal"
    };

    return results;
}

} // namespace legacy
} // namespace bbsparse
