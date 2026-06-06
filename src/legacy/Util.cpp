#include "SolverState.h"
#include <iostream>
#include <cmath>
#include <algorithm>

namespace bbsparse {
namespace legacy {

arma::uword arg_min_p(const arma::uvec& J, const arma::vec& e, double* val, int* i1, double eps) {
    *i1 = -1;
    *val = 1e10;

    if (e.n_elem < 1) {
        return -1;
    }

    for (arma::uword i = 0; i < e.n_elem; i++) {
        if (e(i) >= eps && e(i) < *val) {
            *i1 = static_cast<int>(i);
            *val = e(i);
        }
    }

    if (*i1 > -1) {
        return J.at(*i1);
    }

    return -1;
}

arma::uword arg_max_p(const arma::uvec& J, const arma::vec& e, double* val, int* i1, double eps) {
    *i1 = -1;
    *val = -1.0;

    for (arma::uword i = 0; i < e.n_elem; i++) {
        if (e(i) >= eps && e(i) > *val) {
            *i1 = static_cast<int>(i);
            *val = e(i);
        }
    }

    if (*i1 > -1) {
        return J.at(*i1);
    }

    return 0;
}

arma::uword deplacer(arma::uword u1, arma::uvec* v1, arma::uvec* v2) {
    arma::uword i(0);
    bool trouve = false;

    while (i < v1->n_rows) {
        if (v1->at(i) == u1) {
            trouve = true;
            break;
        }
        i++;
    }

    if (!trouve) {
        std::cout << "Function deplacer : erreur u1 not in v1" << std::endl;
        return -1;
    }

    v1->shed_row(i);

    v2->insert_rows(v2->n_rows, 1);
    v2->at(v2->n_rows - 1) = u1;

    return i;
}

arma::uvec vec_add_val(arma::uvec I, arma::uword i1) {
    I.insert_rows(I.n_rows, 1);
    I(I.n_rows - 1) = i1;
    return I;
}

arma::mat inversion_rec_add_P(arma::mat B, const arma::vec& HPv, const arma::mat& vPv) {
    arma::mat F11inv, F22inv;
    arma::vec u2, u3;

    u2 = B * HPv;
    F22inv = 1.0 / (vPv - HPv.t() * u2);
    u3 = F22inv(0, 0) * u2;
    F11inv = B + (u2 * F22inv(0, 0)) * u2.t();
    B = F11inv;
    B.insert_cols(B.n_cols, 1); // Insert 1 column of zeros
    B.col(B.n_cols - 1) = -u3;
    B.insert_rows(B.n_rows, 1);
    u3.insert_rows(u3.size(), -F22inv);
    B.row(B.n_rows - 1) = -u3.t();

    return B;
}

arma::mat inversion_rec_del_P(arma::mat B, arma::uword pos) {
    arma::mat F11inv, F22inv;
    arma::vec u2, u3;

    if (B.n_elem == 1) {
        B = arma::mat(0, 0);
    } else {
        B.insert_rows(B.n_rows, B.row(pos));
        B.insert_cols(B.n_cols, B.col(pos));
        B.shed_col(pos);
        B.shed_row(pos);
        F11inv = B.submat(0, 0, B.n_rows - 2, B.n_cols - 2);
        F22inv = B(B.n_rows - 1, B.n_cols - 1);
        u3 = static_cast<arma::vec>(-B.submat(0, B.n_cols - 1, B.n_rows - 2, B.n_cols - 1));
        u2 = u3 / F22inv(0, 0);
        B = F11inv - u2 * (u2.t() * F22inv(0, 0));
    }

    return B;
}

int norm_zero(const arma::vec& x, double err_x) {
    return static_cast<int>(arma::sum(arma::abs(x) - err_x > 0));
}

bool is_binary(const arma::vec& b, double eps_binary) {
    for (arma::uword i = 0; i < b.n_elem; i++) {
        if (b(i) > eps_binary && 1.0 - b(i) > eps_binary) {
            return false;
        }
    }
    return true;
}

int branching_rules(Node* node, const arma::vec& x_relache, int branching_rule) {
    int qj = -1;
    arma::uvec Qv = arma::conv_to<arma::uvec>::from(node->vec_Qv);
    arma::uvec Q1 = arma::conv_to<arma::uvec>::from(node->vec_Q1);
    arma::uvec Q0 = arma::conv_to<arma::uvec>::from(node->vec_Q0);

    try {
        if (branching_rule == 1) {
            qj = Qv(arma::index_max(arma::abs(x_relache(Qv))));
        } else if (branching_rule == 2) {
            qj = Qv(arma::index_max(arma::abs(node->score(Qv))));
        } else if (branching_rule == 3) {
            arma::vec score = arma::abs(0.5 * arma::ones(arma::size(node->b_relache)) - node->b_relache);
            qj = Qv(arma::index_min(score(Qv)));
        }

        if (!std::binary_search(node->vec_Qv.begin(), node->vec_Qv.end(), qj)) {
            std::cout << "attention qj not in Qv" << std::endl;
        }
    } catch (const std::logic_error& e) {
        x_relache(Qv).print();
        Qv.print("Qv");
        Q1.print("Q1");
        Q0.print("Q0");
        node->b_relache.t().print("b");
        std::cout << "message from branching_rules: " << e.what() << std::endl;
    }

    return qj;
}

// ----------------------------------------------------
// Fallback QP Solver (PGD Based)
// ----------------------------------------------------
arma::vec optim_QP_bigM(const arma::mat& H, const arma::vec& y, double bigM, double eps_binary) {
    arma::mat HH = H.t() * H;
    arma::vec Hy = H.t() * y;
    int Q = H.n_cols;

    // Estimate Lipschitz constant (largest eigenvalue of H'H) using power iteration
    arma::vec v = arma::ones(Q);
    v /= arma::norm(v);
    for (int i = 0; i < 20; ++i) {
        v = HH * v;
        v /= arma::norm(v);
    }
    double L = arma::as_scalar(v.t() * HH * v);
    if (L <= 0.0) L = 1.0;

    double step = 1.0 / L;
    arma::vec x = arma::zeros(Q);
    arma::vec prev_x = x;

    int max_iters = 1000;
    for (int iter = 0; iter < max_iters; ++iter) {
        // Gradient descent step: grad = HH*x - Hy
        arma::vec grad = HH * x - Hy;
        x -= step * grad;

        // Projection onto box [-bigM, bigM]
        x = arma::clamp(x, -bigM, bigM);

        // Convergence check
        if (arma::norm(x - prev_x) < eps_binary * 0.1) {
            break;
        }
        prev_x = x;
    }
    return x;
}

} // namespace legacy
} // namespace bbsparse
