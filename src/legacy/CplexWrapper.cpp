#include "SolverState.h"
#include <iostream>

namespace bbsparse {
namespace legacy {

arma::vec optim_withCplex_model_bigM_l2l0(const arma::mat& A, const arma::vec& y, int k, double bigM, const arma::uvec& Q1, const arma::uvec& Q0) {
    std::cerr << "CPLEX is not compiled in this build." << std::endl;
    return arma::zeros(A.n_cols);
}

arma::vec optim_withCplex_model_bigM_l2pl0(Node* node, const arma::mat& A, const arma::vec& y, double lambda, double bigM, const arma::uvec& Q1, const arma::uvec& Q0) {
    std::cerr << "CPLEX is not compiled in this build." << std::endl;
    return arma::zeros(A.n_cols);
}

arma::vec optim_withCplex_model_bigM_l0l2(const arma::mat& A, const arma::vec& y, double epsilon, double bigM, const arma::uvec& Q1, const arma::uvec& Q0) {
    std::cerr << "CPLEX is not compiled in this build." << std::endl;
    return arma::zeros(A.n_cols);
}

} // namespace legacy
} // namespace bbsparse
