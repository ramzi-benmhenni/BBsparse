#include "SolverState.h"
#include <iostream>
#include <cmath>
#include <algorithm>

namespace bbsparse {
namespace legacy {

namespace {

arma::vec calculr(const arma::vec& y, const arma::mat& B, const arma::mat& H,
                  const arma::vec& w, const arma::vec& x,
                  const arma::uvec& ind_w_M, const arma::uvec& ind_x_M,
                  double M, int N) {
    arma::vec a1, a2;
    if (!ind_x_M.is_empty()) {
        a1 = H.cols(ind_x_M) * (M * arma::sign(x(ind_x_M)));
    } else {
        a1 = arma::zeros(N);
    }

    if (!ind_w_M.is_empty()) {
        a2 = B.cols(ind_w_M) * (M * arma::sign(w(ind_w_M)));
    } else {
        a2 = arma::zeros(N, 1);
    }

    return y - a2 - a1;
}

double fobj_featuresign(const arma::vec& x, const arma::vec& w, const arma::mat& B,
                        const arma::mat& H, const arma::vec& y, double lambda) {
    return 0.5 * std::pow(arma::norm(y - H * x - B * w, 2), 2) + lambda * arma::norm(x, 1);
}

} // anonymous namespace

arma::vec mixed_BigM_featuresign_l2pl0(const arma::mat& B, arma::vec* w, arma::mat* H,
                                       arma::vec x, const arma::uvec& uQ1, const arma::uvec& uQv,
                                       const arma::vec& y, double M, double lambda,
                                       Node* node, SolverState& state) {
    double eps = 1e-3;

    arma::vec Hy = arma::abs(H->t() * (y - (B * *w)));
    arma::uword I0 = Hy.index_max();
    double lambda0 = Hy.at(I0);

    int N = H->n_rows;
    int Q1 = H->n_cols;
    int Q2 = B.n_cols;

    if (x.is_empty()) {
        x = arma::zeros(Q1);
    }

    if (lambda >= lambda0) {
        return x;
    }

    arma::uvec ind_x_M, ind_w_M;
    arma::uvec ind_x_in, ind_w_in;
    arma::uvec ind_x_inp, ind_w_inp;
    arma::uvec ind_x_0;

    arma::vec Etat_var_x = arma::ones(Q1); // 1 -> Xint ; 0 -> (x == 0) ; 2 -> X_M

    ind_x_M = arma::find(arma::abs(arma::abs(x) - M) <= eps);
    x.rows(ind_x_M) = (M * arma::sign(x.rows(ind_x_M)));
    Etat_var_x.elem(ind_x_M) = 2.0 * arma::ones(ind_x_M.n_rows);

    ind_x_0 = arma::find(arma::abs(x) <= eps);
    x(ind_x_0) = arma::zeros(ind_x_0.n_elem);
    Etat_var_x.elem(ind_x_0) = arma::zeros(ind_x_0.n_rows);

    ind_x_in = arma::find(Etat_var_x == 1);

    arma::vec Etat_var_w = arma::ones(Q2); // 1 -> Wint ; 2 -> w_M

    ind_w_M = arma::find(arma::abs(arma::abs(*w) - M) <= eps);
    w->rows(ind_w_M) = (M * arma::sign(w->rows(ind_w_M)));
    Etat_var_w.elem(ind_w_M) = 2.0 * arma::ones(ind_w_M.n_rows);

    ind_w_in = arma::find(Etat_var_w == 1);

    arma::mat BB = state.AA.submat(uQ1, uQ1);
    arma::mat HH = state.AA.submat(uQv, uQv);
    arma::mat HB = state.AA.submat(uQv, uQ1);
    arma::mat BH = state.AA.submat(uQ1, uQv);

    arma::sp_mat eyeN = state.eyeN;
    arma::vec r, c1, c2, d1, d2, e, grad, thetax;

    arma::uword i1 = 0, i2 = 0, i3 = 0;
    int ie1 = -1, ie2 = -1, ie3 = -1;

    r = calculr(y, B, *H, *w, x, ind_w_M, ind_x_M, M, N);

    double sigma, sigma1, sigma2, sigma3 = 0;
    int maxit, it, it2 = 0;

    arma::vec progress, progress_xMp, progress_xMn, progress_wMp, progress_wMn;
    double min_progress_xMp, min_progress_xMn, min_progress_wMp, min_progress_wMn, t;

    int ii1, ii2, ii3, ii4;
    arma::uword id_min_progress_xMp, id_min_progress_xMn, id_min_progress_wMp, id_min_progress_wMn;
    arma::uword progress_id = 0;
    arma::uvec id_sort_progress;

    arma::vec x_new, w_new, sx_temp, sw_temp;
    double progress_born = 1;
    arma::uword id_progress_born = 0, id_lsearch = 0;

    double fobj_lsearch, fobj_temp, lsearch;
    bool born_x = false;

    arma::mat inv_BB, R, F, S, inv_S;
    arma::mat inv_Sp = node->invAAQv_in_parent;

    if (node->branch == 0) {
        inv_S = node->invAAQv_in_parent;
    } else {
        if (!ind_w_in.is_empty()) {
            inv_BB = arma::inv(BB.submat(ind_w_in, ind_w_in));
            R = B.cols(ind_w_in) * inv_BB;
            F = eyeN + R * -B.cols(ind_w_in).t();
            S = H->cols(ind_x_in).t() * F * H->cols(ind_x_in);
            inv_S = arma::inv(S);
        } else {
            if (!ind_x_in.is_empty()) {
                S = H->cols(ind_x_in).t() * H->cols(ind_x_in);
                inv_S = arma::inv(S);
            }
        }
    }

    thetax = arma::sign(x);

    int niter = 1000;
    it = 0;
    while (it < niter) {
        it = it + 1;

        r = calculr(y, B, *H, *w, x, ind_w_M, ind_x_M, M, N);

        if (it > 1) {
            // Activation of variables
            if (!ind_w_in.is_empty()) {
                c1 = H->t() * r - HB.cols(ind_w_in) * w->rows(ind_w_in) - HH.cols(ind_x_in) * x(ind_x_in);
                c2 = B.t() * r - BH.cols(ind_x_in) * x(ind_x_in) - BB.cols(ind_w_in) * w->rows(ind_w_in);
            } else if (!ind_x_in.is_empty()) {
                c1 = H->t() * r - HH.cols(ind_x_in) * x(ind_x_in);
                c2 = B.t() * r - BH.cols(ind_x_in) * x(ind_x_in);
            } else {
                c1 = H->t() * r;
                c2 = B.t() * r;
            }

            e = arma::abs(c1(ind_x_0)) - lambda;
            i1 = arg_max_p(ind_x_0, e, &sigma1, &ie1, eps);

            e = (-c1(ind_x_M) % arma::sign(x(ind_x_M))) + lambda;
            i2 = arg_max_p(ind_x_M, e, &sigma2, &ie2, eps);

            e = -c2(ind_w_M) % arma::sign(w->rows(ind_w_M));
            i3 = arg_max_p(ind_w_M, e, &sigma3, &ie3, eps);

            if ((sigma1 < 0) && (sigma2 < 0) && (sigma3 < 0)) {
                node->invAAQv_in = inv_S;
                return x;
            }

            sigma = std::max(sigma1, std::max(sigma2, sigma3));

            if ((sigma == sigma1) && (ie1 != -1)) {
                thetax.row(i1) = arma::sign(c1.row(i1));
                deplacer(i1, &ind_x_0, &ind_x_in);
            } else if ((sigma == sigma2) && (ie2 != -1)) {
                deplacer(i2, &ind_x_M, &ind_x_in);
            } else if ((sigma == sigma3) && (ie3 != -1)) {
                deplacer(i3, &ind_w_M, &ind_w_in);
            }
        }

        maxit = 1000;
        it2 = 0;

        while (it2 < maxit) {
            it2++;

            r = calculr(y, B, *H, *w, x, ind_w_M, ind_x_M, M, N);

            x_new = x;
            w_new = *w;

            if (!ind_w_in.is_empty()) {
                inv_BB = arma::inv(BB.submat(ind_w_in, ind_w_in));
                R = B.cols(ind_w_in) * inv_BB;
                F = eyeN + R * -B.cols(ind_w_in).t();
                S = H->cols(ind_x_in).t() * F * H->cols(ind_x_in);
                inv_S = arma::inv(S);

                x_new(ind_x_in) = inv_S * (H->cols(ind_x_in).t() * F * r - lambda * thetax(ind_x_in));
                w_new(ind_w_in) = R.t() * (r - H->cols(ind_x_in) * x_new(ind_x_in));
            } else {
                if (!ind_x_in.is_empty()) {
                    S = H->cols(ind_x_in).t() * H->cols(ind_x_in);
                    inv_S = arma::inv(S);
                    x_new(ind_x_in) = inv_S * (H->cols(ind_x_in).t() * r - lambda * thetax(ind_x_in));
                }
            }

            fobj_lsearch = fobj_featuresign(x, *w, B, *H, y, lambda);

            if (all(arma::sign(x(ind_x_in)) == arma::sign(x_new(ind_x_in))) || ind_x_in.is_empty()) {
                if (all(arma::abs(x_new) <= M) || x_new.is_empty()) {
                    if (all(arma::sign(w->rows(ind_w_in)) == arma::sign(w_new(ind_w_in))) || ind_w_in.is_empty()) {
                        if (all(arma::abs(w_new) <= M) || w_new.is_empty()) {
                            x = x_new;
                            *w = w_new;
                            break;
                        }
                    }
                }
            }

            d1 = (x_new(ind_x_in) - x(ind_x_in));
            d2 = (w_new(ind_w_in) - w->rows(ind_w_in));

            progress_xMp = (+M - x(ind_x_in)) / d1;
            progress_xMn = (-M - x(ind_x_in)) / d1;
            progress_wMp = (+M - w->rows(ind_w_in)) / d2;
            progress_wMn = (-M - w->rows(ind_w_in)) / d2;

            progress_born = 1.0;

            id_min_progress_xMp = arg_min_p(ind_x_in, progress_xMp, &min_progress_xMp, &ii1, eps);
            if (progress_born > min_progress_xMp) {
                progress_born = min_progress_xMp;
                id_progress_born = id_min_progress_xMp;
                born_x = true;
            }

            id_min_progress_xMn = arg_min_p(ind_x_in, progress_xMn, &min_progress_xMn, &ii2, eps);
            if (progress_born > min_progress_xMn) {
                progress_born = min_progress_xMn;
                id_progress_born = id_min_progress_xMn;
                born_x = true;
            }

            id_min_progress_wMp = arg_min_p(ind_w_in, progress_wMp, &min_progress_wMp, &ii3, eps);
            if (progress_born > min_progress_wMp) {
                progress_born = min_progress_wMp;
                id_progress_born = id_min_progress_wMp;
                born_x = false;
            }

            id_min_progress_wMn = arg_min_p(ind_w_in, progress_wMn, &min_progress_wMn, &ii4, eps);
            if (progress_born > min_progress_wMn) {
                progress_born = min_progress_wMn;
                id_progress_born = id_min_progress_wMn;
                born_x = false;
            }

            progress = -x(ind_x_in) / d1;
            id_sort_progress = arma::sort_index(progress);

            lsearch = 0.0;

            for (int i = 0; i < static_cast<int>(progress.n_elem); i++) {
                t = progress(id_sort_progress(i));

                if ((t <= 0.0) || (t >= progress_born)) {
                    continue;
                }

                sx_temp = x;
                sw_temp = *w;

                sx_temp(ind_x_in) = x(ind_x_in) + d1 * t;
                sw_temp(ind_w_in) = w->rows(ind_w_in) + d2 * t;

                fobj_temp = fobj_featuresign(sx_temp, sw_temp, B, *H, y, lambda);

                if (fobj_temp < fobj_lsearch) {
                    fobj_lsearch = fobj_temp;
                    lsearch = t;
                    id_lsearch = ind_x_in(id_sort_progress(i));
                } else {
                    break;
                }
            }

            t = progress_born;

            sx_temp = x;
            sw_temp = *w;

            sx_temp(ind_x_in) = x(ind_x_in) + d1 * t;
            sw_temp(ind_w_in) = w->rows(ind_w_in) + d2 * t;

            fobj_temp = fobj_featuresign(sx_temp, sw_temp, B, *H, y, lambda);

            if (fobj_temp < fobj_lsearch) {
                fobj_lsearch = fobj_temp;
                lsearch = t;
                id_lsearch = id_progress_born;
            }

            if ((lsearch > 0.0) && (lsearch < progress_born)) {
                x(ind_x_in) = x(ind_x_in) + ((x_new(ind_x_in) - x(ind_x_in)) % (lsearch * arma::ones(ind_x_in.n_elem)));
                w->rows(ind_w_in) = w->rows(ind_w_in) + ((w_new(ind_w_in) - w->rows(ind_w_in)) % (lsearch * arma::ones(ind_w_in.n_elem)));
                thetax(ind_x_in) = arma::sign(x(ind_x_in));

                int pos_dep = static_cast<int>(deplacer(id_lsearch, &ind_x_in, &ind_x_0));
                if (pos_dep != -1) {
                    thetax(id_lsearch) = 0;
                    inv_S = inversion_rec_del_P(inv_S, pos_dep);
                } else {
                    std::cout << "deplacer4 fail" << std::endl;
                }

            } else if ((lsearch > 0.0) && lsearch == progress_born) {
                x(ind_x_in) = x(ind_x_in) + ((x_new(ind_x_in) - x(ind_x_in)) % (lsearch * arma::ones(ind_x_in.n_elem)));
                w->rows(ind_w_in) = w->rows(ind_w_in) + ((w_new(ind_w_in) - w->rows(ind_w_in)) % (lsearch * arma::ones(ind_w_in.n_elem)));
                thetax(ind_x_in) = arma::sign(x(ind_x_in));

                if (lsearch != 1.0) {
                    if (born_x) {
                        int pos_dep = static_cast<int>(deplacer(id_progress_born, &ind_x_in, &ind_x_M));
                        if (pos_dep != -1) {
                            inv_S = inversion_rec_del_P(inv_S, pos_dep);
                            r -= H->col(id_progress_born) * x.row(id_progress_born);
                        } else {
                            std::cout << "deplacer 5 fail" << std::endl;
                        }
                    } else {
                        if (deplacer(id_progress_born, &ind_w_in, &ind_w_M) != -1) {
                            if (!ind_w_in.is_empty()) {
                                inv_BB = arma::inv(BB.submat(ind_w_in, ind_w_in));
                                R = B.cols(ind_w_in) * inv_BB;
                                F = eyeN + R * -B.cols(ind_w_in).t();
                                S = H->cols(ind_x_in).t() * F * H->cols(ind_x_in);
                                inv_S = arma::inv(S);
                            } else {
                                S = H->cols(ind_x_in).t() * H->cols(ind_x_in);
                                inv_S = arma::inv(S);
                            }
                            r -= B.col(id_progress_born) * w->row(id_progress_born);
                        } else {
                            std::cout << "deplacer 6 fail id:" << id_progress_born << std::endl;
                        }
                    }
                    w->rows(ind_w_M) = M * arma::sign(w->rows(ind_w_M));
                    x(ind_x_M) = M * arma::sign(x(ind_x_M));
                }

            } else if (lsearch == 0.0) {
                break;
            }

            if (ind_x_in.is_empty() && ind_w_in.is_empty()) {
                break;
            }
        }
    }
    node->invAAQv_in = inv_S;
    return x;
}

} // namespace legacy
} // namespace bbsparse
