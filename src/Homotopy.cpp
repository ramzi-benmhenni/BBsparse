#include "SolverState.h"
#include <iostream>
#include <cmath>
#include <algorithm>
#include <ctime>

namespace bbsparse {

// ----------------------------------------------------
// L2L0 Homotopy Solver
// ----------------------------------------------------

arma::vec mixed_BigM_homotopytemps_l2l0(const arma::mat& B, arma::vec* w, arma::mat* H,
                                        const arma::uvec& uQ1, const arma::uvec& uQv,
                                        const arma::vec& y, double M, double Tau,
                                        arma::vec* score, SolverState& state) {
    clock_t t0, t1;
    double eps = 1e-7;
    double lambda, gamma, nx;
    double gamma_xint_plus_P, gamma_xint_plus_N, gamma_x0_plus, gamma_xM_plus,
           gamma_xM_moin_N, gamma_xM_moin_P, gamma_wM_plus, gamma_wM_moin;

    arma::uword i1, i2, i3, i4, i5, i6, i7, i8;
    int i1_, i2_, i3_, i4_, i5_, i6_, i7_, i8_;

    arma::vec Hy = arma::abs(H->t() * (y - (B * *w)));
    arma::uword I0 = Hy.index_max();
    lambda = Hy.at(I0);

    arma::mat BB = state.AA.submat(uQ1, uQ1);
    arma::mat HH = state.AA.submat(uQv, uQv);
    arma::mat HB = state.AA.submat(uQv, uQ1);
    arma::mat BH = state.AA.submat(uQ1, uQv);

    int N = H->n_rows;
    int Q1 = H->n_cols;
    int Q2 = B.n_cols;

    arma::sp_mat eyeN1 = state.eyeN(arma::span(0, N - 1), arma::span(0, N - 1));
    arma::vec Hr, Br, res;
    arma::mat inv_BB, R, F, P, S, inv_S;

    int niter = 1000;
    int it_non_elag = 1000;
    if (state.options.non_elag_hom) {
        it_non_elag = 50;
    }

    arma::vec x = arma::zeros(Q1);
    *score = x;

    arma::vec r, a1, a2, d1, d2, v1, v2, vv1, vv2, e, c, cc;
    arma::uvec IM1, IM2, Iint2;
    arma::uvec Iint1p, Iint1 = arma::regspace<arma::uvec>(0, 0);
    Iint1(0) = I0;

    arma::vec Etat_var_x = arma::zeros(Q1); // 1 -> Xint ; 0 -> (x == 0) ; 2 -> X_M
    arma::vec Etat_var_w = arma::ones(Q2);  // 1 -> Wint ; 2 -> w_M

    IM2 = arma::find(arma::abs(arma::abs(*w) - M) <= 1e-7);
    w->rows(IM2) = (M * arma::sign(w->rows(IM2)));

    Etat_var_w.elem(IM2) = 2.0 * arma::ones(IM2.n_rows);
    Iint2 = arma::find(Etat_var_w == 1);

    a1 = arma::zeros(N);
    d1 = arma::zeros(Q1);
    d2 = arma::zeros(Q2);

    if (!IM2.is_empty()) {
        a2 = B.cols(IM2) * (w->rows(IM2));
        r = y - a2;
    } else {
        a2 = arma::zeros(N);
        r = y;
    }

    Hr = H->t() * r;
    Br = B.t() * r;

    inv_BB = arma::inv(BB.submat(Iint2, Iint2));
    R = B.cols(Iint2) * inv_BB;
    P = R * -B.cols(Iint2).t();
    F = eyeN1 + P;

    if (!Iint2.is_empty()) {
        S = H->cols(Iint1).t() * F * H->cols(Iint1);
    } else {
        S = HH.submat(Iint1, Iint1);
    }
    inv_S = arma::inv(S);

    c = Hr - HB.cols(Iint2) * w->rows(Iint2);
    d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

    arma::uvec J;
    Etat_var_x.at(I0) = 1;

    Iint1 = arma::find(Etat_var_x == 1);
    IM1 = arma::find(Etat_var_x == 2);
    IM2 = arma::find(Etat_var_w == 2);
    Iint2 = arma::find(Etat_var_w == 1);
    J = arma::find(Etat_var_x == 0);

    for (int it = 0; it < niter; it++) {
        arma::vec HH_d1 = HH.cols(Iint1) * d1.rows(Iint1);
        v1 = HH_d1.elem(J);

        arma::vec BH_d1;
        if (!Iint2.is_empty() || !IM2.is_empty()) {
            BH_d1 = BH.cols(Iint1) * d1.rows(Iint1);
        }

        arma::vec BH_d1_Iint2;
        arma::vec HB_BH_d1;
        if (!Iint2.is_empty()) {
            BH_d1_Iint2 = inv_BB * BH_d1.elem(Iint2);
            HB_BH_d1 = HB.cols(Iint2) * BH_d1_Iint2;
            v2 = HB_BH_d1.elem(J);
        } else {
            v2 = arma::zeros(J.n_elem);
        }

        e = (lambda - c.rows(J)) / (1.0 + v2 - v1);
        i1 = arg_min_p(J, e, &gamma_xint_plus_P, &i1_, eps);

        e = (lambda + c.rows(J)) / (1.0 - v2 + v1);
        i2 = arg_min_p(J, e, &gamma_xint_plus_N, &i2_, eps);

        e = -x.rows(Iint1) / d1.rows(Iint1);
        i3 = arg_min_p(Iint1, e, &gamma_x0_plus, &i3_, eps);

        e = (M * arma::sign(x.rows(Iint1)) - x.rows(Iint1)) / d1.rows(Iint1);
        i4 = arg_min_p(Iint1, e, &gamma_xM_plus, &i4_, eps);

        gamma = std::min(gamma_xint_plus_P, std::min(gamma_xint_plus_N, std::min(gamma_x0_plus, gamma_xM_plus)));

        if (!IM1.is_empty()) {
            vv1 = HH_d1.elem(IM1);
            if (!Iint2.is_empty()) {
                vv2 = HB_BH_d1.elem(IM1);
            } else {
                vv2 = arma::zeros(IM1.n_elem);
            }

            e = (lambda - c.rows(IM1)) / (1.0 - vv2 + vv1);
            i5 = arg_min_p(IM1, e, &gamma_xM_moin_N, &i5_, eps);

            e = (lambda + c.rows(IM1)) / (1.0 + vv2 - vv1);
            i6 = arg_min_p(IM1, e, &gamma_xM_moin_P, &i6_, eps);
        }

        if (!Iint2.is_empty()) {
            d2(Iint2) = -inv_BB.t() * BH_d1.elem(Iint2);
            e = (M * arma::sign(w->rows(Iint2)) - w->rows(Iint2)) / d2.rows(Iint2);
            i7 = arg_min_p(Iint2, e, &gamma_wM_plus, &i7_, eps);
            gamma = std::min(gamma, gamma_wM_plus);
        }

        if (!IM2.is_empty()) {
            arma::vec BH_x = BH.cols(Iint1) * x.rows(Iint1);
            if (!Iint2.is_empty()) {
                arma::vec tmp_BB_w = BB.cols(Iint2) * w->rows(Iint2);
                cc = Br.rows(IM2) - tmp_BB_w.elem(IM2) - BH_x.elem(IM2);
            } else {
                cc = Br.rows(IM2) - BH_x.elem(IM2);
            }

            vv1 = BH_d1.elem(IM2);
            if (!Iint2.is_empty()) {
                vv2 = B.cols(IM2).t() * (R * BH_d1.elem(Iint2));
            } else {
                vv2 = arma::zeros(IM2.n_elem);
            }

            e = (cc) / (vv2 - vv1);
            i8 = arg_min_p(IM2, e, &gamma_wM_moin, &i8_, eps);

            gamma = std::min(gamma, gamma_wM_moin);
        }

        if (gamma == 1e10) {
            return x;
        }

        x.elem(Iint1) = x.rows(Iint1) + gamma * d1.rows(Iint1);
        *w += gamma * d2;

        score->elem(Iint1) += arma::abs(x.elem(Iint1));
        lambda = lambda - gamma;

        nx = arma::norm(x.rows(Iint1), 1);
        if (nx >= Tau) {
            if (nx > Tau) {
                arma::vec sn = arma::sign(x.rows(Iint1) - gamma * d1.rows(Iint1) / 2.0);
                arma::vec gm = (nx - Tau) / (d1.rows(Iint1).t() * sn);
                x.rows(Iint1) -= d1.rows(Iint1) * gm(0);
                *w -= d2 * gm(0);
            }
            return x;
        }

        if (it > it_non_elag) {
            res = y - H->cols(Iint1) * x.rows(Iint1) - B * *w;
            double norm_res = arma::norm(res, 2);
            if (norm_res * norm_res < state.born_sup) {
                return x;
            }
            it_non_elag += 10;
        }

        if (lambda < eps) {
            return x;
        }

        t0 = clock();

        if (gamma == gamma_x0_plus) {
            Etat_var_x.at(i3) = 0;
            deplacer(i3, &Iint1, &J);
            x.at(i3) = 0.0;

            if (!Iint2.is_empty()) {
                c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));
            } else {
                c = Hr - HH.cols(Iint1) * x.rows(Iint1);
            }

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            inv_S = inversion_rec_del_P(inv_S, i3_);
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

        } else if (gamma == gamma_xint_plus_P || gamma == gamma_xint_plus_N) {
            if (gamma == gamma_xint_plus_N) {
                i1 = i2;
            }

            Etat_var_x.at(i1) = 1;
            Iint1p = Iint1;
            deplacer(i1, &J, &Iint1);

            if (!Iint2.is_empty()) {
                c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));
            } else {
                c = Hr - HH.cols(Iint1) * x.rows(Iint1);
            }

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            inv_S = inversion_rec_add_P(inv_S, H->cols(Iint1p).t() * F * H->col(i1), H->col(i1).t() * F * H->col(i1));
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

        } else if (gamma == gamma_xM_plus) {
            Etat_var_x.at(i4) = 2;
            deplacer(i4, &Iint1, &IM1);

            x.row(i4) = (M * arma::sign(x.row(i4)));
            a1 += H->col(i4) * x.row(i4);
            r = y - a1 - a2;
            Hr = H->t() * r;

            if (!Iint2.is_empty()) {
                c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));
            } else {
                c = Hr - HH.cols(Iint1) * x.rows(Iint1);
            }

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            inv_S = inversion_rec_del_P(inv_S, i4_);
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

        } else if (gamma == gamma_xM_moin_N || gamma == gamma_xM_moin_P) {
            if (gamma == gamma_xM_moin_P) {
                i5 = i6;
            }

            Etat_var_x.at(i5) = 1;
            deplacer(i5, &IM1, &Iint1);

            x.row(i5) = (M * arma::sign(x.row(i5)));
            a1 -= H->col(i5) * x.row(i5);
            r = y - a1 - a2;
            Hr = H->t() * r;

            c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            S = H->cols(Iint1).t() * F * H->cols(Iint1);
            inv_S = arma::inv(S);
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

        } else if (gamma == gamma_wM_plus) {
            Etat_var_w.at(i7) = 2;
            deplacer(i7, &Iint2, &IM2);

            w->row(i7) = (M * arma::sign(w->row(i7)));
            a2 += B.col(i7) * w->row(i7);
            r = y - a1 - a2;
            Hr = H->t() * r;
            Br = B.t() * r;

            inv_BB = arma::inv(BB.submat(Iint2, Iint2));
            R = B.cols(Iint2) * inv_BB;
            F = state.eyeN + R * -B.cols(Iint2).t();

            S = H->cols(Iint1).t() * F * H->cols(Iint1);

            if (!Iint2.is_empty()) {
                c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));
            } else {
                c = Hr - HH.cols(Iint1) * x.rows(Iint1);
            }

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            inv_S = arma::inv(S);
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

        } else if (gamma == gamma_wM_moin) {
            Etat_var_w.at(i8) = 1;
            deplacer(i8, &IM2, &Iint2);

            w->row(i8) = (M * arma::sign(w->row(i8)));
            a2 -= B.col(i8) * w->row(i8);
            r = y - a1 - a2;
            Hr = H->t() * r;
            Br = B.t() * r;

            inv_BB = arma::inv(BB.submat(Iint2, Iint2));
            R = B.cols(Iint2) * inv_BB;
            F = R * -B.cols(Iint2).t() + state.eyeN;

            if (!Iint2.is_empty()) {
                c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));
            } else {
                c = Hr - HH.cols(Iint1) * x.rows(Iint1);
            }

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            S = H->cols(Iint1).t() * F * H->cols(Iint1);
            inv_S = arma::inv(S);
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));
        }

        t1 = clock();
        state.T_test += static_cast<double>(t1 - t0) / CLOCKS_PER_SEC;
    }

    return x;
}

arma::vec homotopy_onecol_l2l0(arma::mat* BB, arma::vec* By, double Tau, SolverState& state) {
    double lambda, gamma, gamma1, gamma2, gamma3, nx;
    arma::uword i, i1, i2, i3;

    int N = By->n_rows;
    int niter = 1000;
    int add = 1;

    arma::vec x = arma::zeros(N);
    arma::vec d = arma::zeros(N);
    arma::vec c, v, w;
    arma::mat F11inv, F22inv;
    arma::vec v1, u1, u2, u3;
    arma::mat B = arma::mat(1, 1);
    arma::uvec ws, pos;
    arma::uvec i0 = arma::uvec(1);

    arma::uword I0 = arma::abs(*By).index_max();
    lambda = std::abs(By->at(I0));
    arma::vec JJ = arma::ones(N);
    arma::uvec J, Ip, I = arma::regspace<arma::uvec>(0, 0);
    I(0) = I0;
    JJ.at(I0) = 0;

    for (int it = 0; it < niter; it++) {
        J = arma::find(JJ == 1);
        c = *By - (BB->rows(I)).t() * x.rows(I);
        d.reset();

        if (it > 0) {
            if (add == 1) {
                i0(0) = i;
                u1 = BB->submat(Ip, i0);
                u2 = B * u1;
                F22inv = 1.0 / (BB->submat(i0, i0) - u1.t() * u2);
                u3 = F22inv(0, 0) * u2;
                F11inv = B + (u2 * F22inv(0, 0)) * u2.t();
                B = F11inv;
                B.insert_cols(B.n_cols, 1); // Insert 1 column of zeros
                B.col(B.n_cols - 1) = -u3;
                B.insert_rows(B.n_rows, 1);
                u3.insert_rows(u3.size(), -F22inv);
                B.row(B.n_rows - 1) = -u3.t();
            } else {
                pos = arma::find(Ip == i);
                B.insert_rows(B.n_rows, B.row(pos(0)));
                B.insert_cols(B.n_cols, B.col(pos(0)));
                B.shed_col(pos(0));
                B.shed_row(pos(0));
                F11inv = B.submat(0, 0, B.n_rows - 2, B.n_cols - 2);
                F22inv = B(B.n_rows - 1, B.n_cols - 1);
                u3 = static_cast<arma::vec>(-B.submat(0, B.n_cols - 1, B.n_rows - 2, B.n_cols - 1));
                u2 = u3 / F22inv(0, 0);
                B = F11inv - u2 * (u2.t() * F22inv(0, 0));
            }
        } else {
            B = 1.0 / (BB->submat(I, I));
        }

        d = B * arma::sign(c.rows(I));
        arma::vec tmp_BB_d = BB->cols(I) * d;

        double gamma1 = 1e10;
        arma::uword i1 = 0;
        for (arma::uword j = 0; j < N; ++j) {
            if (JJ(j) == 1) {
                double val = (lambda - c(j)) / (1.0 - tmp_BB_d(j));
                if (val >= 1e-10 && val < gamma1) {
                    gamma1 = val;
                    i1 = j;
                }
            }
        }

        double gamma2 = 1e10;
        arma::uword i2 = 0;
        for (arma::uword j = 0; j < N; ++j) {
            if (JJ(j) == 1) {
                double val = (lambda + c(j)) / (1.0 + tmp_BB_d(j));
                if (val >= 1e-10 && val < gamma2) {
                    gamma2 = val;
                    i2 = j;
                }
            }
        }

        double gamma3 = 1e10;
        arma::uword i3 = 0;
        arma::uword pos_i3 = 0;
        for (arma::uword k = 0; k < I.n_elem; ++k) {
            double dk = d(k);
            if (dk != 0.0) {
                double val = -x(I(k)) / dk;
                if (val >= 1e-10 && val < gamma3) {
                    gamma3 = val;
                    i3 = I(k);
                    pos_i3 = k;
                }
            }
        }

        gamma = std::min(gamma1, std::min(gamma2, gamma3));

        if (gamma == 0.0 || gamma == 1e10) {
            return x;
        }

        x.rows(I) += gamma * d;
        lambda -= gamma;
        nx = arma::norm(x.rows(I), 1);
        if (nx >= Tau) {
            if (nx > Tau) {
                arma::vec sn = arma::sign(x.rows(I) - gamma * d / 2.0);
                arma::vec gm = (nx - Tau) / (d.t() * sn);
                x.rows(I) -= d * gm(0);
            }
            return x;
        }

        Ip = I;

        if (gamma == gamma3) {
            JJ.at(i3) = 1;
            I.shed_row(pos_i3);
            i = i3;
            add = 0;
        } else {
            if (gamma == gamma2) {
                JJ.at(i2) = 0;
                I.insert_rows(I.n_rows, 1);
                I(I.n_rows - 1) = i2;
                add = 1;
                i = i2;
            } else {
                if (gamma == gamma1) {
                    JJ.at(i1) = 0;
                    I.insert_rows(I.n_rows, 1);
                    I(I.n_rows - 1) = i1;
                    add = 1;
                    i = i1;
                }
            }
        }
    }
    return x;
}

// ----------------------------------------------------
// L2pL0 Homotopy Solver
// ----------------------------------------------------

arma::vec mixed_BigM_homotopytemps_l2pl0(const arma::mat& B, arma::vec* w, arma::mat* H,
                                         const arma::uvec& uQ1, const arma::uvec& uQv,
                                         const arma::vec& y, double M, double lmd,
                                         arma::vec* score, SolverState& state) {
    clock_t t0, t1;
    double eps = 1e-7;
    double lambda, gamma, nx;
    double gamma_xint_plus_P, gamma_xint_plus_N, gamma_x0_plus, gamma_xM_plus,
           gamma_xM_moin_N, gamma_xM_moin_P, gamma_wM_plus, gamma_wM_moin;

    arma::uword i1, i2, i3, i4, i5, i6, i7, i8;
    int i1_, i2_, i3_, i4_, i5_, i6_, i7_, i8_;

    arma::vec Hy = arma::abs(H->t() * (y - (B * *w)));
    arma::uword I0 = Hy.index_max();
    lambda = Hy.at(I0);

    int N = H->n_rows;
    int Q1 = H->n_cols;
    int Q2 = B.n_cols;
    arma::vec x = arma::zeros(Q1);
    *score = x;

    if (lmd >= lambda) {
        return x;
    }

    arma::mat BB = state.AA.submat(uQ1, uQ1);
    arma::mat HH = state.AA.submat(uQv, uQv);
    arma::mat HB = state.AA.submat(uQv, uQ1);
    arma::mat BH = state.AA.submat(uQ1, uQv);

    arma::sp_mat eyeN1 = state.eyeN(arma::span(0, N - 1), arma::span(0, N - 1));
    arma::vec Hr, Br;
    arma::mat inv_BB, R, F, P, S, inv_S;

    int niter = 1000;

    arma::vec r, a1, a2, d1, d2, v1, v2, vv1, vv2, e, c, cc;
    arma::uvec IM1, IM2, Iint2;
    arma::uvec Iint1p, Iint1 = arma::regspace<arma::uvec>(0, 0);
    Iint1(0) = I0;

    arma::vec Etat_var_x = arma::zeros(Q1); // 1 -> Xint ; 0 -> (x == 0) ; 2 -> X_M
    arma::vec Etat_var_w = arma::ones(Q2);  // 1 -> Wint ; 2 -> w_M

    IM2 = arma::find(arma::abs(arma::abs(*w) - M) <= 1e-7);
    w->rows(IM2) = (M * arma::sign(w->rows(IM2)));

    Etat_var_w.elem(IM2) = 2.0 * arma::ones(IM2.n_rows);
    Iint2 = arma::find(Etat_var_w == 1);

    a1 = arma::zeros(N);
    d1 = arma::zeros(Q1);
    d2 = arma::zeros(Q2);

    if (!IM2.is_empty()) {
        a2 = B.cols(IM2) * (w->rows(IM2));
        r = y - a2;
    } else {
        a2 = arma::zeros(N);
        r = y;
    }

    Hr = H->t() * r;
    Br = B.t() * r;

    inv_BB = arma::inv(BB.submat(Iint2, Iint2));
    R = B.cols(Iint2) * inv_BB;
    P = R * -B.cols(Iint2).t();
    F = eyeN1 + P;

    if (!Iint2.is_empty()) {
        S = H->cols(Iint1).t() * F * H->cols(Iint1);
    } else {
        S = HH.submat(Iint1, Iint1);
    }
    inv_S = arma::inv(S);

    c = Hr - HB.cols(Iint2) * w->rows(Iint2);
    d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

    arma::uvec J;
    Etat_var_x.at(I0) = 1;

    Iint1 = arma::find(Etat_var_x == 1);
    IM1 = arma::find(Etat_var_x == 2);
    IM2 = arma::find(Etat_var_w == 2);
    Iint2 = arma::find(Etat_var_w == 1);
    J = arma::find(Etat_var_x == 0);

    for (int it = 0; it < niter; it++) {
        arma::vec HH_d1 = HH.cols(Iint1) * d1.rows(Iint1);
        v1 = HH_d1.elem(J);

        arma::vec BH_d1;
        if (!Iint2.is_empty() || !IM2.is_empty()) {
            BH_d1 = BH.cols(Iint1) * d1.rows(Iint1);
        }

        arma::vec BH_d1_Iint2;
        arma::vec HB_BH_d1;
        if (!Iint2.is_empty()) {
            BH_d1_Iint2 = inv_BB * BH_d1.elem(Iint2);
            HB_BH_d1 = HB.cols(Iint2) * BH_d1_Iint2;
            v2 = HB_BH_d1.elem(J);
        } else {
            v2 = arma::zeros(J.n_elem);
        }

        e = (lambda - c.rows(J)) / (1.0 + v2 - v1);
        i1 = arg_min_p(J, e, &gamma_xint_plus_P, &i1_, eps);

        e = (lambda + c.rows(J)) / (1.0 - v2 + v1);
        i2 = arg_min_p(J, e, &gamma_xint_plus_N, &i2_, eps);

        e = -x.rows(Iint1) / d1.rows(Iint1);
        i3 = arg_min_p(Iint1, e, &gamma_x0_plus, &i3_, eps);

        e = (M * arma::sign(x.rows(Iint1)) - x.rows(Iint1)) / d1.rows(Iint1);
        i4 = arg_min_p(Iint1, e, &gamma_xM_plus, &i4_, eps);

        gamma = std::min(gamma_xint_plus_P, std::min(gamma_xint_plus_N, std::min(gamma_x0_plus, gamma_xM_plus)));

        if (!IM1.is_empty()) {
            vv1 = HH_d1.elem(IM1);
            if (!Iint2.is_empty()) {
                vv2 = HB_BH_d1.elem(IM1);
            } else {
                vv2 = arma::zeros(IM1.n_elem);
            }

            e = (lambda - c.rows(IM1)) / (1.0 - vv2 + vv1);
            i5 = arg_min_p(IM1, e, &gamma_xM_moin_N, &i5_, eps);

            e = (lambda + c.rows(IM1)) / (1.0 + vv2 - vv1);
            i6 = arg_min_p(IM1, e, &gamma_xM_moin_P, &i6_, eps);
        }

        if (!Iint2.is_empty()) {
            d2(Iint2) = -inv_BB.t() * BH_d1.elem(Iint2);
            e = (M * arma::sign(w->rows(Iint2)) - w->rows(Iint2)) / d2.rows(Iint2);
            i7 = arg_min_p(Iint2, e, &gamma_wM_plus, &i7_, eps);
            gamma = std::min(gamma, gamma_wM_plus);
        }

        if (!IM2.is_empty()) {
            arma::vec BH_x = BH.cols(Iint1) * x.rows(Iint1);
            if (!Iint2.is_empty()) {
                arma::vec tmp_BB_w = BB.cols(Iint2) * w->rows(Iint2);
                cc = Br.rows(IM2) - tmp_BB_w.elem(IM2) - BH_x.elem(IM2);
            } else {
                cc = Br.rows(IM2) - BH_x.elem(IM2);
            }

            vv1 = BH_d1.elem(IM2);
            if (!Iint2.is_empty()) {
                vv2 = B.cols(IM2).t() * (R * BH_d1.elem(Iint2));
            } else {
                vv2 = arma::zeros(IM2.n_elem);
            }

            e = (cc) / (vv2 - vv1);
            i8 = arg_min_p(IM2, e, &gamma_wM_moin, &i8_, eps);

            gamma = std::min(gamma, gamma_wM_moin);
        }

        if (gamma == 1e10) {
            return x;
        }

        x.elem(Iint1) = x.rows(Iint1) + gamma * d1.rows(Iint1);
        *w += gamma * d2;

        score->elem(Iint1) += arma::abs(x.elem(Iint1));
        lambda = lambda - gamma;

        if (lambda <= lmd) {
            if (lambda < lmd) {
                arma::vec sn = arma::sign(x.rows(Iint1) - gamma * d1.rows(Iint1) / 2.0);
                double gm = lmd - lambda;
                x.rows(Iint1) -= d1.rows(Iint1) * gm;
                *w -= d2 * gm;
            }
            return x;
        }

        t0 = clock();

        if (gamma == gamma_x0_plus) {
            Etat_var_x.at(i3) = 0;
            deplacer(i3, &Iint1, &J);
            x.at(i3) = 0.0;

            if (!Iint2.is_empty()) {
                c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));
            } else {
                c = Hr - HH.cols(Iint1) * x.rows(Iint1);
            }

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            inv_S = inversion_rec_del_P(inv_S, i3_);
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

        } else if (gamma == gamma_xint_plus_P || gamma == gamma_xint_plus_N) {
            if (gamma == gamma_xint_plus_N) {
                i1 = i2;
            }

            Etat_var_x.at(i1) = 1;
            Iint1p = Iint1;
            deplacer(i1, &J, &Iint1);

            if (!Iint2.is_empty()) {
                c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));
            } else {
                c = Hr - HH.cols(Iint1) * x.rows(Iint1);
            }

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            inv_S = inversion_rec_add_P(inv_S, H->cols(Iint1p).t() * F * H->col(i1), H->col(i1).t() * F * H->col(i1));
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

        } else if (gamma == gamma_xM_plus) {
            Etat_var_x.at(i4) = 2;
            deplacer(i4, &Iint1, &IM1);

            x.row(i4) = (M * arma::sign(x.row(i4)));
            a1 += H->col(i4) * x.row(i4);
            r = y - a1 - a2;
            Hr = H->t() * r;

            if (!Iint2.is_empty()) {
                c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));
            } else {
                c = Hr - HH.cols(Iint1) * x.rows(Iint1);
            }

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            inv_S = inversion_rec_del_P(inv_S, i4_);
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

        } else if (gamma == gamma_xM_moin_N || gamma == gamma_xM_moin_P) {
            if (gamma == gamma_xM_moin_P) {
                i5 = i6;
            }

            Etat_var_x.at(i5) = 1;
            deplacer(i5, &IM1, &Iint1);

            x.row(i5) = (M * arma::sign(x.row(i5)));
            a1 -= H->col(i5) * x.row(i5);
            r = y - a1 - a2;
            Hr = H->t() * r;

            c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            S = H->cols(Iint1).t() * F * H->cols(Iint1);
            inv_S = arma::inv(S);
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

        } else if (gamma == gamma_wM_plus) {
            Etat_var_w.at(i7) = 2;
            deplacer(i7, &Iint2, &IM2);

            w->row(i7) = (M * arma::sign(w->row(i7)));
            a2 += B.col(i7) * w->row(i7);
            r = y - a1 - a2;
            Hr = H->t() * r;
            Br = B.t() * r;

            inv_BB = arma::inv(BB.submat(Iint2, Iint2));
            R = B.cols(Iint2) * inv_BB;
            F = state.eyeN + R * -B.cols(Iint2).t();

            S = H->cols(Iint1).t() * F * H->cols(Iint1);

            if (!Iint2.is_empty()) {
                c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));
            } else {
                c = Hr - HH.cols(Iint1) * x.rows(Iint1);
            }

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            inv_S = arma::inv(S);
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

        } else if (gamma == gamma_wM_moin) {
            Etat_var_w.at(i8) = 1;
            deplacer(i8, &IM2, &Iint2);

            w->row(i8) = (M * arma::sign(w->row(i8)));
            a2 -= B.col(i8) * w->row(i8);
            r = y - a1 - a2;
            Hr = H->t() * r;
            Br = B.t() * r;

            inv_BB = arma::inv(BB.submat(Iint2, Iint2));
            R = B.cols(Iint2) * inv_BB;
            F = R * -B.cols(Iint2).t() + state.eyeN;

            if (!Iint2.is_empty()) {
                c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));
            } else {
                c = Hr - HH.cols(Iint1) * x.rows(Iint1);
            }

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            S = H->cols(Iint1).t() * F * H->cols(Iint1);
            inv_S = arma::inv(S);
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));
        }

        t1 = clock();
        state.T_test += static_cast<double>(t1 - t0) / CLOCKS_PER_SEC;
    }

    return x;
}

// ----------------------------------------------------
// L0L2 Homotopy Solver
// ----------------------------------------------------

arma::vec mixed_BigM_homotopytemps_l0l2(const arma::mat& B, arma::vec* w, arma::mat* H,
                                        const arma::uvec& uQ1, const arma::uvec& uQv,
                                        const arma::vec& y, double M, double Tau,
                                        arma::vec* score, SolverState& state) {
    clock_t t0, t1;
    double eps = 1e-7;
    double lambda, gamma, nx;
    double gamma_xint_plus_P, gamma_xint_plus_N, gamma_x0_plus, gamma_xM_plus,
           gamma_xM_moin_N, gamma_xM_moin_P, gamma_wM_plus, gamma_wM_moin;

    arma::uword i1, i2, i3, i4, i5, i6, i7, i8;
    int i1_, i2_, i3_, i4_, i5_, i6_, i7_, i8_;

    arma::vec Hy = arma::abs(H->t() * (y - (B * *w)));
    arma::uword I0 = Hy.index_max();
    lambda = Hy.at(I0);

    int N = H->n_rows;
    int Q1 = H->n_cols;
    int Q2 = B.n_cols;

    arma::vec x = arma::zeros(Q1);
    *score = x;

    double norm_y = arma::norm(y, 2);
    if (Tau >= norm_y * norm_y) {
        return x;
    }

    arma::mat BB = state.AA.submat(uQ1, uQ1);
    arma::mat HH = state.AA.submat(uQv, uQv);
    arma::mat HB = state.AA.submat(uQv, uQ1);
    arma::mat BH = state.AA.submat(uQ1, uQv);

    arma::sp_mat eyeN1 = state.eyeN(arma::span(0, N - 1), arma::span(0, N - 1));
    arma::vec Hr, Br, res, HAd, a, b;
    arma::mat inv_BB, R, F, P, S, inv_S;

    int niter = 1000;

    arma::vec r, a1, a2, d1, d2, v1, v2, vv1, vv2, e, c, cc;
    arma::uvec IM1, IM2, Iint2;
    arma::uvec Iint1p, Iint1 = arma::regspace<arma::uvec>(0, 0);
    Iint1(0) = I0;

    arma::vec Etat_var_x = arma::zeros(Q1); // 1 -> Xint ; 0 -> (x == 0) ; 2 -> X_M
    arma::vec Etat_var_w = arma::ones(Q2);  // 1 -> Wint ; 2 -> w_M

    IM2 = arma::find(arma::abs(arma::abs(*w) - M) <= 1e-7);
    w->rows(IM2) = (M * arma::sign(w->rows(IM2)));

    Etat_var_w.elem(IM2) = 2.0 * arma::ones(IM2.n_rows);
    Iint2 = arma::find(Etat_var_w == 1);

    a1 = arma::zeros(N);
    d1 = arma::zeros(Q1);
    d2 = arma::zeros(Q2);

    if (!IM2.is_empty()) {
        a2 = B.cols(IM2) * (w->rows(IM2));
        r = y - a2;
    } else {
        a2 = arma::zeros(N);
        r = y;
    }

    Hr = H->t() * r;
    Br = B.t() * r;

    inv_BB = arma::inv(BB.submat(Iint2, Iint2));
    R = B.cols(Iint2) * inv_BB;
    P = R * -B.cols(Iint2).t();
    F = eyeN1 + P;

    if (!Iint2.is_empty()) {
        S = H->cols(Iint1).t() * F * H->cols(Iint1);
    } else {
        S = HH.submat(Iint1, Iint1);
    }
    inv_S = arma::inv(S);

    c = Hr - HB.cols(Iint2) * w->rows(Iint2);
    d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

    arma::uvec J;
    Etat_var_x.at(I0) = 1;

    Iint1 = arma::find(Etat_var_x == 1);
    IM1 = arma::find(Etat_var_x == 2);
    IM2 = arma::find(Etat_var_w == 2);
    Iint2 = arma::find(Etat_var_w == 1);
    J = arma::find(Etat_var_x == 0);

    for (int it = 0; it < niter; it++) {
        arma::vec HH_d1 = HH.cols(Iint1) * d1.rows(Iint1);
        v1 = HH_d1.elem(J);

        arma::vec BH_d1;
        if (!Iint2.is_empty() || !IM2.is_empty()) {
            BH_d1 = BH.cols(Iint1) * d1.rows(Iint1);
        }

        arma::vec BH_d1_Iint2;
        arma::vec HB_BH_d1;
        if (!Iint2.is_empty()) {
            BH_d1_Iint2 = inv_BB * BH_d1.elem(Iint2);
            HB_BH_d1 = HB.cols(Iint2) * BH_d1_Iint2;
            v2 = HB_BH_d1.elem(J);
        } else {
            v2 = arma::zeros(J.n_elem);
        }

        e = (lambda - c.rows(J)) / (1.0 + v2 - v1);
        i1 = arg_min_p(J, e, &gamma_xint_plus_P, &i1_, eps);

        e = (lambda + c.rows(J)) / (1.0 - v2 + v1);
        i2 = arg_min_p(J, e, &gamma_xint_plus_N, &i2_, eps);

        e = -x.rows(Iint1) / d1.rows(Iint1);
        i3 = arg_min_p(Iint1, e, &gamma_x0_plus, &i3_, eps);

        e = (M * arma::sign(x.rows(Iint1)) - x.rows(Iint1)) / d1.rows(Iint1);
        i4 = arg_min_p(Iint1, e, &gamma_xM_plus, &i4_, eps);

        gamma = std::min(gamma_xint_plus_P, std::min(gamma_xint_plus_N, std::min(gamma_x0_plus, gamma_xM_plus)));

        if (!IM1.is_empty()) {
            vv1 = HH_d1.elem(IM1);
            if (!Iint2.is_empty()) {
                vv2 = HB_BH_d1.elem(IM1);
            } else {
                vv2 = arma::zeros(IM1.n_elem);
            }

            e = (lambda - c.rows(IM1)) / (1.0 - vv2 + vv1);
            i5 = arg_min_p(IM1, e, &gamma_xM_moin_N, &i5_, eps);

            e = (lambda + c.rows(IM1)) / (1.0 + vv2 - vv1);
            i6 = arg_min_p(IM1, e, &gamma_xM_moin_P, &i6_, eps);
        }

        if (!Iint2.is_empty()) {
            d2(Iint2) = -inv_BB.t() * BH_d1.elem(Iint2);
            e = (M * arma::sign(w->rows(Iint2)) - w->rows(Iint2)) / d2.rows(Iint2);
            i7 = arg_min_p(Iint2, e, &gamma_wM_plus, &i7_, eps);
            gamma = std::min(gamma, gamma_wM_plus);
        }

        if (!IM2.is_empty()) {
            arma::vec BH_x = BH.cols(Iint1) * x.rows(Iint1);
            if (!Iint2.is_empty()) {
                arma::vec tmp_BB_w = BB.cols(Iint2) * w->rows(Iint2);
                cc = Br.rows(IM2) - tmp_BB_w.elem(IM2) - BH_x.elem(IM2);
            } else {
                cc = Br.rows(IM2) - BH_x.elem(IM2);
            }

            vv1 = BH_d1.elem(IM2);
            if (!Iint2.is_empty()) {
                vv2 = B.cols(IM2).t() * (R * BH_d1.elem(Iint2));
            } else {
                vv2 = arma::zeros(IM2.n_elem);
            }

            e = (cc) / (vv2 - vv1);
            i8 = arg_min_p(IM2, e, &gamma_wM_moin, &i8_, eps);

            gamma = std::min(gamma, gamma_wM_moin);
        }

        if (gamma == 1e10) {
            return x;
        }

        x.elem(Iint1) = x.rows(Iint1) + gamma * d1.rows(Iint1);
        *w += gamma * d2;

        score->elem(Iint1) += arma::abs(x.elem(Iint1));
        lambda = lambda - gamma;

        res = y - *H * x - B * *w;

        if (arma::norm(res, 2) <= Tau) {
            if (arma::norm(res, 2) < Tau) {
                HAd = *H * d1 + B * d2;
                c = res.t() * res - (Tau * Tau);
                b = 2.0 * res.t() * HAd;
                a = HAd.t() * HAd;

                double gm = (-b(0) + std::sqrt(std::pow(b(0), 2) - 4.0 * a(0) * c(0))) / (2.0 * a(0));

                x(Iint1) = x(Iint1) - gm * d1(Iint1);
                if (!w->is_empty()) {
                    *w = *w - gm * d2;
                }
                lambda = lambda + gm;
            }
            return x;
        }

        if (arma::sum(arma::abs(x) / M) + Q2 > state.born_sup - 1.0) { // Using 1.0 instead of global 'cut'
            return x;
        }

        t0 = clock();

        if (gamma == gamma_x0_plus) {
            Etat_var_x.at(i3) = 0;
            deplacer(i3, &Iint1, &J);
            x.at(i3) = 0.0;

            if (!Iint2.is_empty()) {
                c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));
            } else {
                c = Hr - HH.cols(Iint1) * x.rows(Iint1);
            }

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            inv_S = inversion_rec_del_P(inv_S, i3_);
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

        } else if (gamma == gamma_xint_plus_P || gamma == gamma_xint_plus_N) {
            if (gamma == gamma_xint_plus_N) {
                i1 = i2;
            }

            Etat_var_x.at(i1) = 1;
            Iint1p = Iint1;
            deplacer(i1, &J, &Iint1);

            if (!Iint2.is_empty()) {
                c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));
            } else {
                c = Hr - HH.cols(Iint1) * x.rows(Iint1);
            }

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            inv_S = inversion_rec_add_P(inv_S, H->cols(Iint1p).t() * F * H->col(i1), H->col(i1).t() * F * H->col(i1));
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

        } else if (gamma == gamma_xM_plus) {
            Etat_var_x.at(i4) = 2;
            deplacer(i4, &Iint1, &IM1);

            x.row(i4) = (M * arma::sign(x.row(i4)));
            a1 += H->col(i4) * x.row(i4);
            r = y - a1 - a2;
            Hr = H->t() * r;

            if (!Iint2.is_empty()) {
                c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));
            } else {
                c = Hr - HH.cols(Iint1) * x.rows(Iint1);
            }

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            inv_S = inversion_rec_del_P(inv_S, i4_);
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

        } else if (gamma == gamma_xM_moin_N || gamma == gamma_xM_moin_P) {
            if (gamma == gamma_xM_moin_P) {
                i5 = i6;
            }

            Etat_var_x.at(i5) = 1;
            deplacer(i5, &IM1, &Iint1);

            x.row(i5) = (M * arma::sign(x.row(i5)));
            a1 -= H->col(i5) * x.row(i5);
            r = y - a1 - a2;
            Hr = H->t() * r;

            c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            S = H->cols(Iint1).t() * F * H->cols(Iint1);
            inv_S = arma::inv(S);
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

        } else if (gamma == gamma_wM_plus) {
            Etat_var_w.at(i7) = 2;
            deplacer(i7, &Iint2, &IM2);

            w->row(i7) = (M * arma::sign(w->row(i7)));
            a2 += B.col(i7) * w->row(i7);
            r = y - a1 - a2;
            Hr = H->t() * r;
            Br = B.t() * r;

            inv_BB = arma::inv(BB.submat(Iint2, Iint2));
            R = B.cols(Iint2) * inv_BB;
            F = state.eyeN + R * -B.cols(Iint2).t();

            S = H->cols(Iint1).t() * F * H->cols(Iint1);

            if (!Iint2.is_empty()) {
                c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));
            } else {
                c = Hr - HH.cols(Iint1) * x.rows(Iint1);
            }

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            inv_S = arma::inv(S);
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));

        } else if (gamma == gamma_wM_moin) {
            Etat_var_w.at(i8) = 1;
            deplacer(i8, &IM2, &Iint2);

            w->row(i8) = (M * arma::sign(w->row(i8)));
            a2 -= B.col(i8) * w->row(i8);
            r = y - a1 - a2;
            Hr = H->t() * r;
            Br = B.t() * r;

            inv_BB = arma::inv(BB.submat(Iint2, Iint2));
            R = B.cols(Iint2) * inv_BB;
            F = R * -B.cols(Iint2).t() + state.eyeN;

            if (!Iint2.is_empty()) {
                c = Hr - (HB.cols(Iint2) * w->rows(Iint2)) - (HH.cols(Iint1) * x.rows(Iint1));
            } else {
                c = Hr - HH.cols(Iint1) * x.rows(Iint1);
            }

            d1 = arma::zeros(Q1);
            d2 = arma::zeros(Q2);

            S = H->cols(Iint1).t() * F * H->cols(Iint1);
            inv_S = arma::inv(S);
            d1.elem(Iint1) = inv_S * arma::sign(c.rows(Iint1));
        }

        t1 = clock();
        state.T_test += static_cast<double>(t1 - t0) / CLOCKS_PER_SEC;
    }

    return x;
}

} // namespace bbsparse
