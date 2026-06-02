#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <chrono>
#include <cmath>
#include <armadillo>
#include <bbsparse/bbsparse.h>

using namespace std;
using namespace arma;

int main(int argc, char** argv) {
    if (argc < 4) {
        cerr << "Usage: " << argv[0] << " <data_path> <type_p> <TimeBBMax> [k]" << endl;
        return 1;
    }

    string path = argv[1];
    int type_p = atoi(argv[2]);
    double time_limit = atof(argv[3]);

    bool L2L0 = (type_p == 1);
    bool L2pL0 = (type_p == 2);
    bool L0L2 = (type_p == 3);

    // Default configuration matching legacy setup
    bbsparse::SolverOptions options;
    options.time_limit = time_limit;
    options.branching_rule = 1;
    options.opt_relaxation_with_cplex = false;
    options.opt_relaxation_with_hom = true;
    options.opt_relaxation_with_actset = false;

    // Load data
    stringstream pathdata_H, pathdata_y, pathdata_eps, pathdata_lambda;
    pathdata_H << path << "H.dat";
    pathdata_y << path << "y.dat";
    pathdata_eps << path << "alpha_bruit.dat";
    pathdata_lambda << path << "lambda.dat";

    mat A;
    if (!A.load(pathdata_H.str(), raw_ascii)) {
        cerr << "Error loading A from: " << pathdata_H.str() << endl;
        return 1;
    }

    vec y;
    if (!y.load(pathdata_y.str(), raw_ascii)) {
        cerr << "Error loading y from: " << pathdata_y.str() << endl;
        return 1;
    }

    double BigM = 1.1 * max(abs(A.t() * y)) / std::pow(norm(A.col(1)), 2);

    bbsparse::BBSparseSolver solver(options);
    bbsparse::SolverResults results;

    stringstream pathdata_out, pathdata_out_sol, pathdata_out_time;

    auto start_time = std::chrono::steady_clock::now();

    if (L2L0) {
        if (argc < 5) {
            cerr << "Sparsity constraint 'k' is required for L2L0." << endl;
            return 1;
        }
        int k = atoi(argv[4]);
        cout << "Running L2L0 with k = " << k << endl;

        results = solver.solve_l2l0(A, y, k);

        pathdata_out << path << "L2L0_BB_Rhom_T" << time_limit << "_res.txt";
        pathdata_out_sol << path << "Sol_L2L0_BB_Rhom_T" << time_limit << ".dat";
        pathdata_out_time << path << "Time_L2L0_BB_Rhom_T" << time_limit << ".dat";

    } else if (L2pL0) {
        vec lambda_vec;
        if (!lambda_vec.load(pathdata_lambda.str(), raw_ascii)) {
            cerr << "Error loading lambda from: " << pathdata_lambda.str() << endl;
            return 1;
        }
        double lambda = lambda_vec(0);
        cout << "Running L2pL0 with lambda = " << lambda << endl;

        results = solver.solve_l2pl0(A, y, lambda);

        pathdata_out << path << "L2pL0_BB_Rhom_T" << time_limit << "_res.txt";
        pathdata_out_sol << path << "Sol_L2pL0_BB_Rhom" << time_limit << ".dat";
        pathdata_out_time << path << "Time_L2pL0_BB_Rhom" << time_limit << ".dat";

    } else if (L0L2) {
        vec eps_vec;
        if (!eps_vec.load(pathdata_eps.str(), raw_ascii)) {
            cerr << "Error loading epsilon from: " << pathdata_eps.str() << endl;
            return 1;
        }
        double epsilon = eps_vec(0);
        cout << "Running L0L2 with epsilon = " << epsilon << endl;

        results = solver.solve_l0l2(A, y, epsilon);

        pathdata_out << path << "L0L2_BB_Rhom_T" << time_limit << "_res.txt";
        pathdata_out_sol << path << "Sol_L0L2_BB_Rhom_T" << time_limit << ".dat";
        pathdata_out_time << path << "Time_L0L2_BB_Rhom_T" << time_limit << ".dat";
    }

    auto end_time = std::chrono::steady_clock::now();
    double total_time = std::chrono::duration<double>(end_time - start_time).count();

    // Write result files to match legacy parser formats
    ofstream fichier(pathdata_out.str().c_str(), ios::out);
    ofstream fichier_time(pathdata_out_time.str().c_str(), ios::out);

    if (fichier) {
        cout << endl << "BigM:" << BigM << endl;
        fichier << "BigM: " << BigM << endl;

        cout << "Node_Number_BB: " << results.BBNodenum << endl;
        cout << "val_opt: " << results.opt_val << endl;
        cout << "temps_d'execution: " << total_time << endl;
        cout << "temps homotopy: " << results.T_homo << endl;
        cout << "Best_Node_num: " << results.BestNodenum << endl;
        cout << "Best_temps_num: " << results.T_best_Bsupp << endl;

        fichier << "Node_Number_BB: " << results.BBNodenum << endl;
        fichier << "val_opt: " << results.opt_val << endl;
        fichier << "temps_d'execution: " << total_time << endl;
        fichier << "temps_de_modelisation: " << results.T_model << endl;
        fichier << "temps_homotopy: " << results.T_homo << endl;
        fichier << "Best_Node_num: " << results.BestNodenum << endl;
        fichier << "Best_temps_num: " << results.T_best_Bsupp << endl;

        fichier.close();
    } else {
        cerr << "Impossible d'ouvrir le fichier de resultats !" << endl;
    }

    if (fichier_time) {
        fichier_time << total_time << endl;
        fichier_time.close();
    } else {
        cerr << "Impossible d'ouvrir le fichier de temps !" << endl;
    }

    cout << "Saving solution to: " << pathdata_out_sol.str() << endl;
    results.x_opt.t().print("x_sol");
    results.x_opt.save(pathdata_out_sol.str(), raw_ascii);

    return 0;
}
