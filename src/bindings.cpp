#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include <bbsparse/bbsparse.h>
#include <sstream>
#include <stdexcept>

namespace py = pybind11;

namespace {

// Helper to convert numpy array to arma::mat
arma::mat numpy_to_mat(py::array_t<double> input) {
    py::buffer_info buf = input.request();
    if (buf.ndim != 2) {
        throw std::runtime_error("Input array must be 2-dimensional (matrix).");
    }
    double* ptr = static_cast<double*>(buf.ptr);
    int rows = buf.shape[0];
    int cols = buf.shape[1];
    
    arma::mat M(rows, cols);
    // Explicitly loop to handle arbitrary numpy layouts (row-major / column-major / sliced / strided)
    for (int r = 0; r < rows; ++r) {
        for (int c = 0; c < cols; ++c) {
            M(r, c) = ptr[r * buf.strides[0] / sizeof(double) + c * buf.strides[1] / sizeof(double)];
        }
    }
    return M;
}

// Helper to convert numpy array to arma::vec
arma::vec numpy_to_vec(py::array_t<double> input) {
    py::buffer_info buf = input.request();
    if (buf.ndim != 1) {
        throw std::runtime_error("Input array must be 1-dimensional (vector).");
    }
    double* ptr = static_cast<double*>(buf.ptr);
    int size = buf.size;
    
    arma::vec V(size);
    for (int i = 0; i < size; ++i) {
        V(i) = ptr[i * buf.strides[0] / sizeof(double)];
    }
    return V;
}

// Helper to convert arma::vec to numpy array
py::array_t<double> vec_to_numpy(const arma::vec& input) {
    py::array_t<double> result(input.n_elem);
    py::buffer_info buf = result.request();
    double* ptr = static_cast<double*>(buf.ptr);
    for (size_t i = 0; i < input.n_elem; ++i) {
        ptr[i] = input(i);
    }
    return result;
}

} // namespace

PYBIND11_MODULE(bbsparse, m) {
    m.doc() = "BBSparse Python bindings for global sparse optimization (L0 constraints and penalties)";

    py::class_<bbsparse::SolverOptions>(m, "SolverOptions")
        .def(py::init<>())
        .def_readwrite("time_limit", &bbsparse::SolverOptions::time_limit)
        .def_readwrite("gap", &bbsparse::SolverOptions::gap)
        .def_readwrite("eps_binary", &bbsparse::SolverOptions::eps_binary)
        .def_readwrite("err_x", &bbsparse::SolverOptions::err_x)
        .def_readwrite("branching_rule", &bbsparse::SolverOptions::branching_rule)
        .def_readwrite("warm_restart", &bbsparse::SolverOptions::warm_restart)
        .def_readwrite("non_elag_hom", &bbsparse::SolverOptions::non_elag_hom)
        .def_readwrite("use_cplex", &bbsparse::SolverOptions::use_cplex)
        .def_readwrite("opt_relaxation_with_cplex", &bbsparse::SolverOptions::opt_relaxation_with_cplex)
        .def_readwrite("opt_relaxation_with_hom", &bbsparse::SolverOptions::opt_relaxation_with_hom)
        .def_readwrite("opt_relaxation_with_actset", &bbsparse::SolverOptions::opt_relaxation_with_actset)
        .def("__repr__", [](const bbsparse::SolverOptions& self) {
            std::ostringstream ss;
            ss << "<bbsparse.SolverOptions: time_limit=" << self.time_limit
               << ", branching_rule=" << self.branching_rule
               << ", warm_restart=" << (self.warm_restart ? "True" : "False")
               << ">";
            return ss.str();
        });

    py::class_<bbsparse::SolverResults>(m, "SolverResults")
        .def(py::init<>())
        .def_property_readonly("x_opt", [](const bbsparse::SolverResults& self) {
            return vec_to_numpy(self.x_opt);
        })
        .def_readonly("opt_val", &bbsparse::SolverResults::opt_val)
        .def_readonly("BBNodenum", &bbsparse::SolverResults::BBNodenum)
        .def_readonly("BestNodenum", &bbsparse::SolverResults::BestNodenum)
        .def_readonly("T_best_Bsupp", &bbsparse::SolverResults::T_best_Bsupp)
        .def_readonly("T_homo", &bbsparse::SolverResults::T_homo)
        .def_readonly("T_model", &bbsparse::SolverResults::T_model)
        .def_readonly("nbr_update_Bsupp", &bbsparse::SolverResults::nbr_update_Bsupp)
        .def_readonly("status", &bbsparse::SolverResults::status)
        .def("__repr__", [](const bbsparse::SolverResults& self) {
            std::ostringstream ss;
            ss << "<bbsparse.SolverResults: status=" << self.status
               << ", opt_val=" << self.opt_val
               << ", nodes=" << self.BBNodenum
               << ">";
            return ss.str();
        });

    py::class_<bbsparse::BBSparseSolver>(m, "BBSparseSolver")
        .def(py::init<const bbsparse::SolverOptions&>(), py::arg("options") = bbsparse::SolverOptions())
        .def("set_options", &bbsparse::BBSparseSolver::set_options)
        .def("get_options", &bbsparse::BBSparseSolver::get_options)
        .def("solve_l2l0", [](bbsparse::BBSparseSolver& self, py::array_t<double> A, py::array_t<double> y, int k) {
            arma::mat arma_A = numpy_to_mat(A);
            arma::vec arma_y = numpy_to_vec(y);
            return self.solve_l2l0(arma_A, arma_y, k);
        }, py::arg("A"), py::arg("y"), py::arg("k"))
        .def("solve_l2pl0", [](bbsparse::BBSparseSolver& self, py::array_t<double> A, py::array_t<double> y, double lambda) {
            arma::mat arma_A = numpy_to_mat(A);
            arma::vec arma_y = numpy_to_vec(y);
            return self.solve_l2pl0(arma_A, arma_y, lambda);
        }, py::arg("A"), py::arg("y"), py::arg("lambda"))
        .def("solve_l0l2", [](bbsparse::BBSparseSolver& self, py::array_t<double> A, py::array_t<double> y, double epsilon) {
            arma::mat arma_A = numpy_to_mat(A);
            arma::vec arma_y = numpy_to_vec(y);
            return self.solve_l0l2(arma_A, arma_y, epsilon);
        }, py::arg("A"), py::arg("y"), py::arg("epsilon"));

    // Expose legacy (unoptimized) version under bbsparse.legacy.BBSparseSolver
    py::module_ m_legacy = m.def_submodule("legacy", "Legacy (non-optimized) solver implementation");

    py::class_<bbsparse::legacy::BBSparseSolver>(m_legacy, "BBSparseSolver")
        .def(py::init<const bbsparse::SolverOptions&>(), py::arg("options") = bbsparse::SolverOptions())
        .def("set_options", &bbsparse::legacy::BBSparseSolver::set_options)
        .def("get_options", &bbsparse::legacy::BBSparseSolver::get_options)
        .def("solve_l2l0", [](bbsparse::legacy::BBSparseSolver& self, py::array_t<double> A, py::array_t<double> y, int k) {
            arma::mat arma_A = numpy_to_mat(A);
            arma::vec arma_y = numpy_to_vec(y);
            return self.solve_l2l0(arma_A, arma_y, k);
        }, py::arg("A"), py::arg("y"), py::arg("k"))
        .def("solve_l2pl0", [](bbsparse::legacy::BBSparseSolver& self, py::array_t<double> A, py::array_t<double> y, double lambda) {
            arma::mat arma_A = numpy_to_mat(A);
            arma::vec arma_y = numpy_to_vec(y);
            return self.solve_l2pl0(arma_A, arma_y, lambda);
        }, py::arg("A"), py::arg("y"), py::arg("lambda"))
        .def("solve_l0l2", [](bbsparse::legacy::BBSparseSolver& self, py::array_t<double> A, py::array_t<double> y, double epsilon) {
            arma::mat arma_A = numpy_to_mat(A);
            arma::vec arma_y = numpy_to_vec(y);
            return self.solve_l0l2(arma_A, arma_y, epsilon);
        }, py::arg("A"), py::arg("y"), py::arg("epsilon"));
}

