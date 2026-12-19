#include <pybind11/pybind11.h>

namespace py = pybind11;

void bind_model(py::module_& m);
void bind_bngir(py::module_& m);
void bind_compile_snapshot(py::module_& m);
void bind_parser(py::module_& m);
void bind_engine(py::module_& m);
void bind_nfsim(py::module_& m);
void bind_nfnext(py::module_& m);
void bind_io(py::module_& m);
void bind_jax_ssa(py::module_& m);
void bind_graph_identity(py::module_& m);
void bind_analysis(py::module_& m);
void bind_atomizer(py::module_& m);

 void bind_viz(py::module_& m);

PYBIND11_MODULE(_bionetgen_cpp, m) {
    m.doc() = "BioNetGen C++ backend: BNGL parsing, network generation, and simulation";

    bind_model(m);
    bind_bngir(m);
    bind_compile_snapshot(m);
    bind_parser(m);
    bind_engine(m);
    bind_nfsim(m);
    bind_nfnext(m);
    bind_io(m);
    bind_jax_ssa(m);  // opt-in JAX backend (jax_ssa_flatten)
    bind_viz(m);
    bind_graph_identity(m);
    bind_analysis(m);
    bind_atomizer(m);
}
