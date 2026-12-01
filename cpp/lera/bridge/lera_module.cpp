// kayros-owned pybind11 module for the vendored Lera-Romero BPC.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <climits>
#include <string>
#include <vector>

#include <nyr/math/ndcpwlf.h>
#include <goc/math/pwl_function.h>

#include "lera_bridge.h"

namespace py = pybind11;

PYBIND11_MODULE(_lera, m) {
    m.doc() = "Lera-Romero BPC for the TDVRPTW ("
              "HiGHS LP backend by default, CPLEX optional at build time)";

    // Compile-time LP backend, surfaced for provenance (e.g. optimality
    // stamps naming the exact prover configuration).
#ifdef GOC_LP_BACKEND_HIGHS
    m.attr("LP_BACKEND") = "HiGHS";
#else
    m.attr("LP_BACKEND") = "CPLEX";
#endif

    m.def(
        "solve_exact_json",
        [](const std::string& payload, double time_limit, int cut_limit, int node_limit,
           int solution_limit, py::object on_incumbent,
           std::vector<std::vector<int>> initial_routes, double memory_limit_mb,
           py::object on_event, bool stepwise, int verify_final_mask, double exact_forward_cap, double exact_short_cap_ratio) {
            kayros::lera::SolveParams params;
            params.time_limit = time_limit;
            params.cut_limit = cut_limit;
            params.node_limit = node_limit;
            params.solution_limit = solution_limit;
            params.initial_routes = std::move(initial_routes);
            params.memory_limit_mb = memory_limit_mb;
            params.stepwise = stepwise;
            params.verify_final_mask = verify_final_mask;
            params.exact_forward_cap = exact_forward_cap;
            params.exact_short_cap_ratio = exact_short_cap_ratio;
            // The py::object must be captured while the GIL is still held (the
            // copy increfs); the hook itself re-acquires the GIL per call.
            if (!on_incumbent.is_none()) {
                params.on_incumbent = [on_incumbent](const std::string& incumbent_json) {
                    py::gil_scoped_acquire gil;
                    on_incumbent(incumbent_json);
                };
            }
            if (!on_event.is_none()) {
                params.on_event = [on_event](const std::string& event_json) {
                    py::gil_scoped_acquire gil;
                    on_event(event_json);
                };
            }
            py::gil_scoped_release release;
            return kayros::lera::solve_exact_json(payload, params);
        },
        py::arg("payload"), py::arg("time_limit") = 7200.0, py::arg("cut_limit") = 100,
        py::arg("node_limit") = INT_MAX, py::arg("solution_limit") = 3000,
        py::arg("on_incumbent") = py::none(),
        py::arg("initial_routes") = std::vector<std::vector<int>>{},
        py::arg("memory_limit_mb") = 0.0, py::arg("on_event") = py::none(),
        py::kw_only(), py::arg("stepwise"), py::arg("verify_final_mask") = 0,
        py::arg("exact_forward_cap") = 2400.0, py::arg("exact_short_cap_ratio") = 0.125);

    // Expose the monotone NDCPWLF primitives for direct tests of jump semantics.
    auto nyr_mod = m.def_submodule(
        "nyr", "nyr NDCPWLF step-capable PWL primitives");
    py::class_<nyr::NDCPWLF>(nyr_mod, "NDCPWLF")
        .def(py::init<std::vector<double>, std::vector<double>>(), py::arg("xs"),
             py::arg("ys"))
        .def("evaluate", &nyr::NDCPWLF::evaluate, py::arg("x"))
        .def("__call__", &nyr::NDCPWLF::operator(), py::arg("x"))
        .def("nb_pieces", &nyr::NDCPWLF::nb_pieces)
        .def("empty", &nyr::NDCPWLF::empty)
        .def("check_invariant", &nyr::NDCPWLF::check_invariant)
        .def("check_normalization", &nyr::NDCPWLF::check_normalization)
        .def("compose", &nyr::NDCPWLF::compose, py::arg("g"))
        .def("inverse", &nyr::NDCPWLF::inverse)
        .def("get_xs", &nyr::NDCPWLF::get_xs)
        .def("get_ys", &nyr::NDCPWLF::get_ys)
        .def_property_readonly("min_domain", &nyr::NDCPWLF::get_min_domain)
        .def_property_readonly("max_domain", &nyr::NDCPWLF::get_max_domain)
        .def_property_readonly("min_image", &nyr::NDCPWLF::get_min_image)
        .def_property_readonly("max_image", &nyr::NDCPWLF::get_max_image)
        .def("__eq__", &nyr::NDCPWLF::operator==, py::arg("other"));

    // Expose the general PWL functions used in labeling.
    // The labeling's general (non-monotone) duration/cost functions live on
    // goc::PWLFunction; the retrofit teaches it genuine value jumps (verticals)
    // + left-continuous evaluation + step-aware Compose/Inverse/Min/Max. This
    // surface pins the behavior at each step of that work.
    auto goc_mod = m.def_submodule(
        "goc", "goc::PWLFunction general step-capable PWL");
    py::class_<goc::PWLFunction>(goc_mod, "PWLFunction")
        .def(py::init<const std::vector<double>&, const std::vector<double>&>(),
             py::arg("breakpoints"), py::arg("values"))
        .def("value", &goc::PWLFunction::Value, py::arg("x"))
        .def("__call__", &goc::PWLFunction::operator(), py::arg("x"))
        .def("pre_value", &goc::PWLFunction::PreValue, py::arg("y"))
        .def("piece_count", &goc::PWLFunction::PieceCount)
        .def("empty", &goc::PWLFunction::Empty)
        .def("compose", &goc::PWLFunction::Compose, py::arg("g"))
        .def("inverse", &goc::PWLFunction::Inverse)
        .def("flip_time", &goc::PWLFunction::FlipTime, py::arg("t_max"))
        .def("flip_value", &goc::PWLFunction::FlipValue, py::arg("t_max"))
        .def_property_readonly(
            "min_domain", [](const goc::PWLFunction& f) { return f.Domain().left; })
        .def_property_readonly(
            "max_domain", [](const goc::PWLFunction& f) { return f.Domain().right; })
        .def_property_readonly(
            "min_image", [](const goc::PWLFunction& f) { return f.Image().left; })
        .def_property_readonly(
            "max_image", [](const goc::PWLFunction& f) { return f.Image().right; })
        // Test hooks for the labeling operations that handle value jumps.
        .def("max", [](const goc::PWLFunction& f, const goc::PWLFunction& g) {
            return goc::Max(f, g); }, py::arg("g"))
        .def("min", [](const goc::PWLFunction& f, const goc::PWLFunction& g) {
            return goc::Min(f, g); }, py::arg("g"))
        .def("__add__", [](const goc::PWLFunction& f, const goc::PWLFunction& g) {
            return f + g; })
        .def("__sub__", [](const goc::PWLFunction& f, const goc::PWLFunction& g) {
            return f - g; })
        .def("__mul__", [](const goc::PWLFunction& f, double a) { return f * a; })
        // Per-piece dump: (dom_left, dom_right, img_left, img_right, is_vertical,
        // kind) with kind in {"", "jump", "choice"}. A vertical
        // spans [img_left, img_right]; Value returns its attained/representative
        // endpoint (the intercept).
        .def("pieces", [](const goc::PWLFunction& f) {
            std::vector<std::tuple<double, double, double, double, bool, std::string>> out;
            for (const auto& p : f.Pieces())
                out.emplace_back(p.domain.left, p.domain.right,
                                 p.image.left, p.image.right, p.is_vertical(),
                                 p.is_jump_vertical() ? "jump"
                                 : p.is_choice_vertical() ? "choice" : "");
            return out;
        });
}
