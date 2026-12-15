# Build for the vendored Lera-Romero BPC component (see NOTICE.md).
# Only entered when KAYROS_WITH_LERA=ON. LP/MIP backend is compile-time:
#   -DLERA_LP_BACKEND=highs (default) — fully open-source (HiGHS); kayros
#                                       stays one-line installable
#   -DLERA_LP_BACKEND=cplex           — optional fast backend, needs a local
#                                       CPLEX install (nix shell env)
# Boost is required either way (goc uses Boost.Graph).

set(LERA_LP_BACKEND "highs" CACHE STRING "LP/MIP backend for the Lera BPC: highs | cplex")
if(NOT LERA_LP_BACKEND MATCHES "^(cplex|highs)$")
    message(FATAL_ERROR "LERA_LP_BACKEND must be 'highs' or 'cplex' (got: ${LERA_LP_BACKEND})")
endif()
if(LERA_LP_BACKEND STREQUAL "highs" AND NOT "$ENV{CPLEX_BIN}" STREQUAL "")
    message(STATUS "Lera BPC: building the default HiGHS backend. A CPLEX install was detected (CPLEX_BIN set); rebuild with -DLERA_LP_BACKEND=cplex to use it.")
endif()

# Boost.Graph (goc uses it). BOOST_INCLUDE/BOOST_BIN (exported by the nix dev
# shell) act as hints when set; otherwise the standard find_package discovery
# applies (system boost-devel in CI/wheel images).
if(NOT "$ENV{BOOST_INCLUDE}" STREQUAL "")
    set(BOOST_ROOT "$ENV{BOOST_INCLUDE}/..")
    set(Boost_INCLUDE_DIR "$ENV{BOOST_INCLUDE}")
endif()
if(NOT "$ENV{BOOST_BIN}" STREQUAL "")
    set(BOOST_LIBRARYDIR "$ENV{BOOST_BIN}")
endif()
set(Boost_USE_STATIC_LIBS OFF)
find_package(Boost REQUIRED COMPONENTS graph)

add_library(lera STATIC
    goc/src/collection/collection_utils.cpp
    goc/src/graph/arc.cpp
    goc/src/graph/digraph.cpp
    goc/src/graph/graph_path.cpp
    goc/src/graph/path_finding.cpp
    goc/src/json/json_utils.cpp
    goc/src/linear_programming/colgen/colgen.cpp
    goc/src/linear_programming/cuts/separation_algorithm.cpp
    goc/src/linear_programming/cuts/separation_strategy.cpp
    goc/src/linear_programming/model/constraint.cpp
    goc/src/linear_programming/model/expression.cpp
    goc/src/linear_programming/model/valuation.cpp
    goc/src/linear_programming/model/variable.cpp
    goc/src/linear_programming/solver/bc_solver.cpp
    goc/src/linear_programming/solver/cg_solver.cpp
    goc/src/linear_programming/solver/lp_solver.cpp
    goc/src/log/bc_execution_log.cpp
    goc/src/log/bcp_execution_log.cpp
    goc/src/log/blb_execution_log.cpp
    goc/src/log/cg_execution_log.cpp
    goc/src/log/log.cpp
    goc/src/log/lp_execution_log.cpp
    goc/src/log/mlb_execution_log.cpp
    goc/src/math/interval.cpp
    goc/src/math/linear_function.cpp
    goc/src/math/partitioned_interval.cpp
    goc/src/math/point_2d.cpp
    goc/src/math/pwl_function.cpp
    goc/src/print/printable.cpp
    goc/src/print/string_utils.cpp
    goc/src/print/table_stream.cpp
    goc/src/time/duration.cpp
    goc/src/time/stopwatch.cpp
    goc/src/vrp/route.cpp
    goc/src/vrp/vrp_solution.cpp
    main/src/bcp/bcp.cpp
    main/src/bcp/pricing_problem.cpp
    main/src/bcp/spf.cpp
    main/src/labeling/bidirectional_labeling.cpp
    main/src/labeling/label.cpp
    main/src/labeling/lazy_label.cpp
    main/src/labeling/monodirectional_labeling.cpp
    main/src/labeling/ng_neighborhoods.cpp
    main/src/labeling/pwl_domination_function.cpp
    main/src/preprocess/preprocess_capacity.cpp
    main/src/preprocess/preprocess_service_waiting.cpp
    main/src/preprocess/preprocess_time_windows.cpp
    main/src/preprocess/preprocess_triangle_depot.cpp
    main/src/preprocess/preprocess_utils.cpp
    nyr/src/math/ndcpwlf.cpp
    nyr/src/solutions/route.cpp
    nyr/src/vrp/instance.cpp
)
if(LERA_LP_BACKEND STREQUAL "highs")
    target_sources(lera PRIVATE
        goc/src/linear_programming/highs/highs_solver.cpp
        goc/src/linear_programming/highs/matrix_formulation.cpp
    )
else()
    target_sources(lera PRIVATE
        goc/src/linear_programming/cplex/cplex_formulation.cpp
        goc/src/linear_programming/cplex/cplex_solver.cpp
        goc/src/linear_programming/cplex/cplex_wrapper.cpp
    )
endif()

# kayros' C++23 baseline; the vendored code predates it (upstream used C++26
# permissively, but nothing needs it — 23 keeps GCC 13 toolchains buildable).
target_compile_features(lera PUBLIC cxx_std_23)
set_target_properties(lera PROPERTIES POSITION_INDEPENDENT_CODE ON)
# Same bit-identical arithmetic policy as kayros' _core.
target_compile_options(lera PRIVATE -ffp-contract=off)

target_include_directories(lera PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}/goc/include
    ${CMAKE_CURRENT_SOURCE_DIR}/nyr/include
    ${CMAKE_CURRENT_SOURCE_DIR}/main/include
    ${CMAKE_CURRENT_SOURCE_DIR}/magic_enum/include
)
target_include_directories(lera SYSTEM PUBLIC ${Boost_INCLUDE_DIRS})
# The master keeps the exact cost of each column (GMP rationals), and the bridge
# evaluates every column with the exact header of the library.
target_link_libraries(lera PUBLIC ${Boost_LIBRARIES} dl m MAMUTRouting::td_exact)
# The search is wired to the ledger of the exact layer (cpp/exact, trusted) and
# solves the basis of the master in rationals (cpp/exact_lp, not trusted). Both
# end up in the _lera module, so they are built as position-independent code.
# kayros_exact_lp is declared after this directory, which CMake resolves at
# generation. Nothing is added to the link list of kayros_exact itself.
set_target_properties(kayros_exact PROPERTIES POSITION_INDEPENDENT_CODE ON)
target_link_libraries(lera PUBLIC kayros_exact kayros_exact_lp)

if(LERA_LP_BACKEND STREQUAL "highs")
    # Prefer an installed HiGHS (nix shell, -Dhighs_DIR=...); otherwise fetch
    # and link it statically into the wheel.
    find_package(highs CONFIG QUIET)
    if(NOT highs_FOUND)
        message(STATUS "Lera BPC: no installed HiGHS found — fetching v1.14.0 (static)")
        include(FetchContent)
        set(BUILD_SHARED_LIBS OFF)
        set(CMAKE_POSITION_INDEPENDENT_CODE ON)
        set(BUILD_TESTING OFF)
        FetchContent_Declare(highs
            GIT_REPOSITORY https://github.com/ERGO-Code/HiGHS.git
            GIT_TAG        v1.14.0
            GIT_SHALLOW    TRUE
        )
        FetchContent_MakeAvailable(highs)
    endif()
    target_compile_definitions(lera PUBLIC GOC_LP_BACKEND_HIGHS)
    if(TARGET highs::highs)
        target_link_libraries(lera PUBLIC highs::highs)
    else()
        target_link_libraries(lera PUBLIC highs)
    endif()
else()
    if("$ENV{CPLEX_INCLUDE}" STREQUAL "" OR "$ENV{CPLEX_BIN}" STREQUAL "")
        message(FATAL_ERROR "LERA_LP_BACKEND=cplex needs CPLEX_INCLUDE and CPLEX_BIN in the environment. Enter the nix dev shell (nix develop ./nix-dev), which exports them, or build with -DLERA_LP_BACKEND=highs.")
    endif()
    target_include_directories(lera SYSTEM PUBLIC $ENV{CPLEX_INCLUDE})
    target_link_libraries(lera PUBLIC "$ENV{CPLEX_BIN}")
endif()

# kayros-owned bridge (bridge/ is not vendored code): MAMUT instance payload
# -> Lera preprocessing -> VRPInstance -> duration-objective BCP, with every
# master column evaluated by the exact header of the library.
pybind11_add_module(_lera
    bridge/lera_module.cpp
    bridge/lera_bridge.cpp
)
target_include_directories(_lera PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/bridge
    ${CMAKE_CURRENT_SOURCE_DIR}/..
)
target_compile_options(_lera PRIVATE -ffp-contract=off)

# The BPC is built as position-independent code inside a Python module,
# so by default GCC must assume every external function can be interposed. It
# then refuses to inline even the trivial accessors of the piecewise-linear
# classes across translation units, and calls them through the PLT. Measured
# on Dabia2013 n=100 C104: about 15 % of an Exact pricing pass. Both settings
# below only change inlining and call binding. With -ffp-contract=off and no
# -march they cannot change any IEEE result or evaluation order, and the
# measured search work is identical.
option(KAYROS_LERA_IPO "Build the Lera BPC with -fno-semantic-interposition and link-time optimization" ON)
if(KAYROS_LERA_IPO)
    target_compile_options(lera PRIVATE -fno-semantic-interposition)
    target_compile_options(_lera PRIVATE -fno-semantic-interposition)
    include(CheckIPOSupported)
    check_ipo_supported(RESULT KAYROS_LERA_IPO_SUPPORTED OUTPUT KAYROS_LERA_IPO_MESSAGE)
    if(KAYROS_LERA_IPO_SUPPORTED)
        set_property(TARGET lera _lera PROPERTY INTERPROCEDURAL_OPTIMIZATION ON)
    else()
        message(STATUS "Lera BPC: link-time optimization unavailable (${KAYROS_LERA_IPO_MESSAGE})")
    endif()
endif()
target_link_libraries(_lera PRIVATE lera)

install(TARGETS _lera DESTINATION kayros)

# C++ unit tests of the vendored BPC (tests/cpp). None of them is part of the
# default build or of the wheels: build and run them on request with
#   cmake --build <build dir> --target kayros_cpp_tests
# which builds every test of the configured backend, then runs each one and
# fails on the first nonzero exit code. Each test is also a target of its own,
# kayros_test_<name>. They link the same lera library as _lera and change none
# of its properties.
set(KAYROS_CPP_TEST_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../../tests/cpp)
set(KAYROS_CPP_TESTS
    point_addition
    ordered_valuation
    label_correction
    label_correction_pricing
    partial_dominance
    jump_representation
    fifo_prefix
    exact_slopes
    exact_master
    node_loop
    lp_unresolved
)
if(LERA_LP_BACKEND STREQUAL "cplex")
    list(APPEND KAYROS_CPP_TESTS cplex_variable_domains)
endif()
set(KAYROS_CPP_TEST_RUNS)
foreach(name IN LISTS KAYROS_CPP_TESTS)
    add_executable(kayros_test_${name} EXCLUDE_FROM_ALL ${KAYROS_CPP_TEST_DIR}/test_${name}.cpp)
    target_compile_options(kayros_test_${name} PRIVATE -ffp-contract=off)
    target_link_libraries(kayros_test_${name} PRIVATE lera)
    list(APPEND KAYROS_CPP_TEST_RUNS COMMAND kayros_test_${name})
endforeach()
# The exact-master test also evaluates columns with the bridge helpers.
target_include_directories(kayros_test_exact_master PRIVATE
    ${CMAKE_CURRENT_SOURCE_DIR}/bridge
    ${CMAKE_CURRENT_SOURCE_DIR}/..
)
# The ordered-valuation test builds its variables with the solver-agnostic
# MatrixFormulation, which the CPLEX backend does not compile into lera.
if(LERA_LP_BACKEND STREQUAL "cplex")
    target_sources(kayros_test_ordered_valuation PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/goc/src/linear_programming/highs/matrix_formulation.cpp)
endif()
# Negative checks of the wiring to the ledger. Each mutant is a copy
# of bcp.cpp with 1 exit of the wiring broken, written at configure time so that
# bcp.cpp carries no switch, compiled into its own copy of test_node_loop.cpp.
# Its object defines every symbol of bcp.cpp, so the linker never takes bcp.cpp
# from lera. The test exits 0 only when the broken exit was reached and the run
# ends without claim.
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/main/src/bcp/bcp.cpp)
file(READ ${CMAKE_CURRENT_SOURCE_DIR}/main/src/bcp/bcp.cpp KAYROS_BCP_SOURCE)
function(kayros_wiring_mutant name from to)
    string(FIND "${KAYROS_BCP_SOURCE}" "${from}" first)
    string(FIND "${KAYROS_BCP_SOURCE}" "${from}" last REVERSE)
    if(first EQUAL -1 OR NOT first EQUAL last)
        message(FATAL_ERROR "wiring mutant ${name}: the text to replace must occur exactly once in bcp.cpp")
    endif()
    string(REPLACE "${from}" "${to}" mutated "${KAYROS_BCP_SOURCE}")
    set(source ${CMAKE_CURRENT_BINARY_DIR}/bcp_mutant_${name}.cpp)
    file(WRITE ${source} "${mutated}")
    add_executable(kayros_test_node_loop_mutant_${name} EXCLUDE_FROM_ALL ${KAYROS_CPP_TEST_DIR}/test_node_loop.cpp ${source})
    target_compile_definitions(kayros_test_node_loop_mutant_${name} PRIVATE KAYROS_WIRING_MUTANT_TEST KAYROS_WIRING_MUTANT_${name})
    target_compile_options(kayros_test_node_loop_mutant_${name} PRIVATE -ffp-contract=off)
    target_link_libraries(kayros_test_node_loop_mutant_${name} PRIVATE lera)
    set(KAYROS_CPP_TEST_RUNS ${KAYROS_CPP_TEST_RUNS} COMMAND kayros_test_node_loop_mutant_${name} PARENT_SCOPE)
    set(KAYROS_WIRING_MUTANTS ${KAYROS_WIRING_MUTANTS} ${name} PARENT_SCOPE)
endfunction()
# A node popped from the queue is deleted without the verdict of prune.
kayros_wiring_mutant(pop_skip_prune
    "const auto pr = ledger->prune(bbnode->ledger_id);\n\t\t\t\t\tif (pr.removed) { ++ledger_removed_by_prune; branch = false; }"
    "branch = false; if (false) {}")
# The right child of a branching is never solved.
kayros_wiring_mutant(drop_child "ProcessNode(new Node(c));" "if (&c == &children[0]) ProcessNode(new Node(c));")
# A node left open by the node loop is deleted as if closed. Under the lazy close
# the open exit that is reached is the node deferred without a pass (value below U).
kayros_wiring_mutant(open_as_removed
    "{ ++passes_avoided; return finish(Exit::Open, \"deferred\"); }"
    "{ ++passes_avoided; return finish(Exit::Removed, \"deferred\"); }")
# A popped node whose stored value reaches U is deleted without the close of the ledger.
kayros_wiring_mutant(pop_close_skipped
    "const Exit e = ExactLoop(bbnode, cg_log, true);"
    "const Exit e = Exit::Removed;")
# Every close of the ledger throws, the test of the path that catches an exception of a close. The search shipped in _lera has no way to make a close throw: this copy exists in the test build only.
kayros_wiring_mutant(close_throws
    "c = ledger->close(node->ledger_id, mult.cuts, mult.pi, mult.sigma,"
    "throw std::runtime_error(\"injected close exception\");\n\t\t\t\tc = ledger->close(node->ledger_id, mult.cuts, mult.pi, mult.sigma,")

add_custom_target(kayros_cpp_tests ${KAYROS_CPP_TEST_RUNS}
    COMMENT "Running the C++ unit tests of the exact component"
    VERBATIM)
foreach(name IN LISTS KAYROS_CPP_TESTS)
    add_dependencies(kayros_cpp_tests kayros_test_${name})
endforeach()
foreach(name IN LISTS KAYROS_WIRING_MUTANTS)
    add_dependencies(kayros_cpp_tests kayros_test_node_loop_mutant_${name})
endforeach()
