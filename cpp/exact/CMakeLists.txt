# Exact pricing pass of the Kayros exact layer. It depends only on the
# exact header of MAMUT-routing-lib (target MAMUTRouting::td_exact, GMP) and on
# the standard library. The search links kayros_exact (cpp/lera/CMakeLists.txt).
# Every target defined here is excluded from the default build, so the wheel
# builds only what the search links.
#
# Used from the top-level CMakeLists.txt, or alone:
#   cmake -S cpp/exact -B build-exact -DMAMUTRouting_DIR="$(python -m mamut_routing_lib.cmake)"
#   cmake --build build-exact --target kayros_exact_tests
# kayros_exact_tests builds and runs the gates (tests/cpp/test_exact_pricing.cpp)
# on the pass and the mutation check on mutated copies of the pass and of its curve operations, the
# tests of the ledger (tests/cpp/test_ledger.cpp), which run the verifier
# kayros_ledger_verify, and the mutation check on mutated copies of the ledger
# and of the predicate of the pass that the ledger reads (Instance::no_windows).
# Each test binary runs as its own build step, so the build tool runs them in
# parallel (cmake --build ... --target kayros_exact_tests -j N).
# A mutant runs only the blocks of the test that it declares, and stops at its first failed check. The blocks of a mutant are those that catch it when every block runs. Configure with -DKAYROS_EXACT_MUTANT_FULL_RUN=ON to run every block on every mutant without stopping, for example to find the blocks of a new mutant.
cmake_minimum_required(VERSION 3.26)
project(kayros_exact LANGUAGES CXX)

if(NOT TARGET MAMUTRouting::td_exact)
    find_package(MAMUTRouting CONFIG REQUIRED)
endif()

set(KAYROS_EXACT_DIR ${CMAKE_CURRENT_SOURCE_DIR})
set(KAYROS_EXACT_CPP_DIR ${CMAKE_CURRENT_SOURCE_DIR}/..)
set(KAYROS_EXACT_TEST_SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/../../tests/cpp/test_exact_pricing.cpp)
option(KAYROS_EXACT_MUTANT_FULL_RUN "Run every block of the tests on each mutant, without stopping at the first failed check" OFF)

function(kayros_exact_library name source)
    add_library(${name} STATIC EXCLUDE_FROM_ALL ${source} ${ARGN})
    target_include_directories(${name} PUBLIC ${KAYROS_EXACT_CPP_DIR})
    target_link_libraries(${name} PUBLIC MAMUTRouting::td_exact)
    target_compile_features(${name} PUBLIC cxx_std_17)
    target_compile_options(${name} PRIVATE -Wall -Wextra)
endfunction()

kayros_exact_library(kayros_exact ${KAYROS_EXACT_DIR}/exact_pricing.cpp ${KAYROS_EXACT_DIR}/curves.cpp ${KAYROS_EXACT_DIR}/ledger.cpp)

# The copy of the pass that the gates of the pass link (tests/cpp/test_exact_pricing.cpp): the same sources compiled with KAYROS_EXACT_TEST_HOOKS, which adds the hooks of the audit of the backward bound (Options::on_crossing and Options::on_backward_drop). kayros_exact, which the search and the verifier link, is compiled without it. The definition is PUBLIC, so every target that links a copy with the hooks sees the same Options.
kayros_exact_library(kayros_exact_hooks ${KAYROS_EXACT_DIR}/exact_pricing.cpp ${KAYROS_EXACT_DIR}/curves.cpp)
target_compile_definitions(kayros_exact_hooks PUBLIC KAYROS_EXACT_TEST_HOOKS)

# Command-line driver for gates and measurements on exported instances.
add_executable(kayros_exact_price EXCLUDE_FROM_ALL ${KAYROS_EXACT_DIR}/price_tool.cpp)
target_link_libraries(kayros_exact_price PRIVATE kayros_exact)

add_executable(kayros_exact_test EXCLUDE_FROM_ALL ${KAYROS_EXACT_TEST_SOURCE})
target_link_libraries(kayros_exact_test PRIVATE kayros_exact_hooks)
target_compile_options(kayros_exact_test PRIVATE -Wall -Wextra)

# Mutation check. Each mutant is a copy of
# exact_pricing.cpp with 1 piece of text replaced, written at configure time,
# so the trusted source carries no switch. Configuration fails when the text
# does not occur exactly once. The gates built on a mutant must report a wrong
# minimum (exit 0 of the test built with KAYROS_EXACT_MUTANT_TEST). The last
# argument lists the blocks of tests/cpp/test_exact_pricing.cpp that the mutant
# runs.
function(kayros_exact_mutant_test name blocks)
    add_executable(kayros_exact_mutant_test_${name} EXCLUDE_FROM_ALL ${KAYROS_EXACT_TEST_SOURCE})
    target_compile_definitions(kayros_exact_mutant_test_${name} PRIVATE KAYROS_EXACT_MUTANT_TEST)
    if(NOT KAYROS_EXACT_MUTANT_FULL_RUN)
        target_compile_definitions(kayros_exact_mutant_test_${name} PRIVATE KAYROS_EXACT_MUTANT_FAIL_FAST KAYROS_EXACT_MUTANT_BLOCKS="${blocks}")
    endif()
    target_link_libraries(kayros_exact_mutant_test_${name} PRIVATE kayros_exact_mutant_${name})
endfunction()
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${KAYROS_EXACT_DIR}/exact_pricing.cpp)
file(READ ${KAYROS_EXACT_DIR}/exact_pricing.cpp KAYROS_EXACT_SOURCE)
set(KAYROS_EXACT_TEST_RUNS kayros_exact_test)
function(kayros_exact_mutant name from to blocks)
    string(FIND "${KAYROS_EXACT_SOURCE}" "${from}" first)
    string(FIND "${KAYROS_EXACT_SOURCE}" "${from}" last REVERSE)
    if(first EQUAL -1 OR NOT first EQUAL last)
        message(FATAL_ERROR "mutant ${name}: the text to replace must occur exactly once in exact_pricing.cpp")
    endif()
    string(REPLACE "${from}" "${to}" mutated "${KAYROS_EXACT_SOURCE}")
    set(source ${CMAKE_CURRENT_BINARY_DIR}/mutant_${name}.cpp)
    file(WRITE ${source} "${mutated}")
    kayros_exact_library(kayros_exact_mutant_${name} ${source} ${KAYROS_EXACT_DIR}/curves.cpp)
    target_compile_definitions(kayros_exact_mutant_${name} PUBLIC KAYROS_EXACT_TEST_HOOKS)
    kayros_exact_mutant_test(${name} ${blocks})
    add_executable(kayros_exact_price_mutant_${name} EXCLUDE_FROM_ALL ${KAYROS_EXACT_DIR}/price_tool.cpp)
    target_link_libraries(kayros_exact_price_mutant_${name} PRIVATE kayros_exact_mutant_${name})
    set(KAYROS_EXACT_TEST_RUNS ${KAYROS_EXACT_TEST_RUNS} kayros_exact_mutant_test_${name} PARENT_SCOPE)
    set(KAYROS_EXACT_MUTANTS ${KAYROS_EXACT_MUTANTS} ${name} PARENT_SCOPE)
endfunction()
kayros_exact_mutant(cut_penalty "pen += w[c];" "{}" hand,random,bound_gate,split,join,backward_bound)
kayros_exact_mutant(set_inclusion "(M.U & ~L.U).any() || " "" hand,random,bound_gate,split,join,backward_bound)
kayros_exact_mutant(right_limit "if (k + 1 < bp.size() && G(bp[k], true) > eval(f, bp[k], true)) return false;" "" hand,split)
# Mutants of the completion bound. Each makes the bound larger than the least reduced cost of some completion. A mutant that only weakens the bound (always B1 for example) is sound, and no gate on the minimum can catch it.
kayros_exact_mutant(completion_bound "return base + b;" "return base;" hand,random,bound_gate,split,join,backward_bound)
kayros_exact_mutant(knapsack_term "if (l.U[x] || !(kval[x] > 0)) continue;" "continue;" hand,random,bound_gate,split,join,backward_bound)
kayros_exact_mutant(two_cycle_term "(pred != 0 && S1[e] == pred) ? B2[e] : B1[e]" "B2[e]" hand,random,bound_gate,split,join,backward_bound)
kayros_exact_mutant(depot_predecessor "(pred != 0 && S1[e] == pred)" "(S1[e] == pred)" hand,random,bound_gate,split,join,backward_bound)
kayros_exact_mutant(two_cycle_recursion "(S1[e] == v ? B2[e] : B1[e])" "(S1[e] != v ? B2[e] : B1[e])" hand,bound_gate,split,backward_bound)
# Mutants of the split pass, caught by the gates of the split pass on the minimum.
kayros_exact_mutant(join_disjointness "(F.V & Bl.V).any() || " "" split,join,backward_bound)
kayros_exact_mutant(join_bound_travel "const Q base = a + I.mt[u * N + v];" "const Q base = a + I.mt[u * N + v] + 1;" split,join,backward_bound)
kayros_exact_mutant(join_bound_cut_twice "min_duration(B[b].f) - B[b].p + B[b].cp, b}" "min_duration(B[b].f) - B[b].p + B[b].cp + B[b].cp, b}" split,join,backward_bound)
kayros_exact_mutant(crossing_vertex "if (!C.f.empty()) store_crossing(std::move(C));" "if (!C.f.empty() && C.v != 1) store_crossing(std::move(C));" split,join,backward_bound)
kayros_exact_mutant(backward_side "const Q lo = std::max(*T, I.low), hi = I.hend;" "const Q lo = I.low, hi = std::min(*T, I.hend);" split,join,backward_bound)
kayros_exact_mutant(backward_set_inclusion "M.q > L.q || (M.U & ~L.U).any()" "M.q > L.q" split,join,backward_bound)
# Mutants of the bound of the join, caught by the audit of the join (J in test_exact_pricing.cpp), which compares the pairs that the join keeps with those whose bound, as the header states it, is below 0. The first keeps the pairs whose bound is exactly 0 and is sound, so no check on a minimum can catch it.
kayros_exact_mutant(join_bound_strict "base + key >= 0" "base + key > 0" join)
kayros_exact_mutant(join_bound_threshold "base + key >= 0" "base + key >= Q(-1, 1024)" join)
kayros_exact_mutant(join_bound_crossing_sign "const Q a = min_duration(F.f) - F.p + F.cp;" "const Q a = min_duration(F.f) + F.p + F.cp;" split,join,backward_bound)
kayros_exact_mutant(join_bound_backward_sign "min_duration(B[b].f) - B[b].p + B[b].cp, b}" "min_duration(B[b].f) + B[b].p + B[b].cp, b}" split,join,backward_bound)
kayros_exact_mutant(join_bound_crossing_cut_twice "- F.p + F.cp;" "- F.p + F.cp + F.cp;" split,join,backward_bound)
# The cut multiplier of every cut that the crossing side has met once, which the joined route pays only when the backward side meets the cut again.
kayros_exact_mutant(join_bound_unpaid_cut "const Q a = min_duration(F.f) - F.p + F.cp;" "Q a = min_duration(F.f) - F.p + F.cp; for (std::size_t c = 0; c < cuts.size(); ++c) if (F.cnt[c] == 1) a += w[c];" split,join,backward_bound)
kayros_exact_mutant(join_bound_reverse_arc "const Q base = a + I.mt[u * N + v];" "const Q base = a + I.mt[v * N + u];" split,join,backward_bound)
kayros_exact_mutant(join_bound_next_arc "const Q base = a + I.mt[u * N + v];" "const Q base = a + I.mt[u * N + v % I.n + 1];" split,join,backward_bound)
# The largest travel over the knots of the arc in place of the least.
kayros_exact_mutant(join_bound_largest_travel "const Q base = a + I.mt[u * N + v];" "const Q base = a + [&] { const td::Arc &e = *I.a(u, v); td::Map d{{e.start(), e.start(), e.start()}, {e.end(), e.end(), e.end()}}; Q m = I.mt[u * N + v]; for (const auto &k : td::compose(d, e)) m = std::max({m, Q(k.at - k.x), Q(k.right - k.x)}); return m; }();" split,join,backward_bound)
# The backward labels of a successor scanned by decreasing key, so that the first pair whose bound reaches 0 stops the scan before pairs of lower bound.
kayros_exact_mutant(join_scan_order "return x.first < y.first || (x.first == y.first && x.second < y.second);" "return x.first > y.first || (x.first == y.first && x.second < y.second);" split,join,backward_bound)
# Mutants of the backward bound of the split pass, caught by the block of the backward bound on the minimum, and counted by its audit. Each makes the bound larger than some value that it must bound, or breaks the contract. A mutant that only weakens the bound (a cut penalty left out, a service time left out, a strict test for the drop) is sound, and no gate on the minimum can catch it.
kayros_exact_mutant(bb_sign "I.mt[x * N + v] + I.service[x] - pi[x] + (second ? G2[e] : G1[e])" "I.mt[x * N + v] + I.service[x] + pi[x] + (second ? G2[e] : G1[e])" backward_bound)
kayros_exact_mutant(bb_wrong_side "g = std::max(g, second ? G2[e] : G1[e]);" "g = std::max(g, B1[e]);" backward_bound)
kayros_exact_mutant(bb_cut_once "const Q key = min_duration(b.f) - b.p + b.cp;" "Q key = min_duration(b.f) - b.p + b.cp; for (std::size_t c = 0; c < cuts.size(); ++c) if (b.cnt[c] == 1) key += w[c];" backward_bound)
kayros_exact_mutant(bb_exact_fit "if (x != 0 && d <= r) {" "if (x != 0 && d < r) {" backward_bound)
kayros_exact_mutant(bb_depot_source "if (L[fid].alive) sources.push_back(" "if (L[fid].alive && u != 0) sources.push_back(" backward_bound)
kayros_exact_mutant(bb_end_depot "const bool second = succ != 0 && P1[e] == succ;" "const bool second = P1[e] == succ;" backward_bound)
kayros_exact_mutant(bb_two_cycle_term "const bool second = succ != 0 && P1[e] == succ;" "const bool second = true;" backward_bound)
kayros_exact_mutant(bb_two_cycle_recursion "const bool second = P1[e] == v;" "const bool second = P1[e] != v;" backward_bound)
kayros_exact_mutant(bb_source_load "if (have[e - 1] && (!have[e] || src[e - 1] < src[e])) src[e] = src[e - 1], have[e] = 1;" "{}" backward_bound)
kayros_exact_mutant(bb_travel "c = Q(src[x * (R + 1) + r] + I.mt[x * N + v]);" "c = Q(src[x * (R + 1) + r] + I.mt[x * N + v] + 1);" backward_bound)
kayros_exact_mutant(bb_knapsack_items "if (b.U[x] || !(kback[x] > 0)) continue;" "continue;" backward_bound)
kayros_exact_mutant(bb_knapsack_side "kback[x] = pi[x] - I.service[x] - out[x];" "kback[x] = kval[x];" backward_bound)
kayros_exact_mutant(bb_knapsack_multiplier "Q g = *ksource - gain - lambda * integer(rem);" "Q g = *ksource - gain;" backward_bound)
kayros_exact_mutant(bb_knapsack_zero_demand "if (I.dem[x] == 0) gain += kback[x];" "if (I.dem[x] == 0) continue;" backward_bound)
kayros_exact_mutant(bb_knapsack_longest "if (allowed(u, y) && (!has_out[u] || I.mt[u * N + y] < out[u])) out[u]" "if (allowed(u, y) && (!has_out[u] || I.mt[u * N + y] > out[u])) out[u]" backward_bound)
kayros_exact_mutant(bb_knapsack_source "if (has_out[s.u] && (!ksource || s.a + out[s.u] < *ksource)) ksource" "if (has_out[s.u] && (!ksource || s.a + out[s.u] > *ksource)) ksource" backward_bound)
kayros_exact_mutant(bb_threshold "if (!lb || *lb >= 0) {" "if (!lb || *lb >= -1) {" backward_bound)
kayros_exact_mutant(bb_contract " || P.res.counters.bw_pruned > 0" "" backward_bound)

# Mutants of the curve operations (curves.cpp), linked with the unmutated pass. The test built on a mutant exits 0 when a check of the curve operations against brute-force evaluation fails or a minimum differs.
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${KAYROS_EXACT_DIR}/curves.cpp)
file(READ ${KAYROS_EXACT_DIR}/curves.cpp KAYROS_CURVES_SOURCE)
function(kayros_curves_mutant name from to blocks)
    string(FIND "${KAYROS_CURVES_SOURCE}" "${from}" first)
    string(FIND "${KAYROS_CURVES_SOURCE}" "${from}" last REVERSE)
    if(first EQUAL -1 OR NOT first EQUAL last)
        message(FATAL_ERROR "curves mutant ${name}: the text to replace must occur exactly once in curves.cpp")
    endif()
    string(REPLACE "${from}" "${to}" mutated "${KAYROS_CURVES_SOURCE}")
    set(source ${CMAKE_CURRENT_BINARY_DIR}/curves_mutant_${name}.cpp)
    file(WRITE ${source} "${mutated}")
    kayros_exact_library(kayros_exact_mutant_${name} ${KAYROS_EXACT_DIR}/exact_pricing.cpp ${source})
    target_compile_definitions(kayros_exact_mutant_${name} PUBLIC KAYROS_EXACT_TEST_HOOKS)
    kayros_exact_mutant_test(${name} ${blocks})
    set(KAYROS_EXACT_TEST_RUNS ${KAYROS_EXACT_TEST_RUNS} kayros_exact_mutant_test_${name} PARENT_SCOPE)
    set(KAYROS_EXACT_MUTANTS ${KAYROS_EXACT_MUTANTS} ${name} PARENT_SCOPE)
endfunction()
kayros_curves_mutant(backward_right_limit "if (k + 1 < bp.size() && eval(M, bp[k], true) + c > eval(L, bp[k], true)) return false;" "" curves)
# The special case of a 1-point outer map that keeps the earliest departure of a plateau, where the latest is needed.
kayros_curves_mutant(compose_single_point "    MapArc arc(outer);" "    if (outer.size() == 1) {\n        Map r;\n        for (auto &k : inner) if (k.at == outer.front().x) r.push_back({k.x, outer.front().at, outer.front().at});\n        if (r.size() > 1) r.resize(1);\n        return r;\n    }\n    MapArc arc(outer);" curves)

# Verifier of a ledger record. It links kayros_exact only, whose
# only dependency is MAMUTRouting::td_exact (the header and GMP). This directory
# configures on its own without cpp/lera or an LP backend, so the verifier cannot
# reach them. The checks below fail the configuration if a link is added.
add_executable(kayros_ledger_verify EXCLUDE_FROM_ALL ${KAYROS_EXACT_DIR}/ledger_verify.cpp)
target_link_libraries(kayros_ledger_verify PRIVATE kayros_exact)
target_compile_options(kayros_ledger_verify PRIVATE -Wall -Wextra)
get_target_property(KAYROS_VERIFY_LINKS kayros_ledger_verify LINK_LIBRARIES)
get_target_property(KAYROS_EXACT_LINKS kayros_exact LINK_LIBRARIES)
if(NOT KAYROS_VERIFY_LINKS STREQUAL "kayros_exact" OR NOT KAYROS_EXACT_LINKS STREQUAL "MAMUTRouting::td_exact")
    message(FATAL_ERROR "kayros_ledger_verify must link kayros_exact only, and kayros_exact MAMUTRouting::td_exact only")
endif()

# Tests of the ledger, and the mutation check of the ledger in the same style as
# that of the pass. Each mutant is a copy of ledger.cpp with 1 piece of text
# replaced, linked with the unmutated pass. The test built with
# KAYROS_LEDGER_MUTANT_TEST exits 0 only when some check fails on the mutant.
set(KAYROS_LEDGER_TEST_SOURCE ${CMAKE_CURRENT_SOURCE_DIR}/../../tests/cpp/test_ledger.cpp)
# The test runs the verifier built on the same library, so that a mutant of the
# replay code is exercised by the tampered records.
function(kayros_ledger_test name library verifier)
    add_executable(${name} EXCLUDE_FROM_ALL ${KAYROS_LEDGER_TEST_SOURCE})
    target_link_libraries(${name} PRIVATE ${library})
    target_compile_options(${name} PRIVATE -Wall -Wextra)
    target_compile_definitions(${name} PRIVATE
        KAYROS_LEDGER_VERIFY_PATH="$<TARGET_FILE:${verifier}>"
        KAYROS_LEDGER_TMP="${CMAKE_CURRENT_BINARY_DIR}/${name}" ${ARGN})
    add_dependencies(${name} ${verifier})
endfunction()
kayros_ledger_test(kayros_ledger_test kayros_exact kayros_ledger_verify)
set(KAYROS_EXACT_TEST_RUNS ${KAYROS_EXACT_TEST_RUNS} kayros_ledger_test)

# The last argument of a ledger mutant lists the groups of tests/cpp/test_ledger.cpp that it runs.
function(kayros_ledger_mutant_test name groups)
    if(KAYROS_EXACT_MUTANT_FULL_RUN)
        kayros_ledger_test(kayros_ledger_mutant_test_${name} kayros_ledger_mutant_${name} kayros_ledger_verify_mutant_${name}
            KAYROS_LEDGER_MUTANT_TEST)
    else()
        kayros_ledger_test(kayros_ledger_mutant_test_${name} kayros_ledger_mutant_${name} kayros_ledger_verify_mutant_${name}
            KAYROS_LEDGER_MUTANT_TEST KAYROS_LEDGER_MUTANT_FAIL_FAST KAYROS_LEDGER_MUTANT_GROUPS="${groups}")
    endif()
endfunction()
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${KAYROS_EXACT_DIR}/ledger.cpp)
file(READ ${KAYROS_EXACT_DIR}/ledger.cpp KAYROS_LEDGER_SOURCE)
function(kayros_ledger_mutant name from to groups)
    string(FIND "${KAYROS_LEDGER_SOURCE}" "${from}" first)
    string(FIND "${KAYROS_LEDGER_SOURCE}" "${from}" last REVERSE)
    if(first EQUAL -1 OR NOT first EQUAL last)
        message(FATAL_ERROR "ledger mutant ${name}: the text to replace must occur exactly once in ledger.cpp")
    endif()
    string(REPLACE "${from}" "${to}" mutated "${KAYROS_LEDGER_SOURCE}")
    set(source ${CMAKE_CURRENT_BINARY_DIR}/ledger_mutant_${name}.cpp)
    file(WRITE ${source} "${mutated}")
    kayros_exact_library(kayros_ledger_mutant_${name} ${KAYROS_EXACT_DIR}/exact_pricing.cpp ${KAYROS_EXACT_DIR}/curves.cpp ${source})
    add_executable(kayros_ledger_verify_mutant_${name} EXCLUDE_FROM_ALL ${KAYROS_EXACT_DIR}/ledger_verify.cpp)
    target_link_libraries(kayros_ledger_verify_mutant_${name} PRIVATE kayros_ledger_mutant_${name})
    kayros_ledger_mutant_test(${name} ${groups})
    set(KAYROS_EXACT_TEST_RUNS ${KAYROS_EXACT_TEST_RUNS} kayros_ledger_mutant_test_${name} PARENT_SCOPE)
    set(KAYROS_LEDGER_MUTANTS ${KAYROS_LEDGER_MUTANTS} ${name} PARENT_SCOPE)
endfunction()
kayros_ledger_mutant(kappa_one "const Q kappa(fleet_ ? std::min(n, *fleet_) : n);" "const Q kappa(1);" hand,bound)
kayros_ledger_mutant(bound_minus_one "return L >= *U_;" "return L > *U_ - 1;" hand,e2e,split,rule)
kayros_ledger_mutant(bound_always "return L >= *U_;" "return true;" hand,bound,e2e,split,rule)
kayros_ledger_mutant(right_no_depot "for (int k = 0; k <= n; ++k) {" "for (int k = 1; k <= n; ++k) {" hand,e2e,split,rule)
kayros_ledger_mutant(sigma_sign "if (s > 0) return c.reason = \"positive cut multiplier\", c;" "{}" hand,record)
kayros_ledger_mutant(no_partition "if (visits[v] != 1) return" "if (false) return" hand)
kayros_ledger_mutant(prune_always "if (!reaches(*it->second.best->bound)) return p.reason = \"stored bound below U\", p;" "" hand,record)
kayros_ledger_mutant(fleet_below_one "if (fleet_ && *fleet_ < 1) throw std::invalid_argument(\"fleet limit below 1\");" "" hand)
kayros_ledger_mutant(no_capacity "if (instance_.dem[v] > instance_.cap - load) return" "if (false) return" hand)
kayros_ledger_mutant(pi_zero "if (sgn(cert.pi[0]) != 0) return" "if (false) return" hand)
kayros_ledger_mutant(no_strict "if (U_ && !(cost < *U_)) return" "if (U_ && cost > *U_) return" hand)
kayros_ledger_mutant(no_fleet_check "if (fleet_ && routes.size() > static_cast<std::size_t>(*fleet_)) return" "if (false) return" hand)
kayros_ledger_mutant(no_depot_in_route "if (v < 1 || v > n) return o.reason = \"route vertex not a customer\", o;" "if (v < 0 || v > n) return o.reason = \"route vertex not a customer\", o;" hand)
kayros_ledger_mutant(replay_no_bound_check "if (r.delta != c.delta || r.bound != c.bound) return" "if (false) return" record,split)
kayros_ledger_mutant(split_ignored "options.split = cert.split;" "" split,rule)
kayros_ledger_mutant(replay_no_U_check "if (!ledger.U() || *ledger.U() != op.U) return" "if (!ledger.U()) return" record)
# Mutants of the rule of the backward bound (Ledger::backward_bound), caught by the block RULE of the ledger test: the option never set, and always set.
kayros_ledger_mutant(backward_bound_ignored "options.backward_bound = backward_bound();" "" rule)
kayros_ledger_mutant(backward_bound_always "return instance_.no_windows ? 2 : 0;" "return 2;" rule)

# Mutants of the predicate Instance::no_windows in exact_pricing.cpp, linked with the unmutated ledger and caught by the same block. The test of the pass cannot catch them, since the pass reads the predicate only through the option that the ledger sets.
function(kayros_ledger_pass_mutant name from to groups)
    string(FIND "${KAYROS_EXACT_SOURCE}" "${from}" first)
    string(FIND "${KAYROS_EXACT_SOURCE}" "${from}" last REVERSE)
    if(first EQUAL -1 OR NOT first EQUAL last)
        message(FATAL_ERROR "ledger pass mutant ${name}: the text to replace must occur exactly once in exact_pricing.cpp")
    endif()
    string(REPLACE "${from}" "${to}" mutated "${KAYROS_EXACT_SOURCE}")
    set(source ${CMAKE_CURRENT_BINARY_DIR}/ledger_pass_mutant_${name}.cpp)
    file(WRITE ${source} "${mutated}")
    kayros_exact_library(kayros_ledger_mutant_${name} ${source} ${KAYROS_EXACT_DIR}/curves.cpp ${KAYROS_EXACT_DIR}/ledger.cpp)
    add_executable(kayros_ledger_verify_mutant_${name} EXCLUDE_FROM_ALL ${KAYROS_EXACT_DIR}/ledger_verify.cpp)
    target_link_libraries(kayros_ledger_verify_mutant_${name} PRIVATE kayros_ledger_mutant_${name})
    kayros_ledger_mutant_test(${name} ${groups})
    set(KAYROS_EXACT_TEST_RUNS ${KAYROS_EXACT_TEST_RUNS} kayros_ledger_mutant_test_${name} PARENT_SCOPE)
    set(KAYROS_LEDGER_MUTANTS ${KAYROS_LEDGER_MUTANTS} ${name} PARENT_SCOPE)
endfunction()
# Each mutant either ignores a constraint that restricts time (caught by a variant tighter by 1 binary64 step, bound off) or counts as a restriction a window or close that spans the horizon (caught by a variant over the horizon, bound on).
kayros_ledger_pass_mutant(no_windows_ignores_windows "if (has_win[v] && (" "if (false && (" rule)
kayros_ledger_pass_mutant(no_windows_ignores_opening "td::exact(customers[v - 1].window->first) > domain.start() || " "" rule)
kayros_ledger_pass_mutant(no_windows_ignores_closing " || win_close[v] < hend)) no_windows = false;" ")) no_windows = false;" rule)
kayros_ledger_pass_mutant(no_windows_ignores_depot_close "(!close || *close >= hend)" "true" rule)
kayros_ledger_pass_mutant(no_windows_ignores_departure "low <= domain.start() && high >= hend && " "" rule)
kayros_ledger_pass_mutant(no_windows_any_window "has_win[v] && (td::exact(customers[v - 1].window->first) > domain.start() || win_close[v] < hend)" "has_win[v]" rule)
kayros_ledger_pass_mutant(no_windows_closing_at_end "win_close[v] < hend" "win_close[v] <= hend" rule)
kayros_ledger_pass_mutant(no_windows_any_depot_close "(!close || *close >= hend)" "!close" rule)

# 1 build step per test binary. Its output is symbolic (never written), so the step runs at every build of the target.
set(KAYROS_EXACT_TEST_STEPS)
foreach(test IN LISTS KAYROS_EXACT_TEST_RUNS)
    set(step ${CMAKE_CURRENT_BINARY_DIR}/run_${test})
    add_custom_command(OUTPUT ${step} COMMAND ${test} DEPENDS ${test} COMMENT "Running ${test}" VERBATIM)
    set_source_files_properties(${step} PROPERTIES SYMBOLIC TRUE)
    list(APPEND KAYROS_EXACT_TEST_STEPS ${step})
endforeach()
add_custom_target(kayros_exact_tests DEPENDS ${KAYROS_EXACT_TEST_STEPS}
    COMMENT "Ran the gates of the exact pricing pass, the tests of the ledger and the mutation checks")
