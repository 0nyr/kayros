// Exact pricing pass of the Kayros exact layer: the dominance rule of labels
// (Claim 7), the test of unreachable customers (Claim 8) and the exact minimum
// reduced cost of a node (Claim 9). Forward labeling over elementary routes in GMP rationals, on
// the curves of the exact header of MAMUT-routing-lib (td_exact.hpp), with
// full dominance on whole labels. No binary64 value takes part in a decision.
//
// The claims cited by number in the comments of the exact layer (Claim 1 to Claim 11) are those of its soundness argument. That argument (claims and proofs) and the tests made for it were written and checked internally and are not part of this repository. Each comment says in words what it relies on. The tests in tests/cpp check this code.
//
// With dominance on, a label is dropped when it is created, before any dominance test and before it is stored, if a lower bound of the reduced cost of every completion of the label to the end depot is at least 0 (completion bound).
//
// Write m for the exact minimum reduced cost over all feasible routes that respect the capacity and use no forbidden arc. When the pass ends with status finished and dropped no label, min_rc is m, or none when there is no such route. When it dropped a label, min_rc is m if m is negative, and 0 otherwise (also when there is no such route), so max(0, -min_rc) is exact in both cases. Every negative route returned is genuine, with its exact reduced cost. For every feasible route r of negative reduced cost, the pass completes a route of reduced cost at most that of r, and best_route attains m when m is negative. The set of negative routes returned can differ from that of a pass without dropping, and the list keeps the first negative_cap of them, as before. When a limit stops the pass, the status is unresolved and no minimum is returned. The negative routes found so far are still returned with their exact reduced costs, since each of them is a genuine route.
//
// Demands and the capacity must be nonnegative (the Instance refuses them otherwise), since the completion bound counts loads as a knapsack. The Instance also refuses a demand above LLONG_MAX - capacity, so that a load plus a demand cannot overflow.
//
// Split pass (Options.split set to a rational T). The forward half is the pass above, except that each new label is split after its completion bound: the departures whose ready time is at most T stay in the label, which is stored, dominated and extended as above, and the departures whose ready time is at least T form a crossing label, which is completed to the end depot and never extended. Crossing labels are dominated among themselves only, by the rule of the forward pass. The depot label is split the same way. The backward half builds labels from the end depot. A backward label at a customer v holds a sequence of customers that starts at v and ends at the end depot, and the map from the arrival time at v, from max(T, departure lower bound) to the horizon end, to the arrival time at the end depot. Backward labels are dominated among themselves, and dropped by a bound only when Options.backward_bound is set, which the ledger does on an instance without time windows, i.e. when Instance::no_windows holds (last paragraph). The join pairs each crossing label at u with the backward labels at each successor v of u. A pair is skipped when the 2 sides share a customer or exceed the capacity together. With dominance on, the backward labels at v are scanned by increasing min_duration - p + cp, and the scan stops at the first pair whose lower bound (that value plus the same value of the crossing label plus the least travel time of the arc (u, v)) is at least 0. The contract above holds for the split pass for every rational T, with "dropped" meaning a label dropped by the completion bound or a scan stopped by the bound of the join. Every computation of the split pass is the cost of a feasible route on a part of its departures, so the same route can be found several times, at a reduced cost at least its own. The negative routes returned are distinct, each with its exact reduced cost. They are the first negative_cap distinct routes found, and once the list is full, negative_count counts the further computations of negative value, so it is an upper bound of the number of distinct negative routes. on_route sees each computation, so that the least duration it receives for a route is the duration of that route when dominance is off. Without Options.split, the pass is the forward pass alone and its results are those of the pass without the split.
//
// Backward bound of the split pass (Options.backward_bound 1 or 2, with dominance on). A backward label is dropped when it is created, before any dominance test and before it is stored, if a lower bound of every value that the join can compute with it, or with a backward label that extends it, is at least 0, or if no such value exists. Value 1 takes the bound over the routes from the start depot, which holds whatever the forward half stored. Value 2 takes it over the crossing labels that are alive at the end of the forward half, which holds because the forward half ends before the backward half starts. The contract above holds, with "dropped" also meaning a backward label dropped by this bound. With value 0, the default, no backward label is dropped by a bound. Ledger::close sets value 2 when Instance::no_windows holds and 0 otherwise (Ledger::backward_bound, ledger.h), so the search and the verifier run every split pass with the same value, which the record does not store. That rule only chooses where the bound runs, for speed. The bound is sound with or without time windows.
#pragma once

#include "exact/curves.h"

#include <mamut_routing_lib/td_exact.hpp>

#include <array>
#include <bitset>
#include <cstddef>
#include <functional>
#include <optional>
#include <utility>
#include <vector>

namespace kayros::exact {

namespace td = mamut_routing::td_exact;
using td::Map;
using td::Q;

constexpr int max_customers = 255;
using Bits = std::bitset<max_customers + 1>;

struct CustomerInput {
    td::WindowInput window;  // (opens, closes) or none
    double service = 0;
    long long demand = 0;
};

// One ATF of the profile, as binary64 knots. Vertex 0 is the start depot as a
// tail and the end depot as a head.
struct ArcInput {
    int from = 0, to = 0;
    std::vector<double> xs, ys;
};

// The instance as the library checker reads it. lo and hi bound the depot
// departure, close is the depot close applied to the return.
struct Instance {
    int n = 0;
    long long cap = 0;
    Q low, high;                                    // initial curve: max(lo, horizon start), min(hi, horizon end)
    std::optional<Q> close;
    Q hend;                                         // common horizon end of the ATFs
    std::vector<long long> dem;                     // 0..n
    std::vector<std::optional<td::Customer>> cust;  // 1..n
    std::vector<bool> has_win;
    std::vector<Q> win_close, service;              // 1..n
    std::vector<std::optional<td::Arc>> arc;        // (n+1)^2, index i*(n+1)+j, j = 0 is the end depot
    std::vector<bool> reach;                        // (n+1)^2, a path from v to w exists
    std::vector<Q> dmin;                            // (n+1)^2, lower bound d(v, w) of the test of unreachable customers (Claim 8) where reach holds
    std::vector<Q> mt;                              // (n+1)^2, least arrival - departure over the knots of the arc, 0 without arc
    // True iff, with [start, end] the horizon of the ATFs, every customer has no window or a window that opens at or before start and closes at or after end, the depot has no close or a close at or after end, and the depot departure interval [low, high] covers the horizon. This is a speed rule: it decides where the ledger runs the backward bound, which pays on instances without time windows. It does not state that the instance is unconstrained in time. An arrival at the end depot can come after end, so a depot close equal to end can still cut arrivals, and the bound is then on. The soundness of the bound does not depend on this rule: the bound is valid with any windows and depot close. The comparisons are exact, on the values that the pass uses (td::exact of the binary64 inputs, no window is clipped), with no tolerance. A pure function of the constructor inputs, computed once. The ledger reads it to set Options.backward_bound (ledger.h).
    bool no_windows = false;

    // customers[k] is customer k+1. Throws std::invalid_argument on input the profile refuses (non-FIFO knots, inverted window), on unequal horizons, on a negative demand or capacity and on a demand above LLONG_MAX - capacity.
    Instance(long long capacity, double lo, double hi, std::optional<double> depot_close,
             const std::vector<CustomerInput> &customers, const std::vector<ArcInput> &arcs);

    const td::Arc *a(int i, int j) const {
        const auto &x = arc[i * (n + 1) + j];
        return x ? &*x : nullptr;
    }
};

// Multipliers and arcs of one node. pi[0] is unused. A cut is a triple of
// distinct customers with multiplier sigma <= 0.
struct Duals {
    std::vector<Q> pi;
    std::vector<std::array<int, 3>> cuts;
    std::vector<Q> sigma;
    std::vector<std::pair<int, int>> forbidden;  // tail 0 = start depot, head 0 = end depot
};

struct Options {
    // false gives the exhaustive enumeration used as the test oracle.
    bool dominance = true;
    long long label_limit = 0;  // 0: none
    double time_limit = 0;      // seconds, 0: none
    // Bytes of resident memory of the whole process (/proc/self/statm), 0: none.
    // Read where the time limit is read. Like the other limits it can only stop
    // the pass, which then returns no minimum, so it never changes a minimum.
    long long memory_limit = 0;
    std::size_t negative_cap = 10000;
    // Called on every completed route: customers, exact duration, exact reduced cost. In the split pass, on every computation, with the duration and the reduced cost on the part of the departures that it covers.
    std::function<void(const std::vector<int> &, const Q &, const Q &)> on_route;
    // The split time T of the split pass, any rational. None gives the forward pass.
    std::optional<Q> split;
    // Backward bound of the split pass, read only with dominance on: 0 none, 1 over the routes from the start depot, 2 over the crossing labels alive at the end of the forward half. Any other value is refused.
    int backward_bound = 0;
#ifdef KAYROS_EXACT_TEST_HOOKS
    // Hooks for the tests of the backward bound, compiled only in the copies of the pass that the tests build (KAYROS_EXACT_TEST_HOOKS, cpp/exact/CMakeLists.txt). The pass that the search and the verifier link has neither the members nor their calls. on_crossing receives the path of each crossing label that is alive at the end of the forward half, empty for the depot label, before the backward half creates a label. on_backward_drop receives the customers of each backward label dropped by the bound, in route order.
    std::function<void(const std::vector<int> &)> on_crossing, on_backward_drop;
#endif
};

struct Counters {
    long long created = 0, dominated = 0, extended = 0, completed = 0, dom_tests = 0, dom_scans = 0, empty = 0;
    long long shadow_rejections = 0;  // dominance tests rejected by the binary64 shadow
    long long pruned = 0;             // labels dropped by the completion bound, counted in created
    std::size_t max_knots = 0;
    // Split pass only: crossing labels created, backward labels created and dominated, pairs of the join examined (each pair read in a scan, the one that stops it included), and scans of the join stopped by its bound.
    long long crossing = 0, bw_created = 0, bw_dominated = 0, join_pairs = 0, join_pruned = 0;
    long long bw_pruned = 0;  // backward labels dropped by the backward bound, counted in bw_created
};

enum class Status { finished, unresolved };

// The limit that stopped the pass, none when it finished.
enum class Stop { none, label_limit, time_limit, memory_limit };

// The part of the pass that was running when a limit stopped it, none when it finished. The forward pass has the forward half only.
enum class Phase { none, forward, backward, join };

struct Result {
    Status status = Status::finished;
    Stop stop = Stop::none;   // set exactly when status is unresolved
    Phase phase = Phase::none;  // set exactly when status is unresolved
    // When unresolved, the number of customers of the labels being created at the stop, in the half given by phase. During the join it is the last level of the backward half. 0 when finished.
    int level = 0;
    std::optional<Q> min_rc;  // set only when finished and some route exists
    std::vector<int> best_route;
    long long negative_count = 0;
    std::vector<std::pair<std::vector<int>, Q>> negatives;  // the first negative_cap ones
    Counters counters;
    double seconds = 0;
};

Result price(const Instance &instance, const Duals &duals, const Options &options = {});

// Resident set size of the process in bytes, 0 when /proc/self/statm cannot be
// read (then the memory limit never stops the pass).
long long resident_bytes();

// Building blocks, exposed for the tests.

// Initial curve and one leg, in the order of td::arrival_curve. w = 0 is the return to the depot.
Map initial_curve(const Instance &I);
bool extend_curve(const Instance &I, Map &f, int v, int w);
Q min_duration(const Map &f);
// Exact duration of the route 0, customers..., 0 with the leg code, or none when infeasible.
std::optional<Q> path_duration(const Instance &I, const std::vector<int> &customers);

// Condition (c) of the dominance rule (Claim 7), in the form the soundness argument proves: y = x + delta <= last x of g and
// g(max(y, first x of g)) <= f(x) for every x of the domain of f. f is the curve
// of the dominated label L, g that of the dominator M. scans counts merge scans.
bool curve_dominated(const Map &f, const Map &g, const Q &delta, long long *scans = nullptr);

// The binary64 shadow test on the same arguments. It may only reject: when it
// returns true, curve_dominated(f, g, delta) returns false.
bool shadow_rejects(const Map &f, const Map &g, const Q &delta);

}  // namespace kayros::exact
