// Ledger of the Kayros exact layer.
// It is the only object that may declare a run optimal. It holds the instance of
// the exact pass, the incumbent, the open nodes of the search tree and the record
// of the operations that changed its state. Every number it decides on is a GMP
// rational. The only binary64 values it reads are the instance inputs, which the
// profile defines as binary64, and the optional time and memory limits of close,
// which can only make the pass unresolved and the close refused.
//
// The claims cited by number in the comments of the exact layer (Claim 1 to Claim 11) are those of its soundness argument. That argument (claims and proofs) and the tests made for it were written and checked internally and are not part of this repository. Each comment says in words what it relies on. The tests in tests/cpp check this code.
// Claim 1: the bound L of a node computed from the multipliers and Delta of a close is at most the cost of every solution of the node. Claim 2: the 2 children of a branching on an arc together hold every solution of the node. Claim 3: when no node is open, an incumbent of exact cost U is optimal. Claim 9: the exact pass gives the exact Delta of the node.
//
// Operations. Each either succeeds or changes nothing, and a refused operation is
// never recorded.
// - offer(routes) evaluates the routes exactly and makes them the incumbent when
//   they form a solution of exact cost below U. Claim 3 needs U to be the exact
//   cost of a solution.
// - branch(node, i, j) replaces the node by its 2 children of Claim 2.
// - close(node, cuts, pi, sigma, limits, split) runs the exact pass (Claim 9) and computes the
//   bound of Claim 1. The node is removed iff it has no feasible route or L >= U.
//   With a split time T, the pass is the split pass at T (exact_pricing.h), whose
//   Delta is the same for every T. Any rational T is accepted.
//   The split pass runs with Options.backward_bound = backward_bound(), which is 2 on an instance without time windows and 0 otherwise. An instance counts as without time windows when every window, the depot close and the departure bounds span the horizon of the ATFs (Instance::no_windows, exact_pricing.h). This is a speed rule that decides where the bound runs, not a statement that the instance is unconstrained in time: a depot close equal to the horizon end can still cut arrivals at the end depot, and the bound is then on. The soundness of the bound does not depend on the rule. The value is a function of the instance alone, fixed by the header of the record, so the search and the replay use the same value without any record field, caller option or environment variable. Delta does not depend on it (exact_pricing.h). At a node without any feasible route, the pass returns no minimum or 0 depending on whether it dropped a label, so a split close recorded with "delta none" by a build that ran the split pass without the bound can replay with Delta 0 on an instance without time windows, and the replay then refuses it.
// - prune(node) removes the node iff the largest bound stored by an earlier close
//   is at least the current U. Claim 1 does not depend on U.
// certified() is Claim 3, true iff no node is open and an incumbent exists.
//
// A node is named by an integer handed out by the ledger, root 0, the children of
// a branching get the next 2 unused integers (left first). An id is never reused,
// so a removed or never issued id is refused.
//
// The record holds 1 line per accepted offer and branch, and 1 close line per node removed
// by close or prune. write() serialises it with a header that rebuilds the
// instance, and replay() rebuilds a new ledger from such a file and replays it
// (program ledger_verify).
//
// A close made with the split pass ends its line with the 2 tokens "split T", T the split time as an exact rational in the form of the other rationals of the record. The replay runs the split pass at that T. A close line without them replays with the forward pass, as every record written before the split pass existed. Nothing else of the record depends on the pass.
#pragma once

#include "exact/exact_pricing.h"

#include <array>
#include <cstddef>
#include <iosfwd>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace kayros::exact {

// The MAMUT profile that defines how the ledger reads its instance: binary64 inputs taken as exact rationals, routes timed by the exact header of MAMUT-routing-lib. kayros_ledger_verify prints it, and the search reports it next to Ledger::backward_bound (cpp/lera/bridge/lera_bridge.cpp). The only copy of the name in the C++ code.
inline constexpr const char *profile = "td-binary64-exact-v1";

// The constructor inputs of Instance, kept to write the header of the record.
struct InstanceData {
    long long capacity = 0;
    double lo = 0, hi = 0;
    std::optional<double> depot_close;
    std::vector<CustomerInput> customers;  // customers[k] is customer k+1
    std::vector<ArcInput> arcs;
};

// Branching decision on the arc (i, j) between 2 customers. right = the arc is used.
struct Decision {
    int i = 0, j = 0;
    bool right = false;
};

// The multipliers of a close and the bound they gave. delta and bound are absent
// when the pass found no feasible route at the node.
struct Certificate {
    std::vector<std::array<int, 3>> cuts;
    std::vector<Q> pi;     // n+1 entries, pi[0] = 0
    std::vector<Q> sigma;  // 1 per cut, each <= 0
    std::optional<Q> delta, bound;
    std::optional<Q> split;  // split time of the pass, none for the forward pass
};

// One line of the record.
struct Operation {
    enum class Kind { offer, branch, close } kind = Kind::offer;
    std::vector<std::vector<int>> routes;  // offer
    Q cost;                                // offer, exact cost of the routes (informative)
    int node = 0;                          // branch, close
    int i = 0, j = 0;                      // branch
    int left = 0, right = 0;               // branch, ids of the children (informative)
    Certificate certificate;               // close, delta and bound informative
    Q U;                                   // close, incumbent cost used (informative)
};

struct OfferOutcome {
    bool accepted = false;
    std::string reason;
    std::optional<Q> cost;  // set when the routes form a solution
};

struct BranchOutcome {
    bool accepted = false;
    std::string reason;
    int left = -1, right = -1;
};

struct CloseOutcome {
    bool removed = false;
    std::string reason;
    std::optional<Q> delta, bound;  // set when the pass finished with a minimum (a feasible route exists, or the pass dropped a label)
    long long negative_count = 0;
    std::vector<std::pair<std::vector<int>, Q>> negatives;  // routes of exactly negative reduced cost
    Stop stop = Stop::none;  // the limit that stopped the pass, set iff reason is "exact pass unresolved"
    Phase phase = Phase::none;  // Result.phase of the pass
    int level = 0;           // Result.level of the pass
    Counters counters;       // of the pass, for the logs
};

struct PruneOutcome {
    bool removed = false;
    std::string reason;
};

// Resource bounds of the exact pass in close. They can only make it unresolved.
struct Limits {
    long long label_limit = 0;  // 0: none
    double time_limit = 0;      // seconds, 0: none
    long long memory_limit = 0; // bytes of resident memory of the process, 0: none
};

// Parse a canonical decimal fleet token without narrowing it to a machine integer.
mpz_class parse_fleet(const std::string &text);

class Ledger {
public:
    // fleet is the limit K on the number of routes, absent when the instance has
    // none. Throws std::invalid_argument when K < 1, when a demand is negative or
    // above the capacity, when the capacity is negative or above 2^62, and on
    // every input the Instance constructor refuses (n outside 1..max_customers,
    // non-FIFO knots, unequal horizons, ...).
    Ledger(InstanceData data, std::optional<mpz_class> fleet);

    // Each nonempty route consumes a distinct customer, so at most n routes are needed.
    int max_routes() const;

    OfferOutcome offer(const std::vector<std::vector<int>> &routes);
    BranchOutcome branch(int node, int i, int j);
    CloseOutcome close(int node, const std::vector<std::array<int, 3>> &cuts, const std::vector<Q> &pi,
                       const std::vector<Q> &sigma, const Limits &limits = {}, const std::optional<Q> &split = std::nullopt);
    PruneOutcome prune(int node);

    bool certified() const { return open_.empty() && U_.has_value(); }
    const std::optional<Q> &U() const { return U_; }
    const std::vector<std::vector<int>> &incumbent() const { return incumbent_; }
    std::size_t open_count() const { return open_.size(); }
    bool is_open(int node) const { return open_.count(node) > 0; }
    const std::vector<Operation> &record() const { return record_; }
    const Instance &instance() const { return instance_; }
    // Options.backward_bound of every split pass of close: 2 when instance().no_windows, else 0.
    int backward_bound() const;
    // Forbidden arcs of an open node as the pass reads them, none for an unknown node.
    std::optional<std::vector<std::pair<int, int>>> forbidden(int node) const;
    // Header and record, 1 operation per line, every rational written exactly.
    void write(std::ostream &out) const;

private:
    struct Node {
        std::vector<Decision> decisions;
        std::optional<Certificate> best;  // largest bound of a close that did not remove the node
    };
    std::vector<std::pair<int, int>> forbidden_arcs(const std::vector<Decision> &decisions) const;
    void remove(int node, const Certificate &c);
    bool reaches(const Q &L) const;  // L >= U, the test of Claim 3

    InstanceData data_;
    std::optional<mpz_class> fleet_;  // original input, as serialized in the proof
    Instance instance_;
    std::optional<Q> U_;
    std::vector<std::vector<int>> incumbent_;
    std::map<int, Node> open_;
    int next_id_ = 1;
    std::vector<Operation> record_;
};

// Result of replaying a record file.
struct Replay {
    bool certified = false;
    std::string message;  // first error, or the reason why the replay is not certified
    std::size_t operations = 0;
    std::optional<Q> U;
    std::vector<std::vector<int>> incumbent;
    std::optional<int> backward_bound;  // Ledger::backward_bound() of the replayed ledger, none when the header could not be read
};

// Builds a new ledger from the header and applies every operation with its stored
// arguments only. An operation the ledger refuses, a close that does not remove
// its node, an informative field that differs from the recomputed value, or a
// malformed line is an error. certified iff no error and the ledger is certified.
Replay replay(std::istream &record);

// Exact text forms used by the record, exposed for the round-trip tests.
std::string hex_double(double x);       // %a, read back exactly by parse_double
double parse_double(const std::string &s);  // throws unless s is the %a form of a finite double
Q parse_rational(const std::string &s);     // throws unless s is the get_str form of a canonical rational

}  // namespace kayros::exact
