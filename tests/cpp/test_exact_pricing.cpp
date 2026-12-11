// Gates of the exact pricing pass and its mutation check,
// on small generated instances and on hand-made ones.
//
// G1  the leg code of the pass gives td::route_timing on every customer sequence.
// G2  with dominance off and zero duals, the pass enumerates exactly the feasible
//     routes of an independent brute force over all sequences, with equal costs.
// G3  with dominance on, the minimum reduced cost equals that of the brute force, on random multipliers, cuts and forbidden arcs, and on 5 hand-made cases. When the completion bound dropped a label, the expected value is the minimum if it is negative and 0 otherwise (contract in exact_pricing.h). A second random block (bound gate) draws positive demands, a binding capacity, demands with a common divisor on some instances, and multipliers scaled so that the minimum is just below 0, at 0 or just above 0, which is where a completion bound that is too strong changes the minimum.
// C   the curve operations of curves.h against a brute-force evaluation in rationals, at every knot, at midpoints and at the ends of the domains, on random maps with jumps and plateaus and on constructed ones.
// B   the backward bound of the split pass (Options.backward_bound 1 and 2) on its own random block of 5 to 9 customers and on chain instances where the bound is tight, at 7 split times per setting, with multipliers that include negative ones and ones scaled to minima just below 0, at 0 and just above 0. The minimum must follow the contract of G3 against the brute force, with a dropped backward label counting as a drop, and Delta must not depend on the option. Without dominance the option must drop nothing. An audit recomputes, for backward labels dropped by the bound, the values that the join would have computed with them, from the leg code alone, and counts the negative ones. The audit is calibrated on passes without dominance: its values must be values that the pass reports, and the reduced costs of the brute force at a split time below every departure.
// S   the split pass on the settings of G3 (hand-made cases, random block, bound gate), at 7 split times per setting: 0, the horizon end, a value below the first knot of the ATFs, a knot of an arc, a window opening, a window closing and a random rational. The minimum must follow the same contract as G3, the best route must re-evaluate to a negative minimum, every negative route returned must be distinct with its exact reduced cost, and Delta must equal that of the forward pass. With dominance off, the split pass must find the minimum itself and, at zero multipliers, every feasible route with its duration as the least value it reports for that route.
// J   the join of the split pass against a reference built in this file, in which no label is dropped: on every setting the computations that the pass reports must lie within the completions of the reference and its pairs whose bound (as exact_pricing.h states it) is below 0, and when no label was dominated or dropped by the completion bound they must be exactly these. Every pair has a reduced cost at least its bound, and every route of negative reduced cost is reported at its reduced cost. See the comment of the block.
//
// The brute force uses only the header (td::Arc, td::Customer, td::route_timing)
// on the raw binary64 data. It shares no code with the pass.
//
// Exit code: 0 when every gate passes. Built against a mutated copy of the pass
// (KAYROS_EXACT_MUTANT_TEST), it exits 0 only when a G3 or S result differs from the
// brute force, a C check fails or a J check fails, i.e. when the gates catch the mutant, and 1 when the mutant survives.
// A mutant build runs only the blocks that its mutant declares in cpp/exact/CMakeLists.txt (KAYROS_EXACT_MUTANT_BLOCKS, a comma-separated list of hand, random, bound_gate, curves, split, join and backward_bound), and with KAYROS_EXACT_MUTANT_FAIL_FAST it stops at its first failed check, since 1 is enough for the verdict.
#include "exact/exact_pricing.h"

#ifndef KAYROS_EXACT_TEST_HOOKS
#error "block B reads the test hooks of the pass: link a copy of the pass built with KAYROS_EXACT_TEST_HOOKS (kayros_exact_hooks or a mutant, cpp/exact/CMakeLists.txt)"
#endif

#include <algorithm>
#include <climits>
#include <cctype>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <functional>
#include <iostream>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace ex = kayros::exact;
namespace td = mamut_routing::td_exact;
using ex::Q;

namespace {

struct Rng {
    std::uint64_t s;
    std::uint64_t next() {  // splitmix64
        std::uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    int uni(int a, int b) { return a + static_cast<int>(next() % static_cast<std::uint64_t>(b - a + 1)); }
    bool coin(int percent) { return uni(1, 100) <= percent; }
};

struct Data {
    long long cap = 0;
    double lo = 0, hi = 0;
    std::optional<double> close;
    std::vector<ex::CustomerInput> cust;  // customer k+1
    std::vector<ex::ArcInput> arcs;
    int n() const { return static_cast<int>(cust.size()); }
};

ex::ArcInput arc(int i, int j, std::vector<double> xs, std::vector<double> ys) { return {i, j, std::move(xs), std::move(ys)}; }

// Value grid: multiples of 1/4 (dyadic, exact ties) or of 1/3 rounded to binary64 (long denominators).
double val(Rng &r, int a, int b, bool dyadic) { return dyadic ? r.uni(4 * a, 4 * b) / 4.0 : r.uni(3 * a, 3 * b) / 3.0; }

ex::ArcInput random_atf(Rng &r, int i, int j, double H, bool jumps, bool dyadic) {
    std::vector<double> xs{0}, ys;
    const int inner = r.uni(0, 4);
    std::vector<double> cut;
    for (int k = 0; k < inner; ++k) cut.push_back(val(r, 1, static_cast<int>(H) - 1, dyadic));
    std::sort(cut.begin(), cut.end());
    cut.erase(std::unique(cut.begin(), cut.end()), cut.end());
    for (double x : cut) xs.push_back(x);
    xs.push_back(H);
    double y = 0;
    for (std::size_t k = 0; k < xs.size(); ++k) {
        y = std::max(y, xs[k] + val(r, 1, 25, dyadic));
        ys.push_back(y);
        if (jumps && k > 0 && k + 1 < xs.size() && r.coin(40)) {  // FIFO jump: repeated abscissa, higher arrival
            y += val(r, 1, 12, dyadic);
            xs.insert(xs.begin() + static_cast<long>(k) + 1, xs[k]);
            ys.push_back(y);
            ++k;
        }
    }
    return arc(i, j, xs, ys);
}

Data random_instance(Rng &r, int n, bool jumps, bool dyadic) {
    Data d;
    const double H = 128;
    d.cap = r.uni(3, 7);
    d.lo = r.coin(50) ? 0 : val(r, 0, 10, dyadic);
    d.hi = r.coin(50) ? H : val(r, 40, 120, dyadic);
    if (r.coin(50)) d.close = val(r, 70, 128, dyadic);
    for (int v = 1; v <= n; ++v) {
        ex::CustomerInput c;
        if (r.coin(80)) {
            const double o = val(r, 0, 70, dyadic);
            c.window = std::make_pair(o, o + val(r, 0, 50, dyadic));
        }
        c.service = r.coin(30) ? 0 : val(r, 0, 4, dyadic);
        c.demand = r.uni(0, 3);
        d.cust.push_back(c);
    }
    for (int i = 0; i <= n; ++i)
        for (int j = 0; j <= n; ++j)
            if (i != j && !(i == 0 && j == 0) && (i == 0 || j == 0 || r.coin(90))) d.arcs.push_back(random_atf(r, i, j, H, jumps, dyadic));
    return d;
}

ex::Instance build(const Data &d) { return ex::Instance(d.cap, d.lo, d.hi, d.close, d.cust, d.arcs); }

// ---------- brute force on the header alone ----------
struct Brute {
    std::map<std::vector<int>, std::optional<Q>> timing;  // every sequence within capacity: duration or infeasible
    std::map<std::vector<int>, Q> feasible;
};

Brute brute_force(const Data &d) {
    const int n = d.n();
    std::map<std::pair<int, int>, td::Arc> arcs;
    for (const auto &e : d.arcs) arcs.emplace(std::make_pair(e.from, e.to), td::Arc(e.xs.data(), e.ys.data(), e.xs.size()));
    std::vector<td::Customer> cust;
    for (const auto &c : d.cust) cust.emplace_back(c.window, c.service);
    Brute b;
    std::vector<int> seq;
    std::function<void(long long)> rec = [&](long long load) {
        if (!seq.empty()) {
            std::vector<const td::Arc *> legs;
            std::vector<td::Customer> cs;
            int v = 0;
            bool ok = true;
            for (std::size_t k = 0; k <= seq.size() && ok; ++k) {
                const int w = k < seq.size() ? seq[k] : 0;
                auto it = arcs.find({v, w});
                if (it == arcs.end()) ok = false;
                else legs.push_back(&it->second);
                if (k < seq.size()) cs.push_back(cust[w - 1]);
                v = w;
            }
            std::optional<Q> dur;
            if (ok)
                if (auto t = td::route_timing(legs, cs, d.lo, d.hi, d.close)) dur = t->duration;
            b.timing[seq] = dur;
            if (dur) b.feasible[seq] = *dur;
        }
        for (int w = 1; w <= n; ++w) {
            if (std::find(seq.begin(), seq.end(), w) != seq.end() || load + d.cust[w - 1].demand > d.cap) continue;
            seq.push_back(w);
            rec(load + d.cust[w - 1].demand);
            seq.pop_back();
        }
    };
    rec(0);
    return b;
}

// Reduced cost of every feasible route avoiding the forbidden arcs, minimum and negative count.
struct Reference {
    std::optional<Q> min;
    long long negatives = 0;
    std::map<std::vector<int>, Q> rc;
};

Reference reference(const Brute &b, const ex::Duals &D) {
    std::set<std::pair<int, int>> forb(D.forbidden.begin(), D.forbidden.end());
    Reference ref;
    for (const auto &[seq, dur] : b.feasible) {
        bool ok = !forb.count({0, seq.front()}) && !forb.count({seq.back(), 0});
        for (std::size_t k = 0; k + 1 < seq.size(); ++k) ok = ok && !forb.count({seq[k], seq[k + 1]});
        if (!ok) continue;
        Q rc = dur;
        for (int v : seq) rc -= D.pi[v];
        for (std::size_t c = 0; c < D.cuts.size(); ++c) {
            int hits = 0;
            for (int v : seq) hits += v == D.cuts[c][0] || v == D.cuts[c][1] || v == D.cuts[c][2];
            if (hits >= 2) rc -= D.sigma[c];
        }
        ref.rc[seq] = rc;
        if (!ref.min || rc < *ref.min) ref.min = rc;
        ref.negatives += rc < 0;
    }
    return ref;
}

Q frac(long a, long b) {
    Q q(a, b);
    q.canonicalize();
    return q;
}

ex::Duals random_duals(Rng &r, int n) {
    ex::Duals D;
    D.pi.assign(n + 1, Q(0));
    const int mode = r.uni(0, 2);
    for (int v = 1; v <= n; ++v)
        D.pi[v] = mode == 0 ? Q(r.uni(0, 60)) : mode == 1 ? frac(r.uni(0, 240), 4) : frac(r.uni(0, 600000), 9973);
    const int ncut = n >= 3 ? r.uni(0, 4) : 0;
    for (int c = 0; c < ncut; ++c) {
        std::array<int, 3> S;
        do S = {r.uni(1, n), r.uni(1, n), r.uni(1, n)};
        while (S[0] == S[1] || S[0] == S[2] || S[1] == S[2]);
        D.cuts.push_back(S);
        D.sigma.push_back(r.coin(40) ? Q(-r.uni(0, 30)) : frac(-r.uni(0, 3000), 97));
    }
    const int nf = r.uni(0, 5);
    for (int f = 0; f < nf; ++f) {
        int i = r.uni(0, n), j = r.uni(0, n);
        if (i != j) D.forbidden.push_back({i, j});
    }
    return D;
}

// ---------- bookkeeping ----------
struct Tally {
    long long checks = 0, other_failures = 0, min_mismatches = 0;
    long long curve_mismatches = 0;  // C checks that fail
    long long join_mismatches = 0;   // J settings with a failed check
    long long audit_violations = 0;  // B: negative values of the join found behind a backward label dropped by the bound
    long long pruning_settings = 0, pruning_negative = 0, pruned_labels = 0;  // power of G3 on the completion bound
    void fail(const std::string &what);
};

std::string str(const std::optional<Q> &q) { return q ? q->get_str() : "none"; }

// Thrown at the first failed check of a mutant build with KAYROS_EXACT_MUTANT_FAIL_FAST.
struct FirstFailure {};
void stop_at_first_failure(const Tally &t) {
#ifdef KAYROS_EXACT_MUTANT_FAIL_FAST
    if (t.other_failures + t.min_mismatches + t.curve_mismatches + t.join_mismatches + t.audit_violations > 0) throw FirstFailure{};
#else
    (void)t;
#endif
}
void Tally::fail(const std::string &what) {
    ++other_failures;
    if (other_failures <= 20) std::cerr << "FAIL " << what << '\n';
    stop_at_first_failure(*this);
}

// The blocks that a mutant build runs (KAYROS_EXACT_MUTANT_BLOCKS), all of them otherwise.
const std::vector<std::string> test_blocks{"hand", "random", "bound_gate", "curves", "split", "join", "backward_bound"};
std::vector<std::string> selected_blocks() {
#ifdef KAYROS_EXACT_MUTANT_BLOCKS
    std::vector<std::string> out;
    std::string list = KAYROS_EXACT_MUTANT_BLOCKS;
    for (std::size_t a = 0; a <= list.size();) {
        std::size_t b = list.find(',', a);
        if (b == std::string::npos) b = list.size();
        out.push_back(list.substr(a, b - a));
        a = b + 1;
    }
    return out;
#else
    return test_blocks;
#endif
}
// The block that runs, named in the message of a stop at the first failed check.
std::string current_block;
bool selected(const std::string &block) {
    static const std::vector<std::string> sel = selected_blocks();
    current_block = block;
    return std::find(sel.begin(), sel.end(), block) != sel.end();
}

// G3 on one setting: dominance minimum against the reference, plus checks of the oracle itself.
void g3(const std::string &tag, const ex::Instance &I, const Brute &b, const ex::Duals &D, Tally &t) {
    const Reference ref = reference(b, D);
    ex::Options nodom;
    nodom.dominance = false;
    const ex::Result rn = ex::price(I, D, nodom);
    ++t.checks;
    if (rn.status != ex::Status::finished || rn.min_rc != ref.min || rn.negative_count != ref.negatives)
        t.fail(tag + " no-dominance pass: min " + str(rn.min_rc) + " expected " + str(ref.min));
    if (rn.counters.pruned != 0 || rn.level != 0) t.fail(tag + " a pass without dominance must drop no label and report level 0");
    const ex::Result rd = ex::price(I, D);
    ++t.checks;
    if (rd.status != ex::Status::finished) t.fail(tag + " dominance pass not finished");
    if (rd.level != 0 || rd.counters.pruned < 0 || rd.counters.pruned > rd.counters.created)
        t.fail(tag + " a finished pass must report level 0 and drop at most the labels it created");
    std::optional<Q> expected = ref.min;
    if (rd.counters.pruned > 0) {
        ++t.pruning_settings, t.pruned_labels += rd.counters.pruned;
        if (!expected || *expected > 0) expected = Q(0);
        else if (*expected < 0) ++t.pruning_negative;
    }
    if (rd.min_rc != expected) {
        ++t.min_mismatches;
        if (t.min_mismatches <= 5) std::cerr << "MIN MISMATCH " << tag << ": " << str(rd.min_rc) << " expected " << str(expected) << '\n';
        stop_at_first_failure(t);
    }
    for (const auto &[route, rc] : rd.negatives) {
        auto it = ref.rc.find(route);
        if (it == ref.rc.end() || it->second != rc) t.fail(tag + " negative route with a wrong reduced cost");
    }
}

void random_gates(Tally &t) {
    int instances = 0;
    long long g1 = 0, g2 = 0, settings = 0;
    for (int seed = 1; seed <= 48; ++seed) {
        Rng r{static_cast<std::uint64_t>(seed) * 1000003ULL};
        const int n = 4 + seed % 4;            // 4 to 7 customers
        const bool jumps = seed % 3 != 0;      // 2 of 3 instances carry FIFO jumps
        const bool dyadic = seed % 2 == 0;
        const Data d = random_instance(r, n, jumps, dyadic);
        const ex::Instance I = build(d);
        const Brute b = brute_force(d);
        const std::string tag = "seed " + std::to_string(seed);
        ++instances;
        // G1
        for (const auto &[seq, dur] : b.timing) {
            ++t.checks, ++g1;
            if (ex::path_duration(I, seq) != dur) t.fail(tag + " G1 duration differs from route_timing");
        }
        // G2
        std::map<std::vector<int>, Q> seen;
        ex::Options enumerate;
        enumerate.dominance = false;
        enumerate.on_route = [&](const std::vector<int> &p, const Q &dur, const Q &) { seen[p] = dur; };
        ex::Duals zero;
        zero.pi.assign(n + 1, Q(0));
        ex::price(I, zero, enumerate);
        ++t.checks, ++g2;
        if (seen != b.feasible)
            t.fail(tag + " G2 enumeration: " + std::to_string(seen.size()) + " routes, brute force " + std::to_string(b.feasible.size()));
        // G3
        for (int s = 0; s < 40; ++s) {
            ++settings;
            g3(tag + " setting " + std::to_string(s), I, b, random_duals(r, n), t);
        }
    }
    std::cout << "random: " << instances << " instances, G1 " << g1 << " sequences, G2 " << g2 << " enumerations, G3 " << settings << " settings\n";
}

// Multipliers D scaled by alpha (pi and sigma together, so sigma stays <= 0). Write a(r) for the sum of pi over r plus the sigma of the cuts that r pays. For the alpha at which the first route reaches reduced cost 0, times (1 + eps), the minimum is just below 0 (eps > 0), exactly 0 (eps = 0) or just above 0 (eps < 0). Returns false when no allowed route has a(r) > 0.
bool scale_to_threshold(const Brute &b, ex::Duals &D, const Q &eps) {
    const Reference zero_cost = reference(b, D);  // rc = c - a
    std::optional<Q> alpha;
    for (const auto &[seq, rc] : zero_cost.rc) {
        const Q c = b.feasible.at(seq), a = c - rc;
        if (a > 0) {
            Q ratio = c / a;
            if (!alpha || ratio < *alpha) alpha = ratio;
        }
    }
    if (!alpha || *alpha <= 0) return false;
    Q f = *alpha * (1 + eps);
    f.canonicalize();
    for (Q &p : D.pi) p *= f, p.canonicalize();
    for (Q &s : D.sigma) s *= f, s.canonicalize();
    return true;
}

// The bound gate: G3 on instances whose completion bound uses its tables. Demands are drawn in 1 to 3, times a common factor 2 or 3 on 1 instance of 3 (the tables then count in units of that factor), and the capacity lies between the largest demand and the total demand minus 1, so that it binds.
void bound_gates(Tally &t) {
    const long long before = t.min_mismatches, settings_before = t.pruning_settings, negative_before = t.pruning_negative;
    long long settings = 0, scaled = 0, binding = 0;
    for (int seed = 1; seed <= 96; ++seed) {
        Rng r{static_cast<std::uint64_t>(seed) * 2654435761ULL};
        const int n = 4 + seed % 4;
        Data d = random_instance(r, n, seed % 3 != 0, seed % 2 == 0);
        const long long factor = seed % 3 == 0 ? 2 + seed % 2 : 1;
        long long total = 0, largest = 0;
        for (ex::CustomerInput &c : d.cust) {
            c.demand = factor * r.uni(1, 3);
            total += c.demand, largest = std::max(largest, c.demand);
            if (r.coin(30)) c.window.reset();  // fewer windows, so that capacity decides more
        }
        d.cap = std::max(largest, static_cast<long long>(r.uni(static_cast<int>(largest), static_cast<int>(std::max(largest, total - 1)))));
        if (factor > 1 && r.coin(50)) d.cap += factor - 1;  // a capacity that is not a multiple of the factor
        binding += d.cap < total;
        const ex::Instance I = build(d);
        const Brute b = brute_force(d);
        const std::string tag = "bound seed " + std::to_string(seed);
        for (int s = 0; s < 24; ++s) {
            ex::Duals D = random_duals(r, n);
            if (s % 3 == 1)  // multipliers on 1 or 2 customers only, which favours routes of 1 or 2 customers
                for (int v = 1; v <= n; ++v)
                    if (r.coin(70)) D.pi[v] = 0;
            const std::array<Q, 4> eps{Q(1, 64), Q(1, 1024), Q(0), Q(-1, 64)};
            if (s % 4 != 3 || r.coin(50)) scaled += scale_to_threshold(b, D, eps[s % 4]);
            ++settings;
            g3(tag + " setting " + std::to_string(s), I, b, D, t);
        }
    }
    std::cout << "bound gate: 96 instances (" << binding << " with a binding capacity), " << settings << " settings, " << scaled
              << " scaled to the threshold, labels dropped on " << t.pruning_settings - settings_before << " settings, "
              << t.pruning_negative - negative_before << " of them with a negative minimum, " << t.min_mismatches - before
              << " minimum mismatches\n";
}

// ---------- hand-made cases ----------
Data base(int n, long long cap) {
    Data d;
    d.cap = cap, d.lo = 0, d.hi = 100;
    d.cust.assign(n, ex::CustomerInput{std::nullopt, 0, 1});
    return d;
}
ex::ArcInput flat(int i, int j, double travel) { return arc(i, j, {0, 100}, {travel, 100 + travel}); }

// Rule (c) needs the right limits. M = (0, 2) reaches 2 through an ATF with a FIFO jump at departure 5,
// L = (0, 1, 2) is continuous and crosses back above M's curve before its next breakpoint.
// Without the right-limit comparison L is discarded, and the route (1, 2, 3) of reduced cost -956/5 is lost.
Data right_limit_case() {
    Data d = base(3, 10);
    d.cust[2].window = std::make_pair(13.0, 13.0);
    d.arcs = {flat(0, 1, 1), arc(1, 2, {0, 6, 8, 100}, {5, 11, 21, 113}), arc(0, 2, {0, 5, 5, 100}, {1, 6, 15, 110}),
              flat(2, 3, 1), flat(3, 0, 1)};
    return d;
}

// Rule (c) needs the cut penalty. M = (0, 1, 4) has met 1 member of the cut {1, 2, 3}, L = (0, 4) none.
// Customer 1 is unreachable from L (window closes at 5), so W_M = W_L. Without pen, M discards L,
// and the route (4, 2) of reduced cost -35 is lost.
Data cut_penalty_case() {
    Data d = base(4, 10);
    d.cust[0].window = std::make_pair(0.0, 5.0);
    d.cust[0].demand = 0;
    d.cust[3].window = std::make_pair(0.0, 7.0);
    d.arcs = {flat(0, 1, 1), flat(1, 4, 1), flat(0, 4, 3), flat(4, 1, 10), flat(4, 2, 1), flat(2, 0, 1)};
    return d;
}

// Rule (a) is needed. M = (0, 1, 2) has a better curve than L = (0, 2), but 1 is still reachable from L.
// Customer 1 has demand 0, so q_M = q_L. Without the inclusion of the sets, M discards L and the
// route (2, 1) of reduced cost -89 is lost.
Data set_inclusion_case() {
    Data d = base(2, 10);
    d.cust[0].demand = 0;
    d.arcs = {flat(0, 1, 1), flat(1, 2, 1), flat(0, 2, 10), flat(2, 1, 1), flat(1, 0, 1)};
    return d;
}

// The table term must exclude a first successor equal to the predecessor only when the predecessor is a customer. 2 customers of demand 1, capacity 2. The best completion of the label (0, 1) is the direct return, whose first successor is the end depot, numbered 0 like the start depot. The table term of (0, 1) is 1, and the next best value (through 2) is 11. A bound that takes the start depot for a visited first successor uses 11, drops (0, 1) and loses the route (1) of reduced cost -1.
Data depot_predecessor_case() {
    Data d = base(2, 2);
    d.arcs = {flat(0, 1, 1), flat(1, 0, 1), flat(1, 2, 10), flat(2, 1, 10), flat(0, 2, 1), flat(2, 0, 1)};
    return d;
}

// The recursion of the tables excludes the return to v only when it is the first successor of the value read. 2 customers of demand 1, capacity 3. From 2 with 1 unit left the best path is the direct return (1) and the next best goes through 1 (8). A recursion that excludes the best successor of 2 whenever it is not v gives the label (0, 1) the table value 4 instead of -3, drops it, and the route (1, 2) of reduced cost -5 is lost.
Data two_cycle_case() {
    Data d = base(2, 3);
    d.arcs = {flat(0, 1, 1), flat(1, 0, 10), flat(1, 2, 1), flat(2, 0, 1), flat(0, 2, 1), flat(2, 1, 1)};
    return d;
}

void hand_case(const std::string &tag, const Data &d, ex::Duals D, const Q &expected, Tally &t) {
    const ex::Instance I = build(d);
    const Brute b = brute_force(d);
    const Reference ref = reference(b, D);
    ++t.checks;
    if (ref.min != expected) t.fail(tag + " brute force minimum " + str(ref.min) + " differs from the hand computation " + expected.get_str());
    g3(tag, I, b, D, t);
}

void hand_gates(Tally &t) {
    ex::Duals D;
    D.pi = {0, 0, 100, 100};
    hand_case("right-limit case", right_limit_case(), D, Q(-956, 5), t);
    D = {};
    D.pi = {0, 0, 20, 0, 20};
    D.cuts = {{1, 2, 3}};
    D.sigma = {Q(-10)};
    hand_case("cut-penalty case", cut_penalty_case(), D, Q(-35), t);
    D = {};
    D.pi = {0, 1, 100};
    hand_case("set-inclusion case", set_inclusion_case(), D, Q(-89), t);
    D = {};
    D.pi = {0, 3, 0};
    hand_case("depot-predecessor case", depot_predecessor_case(), D, Q(-1), t);
    D = {};
    D.pi = {0, 3, 5};
    hand_case("two-cycle case", two_cycle_case(), D, Q(-5), t);
    std::cout << "hand-made: 5 cases\n";
}

// curve_dominated on hand-built curves: f(x) = x on [0, 2] and g jumps from 0 to 1/2 at 0.
// Condition (c) fails on (0, 1/2), which only the right limit at 0 reveals.
void curve_gates(Tally &t) {
    const ex::Map f{{Q(0), Q(0), Q(0)}, {Q(2), Q(2), Q(2)}};
    const ex::Map g{{Q(0), Q(0), Q(1, 2)}, {Q(2), Q(1, 2), Q(1, 2)}};
    const ex::Map h{{Q(0), Q(0), Q(0)}, {Q(2), Q(1, 2), Q(1, 2)}};
    ++t.checks;
    if (ex::curve_dominated(f, g, Q(0))) t.fail("curve case: a jump above f right after 0 must refuse dominance");
    ++t.checks;
    if (!ex::curve_dominated(f, h, Q(0))) t.fail("curve case: a continuous g below f must give dominance");
    std::cout << "curves: 2 cases\n";
}

// The shadow may only reject: on curves of random open paths and shifts delta near the
// critical values, shadow_rejects implies that the exact test refuses.
void shadow_gates(Tally &t) {
    long long pairs = 0, rejected = 0, refused = 0;
    for (int seed = 1; seed <= 24; ++seed) {
        Rng r{static_cast<std::uint64_t>(seed) * 7919ULL};
        const int n = 4 + seed % 3;
        const Data d = random_instance(r, n, seed % 3 != 0, seed % 2 == 0);
        const ex::Instance I = build(d);
        std::vector<std::vector<ex::Map>> at(n + 1);  // curves of open paths, by last vertex
        for (int k = 0; k < 300; ++k) {
            ex::Map f = ex::initial_curve(I);
            int v = 0;
            std::vector<bool> seen(n + 1, false);
            for (int len = r.uni(1, n); len > 0 && !f.empty(); --len) {
                const int w = r.uni(1, n);
                if (seen[w] || !I.a(v, w) || !ex::extend_curve(I, f, v, w)) break;
                seen[w] = true, v = w;
                at[w].push_back(f);
            }
        }
        for (int v = 1; v <= n; ++v)
            for (std::size_t a = 0; a < at[v].size() && a < 40; ++a)
                for (std::size_t b = 0; b < at[v].size() && b < 40; ++b) {
                    const ex::Map &f = at[v][a], &g = at[v][b];
                    // Shifts that make the comparison tight: differences of abscissas, and small offsets.
                    const Q base = f.back().x - g.back().x;
                    const std::vector<Q> deltas{Q(0), Q(-base), base, Q(-base + Q(1, 1024)), Q(-base - Q(1, 1024)), Q(r.uni(-40, 40))};
                    for (const Q &delta : deltas) {
                        ++pairs, ++t.checks;
                        const bool rej = ex::shadow_rejects(f, g, delta);
                        const bool dom = ex::curve_dominated(f, g, delta);
                        rejected += rej, refused += !dom;
                        if (rej && dom) t.fail("shadow rejected a dominance that the exact test accepts");
                    }
                }
    }
    std::cout << "shadow: " << pairs << " curve pairs, exact refusals " << refused << ", shadow rejections " << rejected << '\n';
}

// The knapsack bound requires nonnegative capacity and demands. An oversized item cannot extend a label.
void input_gates(Tally &t) {
    struct Case {
        const char *what;
        long long cap, demand;
        const char *message;  // nullptr: accepted
    };
    const Case cases[] = {{"a negative demand", 2, -1, "negative demand"},
                          {"a negative capacity", -1, 1, "negative capacity"},
                          {"an unreachable demand", 2, LLONG_MAX, nullptr},
                          {"a legal full load", 1LL << 62, 1LL << 62, nullptr}};
    for (const Case &c : cases) {
        Data d = base(2, 2);
        d.arcs = {flat(0, 1, 1), flat(1, 0, 1), flat(0, 2, 1), flat(2, 0, 1)};
        d.cap = c.cap, d.cust[1].demand = c.demand;
        std::string got;
        try {
            build(d);
        } catch (const std::invalid_argument &e) {
            got = e.what();
        }
        ++t.checks;
        if (c.message && got != c.message) t.fail(std::string(c.what) + " was not refused with \"" + c.message + "\" (got \"" + got + "\")");
        if (!c.message && !got.empty()) t.fail(std::string(c.what) + " was refused: " + got);
    }
    // With unit travel and price 10 per customer, a singleton costs -8 and a pair costs -17.
    // These known optima exercise both sides of full capacity, including a table-disabled capacity of LLONG_MAX.
    const long long full = 1LL << 62;
    struct LoadCase { long long capacity, first, second; int min_rc; };
    for (const LoadCase c : {LoadCase{full, full, full, -8}, LoadCase{full, full, 1, -8},
                             LoadCase{full, full - 1, 1, -17}, LoadCase{LLONG_MAX, LLONG_MAX, 1, -8}}) {
        Data d = base(2, c.capacity);
        d.cust[0].demand = c.first;
        d.cust[1].demand = c.second;
        for (int i = 0; i <= 2; ++i)
            for (int j = 0; j <= 2; ++j)
                if (i != j) d.arcs.push_back(flat(i, j, 1));
        const ex::Instance I = build(d);
        ex::Duals duals;
        duals.pi = {0, 10, 10};
        for (int mode : {-1, 0, 1, 2}) {
            ex::Options opts;
            if (mode >= 0) {
                opts.split = Q(1);
                opts.backward_bound = mode;
            }
            const ex::Result result = ex::price(I, duals, opts);
            ++t.checks;
            if (result.status != ex::Status::finished || result.min_rc != Q(c.min_rc))
                t.fail("incorrect optimum for full-load pricing, mode " + std::to_string(mode));
        }
    }
    std::cout << "input: 2 refusals, 2 accepted boundaries and 16 full-load pricing cases\n";
}

// A label limit makes the pass unresolved: no minimum and no best route are returned,
// and every negative route returned is genuine, with its exact reduced cost.
void limit_gates(Tally &t) {
    long long unresolved = 0, negatives = 0;
    for (int seed = 1; seed <= 12; ++seed) {
        Rng r{static_cast<std::uint64_t>(seed) * 104729ULL};
        const int n = 5 + seed % 3;
        const Data d = random_instance(r, n, seed % 2 == 0, seed % 3 == 0);
        const ex::Instance I = build(d);
        const Brute b = brute_force(d);
        for (int s = 0; s < 10; ++s) {
            const ex::Duals D = random_duals(r, n);
            const Reference ref = reference(b, D);
            for (const bool dominance : {true, false}) {
                ex::Options o;
                o.dominance = dominance;
                o.label_limit = r.uni(1, 8);
                const ex::Result res = ex::price(I, D, o);
                ++t.checks;
                if (res.counters.created < o.label_limit) {  // the pass ended before the limit
                    if (res.status != ex::Status::finished || res.level != 0) t.fail("a pass that ends before its label limit must be finished with level 0");
                    continue;
                }
                ++unresolved;
                if (res.status != ex::Status::unresolved || res.min_rc || !res.best_route.empty())
                    t.fail("a pass stopped by its label limit must be unresolved without a minimum");
                if (res.stop != ex::Stop::label_limit) t.fail("a pass stopped by its label limit must report the label limit");
                if (res.level < 1 || res.level > n + 1) t.fail("a pass stopped by its label limit must report a level from 1 to n + 1");
                if (res.counters.pruned > res.counters.created || (!dominance && res.counters.pruned != 0))
                    t.fail("a stopped pass drops at most the labels it created, and none without dominance");
                for (const auto &[route, rc] : res.negatives) {
                    ++negatives;
                    auto it = ref.rc.find(route);
                    if (it == ref.rc.end() || it->second != rc) t.fail("unresolved pass returned a wrong negative route");
                }
            }
        }
    }
    // A memory limit of 1 byte stops every pass that reaches its 256th label, and a
    // limit far above the process changes nothing. The pass without dominance on 6
    // or 7 customers without window or load creates more than 256 labels.
    long long memory_stops = 0;
    if (ex::resident_bytes() <= 0) t.fail("/proc/self/statm unreadable, the memory limit cannot trip");
    for (int seed = 1; seed <= 12; ++seed) {
        Rng r{static_cast<std::uint64_t>(seed) * 7919ULL};
        const int n = 6 + seed % 2;
        Data d = random_instance(r, n, seed % 2 == 0, seed % 3 == 0);
        d.cap = n, d.lo = 0, d.hi = 128, d.close.reset();
        for (ex::CustomerInput &c : d.cust) c.window.reset(), c.demand = 0;
        const ex::Instance I = build(d);
        const Brute b = brute_force(d);
        const ex::Duals D = random_duals(r, n);
        const Reference ref = reference(b, D);
        ex::Options o;
        o.dominance = false;
        const ex::Result free = ex::price(I, D, o);
        o.memory_limit = 1LL << 62;
        const ex::Result high = ex::price(I, D, o);
        ++t.checks;
        if (high.status != free.status || high.min_rc != free.min_rc || high.counters.created != free.counters.created)
            t.fail("a memory limit that does not trip changed the pass");
        if (free.status == ex::Status::finished && (free.stop != ex::Stop::none || high.stop != ex::Stop::none))
            t.fail("a finished pass must report no limit");
        if (free.counters.created < 256) continue;
        o.memory_limit = 1;
        const ex::Result res = ex::price(I, D, o);
        ++memory_stops;
        if (res.status != ex::Status::unresolved || res.min_rc || !res.best_route.empty() || res.counters.created != 256)
            t.fail("a pass stopped by its memory limit must be unresolved without a minimum, at its 256th label");
        if (res.stop != ex::Stop::memory_limit) t.fail("a pass stopped by its memory limit must report the memory limit");
        // A time limit far below the time of 256 labels stops the pass at the same label.
        ex::Options timed;
        timed.dominance = false;
        timed.time_limit = 1e-12;
        const ex::Result late = ex::price(I, D, timed);
        if (late.status != ex::Status::unresolved || late.min_rc || late.counters.created != 256 || late.stop != ex::Stop::time_limit)
            t.fail("a pass stopped by its time limit must be unresolved without a minimum and report the time limit");
        for (const auto &[route, rc] : res.negatives) {
            auto it = ref.rc.find(route);
            if (it == ref.rc.end() || it->second != rc) t.fail("pass stopped by memory returned a wrong negative route");
        }
    }
    if (memory_stops == 0) t.fail("no pass reached 256 labels, the memory limit was never read");
    std::cout << "limits: " << unresolved << " unresolved passes, " << negatives << " negative routes checked, "
              << memory_stops << " passes stopped by memory\n";
}

// ---------- C: curve operations against brute-force evaluation ----------

// Value of a map at z by a linear scan of its pieces, written apart from eval.
Q bval(const ex::Map &f, const Q &z) {
    for (std::size_t i = 0; i < f.size(); ++i) {
        if (f[i].x == z) return f[i].at;
        if (i + 1 < f.size() && f[i].x < z && z < f[i + 1].x) return f[i].right + (f[i + 1].at - f[i].right) * (z - f[i].x) / (f[i + 1].x - f[i].x);
    }
    throw std::logic_error("bval outside the domain");
}

// Right limit at z of a function h that is affine on (z, z + d], from 2 points inside.
Q extrapolate(const std::function<Q(const Q &)> &h, const Q &z, const Q &d) {
    const Q v1 = h(z + d / 4), v2 = h(z + d / 2);
    return 2 * v1 - v2;
}

// Test points of [a, b] given its breakpoints: the breakpoints, the midpoints and the quarter points between consecutive ones.
std::vector<Q> points(std::vector<Q> bp, const Q &a, const Q &b) {
    bp.push_back(a), bp.push_back(b);
    std::sort(bp.begin(), bp.end());
    bp.erase(std::unique(bp.begin(), bp.end()), bp.end());
    std::vector<Q> out;
    for (std::size_t i = 0; i < bp.size(); ++i) {
        if (bp[i] < a || bp[i] > b) continue;
        out.push_back(bp[i]);
        if (i + 1 < bp.size() && bp[i + 1] <= b) {
            const Q d = bp[i + 1] - bp[i];
            out.push_back(bp[i] + d / 4), out.push_back(bp[i] + d / 2), out.push_back(bp[i] + 3 * d / 4);
        }
    }
    return out;
}

std::vector<Q> knots_x(const ex::Map &f) {
    std::vector<Q> x;
    for (const auto &k : f) x.push_back(k.x);
    return x;
}

Q rq(Rng &r, int a, int b) { return frac(r.uni(4 * a, 4 * b), 4) + (r.coin(30) ? frac(r.uni(1, 6), 7) : Q(0)); }

// A random map from x0 with 1 to 6 knots, values from y0, with jumps (right above at) and plateaus.
ex::Map random_map(Rng &r, Q x, Q y, int max_knots) {
    ex::Map f;
    const int m = r.uni(1, max_knots);
    for (int k = 0; k < m; ++k) {
        if (k > 0) {
            x += rq(r, 1, 6);
            if (!r.coin(25)) y += rq(r, 0, 8);  // a plateau 1 time in 4
        }
        Q right = y;
        if (k + 1 < m && r.coin(30)) right += rq(r, 1, 5);  // a jump
        f.push_back({x, y, right});
        y = right;
    }
    for (auto &k : f) k.x.canonicalize(), k.at.canonicalize(), k.right.canonicalize();
    return f;
}

void curve_fail(Tally &t, const std::string &what) {
    ++t.curve_mismatches;
    if (t.curve_mismatches <= 10) std::cerr << "CURVE MISMATCH " << what << '\n';
    stop_at_first_failure(t);
}

// eval against bval and the extrapolated right limit.
void eval_gates(Rng &r, Tally &t, long long &checks) {
    for (int s = 0; s < 400; ++s) {
        const ex::Map f = random_map(r, rq(r, -5, 5), rq(r, -5, 5), 6);
        const auto kx = knots_x(f);
        for (const Q &z : points(kx, f.front().x, f.back().x)) {
            ++checks, ++t.checks;
            if (ex::eval(f, z, false) != bval(f, z)) curve_fail(t, "eval value");
            auto next = std::upper_bound(kx.begin(), kx.end(), z);
            if (next == kx.end()) continue;
            if (ex::eval(f, z, true) != extrapolate([&](const Q &y) -> Q { return bval(f, y); }, z, *next - z)) curve_fail(t, "eval right limit");
        }
    }
}

// restrict_lower_value: empty iff the last value is below T. Else, with x0 the new first x: below x0 the values and right limits of f are below T, at x0 the value or the right limit of f reaches T (or x0 is the last x), the new value at x0 is max(f(x0), T), and after x0 the map and its right limits are those of f.
void restrict_lower_value_gates(Rng &r, Tally &t, long long &checks) {
    for (int s = 0; s < 600; ++s) {
        const ex::Map f = random_map(r, rq(r, -5, 5), rq(r, -5, 5), 6);
        std::vector<Q> Ts{f.front().at - 1, f.back().at, f.back().at + Q(1, 3), (f.front().at + f.back().at) / 2};
        for (const auto &k : f) Ts.push_back(k.at), Ts.push_back(k.right), Ts.push_back(k.at + Q(1, 7));
        for (Q T : Ts) {
            T.canonicalize();
            ex::Map g = f;
            ex::restrict_lower_value(g, T);
            ++checks, ++t.checks;
            if (f.back().at < T) {
                if (!g.empty()) curve_fail(t, "restrict_lower_value must empty a map whose last value is below T");
                continue;
            }
            if (g.empty() || g.back().x != f.back().x || g.back().at != f.back().at) { curve_fail(t, "restrict_lower_value domain end"); continue; }
            const Q x0 = g.front().x;
            if (x0 < f.front().x) { curve_fail(t, "restrict_lower_value domain start"); continue; }
            auto right_f = [&](const Q &z) -> Q {
                auto kx = knots_x(f);
                auto next = std::upper_bound(kx.begin(), kx.end(), z);
                return extrapolate([&](const Q &y) -> Q { return bval(f, y); }, z, *next - z);
            };
            for (const Q &z : points(knots_x(f), f.front().x, f.back().x)) {
                if (z < x0) {
                    if (bval(f, z) >= T || right_f(z) >= T) curve_fail(t, "restrict_lower_value cut a departure whose value reaches T");
                } else if (z == x0) {
                    if (bval(f, z) < T && z < f.back().x && right_f(z) < T) curve_fail(t, "restrict_lower_value starts where T is not reached");
                    if (g.front().at != std::max(bval(f, z), T)) curve_fail(t, "restrict_lower_value value at the start");
                } else if (bval(g, z) != bval(f, z)) curve_fail(t, "restrict_lower_value changed a value");
            }
            for (std::size_t i = 0; i + 1 < g.size(); ++i)
                if (g[i].right != right_f(g[i].x)) curve_fail(t, "restrict_lower_value right limit");
        }
    }
}

// compose_maps: on its domain {x : inner(x) <= last x of outer}, value outer(inner(x)) and the right limits of that composition. A 1-point outer map and inner plateaus are drawn often.
void check_compose(const ex::Map &inner, const ex::Map &outer, Tally &t, long long &checks) {
    const ex::Map c = ex::compose_maps(inner, outer);
    ++checks, ++t.checks;
    const Q end = outer.back().x;
    const auto ix = knots_x(inner);
    // Brute domain: the inner test points whose value is at most end.
    std::optional<Q> last;
    for (const Q &z : points(ix, inner.front().x, inner.back().x))
        if (bval(inner, z) <= end) last = z;
    if (bval(inner, inner.front().x) > end) {
        if (!c.empty()) curve_fail(t, "compose_maps must be empty when inner starts above the outer domain");
        return;
    }
    if (c.empty() || c.front().x != inner.front().x || c.back().x < *last) { curve_fail(t, "compose_maps domain"); return; }
    if (bval(inner, c.back().x) > end) curve_fail(t, "compose_maps domain beyond the outer domain");
    for (const Q &z : points(ix, inner.front().x, inner.back().x))
        if (z > c.back().x && bval(inner, z) <= end) curve_fail(t, "compose_maps lost a departure");
    auto comp = [&](const Q &z) -> Q { return bval(outer, bval(inner, z)); };
    auto cx = knots_x(c);
    std::vector<Q> bp = cx;
    for (const Q &z : ix) if (z <= c.back().x) bp.push_back(z);
    for (const Q &z : points(bp, c.front().x, c.back().x))
        if (bval(c, z) != comp(z)) curve_fail(t, "compose_maps value");
    for (std::size_t i = 0; i + 1 < c.size(); ++i)
        if (c[i].right != extrapolate(comp, c[i].x, c[i + 1].x - c[i].x)) curve_fail(t, "compose_maps right limit");
}

void compose_gates(Rng &r, Tally &t, long long &checks) {
    // Constructed: a plateau of inner on a 1-point outer map. The composition is defined on the whole plateau and its least duration is at the latest departure.
    const ex::Map plateau{{Q(0), Q(5), Q(5)}, {Q(3), Q(5), Q(5)}, {Q(7), Q(5), Q(5)}};
    const ex::Map rising{{Q(0), Q(5), Q(5)}, {Q(4), Q(5), Q(5)}, {Q(6), Q(8), Q(8)}};
    const ex::Map point{{Q(5), Q(9), Q(9)}};
    const ex::Map c1 = ex::compose_maps(plateau, point), c2 = ex::compose_maps(rising, point);
    checks += 2, t.checks += 2;
    if (c1.empty() || c1.back().x != 7 || ex::min_duration(c1) != 2) curve_fail(t, "compose_maps on a 1-point outer map must keep the whole plateau (least duration 2 at departure 7)");
    if (c2.empty() || c2.back().x != 4 || ex::min_duration(c2) != 5) curve_fail(t, "compose_maps on a 1-point outer map must keep the plateau up to 4 (least duration 5)");
    check_compose(plateau, point, t, checks);
    check_compose(rising, point, t, checks);
    for (int s = 0; s < 1500; ++s) {
        const Q ox = rq(r, 0, 10);
        const ex::Map outer = random_map(r, ox, rq(r, 0, 10), s % 4 == 0 ? 1 : 6);
        // inner values start in the outer domain and may leave it at the top
        const Q oend = outer.back().x;
        Q y0 = ox + (oend - ox) * frac(r.uni(0, 4), 4);
        if (s % 4 == 0) y0 = ox;
        ex::Map inner = random_map(r, rq(r, -5, 5), y0, 6);
        check_compose(inner, outer, t, checks);
    }
}

// value_dominated against a brute decision: the domain of M contains that of L, and M + c <= L at every test point of the domain of L and at the right limit at every breakpoint of either map but the last. c is drawn at the critical value, just above it and below it.
void value_dominated_gates(Rng &r, Tally &t, long long &checks) {
    // The maps agree at every knot. At arrival 3/2 the continuous suffix returns at 2,
    // while the suffix with the jump at 1 returns at 5/2.
    const ex::Map continuous{{0, 0, 0}, {1, 1, 1}, {2, 3, 3}};
    const ex::Map jumping{{0, 0, 0}, {1, 1, 2}, {2, 3, 3}};
    checks += 2;
    t.checks += 2;
    if (!ex::value_dominated(jumping, continuous, 0)) curve_fail(t, "continuous suffix should dominate jumping suffix");
    if (ex::value_dominated(continuous, jumping, 0)) curve_fail(t, "backward dominance missed a right-limit violation");

    for (int s = 0; s < 800; ++s) {
        const Q x0 = rq(r, 0, 5);
        const ex::Map L = random_map(r, x0, rq(r, 0, 10), 6);
        ex::Map M = random_map(r, s % 5 == 0 ? Q(x0 + Q(1, 2)) : Q(x0 - frac(r.uni(0, 4), 4)), rq(r, 0, 10), 6);
        if (s % 3 == 0) {  // M extended to the end of L, so that its domain often contains that of L
            if (M.back().x < L.back().x) M.push_back({L.back().x, M.back().right + rq(r, 0, 3), Q(0)}), M.back().right = M.back().at;
        }
        const bool contains = M.front().x <= L.front().x && M.back().x >= L.back().x;
        std::vector<Q> bp = knots_x(L);
        for (const auto &k : M) if (L.front().x < k.x && k.x < L.back().x) bp.push_back(k.x);
        std::sort(bp.begin(), bp.end());
        bp.erase(std::unique(bp.begin(), bp.end()), bp.end());
        std::optional<Q> crit;  // least L - M over the test points and right limits
        auto lmin = [&](const Q &v) { if (!crit || v < *crit) crit = v; };
        if (contains) {
            for (const Q &z : points(bp, L.front().x, L.back().x)) lmin(bval(L, z) - bval(M, z));
            for (std::size_t i = 0; i + 1 < bp.size(); ++i)
                lmin(extrapolate([&](const Q &y) -> Q { return bval(L, y) - bval(M, y); }, bp[i], bp[i + 1] - bp[i]));
        }
        const Q base = crit ? *crit : Q(0);
        for (Q c : {base, Q(base + Q(1, 1024)), Q(base - 1), Q(base + 3)}) {
            c.canonicalize();
            ++checks, ++t.checks;
            const bool brute = contains && c <= base;
            if (ex::value_dominated(L, M, c) != brute) {
                std::string m = "value_dominated c=" + c.get_str() + " brute=" + std::to_string(brute) + " L:";
                for (const auto &k : L) m += " (" + k.x.get_str() + "," + k.at.get_str() + "," + k.right.get_str() + ")";
                m += " M:";
                for (const auto &k : M) m += " (" + k.x.get_str() + "," + k.at.get_str() + "," + k.right.get_str() + ")";
                curve_fail(t, m);
            }
        }
    }
}

void curve_operation_gates(Tally &t) {
    Rng r{20261201ULL};
    long long ce = 0, cr = 0, cc = 0, cv = 0;
    const long long before = t.curve_mismatches;
    eval_gates(r, t, ce);
    restrict_lower_value_gates(r, t, cr);
    compose_gates(r, t, cc);
    value_dominated_gates(r, t, cv);
    std::cout << "curve operations: eval " << ce << ", restrict_lower_value " << cr << ", compose_maps " << cc << ", value_dominated " << cv
              << " checks, " << t.curve_mismatches - before << " mismatches\n";
}

// ---------- S: the split pass ----------

struct SplitTally {
    long long passes = 0, bad = 0, settings = 0, bad_settings = 0, dropped = 0, join_pruned = 0, negative_min = 0, crossing = 0, backward = 0, pairs = 0;
};

std::optional<Q> delta_of(const std::optional<Q> &m) { return m ? std::optional<Q>(*m < 0 ? Q(-*m) : Q(0)) : std::nullopt; }

// 7 split times for an instance: 0, the horizon end, a value below the first knot of the ATFs, a knot of an arc, a window opening, a window closing and a random rational.
std::vector<Q> split_times(Rng &r, const Data &d) {
    std::vector<Q> Ts{Q(0), Q(128), Q(-1)};
    const ex::ArcInput &a = d.arcs[static_cast<std::size_t>(r.uni(0, static_cast<int>(d.arcs.size()) - 1))];
    Ts.push_back(td::exact(a.xs[static_cast<std::size_t>(r.uni(0, static_cast<int>(a.xs.size()) - 1))]));
    std::vector<const ex::CustomerInput *> win;
    for (const auto &c : d.cust) if (c.window) win.push_back(&c);
    if (!win.empty()) {
        Ts.push_back(td::exact(win[static_cast<std::size_t>(r.uni(0, static_cast<int>(win.size()) - 1))]->window->first));
        Ts.push_back(td::exact(win[static_cast<std::size_t>(r.uni(0, static_cast<int>(win.size()) - 1))]->window->second));
    } else Ts.push_back(Q(64)), Ts.push_back(Q(96));
    Ts.push_back(frac(r.uni(0, 128 * 97), 97));
    return Ts;
}

// The split pass at each T on one setting. One no-dominance split pass at T = Ts[nodom] checks the minimum itself.
void split_check(const std::string &tag, const ex::Instance &I, const Brute &b, const ex::Duals &D, const std::vector<Q> &Ts, std::size_t nodom, Tally &t, SplitTally &st) {
    const Reference ref = reference(b, D);
    const ex::Result fw = ex::price(I, D);
    bool setting_bad = false;
    ++st.settings;
    auto mismatch = [&](const std::string &what) {
        ++t.min_mismatches, ++st.bad, setting_bad = true;
        if (st.bad <= 5) std::cerr << "SPLIT MISMATCH " << tag << ": " << what << '\n';
        stop_at_first_failure(t);
    };
    for (std::size_t k = 0; k < Ts.size(); ++k) {
        const std::string at = " at T=" + Ts[k].get_str();
        for (const bool dominance : {true, false}) {
            if (!dominance && k != nodom) continue;
            ex::Options o;
            o.dominance = dominance;
            o.split = Ts[k];
            ex::Result r;
            try {
                r = ex::price(I, D, o);
            } catch (const std::exception &e) {
                mismatch(std::string("exception") + at + ": " + e.what());
                continue;
            }
            ++t.checks, ++st.passes;
            st.crossing += r.counters.crossing, st.backward += r.counters.bw_created, st.pairs += r.counters.join_pairs;
            if (r.status != ex::Status::finished) { mismatch("not finished" + at); continue; }
            const bool dropped = r.counters.pruned > 0 || r.counters.join_pruned > 0 || r.counters.bw_pruned > 0;
            st.dropped += dropped, st.join_pruned += r.counters.join_pruned > 0;
            if (!dominance && (dropped || r.negative_count != ref.negatives)) mismatch("a split pass without dominance must drop nothing and find every negative route" + at);
            std::optional<Q> expected = ref.min;
            if (dropped && (!expected || *expected > 0)) expected = Q(0);
            if (r.min_rc != expected) { mismatch("min " + str(r.min_rc) + " expected " + str(expected) + at); continue; }
            if (delta_of(r.min_rc) != delta_of(fw.min_rc) && r.min_rc && fw.min_rc) mismatch("Delta differs from the forward pass" + at);
            if (r.min_rc && *r.min_rc < 0) {
                ++st.negative_min;
                auto it = ref.rc.find(r.best_route);
                if (it == ref.rc.end() || it->second != *r.min_rc) mismatch("best route does not re-evaluate to the minimum" + at);
            } else if (!dropped && r.min_rc) {
                auto it = ref.rc.find(r.best_route);
                if (it == ref.rc.end() || it->second != *r.min_rc) mismatch("best route does not re-evaluate to the minimum" + at);
            }
            std::set<std::vector<int>> seen;
            for (const auto &[route, rc] : r.negatives) {
                auto it = ref.rc.find(route);
                if (it == ref.rc.end() || it->second != rc || !seen.insert(route).second) { mismatch("negative route wrong or repeated" + at); break; }
            }
        }
    }
    st.bad_settings += setting_bad;
}

// The split pass without dominance at zero multipliers reports every feasible route, and the least duration it reports for a route is the duration of that route.
void split_enumeration(const std::string &tag, const ex::Instance &I, const Brute &b, int n, const Q &T, Tally &t, SplitTally &st) {
    std::map<std::vector<int>, Q> seen;
    ex::Options o;
    o.dominance = false;
    o.split = T;
    o.on_route = [&](const std::vector<int> &p, const Q &dur, const Q &) {
        auto it = seen.find(p);
        if (it == seen.end() || dur < it->second) seen[p] = dur;
    };
    ex::Duals zero;
    zero.pi.assign(n + 1, Q(0));
    ++t.checks, ++st.passes;
    try {
        ex::price(I, zero, o);
    } catch (const std::exception &e) {
        ++t.min_mismatches, ++st.bad;
        stop_at_first_failure(t);
        return;
    }
    if (seen != b.feasible) {
        ++t.min_mismatches, ++st.bad;
        if (st.bad <= 5) std::cerr << "SPLIT MISMATCH " << tag << " enumeration at T=" << T.get_str() << ": " << seen.size() << " routes, brute force " << b.feasible.size() << '\n';
        stop_at_first_failure(t);
    }
}

void split_gates(Tally &t) {
    // Hand-made cases: the 5 cases of G3 at their multipliers.
    {
        SplitTally st;
        const std::vector<std::pair<Data, ex::Duals>> cases = [] {
            std::vector<std::pair<Data, ex::Duals>> v;
            ex::Duals D;
            D.pi = {0, 0, 100, 100};
            v.push_back({right_limit_case(), D});
            D = {}, D.pi = {0, 0, 20, 0, 20}, D.cuts = {{1, 2, 3}}, D.sigma = {Q(-10)};
            v.push_back({cut_penalty_case(), D});
            D = {}, D.pi = {0, 1, 100};
            v.push_back({set_inclusion_case(), D});
            D = {}, D.pi = {0, 3, 0};
            v.push_back({depot_predecessor_case(), D});
            D = {}, D.pi = {0, 3, 5};
            v.push_back({two_cycle_case(), D});
            return v;
        }();
        int c = 0;
        for (const auto &[d, D] : cases) {
            const ex::Instance I = build(d);
            const Brute b = brute_force(d);
            std::vector<Q> Ts{Q(0), Q(100), Q(-1), Q(5), Q(6), Q(13), Q(2), Q(3), Q(11), Q(12), Q(21), Q(50)};
            ++c;
            split_check("split hand case " + std::to_string(c), I, b, D, Ts, static_cast<std::size_t>(c), t, st);
        }
        std::cout << "split hand-made: 5 cases, " << st.passes << " passes, " << st.bad << " mismatches on " << st.bad_settings << " cases\n";
    }
    // Random block: the instances of G3 with new multipliers, 10 settings per instance.
    {
        SplitTally st;
        for (int seed = 1; seed <= 48; ++seed) {
            Rng r{static_cast<std::uint64_t>(seed) * 1000003ULL};
            const int n = 4 + seed % 4;
            const Data d = random_instance(r, n, seed % 3 != 0, seed % 2 == 0);
            const ex::Instance I = build(d);
            const Brute b = brute_force(d);
            Rng rs{static_cast<std::uint64_t>(seed) * 6700417ULL};
            const std::vector<Q> Ts = split_times(rs, d);
            const std::string tag = "split seed " + std::to_string(seed);
            for (std::size_t k = 0; k < Ts.size(); ++k) split_enumeration(tag, I, b, n, Ts[k], t, st);
            for (int s = 0; s < 10; ++s) split_check(tag + " setting " + std::to_string(s), I, b, random_duals(rs, n), Ts, static_cast<std::size_t>(s) % Ts.size(), t, st);
        }
        std::cout << "split random: 48 instances, " << st.settings << " settings, " << st.passes << " passes (" << st.crossing << " crossing labels, "
                  << st.backward << " backward labels, " << st.pairs << " join pairs), dropped on " << st.dropped << " passes (join bound on " << st.join_pruned
                  << "), " << st.negative_min << " negative minima, " << st.bad << " mismatches on " << st.bad_settings << " settings\n";
    }
    // Bound block: the instances of the bound gate (positive demands, binding capacity), multipliers scaled to the threshold as there.
    {
        SplitTally st;
        for (int seed = 1; seed <= 96; ++seed) {
            Rng r{static_cast<std::uint64_t>(seed) * 2654435761ULL};
            const int n = 4 + seed % 4;
            Data d = random_instance(r, n, seed % 3 != 0, seed % 2 == 0);
            const long long factor = seed % 3 == 0 ? 2 + seed % 2 : 1;
            long long total = 0, largest = 0;
            for (ex::CustomerInput &c : d.cust) {
                c.demand = factor * r.uni(1, 3);
                total += c.demand, largest = std::max(largest, c.demand);
                if (r.coin(30)) c.window.reset();
            }
            d.cap = std::max(largest, static_cast<long long>(r.uni(static_cast<int>(largest), static_cast<int>(std::max(largest, total - 1)))));
            if (factor > 1 && r.coin(50)) d.cap += factor - 1;
            const ex::Instance I = build(d);
            const Brute b = brute_force(d);
            Rng rs{static_cast<std::uint64_t>(seed) * 40503ULL};
            const std::vector<Q> Ts = split_times(rs, d);
            const std::string tag = "split bound seed " + std::to_string(seed);
            for (int s = 0; s < 8; ++s) {
                ex::Duals D = random_duals(rs, n);
                if (s % 3 == 1)
                    for (int v = 1; v <= n; ++v)
                        if (rs.coin(70)) D.pi[v] = 0;
                const std::array<Q, 4> eps{Q(1, 64), Q(1, 1024), Q(0), Q(-1, 64)};
                scale_to_threshold(b, D, eps[s % 4]);
                split_check(tag + " setting " + std::to_string(s), I, b, D, Ts, static_cast<std::size_t>(s) % Ts.size(), t, st);
            }
        }
        std::cout << "split bound: 96 instances, " << st.settings << " settings, " << st.passes << " passes (" << st.crossing << " crossing labels, "
                  << st.backward << " backward labels, " << st.pairs << " join pairs), dropped on " << st.dropped << " passes (join bound on " << st.join_pruned
                  << "), " << st.negative_min << " negative minima, " << st.bad << " mismatches on " << st.bad_settings << " settings\n";
    }
}

// ---------- B: the backward bound of the split pass ----------

struct BoundTally {
    long long instances = 0, zero_demand = 0, settings = 0, passes = 0, bad = 0, bad_settings = 0, negative_min = 0, inert = 0;
    // Per value of the option (0, 1, 2): backward labels created, passes that dropped a backward label, backward labels dropped, passes where the backward bound was the only drop.
    std::array<long long, 3> created{}, dropping{}, dropped{}, alone{};
    long long audits = 0, values = 0, truncated = 0, violations = 0, violating_settings = 0;
    long long calibrated = 0, calibrated_whole = 0, calibration_misses = 0;
};

// Audit of the backward bound on 1 pass. For each crossing label F that was alive at the end of the forward half, each backward label S dropped by the bound, and each sequence W of customers such that F, W, S is elementary, within the capacity and on allowed arcs, the value that the join would compute is recomputed with the leg code alone. The crossing map of F is rebuilt from its path (each earlier label keeps the departures whose ready time is at most T, the last one those whose ready time is at least T), then extended through W, through S and back to the depot. A value below 0 is a violation: the bound dropped a label that holds a negative value. The sequences W are taken by increasing length, and the audit stops after limit values.
struct Audit {
    const ex::Instance &I;
    const ex::Duals &D;
    const Q &T;
    const std::vector<std::vector<int>> &dropped;
    long long limit;
    std::set<std::pair<int, int>> forb;
    std::vector<ex::Bits> sets;
    std::vector<long long> loads;
    long long values = 0, violations = 0;
    bool truncated = false, inconsistent = false;

    Audit(const ex::Instance &I, const ex::Duals &D, const Q &T, const std::vector<std::vector<int>> &dropped, long long limit)
        : I(I), D(D), T(T), dropped(dropped), limit(limit), forb(D.forbidden.begin(), D.forbidden.end()) {
        for (const auto &S : dropped) {
            ex::Bits b;
            long long q = 0;
            for (int x : S) b[static_cast<std::size_t>(x)] = true, q += I.dem[static_cast<std::size_t>(x)];
            sets.push_back(b), loads.push_back(q);
        }
    }
    bool ok(int i, int j) const { return I.a(i, j) && !forb.count({i, j}); }

    // The value of the join for the crossing label of path F and map h at its last vertex, and the customers W then S after it. None when no departure of h can run them.
    std::optional<Q> join_value(const std::vector<int> &F, const std::vector<int> &W, const std::vector<int> &S, ex::Map h, int last) const {
        int v = last;
        for (int x : S) {
            if (!ex::extend_curve(I, h, v, x)) return std::nullopt;
            v = x;
        }
        if (!ex::extend_curve(I, h, v, 0)) return std::nullopt;
        std::vector<int> route = F;
        route.insert(route.end(), W.begin(), W.end());
        route.insert(route.end(), S.begin(), S.end());
        Q rc = ex::min_duration(h);
        for (int x : route) rc -= D.pi[static_cast<std::size_t>(x)];
        for (std::size_t c = 0; c < D.cuts.size(); ++c) {
            int hits = 0;
            for (int x : route) hits += x == D.cuts[c][0] || x == D.cuts[c][1] || x == D.cuts[c][2];
            if (hits >= 2) rc -= D.sigma[c];
        }
        return rc;
    }

    void value(const std::vector<int> &F, const std::vector<int> &W, const std::vector<int> &S, const ex::Map &h, int last) {
        const std::optional<Q> rc = join_value(F, W, S, h, last);
        if (!rc) return;
        ++values;
        if (*rc < 0) ++violations;
        if (values >= limit) truncated = true;
    }

    void walk(const std::vector<int> &F, std::vector<int> &W, ex::Bits used, long long load, const ex::Map &g, int last, std::size_t depth) {
        if (truncated) return;
        if (W.size() == depth) {
            for (std::size_t k = 0; k < dropped.size() && !truncated; ++k) {
                if ((used & sets[k]).any() || load + loads[k] > I.cap || !ok(last, dropped[k].front())) continue;
                value(F, W, dropped[k], g, last);
            }
            return;
        }
        for (int x = 1; x <= I.n; ++x) {
            const std::size_t ux = static_cast<std::size_t>(x);
            if (used[ux] || load + I.dem[ux] > I.cap || !ok(last, x)) continue;
            ex::Map h = g;
            if (!ex::extend_curve(I, h, last, x)) continue;
            ex::Bits u2 = used;
            u2[ux] = true;
            W.push_back(x);
            walk(F, W, u2, load + I.dem[ux], h, x, depth);
            W.pop_back();
        }
    }

    struct Start {
        const std::vector<int> *path;
        ex::Map f;
        ex::Bits used;
        long long load;
        int last;
    };

    // The crossing map of each crossing label, rebuilt from its path.
    std::vector<Start> rebuild(const std::vector<std::vector<int>> &crossing) {
        std::vector<Start> starts;
        for (const auto &F : crossing) {
            Start s{&F, ex::initial_curve(I), {}, 0, 0};
            if (F.empty()) ex::restrict_lower_value(s.f, T);
            else td::restrict_upper(s.f, T);
            for (std::size_t k = 0; k < F.size() && !s.f.empty(); ++k) {
                const std::size_t x = static_cast<std::size_t>(F[k]);
                if (!ex::extend_curve(I, s.f, s.last, F[k])) { s.f.clear(); break; }
                if (k + 1 < F.size()) td::restrict_upper(s.f, T);
                else ex::restrict_lower_value(s.f, T);
                s.used[x] = true, s.load += I.dem[x], s.last = F[k];
            }
            if (s.f.empty()) { inconsistent = true; continue; }  // the pass reported a crossing label that has no crossing departure
            starts.push_back(std::move(s));
        }
        return starts;
    }

    void run(const std::vector<std::vector<int>> &crossing) {
        const std::vector<Start> starts = rebuild(crossing);
        if (dropped.empty()) return;
        for (std::size_t depth = 0; depth < static_cast<std::size_t>(I.n) && !truncated; ++depth)
            for (const Start &s : starts) {
                std::vector<int> W;
                walk(*s.path, W, s.used, s.load, s.f, s.last, depth);
            }
    }

    // Calibration of the audit against the pass, for a pass without dominance. reported holds, for each route that the pass computed, the reduced costs that it reported for it. For each crossing label F and each reported route that starts with the path of F and has at least 1 customer after it, the value that the audit computes for F and the rest of the route, when there is one, must be among the values reported for that route. Returns the number of values compared and adds to misses those that the pass did not report.
    long long calibrate(const std::vector<std::vector<int>> &crossing, const std::map<std::vector<int>, std::set<Q>> &reported, long long &misses) {
        long long compared = 0;
        for (const Start &s : rebuild(crossing))
            for (const auto &[route, rcs] : reported) {
                const std::vector<int> &F = *s.path;
                if (route.size() <= F.size() || !std::equal(F.begin(), F.end(), route.begin())) continue;
                const std::vector<int> S(route.begin() + static_cast<long>(F.size()), route.end());
                const std::optional<Q> rc = join_value(F, {}, S, s.f, s.last);
                if (!rc) continue;
                ++compared;
                if (!rcs.count(*rc)) ++misses;
            }
        return compared;
    }

    // The audit against the brute force, for a split time below every departure: the only crossing label is the depot label with every departure, so the value that the audit computes for it and a route must be the reduced cost of the route. Returns the number of routes compared and adds the differences to misses.
    long long calibrate_whole(const std::vector<std::vector<int>> &crossing, const Reference &ref, long long &misses) {
        if (crossing.size() != 1 || !crossing[0].empty()) return ++misses, 0;
        const std::vector<Start> starts = rebuild(crossing);
        if (starts.size() != 1) return ++misses, 0;
        long long compared = 0;
        for (const auto &[route, rc] : ref.rc) {
            ++compared;
            if (join_value({}, {}, route, starts[0].f, 0) != std::optional<Q>(rc)) ++misses;
        }
        return compared;
    }
};

// One instance of the block. kind 0 is random_instance as it is (demands 0 to 3, so that some instances have a zero demand and the bound has its knapsack term only), with demands of at least 1 from 8 customers on to keep the brute force small. kinds 1 and 2 have positive demands, a common factor on some instances and a binding capacity, as the bound gate, with at most 5 units above the largest demand from 8 customers on.
Data bound_instance(Rng &r, int seed, int n) {
    Data d = random_instance(r, n, seed % 4 != 0, seed % 2 == 0);
    if (seed % 3 == 0) {
        if (n >= 8)
            for (ex::CustomerInput &c : d.cust) c.demand = std::max<long long>(c.demand, 1);
        return d;
    }
    const long long factor = seed % 6 == 1 ? 2 + seed % 2 : 1;
    long long total = 0, largest = 0;
    for (ex::CustomerInput &c : d.cust) {
        c.demand = factor * r.uni(1, 3);
        total += c.demand, largest = std::max(largest, c.demand);
        if (r.coin(30)) c.window.reset();
    }
    long long top = std::max(largest, total - 1);
    if (n >= 8) top = std::min(top, largest + 5 * factor);
    d.cap = r.uni(static_cast<int>(largest), static_cast<int>(top));
    if (factor > 1 && r.coin(50)) d.cap += factor - 1;
    return d;
}

// The multipliers of setting s: random ones, random ones scaled to the threshold (minimum just below 0, at 0, just above 0), ones with strongly negative entries, and large ones (many negative routes), the last 2 scaled to the threshold half of the time.
ex::Duals bound_duals(Rng &r, const Brute &b, int n, int s) {
    ex::Duals D = random_duals(r, n);
    const std::array<Q, 4> eps{Q(1, 64), Q(1, 1024), Q(0), Q(-1, 64)};
    const Q e = eps[static_cast<std::size_t>(r.uni(0, 3))];
    if (s % 4 == 1) scale_to_threshold(b, D, e);
    if (s % 4 == 2) {
        for (int v = 1; v <= n; ++v)
            if (r.coin(40)) D.pi[static_cast<std::size_t>(v)] = Q(-r.uni(1, 300));
        if (r.coin(50)) scale_to_threshold(b, D, e);
    }
    if (s % 4 == 3) {
        for (int v = 1; v <= n; ++v) D.pi[static_cast<std::size_t>(v)] *= 3;
        if (r.coin(50)) scale_to_threshold(b, D, e);
    }
    return D;
}

// A chain instance, on which the backward bound is tight. The customers are taken in a random order p_1, ..., p_n and every travel time is constant. The arc from the depot to p_1 and the arcs (p_i, p_i+1) are the shortest arcs out of their tail, the arcs into p_1 are long, there is no window, and waiting is never needed. The multiplier of a customer is its service time plus the travel time of its arc on the route p_1, ..., p_n, 0 (own), plus an equal share of the travel time from the depot to p_1 (first) minus rc. This route then has the reduced cost rc, and every customer is worth visiting after any other. The bound of the backward label of (p_j, ..., p_n) is then exactly rc: a bound larger by any amount drops a label that the minimum needs when rc < 0. With unit set, every demand is 1 and the capacity is n (tables on), else every demand is 0 (knapsack term only).
Data chain_instance(Rng &r, int n, bool unit, std::vector<int> &order, std::vector<double> &own, double &first) {
    Data d;
    d.cap = n, d.lo = 0, d.hi = 128;
    order.clear();
    for (int v = 1; v <= n; ++v) order.push_back(v);
    for (int k = n - 1; k > 0; --k) std::swap(order[static_cast<std::size_t>(k)], order[static_cast<std::size_t>(r.uni(0, k))]);
    std::vector<int> pos(static_cast<std::size_t>(n) + 1, 0);
    for (int k = 0; k < n; ++k) pos[static_cast<std::size_t>(order[static_cast<std::size_t>(k)])] = k;
    own.assign(static_cast<std::size_t>(n) + 1, 0), first = 0;
    for (int v = 1; v <= n; ++v) {
        ex::CustomerInput c;
        c.service = r.uni(0, 2);
        c.demand = unit ? 1 : 0;
        own[static_cast<std::size_t>(v)] = c.service;
        d.cust.push_back(c);
    }
    auto constant = [&](int i, int j, double tt) { d.arcs.push_back(arc(i, j, {0, 128}, {tt, 128 + tt})); };
    for (int i = 0; i <= n; ++i)
        for (int j = 0; j <= n; ++j) {
            if (i == j) continue;
            double tt;
            if (j == 0) tt = r.uni(4, 6);                                          // back to the depot
            else if (i == 0) tt = pos[static_cast<std::size_t>(j)] == 0 ? r.uni(8, 10) : r.uni(14, 18);  // the depot is far, p_1 is its nearest customer
            else if (pos[static_cast<std::size_t>(j)] == pos[static_cast<std::size_t>(i)] + 1) tt = r.uni(1, 3);  // the chain
            else tt = r.uni(12, 16);
            if (i == 0 && pos[static_cast<std::size_t>(j)] == 0) first = tt;
            if ((j == 0 && pos[static_cast<std::size_t>(i)] == n - 1) || (i != 0 && j != 0 && pos[static_cast<std::size_t>(j)] == pos[static_cast<std::size_t>(i)] + 1)) own[static_cast<std::size_t>(i)] += tt;
            constant(i, j, tt);
        }
    return d;
}

// The checks of 1 setting (an instance and multipliers) at each of its split times, with the option at 0, 1 and 2.
void bound_setting(Tally &t, BoundTally &bt, const ex::Instance &I, const ex::Duals &D, const Reference &ref, const std::vector<Q> &Ts, const std::string &tag, int s, int n) {
    bool setting_bad = false, setting_violates = false;
    ++bt.settings;
    auto mismatch = [&](const std::string &what) {
        ++t.min_mismatches, ++bt.bad, setting_bad = true;
        if (bt.bad <= 5) std::cerr << "BOUND MISMATCH " << tag << ": " << what << '\n';
        stop_at_first_failure(t);
    };
    for (std::size_t k = 0; k < Ts.size(); ++k) {
        const std::string at = " at T=" + Ts[k].get_str();
        std::optional<Q> delta0;
        for (int mode = 0; mode <= 2; ++mode) {
            const bool audited = mode > 0 && (k == static_cast<std::size_t>(s) % Ts.size() || k == static_cast<std::size_t>(s + 3) % Ts.size());
            std::vector<std::vector<int>> crossing, drops;
            ex::Options o;
            o.split = Ts[k];
            o.backward_bound = mode;
            if (audited) {
                o.on_crossing = [&](const std::vector<int> &p) { crossing.push_back(p); };
                o.on_backward_drop = [&](const std::vector<int> &p) { drops.push_back(p); };
            }
            const std::string in = at + " option " + std::to_string(mode);
            ex::Result res;
            try {
                res = ex::price(I, D, o);
            } catch (const std::exception &e) {
                mismatch(std::string("exception") + in + ": " + e.what());
                continue;
            }
            ++t.checks, ++bt.passes;
            const std::size_t m = static_cast<std::size_t>(mode);
            const ex::Counters &c = res.counters;
            bt.created[m] += c.bw_created, bt.dropping[m] += c.bw_pruned > 0, bt.dropped[m] += c.bw_pruned;
            bt.alone[m] += c.bw_pruned > 0 && c.pruned == 0 && c.join_pruned == 0;
            if (res.status != ex::Status::finished) { mismatch("not finished" + in); continue; }
            if (mode == 0 && c.bw_pruned != 0) mismatch("a backward label was dropped with the option off" + in);
            if (c.bw_pruned < 0 || c.bw_pruned > c.bw_created) mismatch("more backward labels dropped than created" + in);
            const bool dropped = c.pruned > 0 || c.join_pruned > 0 || c.bw_pruned > 0;
            std::optional<Q> expected = ref.min;
            if (dropped && (!expected || *expected > 0)) expected = Q(0);
            if (res.min_rc != expected) { mismatch("min " + str(res.min_rc) + " expected " + str(expected) + in); continue; }
            if (mode == 0) delta0 = delta_of(res.min_rc);
            else if (res.min_rc && delta0 && delta_of(res.min_rc) != delta0) mismatch("Delta depends on the option" + in);
            if (res.min_rc && *res.min_rc < 0) {
                bt.negative_min += mode > 0;
                auto it = ref.rc.find(res.best_route);
                if (it == ref.rc.end() || it->second != *res.min_rc) mismatch("best route does not re-evaluate to the minimum" + in);
            }
            std::set<std::vector<int>> seen;
            for (const auto &[route, rc] : res.negatives) {
                auto it = ref.rc.find(route);
                if (it == ref.rc.end() || it->second != rc || !seen.insert(route).second) { mismatch("negative route wrong or repeated" + in); break; }
            }
            if (audited) {
                if (static_cast<long long>(drops.size()) != c.bw_pruned || static_cast<long long>(crossing.size()) > c.crossing)
                    t.fail(tag + " the hooks of the backward bound disagree with the counters" + in);
                Audit a(I, D, Ts[k], drops, 1500);
                a.run(crossing);
                ++bt.audits, bt.values += a.values, bt.truncated += a.truncated, bt.violations += a.violations;
                if (a.inconsistent) t.fail(tag + " a crossing label reported by the pass has no crossing departure" + in);
                if (a.violations > 0) {
                    setting_violates = true;
                    t.audit_violations += a.violations;
                    if (bt.violating_settings < 5) std::cerr << "BOUND AUDIT " << tag << in << ": " << a.violations << " negative values behind dropped labels\n";
                    stop_at_first_failure(t);
                }
            }
        }
    }
    // Without dominance the option does nothing: no drop, the minimum itself and every negative route. The same pass calibrates the audit: the values that the audit computes must be values that the pass reported, and at a split time below every departure (Ts[2] = -1) they must be the reduced costs of the brute force.
    if (n <= 6) {
        for (int whole = 0; whole <= 1; ++whole) {
            const Q &Tc = whole ? Ts[2] : Ts[static_cast<std::size_t>(s) % Ts.size()];
            std::vector<std::vector<int>> crossing;
            std::map<std::vector<int>, std::set<Q>> reported;
            ex::Options o;
            o.dominance = false;
            o.split = Tc;
            o.backward_bound = 1 + s % 2;
#ifndef KAYROS_EXACT_MUTANT_TEST  // the mutation check counts minima and audit violations only
            o.on_crossing = [&](const std::vector<int> &p) { crossing.push_back(p); };
            o.on_route = [&](const std::vector<int> &route, const Q &, const Q &rc) { reported[route].insert(rc); };
#endif
            const ex::Result res = ex::price(I, D, o);
            ++t.checks, ++bt.inert;
            if (res.status != ex::Status::finished || res.counters.bw_pruned != 0 || res.counters.pruned != 0 || res.counters.join_pruned != 0 || res.min_rc != ref.min || res.negative_count != ref.negatives)
                mismatch("without dominance the option must drop nothing and the pass must find the minimum and every negative route");
#ifndef KAYROS_EXACT_MUTANT_TEST
            const std::vector<std::vector<int>> none;
            Audit a(I, D, Tc, none, 0);
            long long misses = 0;
            bt.calibrated += a.calibrate(crossing, reported, misses);
            if (whole) bt.calibrated_whole += a.calibrate_whole(crossing, ref, misses);
            bt.calibration_misses += misses;
            if (misses > 0 || a.inconsistent) t.fail(tag + " the audit computes a value that the pass without dominance does not report, at T=" + Tc.get_str());
#endif
        }
    }
    bt.bad_settings += setting_bad, bt.violating_settings += setting_violates;
}

void print_bound_tally(const std::string &name, const BoundTally &bt) {
    std::cout << name << ": " << bt.instances << " instances (" << bt.zero_demand << " with a zero demand), " << bt.settings << " settings, " << bt.passes << " passes, " << bt.inert
              << " passes without dominance\n";
    for (std::size_t m = 0; m <= 2; ++m)
        std::cout << name << " option " << m << ": " << bt.created[m] << " backward labels created, " << bt.dropped[m] << " dropped on " << bt.dropping[m] << " passes, the only drop on " << bt.alone[m]
                  << " passes\n";
    std::cout << name << ": " << bt.negative_min << " negative minima with the option on, " << bt.bad << " mismatches on " << bt.bad_settings << " settings\n";
    std::cout << name << " audit: " << bt.audits << " passes audited, " << bt.values << " values recomputed, " << bt.truncated << " audits stopped at their limit, " << bt.violations << " violations on "
              << bt.violating_settings << " settings\n";
    std::cout << name << " audit calibration: " << bt.calibrated << " values found among those of the pass without dominance, " << bt.calibrated_whole << " routes equal to the brute force at a split time below every departure, "
              << bt.calibration_misses << " misses\n";
}

void backward_bound_gates(Tally &t) {
    // The seeds, 1 to 240 unless KAYROS_EXACT_BOUND_SEEDS gives "first last".
    int first = 1, last = 240;
    if (const char *e = std::getenv("KAYROS_EXACT_BOUND_SEEDS")) {
        std::istringstream range(e);
        if (!(range >> first) || first < 1)
            throw std::invalid_argument("KAYROS_EXACT_BOUND_SEEDS must contain one or two positive integers");
        last = first;
        if (!range.eof() && !std::isspace(static_cast<unsigned char>(range.peek())))
            throw std::invalid_argument("KAYROS_EXACT_BOUND_SEEDS must separate seeds with whitespace");
        range >> std::ws;
        if (!range.eof()) {
            if (!(range >> last) || last < first)
                throw std::invalid_argument("KAYROS_EXACT_BOUND_SEEDS requires first <= last");
            range >> std::ws;
            if (!range.eof()) throw std::invalid_argument("unexpected text in KAYROS_EXACT_BOUND_SEEDS");
        }
    }
    BoundTally bt;
    for (long long index = first; index <= last; ++index) {
        const int seed = static_cast<int>(index);
        Rng r{static_cast<std::uint64_t>(seed) * 7046029254386353131ULL};
        const int n = 5 + seed % 5;  // 5 to 9 customers
        const Data d = bound_instance(r, seed, n);
        const ex::Instance I = build(d);
        const Brute b = brute_force(d);
        ++bt.instances;
        bool zero = false;
        for (const ex::CustomerInput &c : d.cust) zero = zero || c.demand == 0;
        bt.zero_demand += zero;
        const std::vector<Q> Ts = split_times(r, d);
        for (int s = 0; s < 8; ++s) {
            const ex::Duals D = bound_duals(r, b, n, s);
            bound_setting(t, bt, I, D, reference(b, D), Ts, "backward bound seed " + std::to_string(seed) + " setting " + std::to_string(s), s, n);
        }
    }
    std::cout << "backward bound: seeds " << first << " to " << last << '\n';
    print_bound_tally("backward bound", bt);
    // The chain instances, 1 for 4 seeds of the range, 5 to 8 customers. Setting s gives the route of the chain the reduced cost rc[s].
    BoundTally ct;
    const std::array<Q, 6> rcs{Q(-1), Q(-1, 2), Q(-1, 64), Q(0), Q(1, 2), Q(-3)};
    long long tight = 0;
    for (long long index = first; index <= last; ++index) {
        const int seed = static_cast<int>(index);
        if (seed % 4 != 0) continue;
        Rng r{static_cast<std::uint64_t>(seed) * 0x9E3779B97F4A7C15ULL + 7};
        const int n = 5 + (seed / 4) % 4;
        std::vector<int> order;
        std::vector<double> own;
        double head = 0;
        const Data d = chain_instance(r, n, (seed / 4) % 2 == 1, order, own, head);
        const ex::Instance I = build(d);
        const Brute b = brute_force(d);
        ++ct.instances, ct.zero_demand += d.cust[0].demand == 0;
        const std::vector<Q> Ts = split_times(r, d);
        for (std::size_t s = 0; s < rcs.size(); ++s) {
            ex::Duals D;
            D.pi.assign(static_cast<std::size_t>(n) + 1, Q(0));
            for (int v = 1; v <= n; ++v) D.pi[static_cast<std::size_t>(v)] = Q(own[static_cast<std::size_t>(v)]) + (Q(head) - rcs[s]) / n;
            const Reference ref = reference(b, D);
            auto it = ref.rc.find(order);
            if (it == ref.rc.end() || it->second != rcs[s]) t.fail("chain seed " + std::to_string(seed) + ": the route of the chain does not have the reduced cost of the setting");
            tight += ref.min && *ref.min == rcs[s];
            bound_setting(t, ct, I, D, ref, Ts, "chain seed " + std::to_string(seed) + " setting " + std::to_string(s), static_cast<int>(s), n);
        }
    }
    const long long seeds = static_cast<long long>(last) - first + 1;
    const long long chain_seeds = last / 4 - (first - 1) / 4;
    if (bt.instances != seeds || bt.settings != 8 * seeds ||
        ct.instances != chain_seeds || ct.settings != 6 * chain_seeds)
        t.fail("backward-bound gate did not execute all requested instances and settings");
    if (first == 1 && last == 240 && (bt.negative_min == 0 || bt.dropped[2] == 0 || tight == 0))
        t.fail("standard backward-bound campaign did not exercise negatives, drops and tight chain optima");
    print_bound_tally("chain", ct);
    std::cout << "chain: the route of the chain is the minimum on " << tight << " settings\n";
}

// A limit stops the split pass in either half or in the join: status unresolved, no minimum, the limit reported, and every negative route returned is genuine.
void split_limit_gates(Tally &t) {
    long long stopped = 0, by_label = 0, by_memory = 0, by_time = 0;
    for (int seed = 1; seed <= 12; ++seed) {
        Rng r{static_cast<std::uint64_t>(seed) * 104729ULL};
        const int n = 5 + seed % 3;
        const Data d = random_instance(r, n, seed % 2 == 0, seed % 3 == 0);
        const ex::Instance I = build(d);
        const Brute b = brute_force(d);
        for (int s = 0; s < 10; ++s) {
            const ex::Duals D = random_duals(r, n);
            const Reference ref = reference(b, D);
            for (const bool dominance : {true, false}) {
                ex::Options o;
                o.dominance = dominance;
                o.split = frac(r.uni(0, 128 * 7), 7);
                const ex::Result full = ex::price(I, D, o);
                const long long labels = full.counters.created + full.counters.bw_created;
                if (labels < 2) continue;
                o.label_limit = r.uni(1, static_cast<int>(labels) - 1);
                const ex::Result res = ex::price(I, D, o);
                ++t.checks, ++stopped, ++by_label;
                if (res.status != ex::Status::unresolved || res.min_rc || !res.best_route.empty() || res.stop != ex::Stop::label_limit)
                    t.fail("a split pass stopped by its label limit must be unresolved without a minimum and report the label limit");
                if (res.level < 1 || res.level > n + 1) t.fail("a stopped split pass must report a level from 1 to n + 1");
                const ex::Phase half = o.label_limit <= full.counters.created ? ex::Phase::forward : ex::Phase::backward;
                if (res.phase != half) t.fail("a split pass stopped by its label limit must report the half that was running");
                for (const auto &[route, rc] : res.negatives) {
                    auto it = ref.rc.find(route);
                    if (it == ref.rc.end() || it->second != rc) t.fail("a stopped split pass returned a wrong negative route");
                }
            }
        }
    }
    // Memory and time limits read in the backward half or the join. On instances without windows or loads, a split pass without dominance at T = 0 creates its labels in the backward half.
    for (int seed = 1; seed <= 12; ++seed) {
        Rng r{static_cast<std::uint64_t>(seed) * 7919ULL};
        const int n = 6 + seed % 2;
        Data d = random_instance(r, n, seed % 2 == 0, seed % 3 == 0);
        d.cap = n, d.lo = 0, d.hi = 128, d.close.reset();
        for (ex::CustomerInput &c : d.cust) c.window.reset(), c.demand = 0;
        const ex::Instance I = build(d);
        const ex::Duals D = random_duals(r, n);
        ex::Options o;
        o.dominance = false;
        o.split = Q(0);
        const ex::Result free = ex::price(I, D, o);
        o.memory_limit = 1LL << 62;
        const ex::Result high = ex::price(I, D, o);
        ++t.checks;
        if (high.status != free.status || high.min_rc != free.min_rc || high.counters.bw_created != free.counters.bw_created)
            t.fail("a memory limit that does not trip changed the split pass");
        if (free.counters.bw_created < 256) continue;
        o.memory_limit = 1;
        const ex::Result res = ex::price(I, D, o);
        ++by_memory, ++stopped;
        if (res.status != ex::Status::unresolved || res.min_rc || res.stop != ex::Stop::memory_limit || res.counters.bw_created != 256 || res.phase != ex::Phase::backward)
            t.fail("a split pass stopped by its memory limit must be unresolved without a minimum, at its 256th backward label, in the backward half");
        ex::Options timed;
        timed.dominance = false;
        timed.split = Q(0);
        timed.time_limit = 1e-12;
        const ex::Result late = ex::price(I, D, timed);
        ++by_time, ++stopped;
        if (late.status != ex::Status::unresolved || late.min_rc || late.stop != ex::Stop::time_limit || late.counters.bw_created != 256)
            t.fail("a split pass stopped by its time limit must be unresolved without a minimum, at its 256th backward label");
    }
    if (by_memory == 0) t.fail("no split pass reached 256 backward labels, the limits of the backward half were never read");
    // A cap on the list of negative routes. Without dominance the split pass finds every negative route, so with a cap of 2 it returns the first 2 distinct ones with their exact reduced costs, and negative_count is at least the number of distinct negative routes.
    long long capped = 0;
    for (int seed = 1; seed <= 12; ++seed) {
        Rng r{static_cast<std::uint64_t>(seed) * 15485863ULL};
        const int n = 5 + seed % 3;
        const Data d = random_instance(r, n, seed % 2 == 0, seed % 3 == 0);
        const ex::Instance I = build(d);
        const Brute b = brute_force(d);
        for (int s = 0; s < 5; ++s) {
            const ex::Duals D = random_duals(r, n);
            const Reference ref = reference(b, D);
            ex::Options o;
            o.dominance = false;
            o.split = frac(r.uni(0, 128 * 7), 7);
            o.negative_cap = 2;
            const ex::Result res = ex::price(I, D, o);
            ++t.checks;
            std::set<std::vector<int>> seen;
            bool ok = res.negatives.size() == static_cast<std::size_t>(std::min<long long>(2, ref.negatives)) && res.negative_count >= ref.negatives;
            for (const auto &[route, rc] : res.negatives) {
                auto it = ref.rc.find(route);
                ok = ok && it != ref.rc.end() && it->second == rc && seen.insert(route).second;
            }
            if (!ok) t.fail("a split pass with a cap of 2 negative routes must return the first 2 distinct ones, exact, and count at least all of them");
            capped += ref.negatives > 2;
        }
    }
    std::cout << "split negative cap: " << capped << " settings with more negative routes than the cap\n";
    // A stop inside the join. The forward half reads its limits at every 256th label, the backward half at every 256th backward label, the join at every 4,096th pair. On a setting where both halves create fewer than 256 labels and the join examines at least 4,096 pairs, a time limit far below the time of the pass stops it at the 4,096th pair, in the join.
    long long join_stops = 0;
    for (int seed = 1; seed <= 400 && join_stops < 5; ++seed) {
        Rng r{static_cast<std::uint64_t>(seed) * 9176ULL};
        const int n = 5 + seed % 3;
        const Data d = random_instance(r, n, seed % 2 == 0, seed % 3 == 0);
        const ex::Instance I = build(d);
        const ex::Duals D = random_duals(r, n);
        for (const bool dominance : {false, true}) {
            ex::Options o;
            o.dominance = dominance;
            o.split = frac(r.uni(0, 128 * 5), 5);
            const ex::Result full = ex::price(I, D, o);
            if (full.counters.created >= 256 || full.counters.bw_created >= 256 || full.counters.join_pairs < 4096) continue;
            o.time_limit = 1e-12;
            const ex::Result res = ex::price(I, D, o);
            ++t.checks, ++join_stops;
            if (res.status != ex::Status::unresolved || res.min_rc || !res.best_route.empty() || res.stop != ex::Stop::time_limit
                || res.phase != ex::Phase::join || res.counters.join_pairs != 4096)
                t.fail("a split pass stopped in the join must be unresolved without a minimum or a best route, in the phase join, at its 4,096th pair");
        }
    }
    if (join_stops == 0) t.fail("no setting reached the 4,096th pair of the join with fewer than 256 labels in each half");
    std::cout << "split join stops: " << join_stops << " passes stopped in the join\n";
    std::cout << "split limits: " << stopped << " stopped passes (" << by_label << " by labels, " << by_memory << " by memory, " << by_time << " by time)\n";
}


// ---------- J: audit of the join of the split pass ----------
//
// A reference of the split pass in which no label is dropped, built in the test from the public curve operations and the public fields of the Instance: the restricted and crossing parts of every elementary path from the depot, the backward map of every elementary suffix to the end depot, and every pair of the join (a crossing label at u, a backward label whose first customer v follows u by an arc, disjoint, within the capacity, with a nonempty composition). It does not depend on the multipliers, so it is built once per instance and split time. For each setting the test knows the duration and the reduced cost of every computation, and the lower bound of every pair as the header states it: min_duration - p + cp of the crossing label, plus mt(u, v), plus min_duration - p + cp of the backward label.
//
// Checks of one setting, with the computations that the pass reports through on_route.
// - inclusion: the reported computations are, as a multiset, within the completions of the reference and its pairs whose bound is below 0 (all pairs without dominance). A pass with dominance only removes labels, so this holds on every setting. A join that keeps a pair whose bound is at least 0 fails it.
// - equality: when the pass reports no dominated label, no backward label dominated and no label dropped by the completion bound, every label of the reference is alive, and the reported multiset must equal that set. A join that drops a pair whose bound is below 0 fails it, whatever the reduced cost of that pair.
// - routes: every reported computation is a feasible route at a reduced cost at least its own, and on the settings of the equality check, every route of negative reduced cost is reported at exactly its reduced cost. This check uses the brute force only.
// - lemma: every pair of the reference has a reduced cost at least its bound, so every pair that the join may drop (bound at least 0) has a reduced cost at least 0.
// - reference: the least duration over the computations of the reference of a route is the duration of the brute force, and none is below it.
// - minimum: the contract of exact_pricing.h, as in S.
//
// Settings per instance and split time: random multipliers, the least reduced cost scaled to -1/1024 and to 0, strongly negative multipliers on some customers, 1 pair with a bound of exactly 0 and of -1/1024, multipliers on some customers only with 1 pair at a bound of 0, no dominance, and multipliers under which a pair whose bound equals its reduced cost gives the least route at -1/1024 (a join that drops pairs whose bound is just below 0 misses that route, and only such a setting tells it apart from the exact bound).
struct JSide {
    std::vector<int> seq;  // the customers of the label, in route order
    ex::Map f;
    long long q = 0;
    Q dmin;              // min_duration(f)
    unsigned mask = 0;   // the customers of seq as bits
};
struct JComp {
    std::vector<int> route;
    Q dur;
};
struct JPair {
    int c, b;
    Q dur;
};
struct JRef {
    std::vector<JSide> crossing, backward;
    std::vector<JComp> completions;
    std::vector<JPair> pairs;
    long long empty_compositions = 0;
};

bool visits(const std::vector<int> &s, int v) { return std::find(s.begin(), s.end(), v) != s.end(); }
unsigned mask_of(const std::vector<int> &s) {
    unsigned m = 0;
    for (int v : s) m |= 1u << v;
    return m;
}

JRef join_reference(const ex::Instance &I, const Q &T) {
    JRef R;
    const int n = I.n;
    auto has = [&](int i, int j) { return I.a(i, j) != nullptr; };
    const ex::Map f0 = ex::initial_curve(I);
    if (f0.empty()) return R;
    auto complete = [&](const std::vector<int> &seq, const ex::Map &f) {
        const int v = seq.back();
        if (!has(v, 0)) return;
        ex::Map g = f;
        if (ex::extend_curve(I, g, v, 0)) R.completions.push_back({seq, ex::min_duration(g)});
    };
    // The crossing part of a new label is stored and completed, the restricted part is returned.
    auto split = [&](const std::vector<int> &seq, long long q, const ex::Map &f) {
        ex::Map C = f;
        ex::restrict_lower_value(C, T);
        if (!C.empty()) {
            if (!seq.empty()) complete(seq, C);
            R.crossing.push_back({seq, C, q, ex::min_duration(C), mask_of(seq)});
        }
        ex::Map Rf = f;
        td::restrict_upper(Rf, T);
        return Rf;
    };
    std::vector<int> seq;
    std::function<void(long long, const ex::Map &)> forward = [&](long long q, const ex::Map &f) {
        if (!seq.empty()) complete(seq, f);
        const int u = seq.empty() ? 0 : seq.back();
        for (int x = 1; x <= n; ++x) {
            if (visits(seq, x) || q + I.dem[x] > I.cap || !has(u, x)) continue;
            ex::Map g = f;
            if (!ex::extend_curve(I, g, u, x)) continue;
            seq.push_back(x);
            const ex::Map r = split(seq, q + I.dem[x], g);
            if (!r.empty()) forward(q + I.dem[x], r);
            seq.pop_back();
        }
    };
    const ex::Map r0 = split(seq, 0, f0);
    if (!r0.empty()) forward(0, r0);
    // Backward maps, from the arrival at the first customer on [max(T, low), hend] to the arrival at the end depot.
    const Q lo = std::max(T, I.low), hi = I.hend;
    if (!(hi < lo)) {
        ex::Map id{{lo, lo, lo}};
        if (hi > lo) id.push_back({hi, hi, hi});
        auto leg = [&](int u, int t, ex::Map &g) {
            g = id;
            I.cust[u]->visit(g);
            if (!g.empty()) td::restrict_upper(g, I.hend);
            if (g.empty()) return false;
            g = td::compose(g, *I.a(u, t));
            if (t == 0 && I.close) td::restrict_upper(g, *I.close);
            return !g.empty();
        };
        std::vector<int> suf;
        std::function<void(long long, const ex::Map &)> backward = [&](long long q, const ex::Map &f) {
            R.backward.push_back({suf, f, q, ex::min_duration(f), mask_of(suf)});
            const int t = suf.front();
            for (int u = 1; u <= n; ++u) {
                if (visits(suf, u) || q + I.dem[u] > I.cap || !has(u, t)) continue;
                ex::Map h;
                if (!leg(u, t, h)) continue;
                const ex::Map c = ex::compose_maps(h, f);
                if (c.empty()) continue;
                suf.insert(suf.begin(), u);
                backward(q + I.dem[u], c);
                suf.erase(suf.begin());
            }
        };
        for (int u = 1; u <= n; ++u) {
            if (I.dem[u] > I.cap || !has(u, 0)) continue;
            ex::Map h;
            if (!leg(u, 0, h)) continue;
            suf = {u};
            backward(I.dem[u], h);
        }
    }
    std::vector<std::vector<int>> first(static_cast<std::size_t>(n + 1));  // backward labels by first customer
    for (std::size_t b = 0; b < R.backward.size(); ++b) first[static_cast<std::size_t>(R.backward[b].seq.front())].push_back(static_cast<int>(b));
    for (std::size_t c = 0; c < R.crossing.size(); ++c) {
        const JSide &F = R.crossing[c];
        const int u = F.seq.empty() ? 0 : F.seq.back();
        ex::Map g = F.f;
        td::restrict_upper(g, I.hend);
        if (g.empty()) continue;
        for (int v = 1; v <= n; ++v) {
            if ((F.mask >> v & 1u) || !has(u, v)) continue;
            const ex::Map arrival = td::compose(g, *I.a(u, v));
            for (int b : first[static_cast<std::size_t>(v)]) {
                const JSide &B = R.backward[static_cast<std::size_t>(b)];
                if ((F.mask & B.mask) || B.q > I.cap - F.q) continue;
                const ex::Map r = ex::compose_maps(arrival, B.f);
                if (r.empty()) { ++R.empty_compositions; continue; }
                R.pairs.push_back({static_cast<int>(c), b, ex::min_duration(r)});
            }
        }
    }
    return R;
}

std::vector<int> joined(const JRef &R, const JPair &p) {
    std::vector<int> r = R.crossing[static_cast<std::size_t>(p.c)].seq;
    for (int x : R.backward[static_cast<std::size_t>(p.b)].seq) r.push_back(x);
    return r;
}

// p of a set of customers and the cut penalty that a route over them pays (cuts met at least twice).
Q prize(const ex::Duals &D, const std::vector<int> &s) {
    Q p = 0;
    for (int v : s) p += D.pi[static_cast<std::size_t>(v)];
    return p;
}
Q penalty(const ex::Duals &D, const std::vector<int> &s) {
    Q w = 0;
    for (std::size_t c = 0; c < D.cuts.size(); ++c) {
        int hits = 0;
        for (int v : s) hits += v == D.cuts[c][0] || v == D.cuts[c][1] || v == D.cuts[c][2];
        if (hits >= 2) w -= D.sigma[c];
    }
    return w;
}

struct JTally {
    long long settings = 0, dominance_settings = 0, transparent = 0, transparent_pruned = 0, join_pruned = 0;
    long long pairs = 0, audited = 0, droppable = 0, bound_zero = 0, dropped_checked = 0, negative_checked = 0;
    std::optional<Q> least_slack;
    // settings with a mismatch, per check
    long long minimum = 0, inclusion = 0, equality = 0, routes = 0, lemma = 0, reference = 0, any = 0;
    long long bad = 0;  // mismatch lines printed
};

// A computation: route, duration, reduced cost.
using Comp = std::tuple<std::vector<int>, Q, Q>;
struct CompLess {
    bool operator()(const Comp &a, const Comp &b) const {
        if (std::get<0>(a) != std::get<0>(b)) return std::get<0>(a) < std::get<0>(b);
        if (const int c = cmp(std::get<1>(a), std::get<1>(b))) return c < 0;
        return cmp(std::get<2>(a), std::get<2>(b)) < 0;
    }
};
using Comps = std::map<Comp, long long, CompLess>;

// Bound of a pair under D.
Q pair_bound(const ex::Instance &I, const JRef &R, const JPair &p, const ex::Duals &D) {
    const JSide &F = R.crossing[static_cast<std::size_t>(p.c)], &B = R.backward[static_cast<std::size_t>(p.b)];
    const int u = F.seq.empty() ? 0 : F.seq.back(), v = B.seq.front();
    return F.dmin - prize(D, F.seq) + penalty(D, F.seq) + I.mt[static_cast<std::size_t>(u * (I.n + 1) + v)] + B.dmin - prize(D, B.seq) + penalty(D, B.seq);
}

void join_setting(const std::string &tag, const ex::Instance &I, const Brute &b, const JRef &R, const ex::Duals &D, const Q &T, bool dominance, Tally &t, JTally &jt) {
    const Reference ref = reference(b, D);
    ++jt.settings;
    std::set<std::string> failed;
    auto fail = [&](const std::string &check, const std::string &what) {
        failed.insert(check);
        if (++jt.bad <= 8) std::cerr << "JOIN AUDIT " << check << " " << tag << " at T=" << T.get_str() << (dominance ? "" : " without dominance") << ": " << what << '\n';
    };
    // Expected computations.
    Comps expected;
    for (const JComp &c : R.completions) ++expected[{c.route, c.dur, c.dur - prize(D, c.route) + penalty(D, c.route)}];
    for (const JPair &p : R.pairs) {
        const std::vector<int> route = joined(R, p);
        const Q rc = p.dur - prize(D, route) + penalty(D, route);
        const Q bound = pair_bound(I, R, p, D);
        ++jt.pairs, ++jt.audited;
        const Q slack = rc - bound;
        if (!jt.least_slack || slack < *jt.least_slack) jt.least_slack = slack;
        if (slack < 0) fail("lemma", "pair with reduced cost " + rc.get_str() + " below its bound " + bound.get_str());
        if (bound >= 0) {
            ++jt.droppable, jt.bound_zero += bound == 0;
            if (rc < 0) fail("lemma", "pair of negative reduced cost with a bound at least 0");
        }
        if (!dominance || bound < 0) ++expected[{route, p.dur, rc}];
    }
    // The pass.
    Comps seen;
    std::map<std::vector<int>, Q> least;
    ex::Options o;
    o.dominance = dominance;
    o.split = T;
    o.on_route = [&](const std::vector<int> &route, const Q &dur, const Q &rc) {
        ++seen[{route, dur, rc}];
        auto it = least.find(route);
        if (it == least.end() || rc < it->second) least[route] = rc;
    };
    ex::Result res;
    try {
        res = ex::price(I, D, o);
    } catch (const std::exception &e) {
        fail("minimum", std::string("exception: ") + e.what());
    }
    ++t.checks;
    if (failed.empty()) {
        jt.dominance_settings += dominance;
        jt.join_pruned += res.counters.join_pruned > 0;
        // minimum, as in S
        const bool dropped = res.counters.pruned > 0 || res.counters.join_pruned > 0;
        std::optional<Q> exp = ref.min;
        if (dropped && (!exp || *exp > 0)) exp = Q(0);
        if (res.status != ex::Status::finished || res.min_rc != exp) fail("minimum", "min " + str(res.min_rc) + " expected " + str(exp));
        // inclusion
        long long extra = 0;
        for (const auto &[c, k] : seen) {
            auto it = expected.find(c);
            if (it == expected.end() || it->second < k) extra += k - (it == expected.end() ? 0 : it->second);
        }
        if (extra > 0) fail("inclusion", std::to_string(extra) + " reported computations outside the reference");
        // routes
        for (const auto &[route, rc] : least) {
            auto it = ref.rc.find(route);
            if (it == ref.rc.end() || rc < it->second) { fail("routes", "a reported computation is infeasible or below the reduced cost of its route"); break; }
        }
        const bool transparent = !dominance || (res.counters.dominated == 0 && res.counters.bw_dominated == 0 && res.counters.pruned == 0);
        if (transparent) {
            ++jt.transparent;
            if (dominance && res.counters.join_pruned > 0) ++jt.transparent_pruned;
            if (seen != expected) {
                long long missing = 0;
                for (const auto &[c, k] : expected) {
                    auto it = seen.find(c);
                    if (it == seen.end() || it->second < k) missing += k - (it == seen.end() ? 0 : it->second);
                }
                fail("equality", std::to_string(missing) + " computations of the reference not reported");
            }
            for (const auto &[route, rc] : ref.rc) {
                if (!(rc < 0)) continue;
                ++jt.negative_checked;
                auto it = least.find(route);
                if (it == least.end() || it->second != rc) { fail("routes", "a route of negative reduced cost is not reported at its reduced cost"); break; }
            }
            if (dominance)
                for (const JPair &p : R.pairs)
                    if (pair_bound(I, R, p, D) >= 0) ++jt.dropped_checked;
        }
    }
    for (const std::string &c : failed) {
        long long &n = c == "minimum" ? jt.minimum : c == "inclusion" ? jt.inclusion : c == "equality" ? jt.equality : c == "routes" ? jt.routes : c == "lemma" ? jt.lemma : jt.reference;
        ++n;
    }
    if (!failed.empty()) ++jt.any, ++t.join_mismatches;
    stop_at_first_failure(t);
}

// The reference itself: the least duration of a route over its computations is that of the brute force.
void join_reference_check(const std::string &tag, const Brute &b, const JRef &R, const Q &T, Tally &t, JTally &jt) {
    std::map<std::vector<int>, Q> least;
    auto add = [&](const std::vector<int> &route, const Q &dur) {
        auto it = least.find(route);
        if (it == least.end() || dur < it->second) least[route] = dur;
    };
    for (const JComp &c : R.completions) add(c.route, c.dur);
    for (const JPair &p : R.pairs) add(joined(R, p), p.dur);
    ++t.checks;
    bool ok = true;
    for (const auto &[route, dur] : least) {
        auto it = b.feasible.find(route);
        ok = ok && it != b.feasible.end() && it->second <= dur;
    }
    for (const auto &[route, dur] : b.feasible) {
        auto it = least.find(route);
        ok = ok && it != least.end() && it->second == dur;
    }
    if (!ok) {
        ++jt.reference, ++jt.any, ++t.join_mismatches;
        if (++jt.bad <= 8) std::cerr << "JOIN AUDIT reference " << tag << " at T=" << T.get_str() << ": the reference does not give the durations of the brute force\n";
        stop_at_first_failure(t);
    }
}

// Multipliers on 1 pair of the reference moved so that its bound is exactly target, through the multiplier of the first customer of its backward side.
void tie_pair(const ex::Instance &I, const JRef &R, ex::Duals &D, Rng &r, const Q &target) {
    if (R.pairs.empty()) return;
    const JPair &p = R.pairs[static_cast<std::size_t>(r.uni(0, static_cast<int>(R.pairs.size()) - 1))];
    const Q beta = pair_bound(I, R, p, D) - target;
    D.pi[static_cast<std::size_t>(R.backward[static_cast<std::size_t>(p.b)].seq.front())] += beta;
}

// Multipliers under which a pair whose bound equals its reduced cost gives a least route, at a reduced cost of -1/1024: no cut, a multiplier M on each customer of its route and 0 elsewhere. Without cuts the slack of a pair (reduced cost minus bound) does not depend on the multipliers. A candidate is kept when every computation of its route at its least duration is a pair of slack 0 (so that no other computation reaches the least reduced cost with a lower bound), when no route over the same customers or more is shorter, and when M = (duration + 1/1024) / size makes the route a least route. Returns false when no pair of the reference qualifies.
bool tight_pair(const ex::Instance &I, const Brute &b, const JRef &R, ex::Duals &D, Rng &r) {
    D.cuts.clear(), D.sigma.clear();
    std::fill(D.pi.begin(), D.pi.end(), Q(0));
    if (R.pairs.empty()) return false;
    const std::size_t np = R.pairs.size(), first = static_cast<std::size_t>(r.uni(0, static_cast<int>(np) - 1));
    for (std::size_t k = 0; k < np && k < 400; ++k) {
        const JPair &p = R.pairs[(first + k) % np];
        if (p.dur != pair_bound(I, R, p, D)) continue;
        const std::vector<int> route = joined(R, p);
        auto it = b.feasible.find(route);
        if (it == b.feasible.end() || it->second != p.dur) continue;
        bool alone = true;
        for (const JComp &c : R.completions) alone = alone && !(c.route == route && c.dur == p.dur);
        for (const JPair &o : R.pairs) alone = alone && !(o.dur == p.dur && joined(R, o) == route && pair_bound(I, R, o, D) != o.dur);
        if (!alone) continue;
        const std::set<int> S(route.begin(), route.end());
        const int size = static_cast<int>(route.size());
        const Q M = (p.dur + Q(1, 1024)) / Q(size);
        bool least = true;
        for (const auto &[seq, dur] : b.feasible) {
            int in = 0;
            for (int v : seq) in += static_cast<int>(S.count(v));
            least = least && (in == size ? dur >= p.dur : dur - Q(in) * M >= p.dur - Q(size) * M);
            if (!least) break;
        }
        if (!least) continue;
        for (int v : route) D.pi[static_cast<std::size_t>(v)] = M;
        return true;
    }
    return false;
}

void join_audit_gates(Tally &t) {
    JTally jt;
    long long instances = 0, refs = 0, ref_pairs = 0, ref_crossing = 0, ref_backward = 0, tight = 0;
    for (int seed = 1; seed <= 60; ++seed) {
        Rng r{static_cast<std::uint64_t>(seed) * 998244353ULL};
        const int n = seed % 10 == 0 ? 9 : seed % 10 == 5 ? 8 : 5 + seed % 3;  // 5 to 9 customers
        Data d = random_instance(r, n, seed % 3 != 0, seed % 2 == 0);
        if (n >= 8) {  // positive demands and a small capacity keep the brute force small
            d.cap = r.uni(4, 6);
            for (ex::CustomerInput &c : d.cust) c.demand = r.uni(1, 3);
        }
        const ex::Instance I = build(d);
        const Brute b = brute_force(d);
        ++instances;
        // 4 split times: a random rational, a knot of an arc, a window bound, and one of 0, -1 and the horizon end.
        std::vector<Q> Ts{frac(r.uni(0, 128 * 11), 11)};
        const ex::ArcInput &a = d.arcs[static_cast<std::size_t>(r.uni(0, static_cast<int>(d.arcs.size()) - 1))];
        Ts.push_back(td::exact(a.xs[static_cast<std::size_t>(r.uni(0, static_cast<int>(a.xs.size()) - 1))]));
        const ex::CustomerInput &c = d.cust[static_cast<std::size_t>(r.uni(0, n - 1))];
        Ts.push_back(c.window ? td::exact(r.coin(50) ? c.window->first : c.window->second) : Q(64));
        Ts.push_back(std::array<Q, 3>{Q(0), Q(-1), Q(128)}[static_cast<std::size_t>(seed % 3)]);
        for (std::size_t k = 0; k < Ts.size(); ++k) {
            const Q &T = Ts[k];
            const JRef R = join_reference(I, T);
            ++refs, ref_pairs += static_cast<long long>(R.pairs.size()), ref_crossing += static_cast<long long>(R.crossing.size()), ref_backward += static_cast<long long>(R.backward.size());
            const std::string tag = "join seed " + std::to_string(seed);
            join_reference_check(tag, b, R, T, t, jt);
            for (int s = 0; s < 9; ++s) {
                ex::Duals D = random_duals(r, n);
                D.forbidden.clear();
                switch (s) {
                    case 1: scale_to_threshold(b, D, Q(1, 1024)); break;  // least reduced cost just below 0
                    case 2: scale_to_threshold(b, D, Q(0)); break;        // least reduced cost exactly 0
                    case 3:                                                 // strongly negative multipliers on some customers
                        for (int v = 1; v <= n; ++v)
                            if (r.coin(40)) D.pi[static_cast<std::size_t>(v)] = -Q(r.uni(20, 200));
                        break;
                    case 4: tie_pair(I, R, D, r, Q(0)); break;            // 1 pair with a bound of exactly 0
                    case 5: tie_pair(I, R, D, r, Q(-1, 1024)); break;     // 1 pair with a bound just below 0
                    case 6:                                                 // only some customers carry multipliers
                        for (int v = 1; v <= n; ++v)
                            if (r.coin(60)) D.pi[static_cast<std::size_t>(v)] = 0;
                        tie_pair(I, R, D, r, Q(0));
                        break;
                    case 8:                                                 // a pair of slack 0 gives the least route, at -1/1024
                        if (!tight_pair(I, b, R, D, r)) continue;
                        ++tight;
                        break;
                    default: break;
                }
                join_setting(tag + " setting " + std::to_string(s), I, b, R, D, T, s != 7, t, jt);
            }
        }
    }
    std::cout << "join audit: " << instances << " instances, " << refs << " references (" << ref_crossing << " crossing labels, " << ref_backward << " backward labels, "
              << ref_pairs << " pairs), " << jt.settings << " settings (" << jt.dominance_settings << " finished with dominance, " << jt.join_pruned
              << " with a scan stopped by the join bound), " << jt.transparent << " without any label removed (" << jt.transparent_pruned
              << " of them with dominance and a scan stopped by the join bound), " << tight << " settings with a pair of slack 0 as the least route\n";
    std::cout << "join audit: " << jt.audited << " pairs audited against their bound, " << jt.droppable << " with a bound at least 0 (" << jt.bound_zero
              << " exactly 0), least slack " << str(jt.least_slack) << ", " << jt.dropped_checked << " pairs dropped by the join with every label alive, "
              << jt.negative_checked << " negative routes checked at their reduced cost\n";
    std::cout << "join audit mismatches (settings): minimum " << jt.minimum << ", inclusion " << jt.inclusion << ", equality " << jt.equality << ", routes " << jt.routes
              << ", lemma " << jt.lemma << ", reference " << jt.reference << ", any " << jt.any << '\n';
}

}  // namespace

int main() {
    Tally t;
    // KAYROS_EXACT_ONLY_BOUND_GATE runs the block of the backward bound alone, so that ranges of seeds can run side by side.
    if (std::getenv("KAYROS_EXACT_ONLY_BOUND_GATE")) {
        try {
            backward_bound_gates(t);
        } catch (const FirstFailure &) {
            std::cout << "stopped at the first failed check\n";
        } catch (const std::exception &e) {
            std::cerr << "exception: " << e.what() << '\n';
            return 3;
        }
        std::cout << t.checks << " checks, " << t.other_failures << " other failures, " << t.min_mismatches << " minimum mismatches, " << t.audit_violations << " audit violations\n";
#ifdef KAYROS_EXACT_MUTANT_TEST
        const long long caught = t.min_mismatches + t.audit_violations;
        std::cout << (t.other_failures == 0 && caught > 0 ? "mutant caught\n" : caught == 0 ? "MUTANT SURVIVED\n" : "unexpected failures besides the minimum\n");
        return t.other_failures == 0 && caught > 0 ? 0 : caught == 0 ? 1 : 2;
#else
        return t.other_failures == 0 && t.min_mismatches == 0 && t.audit_violations == 0 ? 0 : 1;
#endif
    }
    for (const std::string &b : selected_blocks())
        if (std::find(test_blocks.begin(), test_blocks.end(), b) == test_blocks.end()) {
            std::cerr << "unknown block " << b << " in KAYROS_EXACT_MUTANT_BLOCKS\n";
            return 2;
        }
    try {
#ifndef KAYROS_EXACT_MUTANT_TEST  // the mutation check counts minima only
        curve_gates(t);
        shadow_gates(t);
        limit_gates(t);
        input_gates(t);
#endif
        long long before = t.min_mismatches;
        if (selected("hand")) {
            hand_gates(t);
            std::cout << "hand-made minimum mismatches: " << t.min_mismatches - before << '\n';
        }
        before = t.min_mismatches;
        if (selected("random")) {
            random_gates(t);
            std::cout << "random minimum mismatches: " << t.min_mismatches - before << '\n';
        }
        if (selected("bound_gate")) bound_gates(t);
        std::cout << "forward-pass gates: " << t.checks << " checks, " << t.other_failures << " other failures, " << t.min_mismatches << " minimum mismatches\n";
        if (selected("curves")) curve_operation_gates(t);
        before = t.min_mismatches;
        if (selected("split")) {
            split_gates(t);
            std::cout << "split minimum mismatches: " << t.min_mismatches - before << '\n';
        }
        if (selected("join")) join_audit_gates(t);
        before = t.min_mismatches;
        if (selected("backward_bound")) {
            backward_bound_gates(t);
            std::cout << "backward bound minimum mismatches: " << t.min_mismatches - before << ", audit violations: " << t.audit_violations << '\n';
        }
#ifndef KAYROS_EXACT_MUTANT_TEST
        split_limit_gates(t);
#endif
    } catch (const FirstFailure &) {
        std::cout << "stopped at the first failed check, in block " << current_block << '\n';
    } catch (const std::exception &e) {
        std::cerr << "exception: " << e.what() << '\n';
        return 3;
    }
    std::cout << "pruning: labels dropped on " << t.pruning_settings << " G3 settings (" << t.pruned_labels << " labels), "
              << t.pruning_negative << " of them with a negative minimum\n";
    std::cout << t.checks << " checks, " << t.other_failures << " other failures, " << t.min_mismatches << " minimum mismatches, " << t.curve_mismatches << " curve mismatches, "
              << t.join_mismatches << " join audit mismatches, " << t.audit_violations << " audit violations\n";
#ifdef KAYROS_EXACT_MUTANT_TEST
    const long long caught = t.min_mismatches + t.curve_mismatches + t.join_mismatches + t.audit_violations;
    if (t.other_failures == 0 && caught > 0) { std::cout << "mutant caught\n"; return 0; }
    std::cout << (caught == 0 ? "MUTANT SURVIVED\n" : "unexpected failures besides the minimum\n");
    return caught == 0 ? 1 : 2;
#else
    return t.other_failures == 0 && t.min_mismatches == 0 && t.curve_mismatches == 0 && t.join_mismatches == 0 && t.audit_violations == 0 ? 0 : 1;
#endif
}
