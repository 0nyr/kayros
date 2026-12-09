// Exact pricing pass of the Kayros exact layer. See exact_pricing.h for the contract.
#include "exact/exact_pricing.h"

#include <algorithm>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdio>
#include <deque>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>

#ifdef __linux__
#include <unistd.h>
#endif

namespace kayros::exact {

Instance::Instance(long long capacity, double lo, double hi, std::optional<double> depot_close,
                   const std::vector<CustomerInput> &customers, const std::vector<ArcInput> &arcs)
    : n(static_cast<int>(customers.size())), cap(capacity) {
    if (n < 1 || n > max_customers) throw std::invalid_argument("customer count out of range for the exact pass");
    if (arcs.empty()) throw std::invalid_argument("no arc");
    // The completion bound of the pass counts loads as a knapsack, which needs nonnegative weights.
    if (capacity < 0) throw std::invalid_argument("negative capacity");
    for (const CustomerInput &c : customers)
        if (c.demand < 0) throw std::invalid_argument("negative demand");
    // A stored label has a load q <= capacity, so q + demand cannot overflow.
    for (const CustomerInput &c : customers)
        if (c.demand > LLONG_MAX - capacity) throw std::invalid_argument("demand too large");
    const int N = n + 1;
    dem.assign(N, 0);
    cust.resize(N), has_win.assign(N, false), win_close.resize(N), service.resize(N);
    for (int v = 1; v <= n; ++v) {
        const CustomerInput &c = customers[v - 1];
        cust[v].emplace(c.window, c.service);
        dem[v] = c.demand;
        has_win[v] = c.window.has_value();
        win_close[v] = c.window ? td::exact(c.window->second) : Q(0);
        service[v] = td::exact(c.service);
    }
    arc.resize(N * N);
    mt.assign(N * N, Q(0));
    std::vector<Q> &m = mt;
    for (const ArcInput &e : arcs) {
        if (e.from < 0 || e.from > n || e.to < 0 || e.to > n || e.from == e.to)
            throw std::invalid_argument("arc out of range");
        if (e.xs.size() != e.ys.size()) throw std::invalid_argument("ATF knot arrays of unequal length");
        auto &slot = arc[e.from * N + e.to];
        if (slot) throw std::invalid_argument("duplicate arc");
        slot.emplace(e.xs.data(), e.ys.data(), e.xs.size());
        // The minimum travel over a piecewise affine ATF is attained at a knot.
        Q best = td::exact(e.ys[0]) - td::exact(e.xs[0]);
        for (std::size_t t = 1; t < e.xs.size(); ++t) best = std::min(best, Q(td::exact(e.ys[t]) - td::exact(e.xs[t])));
        m[e.from * N + e.to] = best;
    }
    // td::arrival_curve refuses ATFs with unequal horizons. The pass checks it once.
    const td::Arc &domain = *arc[arcs.front().from * N + arcs.front().to];
    for (const auto &x : arc)
        if (x && (x->start() != domain.start() || x->end() != domain.end()))
            throw std::invalid_argument("ATFs have unequal horizons");
    hend = domain.end();
    low = std::max(td::exact(lo), domain.start());
    high = std::min(td::exact(hi), domain.end());
    if (depot_close) close = td::exact(*depot_close);
    // The instance has no time window when no constraint restricts time within the horizon [start, end] of the ATFs. The test reads the exact values that the pass uses, without tolerance: low, high and close above, win_close, and the opening of each window as td::exact of its binary64 input, the conversion by which td::Customer stores it. Neither clips a window.
    no_windows = low <= domain.start() && high >= hend && (!close || *close >= hend);
    for (int v = 1; v <= n; ++v)
        if (has_win[v] && (td::exact(customers[v - 1].window->first) > domain.start() || win_close[v] < hend)) no_windows = false;
    // d(v, w) = shortest path with weights m(i, j) + s_j through customers only, minus s_w.
    // A lower bound of (arrival at w) - (ready time at v) along any path: travel >= m, waiting >= 0.
    std::vector<Q> D(N * N);
    std::vector<bool> fin(N * N, false);
    for (int i = 0; i <= n; ++i)
        for (int j = 1; j <= n; ++j)
            if (i != j && a(i, j)) D[i * N + j] = m[i * N + j] + service[j], fin[i * N + j] = true;
    for (int k = 1; k <= n; ++k)
        for (int i = 0; i <= n; ++i) {
            if (!fin[i * N + k]) continue;
            for (int j = 1; j <= n; ++j) {
                if (i == j || !fin[k * N + j]) continue;
                Q t = D[i * N + k] + D[k * N + j];
                if (!fin[i * N + j] || t < D[i * N + j]) D[i * N + j] = t, fin[i * N + j] = true;
            }
        }
    reach = fin;
    dmin.assign(N * N, Q(0));
    for (int i = 0; i <= n; ++i)
        for (int j = 1; j <= n; ++j)
            if (fin[i * N + j]) dmin[i * N + j] = D[i * N + j] - service[j];
}

namespace {

void check_strict(const Map &f) {
    for (std::size_t i = 1; i < f.size(); ++i)
        if (!(f[i - 1].x < f[i].x)) throw std::runtime_error("curve abscissas not strictly increasing");
}

// Binary64 shadow of a curve: for each knot, bounds lo <= x <= hi and lo <= at <= hi.
// It is used only to reject a dominance test early (see shadow_rejects).
struct Shadow {
    std::vector<double> x_lo, x_hi, at_lo, at_hi;
};

constexpr double inf = std::numeric_limits<double>::infinity();

// mpq_get_d truncates towards zero, so 1 step outwards gives a bound.
double down(const Q &q) {
    const double d = q.get_d();
    return std::isfinite(d) ? std::nextafter(d, -inf) : -inf;
}
double up(const Q &q) {
    const double d = q.get_d();
    return std::isfinite(d) ? std::nextafter(d, inf) : inf;
}

Shadow shadow(const Map &f) {
    Shadow s;
    for (const td::Knot &k : f) {
        s.x_lo.push_back(down(k.x)), s.x_hi.push_back(up(k.x));
        s.at_lo.push_back(down(k.at)), s.at_hi.push_back(up(k.at));
    }
    return s;
}

// True only if the exact test curve_dominated(f, g, delta) returns false. It looks for
// a knot x_i of f and a knot x_j of g with x_j <= x_i + delta and g_j.at > f_i.at, both
// certified by the bounds. Then either x_i + delta is beyond the last x of g, or, since g
// is nondecreasing (every map is, Claim 6), g(x_i + delta) >= g_j.at > f(x_i) at the breakpoint x_i,
// which the exact scan compares. A rejection is never turned into an acceptance.
bool shadow_rejects(const Shadow &f, const Shadow &g, double delta_lo) {
    std::size_t j = 0;
    bool have = false;  // g.x_hi[j] <= current lower bound of x_i + delta
    for (std::size_t i = 0; i < f.x_lo.size(); ++i) {
        // Round to nearest errs by at most half an ulp, so 1 step down bounds the sum.
        const double y = std::nextafter(f.x_lo[i] + delta_lo, -inf);
        if (!have && g.x_hi[0] <= y) have = true;
        if (!have) continue;
        while (j + 1 < g.x_hi.size() && g.x_hi[j + 1] <= y) ++j;
        if (g.at_lo[j] > f.at_hi[i]) return true;
    }
    return false;
}

struct Label {
    int v, parent, nvis;
    bool alive = true;
    long long q;
    Bits V, U;
    Q p, cp;
    std::vector<unsigned char> cnt;
    Map f;
    Shadow s;  // set when dominance is on
};

struct Pricer {
    const Instance &I;
    const Options &opt;
    std::vector<Q> pi, w;  // w = -sigma >= 0
    std::vector<std::array<int, 3>> cuts;
    std::vector<bool> forbid;  // (n+1)^2
    // A deque, so that growth moves no stored label. A vector copies every
    // label when it grows wherever the move of mpq_class may throw. Labels
    // are reached by index only.
    std::deque<Label> L;
    std::vector<std::vector<int>> bucket;
    std::vector<std::vector<int>> cuts_of;
    Result res;
    bool limit_hit = false;
    std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
    // Tables of the completion bound, built once per pass in rationals from the multipliers and the allowed arcs. kval[x] = pi_x - (least travel into x) - s_x and kdepot = least travel from a customer into the end depot. When every demand is positive, with gq their gcd, B1, S1 and B2 are indexed by (vertex v, remaining capacity / gq). B1 bounds every path from v to the end depot without a 2-cycle, S1 is the first successor of the value B1, and B2 bounds those of these paths whose first successor is not S1. gq = 0 when the tables are not built.
    std::vector<Q> kval, B1, B2;
    Q kdepot;
    std::vector<int> S1;
    long long gq = 0, Rq = 0;
    // Split pass. T is the split time. Crossing labels are stored in L and indexed by vertex in cbucket. Backward labels are stored in B, their parent being a backward label or -1 for the end depot, and indexed by vertex in bbucket. negative holds the negative routes found, which the split pass can find several times.
    std::optional<Q> T;
    std::vector<std::vector<int>> cbucket, bbucket;
    std::deque<Label> B;
    std::set<std::vector<int>> negative;
    // Tables of the backward bound, built by build_backward_bounds when the backward half starts and described there.
    std::vector<Q> kback, G1, G2;
    std::optional<Q> ksource;
    std::vector<int> P1;
    std::vector<char> has2;

    Pricer(const Instance &I, const Duals &d, const Options &o)
        : I(I), opt(o), pi(d.pi), cuts(d.cuts), forbid((I.n + 1) * (I.n + 1), false), bucket(I.n + 1), cuts_of(I.n + 1),
          T(o.split), cbucket(I.n + 1), bbucket(I.n + 1) {
        if (T) T->canonicalize();
        if (o.backward_bound < 0 || o.backward_bound > 2) throw std::invalid_argument("backward_bound must be 0, 1 or 2");
        if (pi.size() != static_cast<std::size_t>(I.n + 1)) throw std::invalid_argument("pi must have n+1 entries");
        for (Q &x : pi) x.canonicalize();  // GMP compares canonical rationals only
        if (d.sigma.size() != cuts.size()) throw std::invalid_argument("one sigma per cut");
        for (std::size_t c = 0; c < cuts.size(); ++c) {
            const auto &S = cuts[c];
            for (int x : S)
                if (x < 1 || x > I.n) throw std::invalid_argument("cut vertex out of range");
            if (S[0] == S[1] || S[0] == S[2] || S[1] == S[2]) throw std::invalid_argument("cut vertices not distinct");
            Q sigma = d.sigma[c];
            sigma.canonicalize();
            if (sigma > 0) throw std::invalid_argument("positive cut dual sigma (expected sigma <= 0)");
            w.push_back(-sigma);
            for (int x : S) cuts_of[x].push_back(static_cast<int>(c));
        }
        for (auto [i, j] : d.forbidden) {
            if (i < 0 || i > I.n || j < 0 || j > I.n || i == j) throw std::invalid_argument("forbidden arc out of range");
            forbid[i * (I.n + 1) + j] = true;
        }
        if (o.dominance) build_bounds();
    }

    bool allowed(int i, int j) const { return i != j && I.a(i, j) && !forbid[i * (I.n + 1) + j]; }

    static Q integer(long long v) {
        static_assert(sizeof(long) == sizeof(long long), "mpq_class takes a long");
        return Q(static_cast<long>(v));
    }

    // The value of a path T = (t_1, ..., t_k) followed by the end depot, from a vertex v, is the sum of mt over its legs plus the sum of s_t - pi_t over its customers. A table entry is at most the value of every path that it covers. An entry that covers no path is 0, which bounds the empty set.
    void build_bounds() {
        const int n = I.n, N = n + 1;
        kval.assign(N, Q(0));
        bool have = false;
        for (int i = 1; i <= n; ++i)
            if (allowed(i, 0) && (!have || I.mt[i * N] < kdepot)) kdepot = I.mt[i * N], have = true;
        for (int x = 1; x <= n; ++x) {
            bool h = false;
            Q in;
            for (int i = 0; i <= n; ++i)
                if (allowed(i, x) && (!h || I.mt[i * N + x] < in)) in = I.mt[i * N + x], h = true;
            if (h) kval[x] = pi[x] - in - I.service[x];
        }
        long long g = 0;
        for (int x = 1; x <= n; ++x) {
            if (I.dem[x] == 0) return;  // the recursion below needs positive demands
            g = std::gcd(g, I.dem[x]);
        }
        // Every load is a multiple of g, so the remaining capacity counts in units of g.
        const long long R = I.cap / g;
        if (R + 1 > (1 << 20) / N) return;  // too many entries, so only the knapsack term is used
        gq = g, Rq = R;
        B1.assign(N * (R + 1), Q(0)), B2 = B1, S1.assign(N * (R + 1), -1);
        // By increasing r. A successor x of demand d >= 1 unit reads the entries of r - d, already final.
        for (long long r = 0; r <= R; ++r)
            for (int v = 1; v <= n; ++v) {
                std::optional<Q> b1, b2;
                int s1 = -1;
                // Each successor is offered once, so b2 is the least value of a successor other than s1.
                auto offer = [&](const Q &c, int succ) {
                    if (!b1 || c < *b1) b2 = b1, b1 = c, s1 = succ;
                    else if (!b2 || c < *b2) b2 = c;
                };
                if (allowed(v, 0)) offer(I.mt[v * N], 0);
                for (int x = 1; x <= n; ++x) {
                    const long long d = I.dem[x] / g;
                    if (!allowed(v, x) || d > r) continue;
                    const std::size_t e = x * (R + 1) + (r - d);
                    // The path continues from x without returning to v.
                    offer(I.mt[v * N + x] + I.service[x] - pi[x] + (S1[e] == v ? B2[e] : B1[e]), x);
                }
                const std::size_t e = v * (R + 1) + r;
                if (b1) B1[e] = *b1, S1[e] = s1;
                B2[e] = b2 ? *b2 : B1[e];  // without a second successor, B2 covers no path
            }
    }

    // A lower bound of the reduced cost of every completion T of l to the end depot. The duration of l.T is at least min_duration(f_l) + the value of T without its duals (travel >= mt, waiting >= 0), and the cut penalties that T adds are >= 0. The knapsack term counts each customer outside U_l at most once, by the Lagrangian bound of the fractional knapsack, valid for any lambda >= 0, so the binary64 order of the items only chooses lambda. Ties in that order are broken by the customer index, so lambda, and with it the set of dropped labels, does not depend on the standard library. The table term also excludes 2-cycles.
    Q bound(const Label &l) const {
        const Q base = min_duration(l.f) - l.p + l.cp;
        const long long rem = I.cap - l.q;
        std::vector<std::pair<double, int>> items;
        Q gain = 0, lambda = 0;
        for (int x = 1; x <= I.n; ++x) {
            if (l.U[x] || !(kval[x] > 0)) continue;
            if (I.dem[x] == 0) gain += kval[x];
            else items.push_back({kval[x].get_d() / static_cast<double>(I.dem[x]), x});
        }
        std::sort(items.begin(), items.end(), [](const auto &a, const auto &b) { return a.first > b.first || (a.first == b.first && a.second < b.second); });
        long long used = 0;
        for (const auto &[ratio, x] : items) {
            if (I.dem[x] > rem - used) { lambda = kval[x] / integer(I.dem[x]); break; }  // 0 <= used <= rem, no overflow
            used += I.dem[x];
        }
        for (const auto &[ratio, x] : items) {
            const Q t = kval[x] - lambda * integer(I.dem[x]);
            if (t > 0) gain += t;
        }
        Q b = kdepot - gain - lambda * integer(rem);
        if (gq > 0) {
            const std::size_t e = l.v * (Rq + 1) + rem / gq;
            const int pred = L[l.parent].v;  // visited, so not the first customer of T. 0 is the start depot
            b = std::max(b, (pred != 0 && S1[e] == pred) ? B2[e] : B1[e]);
        }
        return base + b;
    }

    double elapsed() const { return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); }

    std::vector<int> path(int id) const {
        std::vector<int> r;
        for (; L[id].v != 0; id = L[id].parent) r.push_back(L[id].v);
        return {r.rbegin(), r.rend()};
    }

    // Unreachable customers (Claim 8): capacity, and t0 + d(v, w) > close_w with t0 the earliest ready time.
    void set_unreachable(Label &l) {
        l.U = l.V;
        const Q &t0 = l.f.front().at;
        for (int x = 1; x <= I.n; ++x) {
            if (l.V[x]) continue;
            const int e = l.v * (I.n + 1) + x;
            if (l.q + I.dem[x] > I.cap || (I.has_win[x] && I.reach[e] && t0 + I.dmin[e] > I.win_close[x])) l.U[x] = true;
        }
    }

    // The term pen of the dominance rule (Claim 7): the cut multipliers of the cuts that M has met once and L has not met exactly once.
    Q penalty(const Label &M, const Label &L) const {
        Q pen = 0;
        for (std::size_t c = 0; c < cuts.size(); ++c)
            if (M.cnt[c] == 1 && L.cnt[c] != 1) pen += w[c];
        return pen;
    }

    // Dominance rule (Claim 7): M dominates L.
    bool dominates(const Label &M, const Label &L) {
        ++res.counters.dom_tests;
        if ((M.U & ~L.U).any() || M.q > L.q) return false;
        if (M.f.front().at > L.f.front().at) return false;  // necessary for (c) at the first x of L
        const Q pen = penalty(M, L);
        const Q delta = (L.p - L.cp) - (M.p - M.cp - pen);
        if (shadow_rejects(L.s, M.s, down(delta))) { ++res.counters.shadow_rejections; return false; }
        return curve_dominated(L.f, M.f, delta, &res.counters.dom_scans);
    }

    void complete(int id) {
        if (forbid[L[id].v * (I.n + 1)] || !I.a(L[id].v, 0)) return;
        Map f = L[id].f;
        if (!extend_curve(I, f, L[id].v, 0)) return;
        ++res.counters.completed;
        const Q dur = min_duration(f);
        record(path(id), dur, dur - L[id].p + L[id].cp);
    }

    // Exact reduced cost of a feasible route over all its departures.
    Q reduced_cost(const std::vector<int> &route) const {
        const std::optional<Q> dur = path_duration(I, route);
        if (!dur) throw std::logic_error("a route found by the split pass is infeasible");
        Q rc = *dur;
        for (int v : route) rc -= pi[v];
        for (std::size_t c = 0; c < cuts.size(); ++c) {
            int hits = 0;
            for (int v : route) hits += v == cuts[c][0] || v == cuts[c][1] || v == cuts[c][2];
            if (hits >= 2) rc += w[c];
        }
        return rc;
    }

    // A route with its duration and reduced cost. In the forward pass these are exact and each route comes once. In the split pass they are at least those of the route, the route may come several times, and a negative route is kept once, with its exact reduced cost. The set of routes seen is filled only while the list has room, so its memory is bounded by negative_cap routes.
    void record(const std::vector<int> &route, const Q &dur, const Q &rc) {
        if (!res.min_rc || rc < *res.min_rc) res.min_rc = rc, res.best_route = route;
        if (rc < 0 && (!T || res.negatives.size() >= opt.negative_cap || negative.insert(route).second)) {
            ++res.negative_count;
            if (res.negatives.size() < opt.negative_cap) res.negatives.push_back({route, T ? reduced_cost(route) : rc});
        }
        if (opt.on_route) opt.on_route(route, dur, rc);
    }

    Phase phase = Phase::forward;

    bool stop(Stop s) {
        res.stop = s, res.phase = phase;
        return limit_hit = true;
    }

    bool limits() {
        const long long created = res.counters.created;
        if (opt.label_limit > 0 && created >= opt.label_limit) return stop(Stop::label_limit);
        if ((created & 255) == 0 && opt.time_limit > 0 && elapsed() > opt.time_limit) return stop(Stop::time_limit);
        // Same place and frequency as the time limit. A stop only makes the pass
        // unresolved, so this test can turn a finished pass into an unresolved one
        // and can never change a minimum that the pass returns.
        if ((created & 255) == 0 && opt.memory_limit > 0 && resident_bytes() >= opt.memory_limit) return stop(Stop::memory_limit);
        return false;
    }

    void run() {
        Label root;
        root.v = 0, root.parent = -1, root.nvis = 0, root.q = 0, root.p = 0, root.cp = 0;
        root.cnt.assign(cuts.size(), 0);
        root.f = initial_curve(I);
        if (root.f.empty()) return;
        if (T && !split(root)) return;  // no departure up to T, so only the crossing depot label remains
        L.push_back(std::move(root));
        std::vector<std::vector<int>> level(I.n + 2);
        level[0].push_back(static_cast<int>(L.size()) - 1);  // 0, or 1 after the crossing depot label
        Counters &st = res.counters;
        for (int k = 0; k <= I.n && !limit_hit; ++k) {
            res.level = k + 1;
            for (std::size_t li = 0; li < level[k].size() && !limit_hit; ++li) {
                const int id = level[k][li];
                if (!L[id].alive) continue;
                ++st.extended;
                if (L[id].v != 0) complete(id);
                for (int x = 1; x <= I.n; ++x) {
                    const Label &P = L[id];
                    if (P.V[x] || P.q + I.dem[x] > I.cap || forbid[P.v * (I.n + 1) + x] || !I.a(P.v, x)) continue;
                    Label N;
                    N.f = P.f;
                    if (!extend_curve(I, N.f, P.v, x)) { ++st.empty; continue; }
                    check_strict(N.f);
                    N.v = x, N.parent = id, N.nvis = P.nvis + 1, N.q = P.q + I.dem[x];
                    N.V = P.V, N.V[x] = true, N.p = P.p + pi[x], N.cp = P.cp, N.cnt = P.cnt;
                    for (int c : cuts_of[x])
                        if (N.cnt[c] < 2 && ++N.cnt[c] == 2) N.cp += w[c];
                    ++st.created;
                    st.max_knots = std::max(st.max_knots, N.f.size());
                    set_unreachable(N);
                    // Dropped before any dominance test and before it is stored (completion bound).
                    if (opt.dominance && bound(N) >= 0) { ++st.pruned; if (limits()) break; continue; }
                    if (T && !split(N)) { if (limits()) break; continue; }
                    if (opt.dominance) {
                        N.s = shadow(N.f);
                        bool out = false;
                        for (int s : bucket[x])
                            if (L[s].alive && dominates(L[s], N)) { out = true; break; }
                        if (out) { ++st.dominated; if (limits()) break; continue; }
                        auto &B = bucket[x];
                        std::size_t keep = 0;
                        for (int s : B) {
                            if (!L[s].alive) continue;
                            if (dominates(N, L[s])) { L[s].alive = false, Map().swap(L[s].f), L[s].s = {}, ++st.dominated; continue; }
                            B[keep++] = s;
                        }
                        B.resize(keep);
                        B.push_back(static_cast<int>(L.size()));
                    }
                    level[k + 1].push_back(static_cast<int>(L.size()));
                    L.push_back(std::move(N));
                    if (limits()) break;
                }
                if (!opt.dominance && L[id].v != 0) Map().swap(L[id].f);  // no later test reads it
            }
        }
    }

    // Split pass. The departures of l whose ready time is at least T form a crossing label, which is stored by store_crossing. l keeps the departures whose ready time is at most T. Returns false when l keeps none. A departure whose ready time is exactly T, or which jumps over T, is in both parts. Both parts keep the set U of l, computed from the earliest ready time of l, which contains V and the customers that do not fit and is a subset of the customers unreachable from either part, so Claim 7 holds with it.
    bool split(Label &l) {
        Label C = l;
        restrict_lower_value(C.f, *T);
        if (!C.f.empty()) store_crossing(std::move(C));
        td::restrict_upper(l.f, *T);
        return !l.f.empty();
    }

    // Stores a crossing label unless a crossing label stored at its vertex dominates it, discards the crossing labels that it dominates (Claim 7), and completes it to the end depot.
    void store_crossing(Label &&C) {
        ++res.counters.crossing;
        std::vector<int> &K = cbucket[C.v];
        if (opt.dominance) {
            C.s = shadow(C.f);
            for (int s : K)
                if (L[s].alive && dominates(L[s], C)) { ++res.counters.dominated; return; }
            std::size_t keep = 0;
            for (int s : K) {
                if (!L[s].alive) continue;
                if (dominates(C, L[s])) { L[s].alive = false, Map().swap(L[s].f), L[s].s = {}, ++res.counters.dominated; continue; }
                K[keep++] = s;
            }
            K.resize(keep);
        }
        K.push_back(static_cast<int>(L.size()));
        L.push_back(std::move(C));
        if (L.back().v != 0) complete(static_cast<int>(L.size()) - 1);
    }

    // Limits of the backward half and of the join, read as in the forward half. The label limit counts the labels of both halves, and time and memory are read when count is a multiple of mask + 1.
    bool limits_split(long long count, long long mask) {
        if (opt.label_limit > 0 && res.counters.created + res.counters.bw_created >= opt.label_limit) return stop(Stop::label_limit);
        if ((count & mask) == 0 && opt.time_limit > 0 && elapsed() > opt.time_limit) return stop(Stop::time_limit);
        if ((count & mask) == 0 && opt.memory_limit > 0 && resident_bytes() >= opt.memory_limit) return stop(Stop::memory_limit);
        return false;
    }

    // The map from the arrival time at u to the arrival time at t, on the arrival times of id, in the order of the leg code. The steps are the visit of u, the restriction to the horizon end, the composition with the arc (u, t), and the depot close when t is the end depot.
    bool backward_leg(const Map &id, int u, int t, Map &g) const {
        g = id;
        I.cust[u]->visit(g);
        if (!g.empty()) td::restrict_upper(g, I.hend);
        if (g.empty()) return false;
        g = td::compose(g, *I.a(u, t));
        if (t == 0 && I.close) td::restrict_upper(g, *I.close);
        return !g.empty();
    }

    // Backward labels M and L at the same customer. Every prefix that completes L to a route of the node completes M to one of reduced cost at most that of the first, when U_M is within U_L, q_M <= q_L, and M(a) + (M.cp + pen - M.p) <= L(a) + (L.p - L.cp) on the domain of L, which the domain of M must contain.
    bool backward_dominates(const Label &M, const Label &L) {
        ++res.counters.dom_tests;
        if (M.q > L.q || (M.U & ~L.U).any()) return false;
        return value_dominated(L.f, M.f, (M.cp + penalty(M, L) - M.p) - (L.cp - L.p));
    }

    // Backward bound (Options.backward_bound 1 or 2, split pass with dominance on).
    //
    // Write key(b) = min_duration - p + cp for a backward label b at v, and a(F) = min_duration - p + cp for a crossing label F at u. A prefix of b is a crossing label F alive at the end of the forward half, followed by customers w_1, ..., w_k (k >= 0) that backward extensions put in front of b, such that F, w_1, ..., w_k, b is elementary, within the capacity and on allowed arcs. The value that the join computes for F and the backward label of w_1, ..., w_k, b is at least a(F) + nu + key(b), with nu = mt(u, w_1) + the sum over i of (s_wi - pi_wi + mt(w_i, w_i+1)) and w_k+1 = v. The duration splits into the part of F, the legs (travel >= mt, waiting >= 0) and the part of b, and since the 2 sides are disjoint and a cut has 3 customers, no cut is paid by both sides. The tables below bound a(F) + nu from below over the prefixes.
    //
    // A source is a vertex u, a load and a value a. With backward_bound 2 the sources are the crossing labels alive now, each with its vertex, its load and a(F). No crossing label is created or discarded after the forward half, and the join reads these labels only. With backward_bound 1 the only source is the start depot with load 0 and value 0. a(F) is at least the value nu of the path of F from that source (travel >= mt, waiting >= 0, cp >= 0), so the walk is then the whole route before v.
    //
    // Precondition: the forward half has ended, and build_bounds has run (dominance on). Postcondition: ksource is the least a + (least travel of an allowed arc from u to a customer) over the sources, none when no source has such an arc. kback[x] = pi_x - s_x - (least travel of an allowed arc from x to a customer), 0 when x has no such arc. When gq > 0 (every demand positive and the table small enough), for a customer v and r units of capacity, G1[v, r] is at most a + nu for every source and every walk without 2-cycle from it into v whose load, source included, is at most r units, P1[v, r] is the vertex before v on a walk of value G1 (0 is the start depot), and G2[v, r] bounds those of these walks whose vertex before v is not P1. P1 = -1 when no such walk exists, and has2 = 0 when none has another vertex before v.
    void build_backward_bounds() {
        const int n = I.n, N = n + 1;
        std::vector<Q> out(N);
        std::vector<char> has_out(N, 0);
        for (int u = 0; u <= n; ++u)
            for (int y = 1; y <= n; ++y)
                if (allowed(u, y) && (!has_out[u] || I.mt[u * N + y] < out[u])) out[u] = I.mt[u * N + y], has_out[u] = 1;
        kback.assign(N, Q(0));
        for (int x = 1; x <= n; ++x)
            if (has_out[x]) kback[x] = pi[x] - I.service[x] - out[x];
        struct Source {
            int u;
            long long q;
            Q a;
        };
        std::vector<Source> sources;
        if (opt.backward_bound == 1) sources.push_back({0, 0, Q(0)});
        else
            for (int u = 0; u <= n; ++u)
                for (int fid : cbucket[u])
                    if (L[fid].alive) sources.push_back({u, L[fid].q, Q(min_duration(L[fid].f) - L[fid].p + L[fid].cp)});
        for (const Source &s : sources)
            if (has_out[s.u] && (!ksource || s.a + out[s.u] < *ksource)) ksource = Q(s.a + out[s.u]);
        if (gq == 0) return;  // without the tables of the completion bound, only the knapsack term is used
        const long long R = Rq;
        // src[u, r] is the least value of a source at u of load at most r units, set when have[u, r].
        std::vector<Q> src(N * (R + 1));
        std::vector<char> have(N * (R + 1), 0);
        for (const Source &s : sources) {
            const std::size_t e = s.u * (R + 1) + s.q / gq;  // a load is a sum of demands, so a multiple of gq, at most the capacity
            if (!have[e] || s.a < src[e]) src[e] = s.a, have[e] = 1;
        }
        for (int u = 0; u <= n; ++u)
            for (long long r = 1; r <= R; ++r) {
                const std::size_t e = u * (R + 1) + r;
                if (have[e - 1] && (!have[e] || src[e - 1] < src[e])) src[e] = src[e - 1], have[e] = 1;
            }
        G1.assign(N * (R + 1), Q(0)), G2 = G1, P1.assign(N * (R + 1), -1), has2.assign(N * (R + 1), 0);
        // By increasing r. A customer x before v, of demand d >= 1 unit, reads the entries of r - d, already final.
        for (long long r = 0; r <= R; ++r)
            for (int v = 1; v <= n; ++v) {
                std::optional<Q> b1, b2;
                int p1 = -1;
                for (int x = 0; x <= n; ++x) {
                    if (!allowed(x, v)) continue;
                    // The offer of x as the vertex before v: the least of a source at x and of a walk into x that does not come from v. Each vertex makes 1 offer, so b2 is the least offer of a vertex other than p1.
                    std::optional<Q> c;
                    if (have[x * (R + 1) + r]) c = Q(src[x * (R + 1) + r] + I.mt[x * N + v]);
                    const long long d = I.dem[x] / gq;
                    if (x != 0 && d <= r) {
                        const std::size_t e = x * (R + 1) + (r - d);
                        const bool second = P1[e] == v;
                        if (second ? has2[e] != 0 : P1[e] >= 0) {
                            const Q t = I.mt[x * N + v] + I.service[x] - pi[x] + (second ? G2[e] : G1[e]);
                            if (!c || t < *c) c = t;
                        }
                    }
                    if (!c) continue;
                    if (!b1 || *c < *b1) b2 = b1, b1 = c, p1 = x;
                    else if (!b2 || *c < *b2) b2 = c;
                }
                const std::size_t e = v * (R + 1) + r;
                if (b1) G1[e] = *b1, P1[e] = p1;
                if (b2) G2[e] = *b2, has2[e] = 1;
            }
    }

    // A lower bound of every value that the join computes for a prefix of b, or none when b has no prefix. Precondition: build_backward_bounds has run, and b has its vertex, parent, load, set U, p, cp and map. The knapsack term counts each customer outside U_b at most once, by the Lagrangian bound of the fractional knapsack on the capacity left, valid for any lambda >= 0, with the item order of the completion bound. The table term reads the entry of v at the capacity left. The successor of v in b is visited by b, so it is not the vertex before v.
    std::optional<Q> backward_bound(const Label &b) const {
        if (!ksource) return std::nullopt;  // no source has an arc to a customer, so no label has a prefix
        const Q key = min_duration(b.f) - b.p + b.cp;
        const long long rem = I.cap - b.q;
        std::vector<std::pair<double, int>> items;
        Q gain = 0, lambda = 0;
        for (int x = 1; x <= I.n; ++x) {
            if (b.U[x] || !(kback[x] > 0)) continue;
            if (I.dem[x] == 0) gain += kback[x];
            else items.push_back({kback[x].get_d() / static_cast<double>(I.dem[x]), x});
        }
        std::sort(items.begin(), items.end(), [](const auto &a, const auto &c) { return a.first > c.first || (a.first == c.first && a.second < c.second); });
        long long used = 0;
        for (const auto &[ratio, x] : items) {
            if (I.dem[x] > rem - used) { lambda = kback[x] / integer(I.dem[x]); break; }  // 0 <= used <= rem, no overflow
            used += I.dem[x];
        }
        for (const auto &[ratio, x] : items) {
            const Q t = kback[x] - lambda * integer(I.dem[x]);
            if (t > 0) gain += t;
        }
        Q g = *ksource - gain - lambda * integer(rem);
        if (gq > 0) {
            const std::size_t e = b.v * (Rq + 1) + rem / gq;
            const int succ = b.parent < 0 ? 0 : B[b.parent].v;  // 0 is the end depot, which is not the start depot of P1
            const bool second = succ != 0 && P1[e] == succ;
            if (second ? has2[e] == 0 : P1[e] < 0) return std::nullopt;  // no walk into v, so no prefix
            g = std::max(g, second ? G2[e] : G1[e]);
        }
        return Q(key + g);
    }

    // Backward half of the split pass, by levels of increasing number of customers. A label at u extends the label of its successor t, or the end depot (parent -1), by the leg (u, t). Its map is defined on the arrival times at u from max(T, lower bound of the departure) to the horizon end. An arrival after the horizon end leaves u after it, so none is lost.
    void backward() {
        phase = Phase::backward;
        const Q lo = std::max(*T, I.low), hi = I.hend;
        if (hi < lo) return;
        Map id{{lo, lo, lo}};
        if (hi > lo) id.push_back({hi, hi, hi});
#ifdef KAYROS_EXACT_TEST_HOOKS
        if (opt.on_crossing)
            for (int u = 0; u <= I.n; ++u)
                for (int fid : cbucket[u])
                    if (L[fid].alive) opt.on_crossing(path(fid));
#endif
        const bool bounded = opt.dominance && opt.backward_bound != 0;
        if (bounded) build_backward_bounds();
        std::vector<std::vector<int>> level(I.n + 1);
        level[0].push_back(-1);
        Counters &st = res.counters;
        for (int k = 0; k < I.n && !limit_hit; ++k) {
            res.level = k + 1;
            for (std::size_t li = 0; li < level[k].size() && !limit_hit; ++li) {
                const int pid = level[k][li];
                if (pid >= 0 && !B[pid].alive) continue;
                const int t = pid < 0 ? 0 : B[pid].v;
                for (int u = 1; u <= I.n; ++u) {
                    const Label *P = pid < 0 ? nullptr : &B[pid];
                    const long long q = P ? P->q : 0;
                    if ((P && P->V[u]) || q + I.dem[u] > I.cap || !allowed(u, t)) continue;
                    Label N;
                    if (!backward_leg(id, u, t, N.f)) continue;
                    if (P && (N.f = compose_maps(N.f, P->f)).empty()) continue;
                    N.v = u, N.parent = pid, N.nvis = k + 1, N.q = q + I.dem[u];
                    if (P) N.V = P->V, N.p = P->p, N.cp = P->cp, N.cnt = P->cnt;
                    else N.p = 0, N.cp = 0, N.cnt.assign(cuts.size(), 0);
                    N.V[u] = true, N.p += pi[u];
                    for (int c : cuts_of[u])
                        if (N.cnt[c] < 2 && ++N.cnt[c] == 2) N.cp += w[c];
                    // Unreachable customers (Claim 8) by the capacity alone, since no prefix of the label visits a customer that does not fit.
                    N.U = N.V;
                    for (int x = 1; x <= I.n; ++x)
                        if (!N.V[x] && N.q + I.dem[x] > I.cap) N.U[x] = true;
                    ++st.bw_created;
                    // Dropped before any dominance test and before it is stored (backward bound), when no prefix exists or every value of the join with the label or with a label that extends it is at least 0.
                    if (bounded) {
                        const std::optional<Q> lb = backward_bound(N);
                        if (!lb || *lb >= 0) {
                            ++st.bw_pruned;
#ifdef KAYROS_EXACT_TEST_HOOKS
                            if (opt.on_backward_drop) {
                                std::vector<int> suffix{u};
                                for (int x = pid; x >= 0; x = B[x].parent) suffix.push_back(B[x].v);
                                opt.on_backward_drop(suffix);
                            }
#endif
                            if (limits_split(st.bw_created, 255)) break;
                            continue;
                        }
                    }
                    std::vector<int> &K = bbucket[u];
                    if (opt.dominance) {
                        bool out = false;
                        for (int s : K)
                            if (B[s].alive && backward_dominates(B[s], N)) { out = true; break; }
                        if (out) { ++st.bw_dominated; if (limits_split(st.bw_created, 255)) break; continue; }
                        std::size_t keep = 0;
                        for (int s : K) {
                            if (!B[s].alive) continue;
                            if (backward_dominates(N, B[s])) { B[s].alive = false, Map().swap(B[s].f), ++st.bw_dominated; continue; }
                            K[keep++] = s;
                        }
                        K.resize(keep);
                    }
                    K.push_back(static_cast<int>(B.size()));
                    level[k + 1].push_back(static_cast<int>(B.size()));
                    B.push_back(std::move(N));
                    if (limits_split(st.bw_created, 255)) break;
                }
            }
        }
    }

    // Join of the split pass: every crossing label F at u with every backward label at a successor v of u, on disjoint customer sets within the capacity. With dominance on, the scan of the backward labels at v, by increasing key, stops at the first one with (min_duration - p + cp of F) + mt(u, v) + key >= 0. Every later pair has the same bound, and its reduced cost is at least that bound: the duration splits into the 3 parts, and since the sides are disjoint and a cut has 3 customers, no cut is paid by both sides, so the penalty of the pair is at least F.cp + cp of the backward label.
    void join() {
        phase = Phase::join;
        const int N = I.n + 1;
        std::vector<std::vector<std::pair<Q, int>>> sorted(N);
        for (int v = 1; v <= I.n; ++v) {
            for (int b : bbucket[v])
                if (B[b].alive) sorted[v].push_back({min_duration(B[b].f) - B[b].p + B[b].cp, b});
            std::sort(sorted[v].begin(), sorted[v].end(), [](const auto &x, const auto &y) { return x.first < y.first || (x.first == y.first && x.second < y.second); });
        }
        Counters &st = res.counters;
        for (int u = 0; u <= I.n && !limit_hit; ++u)
            for (int fid : cbucket[u]) {
                if (!L[fid].alive) continue;
                const Label &F = L[fid];
                Map g = F.f;
                td::restrict_upper(g, I.hend);
                if (g.empty()) continue;
                const Q a = min_duration(F.f) - F.p + F.cp;
                const std::vector<int> pre = path(fid);
                for (int v = 1; v <= I.n && !limit_hit; ++v) {
                    if (F.V[v] || !allowed(u, v)) continue;
                    const Q base = a + I.mt[u * N + v];
                    std::optional<Map> arrival;  // at v, composed on the first pair that needs it
                    for (const auto &[key, b] : sorted[v]) {
                        ++st.join_pairs;
                        if (limits_split(st.join_pairs, 4095)) break;
                        if (opt.dominance && base + key >= 0) { ++st.join_pruned; break; }
                        const Label &Bl = B[b];
                        if ((F.V & Bl.V).any() || Bl.q > I.cap - F.q) continue;
                        if (!arrival) arrival = td::compose(g, *I.a(u, v));
                        const Map r = compose_maps(*arrival, Bl.f);
                        if (r.empty()) continue;
                        Q cp = 0;
                        for (std::size_t c = 0; c < cuts.size(); ++c)
                            if (F.cnt[c] + Bl.cnt[c] >= 2) cp += w[c];
                        std::vector<int> route = pre;
                        for (int x = b; x >= 0; x = B[x].parent) route.push_back(B[x].v);
                        const Q dur = min_duration(r);
                        record(route, dur, dur - F.p - Bl.p + cp);
                    }
                }
            }
    }
};

}  // namespace

Map initial_curve(const Instance &I) {
    if (I.high < I.low) return {};
    Map f{{I.low, I.low, I.low}};
    if (I.high > I.low) f.push_back({I.high, I.high, I.high});
    return f;
}

// One leg as in td::arrival_curve: restrict to the horizon end, compose, visit (customer) or close (depot).
bool extend_curve(const Instance &I, Map &f, int v, int w) {
    td::restrict_upper(f, I.hend);
    if (f.empty()) return false;
    f = td::compose(f, *I.a(v, w));
    if (w != 0) I.cust[w]->visit(f);
    else if (I.close) td::restrict_upper(f, *I.close);
    return !f.empty();
}

Q min_duration(const Map &f) {
    Q best = f.front().at - f.front().x;
    for (std::size_t i = 1; i < f.size(); ++i) best = std::min(best, Q(f[i].at - f[i].x));
    return best;
}

std::optional<Q> path_duration(const Instance &I, const std::vector<int> &customers) {
    Map f = initial_curve(I);
    int v = 0;
    for (std::size_t k = 0; k <= customers.size(); ++k) {
        if (f.empty()) return std::nullopt;
        const int w = k < customers.size() ? customers[k] : 0;
        if (w < 0 || w > I.n || !I.a(v, w)) return std::nullopt;
        if (!extend_curve(I, f, v, w)) return std::nullopt;
        v = w;
    }
    return min_duration(f);
}

bool curve_dominated(const Map &f, const Map &g, const Q &delta, long long *scans) {
    if (f.back().x + delta > g.back().x) return false;
    auto G = [&](const Q &b, bool right) {
        Q z = b + delta;
        return z < g.front().x ? g.front().at : eval(g, z, right);
    };
    if (G(f.front().x, false) > f.front().at) return false;  // cheap necessary test
    if (scans) ++*scans;
    std::vector<Q> bp;
    bp.reserve(f.size() + g.size());
    std::size_t i = 0, j = 0;
    while (i < f.size() || j < g.size()) {
        Q b;
        if (j == g.size() || (i < f.size() && f[i].x <= g[j].x - delta)) b = f[i++].x;
        else {
            b = g[j++].x - delta;
            if (!(f.front().x < b && b < f.back().x)) continue;
        }
        if (bp.empty() || bp.back() != b) bp.push_back(std::move(b));
    }
    for (std::size_t k = 0; k < bp.size(); ++k) {
        if (G(bp[k], false) > eval(f, bp[k], false)) return false;
        if (k + 1 < bp.size() && G(bp[k], true) > eval(f, bp[k], true)) return false;
    }
    return true;
}

bool shadow_rejects(const Map &f, const Map &g, const Q &delta) { return shadow_rejects(shadow(f), shadow(g), down(delta)); }

long long resident_bytes() {
#ifdef __linux__
    std::FILE *f = std::fopen("/proc/self/statm", "r");
    if (!f) return 0;
    long long size = 0, resident = 0;
    const int read = std::fscanf(f, "%lld %lld", &size, &resident);
    std::fclose(f);
    if (read != 2) return 0;
    return resident * static_cast<long long>(sysconf(_SC_PAGESIZE));
#else
    return 0;
#endif
}

Result price(const Instance &instance, const Duals &duals, const Options &options) {
    Pricer P(instance, duals, options);
    P.run();
    if (P.T && !P.limit_hit && P.res.counters.crossing > 0) P.backward();
    if (P.T && !P.limit_hit && P.res.counters.crossing > 0) P.join();
    P.res.seconds = P.elapsed();
    if (P.limit_hit) {
        P.res.status = Status::unresolved;
        P.res.min_rc.reset();
        P.res.best_route.clear();
    } else {
        P.res.level = 0;
        if ((P.res.counters.pruned > 0 || P.res.counters.join_pruned > 0 || P.res.counters.bw_pruned > 0) && (!P.res.min_rc || *P.res.min_rc > 0)) {
            P.res.min_rc = Q(0);  // a dropped label may lead to the minimum, which is then at least 0
            P.res.best_route.clear();
        }
    }
    return std::move(P.res);
}

}  // namespace kayros::exact
