// Curve operations of the exact layer. See curves.h for the form of a map and the contract of each function.
#include "exact/curves.h"

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace kayros::exact {

Q eval(const Map &f, const Q &z, bool right) {
    auto it = std::upper_bound(f.begin(), f.end(), z, [](const Q &x, const td::Knot &k) { return x < k.x; });
    const td::Knot &k = *(it - 1);
    if (k.x == z) return right ? k.right : k.at;
    const td::Knot &k1 = *it;
    return k.right + (k1.at - k.right) * (z - k.x) / (k1.x - k.x);
}

void restrict_lower_value(Map &f, const Q &T) {
    if (f.empty() || f.back().at < T) {
        f.clear();
        return;
    }
    std::size_t i = 0;
    while (f[i].at < T) ++i;  // ends at the last knot at the latest, since its value is at least T
    if (i == 0) return;
    const td::Knot &a = f[i - 1], &b = f[i];
    Map g;
    // The values reach T at a (by its right limit) or inside (a.x, b.x], where the piece is affine from a.right < T to b.at >= T.
    if (a.right >= T) g.push_back({a.x, T, a.right});
    else {
        Q x0 = td::crossing(a, b, T);
        if (x0 < b.x) g.push_back({std::move(x0), T, T});
    }
    for (std::size_t k = i; k < f.size(); ++k) g.push_back(f[k]);
    f.swap(g);
}

namespace {

// A map read as the outer function of a composition, with the value() of td::Arc: the attained value at a knot, its right limit on request, and the affine piece between knots. Calls must come with nondecreasing z inside the domain of the map.
struct MapArc {
    const Map &knots;
    std::vector<Q> slopes;
    explicit MapArc(const Map &k) : knots(k) {
        for (std::size_t i = 1; i < knots.size(); ++i) slopes.emplace_back((knots[i].at - knots[i - 1].right) / (knots[i].x - knots[i - 1].x));
    }
    Q value(const Q &z, bool right_limit, std::size_t &cursor) const {
        while (cursor + 1 < knots.size() && knots[cursor + 1].x <= z) ++cursor;
        const td::Knot &k = knots[cursor];
        if (z == k.x) return right_limit ? k.right : k.at;
        return k.right + slopes[cursor] * (z - k.x);
    }
};

}  // namespace

Map compose_maps(Map inner, const Map &outer) {
    td::restrict_upper(inner, outer.back().x);
    if (inner.empty()) return {};
    if (inner.front().at < outer.front().x) throw std::logic_error("compose_maps: a value of the inner map lies below the domain of the outer map");
    // From here, the loop of td::compose with the outer map in the place of the ATF. Every z read lies in [outer.front().x, outer.back().x]. With 1 knot in outer, every z equals its x, so value() never reads a slope.
    MapArc arc(outer);
    Map result;
    result.reserve(inner.size() + outer.size());
    std::size_t cursor = 0;
    for (std::size_t i = 0; i < inner.size(); ++i) {
        const td::Knot &a = inner[i];
        Q at = arc.value(a.at, false, cursor);
        if (i + 1 == inner.size()) {
            result.push_back({a.x, at, at});
            break;
        }
        const td::Knot &b = inner[i + 1];
        const bool increasing = a.right < b.at;
        // On a plateau of inner the composition keeps the attained value of outer, also right after a.x.
        Q right = arc.value(a.right, increasing, cursor);
        result.push_back({a.x, std::move(at), std::move(right)});
        while (cursor + 1 < outer.size() && outer[cursor + 1].x < b.at) {
            const td::Knot &k = outer[++cursor];
            result.push_back({td::crossing(a, b, k.x), k.at, k.right});
        }
    }
    return result;
}

bool value_dominated(const Map &L, const Map &M, const Q &c) {
    if (M.front().x > L.front().x || M.back().x < L.back().x) return false;
    // Breakpoints: the knots of L and the knots of M inside the domain of L. Between 2 consecutive ones both maps are affine, so the value at each breakpoint and the right limit at each but the last decide the inequality.
    std::vector<Q> bp;
    std::size_t i = 0, j = 0;
    while (i < L.size() || j < M.size()) {
        Q b;
        if (j == M.size() || (i < L.size() && L[i].x <= M[j].x)) b = L[i++].x;
        else {
            b = M[j++].x;
            if (!(L.front().x < b && b < L.back().x)) continue;
        }
        if (bp.empty() || bp.back() != b) bp.push_back(std::move(b));
    }
    for (std::size_t k = 0; k < bp.size(); ++k) {
        if (eval(M, bp[k], false) + c > eval(L, bp[k], false)) return false;
        if (k + 1 < bp.size() && eval(M, bp[k], true) + c > eval(L, bp[k], true)) return false;
    }
    return true;
}

}  // namespace kayros::exact
