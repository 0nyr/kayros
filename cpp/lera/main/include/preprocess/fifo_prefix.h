// Search preprocessing only. The ledger continues to use all original ATF knots.
#pragma once

#include <algorithm>
#include <cmath>
#include <optional>
#include <utility>
#include <vector>
#include "bcp/exact_cost.h"
#include "goc/goc.h"

namespace solver::fifo_prefix
{
using goc::Interval;
using goc::PWLFunction;
using goc::Vertex;
using nlohmann::json;

// For a continuous FIFO arrival the feasible departures form a prefix.
// Invert the close on the original knots. An entire plateau at the close survives.
inline std::optional<double> cutoff(const std::vector<double>& x, const std::vector<double>& y, double close)
{
    if (x.size() != y.size() || x.empty() || !std::isfinite(close) || close < y.front()) return {};
    for (size_t k = 0; k < x.size(); ++k) {
        if (!std::isfinite(x[k]) || !std::isfinite(y[k])) return {};
        if (k && (x[k-1] >= x[k] || y[k-1] > y[k])) return {};
    }
    const size_t k = std::upper_bound(y.begin(), y.end(), close) - y.begin();
    if (k == y.size()) return x.back();
    const ExactCost left(x[k-1]), bottom(y[k-1]);
    const ExactCost q = left + (ExactCost(close) - bottom) * (ExactCost(x[k]) - left) /
                               (ExactCost(y[k]) - bottom);
    return -binary64_at_least(-q);
}

// A genuine domain discontinuity prior to clipping cannot be repaired here.
inline bool contiguous(const PWLFunction& f)
{
    if (f.Empty()) return false;
    double end = f.Domain().left;
    for (const auto& p : f.Pieces()) {
        if (p.is_vertical() || p.domain.left != end || p.domain.right < end) return false;
        end = p.domain.right;
    }
    return true;
}

// Reconstruct the function exactly as VRPInstance::from_json will, including the
// travel-time serialization. Check each side of every join, even at point pieces.
inline PWLFunction roundtrip(const PWLFunction& tau)
{
    const json stored = tau;
    const PWLFunction read = stored.get<PWLFunction>();
    return read + PWLFunction::IdentityFunction(read.Domain());
}

// Inverse swaps the first left ordinate and all right ordinates into
// abscissae. Even a single reversed pair can overlap after time reflection.
inline bool decreasing_knots(const PWLFunction& arr)
{
    if (arr.Empty()) return false;
    double previous = arr.Piece(0).Value(arr.Domain().left);
    for (const auto& p : arr.Pieces()) {
        const double right = p.Value(p.domain.right);
        if (right < previous) return true;
        previous = right;
    }
    return false;
}

inline bool valid(const PWLFunction& tau, Interval domain, Interval head)
{
    const auto arr = roundtrip(tau);
    if (!contiguous(arr) || arr.Domain().left != domain.left || arr.Domain().right != domain.right) return false;
    double previous = head.left;
    for (const auto& p : arr.Pieces()) {
        const double left = p.Value(p.domain.left), right = p.Value(p.domain.right);
        if (!(previous <= left && left <= right && right <= head.right)) return false;
        previous = right;
    }
    return true;
}

// Rebuild the search graph from original FIFO knots when the clipped
// affine coefficients do not survive serialization. Include the end of
// waiting, and evaluate every departure with rational interpolation.
inline std::optional<PWLFunction> rebuild(const std::vector<double>& x, const std::vector<double>& y,
                                         Interval domain, Interval head, double service)
{
    std::vector<double> knots{domain.left};
    const ExactCost opening = ExactCost(head.left) - ExactCost(service);
    for (size_t h = 1; h < x.size(); ++h) {
        if (y[h-1] < opening && opening < y[h]) {
            const ExactCost crossing = ExactCost(x[h-1]) + (opening - ExactCost(y[h-1])) *
                (ExactCost(x[h]) - ExactCost(x[h-1])) / (ExactCost(y[h]) - ExactCost(y[h-1]));
            const double wait = nearest_binary64(crossing);
            if (knots.back() < wait && wait < domain.right) knots.push_back(wait);
        }
        if (knots.back() < x[h] && x[h] < domain.right) knots.push_back(x[h]);
    }
    knots.push_back(domain.right);
    auto ordinate = [&](double t) {
        const size_t h = std::lower_bound(x.begin(), x.end(), t) - x.begin();
        ExactCost value(y[h]);
        if (x[h] != t) {
            value -= (ExactCost(x[h]) - ExactCost(t)) * (ExactCost(y[h]) - ExactCost(y[h-1])) /
                     (ExactCost(x[h]) - ExactCost(x[h-1]));
        }
        return std::clamp(nearest_binary64(value + ExactCost(service)), head.left, head.right);
    };

    // An affine line stores slope and intercept. A shared endpoint can
    // round differently on its two sides after subtraction and addition
    // of the identity. Try nearby endpoint representations, keeping the
    // domain fixed. Never relax the post-serialization FIFO/window tests.
    PWLFunction tau;
    double previous = head.left;
    for (size_t h = 1; h < knots.size(); ++h) {
        const double a = knots[h-1], b = knots[h];
        const double left = ordinate(a), right = ordinate(b);
        bool found = false;
        double l = left;
        for (int i = 0; i <= 16 && !found && l <= head.right; ++i, l = std::nextafter(l, INFINITY)) {
            double r = std::max(right, l);
            for (int j = 0; j <= 16 && l <= r; ++j, r = std::nextafter(r, -INFINITY)) {
                const goc::LinearFunction line({a, l-a}, {b, r-b});
                const PWLFunction read = roundtrip(PWLFunction({line}));
                if (!contiguous(read)) continue;
                const double lo = read.Value(a), hi = read.Value(b);
                if (!(previous <= lo && lo <= hi && hi <= head.right)) continue;
                tau.AddPiece(line);
                previous = hi;
                found = true;
                break;
            }
        }
        if (!found) return {};
    }
    if (!valid(tau, domain, head)) return {};
    return tau;
}

inline std::optional<PWLFunction> repair(const json& instance, Vertex i, Vertex j, double close,
                                        Interval tail, Interval head, const PWLFunction& original,
                                        const PWLFunction& arrival, const PWLFunction& clipped, double service = 0.0)
{
    if (goc::step_exact_arithmetic() || clipped.Empty()) return {};
    int k = 1;
    while (k < clipped.PieceCount() && clipped.Piece(k-1).domain.right == clipped.Piece(k).domain.left) ++k;
    if (k == clipped.PieceCount()) {
        // Only a near-plateau can reverse its knots through rounding.
        bool near_plateau = false;
        for (int h = 1; h < k; ++h)
            if (clipped.Piece(h).Value(clipped.Piece(h).domain.right) -
                clipped.Piece(h-1).Value(clipped.Piece(h-1).domain.right) <= goc::EPS) near_plateau = true;
        if (!near_plateau || !contiguous(clipped) ||
            !decreasing_knots(roundtrip(clipped - PWLFunction::IdentityFunction(original.Domain())))) return {};
    } else if (clipped.Piece(k-1).domain.right > clipped.Piece(k).domain.left) return {};
    if (!contiguous(original) || !contiguous(arrival) || !goc::has_key(instance, "mamut_raw")) return {};

    const Vertex dest = j == instance.at("end_depot").get<Vertex>() ? 0 : j;
    for (const auto& arc : instance.at("mamut_raw").at("atfs")) {
        if (arc.at(0).get<Vertex>() != i || arc.at(1).get<Vertex>() != dest) continue;
        const auto x = arc.at(2).get<std::vector<double>>();
        const auto y = arc.at(3).get<std::vector<double>>();
        const auto latest = cutoff(x, y, close);
        if (!latest || x.front() != original.Domain().left || x.back() != original.Domain().right) return {};
        const double start = std::max(tail.left, x.front());
        const double stop = std::min(tail.right, *latest);
        if (start != clipped.Domain().left || stop < start) return {};

        // A clipped gap may hide a feasible plateau. Use the raw continuous
        // function over the entire prefix instead of bridging clipped pieces.
        if (clipped.Piece(k-1).domain.right < stop) return rebuild(x, y, {start, stop}, head, service);
        PWLFunction prefix;
        for (int h = 0; h < k; ++h) {
            const auto& p = clipped.Piece(h);
            if (p.domain.left > stop) break;
            if (p.domain.right <= stop) prefix.AddPiece(p);
            else prefix.AddPiece(p.RestrictDomain({start, stop}));
        }
        auto tau = prefix - PWLFunction::IdentityFunction(original.Domain());
        if (!valid(tau, {start, stop}, head)) return rebuild(x, y, {start, stop}, head, service);
        return tau;
    }
    return {};
}
} // namespace solver::fifo_prefix
