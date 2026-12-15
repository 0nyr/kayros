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
inline bool valid(const PWLFunction& tau, Interval domain, Interval head)
{
    const json stored = tau;
    const PWLFunction read = stored.get<PWLFunction>();
    const auto arr = read + PWLFunction::IdentityFunction(read.Domain());
    if (!contiguous(arr) || arr.Domain().left != domain.left || arr.Domain().right != domain.right) return false;
    double previous = head.left;
    for (const auto& p : arr.Pieces()) {
        const double left = p.Value(p.domain.left), right = p.Value(p.domain.right);
        if (!(previous <= left && left <= right && right <= head.right)) return false;
        previous = right;
    }
    return true;
}

inline std::optional<PWLFunction> repair(const json& instance, Vertex i, Vertex j, double close,
                                        Interval tail, Interval head, const PWLFunction& original,
                                        const PWLFunction& arrival, const PWLFunction& clipped)
{
    if (goc::step_exact_arithmetic()) return {};
    int k = 1;
    while (k < clipped.PieceCount() && clipped.Piece(k-1).domain.right == clipped.Piece(k).domain.left) ++k;
    if (k >= clipped.PieceCount() || clipped.Piece(k-1).domain.right >= clipped.Piece(k).domain.left) return {};
    if (!contiguous(original) || !contiguous(arrival) || !goc::has_key(instance, "mamut_raw")) return {};

    const Vertex dest = j == instance.at("end_depot").get<Vertex>() ? 0 : j;
    for (const auto& arc : instance.at("mamut_raw").at("atfs")) {
        if (arc.at(0).get<Vertex>() != i || arc.at(1).get<Vertex>() != dest) continue;
        const auto x = arc.at(2).get<std::vector<double>>();
        const auto y = arc.at(3).get<std::vector<double>>();
        const auto latest = cutoff(x, y, close);
        if (!latest || x.front() != original.Domain().left || x.back() != original.Domain().right) return {};
        const double start = std::max(tail.left, x.front());
        const double stop = std::min({tail.right, *latest, clipped.Piece(k-1).domain.right});
        if (start != clipped.Domain().left || stop < start) return {};

        // Keep only the first connected component. Never join over the gap.
        PWLFunction prefix;
        for (int h = 0; h < k; ++h) {
            const auto& p = clipped.Piece(h);
            if (p.domain.left > stop) break;
            if (p.domain.right <= stop) prefix.AddPiece(p);
            else prefix.AddPiece(p.RestrictDomain({start, stop}));
        }
        auto tau = prefix - PWLFunction::IdentityFunction(original.Domain());
        if (!valid(tau, {start, stop}, head)) return {};
        return tau;
    }
    return {};
}
} // namespace solver::fifo_prefix
