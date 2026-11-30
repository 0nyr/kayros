// Curve operations of the exact layer that the exact header of MAMUT-routing-lib (td_exact.hpp) does not provide, used by the split pass of exact_pricing.cpp.
//
// A map is a td::Map, a list of knots (x, at, right) with strictly increasing x, at <= right at each knot, and at of each knot at least right of the knot before. Its domain is [first x, last x]. Its value at a knot is at, between 2 knots it is affine from right of the left knot to at of the right knot, so it is nondecreasing and left-continuous, and right is the right limit at a knot. The last knot has right = at. The maps built by the header and by the pass are of this form.
#pragma once

#include <mamut_routing_lib/td_exact.hpp>

namespace kayros::exact {

namespace td = mamut_routing::td_exact;
using td::Map;
using td::Q;

// Precondition, f is a nonempty map and z lies in its domain. Postcondition, the result is the value of f at z, or its right limit at z when right is set.
Q eval(const Map &f, const Q &z, bool right);

// Precondition, f is a map, possibly empty. Postcondition, f becomes empty when its value at its last knot is below T. Else, with x0 the least x of the domain where f(x) >= T or where the right limit of f is at least T, f is restricted to [x0, last x] and its value at x0 is set to max(f(x0), T). Every other value and right limit is unchanged, so on its domain f becomes max(f, T).
void restrict_lower_value(Map &f, const Q &T);

// Precondition, inner and outer are nonempty maps, and the value of inner at its first knot is at least the first x of outer whenever it is at most the last x of outer. Postcondition, the result is the map outer(inner(x)) on the x of the domain of inner where inner(x) is at most the last x of outer (an initial segment, since inner is nondecreasing), empty when there is none, with the right limits of that composition. It is td::compose of the header with a map in the place of an ATF.
Map compose_maps(Map inner, const Map &outer);

// Precondition, L and M are nonempty maps. Postcondition, the result is true iff the domain of M contains the domain of L and M(a) + c <= L(a) for every a of the domain of L, which by left continuity also gives the inequality between right limits.
bool value_dominated(const Map &L, const Map &M, const Q &c);

}  // namespace kayros::exact
