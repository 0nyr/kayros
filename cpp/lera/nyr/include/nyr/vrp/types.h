#pragma once

#include <bitset>
#include <cstdint>

// MAX_N is the maximum number of vertices an instance may have, we need this at compilation time for bitset purposes.
#ifndef MAX_N
#define MAX_N 102
#endif

namespace nyr
{

typedef double TimeUnit; // Represents time (time point or duration).
using CapacityUnit = std::int64_t; // MAMUT vehicle capacity and customer demand.
typedef double ProfitUnit; // Represents the profit of vertices.
typedef std::bitset<MAX_N> VertexSet; // Set of vertices.

} // namespace nyr