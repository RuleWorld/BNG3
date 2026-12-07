#pragma once

#include <cstddef>
#include <cstdint>

namespace nfnext::detail {

#if defined(__SIZEOF_INT128__)
using TernaryMatchCount = unsigned __int128;
#else
using TernaryMatchCount = std::uint64_t;
#endif

inline constexpr bool ternaryMatchCountFits(
    std::size_t first, std::size_t second, std::size_t third) {
    // Each side of the inclusion-exclusion subtraction is at most three
    // times the Cartesian product. Divide first so the check cannot overflow.
    constexpr TernaryMatchCount limit = (~TernaryMatchCount{0}) / 3;
    return first == 0 || second == 0 || third == 0 ||
           third <= limit / first / second;
}

}  // namespace nfnext::detail
