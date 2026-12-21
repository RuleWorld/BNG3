#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include "Rxn.hpp"

namespace bng::ast {

class RxnList {
public:
    bool add(Rxn reaction);
    bool containsLabel(const std::string& label) const;
    std::size_t size() const;
    const std::vector<Rxn>& all() const;

private:
    // Compact open-addressed table for the common case (<=2 reactants, <=2 products,
    // no delay expression, and no rule-origin signature boundary). Eliminates per-reaction
    // heap-allocated signature strings and std::unordered_map node allocations.
    struct FastSlot {
        std::size_t r0 = 0;
        std::size_t r1 = 0;
        std::size_t p0 = 0;
        std::size_t p1 = 0;
        std::size_t hash = 0;
        std::size_t rxnIdx = 0;
        std::uint8_t nR = 0;
        std::uint8_t nP = 0;
        std::uint8_t flags = 0;
        bool occupied = false;
        std::string rateLaw;
    };

    void growFastTable();

    std::vector<Rxn> reactions_;
    std::vector<FastSlot> fastTable_;
    std::size_t fastCount_ = 0;
    std::unordered_map<std::string, std::size_t> indexBySignature_;
};

} // namespace bng::ast
