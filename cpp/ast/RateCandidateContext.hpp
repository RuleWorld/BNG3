#pragma once

#include <cstddef>
#include <vector>

namespace BNGcore {
class Node;
}

namespace bng::ast {

class SpeciesGraph;

// Structural information available for one candidate reaction. Mapped
// molecules follow compiled reactant-pattern order; product graphs and their
// pattern indices appear once the transformation is constructed. This context
// contains graph structure and whole-species compartment metadata only, never
// populations or state.
struct RateCandidateContext {
    std::vector<const SpeciesGraph *> speciesGraphs;
    std::vector<std::vector<const BNGcore::Node *>> mappedMolecules;
    std::vector<const SpeciesGraph *> productSpeciesGraphs;
    std::vector<std::size_t> productPatternIndices;
};

} // namespace bng::ast
