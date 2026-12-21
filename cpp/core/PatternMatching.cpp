#include "core/PatternMatching.hpp"

#include <array>
#include <memory>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "ast/SpeciesGraph.hpp"
#include "core/BNGcore.hpp"
#include "core/Ullmann.hpp"

namespace bng::core {
namespace {

inline bool isBondNode(const BNGcore::Node& node) {
    return node.get_type().is_bond_type();
}

inline bool isWildcardBondNode(const BNGcore::Node& node) {
    if (!isBondNode(node) || node.in_degree() != 1) return false;
    const auto& st = node.get_state();
    return st.is_wildcard() || st == BNGcore::BOUND_STATE;
}

inline bool isComponentNode(const BNGcore::Node& node) {
    if (isBondNode(node)) return false;
    for (auto edge = node.edges_in_begin(); edge != node.edges_in_end(); ++edge) {
        if (!isBondNode(**edge)) return true;
    }
    return false;
}

inline bool isMoleculeNode(const BNGcore::Node& node) {
    return !isBondNode(node) && !isComponentNode(node);
}

// Precomputed per-pattern-node semantic checks so every Ullmann candidate is
// validated directly on `Node* const* cur_map` with zero heap allocations,
// zero std::map lookups, and zero get_BNG2_string() calls.
struct PatternNodeCheck {
    bool isMol = false;
    bool isComp = false;
    // 0 = exact bond count, 1 = at least (!+), 2 = any (!?)
    uint8_t bondMode = 0;
    std::size_t patternBondCount = 0;
    const std::string* requiredComp = nullptr;
};

struct CompiledPatternSpec {
    std::vector<PatternNodeCheck> checks;
    std::vector<std::size_t> keyNodeRows;
    bool hasWildcardBond = false;
    bool hasAnyCompCheck = false;
    std::size_t firstMolRow = static_cast<std::size_t>(-1);
    const BNGcore::Node* firstMolNode = nullptr;
};

CompiledPatternSpec compilePatternSpec(const BNGcore::PatternGraph& pattern) {
    CompiledPatternSpec spec;
    const auto& pNodes = pattern.node_vector();
    const std::size_t pa = pNodes.size();
    spec.checks.resize(pa);
    spec.keyNodeRows.reserve(pa);

    for (std::size_t i = 0; i < pa; ++i) {
        const BNGcore::Node* pn = pNodes[i];
        auto& chk = spec.checks[i];
        if (isWildcardBondNode(*pn)) {
            spec.hasWildcardBond = true;
        } else {
            spec.keyNodeRows.push_back(i);
        }

        if (isMoleculeNode(*pn)) {
            chk.isMol = true;
            if (spec.firstMolNode == nullptr) {
                spec.firstMolNode = pn;
                spec.firstMolRow = i;
            }
            if (!pn->get_compartment().empty()) {
                chk.requiredComp = &pn->get_compartment();
            }
        } else if (isComponentNode(*pn)) {
            chk.isComp = true;
            spec.hasAnyCompCheck = true;
            bool hasAnyWild = false;
            bool hasBoundWild = false;
            std::size_t bondCount = 0;
            for (auto edge = pn->edges_out_begin(); edge != pn->edges_out_end(); ++edge) {
                const BNGcore::Node* b = *edge;
                if (!isBondNode(*b)) continue;
                ++bondCount;
                const auto& st = b->get_state();
                if (st.is_wildcard()) {
                    hasAnyWild = true;
                } else if (b->in_degree() == 1 && st == BNGcore::BOUND_STATE) {
                    hasBoundWild = true;
                }
            }
            chk.patternBondCount = bondCount;
            chk.bondMode = hasAnyWild ? 2 : (hasBoundWild ? 1 : 0);
        }
    }
    return spec;
}

inline bool matchRespectsBioNetGenSemantics(
    const CompiledPatternSpec& spec,
    BNGcore::Node* const* cur,
    std::size_t pa) {
    for (std::size_t i = 0; i < pa; ++i) {
        const auto& chk = spec.checks[i];
        const BNGcore::Node* target = cur[i];
        if (target == nullptr) return false;
        // UllmannSGIso already verified type + state + compartment compatibility via
        // Node::matches_without_type_check; verify molecule/component role and
        // exact/bounded bond cardinality.
        if (chk.isMol) {
            if (!isMoleculeNode(*target)) return false;
            if (chk.requiredComp != nullptr && target->get_compartment() != *chk.requiredComp) {
                return false;
            }
        } else {
            if (isMoleculeNode(*target)) return false;
            if (chk.isComp && chk.bondMode != 2) {
                std::size_t targetBonds = 0;
                for (auto edge = target->edges_out_begin();
                     edge != target->edges_out_end(); ++edge) {
                    if (isBondNode(**edge)) ++targetBonds;
                }
                if (chk.bondMode == 1) {
                    if (targetBonds < chk.patternBondCount) return false;
                } else {
                    if (targetBonds != chk.patternBondCount) return false;
                }
            }
        }
    }
    return true;
}

struct CachedPatternEntry {
    const BNGcore::PatternGraph* pattern = nullptr;
    uint64_t version = 0;
    CompiledPatternSpec spec;
    std::unique_ptr<BNGcore::UllmannSGIso> matcher;
};

CachedPatternEntry& acquireCachedMatcher(
    const BNGcore::PatternGraph& pattern,
    const BNGcore::PatternGraph& target) {
    constexpr std::size_t kCacheSize = 16;
    thread_local std::array<CachedPatternEntry, kCacheSize> cache{};
    thread_local std::size_t nextEvict = 0;

    const uint64_t ver = pattern.structure_version();
    for (auto& entry : cache) {
        if (entry.pattern == &pattern && entry.version == ver && entry.matcher) {
            entry.matcher->reset_target(target);
            return entry;
        }
    }

    auto& slot = cache[nextEvict];
    nextEvict = (nextEvict + 1) & (kCacheSize - 1);
    slot.pattern = &pattern;
    slot.version = ver;
    slot.spec = compilePatternSpec(pattern);
    slot.matcher = std::make_unique<BNGcore::UllmannSGIso>(pattern, target);
    return slot;
}

} // namespace

bool patternMatchesSpecies(const BNGcore::PatternGraph& pattern,
                           const BNGcore::PatternGraph& target) {
    if (pattern.empty()) return true;
    if (target.empty()) return false;
    auto& entry = acquireCachedMatcher(pattern, target);
    const auto& spec = entry.spec;
    auto& matcher = *entry.matcher;
    bool matched = false;
    matcher.for_each_match([&](BNGcore::Node* const* cur, std::size_t pa) -> bool {
        if (matchRespectsBioNetGenSemantics(spec, cur, pa)) {
            matched = true;
            return false;
        }
        return true;
    });
    return matched;
}

bool patternMatchesSpecies(const ast::SpeciesGraph& patternSpecies,
                           const ast::SpeciesGraph& species) {
    if (patternSpecies.isCompartmentPrefix() &&
        !patternSpecies.getCompartment().empty() &&
        species.getCompartment() != patternSpecies.getCompartment()) {
        return false;
    }
    return patternMatchesSpecies(patternSpecies.getGraph(), species.getGraph());
}

std::size_t countPatternMatches(const BNGcore::PatternGraph& pattern,
                                const BNGcore::PatternGraph& target) {
    if (pattern.empty() || target.empty()) return 0;
    auto& entry = acquireCachedMatcher(pattern, target);
    const auto& spec = entry.spec;
    auto& matcher = *entry.matcher;
    if (!spec.hasWildcardBond) {
        std::size_t count = 0;
        matcher.for_each_match([&](BNGcore::Node* const* cur, std::size_t pa) -> bool {
            if (matchRespectsBioNetGenSemantics(spec, cur, pa)) ++count;
            return true;
        });
        return count;
    }
    std::set<std::vector<const BNGcore::Node*>> uniqueEmbeddings;
    matcher.for_each_match([&](BNGcore::Node* const* cur, std::size_t pa) -> bool {
        if (!matchRespectsBioNetGenSemantics(spec, cur, pa)) return true;
        std::vector<const BNGcore::Node*> key;
        key.reserve(spec.keyNodeRows.size());
        for (std::size_t row : spec.keyNodeRows) {
            key.push_back(cur[row]);
        }
        uniqueEmbeddings.insert(std::move(key));
        return true;
    });
    return uniqueEmbeddings.size();
}

std::size_t countPatternMatches(const ast::SpeciesGraph& patternSpecies,
                                const ast::SpeciesGraph& targetSpecies) {
    if (patternSpecies.isCompartmentPrefix() &&
        !patternSpecies.getCompartment().empty() &&
        targetSpecies.getCompartment() != patternSpecies.getCompartment()) {
        return 0;
    }
    return countPatternMatches(patternSpecies.getGraph(), targetSpecies.getGraph());
}

std::size_t countPatternMatches(const ast::SpeciesGraph& patternSpecies,
                                const BNGcore::PatternGraph& target) {
    if (patternSpecies.isCompartmentPrefix() &&
        !patternSpecies.getCompartment().empty()) {
        const auto& requiredComp = patternSpecies.getCompartment();
        bool anyTargetMatchesComp = false;
        for (auto it = target.begin(); it != target.end(); ++it) {
            if (isMoleculeNode(**it) && (*it)->get_compartment() == requiredComp) {
                anyTargetMatchesComp = true;
                break;
            }
        }
        if (!anyTargetMatchesComp) {
            return 0;
        }
    }
    return countPatternMatches(patternSpecies.getGraph(), target);
}

namespace {

std::size_t countPatternMatchesForScopedMoleculeImpl(
    const BNGcore::PatternGraph& pattern,
    const BNGcore::PatternGraph& target,
    const BNGcore::Node* scopedMolecule) {
    if (scopedMolecule == nullptr) return 0;
    if (pattern.empty() || target.empty()) return 0;

    auto& entry = acquireCachedMatcher(pattern, target);
    const auto& spec = entry.spec;
    if (spec.firstMolNode == nullptr) return 0;

    auto& matcher = *entry.matcher;
    // Pin the first pattern molecule to `scopedMolecule` directly in M0 so
    // refinement and backtracking only explore embeddings anchored at this molecule.
    matcher.constrain_node(spec.firstMolNode, scopedMolecule);
    if (!spec.hasWildcardBond) {
        std::size_t count = 0;
        matcher.for_each_match([&](BNGcore::Node* const* cur, std::size_t pa) -> bool {
            if (cur[spec.firstMolRow] == scopedMolecule &&
                matchRespectsBioNetGenSemantics(spec, cur, pa)) {
                ++count;
            }
            return true;
        });
        return count;
    }
    std::set<std::vector<const BNGcore::Node*>> uniqueEmbeddings;
    matcher.for_each_match([&](BNGcore::Node* const* cur, std::size_t pa) -> bool {
        if (cur[spec.firstMolRow] != scopedMolecule ||
            !matchRespectsBioNetGenSemantics(spec, cur, pa)) {
            return true;
        }
        std::vector<const BNGcore::Node*> key;
        key.reserve(spec.keyNodeRows.size());
        for (std::size_t row : spec.keyNodeRows) {
            key.push_back(cur[row]);
        }
        uniqueEmbeddings.insert(std::move(key));
        return true;
    });
    return uniqueEmbeddings.size();
}

} // namespace

std::size_t countPatternMatchesForScopedMolecule(
    const ast::SpeciesGraph& patternSpecies,
    const ast::SpeciesGraph& species,
    const BNGcore::Node* scopedMolecule) {
    if (patternSpecies.isCompartmentPrefix() &&
        !patternSpecies.getCompartment().empty() &&
        species.getCompartment() != patternSpecies.getCompartment()) {
        return 0;
    }
    return countPatternMatchesForScopedMoleculeImpl(
        patternSpecies.getGraph(), species.getGraph(), scopedMolecule);
}

std::size_t countPatternMatchesForScopedMolecule(
    const ast::SpeciesGraph& patternSpecies,
    const BNGcore::PatternGraph& target,
    const BNGcore::Node* scopedMolecule) {
    if (patternSpecies.isCompartmentPrefix() &&
        !patternSpecies.getCompartment().empty()) {
        const auto& requiredComp = patternSpecies.getCompartment();
        bool anyTargetMatchesComp = false;
        for (auto it = target.begin(); it != target.end(); ++it) {
            if (isMoleculeNode(**it) && (*it)->get_compartment() == requiredComp) {
                anyTargetMatchesComp = true;
                break;
            }
        }
        if (!anyTargetMatchesComp) {
            return 0;
        }
    }
    return countPatternMatchesForScopedMoleculeImpl(
        patternSpecies.getGraph(), target, scopedMolecule);
}

std::size_t countExactPatternAutomorphisms(const BNGcore::PatternGraph& pattern) {
    if (pattern.empty()) return 0;
    BNGcore::UllmannSGIso matcher(pattern, pattern);
    BNGcore::List<BNGcore::Map> maps;
    matcher.find_maps(maps);
    std::size_t count = 0;
    for (auto it = maps.begin(); it != maps.end(); ++it) {
        std::unordered_set<const BNGcore::Node*> mappedNodes;
        bool valid = true;
        for (auto node = pattern.begin(); node != pattern.end(); ++node) {
            const auto* mapped = it->mapf(*node);
            if (mapped == nullptr ||
                !((*node)->get_type() == mapped->get_type()) ||
                (*node)->get_state().get_BNG2_string() !=
                    mapped->get_state().get_BNG2_string() ||
                (*node)->get_compartment() != mapped->get_compartment() ||
                (*node)->in_degree() != mapped->in_degree() ||
                (*node)->out_degree() != mapped->out_degree() ||
                !mappedNodes.insert(mapped).second) {
                valid = false;
                break;
            }
            std::unordered_map<const BNGcore::Node*, std::size_t> expectedEdges;
            for (auto edge = (*node)->edges_out_begin();
                 edge != (*node)->edges_out_end(); ++edge) {
                const auto* mappedTarget = it->mapf(*edge);
                if (mappedTarget == nullptr) {
                    valid = false;
                    break;
                }
                ++expectedEdges[mappedTarget];
            }
            if (!valid) break;
            std::unordered_map<const BNGcore::Node*, std::size_t> actualEdges;
            for (auto edge = mapped->edges_out_begin();
                 edge != mapped->edges_out_end(); ++edge) {
                ++actualEdges[*edge];
            }
            if (expectedEdges != actualEdges) {
                valid = false;
                break;
            }
        }
        if (valid && mappedNodes.size() == pattern.size()) {
            ++count;
        }
    }
    return count;
}

} // namespace bng::core
