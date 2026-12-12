#include "core/PatternMatching.hpp"

#include <set>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "ast/SpeciesGraph.hpp"
#include "core/BNGcore.hpp"
#include "core/Ullmann.hpp"

namespace bng::core {
namespace {

bool isBondNode(const BNGcore::Node& node) {
    return node.get_type().get_type_name() == BNGcore::BOND_NODE_TYPE.get_type_name();
}

bool isWildcardBondNode(const BNGcore::Node& node) {
    if (!isBondNode(node) || node.in_degree() != 1) return false;
    const auto state = node.get_state().get_BNG2_string();
    return state == "!+" || state == "!?";
}

// Collect pattern nodes whose target images distinguish distinct embeddings
// (all molecule, component, explicit-bond, and unbound-marker nodes; single-site
// wildcard bond predicates `!+` and `!?` are excluded so multi-bonded target
// components are counted once per component mapping).
std::vector<BNGcore::Node*> collectNonWildcardPatternNodes(
    const BNGcore::PatternGraph& pattern, bool& hasWildcardBond) {
    hasWildcardBond = false;
    std::vector<BNGcore::Node*> keyNodes;
    for (auto it = pattern.begin(); it != pattern.end(); ++it) {
        if (isWildcardBondNode(**it)) {
            hasWildcardBond = true;
        } else {
            keyNodes.push_back(*it);
        }
    }
    return keyNodes;
}

bool isComponentNode(const BNGcore::Node& node) {
    if (isBondNode(node)) return false;
    for (auto edge = node.edges_in_begin(); edge != node.edges_in_end(); ++edge) {
        if (!isBondNode(**edge)) return true;
    }
    return false;
}

bool isMoleculeNode(const BNGcore::Node& node) {
    return !isBondNode(node) && !isComponentNode(node);
}

bool nodeCompatible(const BNGcore::Node& patternNode, const BNGcore::Node& targetNode) {
    if (!(patternNode.get_type() == targetNode.get_type())) return false;
    return patternNode.get_state() == targetNode.get_state();
}

bool embeddingRespectsBioNetGenSemantics(const BNGcore::PatternGraph& pattern,
                                         const BNGcore::Map& map) {
    for (auto nodeIter = pattern.begin(); nodeIter != pattern.end(); ++nodeIter) {
        auto* target = map.mapf(*nodeIter);
        if (target == nullptr || !nodeCompatible(**nodeIter, *target)) return false;
        if (isMoleculeNode(**nodeIter) != isMoleculeNode(*target)) return false;

        if (isMoleculeNode(**nodeIter)) {
            const auto& patternComp = (*nodeIter)->get_compartment();
            if (!patternComp.empty()) {
                const auto& targetComp = target->get_compartment();
                if (patternComp != targetComp) return false;
            }
        }

        if (isComponentNode(**nodeIter)) {
            std::vector<BNGcore::Node*> patternBonds;
            std::vector<BNGcore::Node*> targetBonds;
            for (auto edge = (*nodeIter)->edges_out_begin();
                 edge != (*nodeIter)->edges_out_end(); ++edge) {
                if (isBondNode(**edge)) patternBonds.push_back(*edge);
            }
            for (auto edge = target->edges_out_begin();
                 edge != target->edges_out_end(); ++edge) {
                if (isBondNode(**edge)) targetBonds.push_back(*edge);
            }
            bool hasAnyWildcard = false;
            bool hasBoundWildcard = false;
            for (const auto* pb : patternBonds) {
                const auto pbState = pb->get_state().get_BNG2_string();
                if (pbState == "!?") {
                    hasAnyWildcard = true;
                } else if (pbState == "!+" && pb->in_degree() == 1) {
                    hasBoundWildcard = true;
                }
            }
            if (hasAnyWildcard) {
                // Any target bond cardinality >= matched non-wildcard bonds is valid.
            } else if (hasBoundWildcard) {
                if (targetBonds.size() < patternBonds.size()) return false;
            } else if (targetBonds.size() != patternBonds.size()) {
                return false;
            }
        }
    }
    return true;
}

} // namespace

bool patternMatchesSpecies(const BNGcore::PatternGraph& pattern,
                           const BNGcore::PatternGraph& target) {
    if (pattern.empty()) return true;
    if (target.empty()) return false;
    BNGcore::UllmannSGIso matcher(pattern, target);
    BNGcore::List<BNGcore::Map> maps;
    matcher.find_maps(maps);
    for (auto it = maps.begin(); it != maps.end(); ++it) {
        if (embeddingRespectsBioNetGenSemantics(pattern, *it)) return true;
    }
    return false;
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
    BNGcore::UllmannSGIso matcher(pattern, target);
    BNGcore::List<BNGcore::Map> maps;
    matcher.find_maps(maps);
    bool hasWildcardBond = false;
    const auto keyNodes = collectNonWildcardPatternNodes(pattern, hasWildcardBond);
    if (!hasWildcardBond) {
        std::size_t count = 0;
        for (auto it = maps.begin(); it != maps.end(); ++it) {
            if (embeddingRespectsBioNetGenSemantics(pattern, *it)) ++count;
        }
        return count;
    }
    std::set<std::vector<const BNGcore::Node*>> uniqueEmbeddings;
    for (auto it = maps.begin(); it != maps.end(); ++it) {
        if (!embeddingRespectsBioNetGenSemantics(pattern, *it)) continue;
        std::vector<const BNGcore::Node*> key;
        key.reserve(keyNodes.size());
        for (BNGcore::Node* pn : keyNodes) {
            key.push_back(it->mapf(pn));
        }
        uniqueEmbeddings.insert(std::move(key));
    }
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

    BNGcore::Node* firstPatternMolecule = nullptr;
    for (auto it = pattern.begin(); it != pattern.end(); ++it) {
        if (isMoleculeNode(**it)) {
            firstPatternMolecule = *it;
            break;
        }
    }
    if (firstPatternMolecule == nullptr) return 0;

    BNGcore::UllmannSGIso matcher(pattern, target);
    BNGcore::List<BNGcore::Map> maps;
    matcher.find_maps(maps);
    bool hasWildcardBond = false;
    const auto keyNodes = collectNonWildcardPatternNodes(pattern, hasWildcardBond);
    if (!hasWildcardBond) {
        std::size_t count = 0;
        for (auto it = maps.begin(); it != maps.end(); ++it) {
            if (!embeddingRespectsBioNetGenSemantics(pattern, *it)) continue;
            if (it->mapf(firstPatternMolecule) == scopedMolecule) ++count;
        }
        return count;
    }
    std::set<std::vector<const BNGcore::Node*>> uniqueEmbeddings;
    for (auto it = maps.begin(); it != maps.end(); ++it) {
        if (!embeddingRespectsBioNetGenSemantics(pattern, *it)) continue;
        if (it->mapf(firstPatternMolecule) != scopedMolecule) continue;
        std::vector<const BNGcore::Node*> key;
        key.reserve(keyNodes.size());
        for (BNGcore::Node* pn : keyNodes) {
            key.push_back(it->mapf(pn));
        }
        uniqueEmbeddings.insert(std::move(key));
    }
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
