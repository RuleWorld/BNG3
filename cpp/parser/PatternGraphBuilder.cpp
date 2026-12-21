#include "PatternGraphBuilder.hpp"
#include "ParseBngl.hpp"
#include "generated/BNGLexer.h"

#include <algorithm>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace bng::parser {

namespace {

constexpr std::string_view kKeywordIdentPrefix = "__bng3_kw_";

std::string unmangleKeywordIdent(std::string name) {
    if (name.rfind(kKeywordIdentPrefix, 0) == 0) {
        return name.substr(kKeywordIdentPrefix.size());
    }
    return name;
}

std::string moleculePatternName(BNGParser::Molecule_patternContext* ctx) {
    if (ctx->STRING() != nullptr) {
        return unmangleKeywordIdent(ctx->STRING()->getText());
    }
    if (ctx->keyword_as_mol_name() != nullptr) {
        return unmangleKeywordIdent(ctx->keyword_as_mol_name()->getText());
    }
    return unmangleKeywordIdent(ctx->getText());
}

std::string componentPatternName(BNGParser::Component_patternContext* ctx) {
    if (ctx->STRING() != nullptr) {
        return unmangleKeywordIdent(ctx->STRING()->getText());
    }
    if (ctx->INT() != nullptr) {
        return ctx->INT()->getText();
    }
    return unmangleKeywordIdent(ctx->keyword_as_component_name()->getText());
}

const bng::ast::MoleculeType* findMoleculeType(const bng::ast::Model& model, const std::string& name) {
    for (const auto& moleculeType : model.getMoleculeTypes()) {
        if (moleculeType.getName() == name) {
            return &moleculeType;
        }
    }
    return nullptr;
}

const bng::ast::ComponentType* findComponentType(const bng::ast::MoleculeType& moleculeType, const std::string& componentName) {
    for (const auto& componentType : moleculeType.getComponents()) {
        if (componentType.name == componentName) {
            return &componentType;
        }
    }
    return nullptr;
}

} // namespace

bng::ast::MoleculeType inferMoleculeTypeFromPattern(BNGParser::Molecule_patternContext* ctx) {
    const auto name = moleculePatternName(ctx);
    std::vector<bng::ast::ComponentType> components;
    if (auto* componentList = ctx->component_pattern_list()) {
        for (auto* componentPattern : componentList->component_pattern()) {
            std::vector<std::string> states;
            for (auto* state : componentPattern->state_value()) {
                states.push_back(unmangleKeywordIdent(state->getText()));
            }
            components.push_back({componentPatternName(componentPattern), std::move(states)});
        }
    }

    // BNG2 sorts inferred species-graph components before creating a new
    // molecule type.  Keep the source pattern's order for ties (notably
    // symmetric sites), but make the canonical name ordering observable to
    // both the XML writer and direct NFsim type registration.
    std::stable_sort(components.begin(), components.end(),
                     [](const bng::ast::ComponentType& left,
                        const bng::ast::ComponentType& right) {
                         return left.name < right.name;
                     });

    return bng::ast::MoleculeType(name, std::move(components), false);
}

namespace {

const bng::ast::MoleculeType& ensureInferredMoleculeType(BNGParser::Molecule_patternContext* ctx, bng::ast::Model& model) {
    const auto name = moleculePatternName(ctx);
    if (const auto* existing = findMoleculeType(model, name)) {
        return *existing;
    }

    model.addMoleculeType(inferMoleculeTypeFromPattern(ctx));
    return model.getMoleculeTypes().back();
}

} // namespace

BNGcore::PatternGraph buildPatternGraph(
    BNGParser::Species_defContext* ctx,
    ast::Model& model,
    bool treatUnspecifiedBondAsWildcard,
    bool validateExplicitBondDegree) {
    BNGcore::PatternGraph graph;
    std::unordered_map<std::string, BNGcore::Node*> bondNodesById;
    std::vector<std::string> bondIdOrder;

    // Collect per-molecule compartments from the species_def level. These are
    // sparse direct children: molecules without suffix compartments do not
    // contribute a placeholder, so their vector position is not the molecule
    // index.
    const auto& speciesMolComps = ctx->molecule_compartment();
    const auto& moleculePatterns = ctx->molecule_pattern();

    for (std::size_t mi = 0; mi < moleculePatterns.size(); ++mi) {
        auto* moleculePattern = moleculePatterns[mi];
        const auto& moleculeType = ensureInferredMoleculeType(moleculePattern, model);
        const bool hasMolBondWildcard = (moleculePattern->pattern_bond_wildcard() != nullptr);
        if (hasMolBondWildcard && validateExplicitBondDegree) {
            throw std::runtime_error(
                "Molecule-level bond wildcard '" +
                moleculePattern->pattern_bond_wildcard()->getText() +
                "' is not allowed on concrete seed species molecule '" +
                moleculeType.getName() + "'");
        }
        BNGcore::Node moleculeNodeValue(model.getGraphTypeRegistry().ensureMoleculeType(moleculeType));
        auto* moleculeNode = graph.add_node(moleculeNodeValue);
        if (hasMolBondWildcard &&
            moleculePattern->pattern_bond_wildcard()->PLUS() != nullptr) {
            moleculeNode->set_requires_any_bond(true);
        }

        // Extract per-molecule compartment from two sources:
        // 1. Inside molecule_pattern: A@CYT(x) — compartment before parentheses
        // 2. After molecule_pattern at species_def level: A(x)@CYT — suffix compartment
        // NOTE: Species-level prefix compartment (@COMP:pattern) is NOT propagated
        // to molecule nodes here. It is handled at the species level via
        // extractSpeciesCompartment() and species-level compartment filtering
        // in the group/observable matching code.
        std::string molComp;
        if (moleculePattern->molecule_compartment() != nullptr) {
            // Compartment inside molecule_pattern (e.g., A@CYT(...))
            molComp = unmangleKeywordIdent(moleculePattern->molecule_compartment()->STRING()->getText());
        } else {
            // Compartment at species_def level after this molecule (e.g., A(...)@CYT)
            const auto moleculeEnd = moleculePattern->getStop()->getTokenIndex();
            const auto nextMoleculeStart = mi + 1 < moleculePatterns.size()
                ? moleculePatterns[mi + 1]->getStart()->getTokenIndex()
                : ctx->getStop()->getTokenIndex() + 1;
            const auto suffixCompartment = std::find_if(
                speciesMolComps.begin(), speciesMolComps.end(),
                [&](const auto* candidate) {
                    const auto* start = candidate->getStart();
                    return start != nullptr &&
                           start->getTokenIndex() > moleculeEnd &&
                           start->getTokenIndex() < nextMoleculeStart;
                });
            if (suffixCompartment != speciesMolComps.end() &&
                *suffixCompartment != nullptr) {
                molComp = unmangleKeywordIdent((*suffixCompartment)->STRING()->getText());
            }
        }
        if (!molComp.empty()) {
            moleculeNode->set_compartment(molComp);
        }

        // Extract molecule-level correspondence tag (e.g., A(x)%1 or A%1(x)).
        // Leading %x: / %x:: scope prefixes belong to species-level local function
        // scopes and must not be duplicated onto molecule nodes.
        if (!moleculePattern->molecule_tag().empty()) {
            auto* tagCtx = moleculePattern->molecule_tag().front();
            if (tagCtx != nullptr) {
                std::string tag = tagCtx->getText();
                if (!tag.empty() && tag[0] == '%') {
                    tag = tag.substr(1);
                }
                if (!tag.empty()) {
                    moleculeNode->set_label_tag(unmangleKeywordIdent(tag));
                }
            }
        }

        if (auto* componentList = moleculePattern->component_pattern_list()) {
            for (auto* componentPattern : componentList->component_pattern()) {
                const auto componentName = componentPatternName(componentPattern);
                const auto* componentType = findComponentType(moleculeType, componentName);
                if (componentType == nullptr) {
                    throw std::runtime_error(
                        "Undeclared component '" + componentName + "' on molecule type '" +
                        moleculeType.getName() + "'");
                }

                BNGcore::Node componentNodeValue(model.getGraphTypeRegistry().ensureComponentType(moleculeType, *componentType));
                auto* componentNode = graph.add_node(componentNodeValue);
                graph.add_edge(moleculeNode, componentNode);

                const auto& runtimeStateType = componentNode->get_type().get_state_type();
                if (const auto* labelStateType = runtimeStateType.asLabelStateType()) {
                    if (!componentPattern->state_value().empty()) {
                        const std::string stateText =
                            unmangleKeywordIdent(componentPattern->state_value().front()->getText());
                        BNGcore::LabelState state(*labelStateType, stateText);
                        componentNode->set_state(state);
                        if (stateText == "?") {
                            componentNode->set_explicit_state_wildcard(true);
                        }
                    } else {
                        // No state specified in pattern → wildcard (matches any state)
                        // Use "?" which LabelState::operator== treats as wildcard
                        BNGcore::LabelState wildcardState(*labelStateType, "?");
                        componentNode->set_state(wildcardState);
                    }
                }

                bool handledBond = false;
                for (auto* bondSpec : componentPattern->bond_spec()) {
                    if (bondSpec->bond_id() != nullptr) {
                        const auto bondId = unmangleKeywordIdent(bondSpec->bond_id()->getText());
                        auto* bondNode = bondNodesById[bondId];
                        if (bondNode == nullptr) {
                            BNGcore::Node bondNodeValue(BNGcore::BOND_NODE_TYPE);
                            bondNode = graph.add_node(bondNodeValue);
                            bondNode->set_state(BNGcore::BOUND_STATE);
                            bondNodesById[bondId] = bondNode;
                            bondIdOrder.push_back(bondId);
                        }
                        graph.add_edge(componentNode, bondNode);
                        handledBond = true;
                    } else if (bondSpec->PLUS() != nullptr) {
                        BNGcore::Node bondNodeValue(BNGcore::BOND_NODE_TYPE);
                        auto* bondNode = graph.add_node(bondNodeValue);
                        bondNode->set_state(BNGcore::BOUND_STATE);
                        graph.add_edge(componentNode, bondNode);
                        handledBond = true;
                    } else if (bondSpec->QMARK() != nullptr) {
                        BNGcore::Node bondNodeValue(BNGcore::BOND_NODE_TYPE);
                        auto* bondNode = graph.add_node(bondNodeValue);
                        BNGcore::BondState wildcardState(BNGcore::BOND_STATE_TYPE, BNGcore::WILDCARD_STRING);
                        bondNode->set_state(wildcardState);
                        graph.add_edge(componentNode, bondNode);
                        handledBond = true;
                    } else if (bondSpec->DOT() != nullptr) {
                        BNGcore::Node bondNodeValue(BNGcore::BOND_NODE_TYPE);
                        auto* bondNode = graph.add_node(bondNodeValue);
                        bondNode->set_state(BNGcore::UNBOUND_STATE);
                        graph.add_edge(componentNode, bondNode);
                        handledBond = true;
                    }
                }

                if (!handledBond) {
                    BNGcore::Node bondNodeValue(BNGcore::BOND_NODE_TYPE);
                    auto* bondNode = graph.add_node(bondNodeValue);
                    if (treatUnspecifiedBondAsWildcard) {
                        BNGcore::BondState wildcardState(BNGcore::BOND_STATE_TYPE, BNGcore::WILDCARD_STRING);
                        bondNode->set_state(wildcardState);
                    } else {
                        bondNode->set_state(BNGcore::UNBOUND_STATE);
                    }
                    graph.add_edge(componentNode, bondNode);
                }

                // Extract component label/tag (e.g., %1, %2)
                if (!componentPattern->component_label().empty()) {
                    auto* labelCtx = componentPattern->component_label().front();
                    std::string tag = labelCtx->getText();
                    // Strip leading % sign
                    if (!tag.empty() && tag[0] == '%') {
                        tag = tag.substr(1);
                    }
                    componentNode->set_label_tag(unmangleKeywordIdent(tag));
                }
            }
        }
    }

    if (validateExplicitBondDegree) {
        for (const auto& bondId : bondIdOrder) {
            const auto* bondNode = bondNodesById.at(bondId);
            const auto endpoints = bondNode->in_degree();
            // Reject 3-way+ hyperedge bonds (more than 2 binding sites on one
            // bond label). Single-ended seed bond metadata (in_degree == 1) is
            // preserved for legacy NFsim AST adapter compatibility.
            if (endpoints > 2) {
                throw std::runtime_error(
                    "Invalid bond '!" + bondId + "' binds more than 2 components (" +
                    std::to_string(endpoints) + ") in species graph");
            }
        }
    }

    return graph;
}

std::string extractSpeciesCompartment(BNGParser::Species_defContext* ctx) {
    if (ctx == nullptr) {
        return {};
    }

    // First, check for explicit species-level prefix compartment: @COMP: or @COMP::
    if (ctx->species_compartment_prefix() != nullptr &&
        ctx->species_compartment_prefix()->STRING() != nullptr) {
        return unmangleKeywordIdent(ctx->species_compartment_prefix()->STRING()->getText());
    }

    // Next, check for an explicit species-level suffix `(AT STRING)` token
    // directly on `species_def` (outside `molecule_compartment` children).
    // For multi-molecule patterns with per-molecule compartments such as
    // `R(l,c!1)@PM.A(r!1)@CP`, the trailing `@CP` belongs to the last
    // `molecule_compartment` and must not be mistaken for a species-level
    // override.
    if (ctx->AT() != nullptr && ctx->STRING() != nullptr) {
        return unmangleKeywordIdent(ctx->STRING()->getText());
    }

    // Finally, infer from per-molecule compartments (both `A@C(...)` and
    // `A(...)@C` forms). Return the shared compartment only when all annotated
    // molecules agree; otherwise leave empty so 2D-surface precedence inference
    // resolves the complex compartment from the model's compartment hierarchy.
    const auto& moleculePatterns = ctx->molecule_pattern();
    const auto& speciesMolComps = ctx->molecule_compartment();
    std::string inferredCompartment;
    bool allSame = true;
    for (std::size_t mi = 0; mi < moleculePatterns.size(); ++mi) {
        auto* molPattern = moleculePatterns[mi];
        if (molPattern == nullptr) continue;

        std::string molCompartment;
        if (molPattern->molecule_compartment() != nullptr &&
            molPattern->molecule_compartment()->STRING() != nullptr) {
            molCompartment = unmangleKeywordIdent(molPattern->molecule_compartment()->STRING()->getText());
        } else {
            const auto moleculeEnd = molPattern->getStop()->getTokenIndex();
            const auto nextMoleculeStart = mi + 1 < moleculePatterns.size()
                ? moleculePatterns[mi + 1]->getStart()->getTokenIndex()
                : ctx->getStop()->getTokenIndex() + 1;
            const auto suffixCompartment = std::find_if(
                speciesMolComps.begin(), speciesMolComps.end(),
                [&](const auto* candidate) {
                    const auto* start = candidate->getStart();
                    return start != nullptr &&
                           start->getTokenIndex() > moleculeEnd &&
                           start->getTokenIndex() < nextMoleculeStart;
                });
            if (suffixCompartment != speciesMolComps.end() &&
                *suffixCompartment != nullptr &&
                (*suffixCompartment)->STRING() != nullptr) {
                molCompartment = unmangleKeywordIdent((*suffixCompartment)->STRING()->getText());
            }
        }

        if (inferredCompartment.empty() && !molCompartment.empty()) {
            inferredCompartment = molCompartment;
        } else if (!molCompartment.empty() && molCompartment != inferredCompartment) {
            allSame = false;
            break;
        }
    }

    return allSame ? inferredCompartment : std::string();
}

bool isSpeciesCompartmentPrefix(BNGParser::Species_defContext* ctx) {
    if (ctx == nullptr) return false;
    return ctx->species_compartment_prefix() != nullptr;
}

std::optional<ParsedSpeciesPattern> parseSpeciesPattern(
    const std::string& text, ast::Model& model,
    const SpeciesPatternParseOptions& options) {
    const std::string normalizedText = normalizeSpeciesPatternForParser(text);
    antlr4::ANTLRInputStream input(normalizedText);
    BNGLexer lexer(&input);
    if (!options.reportSyntaxErrors) lexer.removeErrorListeners();
    antlr4::CommonTokenStream tokens(&lexer);
    BNGParser parser(&tokens);
    if (!options.reportSyntaxErrors) parser.removeErrorListeners();
    auto* species = parser.species_def();
    if (species == nullptr || parser.getNumberOfSyntaxErrors() != 0 ||
        (options.requireFullInput && tokens.LA(1) != antlr4::Token::EOF)) {
        return std::nullopt;
    }
    // Braced initialization evaluates left to right: graph construction
    // (which may infer molecule types into `model`) runs first.
    return ParsedSpeciesPattern{
        buildPatternGraph(species, model, options.treatUnspecifiedBondAsWildcard),
        extractSpeciesCompartment(species),
        isSpeciesCompartmentPrefix(species)};
}

std::optional<ObservablePatternSyntax> parseObservablePatternSyntax(
    const std::string& text, ast::Model& model) {
    const std::string normalizedText = normalizeSpeciesPatternForParser(text);
    antlr4::ANTLRInputStream input(normalizedText);
    BNGLexer lexer(&input);
    antlr4::CommonTokenStream tokens(&lexer);
    BNGParser parser(&tokens);
    auto* pattern = parser.observable_pattern();
    if (pattern == nullptr || parser.getNumberOfSyntaxErrors() != 0) {
        return std::nullopt;
    }
    ObservablePatternSyntax syntax;
    if (auto* species = pattern->species_def(); species != nullptr) {
        syntax.species = ParsedSpeciesPattern{
            buildPatternGraph(species, model, false),
            extractSpeciesCompartment(species),
            isSpeciesCompartmentPrefix(species)};
    }
    if (pattern->STRING() != nullptr) syntax.moleculeName = unmangleKeywordIdentifier(pattern->STRING()->getText());
    if (pattern->INT() != nullptr) syntax.quantity = pattern->INT()->getText();
    if (pattern->EQUALS() != nullptr) syntax.relation = "==";
    else if (pattern->NOT_EQUALS() != nullptr) syntax.relation = "!=";
    else if (pattern->GTE() != nullptr) syntax.relation = ">=";
    else if (pattern->GT() != nullptr) syntax.relation = ">";
    else if (pattern->LTE() != nullptr) syntax.relation = "<=";
    else if (pattern->LT() != nullptr) syntax.relation = "<";
    return syntax;
}

} // namespace bng::parser
