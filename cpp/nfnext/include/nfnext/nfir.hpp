#pragma once

#include "nfnext/types.hpp"

#include <cstdint>
#include <initializer_list>
#include <optional>
#include <string>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace nfnext {

struct SiteSpec {
    std::string name;
    std::vector<std::string> states;
};

struct MoleculeTypeIR {
    TypeId id{0};
    std::string name;
    std::vector<SiteSpec> sites;
    bool is_population{false};
};

enum class RateLawKind : std::uint8_t {
    Elementary = 0,
    Function = 1
};

struct RateLawIR {
    RateLawKind kind{RateLawKind::Elementary};
    std::string expression;
};

enum class MolecularityKind : std::uint8_t {
    SameComplex = 0,
    DifferentComplex = 1
};

struct MolecularityConstraint {
    MolecularityKind kind{MolecularityKind::SameComplex};
    std::uint16_t left{0};
    std::uint16_t right{0};

    static MolecularityConstraint sameComplex(std::uint16_t a, std::uint16_t b) noexcept {
        return {MolecularityKind::SameComplex, a, b};
    }
    static MolecularityConstraint differentComplex(std::uint16_t a, std::uint16_t b) noexcept {
        return {MolecularityKind::DifferentComplex, a, b};
    }
};

struct PatternIR {
    enum class SiteConstraintKind : std::uint8_t {
        State = 0,
        StateSet = 1,
        Free = 2,
        Bound = 3
    };

    struct SiteConstraint {
        SiteConstraintKind kind{SiteConstraintKind::State};
        std::uint32_t site{0};
        std::int32_t state{0};
        std::vector<std::int32_t> states;
    };

    struct Node {
        TypeId molecule_type{0};
        std::vector<SiteConstraint> constraints{};
        std::optional<CompartmentId> compartment{};
        // Wildcard-only mentioned sites (e.g. `!?` on duplicate sites) that
        // impose no runtime predicate yet must participate in duplicate-site
        // multiplicity enumeration. Kept separate from SiteConstraintKind to
        // preserve the Lean NFnextSiteConstraint enum contract.
        std::vector<std::uint32_t> mentioned_sites{};

        void siteState(std::uint32_t site, std::int32_t state) {
            constraints.push_back({SiteConstraintKind::State, site, state, {}});
        }
        void siteStateSet(std::uint32_t site, std::vector<std::int32_t> states) {
            constraints.push_back({SiteConstraintKind::StateSet, site, 0, std::move(states)});
        }
        void siteFree(std::uint32_t site) {
            constraints.push_back({SiteConstraintKind::Free, site, 0, {}});
        }
        void siteBound(std::uint32_t site) {
            constraints.push_back({SiteConstraintKind::Bound, site, 0, {}});
        }
        void siteAnyBond(std::uint32_t site) {
            mentioned_sites.push_back(site);
        }
    };

    struct Bond {
        std::size_t first{0};
        std::uint32_t first_site{0};
        std::size_t second{0};
        std::uint32_t second_site{0};
    };

    std::vector<MolecularityConstraint> molecularity;
    std::vector<Node> nodes;
    std::vector<Bond> bonds;
    std::vector<std::pair<std::size_t, std::size_t>> aliases;
    std::vector<std::pair<std::size_t, std::size_t>> connected_to;
    std::vector<std::vector<std::size_t>> interchangeable;
    // Species-level compartment constraints (e.g. 2D surface `@PM:L.R`) mapping a
    // representative pattern node to the required complex species compartment.
    std::vector<std::pair<std::size_t, CompartmentId>> species_compartments;

    std::size_t addNode(TypeId type) {
        nodes.push_back(Node{type, {}});
        return nodes.size() - 1;
    }
    Node& node(std::size_t id) { return nodes.at(id); }
    const Node& node(std::size_t id) const { return nodes.at(id); }
    void requireBond(std::size_t first, std::uint32_t first_site,
                     std::size_t second, std::uint32_t second_site) {
        bonds.push_back({first, first_site, second, second_site});
    }
    void allowAlias(std::size_t first, std::size_t second) {
        aliases.emplace_back(first, second);
    }
    void requireSameComplex(std::size_t first, std::size_t second) {
        molecularity.push_back(MolecularityConstraint::sameComplex(
            static_cast<std::uint16_t>(first), static_cast<std::uint16_t>(second)));
    }
    void requireDifferentComplex(std::size_t first, std::size_t second) {
        molecularity.push_back(MolecularityConstraint::differentComplex(
            static_cast<std::uint16_t>(first), static_cast<std::uint16_t>(second)));
    }
    void requireConnectedTo(std::size_t first, std::size_t second) {
        connected_to.emplace_back(first, second);
    }
    void markInterchangeable(std::initializer_list<std::size_t> group) {
        interchangeable.emplace_back(group);
    }
};

struct PredicateIR {
    PredicateKind kind{PredicateKind::SiteStateEq};
    TypeId molecule_type{0};
    std::uint16_t site{0};
    std::int32_t value{0};
    std::int32_t aux{0};
    std::vector<std::int32_t> state_set{};
    // Appended after the legacy aggregate-initializer prefix for compatibility.
    PatternNodeId node{0};

    static PredicateIR stateSet(TypeId type, std::uint16_t site,
                                 std::vector<std::int32_t> states) {
        PredicateIR predicate;
        predicate.kind = PredicateKind::SiteStateEq;
        predicate.molecule_type = type;
        predicate.site = site;
        predicate.state_set = std::move(states);
        return predicate;
    }
};

struct ActionIR {
    ActionKind kind{ActionKind::SetSiteState};
    TypeId molecule_type{0};
    std::uint16_t site{0};
    std::int32_t value{0};
    std::int32_t aux{0};

    // Logical-node endpoints make transformations unambiguous. Matched
    // reactant nodes occupy [0, pattern.nodes.size()); Create actions allocate
    // additional logical node IDs, and later state/bond actions may reference
    // either namespace. These fields were intentionally appended after the
    // legacy five-field prefix so existing aggregate initializers retain their
    // meaning.
    PatternNodeId target_node{0};
    PatternNodeId partner_node{0};
    std::uint16_t partner_site{0};
};

// Include/exclude filter carried through NFIR for rule application constraints.
struct FilterIR {
    bool include{true};
    bool products{false};
    std::size_t pattern_index{0};
    std::size_t reactant_node_offset{0};
    std::vector<PatternIR> patterns;
};

struct LocalObservableBinding {
    std::uint32_t slot{0};
    std::size_t observable_index{0};
    std::size_t reactant_node{0};
    bool molecule_scope{false};
};

struct RuntimeArrheniusInfo {
    bool enabled{false};
    double phi{0.5};
    double ea{0.0};
    double barrier{0.0};
    double work{0.0};
    bool reverse{false};
};

enum class BuiltinRateKind : std::uint8_t {
    None = 0,
    MichaelisMenten = 1,
    Saturation = 2,
    Hill = 3
};

struct BuiltinTotalRateIR {
    BuiltinRateKind kind{BuiltinRateKind::None};
    std::vector<double> constants;
};

struct ExpandedRuleIR {
    RuleId id{0};
    std::string name;
    double rate{0.0};
    RateLawIR rate_law;
    BuiltinTotalRateIR builtin_total_rate;
    std::vector<PredicateIR> predicates;
    std::vector<ActionIR> actions;
    PatternIR pattern;
    SourceSpan source;
    std::unordered_map<std::string, std::string> annotations;
    bool match_once{false};
    bool total_rate{false};
    bool move_connected{false};
    double volume_factor{1.0};
    std::vector<FilterIR> filters;
    // Post-transformation molecularity constraints (`+` vs `.` on product patterns).
    std::vector<MolecularityConstraint> product_molecularity;
    // Exact within-pattern / rule-action symmetry divisor (>= 1.0).
    double symmetry_divisor{1.0};
    // True when multi-reactant compartments are omitted on the rule pattern and
    // must be scaled dynamically from matched complex compartments.
    bool has_unqualified_compartments{false};
    // Start node index of each '+'-separated reactant pattern.
    std::vector<std::size_t> reactant_pattern_offsets;
    // Reactant pattern indices that perform whole-species deletion (DestroyComplex).
    std::vector<std::size_t> destroy_complex_patterns;
    // Pairs of (created logical node ID, donor reactant node ID) for compartment
    // inheritance when a created product omits an explicit compartment.
    std::vector<std::pair<PatternNodeId, PatternNodeId>> created_compartment_inherit;
    // Local observable references (%x:... f(x)) evaluated per candidate match.
    std::vector<LocalObservableBinding> local_observable_bindings;
    // Exact runtime per-match Arrhenius evaluation metadata when energy patterns
    // involve partner identity/state, multi-molecule cooperativity, or homotypic
    // neighbor couplings.
    RuntimeArrheniusInfo runtime_arrhenius;
    // Per-reactant-pattern MatchOnce flags (empty => fall back to rule-wide match_once).
    std::vector<bool> reactant_match_once;
    // True when a compartment transport rule uses species-level prefix compartments
    // (@SRC:pattern -> @DST:pattern) so bound cargo moves with the species.
    bool species_level_transport{false};
    // Species-level 2D surface-to-surface transport triples (anchor node, src 2D comp, dst 2D comp).
    std::vector<std::tuple<PatternNodeId, CompartmentId, CompartmentId>> surface_transports;
    // Constant delayed reaction completion duration (0 => immediate).
    double delay_duration{0.0};
    // True when `NonConsuming` modifier is present on a product-only delayed rule.
    bool non_consuming_delay{false};
};

struct RuleFamilyIR {
    FamilyId id{0};
    std::string name;
    std::uint32_t begin_index{0};
    std::uint32_t end_index{0}; // inclusive
    double default_rate{0.0};
    RateLawIR rate_law;
    std::vector<double> indexed_rates;
    std::vector<PredicateIR> predicates;
    std::vector<ActionIR> actions;
    PatternIR pattern;
    std::vector<RuleId> source_rules;
    bool coordinate_parameterized{false};
    bool match_once{false};
    bool total_rate{false};
    bool move_connected{false};
    double volume_factor{1.0};
    std::vector<FilterIR> filters;
    double delay_duration{0.0};
    bool non_consuming_delay{false};
};

struct DependencyIndexIR {
    // Encoded feature -> families. Feature encoding is compiler-owned and stable
    // within an NFIR cache version.
    std::unordered_map<std::uint64_t, std::vector<FamilyId>> feature_to_families;
};

// Compartment declaration carried through NFIR for spatial semantics.
struct CompartmentIR {
    CompartmentId id{0};
    std::string name;
    int dimensions{3};
    double volume{1.0};
    std::optional<CompartmentId> parent;
};

// Energy pattern carried through NFIR for energy-based rate modification.
struct EnergyPatternIR {
    std::string label;
    PatternIR pattern;
    double energy{0.0};
    std::string expression;
};

// Population map carried through NFIR for hybrid particle-population execution.
struct PopulationMapIR {
    PatternIR pattern;
    std::string population_name;
    double rate{0.0};
    std::string rate_expression;
};

// Compiled delay(expr, tau) slot evaluated from piecewise-constant observable history.
struct DelaySlotIR {
    std::uint32_t slot{0};
    double lag{0.0};
    std::string expression;
    std::vector<ObservableId> observable_ids;
};

struct ModelIR {
    static constexpr std::uint32_t kFormatVersion = 7;

    std::string model_name;
    std::vector<MoleculeTypeIR> molecule_types;
    std::vector<ExpandedRuleIR> expanded_rules;
    std::vector<RuleFamilyIR> rule_families;
    DependencyIndexIR dependencies;
    BackendKind preferred_backend{BackendKind::Generic};
    std::uint32_t lattice_length{0};
    std::vector<CompartmentIR> compartments;
    std::vector<EnergyPatternIR> energy_patterns;
    std::vector<PopulationMapIR> population_maps;
    std::vector<DelaySlotIR> delay_slots;

    std::uint64_t fingerprint() const noexcept;
    std::string summary() const;
};

std::uint64_t encodeFeature(TypeId type, std::uint16_t site, PredicateKind kind, std::int32_t value) noexcept;

} // namespace nfnext
