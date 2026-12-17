#include "nfnext/nfir.hpp"

#include <cstring>
#include <iomanip>
#include <sstream>

namespace nfnext {
namespace {

inline void mix(std::uint64_t& h, std::uint64_t v) noexcept {
    h ^= v + 0x9E3779B97F4A7C15ULL + (h << 6) + (h >> 2);
}

inline void mixString(std::uint64_t& h, const std::string& s) noexcept {
    for (unsigned char c : s) mix(h, c);
}

inline std::uint64_t doubleBits(double value) noexcept {
    std::uint64_t bits = 0;
    static_assert(sizeof(bits) == sizeof(value), "unexpected double width");
    std::memcpy(&bits, &value, sizeof(bits));
    return bits;
}

void mixPattern(std::uint64_t& h, const PatternIR& pattern) noexcept {
    mix(h, pattern.nodes.size());
    for (const auto& node : pattern.nodes) {
        mix(h, node.molecule_type);
        mix(h, node.constraints.size());
        for (const auto& constraint : node.constraints) {
            mix(h, static_cast<std::uint8_t>(constraint.kind));
            mix(h, constraint.site);
            mix(h, static_cast<std::uint32_t>(constraint.state));
            mix(h, constraint.states.size());
            for (const auto state : constraint.states) mix(h, static_cast<std::uint32_t>(state));
        }
    }
    mix(h, pattern.bonds.size());
    for (const auto& bond : pattern.bonds) {
        mix(h, bond.first); mix(h, bond.first_site);
        mix(h, bond.second); mix(h, bond.second_site);
    }
    mix(h, pattern.molecularity.size());
    for (const auto& constraint : pattern.molecularity) {
        mix(h, static_cast<std::uint8_t>(constraint.kind));
        mix(h, constraint.left); mix(h, constraint.right);
    }
    mix(h, pattern.aliases.size());
    for (const auto& pair : pattern.aliases) { mix(h, pair.first); mix(h, pair.second); }
    mix(h, pattern.connected_to.size());
    for (const auto& pair : pattern.connected_to) { mix(h, pair.first); mix(h, pair.second); }
    mix(h, pattern.interchangeable.size());
    for (const auto& group : pattern.interchangeable) {
        mix(h, group.size());
        for (const auto node : group) mix(h, node);
    }
}

} // namespace

std::uint64_t encodeFeature(TypeId type, std::uint16_t site, PredicateKind kind, std::int32_t value) noexcept {
    std::uint64_t key = static_cast<std::uint64_t>(type) << 32;
    key |= static_cast<std::uint64_t>(site) << 16;
    key |= static_cast<std::uint64_t>(static_cast<std::uint8_t>(kind)) << 8;
    key ^= static_cast<std::uint32_t>(value) * 0x9E3779B1u;
    return key;
}

std::uint64_t ModelIR::fingerprint() const noexcept {
    std::uint64_t h = 0xCBF29CE484222325ULL;
    mixString(h, model_name);
    mix(h, lattice_length);
    mix(h, static_cast<std::uint8_t>(preferred_backend));
    for (const auto& mt : molecule_types) {
        mix(h, mt.id); mixString(h, mt.name);
        for (const auto& s : mt.sites) { mixString(h, s.name); for (const auto& st : s.states) mixString(h, st); }
    }
    for (const auto& f : rule_families) {
        mix(h, f.id); mixString(h, f.name); mix(h, f.begin_index); mix(h, f.end_index);
        mix(h, f.coordinate_parameterized ? 1 : 0);
        mix(h, static_cast<std::uint8_t>(f.rate_law.kind));
        mixString(h, f.rate_law.expression);
        mix(h, doubleBits(f.default_rate));
        for (double r : f.indexed_rates) mix(h, doubleBits(r));
        for (const auto& p : f.predicates) {
            mix(h, static_cast<std::uint8_t>(p.kind)); mix(h, p.molecule_type); mix(h, p.node); mix(h, p.site);
            mix(h, static_cast<std::uint32_t>(p.value)); mix(h, static_cast<std::uint32_t>(p.aux));
            mix(h, p.state_set.size());
            for (const auto state : p.state_set) mix(h, static_cast<std::uint32_t>(state));
        }
        for (const auto& a : f.actions) {
            mix(h, static_cast<std::uint8_t>(a.kind)); mix(h, a.molecule_type); mix(h, a.site);
            mix(h, static_cast<std::uint32_t>(a.value)); mix(h, static_cast<std::uint32_t>(a.aux));
            mix(h, a.target_node); mix(h, a.partner_node); mix(h, a.partner_site);
        }
        mixPattern(h, f.pattern);
        for (RuleId r : f.source_rules) mix(h, r);
        mix(h, f.match_once ? 1ULL : 0ULL);
        mix(h, f.total_rate ? 1ULL : 0ULL);
        mix(h, f.move_connected ? 1ULL : 0ULL);
        mix(h, static_cast<std::uint64_t>(f.filters.size()));
        for (const auto& filt : f.filters) {
            mix(h, filt.include ? 1ULL : 0ULL);
            mix(h, filt.products ? 1ULL : 0ULL);
            mix(h, static_cast<std::uint64_t>(filt.pattern_index));
            mix(h, static_cast<std::uint64_t>(filt.patterns.size()));
            for (const auto& pat : filt.patterns) mixPattern(h, pat);
        }
    }
    // Include compartments in fingerprint
    for (const auto& c : compartments) {
        mix(h, c.id); mixString(h, c.name); mix(h, c.dimensions);
        mix(h, doubleBits(c.volume));
        mix(h, c.parent ? *c.parent + 1 : 0);
    }
    // Include energy patterns in fingerprint
    for (const auto& e : energy_patterns) {
        mixString(h, e.label); mixString(h, e.expression);
        mix(h, doubleBits(e.energy));
        mixPattern(h, e.pattern);
    }
    // Include population maps in fingerprint
    for (const auto& p : population_maps) {
        mixString(h, p.population_name); mixString(h, p.rate_expression);
        mix(h, doubleBits(p.rate));
        mixPattern(h, p.pattern);
    }
    // Include expression delay slots and delayed rule metadata in fingerprint
    mix(h, static_cast<std::uint64_t>(delay_slots.size()));
    for (const auto& slot : delay_slots) {
        mix(h, slot.slot);
        mix(h, doubleBits(slot.lag));
        mixString(h, slot.expression);
        mix(h, static_cast<std::uint64_t>(slot.observable_ids.size()));
        for (const auto oid : slot.observable_ids) mix(h, oid);
    }
    mix(h, static_cast<std::uint64_t>(expanded_rules.size()));
    for (const auto& r : expanded_rules) {
        mix(h, doubleBits(r.delay_duration));
        mix(h, r.non_consuming_delay ? 1ULL : 0ULL);
    }
    return h;
}

std::string ModelIR::summary() const {
    std::ostringstream out;
    out << "ModelIR(name=" << model_name
        << ", molecule_types=" << molecule_types.size()
        << ", expanded_rules=" << expanded_rules.size()
        << ", rule_families=" << rule_families.size()
        << ", dependency_features=" << dependencies.feature_to_families.size()
        << ", compartments=" << compartments.size()
        << ", energy_patterns=" << energy_patterns.size()
        << ", population_maps=" << population_maps.size()
        << ", backend=" << static_cast<int>(preferred_backend)
        << ", lattice_length=" << lattice_length
        << ", fingerprint=0x" << std::hex << fingerprint() << std::dec << ")";
    return out.str();
}

} // namespace nfnext
