#include <pybind11/eval.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "atomizer/annotation.hpp"
#include "atomizer/archive.hpp"
#include "atomizer/arrays.hpp"
#include "atomizer/atomizer.hpp"
#include "atomizer/bng_xml.hpp"
#include "atomizer/comp_flattener.hpp"
#include "atomizer/core.hpp"
#include "atomizer/events.hpp"
#include "atomizer/fast_reactions.hpp"
#include "atomizer/ir.hpp"
#include "atomizer/math_builtins.hpp"
#include "atomizer/mathml.hpp"
#include "atomizer/metadata.hpp"
#include "atomizer/multi.hpp"
#include "atomizer/parser.hpp"
#include "atomizer/rulifier.hpp"
#include "atomizer/structures.hpp"
#include "atomizer/units.hpp"
#include "atomizer/writer.hpp"
#include "atomizer/writer_math.hpp"
#include "atomizer/writer_multi.hpp"
#include "atomizer/xml_dom.hpp"

namespace py = pybind11;

namespace {

py::object opt_str_to_py(const std::optional<std::string>& v) {
    if (v.has_value()) {
        return py::str(*v);
    }
    return py::none();
}

py::object opt_bool_to_py(const std::optional<bool>& v) {
    if (v.has_value()) {
        return py::bool_(*v);
    }
    return py::none();
}

py::object opt_int_to_py(const std::optional<int>& v) {
    if (v.has_value()) {
        return py::int_(*v);
    }
    return py::none();
}

py::object opt_double_to_py(const std::optional<double>& v) {
    if (v.has_value()) {
        return py::float_(*v);
    }
    return py::none();
}

py::object parse_json_or_empty_dict(const std::string& raw, const py::object& json_loads) {
    if (raw.empty()) {
        return py::dict();
    }
    return json_loads(raw);
}

py::dict annotation_to_py(const bng::atomizer::AnnotationInfo& a) {
    py::dict d;
    d["qualifier_type"] = a.qualifier_type;
    d["biological_qualifier"] = opt_int_to_py(a.biological_qualifier);
    d["model_qualifier"] = opt_int_to_py(a.model_qualifier);
    py::list res;
    for (const auto& r : a.resources) {
        res.append(r);
    }
    d["resources"] = res;
    d["qualifier"] = opt_str_to_py(a.qualifier);
    return d;
}

py::dict compartment_to_py(const bng::atomizer::SBMLCompartment& c) {
    py::dict d;
    d["id"] = c.id;
    d["name"] = c.name;
    d["spatial_dimensions"] = c.spatial_dimensions;
    d["size"] = c.size;
    d["units"] = c.units;
    d["constant"] = c.constant;
    d["outside"] = opt_str_to_py(c.outside);
    d["compartment_type"] = opt_str_to_py(c.compartment_type);
    d["is_type"] = c.is_type;
    d["size_set"] = c.size_set;
    d["metaid"] = opt_str_to_py(c.metaid);
    d["sbo_term"] = opt_str_to_py(c.sbo_term);
    d["notes_xml"] = c.notes_xml;
    d["annotation_xml"] = c.annotation_xml;
    return d;
}

py::dict parameter_to_py(const bng::atomizer::SBMLParameter& p) {
    py::dict d;
    d["id"] = p.id;
    d["name"] = p.name;
    d["value"] = p.value;
    d["units"] = p.units;
    d["constant"] = p.constant;
    d["value_set"] = p.value_set;
    d["scope"] = p.scope;
    d["metaid"] = opt_str_to_py(p.metaid);
    d["sbo_term"] = opt_str_to_py(p.sbo_term);
    d["notes_xml"] = p.notes_xml;
    d["annotation_xml"] = p.annotation_xml;
    return d;
}

py::dict species_to_py(const bng::atomizer::SBMLSpecies& s) {
    py::dict d;
    d["id"] = s.id;
    d["name"] = s.name;
    d["compartment"] = s.compartment;
    d["initial_concentration"] = s.initial_concentration;
    d["initial_amount"] = s.initial_amount;
    d["substance_units"] = s.substance_units;
    d["has_only_substance_units"] = s.has_only_substance_units;
    d["boundary_condition"] = s.boundary_condition;
    d["constant"] = s.constant;
    py::list anns;
    for (const auto& a : s.annotations) {
        anns.append(annotation_to_py(a));
    }
    d["annotations"] = anns;
    d["initial_amount_set"] = opt_bool_to_py(s.initial_amount_set);
    d["initial_concentration_set"] = opt_bool_to_py(s.initial_concentration_set);
    d["sbo_term"] = opt_str_to_py(s.sbo_term);
    d["conversion_factor"] = opt_str_to_py(s.conversion_factor);
    d["charge"] = opt_double_to_py(s.charge);
    d["species_type"] = opt_str_to_py(s.species_type);
    d["metaid"] = opt_str_to_py(s.metaid);
    d["notes_xml"] = s.notes_xml;
    d["annotation_xml"] = s.annotation_xml;
    return d;
}

py::dict species_ref_to_py(const bng::atomizer::SBMLSpeciesReference& sr) {
    py::dict d;
    d["species"] = sr.species;
    d["stoichiometry"] = sr.stoichiometry;
    d["constant"] = sr.constant;
    d["id"] = opt_str_to_py(sr.id);
    d["stoichiometry_set"] = sr.stoichiometry_set;
    d["variable_stoichiometry"] = sr.variable_stoichiometry;
    d["stoichiometry_math"] = sr.stoichiometry_math;
    d["compartment_reference"] = opt_str_to_py(sr.compartment_reference);
    py::list maps;
    for (const auto& m : sr.multi_component_maps) {
        py::dict md;
        md["reactant"] = m.reactant;
        md["reactant_component"] = m.reactant_component;
        md["product_component"] = m.product_component;
        md["id"] = opt_str_to_py(m.id);
        md["name"] = m.name;
        maps.append(md);
    }
    d["multi_component_maps"] = maps;
    return d;
}

py::dict reaction_to_py(const bng::atomizer::SBMLReaction& rxn) {
    py::dict d;
    d["id"] = rxn.id;
    d["name"] = rxn.name;
    d["reversible"] = rxn.reversible;
    d["fast"] = rxn.fast;
    py::list reactants;
    for (const auto& sr : rxn.reactants) {
        reactants.append(species_ref_to_py(sr));
    }
    d["reactants"] = reactants;
    py::list products;
    for (const auto& sr : rxn.products) {
        products.append(species_ref_to_py(sr));
    }
    d["products"] = products;
    py::list modifiers;
    for (const auto& m : rxn.modifiers) {
        py::dict md;
        md["species"] = m;
        modifiers.append(md);
    }
    d["modifiers"] = modifiers;
    if (rxn.kinetic_law.has_value()) {
        py::dict kl;
        kl["math"] = rxn.kinetic_law->math;
        kl["math_ml"] = rxn.kinetic_law->math_ml;
        py::list lps;
        for (const auto& lp : rxn.kinetic_law->local_parameters) {
            lps.append(parameter_to_py(lp));
        }
        kl["local_parameters"] = lps;
        d["kinetic_law"] = kl;
    } else {
        d["kinetic_law"] = py::none();
    }
    d["compartment"] = opt_str_to_py(rxn.compartment);
    d["conversion_factor"] = opt_str_to_py(rxn.conversion_factor);
    d["multi_intra_species"] = rxn.multi_intra_species;
    d["metaid"] = opt_str_to_py(rxn.metaid);
    d["sbo_term"] = opt_str_to_py(rxn.sbo_term);
    d["notes_xml"] = rxn.notes_xml;
    d["annotation_xml"] = rxn.annotation_xml;
    return d;
}

py::dict rule_to_py(const bng::atomizer::SBMLRule& r) {
    py::dict d;
    d["type"] = r.type;
    d["variable"] = opt_str_to_py(r.variable);
    d["math"] = r.math;
    d["math_from_empty_boolean"] = r.math_from_empty_boolean;
    d["metaid"] = opt_str_to_py(r.metaid);
    d["sbo_term"] = opt_str_to_py(r.sbo_term);
    d["notes_xml"] = r.notes_xml;
    d["annotation_xml"] = r.annotation_xml;
    return d;
}

py::dict function_def_to_py(const bng::atomizer::SBMLFunctionDefinition& f) {
    py::dict d;
    d["id"] = f.id;
    d["name"] = f.name;
    d["math"] = f.math;
    py::list args;
    for (const auto& a : f.arguments) {
        args.append(a);
    }
    d["arguments"] = args;
    d["metaid"] = opt_str_to_py(f.metaid);
    d["sbo_term"] = opt_str_to_py(f.sbo_term);
    d["notes_xml"] = f.notes_xml;
    d["annotation_xml"] = f.annotation_xml;
    return d;
}

py::dict event_to_py(const bng::atomizer::SBMLEvent& ev) {
    py::dict d;
    d["id"] = ev.id;
    d["name"] = ev.name;
    d["trigger"] = ev.trigger;
    d["delay"] = opt_str_to_py(ev.delay);
    d["use_values_from_trigger_time"] = ev.use_values_from_trigger_time;
    py::list assignments;
    for (const auto& ea : ev.assignments) {
        py::dict ad;
        ad["variable"] = ea.variable;
        ad["math"] = ea.math;
        assignments.append(ad);
    }
    d["assignments"] = assignments;
    d["trigger_initial_value"] = opt_bool_to_py(ev.trigger_initial_value);
    d["trigger_persistent"] = opt_bool_to_py(ev.trigger_persistent);
    d["priority"] = opt_str_to_py(ev.priority);
    d["metaid"] = opt_str_to_py(ev.metaid);
    d["sbo_term"] = opt_str_to_py(ev.sbo_term);
    d["notes_xml"] = ev.notes_xml;
    d["annotation_xml"] = ev.annotation_xml;
    return d;
}

py::dict initial_assignment_to_py(const bng::atomizer::SBMLInitialAssignment& ia) {
    py::dict d;
    d["symbol"] = ia.symbol;
    d["math"] = ia.math;
    d["metaid"] = opt_str_to_py(ia.metaid);
    d["sbo_term"] = opt_str_to_py(ia.sbo_term);
    d["notes_xml"] = ia.notes_xml;
    d["annotation_xml"] = ia.annotation_xml;
    return d;
}

py::dict unit_to_py(const bng::atomizer::SBMLUnit& u) {
    py::dict d;
    d["kind"] = u.kind;
    d["scale"] = u.scale;
    d["exponent"] = u.exponent;
    d["multiplier"] = u.multiplier;
    return d;
}

py::dict warning_to_py(const bng::atomizer::SBMLImportWarning& w) {
    py::dict d;
    d["category"] = w.category;
    d["message"] = w.message;
    d["count"] = w.count;
    d["severity"] = w.severity;
    return d;
}

py::dict sbml_model_to_py(const bng::atomizer::SBMLModel& m) {
    py::object json_loads = py::module_::import("json").attr("loads");

    py::dict d;
    d["id"] = m.id;
    d["name"] = m.name;

    py::dict compartments;
    for (const auto& [k, c] : m.compartments) {
        compartments[py::str(k)] = compartment_to_py(c);
    }
    d["compartments"] = compartments;

    py::dict species;
    for (const auto& [k, s] : m.species) {
        species[py::str(k)] = species_to_py(s);
    }
    d["species"] = species;

    py::dict parameters;
    for (const auto& [k, p] : m.parameters) {
        parameters[py::str(k)] = parameter_to_py(p);
    }
    d["parameters"] = parameters;

    py::dict reactions;
    for (const auto& [k, rxn] : m.reactions) {
        reactions[py::str(k)] = reaction_to_py(rxn);
    }
    d["reactions"] = reactions;

    py::list rules;
    for (const auto& r : m.rules) {
        rules.append(rule_to_py(r));
    }
    d["rules"] = rules;

    py::dict function_definitions;
    for (const auto& [k, f] : m.function_definitions) {
        function_definitions[py::str(k)] = function_def_to_py(f);
    }
    d["function_definitions"] = function_definitions;

    py::list events;
    for (const auto& ev : m.events) {
        events.append(event_to_py(ev));
    }
    d["events"] = events;

    py::list initial_assignments;
    for (const auto& ia : m.initial_assignments) {
        initial_assignments.append(initial_assignment_to_py(ia));
    }
    d["initial_assignments"] = initial_assignments;

    py::dict species_by_compartment;
    for (const auto& [k, lst] : m.species_by_compartment) {
        py::list items;
        for (const auto& s : lst) {
            items.append(s);
        }
        species_by_compartment[py::str(k)] = items;
    }
    d["species_by_compartment"] = species_by_compartment;

    py::dict unit_definitions;
    for (const auto& [k, units] : m.unit_definitions) {
        py::list items;
        for (const auto& u : units) {
            items.append(unit_to_py(u));
        }
        unit_definitions[py::str(k)] = items;
    }
    d["unit_definitions"] = unit_definitions;

    d["level"] = opt_int_to_py(m.level);
    d["version"] = opt_int_to_py(m.version);
    d["substance_units"] = m.substance_units;
    d["time_units"] = m.time_units;
    d["volume_units"] = m.volume_units;
    d["area_units"] = m.area_units;
    d["length_units"] = m.length_units;
    d["extent_units"] = m.extent_units;
    d["conversion_factor"] = opt_str_to_py(m.conversion_factor);
    d["constraint_count"] = m.constraint_count;
    d["metaid"] = opt_str_to_py(m.metaid);
    d["sbo_term"] = opt_str_to_py(m.sbo_term);
    d["notes_xml"] = m.notes_xml;
    d["annotation_xml"] = m.annotation_xml;
    d["source_metadata_payload"] = m.source_metadata_payload;
    d["package_metadata"] = parse_json_or_empty_dict(m.package_metadata_json, json_loads);

    py::dict declared_packages;
    for (const auto& [k, v] : m.declared_packages) {
        declared_packages[py::str(k)] = v;
    }
    d["declared_packages"] = declared_packages;

    py::dict package_required;
    for (const auto& [k, v] : m.package_required) {
        package_required[py::str(k)] = py::bool_(v);
    }
    d["package_required"] = package_required;

    py::dict package_counts;
    for (const auto& [k, v] : m.package_counts) {
        package_counts[py::str(k)] = py::int_(v);
    }
    d["package_counts"] = package_counts;

    py::list multi_molecule_types;
    for (const auto& x : m.multi_molecule_types) multi_molecule_types.append(x);
    d["multi_molecule_types"] = multi_molecule_types;

    py::list multi_complex_patterns;
    for (const auto& x : m.multi_complex_patterns) multi_complex_patterns.append(x);
    d["multi_complex_patterns"] = multi_complex_patterns;

    py::list multi_seed_patterns;
    for (const auto& x : m.multi_seed_patterns) multi_seed_patterns.append(x);
    d["multi_seed_patterns"] = multi_seed_patterns;

    py::dict multi_species_patterns;
    for (const auto& [k, v] : m.multi_species_patterns) {
        multi_species_patterns[py::str(k)] = v;
    }
    d["multi_species_patterns"] = multi_species_patterns;

    py::dict multi_species_pattern_variants;
    for (const auto& [k, lst] : m.multi_species_pattern_variants) {
        py::list items;
        for (const auto& x : lst) items.append(x);
        multi_species_pattern_variants[py::str(k)] = items;
    }
    d["multi_species_pattern_variants"] = multi_species_pattern_variants;

    py::dict multi_species_component_positions;
    for (const auto& [k, lst] : m.multi_species_component_positions) {
        py::list items;
        for (const auto& p : lst) items.append(py::make_tuple(p.first, p.second));
        multi_species_component_positions[py::str(k)] = items;
    }
    d["multi_species_component_positions"] = multi_species_component_positions;

    py::dict multi_species_variant_component_positions;
    for (const auto& [k, vlist] : m.multi_species_variant_component_positions) {
        py::list outer;
        for (const auto& inner : vlist) {
            py::list items;
            for (const auto& p : inner) items.append(py::make_tuple(p.first, p.second));
            outer.append(items);
        }
        multi_species_variant_component_positions[py::str(k)] = outer;
    }
    d["multi_species_variant_component_positions"] = multi_species_variant_component_positions;

    py::dict multi_species_explicit_binding_positions;
    for (const auto& [k, lst] : m.multi_species_explicit_binding_positions) {
        py::list items;
        for (const auto& p : lst) items.append(py::make_tuple(p.first, p.second));
        multi_species_explicit_binding_positions[py::str(k)] = items;
    }
    d["multi_species_explicit_binding_positions"] = multi_species_explicit_binding_positions;

    py::dict multi_species_allowed_feature_states;
    for (const auto& [k, inner] : m.multi_species_allowed_feature_states) {
        py::dict idict;
        for (const auto& [pk, vals] : inner) {
            py::list vlist;
            for (const auto& s : vals) vlist.append(s);
            idict[py::make_tuple(pk.first, pk.second)] = vlist;
        }
        multi_species_allowed_feature_states[py::str(k)] = idict;
    }
    d["multi_species_allowed_feature_states"] = multi_species_allowed_feature_states;

    py::list multi_abstract_species_ids;
    for (const auto& x : m.multi_abstract_species_ids) multi_abstract_species_ids.append(x);
    d["multi_abstract_species_ids"] = multi_abstract_species_ids;

    py::dict multi_type_patterns;
    for (const auto& [k, v] : m.multi_type_patterns) {
        multi_type_patterns[py::str(k)] = v;
    }
    d["multi_type_patterns"] = multi_type_patterns;

    py::dict multi_component_aliases;
    for (const auto& [k, raw] : m.multi_component_aliases_json) {
        multi_component_aliases[py::str(k)] = parse_json_or_empty_dict(raw, json_loads);
    }
    d["multi_component_aliases"] = multi_component_aliases;

    py::dict multi_reaction_mappings;
    for (const auto& [k, raw] : m.multi_reaction_mappings_json) {
        multi_reaction_mappings[py::str(k)] = parse_json_or_empty_dict(raw, json_loads);
    }
    d["multi_reaction_mappings"] = multi_reaction_mappings;

    py::dict multi_compartment_references;
    for (const auto& [k, inner] : m.multi_compartment_references) {
        py::dict idict;
        for (const auto& [ik, iv] : inner) {
            idict[py::str(ik)] = iv;
        }
        multi_compartment_references[py::str(k)] = idict;
    }
    d["multi_compartment_references"] = multi_compartment_references;

    py::dict multi_binding_site_placements;
    for (const auto& [k, inner] : m.multi_binding_site_placements) {
        py::dict idict;
        for (const auto& [ik, iv] : inner) {
            idict[py::str(ik)] = iv;
        }
        multi_binding_site_placements[py::str(k)] = idict;
    }
    d["multi_binding_site_placements"] = multi_binding_site_placements;

    py::dict multi_numeric_values;
    for (const auto& [k, v] : m.multi_numeric_values) {
        multi_numeric_values[py::str(k)] = v;
    }
    d["multi_numeric_values"] = multi_numeric_values;

    py::dict multi_species_ref_observables;
    for (const auto& [k, v] : m.multi_species_ref_observables) {
        multi_species_ref_observables[py::make_tuple(k.first, k.second)] =
            py::make_tuple(v.first, v.second);
    }
    d["multi_species_ref_observables"] = multi_species_ref_observables;

    py::dict multi_feature_count_specs;
    for (const auto& [k, raw] : m.multi_feature_count_specs_json) {
        multi_feature_count_specs[py::make_tuple(k.first, k.second)] =
            parse_json_or_empty_dict(raw, json_loads);
    }
    d["multi_feature_count_specs"] = multi_feature_count_specs;

    py::dict multi_anchor_links;
    for (const auto& [k, lst] : m.multi_anchor_links) {
        py::list items;
        for (const auto& x : lst) items.append(x);
        multi_anchor_links[py::str(k)] = items;
    }
    d["multi_anchor_links"] = multi_anchor_links;

    d["multi_executable"] = m.multi_executable;

    py::dict reaction_rate_functions;
    for (const auto& [k, v] : m.reaction_rate_functions) {
        reaction_rate_functions[py::str(k)] = v;
    }
    d["reaction_rate_functions"] = reaction_rate_functions;

    py::list import_warnings;
    for (const auto& w : m.import_warnings) {
        import_warnings.append(warning_to_py(w));
    }
    d["import_warnings"] = import_warnings;

    py::dict event_traj;
    for (const auto& [k, v] : m.event_affine_source_trajectory) {
        event_traj[py::str(k)] = py::make_tuple(v.first, v.second);
    }
    d["event_affine_source_trajectory"] = event_traj;

    return d;
}

py::dict archive_result_to_py(const bng::atomizer::ArchiveExtractionResult& res) {
    py::dict d;
    d["member"] = res.member;
    d["sbml"] = res.sbml;
    py::list candidates;
    for (const auto& c : res.candidates) {
        candidates.append(c);
    }
    d["candidates"] = candidates;
    d["manifest_member"] = opt_str_to_py(res.manifest_member);
    py::list entries;
    for (const auto& e : res.manifest_entries) {
        py::dict ed;
        for (const auto& [k, v] : e) {
            ed[py::str(k)] = v;
        }
        entries.append(ed);
    }
    d["manifest_entries"] = entries;
    py::list warnings;
    for (const auto& w : res.warnings) {
        warnings.append(w);
    }
    d["warnings"] = warnings;
    return d;
}

py::dict py_parse_sbml_ir(
    const std::string& sbml_xml,
    const std::optional<std::string>& source_path,
    bool native_dae_runtime)
{
    bng::atomizer::ParseOptions options;
    options.source_path = source_path;
    options.native_dae_runtime = native_dae_runtime;

    bng::atomizer::SBMLModel model;
    try {
        py::gil_scoped_release release;
        model = bng::atomizer::parse_sbml_ir(sbml_xml, options);
    } catch (const std::invalid_argument& e) {
        throw py::value_error(e.what());
    } catch (const std::runtime_error& e) {
        throw py::value_error(e.what());
    }
    return sbml_model_to_py(model);
}

py::dict py_extract_sbml_from_archive_impl(
    const py::buffer& data,
    const std::optional<std::string>& member,
    const std::string& archive_label)
{
    py::buffer_info info = data.request();
    if (info.ndim != 1 && info.size > 0) {
        // Handle multi-dimensional contiguous byte buffers conservatively if contiguous
        if (info.itemsize != 1) {
            throw py::value_error("Archive payload must be a 1-D byte-like buffer");
        }
    }
    std::vector<uint8_t> copy;
    if (info.size > 0 && info.ptr != nullptr) {
        const auto* ptr = static_cast<const uint8_t*>(info.ptr);
        const std::size_t n = static_cast<std::size_t>(info.size) * static_cast<std::size_t>(info.itemsize);
        copy.assign(ptr, ptr + n);
    }

    bng::atomizer::ArchiveExtractionResult res;
    try {
        py::gil_scoped_release release;
        res = bng::atomizer::extract_sbml_from_archive(
            std::span<const uint8_t>(copy.data(), copy.size()),
            member,
            archive_label);
    } catch (const std::invalid_argument& e) {
        throw py::value_error(e.what());
    } catch (const std::runtime_error& e) {
        throw py::value_error(e.what());
    }
    return archive_result_to_py(res);
}

py::list alternative_list_to_py(
    const std::vector<bng::atomizer::StructuralInferenceAlternative>& alts,
    const py::object& json_loads) {
    py::list out;
    for (const auto& alt : alts) {
        if (!alt.raw_json.empty()) {
            out.append(json_loads(alt.raw_json));
        } else {
            py::dict d;
            d["reaction_id"] = alt.reaction_id;
            d["partner"] = alt.partner;
            d["classification"] = alt.classification;
            d["reason"] = alt.reason;
            d["pattern"] = alt.pattern;
            d["score"] = alt.score;
            out.append(d);
        }
    }
    return out;
}

py::dict structural_inference_to_py(
    const bng::atomizer::StructuralInference& inf,
    const py::object& json_loads) {
    py::dict d;
    d["species_id"] = inf.species_id;
    d["name"] = inf.name;
    py::list molecules;
    for (const auto& m : inf.molecules) molecules.append(m);
    d["molecules"] = molecules;
    py::list sites;
    for (const auto& s : inf.sites) sites.append(s);
    d["sites"] = sites;
    py::list bonds;
    for (const auto& b : inf.bonds) {
        py::list pair;
        pair.append(b.first);
        pair.append(b.second);
        bonds.append(pair);
    }
    d["bonds"] = bonds;
    py::dict states;
    for (const auto& [k, v] : inf.states) {
        states[py::str(k)] = v;
    }
    d["states"] = states;
    d["confidence"] = inf.confidence;
    d["reason"] = inf.reason;
    d["alternatives"] = alternative_list_to_py(inf.alternatives, json_loads);
    d["is_elemental"] = inf.is_elemental;
    return d;
}

py::dict sct_to_py(
    const bng::atomizer::SpeciesCompositionTable& sct,
    const py::object& json_loads) {
    py::dict d;

    py::dict entries;
    for (const auto& [sp_id, e] : sct.entries) {
        py::dict ed;
        ed["structure"] = e.structure;
        py::list comps;
        for (const auto& c : e.components) comps.append(c);
        ed["components"] = comps;
        ed["sbml_id"] = e.sbml_id;
        ed["is_elemental"] = e.is_elemental;
        py::dict mods;
        for (const auto& [mk, mv] : e.modifications) {
            mods[py::str(mk)] = mv;
        }
        ed["modifications"] = mods;
        ed["weight"] = e.weight;
        py::list bonds;
        for (const auto& b : e.bonds) {
            py::list pair;
            pair.append(b.first);
            pair.append(b.second);
            bonds.append(pair);
        }
        ed["bonds"] = bonds;
        if (e.inference.has_value()) {
            ed["inference"] = structural_inference_to_py(*e.inference, json_loads);
        } else {
            ed["inference"] = py::none();
        }
        entries[py::str(sp_id)] = ed;
    }
    d["entries"] = entries;

    py::dict deps;
    for (const auto& [k, set_vals] : sct.dependencies) {
        py::list lst;
        for (const auto& v : set_vals) lst.append(v);
        deps[py::str(k)] = lst;
    }
    d["dependencies"] = deps;

    py::dict rdeps;
    for (const auto& [k, set_vals] : sct.reverse_dependencies) {
        py::list lst;
        for (const auto& v : set_vals) lst.append(v);
        rdeps[py::str(k)] = lst;
    }
    d["reverse_dependencies"] = rdeps;

    py::list sorted_species;
    for (const auto& s : sct.sorted_species) sorted_species.append(s);
    d["sorted_species"] = sorted_species;

    py::list weights;
    for (const auto& [k, w] : sct.weights) {
        py::list pair;
        pair.append(k);
        pair.append(w);
        weights.append(pair);
    }
    d["weights"] = weights;

    py::dict inferences;
    for (const auto& [k, inf] : sct.inferences) {
        inferences[py::str(k)] = structural_inference_to_py(inf, json_loads);
    }
    d["inferences"] = inferences;

    return d;
}

py::dict structural_report_to_py(
    const bng::atomizer::StructuralInferenceReport& report,
    const py::object& json_loads) {
    py::dict d;
    py::dict species;
    for (const auto& [sp_id, rec] : report.species) {
        py::dict rd;
        rd["species"] = rec.species;
        rd["name"] = rec.name;
        py::list molecules;
        for (const auto& m : rec.molecules) molecules.append(m);
        rd["molecules"] = molecules;
        py::list sites;
        for (const auto& s : rec.sites) sites.append(s);
        rd["sites"] = sites;
        py::list bonds;
        for (const auto& b : rec.bonds) {
            py::list pair;
            pair.append(b.first);
            pair.append(b.second);
            bonds.append(pair);
        }
        rd["bonds"] = bonds;
        py::dict states;
        for (const auto& [sk, sv] : rec.states) {
            states[py::str(sk)] = sv;
        }
        rd["states"] = states;
        rd["confidence"] = rec.confidence;
        rd["reason"] = rec.reason;
        rd["alternatives"] = alternative_list_to_py(rec.alternatives, json_loads);
        species[py::str(sp_id)] = rd;
    }
    d["species"] = species;

    py::dict summary;
    summary["species_total"] = report.summary.species_total;
    summary["structural_species"] = report.summary.structural_species;
    summary["elemental_species"] = report.summary.elemental_species;
    py::dict conf;
    for (const auto& [ck, cv] : report.summary.confidence) {
        conf[py::str(ck)] = cv;
    }
    summary["confidence"] = conf;
    py::list uncertain;
    for (const auto& u : report.summary.uncertain_species) uncertain.append(u);
    summary["uncertain_species"] = uncertain;
    d["summary"] = summary;
    return d;
}

bng::atomizer::NamingConventions parse_naming_conventions_py(const py::object& obj) {
    if (obj.is_none()) {
        return bng::atomizer::default_naming_conventions();
    }
    if (py::hasattr(obj, "patterns") && !py::isinstance<py::dict>(obj)) {
        bng::atomizer::NamingConventions nc;
        py::object ml = py::getattr(obj, "modification_list", py::none());
        if (!ml.is_none()) for (auto item : ml) nc.modification_list.push_back(py::str(item).cast<std::string>());
        py::object rs = py::getattr(obj, "reaction_site", py::none());
        if (!rs.is_none()) for (auto item : rs) nc.reaction_site.push_back(py::str(item).cast<std::string>());
        py::object rst = py::getattr(obj, "reaction_state", py::none());
        if (!rst.is_none()) for (auto item : rst) nc.reaction_state.push_back(py::str(item).cast<std::string>());
        py::object defs = py::getattr(obj, "definitions", py::none());
        if (!defs.is_none()) {
            for (auto item : defs) {
                std::map<std::string, int> entry;
                for (auto kv : py::reinterpret_borrow<py::object>(item).cast<py::dict>()) {
                    entry[py::str(kv.first).cast<std::string>()] = kv.second.cast<int>();
                }
                nc.definitions.push_back(std::move(entry));
            }
        }
        py::object raw_patterns = py::getattr(obj, "patterns", py::none());
        if (!raw_patterns.is_none()) {
            if (py::isinstance<py::dict>(raw_patterns)) {
                for (auto kv : raw_patterns.cast<py::dict>()) {
                    std::vector<std::string> key;
                    for (auto tok : kv.first) key.push_back(py::str(tok).cast<std::string>());
                    nc.patterns.emplace_back(std::move(key), py::str(kv.second).cast<std::string>());
                }
            } else {
                for (auto item : raw_patterns) {
                    py::sequence pair = item.cast<py::sequence>();
                    if (py::len(pair) != 2) throw py::value_error("naming_conventions.patterns entries must have 2 elements");
                    std::vector<std::string> key;
                    for (auto tok : pair[0]) key.push_back(py::str(tok).cast<std::string>());
                    nc.patterns.emplace_back(std::move(key), py::str(pair[1]).cast<std::string>());
                }
            }
        }
        return nc;
    }
    if (!py::isinstance<py::dict>(obj)) {
        throw py::value_error("naming_conventions must be a dict or None");
    }
    py::dict d = obj.cast<py::dict>();
    bng::atomizer::NamingConventions nc;
    if (d.contains("modification_list")) {
        for (auto item : d["modification_list"]) {
            nc.modification_list.push_back(py::str(item).cast<std::string>());
        }
    }
    if (d.contains("reaction_site")) {
        for (auto item : d["reaction_site"]) {
            nc.reaction_site.push_back(py::str(item).cast<std::string>());
        }
    }
    if (d.contains("reaction_state")) {
        for (auto item : d["reaction_state"]) {
            nc.reaction_state.push_back(py::str(item).cast<std::string>());
        }
    }
    if (d.contains("definitions")) {
        for (auto item : d["definitions"]) {
            py::dict def_dict = item.cast<py::dict>();
            std::map<std::string, int> entry;
            for (auto kv : def_dict) {
                entry[py::str(kv.first).cast<std::string>()] = kv.second.cast<int>();
            }
            nc.definitions.push_back(std::move(entry));
        }
    }
    if (d.contains("patterns")) {
        py::object raw_patterns = d["patterns"];
        if (py::isinstance<py::dict>(raw_patterns)) {
            py::dict pdict = raw_patterns.cast<py::dict>();
            for (auto kv : pdict) {
                std::vector<std::string> key;
                for (auto tok : kv.first) {
                    key.push_back(py::str(tok).cast<std::string>());
                }
                nc.patterns.emplace_back(std::move(key), py::str(kv.second).cast<std::string>());
            }
        } else {
            for (auto item : raw_patterns) {
                py::sequence pair = item.cast<py::sequence>();
                if (py::len(pair) != 2) {
                    throw py::value_error("naming_conventions.patterns entries must have 2 elements");
                }
                std::vector<std::string> key;
                for (auto tok : pair[0]) {
                    key.push_back(py::str(tok).cast<std::string>());
                }
                nc.patterns.emplace_back(std::move(key), py::str(pair[1]).cast<std::string>());
            }
        }
    }
    return nc;
}

py::dict py_atomize_species_table(
    const std::string& sbml_xml,
    bool use_id,
    bool use_annotations,
    bool atomize,
    const py::object& naming_conventions) {
    bng::atomizer::AtomizeSpeciesOptions opts;
    opts.use_id = use_id;
    opts.use_annotations = use_annotations;
    opts.atomize = atomize;
    opts.naming_conventions = parse_naming_conventions_py(naming_conventions);

    bng::atomizer::AtomizedSpeciesOutput out;
    try {
        py::gil_scoped_release release;
        bng::atomizer::SBMLModel model = bng::atomizer::parse_sbml_ir(sbml_xml);
        out = bng::atomizer::atomize_species_table(model, opts);
    } catch (const std::invalid_argument& e) {
        throw py::value_error(e.what());
    } catch (const std::runtime_error& e) {
        throw py::value_error(e.what());
    }

    py::object json_loads = py::module_::import("json").attr("loads");
    py::dict res;
    py::list mts;
    for (const auto& mt : out.molecule_types) {
        mts.append(mt);
    }
    res["molecule_types"] = mts;

    py::list seeds;
    for (const auto& s : out.seed_species) {
        py::dict sd;
        sd["species"] = s.species;
        sd["concentration"] = s.concentration;
        sd["compartment"] = s.compartment;
        sd["sbml_id"] = s.sbml_id;
        seeds.append(sd);
    }
    res["seed_species"] = seeds;
    res["sct"] = sct_to_py(out.sct, json_loads);
    res["structural_inference"] = structural_report_to_py(out.structural_inference, json_loads);
    return res;
}

bng::atomizer::Species parse_structured_species_py(const py::dict& d) {
    bng::atomizer::Species sp;
    if (!d.contains("molecules")) {
        return sp;
    }
    for (auto mol_obj : d["molecules"]) {
        py::dict md = mol_obj.cast<py::dict>();
        std::string m_name = md.contains("name") ? py::str(md["name"]).cast<std::string>() : std::string{};
        std::string m_idx = md.contains("idx") ? py::str(md["idx"]).cast<std::string>() : std::string{};
        bng::atomizer::Molecule mol(std::move(m_name), std::move(m_idx));
        if (md.contains("compartment") && !md["compartment"].is_none()) {
            mol.set_compartment(py::str(md["compartment"]).cast<std::string>());
        }
        if (md.contains("components")) {
            for (auto comp_obj : md["components"]) {
                py::dict cd = comp_obj.cast<py::dict>();
                std::string c_name = cd.contains("name") ? py::str(cd["name"]).cast<std::string>() : std::string{};
                std::string c_idx = cd.contains("idx") ? py::str(cd["idx"]).cast<std::string>() : std::string{};
                std::vector<std::string> bonds;
                if (cd.contains("bonds")) {
                    for (auto b : cd["bonds"]) {
                        bonds.push_back(py::str(b).cast<std::string>());
                    }
                }
                std::vector<std::string> states;
                if (cd.contains("states")) {
                    for (auto s : cd["states"]) {
                        states.push_back(py::str(s).cast<std::string>());
                    }
                }
                bng::atomizer::Component comp(std::move(c_name), std::move(c_idx), std::move(bonds), std::move(states));
                if (cd.contains("active_state") && !cd["active_state"].is_none()) {
                    std::string act = py::str(cd["active_state"]).cast<std::string>();
                    if (!act.empty()) {
                        comp.set_active_state(act);
                    }
                }
                mol.components.push_back(std::move(comp));
            }
        }
        sp.molecules.push_back(std::move(mol));
    }
    return sp;
}

bng::atomizer::Rule parse_structured_rule_py(const py::dict& d) {
    std::string label = d.contains("label") && !d["label"].is_none()
        ? py::str(d["label"]).cast<std::string>()
        : std::string{};
    bng::atomizer::Rule rule(std::move(label));
    if (d.contains("reactants")) {
        for (auto r : d["reactants"]) {
            rule.add_reactant(parse_structured_species_py(r.cast<py::dict>()));
        }
    }
    if (d.contains("products")) {
        for (auto p : d["products"]) {
            rule.add_product(parse_structured_species_py(p.cast<py::dict>()));
        }
    }
    if (d.contains("rates")) {
        for (auto rt : d["rates"]) {
            rule.add_rate(py::str(rt).cast<std::string>());
        }
    }
    if (d.contains("bidirectional") && !d["bidirectional"].is_none()) {
        rule.bidirectional = d["bidirectional"].cast<bool>();
    }
    if (d.contains("actions")) {
        for (auto act_obj : d["actions"]) {
            py::dict ad = act_obj.cast<py::dict>();
            std::string act = ad.contains("action") ? py::str(ad["action"]).cast<std::string>() : std::string{};
            std::string s1 = ad.contains("site1") ? py::str(ad["site1"]).cast<std::string>() : std::string{};
            std::string s2 = ad.contains("site2") ? py::str(ad["site2"]).cast<std::string>() : std::string{};
            rule.actions.emplace_back(std::move(act), std::move(s1), std::move(s2));
        }
    }
    return rule;
}

py::dict rulify_result_to_py(const bng::atomizer::RulifyDetailedResult& res) {
    py::dict d;

    py::list rules;
    for (const auto& r : res.rules) rules.append(r);
    d["rules"] = rules;

    py::list collapsed;
    for (const auto& r : res.collapsed_rules) collapsed.append(r);
    d["collapsed_rules"] = collapsed;

    d["input_count"] = res.input_count;
    d["output_count"] = res.output_count;

    py::dict rc_groups;
    for (const auto& [k, grp] : res.reaction_center_groups) {
        py::list lst;
        for (const auto& r : grp) lst.append(r);
        rc_groups[py::str(k)] = lst;
    }
    d["reaction_center_groups"] = rc_groups;

    py::dict red_groups;
    for (const auto& [k, grp] : res.redundant_rules) {
        py::list lst;
        for (const auto& r : grp) lst.append(r);
        red_groups[py::str(k)] = lst;
    }
    d["redundant_rules"] = red_groups;

    py::dict std_dict;
    py::list states;
    for (const auto& s : res.state_transition_diagram.states) {
        states.append(s);
    }
    std_dict["states"] = states;
    std_dict["initial_state"] = res.state_transition_diagram.initial_state;
    py::list transitions;
    for (const auto& t : res.state_transition_diagram.transitions) {
        py::dict td;
        td["from_state"] = t.from_state;
        td["to_state"] = t.to_state;
        td["molecule"] = t.molecule;
        td["component"] = t.component;
        td["rate"] = t.rate;
        td["rule"] = t.rule.to_string();
        transitions.append(td);
    }
    std_dict["transitions"] = transitions;
    d["state_transition_diagram"] = std_dict;

    py::list params;
    for (const auto& p : res.parameters) params.append(p);
    d["parameters"] = params;

    return d;
}

py::dict py_rulify(
    const py::sequence& rules_input,
    const std::string& molecule_name,
    const std::string& component_name) {
    bool is_structured = false;
    std::vector<std::string> bngl_rules;
    std::vector<bng::atomizer::Rule> structured_rules;

    const std::size_t n = static_cast<std::size_t>(py::len(rules_input));
    if (n > 0) {
        py::object first = rules_input[0];
        if (py::isinstance<py::dict>(first)) {
            is_structured = true;
            structured_rules.reserve(n);
            for (auto item : rules_input) {
                structured_rules.push_back(parse_structured_rule_py(item.cast<py::dict>()));
            }
        } else {
            bngl_rules.reserve(n);
            for (auto item : rules_input) {
                bngl_rules.push_back(item.cast<std::string>());
            }
        }
    }

    bng::atomizer::RulifyDetailedResult res;
    try {
        py::gil_scoped_release release;
        if (is_structured) {
            res = bng::atomizer::rulify_rules_detailed(
                structured_rules, molecule_name, component_name);
        } else {
            res = bng::atomizer::rulify_bngl_detailed(
                bngl_rules, molecule_name, component_name);
        }
    } catch (const std::invalid_argument& e) {
        throw py::value_error(e.what());
    } catch (const std::runtime_error& e) {
        throw py::value_error(e.what());
    }
    return rulify_result_to_py(res);
}

std::string py_convert_bng_xml_to_bngl(const std::string& xml) {
    try {
        py::gil_scoped_release release;
        return bng::atomizer::convert_bng_xml_to_bngl(xml);
    } catch (const std::invalid_argument& e) {
        throw py::value_error(e.what());
    } catch (const std::runtime_error& e) {
        throw py::value_error(e.what());
    }
}

double parse_t_end_option_py(const py::object& raw) {
    if (raw.is_none()) {
        return 10.0;
    }
    if (py::isinstance<py::bool_>(raw)) {
        throw py::value_error("t_end must be a non-negative number");
    }
    double value = 0.0;
    try {
        value = py::float_(raw).cast<double>();
    } catch (const py::error_already_set&) {
        throw py::value_error("t_end must be a non-negative number");
    }
    if (std::isnan(value) || value < 0.0) {
        throw py::value_error("t_end must be a non-negative number");
    }
    return value;
}

std::size_t parse_n_steps_option_py(const py::object& raw) {
    if (raw.is_none()) {
        return 100;
    }
    if (py::isinstance<py::bool_>(raw)) {
        throw py::value_error("n_steps must be a non-negative integer");
    }
    if (py::isinstance<py::int_>(raw)) {
        long long v = raw.cast<long long>();
        if (v < 0) {
            throw py::value_error("n_steps must be a non-negative integer");
        }
        return static_cast<std::size_t>(v);
    }
    double numeric = 0.0;
    try {
        numeric = py::float_(raw).cast<double>();
    } catch (const py::error_already_set&) {
        throw py::value_error("n_steps must be a non-negative integer");
    }
    if (!std::isfinite(numeric) || numeric < 0.0 || std::floor(numeric) != numeric) {
        throw py::value_error("n_steps must be a non-negative integer");
    }
    return static_cast<std::size_t>(numeric);
}

bng::atomizer::AtomizerOptions parse_atomizer_options_py(const py::object& obj) {
    bng::atomizer::AtomizerOptions opts = bng::atomizer::default_atomizer_options();
    if (obj.is_none()) {
        return opts;
    }
    if (!py::isinstance<py::dict>(obj)) {
        throw py::value_error("options must be a mapping or None");
    }
    py::dict d = obj.cast<py::dict>();

    auto get_opt = [&](const char* py_key, const char* camel_key) -> std::optional<py::object> {
        if (d.contains(py_key)) {
            return py::reinterpret_borrow<py::object>(d[py_key]);
        }
        if (camel_key && d.contains(camel_key)) {
            return py::reinterpret_borrow<py::object>(d[camel_key]);
        }
        return std::nullopt;
    };

    if (auto v = get_opt("use_id", "useId"); v.has_value()) {
        opts.use_id = py::bool_(*v).cast<bool>();
    }
    if (auto v = get_opt("annotation", nullptr); v.has_value()) {
        opts.annotation = py::bool_(*v).cast<bool>();
    }
    if (auto v = get_opt("atomize", nullptr); v.has_value()) {
        opts.atomize = py::bool_(*v).cast<bool>();
    }
    if (auto v = get_opt("naming_conventions", "namingConventions"); v.has_value()) {
        opts.naming_conventions = parse_naming_conventions_py(*v);
    } else if (auto v2 = get_opt("naming_patterns", nullptr); v2.has_value()) {
        opts.naming_conventions = parse_naming_conventions_py(*v2);
    }
    if (auto v = get_opt("quiet_mode", "quietMode"); v.has_value()) {
        opts.quiet_mode = py::bool_(*v).cast<bool>();
    }
    if (auto v = get_opt("log_level", "logLevel"); v.has_value() && !v->is_none()) {
        opts.log_level = py::str(*v).cast<std::string>();
    }
    if (auto v = get_opt("actions", nullptr);
        v.has_value() && !v->is_none() && !py::isinstance<py::bool_>(*v)) {
        opts.actions = py::str(*v).cast<std::string>();
    }
    if (auto v = get_opt("t_end", "tEnd"); v.has_value()) {
        opts.t_end = parse_t_end_option_py(*v);
    }
    if (auto v = get_opt("n_steps", "nSteps"); v.has_value()) {
        opts.n_steps = parse_n_steps_option_py(*v);
    }
    if (auto v = get_opt("replace_loc_params", "replaceLocParams"); v.has_value()) {
        opts.replace_loc_params = py::bool_(*v).cast<bool>();
    }
    if (auto v = get_opt("native_dae_runtime", "nativeDaeRuntime"); v.has_value()) {
        opts.native_dae_runtime = py::bool_(*v).cast<bool>();
    }
    if (auto v = get_opt("source_path", "sourcePath"); v.has_value() && !v->is_none()) {
        opts.source_path = py::str(*v).cast<std::string>();
    }
    if (auto v = get_opt("allow_lossy", "allowLossy"); v.has_value()) {
        opts.allow_lossy = py::bool_(*v).cast<bool>();
    }
    if (auto v = get_opt("bng2_dialect", "bng2Dialect"); v.has_value()) {
        opts.bng2_dialect = py::bool_(*v).cast<bool>();
    }
    return opts;
}

py::dict annotation_data_to_py(const bng::atomizer::SBMLModel& m) {
    py::dict out;
    py::dict species_dict;
    for (const auto& [sid, sp] : m.species) {
        if (sp.annotations.empty()) {
            continue;
        }
        py::dict srec;
        srec["name"] = sp.name;
        py::list anns;
        for (const auto& a : sp.annotations) {
            py::dict ad;
            ad["type"] = a.qualifier_type;
            ad["biologicalQualifier"] = opt_int_to_py(a.biological_qualifier);
            ad["modelQualifier"] = opt_int_to_py(a.model_qualifier);
            py::list res;
            for (const auto& r : a.resources) {
                res.append(r);
            }
            ad["resources"] = res;
            anns.append(ad);
        }
        srec["annotations"] = anns;
        species_dict[py::str(sid)] = srec;
    }
    out["species"] = species_dict;
    out["reactions"] = py::dict();
    py::dict comps_dict;
    for (const auto& [cid, comp] : m.compartments) {
        py::dict crec;
        crec["name"] = comp.name;
        crec["dimensions"] = comp.spatial_dimensions;
        crec["size"] = comp.size;
        comps_dict[py::str(cid)] = crec;
    }
    out["compartments"] = comps_dict;
    return out;
}

py::dict archive_metadata_to_py(const bng::atomizer::ArchiveMetadata& meta) {
    py::dict d;
    d["format"] = "COMBINE/OMEX";
    d["member"] = meta.member;
    py::list candidates;
    for (const auto& c : meta.candidates) {
        candidates.append(c);
    }
    d["candidates"] = candidates;
    d["manifestMember"] = opt_str_to_py(meta.manifest_member);
    py::list entries;
    for (const auto& e : meta.manifest_entries) {
        py::dict ed;
        for (const auto& [k, v] : e) {
            ed[py::str(k)] = v;
        }
        entries.append(ed);
    }
    d["manifestEntries"] = entries;
    if (!meta.warnings.empty()) {
        py::list warnings;
        for (const auto& w : meta.warnings) {
            warnings.append(w);
        }
        d["warnings"] = warnings;
    }
    return d;
}

py::dict atomizer_result_to_py(const bng::atomizer::AtomizerResult& res,
                               bool include_annotation) {
    py::object json_loads = py::module_::import("json").attr("loads");
    py::dict d;
    d["success"] = res.success;
    d["bngl"] = res.bngl;
    d["error"] = res.error;

    py::dict obs_map;
    for (const auto& [k, v] : res.observable_map) {
        obs_map[py::str(k)] = v;
    }
    d["observable_map"] = obs_map;

    py::dict rxn_fns;
    for (const auto& [k, v] : res.reaction_rate_functions) {
        rxn_fns[py::str(k)] = v;
    }
    d["reaction_rate_functions"] = rxn_fns;

    py::list import_warnings;
    py::list warnings;
    for (const auto& w : res.import_warnings) {
        import_warnings.append(warning_to_py(w));
        if (!w.message.empty()) {
            warnings.append(w.message);
        }
    }
    d["import_warnings"] = import_warnings;
    d["warnings"] = warnings;

    py::list log_list;
    for (const auto& entry : res.log) {
        log_list.append(entry);
    }
    d["log"] = log_list;

    py::list unsupported;
    for (const auto& pkg : res.unsupported_packages) {
        unsupported.append(pkg);
    }
    d["unsupported_packages"] = unsupported;
    d["has_lossy_warnings"] = res.has_lossy_warnings;
    d["requires_ida"] = res.requires_ida;
    d["package_metadata"] = parse_json_or_empty_dict(res.package_metadata_json, json_loads);
    d["source_metadata_payload"] = res.source_metadata_payload;

    py::list alg_rules;
    for (const auto& [lhs, rhs] : res.algebraic_rules) {
        alg_rules.append(py::make_tuple(lhs, rhs));
    }
    d["algebraic_rules"] = alg_rules;

    py::list fast_eq;
    for (const auto& [lhs, rhs] : res.fast_equilibrium_rules) {
        fast_eq.append(py::make_tuple(lhs, rhs));
    }
    d["fast_equilibrium_rules"] = fast_eq;

    bool has_events = res.model.has_value() && !res.model->events.empty();
    d["has_events"] = has_events;

    if (res.model.has_value()) {
        d["model"] = sbml_model_to_py(*res.model);
        d["annotation"] = (res.success && include_annotation)
            ? py::object(annotation_data_to_py(*res.model))
            : py::none();
    } else {
        d["model"] = py::none();
        d["annotation"] = py::none();
    }

    if (res.sct.has_value()) {
        d["sct"] = sct_to_py(*res.sct, json_loads);
    } else {
        d["sct"] = py::none();
    }

    if (res.structural_inference.has_value()) {
        d["structural_inference"] =
            structural_report_to_py(*res.structural_inference, json_loads);
    } else {
        d["structural_inference"] = py::none();
    }

    if (res.archive_metadata.has_value()) {
        d["archive_metadata"] = archive_metadata_to_py(*res.archive_metadata);
    }

    return d;
}

py::dict py_atomize_sbml(const std::string& sbml_xml, const py::object& options_obj) {
    bng::atomizer::AtomizerOptions opts = parse_atomizer_options_py(options_obj);
    bng::atomizer::AtomizerResult res;
    try {
        py::gil_scoped_release release;
        res = bng::atomizer::atomize_sbml(sbml_xml, opts);
    } catch (const std::invalid_argument& e) {
        throw py::value_error(e.what());
    } catch (const std::runtime_error& e) {
        throw py::value_error(e.what());
    }
    return atomizer_result_to_py(res, opts.annotation);
}

py::dict py_atomize_archive(const py::buffer& data,
                            const py::object& options_obj,
                            const std::optional<std::string>& member) {
    py::buffer_info info = data.request();
    if (info.ndim != 1 && info.size > 0 && info.itemsize != 1) {
        throw py::value_error("Archive payload must be a 1-D byte-like buffer");
    }
    std::vector<uint8_t> copy;
    if (info.size > 0 && info.ptr != nullptr) {
        const auto* ptr = static_cast<const uint8_t*>(info.ptr);
        const std::size_t n =
            static_cast<std::size_t>(info.size) * static_cast<std::size_t>(info.itemsize);
        copy.assign(ptr, ptr + n);
    }
    bng::atomizer::AtomizerOptions opts = parse_atomizer_options_py(options_obj);
    bng::atomizer::AtomizerResult res;
    try {
        py::gil_scoped_release release;
        res = bng::atomizer::atomize_archive(
            std::span<const uint8_t>(copy.data(), copy.size()), opts, member);
    } catch (const std::invalid_argument& e) {
        throw py::value_error(e.what());
    } catch (const std::runtime_error& e) {
        throw py::value_error(e.what());
    }
    return atomizer_result_to_py(res, opts.annotation);
}

// ---------------------------------------------------------------------------
// Python <-> C++ conversion helpers for collapsed modern/*.py shims
// ---------------------------------------------------------------------------

bool py_has(const py::handle& obj, const char* snake, const char* camel = nullptr) {
    if (obj.is_none()) return false;
    if (py::hasattr(obj, snake)) return true;
    if (camel && py::hasattr(obj, camel)) return true;
    if (py::isinstance<py::dict>(obj)) {
        py::dict d = py::reinterpret_borrow<py::dict>(obj);
        if (d.contains(snake)) return true;
        if (camel && d.contains(camel)) return true;
    }
    return false;
}

py::object py_get(const py::handle& obj, const char* snake, const char* camel = nullptr) {
    if (obj.is_none()) return py::none();
    if (py::hasattr(obj, snake)) {
        py::object v = py::getattr(obj, snake);
        if (!v.is_none()) return v;
        if (camel && py::hasattr(obj, camel)) {
            return py::getattr(obj, camel);
        }
        return v;
    }
    if (camel && py::hasattr(obj, camel)) {
        return py::getattr(obj, camel);
    }
    if (py::isinstance<py::dict>(obj)) {
        py::dict d = py::reinterpret_borrow<py::dict>(obj);
        if (d.contains(snake)) return py::reinterpret_borrow<py::object>(d[snake]);
        if (camel && d.contains(camel)) return py::reinterpret_borrow<py::object>(d[camel]);
    }
    return py::none();
}

std::string py_str_val(const py::handle& v, const std::string& def = "") {
    if (v.is_none()) return def;
    return py::str(v).cast<std::string>();
}

std::string py_str_field(const py::handle& obj, const char* snake, const char* camel = nullptr, const std::string& def = "") {
    return py_str_val(py_get(obj, snake, camel), def);
}

std::optional<std::string> py_opt_str_field(const py::handle& obj, const char* snake, const char* camel = nullptr) {
    py::object v = py_get(obj, snake, camel);
    if (v.is_none()) return std::nullopt;
    return py::str(v).cast<std::string>();
}

bool py_bool_field(const py::handle& obj, const char* snake, const char* camel = nullptr, bool def = false) {
    py::object v = py_get(obj, snake, camel);
    if (v.is_none()) return def;
    return py::bool_(v).cast<bool>();
}

std::optional<bool> py_opt_bool_field(const py::handle& obj, const char* snake, const char* camel = nullptr) {
    py::object v = py_get(obj, snake, camel);
    if (v.is_none()) return std::nullopt;
    return py::bool_(v).cast<bool>();
}

inline py::object as_obj(const py::handle& h) { return py::reinterpret_borrow<py::object>(h); }
inline py::dict as_dict(const py::handle& h) { return as_obj(h).cast<py::dict>(); }

double py_double_val(const py::handle& v, double def = 0.0) {
    if (v.is_none()) return def;
    try {
        return py::float_(as_obj(v)).cast<double>();
    } catch (const py::error_already_set&) {
        return def;
    }
}

double py_double_field(const py::handle& obj, const char* snake, const char* camel = nullptr, double def = 0.0) {
    return py_double_val(py_get(obj, snake, camel), def);
}

std::optional<double> py_opt_double_field(const py::handle& obj, const char* snake, const char* camel = nullptr) {
    py::object v = py_get(obj, snake, camel);
    if (v.is_none()) return std::nullopt;
    try {
        return py::float_(v).cast<double>();
    } catch (const py::error_already_set&) {
        return std::nullopt;
    }
}

int py_int_val(const py::handle& v, int def = 0) {
    if (v.is_none()) return def;
    try {
        if (py::isinstance<py::float_>(v)) {
            double dv = v.cast<double>();
            if (!std::isfinite(dv)) return def;
            return static_cast<int>(dv);
        }
        return py::int_(as_obj(v)).cast<int>();
    } catch (const py::error_already_set&) {
        return def;
    }
}

int py_int_field(const py::handle& obj, const char* snake, const char* camel = nullptr, int def = 0) {
    return py_int_val(py_get(obj, snake, camel), def);
}

std::optional<int> py_opt_int_field(const py::handle& obj, const char* snake, const char* camel = nullptr) {
    py::object v = py_get(obj, snake, camel);
    if (v.is_none()) return std::nullopt;
    try {
        return py::int_(v).cast<int>();
    } catch (const py::error_already_set&) {
        return std::nullopt;
    }
}

py::dict component_to_py(const bng::atomizer::Component& c) {
    py::dict d;
    d["name"] = c.name;
    d["idx"] = c.idx;
    py::list states;
    for (const auto& s : c.states) states.append(s);
    d["states"] = states;
    py::list bonds;
    for (const auto& b : c.bonds) bonds.append(b);
    d["bonds"] = bonds;
    d["active_state"] = c.active_state;
    return d;
}

bng::atomizer::Component py_to_component(const py::handle& obj) {
    bng::atomizer::Component c;
    c.name = py_str_field(obj, "name");
    c.idx = py_str_field(obj, "idx");
    c.active_state = py_str_field(obj, "active_state");
    py::object st = py_get(obj, "states");
    if (!st.is_none()) {
        for (auto item : st) c.states.push_back(py_str_val(item));
    }
    py::object bnd = py_get(obj, "bonds");
    if (!bnd.is_none()) {
        for (auto item : bnd) c.bonds.push_back(py_str_val(item));
    }
    return c;
}

py::dict molecule_to_py(const bng::atomizer::Molecule& m) {
    py::dict d;
    d["name"] = m.name;
    d["idx"] = m.idx;
    py::list comps;
    for (const auto& c : m.components) comps.append(component_to_py(c));
    d["components"] = comps;
    d["compartment"] = m.compartment;
    d["true_name"] = m.true_name;
    d["unique_identifier"] = m.unique_identifier;
    return d;
}

bng::atomizer::Molecule py_to_molecule(const py::handle& obj) {
    bng::atomizer::Molecule m;
    m.name = py_str_field(obj, "name");
    m.idx = py_str_field(obj, "idx");
    m.compartment = py_str_field(obj, "compartment");
    m.true_name = py_str_field(obj, "true_name");
    m.unique_identifier = py_int_field(obj, "unique_identifier", nullptr, 0);
    py::object comps = py_get(obj, "components");
    if (!comps.is_none()) {
        for (auto item : comps) m.components.push_back(py_to_component(item));
    }
    return m;
}

py::dict species_struct_to_py(const bng::atomizer::Species& sp) {
    py::dict d;
    py::list mols;
    for (const auto& m : sp.molecules) mols.append(molecule_to_py(m));
    d["molecules"] = mols;
    py::list bnums;
    for (int b : sp.bond_numbers) bnums.append(b);
    d["bond_numbers"] = bnums;
    py::list bonds;
    for (const auto& [a, b] : sp.bonds) bonds.append(py::make_tuple(a, b));
    d["bonds"] = bonds;
    d["identifier"] = sp.identifier;
    d["idx"] = sp.idx;
    return d;
}

bng::atomizer::Species py_to_species_struct(const py::handle& obj) {
    if (obj.is_none()) return {};
    if (py::isinstance<py::str>(obj)) {
        return bng::atomizer::read_from_string(obj.cast<std::string>());
    }
    bng::atomizer::Species sp;
    py::object mols = py_get(obj, "molecules");
    if (!mols.is_none()) {
        for (auto item : mols) sp.molecules.push_back(py_to_molecule(item));
    }
    py::object bnums = py_get(obj, "bond_numbers");
    if (!bnums.is_none()) {
        for (auto item : bnums) sp.bond_numbers.push_back(py_int_val(item));
    }
    py::object bonds = py_get(obj, "bonds");
    if (!bonds.is_none()) {
        for (auto item : bonds) {
            py::sequence seq = item.cast<py::sequence>();
            if (py::len(seq) >= 2) {
                sp.bonds.emplace_back(py_str_val(seq[0]), py_str_val(seq[1]));
            }
        }
    }
    sp.identifier = py_int_field(obj, "identifier", nullptr, 0);
    sp.idx = py_str_field(obj, "idx");
    return sp;
}

bng::atomizer::Rule py_to_rule_struct(const py::handle& obj) {
    if (py::isinstance<py::str>(obj)) {
        return bng::atomizer::parse_bngl_rule(obj.cast<std::string>());
    }
    bng::atomizer::Rule rule(py_str_field(obj, "label"));
    py::object reacts = py_get(obj, "reactants");
    if (!reacts.is_none()) {
        for (auto r : reacts) rule.add_reactant(py_to_species_struct(r));
    }
    py::object prods = py_get(obj, "products");
    if (!prods.is_none()) {
        for (auto p : prods) rule.add_product(py_to_species_struct(p));
    }
    py::object rates = py_get(obj, "rates");
    if (!rates.is_none()) {
        for (auto rt : rates) rule.add_rate(py_str_val(rt));
    }
    rule.bidirectional = py_bool_field(obj, "bidirectional", nullptr, false);
    py::object acts = py_get(obj, "actions");
    if (!acts.is_none()) {
        for (auto a : acts) {
            rule.actions.emplace_back(
                py_str_field(a, "action"),
                py_str_field(a, "site1"),
                py_str_field(a, "site2"));
        }
    }
    py::object mapping = py_get(obj, "mapping");
    if (!mapping.is_none()) {
        for (auto m : mapping) {
            py::sequence seq = m.cast<py::sequence>();
            if (py::len(seq) >= 2) {
                rule.mapping.emplace_back(py_str_val(seq[0]), py_str_val(seq[1]));
            }
        }
    }
    return rule;
}

py::dict rule_struct_to_py(const bng::atomizer::Rule& r) {
    py::dict d;
    d["label"] = r.label;
    py::list reacts;
    for (const auto& sp : r.reactants) reacts.append(species_struct_to_py(sp));
    d["reactants"] = reacts;
    py::list prods;
    for (const auto& sp : r.products) prods.append(species_struct_to_py(sp));
    d["products"] = prods;
    py::list rates;
    for (const auto& rt : r.rates) rates.append(rt);
    d["rates"] = rates;
    d["bidirectional"] = r.bidirectional;
    py::list acts;
    for (const auto& a : r.actions) {
        py::dict ad;
        ad["action"] = a.action;
        ad["site1"] = a.site1;
        ad["site2"] = a.site2;
        acts.append(ad);
    }
    d["actions"] = acts;
    py::list mapping;
    for (const auto& [a, b] : r.mapping) mapping.append(py::make_tuple(a, b));
    d["mapping"] = mapping;
    return d;
}

bng::atomizer::AnnotationInfo py_to_annotation(const py::handle& obj) {
    bng::atomizer::AnnotationInfo a;
    a.qualifier_type = py_int_field(obj, "qualifier_type", "qualifierType", -1);
    a.biological_qualifier = py_opt_int_field(obj, "biological_qualifier", "biologicalQualifier");
    a.model_qualifier = py_opt_int_field(obj, "model_qualifier", "modelQualifier");
    a.qualifier = py_opt_str_field(obj, "qualifier");
    py::object res = py_get(obj, "resources");
    if (!res.is_none()) {
        for (auto item : res) a.resources.push_back(py_str_val(item));
    }
    return a;
}

bng::atomizer::SBMLSpecies py_to_sbml_species(const py::handle& obj) {
    bng::atomizer::SBMLSpecies s;
    s.id = py_str_field(obj, "id");
    s.name = py_str_field(obj, "name");
    s.compartment = py_str_field(obj, "compartment");
    s.initial_concentration = py_double_field(obj, "initial_concentration", "initialConcentration", 0.0);
    s.initial_amount = py_double_field(obj, "initial_amount", "initialAmount", 0.0);
    s.substance_units = py_str_field(obj, "substance_units", "substanceUnits");
    s.has_only_substance_units = py_bool_field(obj, "has_only_substance_units", "hasOnlySubstanceUnits", false);
    s.boundary_condition = py_bool_field(obj, "boundary_condition", "boundaryCondition", false);
    s.constant = py_bool_field(obj, "constant", nullptr, false);
    s.initial_amount_set = py_opt_bool_field(obj, "initial_amount_set", "initialAmountSet");
    s.initial_concentration_set = py_opt_bool_field(obj, "initial_concentration_set", "initialConcentrationSet");
    s.sbo_term = py_opt_str_field(obj, "sbo_term", "sboTerm");
    s.conversion_factor = py_opt_str_field(obj, "conversion_factor", "conversionFactor");
    s.charge = py_opt_double_field(obj, "charge");
    s.species_type = py_opt_str_field(obj, "species_type", "speciesType");
    s.metaid = py_opt_str_field(obj, "metaid", "metaId");
    s.notes_xml = py_str_field(obj, "notes_xml", "notesXml");
    s.annotation_xml = py_str_field(obj, "annotation_xml", "annotationXml");
    py::object anns = py_get(obj, "annotations");
    if (!anns.is_none()) {
        for (auto a : anns) s.annotations.push_back(py_to_annotation(a));
    }
    return s;
}

bng::atomizer::SBMLParameter py_to_sbml_parameter(const py::handle& obj) {
    bng::atomizer::SBMLParameter p;
    p.id = py_str_field(obj, "id");
    p.name = py_str_field(obj, "name");
    p.value = py_double_field(obj, "value", nullptr, 0.0);
    p.units = py_str_field(obj, "units");
    p.constant = py_bool_field(obj, "constant", nullptr, true);
    p.value_set = py_bool_field(obj, "value_set", "valueSet", false);
    p.scope = py_str_field(obj, "scope", nullptr, "global");
    p.metaid = py_opt_str_field(obj, "metaid", "metaId");
    p.sbo_term = py_opt_str_field(obj, "sbo_term", "sboTerm");
    p.notes_xml = py_str_field(obj, "notes_xml", "notesXml");
    p.annotation_xml = py_str_field(obj, "annotation_xml", "annotationXml");
    return p;
}

bng::atomizer::SBMLCompartment py_to_sbml_compartment(const py::handle& obj) {
    bng::atomizer::SBMLCompartment c;
    c.id = py_str_field(obj, "id");
    c.name = py_str_field(obj, "name");
    c.spatial_dimensions = py_double_field(obj, "spatial_dimensions", "spatialDimensions", 3.0);
    c.size = py_double_field(obj, "size", nullptr, 1.0);
    c.units = py_str_field(obj, "units");
    c.constant = py_bool_field(obj, "constant", nullptr, true);
    c.outside = py_opt_str_field(obj, "outside");
    c.compartment_type = py_opt_str_field(obj, "compartment_type");
    c.is_type = py_bool_field(obj, "is_type", "isType", false);
    c.size_set = py_bool_field(obj, "size_set", "sizeSet", false);
    c.metaid = py_opt_str_field(obj, "metaid", "metaId");
    c.sbo_term = py_opt_str_field(obj, "sbo_term", "sboTerm");
    c.notes_xml = py_str_field(obj, "notes_xml", "notesXml");
    c.annotation_xml = py_str_field(obj, "annotation_xml", "annotationXml");
    return c;
}

bng::atomizer::SBMLSpeciesReference py_to_sbml_species_ref(const py::handle& obj) {
    bng::atomizer::SBMLSpeciesReference sr;
    sr.species = py_str_field(obj, "species");
    sr.stoichiometry = py_double_field(obj, "stoichiometry", nullptr, 1.0);
    sr.constant = py_bool_field(obj, "constant", nullptr, true);
    sr.id = py_opt_str_field(obj, "id");
    sr.stoichiometry_set = py_bool_field(obj, "stoichiometry_set", "stoichiometrySet", false);
    sr.variable_stoichiometry = py_bool_field(obj, "variable_stoichiometry", "variableStoichiometry", false);
    sr.stoichiometry_math = py_str_field(obj, "stoichiometry_math", "stoichiometryMath");
    sr.compartment_reference = py_opt_str_field(obj, "compartment_reference", "compartmentReference");
    py::object maps = py_get(obj, "multi_component_maps", "multiComponentMaps");
    if (!maps.is_none()) {
        for (auto m : maps) {
            bng::atomizer::SBMLMultiComponentMap mm;
            mm.reactant = py_str_field(m, "reactant");
            mm.reactant_component = py_str_field(m, "reactant_component", "reactantComponent");
            mm.product_component = py_str_field(m, "product_component", "productComponent");
            mm.id = py_opt_str_field(m, "id");
            mm.name = py_str_field(m, "name");
            sr.multi_component_maps.push_back(std::move(mm));
        }
    }
    return sr;
}

bng::atomizer::SBMLReaction py_to_sbml_reaction(const py::handle& obj) {
    bng::atomizer::SBMLReaction rxn;
    rxn.id = py_str_field(obj, "id");
    rxn.name = py_str_field(obj, "name");
    rxn.reversible = py_bool_field(obj, "reversible", nullptr, false);
    rxn.fast = py_bool_field(obj, "fast", nullptr, false);
    py::object reacts = py_get(obj, "reactants");
    if (!reacts.is_none()) {
        for (auto r : reacts) rxn.reactants.push_back(py_to_sbml_species_ref(r));
    }
    py::object prods = py_get(obj, "products");
    if (!prods.is_none()) {
        for (auto p : prods) rxn.products.push_back(py_to_sbml_species_ref(p));
    }
    py::object mods = py_get(obj, "modifiers");
    if (!mods.is_none()) {
        for (auto m : mods) {
            if (py::isinstance<py::str>(m)) {
                rxn.modifiers.push_back(m.cast<std::string>());
            } else {
                rxn.modifiers.push_back(py_str_field(m, "species"));
            }
        }
    }
    py::object kl = py_get(obj, "kinetic_law", "kineticLaw");
    if (!kl.is_none()) {
        bng::atomizer::SBMLKineticLaw k;
        k.math = py_str_field(kl, "math");
        k.math_ml = py_str_field(kl, "math_ml", "mathML");
        py::object lps = py_get(kl, "local_parameters", "localParameters");
        if (!lps.is_none()) {
            for (auto lp : lps) k.local_parameters.push_back(py_to_sbml_parameter(lp));
        }
        rxn.kinetic_law = std::move(k);
    }
    rxn.compartment = py_opt_str_field(obj, "compartment");
    rxn.conversion_factor = py_opt_str_field(obj, "conversion_factor", "conversionFactor");
    rxn.multi_intra_species = py_bool_field(obj, "multi_intra_species", "multiIntraSpecies", false);
    rxn.metaid = py_opt_str_field(obj, "metaid", "metaId");
    rxn.sbo_term = py_opt_str_field(obj, "sbo_term", "sboTerm");
    rxn.notes_xml = py_str_field(obj, "notes_xml", "notesXml");
    rxn.annotation_xml = py_str_field(obj, "annotation_xml", "annotationXml");
    return rxn;
}

bng::atomizer::SBMLRule py_to_sbml_rule(const py::handle& obj) {
    bng::atomizer::SBMLRule r;
    r.type = py_str_field(obj, "type");
    r.variable = py_opt_str_field(obj, "variable");
    r.math = py_str_field(obj, "math");
    r.math_from_empty_boolean = py_bool_field(obj, "math_from_empty_boolean", "mathFromEmptyBoolean", false);
    r.metaid = py_opt_str_field(obj, "metaid", "metaId");
    r.sbo_term = py_opt_str_field(obj, "sbo_term", "sboTerm");
    r.notes_xml = py_str_field(obj, "notes_xml", "notesXml");
    r.annotation_xml = py_str_field(obj, "annotation_xml", "annotationXml");
    return r;
}

bng::atomizer::SBMLFunctionDefinition py_to_sbml_fn(const py::handle& obj) {
    bng::atomizer::SBMLFunctionDefinition f;
    f.id = py_str_field(obj, "id");
    f.name = py_str_field(obj, "name");
    f.math = py_str_field(obj, "math");
    py::object args = py_get(obj, "arguments");
    if (!args.is_none()) {
        for (auto a : args) f.arguments.push_back(py_str_val(a));
    }
    f.metaid = py_opt_str_field(obj, "metaid", "metaId");
    f.sbo_term = py_opt_str_field(obj, "sbo_term", "sboTerm");
    f.notes_xml = py_str_field(obj, "notes_xml", "notesXml");
    f.annotation_xml = py_str_field(obj, "annotation_xml", "annotationXml");
    return f;
}

bng::atomizer::SBMLEvent py_to_sbml_event(const py::handle& obj) {
    bng::atomizer::SBMLEvent ev;
    ev.id = py_str_field(obj, "id");
    ev.name = py_str_field(obj, "name");
    ev.trigger = py_str_field(obj, "trigger");
    ev.delay = py_opt_str_field(obj, "delay");
    ev.use_values_from_trigger_time = py_bool_field(obj, "use_values_from_trigger_time", "useValuesFromTriggerTime", true);
    ev.trigger_initial_value = py_opt_bool_field(obj, "trigger_initial_value", "triggerInitialValue");
    ev.trigger_persistent = py_opt_bool_field(obj, "trigger_persistent", "triggerPersistent");
    ev.priority = py_opt_str_field(obj, "priority");
    ev.metaid = py_opt_str_field(obj, "metaid", "metaId");
    ev.sbo_term = py_opt_str_field(obj, "sbo_term", "sboTerm");
    ev.notes_xml = py_str_field(obj, "notes_xml", "notesXml");
    ev.annotation_xml = py_str_field(obj, "annotation_xml", "annotationXml");
    py::object assigns = py_get(obj, "assignments");
    if (!assigns.is_none()) {
        for (auto a : assigns) {
            bng::atomizer::SBMLEventAssignment ea;
            if (py::hasattr(a, "variable")) {
                ea.variable = py_str_field(a, "variable");
                ea.math = py_str_field(a, "math");
            } else if (py::isinstance<py::dict>(a)) {
                ea.variable = py_str_field(a, "variable");
                ea.math = py_str_field(a, "math");
            } else if (py::isinstance<py::sequence>(a)) {
                py::sequence seq = a.cast<py::sequence>();
                if (py::len(seq) > 0) ea.variable = py_str_val(seq[0]);
                if (py::len(seq) > 1) ea.math = py_str_val(seq[1]);
            }
            ev.assignments.push_back(std::move(ea));
        }
    }
    return ev;
}

bng::atomizer::SBMLUnit py_to_sbml_unit(const py::handle& obj) {
    bng::atomizer::SBMLUnit u;
    if (py::isinstance<py::tuple>(obj) || py::isinstance<py::list>(obj)) {
        py::sequence seq = obj.cast<py::sequence>();
        const auto n = py::len(seq);
        if (n > 0) u.kind = py_str_val(seq[0]);
        if (n > 1) {
            double sc = py_double_val(seq[1], 0.0);
            u.scale = std::isfinite(sc) ? static_cast<int>(sc) : 0;
        }
        if (n > 2) {
            double ex = py_double_val(seq[2], 1.0);
            u.exponent = std::isfinite(ex) ? ex : 1.0;
        }
        if (n > 3) {
            double mul = py_double_val(seq[3], 1.0);
            u.multiplier = std::isfinite(mul) ? mul : 1.0;
        }
        return u;
    }
    u.kind = py_str_field(obj, "kind");
    double sc = py_double_field(obj, "scale", nullptr, 0.0);
    u.scale = std::isfinite(sc) ? static_cast<int>(sc) : 0;
    double ex = py_double_field(obj, "exponent", nullptr, 1.0);
    u.exponent = std::isfinite(ex) ? ex : 1.0;
    double mul = py_double_field(obj, "multiplier", nullptr, 1.0);
    u.multiplier = std::isfinite(mul) ? mul : 1.0;
    return u;
}

bng::atomizer::SBMLImportWarning py_to_warning(const py::handle& obj) {
    bng::atomizer::SBMLImportWarning w;
    w.category = py_str_field(obj, "category", nullptr, "import");
    w.message = py_str_field(obj, "message");
    w.count = py_int_field(obj, "count", nullptr, 1);
    w.severity = py_str_field(obj, "severity", nullptr, "info");
    return w;
}

std::string json_dumps_py(const py::object& obj, const py::object& json_dumps) {
    if (obj.is_none()) return {};
    if (py::isinstance<py::str>(obj)) return obj.cast<std::string>();
    return json_dumps(obj).cast<std::string>();
}

bng::atomizer::SBMLModel py_to_sbml_model(const py::handle& obj) {
    bng::atomizer::SBMLModel m;
    if (obj.is_none()) return m;
    py::object json_dumps = py::module_::import("json").attr("dumps");

    m.id = py_str_field(obj, "id");
    m.name = py_str_field(obj, "name");

    py::object comps = py_get(obj, "compartments");
    if (!comps.is_none()) {
        for (auto kv : py::dict(comps)) {
            m.compartments.insert_or_assign(py_str_val(kv.first), py_to_sbml_compartment(kv.second));
        }
    }
    py::object species = py_get(obj, "species");
    if (!species.is_none()) {
        for (auto kv : py::dict(species)) {
            m.species.insert_or_assign(py_str_val(kv.first), py_to_sbml_species(kv.second));
        }
    }
    py::object params = py_get(obj, "parameters");
    if (!params.is_none()) {
        for (auto kv : py::dict(params)) {
            m.parameters.insert_or_assign(py_str_val(kv.first), py_to_sbml_parameter(kv.second));
        }
    }
    py::object rxns = py_get(obj, "reactions");
    if (!rxns.is_none()) {
        for (auto kv : py::dict(rxns)) {
            m.reactions.insert_or_assign(py_str_val(kv.first), py_to_sbml_reaction(kv.second));
        }
    }
    py::object rules = py_get(obj, "rules");
    if (!rules.is_none()) {
        for (auto item : rules) m.rules.push_back(py_to_sbml_rule(item));
    }
    py::object fns = py_get(obj, "function_definitions", "functionDefinitions");
    if (!fns.is_none()) {
        for (auto kv : py::dict(fns)) {
            m.function_definitions.insert_or_assign(py_str_val(kv.first), py_to_sbml_fn(kv.second));
        }
    }
    py::object events = py_get(obj, "events");
    if (!events.is_none()) {
        for (auto item : events) m.events.push_back(py_to_sbml_event(item));
    }
    py::object ias = py_get(obj, "initial_assignments", "initialAssignments");
    if (!ias.is_none()) {
        for (auto item : ias) {
            bng::atomizer::SBMLInitialAssignment ia;
            ia.symbol = py_str_field(item, "symbol");
            ia.math = py_str_field(item, "math");
            ia.metaid = py_opt_str_field(item, "metaid", "metaId");
            ia.sbo_term = py_opt_str_field(item, "sbo_term", "sboTerm");
            ia.notes_xml = py_str_field(item, "notes_xml", "notesXml");
            ia.annotation_xml = py_str_field(item, "annotation_xml", "annotationXml");
            m.initial_assignments.push_back(std::move(ia));
        }
    }
    py::object sbc = py_get(obj, "species_by_compartment", "speciesByCompartment");
    if (!sbc.is_none()) {
        for (auto kv : py::dict(sbc)) {
            std::vector<std::string> lst;
            for (auto item : kv.second) lst.push_back(py_str_val(item));
            m.species_by_compartment.insert_or_assign(py_str_val(kv.first), std::move(lst));
        }
    }
    py::object udefs = py_get(obj, "unit_definitions", "unitDefinitions");
    if (!udefs.is_none()) {
        for (auto kv : py::dict(udefs)) {
            std::vector<bng::atomizer::SBMLUnit> lst;
            for (auto item : kv.second) lst.push_back(py_to_sbml_unit(item));
            m.unit_definitions.insert_or_assign(py_str_val(kv.first), std::move(lst));
        }
    }
    m.level = py_opt_int_field(obj, "level");
    m.version = py_opt_int_field(obj, "version");
    m.substance_units = py_str_field(obj, "substance_units", "substanceUnits");
    m.time_units = py_str_field(obj, "time_units", "timeUnits");
    m.volume_units = py_str_field(obj, "volume_units", "volumeUnits");
    m.area_units = py_str_field(obj, "area_units", "areaUnits");
    m.length_units = py_str_field(obj, "length_units", "lengthUnits");
    m.extent_units = py_str_field(obj, "extent_units", "extentUnits");
    m.conversion_factor = py_opt_str_field(obj, "conversion_factor", "conversionFactor");
    m.constraint_count = py_int_field(obj, "constraint_count", "constraintCount", 0);
    m.metaid = py_opt_str_field(obj, "metaid", "metaId");
    m.sbo_term = py_opt_str_field(obj, "sbo_term", "sboTerm");
    m.notes_xml = py_str_field(obj, "notes_xml", "notesXml");
    m.annotation_xml = py_str_field(obj, "annotation_xml", "annotationXml");
    m.source_metadata_payload = py_str_field(obj, "source_metadata_payload");

    py::object pkg_meta = py_get(obj, "package_metadata", "packageMetadata");
    if (!pkg_meta.is_none() && py::len(pkg_meta) > 0) {
        m.package_metadata_json = json_dumps_py(pkg_meta, json_dumps);
    }
    py::object dpkgs = py_get(obj, "declared_packages", "declaredPackages");
    if (!dpkgs.is_none()) {
        for (auto kv : py::dict(dpkgs)) {
            m.declared_packages.insert_or_assign(py_str_val(kv.first), py_str_val(kv.second));
        }
    }
    py::object preq = py_get(obj, "package_required", "packageRequired");
    if (!preq.is_none()) {
        for (auto kv : py::dict(preq)) {
            m.package_required.insert_or_assign(py_str_val(kv.first), py::bool_(as_obj(kv.second)).cast<bool>());
        }
    }
    py::object pcnt = py_get(obj, "package_counts", "packageCounts");
    if (!pcnt.is_none()) {
        for (auto kv : py::dict(pcnt)) {
            m.package_counts.insert_or_assign(py_str_val(kv.first), py_int_val(kv.second));
        }
    }

    py::object mmt = py_get(obj, "multi_molecule_types", "multiMoleculeTypes");
    if (!mmt.is_none()) {
        for (auto item : mmt) m.multi_molecule_types.push_back(py_str_val(item));
    }
    py::object mcp = py_get(obj, "multi_complex_patterns", "multiComplexPatterns");
    if (!mcp.is_none()) {
        for (auto item : mcp) m.multi_complex_patterns.push_back(py_str_val(item));
    }
    py::object msp = py_get(obj, "multi_seed_patterns", "multiSeedPatterns");
    if (!msp.is_none()) {
        for (auto item : msp) m.multi_seed_patterns.push_back(py_str_val(item));
    }
    py::object mspp = py_get(obj, "multi_species_patterns", "multiSpeciesPatterns");
    if (!mspp.is_none()) {
        for (auto kv : py::dict(mspp)) {
            m.multi_species_patterns.insert_or_assign(py_str_val(kv.first), py_str_val(kv.second));
        }
    }
    py::object mspv = py_get(obj, "multi_species_pattern_variants");
    if (!mspv.is_none()) {
        for (auto kv : py::dict(mspv)) {
            std::vector<std::string> lst;
            for (auto item : kv.second) lst.push_back(py_str_val(item));
            m.multi_species_pattern_variants.insert_or_assign(py_str_val(kv.first), std::move(lst));
        }
    }
    py::object mscp = py_get(obj, "multi_species_component_positions");
    if (!mscp.is_none()) {
        for (auto kv : py::dict(mscp)) {
            std::vector<std::pair<int, int>> lst;
            for (auto item : kv.second) {
                py::sequence seq = item.cast<py::sequence>();
                lst.emplace_back(py_int_val(seq[0]), py_int_val(seq[1]));
            }
            m.multi_species_component_positions.insert_or_assign(py_str_val(kv.first), std::move(lst));
        }
    }
    py::object msvcp = py_get(obj, "multi_species_variant_component_positions");
    if (!msvcp.is_none()) {
        for (auto kv : py::dict(msvcp)) {
            std::vector<std::vector<std::pair<int, int>>> outer;
            for (auto inner_obj : kv.second) {
                std::vector<std::pair<int, int>> inner;
                for (auto item : inner_obj) {
                    py::sequence seq = item.cast<py::sequence>();
                    inner.emplace_back(py_int_val(seq[0]), py_int_val(seq[1]));
                }
                outer.push_back(std::move(inner));
            }
            m.multi_species_variant_component_positions.insert_or_assign(py_str_val(kv.first), std::move(outer));
        }
    }
    py::object msebp = py_get(obj, "multi_species_explicit_binding_positions");
    if (!msebp.is_none()) {
        for (auto kv : py::dict(msebp)) {
            std::vector<std::pair<int, int>> lst;
            for (auto item : kv.second) {
                py::sequence seq = item.cast<py::sequence>();
                lst.emplace_back(py_int_val(seq[0]), py_int_val(seq[1]));
            }
            m.multi_species_explicit_binding_positions.insert_or_assign(py_str_val(kv.first), std::move(lst));
        }
    }
    py::object msafs = py_get(obj, "multi_species_allowed_feature_states");
    if (!msafs.is_none()) {
        for (auto kv : py::dict(msafs)) {
            bng::atomizer::OrderedMap<std::pair<int, std::string>, std::set<std::string>> inner;
            for (auto ikv : as_dict(kv.second)) {
                py::sequence pk = ikv.first.cast<py::sequence>();
                std::set<std::string> vals;
                for (auto v : ikv.second) vals.insert(py_str_val(v));
                inner.insert_or_assign({py_int_val(pk[0]), py_str_val(pk[1])}, std::move(vals));
            }
            m.multi_species_allowed_feature_states.insert_or_assign(py_str_val(kv.first), std::move(inner));
        }
    }
    py::object masi = py_get(obj, "multi_abstract_species_ids");
    if (!masi.is_none()) {
        for (auto item : masi) m.multi_abstract_species_ids.insert(py_str_val(item));
    }
    py::object mtp = py_get(obj, "multi_type_patterns", "multiTypePatterns");
    if (!mtp.is_none()) {
        for (auto kv : py::dict(mtp)) {
            m.multi_type_patterns.insert_or_assign(py_str_val(kv.first), py_str_val(kv.second));
        }
    }
    py::object mca = py_get(obj, "multi_component_aliases", "multiComponentAliases");
    if (!mca.is_none()) {
        for (auto kv : py::dict(mca)) {
            m.multi_component_aliases_json.insert_or_assign(
                py_str_val(kv.first),
                json_dumps_py(py::reinterpret_borrow<py::object>(kv.second), json_dumps));
        }
    }
    py::object mrm = py_get(obj, "multi_reaction_mappings", "multiReactionMappings");
    if (!mrm.is_none()) {
        for (auto kv : py::dict(mrm)) {
            py::object val_obj = py::reinterpret_borrow<py::object>(kv.second);
            if (py::isinstance<py::str>(val_obj)) {
                m.multi_reaction_mappings_json.insert_or_assign(py_str_val(kv.first), val_obj.cast<std::string>());
            } else {
                py::dict prod_dict;
                for (auto pkv : py::dict(val_obj)) {
                    py::list mlist;
                    for (auto item : pkv.second) {
                        py::dict md;
                        md["reactant"] = py_str_field(item, "reactant");
                        md["reactant_component"] = py_str_field(item, "reactant_component", "reactantComponent");
                        md["product_component"] = py_str_field(item, "product_component", "productComponent");
                        py::object mid = py_get(item, "id");
                        md["id"] = mid.is_none() ? py::object(py::none()) : py::object(py::str(mid));
                        md["name"] = py_str_field(item, "name");
                        mlist.append(md);
                    }
                    prod_dict[py::str(pkv.first)] = mlist;
                }
                m.multi_reaction_mappings_json.insert_or_assign(py_str_val(kv.first), json_dumps(prod_dict).cast<std::string>());
            }
        }
    }
    py::object mcr = py_get(obj, "multi_compartment_references", "multiCompartmentReferences");
    if (!mcr.is_none()) {
        for (auto kv : py::dict(mcr)) {
            bng::atomizer::OrderedMap<std::string, std::string> inner;
            for (auto ikv : as_dict(kv.second)) {
                inner.insert_or_assign(py_str_val(ikv.first), py_str_val(ikv.second));
            }
            m.multi_compartment_references.insert_or_assign(py_str_val(kv.first), std::move(inner));
        }
    }
    py::object mbsp = py_get(obj, "multi_binding_site_placements", "multiBindingSitePlacements");
    if (!mbsp.is_none()) {
        for (auto kv : py::dict(mbsp)) {
            bng::atomizer::OrderedMap<std::string, std::string> inner;
            for (auto ikv : as_dict(kv.second)) {
                inner.insert_or_assign(py_str_val(ikv.first), py_str_val(ikv.second));
            }
            m.multi_binding_site_placements.insert_or_assign(py_str_val(kv.first), std::move(inner));
        }
    }
    py::object mnv = py_get(obj, "multi_numeric_values", "multiNumericValues");
    if (!mnv.is_none()) {
        for (auto kv : py::dict(mnv)) {
            m.multi_numeric_values.insert_or_assign(py_str_val(kv.first), py_str_val(kv.second));
        }
    }
    py::object msro = py_get(obj, "multi_species_ref_observables");
    if (!msro.is_none()) {
        for (auto kv : py::dict(msro)) {
            py::sequence kseq = kv.first.cast<py::sequence>();
            py::sequence vseq = kv.second.cast<py::sequence>();
            m.multi_species_ref_observables.insert_or_assign(
                std::make_pair(py_str_val(kseq[0]), py_str_val(kseq[1])),
                std::make_pair(py_str_val(vseq[0]), py_str_val(vseq[1])));
        }
    }
    py::object mfcs = py_get(obj, "multi_feature_count_specs");
    if (!mfcs.is_none()) {
        for (auto kv : py::dict(mfcs)) {
            py::sequence kseq = kv.first.cast<py::sequence>();
            std::string k0 = py_str_val(kseq[0]);
            std::string k1 = py_str_val(kseq[1]);
            py::object val_obj = py::reinterpret_borrow<py::object>(kv.second);
            m.multi_feature_count_specs_json.insert_or_assign(
                {std::move(k0), std::move(k1)},
                json_dumps_py(val_obj, json_dumps));
        }
    }
    py::object mal = py_get(obj, "multi_anchor_links");
    if (!mal.is_none()) {
        for (auto kv : py::dict(mal)) {
            std::vector<std::string> lst;
            for (auto item : kv.second) lst.push_back(py_str_val(item));
            m.multi_anchor_links.insert_or_assign(py_str_val(kv.first), std::move(lst));
        }
    }
    m.multi_executable = py_bool_field(obj, "multi_executable", "multiExecutable", false);
    py::object rrf = py_get(obj, "reaction_rate_functions");
    if (!rrf.is_none()) {
        for (auto kv : py::dict(rrf)) {
            m.reaction_rate_functions.insert_or_assign(py_str_val(kv.first), py_str_val(kv.second));
        }
    }
    py::object iw = py_get(obj, "import_warnings", "importWarnings");
    if (!iw.is_none()) {
        for (auto item : iw) m.import_warnings.push_back(py_to_warning(item));
    }
    py::object east = py_get(obj, "event_affine_source_trajectory");
    if (!east.is_none()) {
        for (auto kv : py::dict(east)) {
            py::sequence seq = kv.second.cast<py::sequence>();
            if (py::len(seq) >= 2) {
                m.event_affine_source_trajectory.insert_or_assign(
                    py_str_val(kv.first),
                    std::make_pair(py_double_val(seq[0]), py_double_val(seq[1])));
            }
        }
    }
    return m;
}

bng::atomizer::CoreSCT py_to_core_sct(const py::handle& obj) {
    bng::atomizer::CoreSCT sct;
    if (obj.is_none()) return sct;
    py::object entries = py_get(obj, "entries");
    if (!entries.is_none()) {
        for (auto kv : py::dict(entries)) {
            std::string sp_id = py_str_val(kv.first);
            py::handle e = kv.second;
            bng::atomizer::CoreSCTEntry entry;
            entry.structure = py_to_species_struct(py_get(e, "structure"));
            py::object comps = py_get(e, "components");
            if (!comps.is_none()) {
                for (auto c : comps) entry.components.push_back(py_str_val(c));
            }
            entry.sbml_id = py_str_field(e, "sbml_id", "sbmlId", sp_id);
            entry.is_elemental = py_bool_field(e, "is_elemental", "isElemental", true);
            py::object mods = py_get(e, "modifications");
            if (!mods.is_none()) {
                for (auto mkv : py::dict(mods)) {
                    entry.modifications.insert_or_assign(py_str_val(mkv.first), py_str_val(mkv.second));
                }
            }
            entry.weight = py_int_field(e, "weight", nullptr, 0);
            py::object bonds = py_get(e, "bonds");
            if (!bonds.is_none()) {
                for (auto b : bonds) {
                    py::sequence seq = b.cast<py::sequence>();
                    if (py::len(seq) >= 2) {
                        entry.bonds.emplace_back(py_str_val(seq[0]), py_str_val(seq[1]));
                    }
                }
            }
            py::object inf = py_get(e, "inference");
            if (!inf.is_none()) {
                bng::atomizer::StructuralInference si;
                si.species_id = py_str_field(inf, "species_id", "speciesId", sp_id);
                si.name = py_str_field(inf, "name");
                py::object mols = py_get(inf, "molecules");
                if (!mols.is_none()) {
                    for (auto m : mols) si.molecules.push_back(py_str_val(m));
                }
                py::object sites = py_get(inf, "sites");
                if (!sites.is_none()) {
                    for (auto st : sites) si.sites.push_back(py_str_val(st));
                }
                py::object ibonds = py_get(inf, "bonds");
                if (!ibonds.is_none()) {
                    for (auto b : ibonds) {
                        py::sequence seq = b.cast<py::sequence>();
                        if (py::len(seq) >= 2) si.bonds.emplace_back(py_str_val(seq[0]), py_str_val(seq[1]));
                    }
                }
                py::object states = py_get(inf, "states");
                if (!states.is_none()) {
                    for (auto skv : py::dict(states)) {
                        si.states.insert_or_assign(py_str_val(skv.first), py_str_val(skv.second));
                    }
                }
                si.confidence = py_str_field(inf, "confidence", nullptr, "elemental");
                si.reason = py_str_field(inf, "reason");
                si.is_elemental = py_bool_field(inf, "is_elemental", "isElemental", true);
                py::object alts = py_get(inf, "alternatives");
                if (!alts.is_none()) {
                    py::object json_dumps = py::module_::import("json").attr("dumps");
                    for (auto alt : alts) {
                        bng::atomizer::StructuralInferenceAlternative sa;
                        sa.reaction_id = py_str_field(alt, "reaction_id");
                        sa.partner = py_str_field(alt, "partner");
                        sa.classification = py_str_field(alt, "classification");
                        sa.reason = py_str_field(alt, "reason");
                        sa.pattern = py_str_field(alt, "pattern");
                        sa.score = py_double_field(alt, "score", nullptr, 0.0);
                        sa.raw_json = json_dumps(alt).cast<std::string>();
                        si.alternatives.push_back(std::move(sa));
                    }
                }
                entry.inference = std::move(si);
            }
            sct.entries.insert_or_assign(std::move(sp_id), std::move(entry));
        }
    }
    py::object deps = py_get(obj, "dependencies");
    if (!deps.is_none()) {
        for (auto kv : py::dict(deps)) {
            std::set<std::string> s;
            for (auto item : kv.second) s.insert(py_str_val(item));
            sct.dependencies.insert_or_assign(py_str_val(kv.first), std::move(s));
        }
    }
    py::object rdeps = py_get(obj, "reverse_dependencies", "reverseDependencies");
    if (!rdeps.is_none()) {
        for (auto kv : py::dict(rdeps)) {
            std::set<std::string> s;
            for (auto item : kv.second) s.insert(py_str_val(item));
            sct.reverse_dependencies.insert_or_assign(py_str_val(kv.first), std::move(s));
        }
    }
    py::object sorted_sp = py_get(obj, "sorted_species", "sortedSpecies");
    if (!sorted_sp.is_none()) {
        for (auto item : sorted_sp) sct.sorted_species.push_back(py_str_val(item));
    }
    py::object weights = py_get(obj, "weights");
    if (!weights.is_none()) {
        for (auto item : weights) {
            py::sequence seq = item.cast<py::sequence>();
            if (py::len(seq) >= 2) {
                sct.weights.emplace_back(py_str_val(seq[0]), py_int_val(seq[1]));
            }
        }
    }
    py::object infs = py_get(obj, "inferences");
    if (!infs.is_none()) {
        for (auto kv : py::dict(infs)) {
            std::string sp_id = py_str_val(kv.first);
            auto it = sct.entries.find(sp_id);
            if (it != sct.entries.end() && it->second.inference.has_value()) {
                sct.inferences.insert_or_assign(sp_id, *it->second.inference);
            } else {
                py::handle inf = kv.second;
                bng::atomizer::StructuralInference si;
                si.species_id = py_str_field(inf, "species_id", "speciesId", sp_id);
                si.name = py_str_field(inf, "name");
                py::object mols = py_get(inf, "molecules");
                if (!mols.is_none()) for (auto m : mols) si.molecules.push_back(py_str_val(m));
                py::object sites = py_get(inf, "sites");
                if (!sites.is_none()) for (auto st : sites) si.sites.push_back(py_str_val(st));
                py::object ibonds = py_get(inf, "bonds");
                if (!ibonds.is_none()) {
                    for (auto b : ibonds) {
                        py::sequence seq = b.cast<py::sequence>();
                        if (py::len(seq) >= 2) si.bonds.emplace_back(py_str_val(seq[0]), py_str_val(seq[1]));
                    }
                }
                py::object states = py_get(inf, "states");
                if (!states.is_none()) {
                    for (auto skv : py::dict(states)) {
                        si.states.insert_or_assign(py_str_val(skv.first), py_str_val(skv.second));
                    }
                }
                si.confidence = py_str_field(inf, "confidence", nullptr, "elemental");
                si.reason = py_str_field(inf, "reason");
                si.is_elemental = py_bool_field(inf, "is_elemental", "isElemental", true);
                py::object alts = py_get(inf, "alternatives");
                if (!alts.is_none()) {
                    py::object json_dumps = py::module_::import("json").attr("dumps");
                    for (auto alt : alts) {
                        bng::atomizer::StructuralInferenceAlternative sa;
                        sa.reaction_id = py_str_field(alt, "reaction_id");
                        sa.partner = py_str_field(alt, "partner");
                        sa.classification = py_str_field(alt, "classification");
                        sa.reason = py_str_field(alt, "reason");
                        sa.pattern = py_str_field(alt, "pattern");
                        sa.score = py_double_field(alt, "score", nullptr, 0.0);
                        sa.raw_json = json_dumps(alt).cast<std::string>();
                        si.alternatives.push_back(std::move(sa));
                    }
                }
                sct.inferences.insert_or_assign(sp_id, std::move(si));
            }
        }
    }
    return sct;
}

py::dict core_sct_to_py(const bng::atomizer::CoreSCT& sct, const py::object& json_loads) {
    py::dict d;
    py::dict entries;
    for (const auto& [sp_id, e] : sct.entries) {
        py::dict ed;
        ed["structure"] = species_struct_to_py(e.structure);
        py::list comps;
        for (const auto& c : e.components) comps.append(c);
        ed["components"] = comps;
        ed["sbml_id"] = e.sbml_id;
        ed["is_elemental"] = e.is_elemental;
        py::dict mods;
        for (const auto& [mk, mv] : e.modifications) mods[py::str(mk)] = mv;
        ed["modifications"] = mods;
        ed["weight"] = e.weight;
        py::list bonds;
        for (const auto& [a, b] : e.bonds) bonds.append(py::make_tuple(a, b));
        ed["bonds"] = bonds;
        if (e.inference.has_value()) {
            ed["inference"] = structural_inference_to_py(*e.inference, json_loads);
        } else {
            ed["inference"] = py::none();
        }
        entries[py::str(sp_id)] = ed;
    }
    d["entries"] = entries;
    py::dict deps;
    for (const auto& [k, sv] : sct.dependencies) {
        py::list lst;
        for (const auto& v : sv) lst.append(v);
        deps[py::str(k)] = lst;
    }
    d["dependencies"] = deps;
    py::dict rdeps;
    for (const auto& [k, sv] : sct.reverse_dependencies) {
        py::list lst;
        for (const auto& v : sv) lst.append(v);
        rdeps[py::str(k)] = lst;
    }
    d["reverse_dependencies"] = rdeps;
    py::list sorted_sp;
    for (const auto& s : sct.sorted_species) sorted_sp.append(s);
    d["sorted_species"] = sorted_sp;
    py::list weights;
    for (const auto& [k, w] : sct.weights) weights.append(py::make_tuple(k, w));
    d["weights"] = weights;
    py::dict infs;
    for (const auto& [k, inf] : sct.inferences) {
        infs[py::str(k)] = structural_inference_to_py(inf, json_loads);
    }
    d["inferences"] = infs;
    return d;
}

std::vector<bng::atomizer::CoreSeedSpeciesEntry> py_to_core_seeds(const py::object& obj) {
    std::vector<bng::atomizer::CoreSeedSpeciesEntry> out;
    if (obj.is_none()) return out;
    for (auto item : obj) {
        bng::atomizer::CoreSeedSpeciesEntry e;
        e.species = py_to_species_struct(py_get(item, "species"));
        e.concentration = py_str_field(item, "concentration");
        e.compartment = py_str_field(item, "compartment");
        e.sbml_id = py_str_field(item, "sbml_id", "sbmlId");
        out.push_back(std::move(e));
    }
    return out;
}

py::list core_seeds_to_py(const std::vector<bng::atomizer::CoreSeedSpeciesEntry>& seeds) {
    py::list out;
    for (const auto& s : seeds) {
        py::dict d;
        d["species"] = species_struct_to_py(s.species);
        d["concentration"] = s.concentration;
        d["compartment"] = s.compartment;
        d["sbml_id"] = s.sbml_id;
        out.append(d);
    }
    return out;
}

const bng::atomizer::WriterHooks& shared_writer_hooks() {
    static const bng::atomizer::WriterHooks hooks = []() {
        bng::atomizer::WriterHooks h = bng::atomizer::make_events_writer_hooks();
        bng::atomizer::attach_multi_writer_hooks(h);
        return h;
    }();
    return hooks;
}

bng::atomizer::NamingConventions parse_naming_pattern_config_py(const py::object& obj) {
    if (obj.is_none()) {
        return bng::atomizer::default_naming_conventions();
    }
    if (py::hasattr(obj, "patterns") || (py::isinstance<py::dict>(obj) && as_dict(obj).contains("patterns"))) {
        bng::atomizer::NamingConventions nc;
        py::object ml = py_get(obj, "modification_list", "modificationList");
        if (!ml.is_none()) for (auto item : ml) nc.modification_list.push_back(py_str_val(item));
        py::object rs = py_get(obj, "reaction_site", "reactionSite");
        if (!rs.is_none()) for (auto item : rs) nc.reaction_site.push_back(py_str_val(item));
        py::object rst = py_get(obj, "reaction_state", "reactionState");
        if (!rst.is_none()) for (auto item : rst) nc.reaction_state.push_back(py_str_val(item));
        py::object defs = py_get(obj, "definitions");
        if (!defs.is_none()) {
            for (auto item : defs) {
                std::map<std::string, int> entry;
                for (auto kv : as_dict(item)) entry[py_str_val(kv.first)] = py_int_val(kv.second);
                nc.definitions.push_back(std::move(entry));
            }
        }
        py::object raw_patterns = py_get(obj, "patterns");
        if (!raw_patterns.is_none()) {
            if (py::isinstance<py::dict>(raw_patterns)) {
                for (auto kv : py::dict(raw_patterns)) {
                    std::vector<std::string> key;
                    for (auto tok : kv.first) key.push_back(py_str_val(tok));
                    nc.patterns.emplace_back(std::move(key), py_str_val(kv.second));
                }
            } else {
                for (auto item : raw_patterns) {
                    py::sequence pair = item.cast<py::sequence>();
                    std::vector<std::string> key;
                    for (auto tok : pair[0]) key.push_back(py_str_val(tok));
                    nc.patterns.emplace_back(std::move(key), py_str_val(pair[1]));
                }
            }
        }
        return nc;
    }
    if (py::isinstance<py::dict>(obj)) {
        bng::atomizer::NamingConventions nc;
        for (auto kv : as_dict(obj)) {
            std::vector<std::string> key;
            for (auto tok : kv.first) key.push_back(py_str_val(tok));
            nc.patterns.emplace_back(std::move(key), py_str_val(kv.second));
        }
        return nc;
    }
    return bng::atomizer::default_naming_conventions();
}

// ---------------------------------------------------------------------------
// Direct C++ bindings for collapsed Python modules
// ---------------------------------------------------------------------------

std::string py_standardize_name(const std::string& value) {
    return bng::atomizer::standardize_name(value);
}

py::dict py_convert_bng_xml_to_bngl_with_diagnostics(const std::string& xml) {
    bng::atomizer::BngXmlConversionResult res;
    try {
        py::gil_scoped_release release;
        res = bng::atomizer::convert_bng_xml_to_bngl_with_diagnostics(xml);
    } catch (const std::invalid_argument& e) {
        throw py::value_error(e.what());
    } catch (const std::runtime_error& e) {
        throw py::value_error(e.what());
    }
    py::dict d;
    d["bngl"] = res.bngl;
    py::list msgs;
    for (const auto& msg : res.messages) {
        py::dict md;
        md["level"] = msg.level;
        md["code"] = msg.code;
        md["message"] = msg.message;
        msgs.append(md);
    }
    d["messages"] = msgs;
    return d;
}

py::dict py_read_from_string_with_diagnostics(const std::string& pattern_str) {
    auto [sp, unparsed] = bng::atomizer::read_from_string_with_diagnostics(pattern_str);
    py::dict d;
    d["species"] = species_struct_to_py(sp);
    py::list u;
    for (const auto& item : unparsed) u.append(item);
    d["unparsed"] = u;
    return d;
}

// --- parser helpers ---
py::dict py_flatten_comp_package(const std::string& sbml_xml,
                                 const std::optional<std::string>& source_path) {
    bng::atomizer::CompFlattenResult res;
    {
        py::gil_scoped_release release;
        res = bng::atomizer::flatten_comp_package(sbml_xml, source_path);
    }
    py::dict d;
    d["sbml_xml"] = res.sbml_xml;
    d["error"] = opt_str_to_py(res.error);
    d["had_comp_constructs"] = res.had_comp_constructs;
    py::list cw;
    for (const auto& w : res.checksum_warnings) cw.append(warning_to_py(w));
    d["checksum_warnings"] = cw;
    return d;
}

std::string py_mathml_to_formula_xml(const std::string& mathml_xml, bool parenthesize) {
    bng::atomizer::XmlDocument doc;
    std::string err;
    if (!doc.parse(mathml_xml, err) || doc.root() == nullptr) {
        throw py::value_error(err.empty() ? "Invalid MathML XML" : err);
    }
    return bng::atomizer::mathml_to_formula(doc.root(), parenthesize);
}

py::object py_evaluate_static_arithmetic(
    const std::string& expression,
    const py::object& symbols_obj,
    const py::object& functions_obj,
    const std::vector<std::string>& function_stack) {
    std::unordered_map<std::string, double> symbols;
    if (!symbols_obj.is_none()) {
        for (auto kv : py::dict(symbols_obj)) {
            symbols[py_str_val(kv.first)] = py_double_val(kv.second);
        }
    }
    bng::atomizer::OrderedMap<std::string, bng::atomizer::SBMLFunctionDefinition> fns;
    const bng::atomizer::OrderedMap<std::string, bng::atomizer::SBMLFunctionDefinition>* fns_ptr = nullptr;
    if (!functions_obj.is_none()) {
        for (auto kv : py::dict(functions_obj)) {
            fns.insert_or_assign(py_str_val(kv.first), py_to_sbml_fn(kv.second));
        }
        fns_ptr = &fns;
    }
    std::optional<double> res;
    {
        py::gil_scoped_release release;
        res = bng::atomizer::evaluate_static_arithmetic(expression, symbols, fns_ptr, function_stack);
    }
    return opt_double_to_py(res);
}

// --- math_builtins helpers ---
std::string py_math_builtin_formula(const std::string& name, const std::vector<std::string>& args) {
    return bng::atomizer::math_builtin_formula(name, args);
}
std::string py_lower_math_builtin(const std::string& name, const std::vector<std::string>& args) {
    return bng::atomizer::lower_math_builtin(name, args);
}
py::object py_evaluate_math_builtin(const std::string& name, const std::vector<double>& values) {
    return opt_double_to_py(bng::atomizer::evaluate_math_builtin(name, values));
}
double py_evaluate_real_root(double degree, double radicand) {
    return bng::atomizer::evaluate_real_root(degree, radicand);
}
std::string py_format_number(double value) {
    return bng::atomizer::format_number(value);
}
std::string py_convert_math_function(const std::string& math_string) {
    return bng::atomizer::convert_math_function(math_string);
}

// --- annotation helpers ---
py::tuple py_parse_resource_uri(const std::string& uri) {
    auto [db, ident] = bng::atomizer::parse_resource_uri(uri);
    return py::make_tuple(db, ident);
}
py::list py_extract_uniprot_ids(const std::vector<std::string>& resources) {
    py::list out;
    for (const auto& x : bng::atomizer::extract_uniprot_ids(resources)) out.append(x);
    return out;
}
py::list py_extract_go_terms(const std::vector<std::string>& resources) {
    py::list out;
    for (const auto& x : bng::atomizer::extract_go_terms(resources)) out.append(x);
    return out;
}
py::dict parsed_ann_to_py(const bng::atomizer::ParsedAnnotation& pa) {
    py::dict d;
    d["species_id"] = pa.species_id;
    d["species_name"] = pa.species_name;
    d["qualifier_type"] = pa.qualifier_type;
    d["qualifier"] = pa.qualifier;
    py::list res;
    for (const auto& r : pa.resources) res.append(r);
    d["resources"] = res;
    d["database"] = pa.database;
    d["identifier"] = pa.identifier;
    return d;
}
bng::atomizer::ParsedAnnotation py_to_parsed_ann(const py::handle& obj) {
    bng::atomizer::ParsedAnnotation pa;
    pa.species_id = py_str_field(obj, "species_id");
    pa.species_name = py_str_field(obj, "species_name");
    pa.qualifier_type = py_str_field(obj, "qualifier_type");
    pa.qualifier = py_str_field(obj, "qualifier");
    py::object res = py_get(obj, "resources");
    if (!res.is_none()) for (auto r : res) pa.resources.push_back(py_str_val(r));
    pa.database = py_str_field(obj, "database");
    pa.identifier = py_str_field(obj, "identifier");
    return pa;
}
py::list py_parse_species_annotations(const py::object& sp_obj) {
    auto items = bng::atomizer::parse_species_annotations(py_to_sbml_species(sp_obj));
    py::list out;
    for (const auto& pa : items) out.append(parsed_ann_to_py(pa));
    return out;
}
py::dict ann_map_to_py(const bng::atomizer::OrderedMap<std::string, std::vector<bng::atomizer::ParsedAnnotation>>& m) {
    py::dict out;
    for (const auto& [k, lst] : m) {
        py::list items;
        for (const auto& pa : lst) items.append(parsed_ann_to_py(pa));
        out[py::str(k)] = items;
    }
    return out;
}
bng::atomizer::OrderedMap<std::string, std::vector<bng::atomizer::ParsedAnnotation>> py_to_ann_map(const py::object& obj) {
    bng::atomizer::OrderedMap<std::string, std::vector<bng::atomizer::ParsedAnnotation>> out;
    for (auto kv : py::dict(obj)) {
        std::vector<bng::atomizer::ParsedAnnotation> lst;
        for (auto item : kv.second) lst.push_back(py_to_parsed_ann(item));
        out.insert_or_assign(py_str_val(kv.first), std::move(lst));
    }
    return out;
}
py::dict py_get_all_annotations(const py::object& model_obj) {
    return ann_map_to_py(bng::atomizer::get_all_annotations(py_to_sbml_model(model_obj)));
}
py::dict py_get_annotations_by_database(const py::object& model_obj, const std::string& db) {
    return ann_map_to_py(bng::atomizer::get_annotations_by_database(py_to_sbml_model(model_obj), db));
}
py::dict py_get_annotations_by_qualifier(const py::object& model_obj, const std::string& qtype, const std::optional<std::string>& q) {
    std::optional<std::string_view> qv;
    if (q.has_value()) qv = *q;
    return ann_map_to_py(bng::atomizer::get_annotations_by_qualifier(py_to_sbml_model(model_obj), qtype, qv));
}
py::list py_get_annotations_by_qualifier_resources(const py::object& anns_obj, int qualifier, bool is_biological) {
    std::vector<bng::atomizer::AnnotationInfo> anns;
    for (auto item : anns_obj) anns.push_back(py_to_annotation(item));
    py::list out;
    for (const auto& r : bng::atomizer::get_annotations_by_qualifier_resources(anns, qualifier, is_biological)) out.append(r);
    return out;
}
py::dict py_find_equivalent_species(const py::object& model_obj) {
    auto res = bng::atomizer::find_equivalent_species(py_to_sbml_model(model_obj));
    py::dict out;
    for (const auto& [k, lst] : res) {
        py::list items;
        for (const auto& x : lst) items.append(x);
        out[py::str(k)] = items;
    }
    return out;
}
py::dict py_get_canonical_species(const py::object& eq_obj, const py::object& model_obj) {
    bng::atomizer::OrderedMap<std::string, std::vector<std::string>> eq_map;
    for (auto kv : py::dict(eq_obj)) {
        std::vector<std::string> lst;
        for (auto item : kv.second) lst.push_back(py_str_val(item));
        eq_map.insert_or_assign(py_str_val(kv.first), std::move(lst));
    }
    auto res = bng::atomizer::get_canonical_species(eq_map, py_to_sbml_model(model_obj));
    py::dict out;
    for (const auto& [k, v] : res) out[py::str(k)] = v;
    return out;
}
py::dict py_build_rdf_database(const py::object& model_obj, const py::object& filter_obj) {
    std::vector<std::string> filters;
    if (!filter_obj.is_none()) for (auto item : filter_obj) filters.push_back(py_str_val(item));
    auto res = bng::atomizer::build_rdf_database(py_to_sbml_model(model_obj), filters);
    py::dict out;
    for (const auto& [k, lst] : res) {
        py::list items;
        for (const auto& x : lst) items.append(x);
        out[py::str(k)] = items;
    }
    return out;
}
py::list py_get_equivalence(const std::string& species_id, const py::object& rdf_obj) {
    bng::atomizer::OrderedMap<std::string, std::vector<std::string>> rdf;
    for (auto kv : py::dict(rdf_obj)) {
        std::vector<std::string> lst;
        for (auto item : kv.second) lst.push_back(py_str_val(item));
        rdf.insert_or_assign(py_str_val(kv.first), std::move(lst));
    }
    py::list out;
    for (const auto& x : bng::atomizer::get_equivalence(species_id, rdf)) out.append(x);
    return out;
}
py::dict py_compute_annotation_stats(const py::object& model_obj) {
    auto st = bng::atomizer::compute_annotation_stats(py_to_sbml_model(model_obj));
    py::dict d;
    d["total_species"] = st.total_species;
    d["annotated_species"] = st.annotated_species;
    d["annotation_count"] = st.annotation_count;
    py::dict db;
    for (const auto& [k, v] : st.database_distribution) db[py::str(k)] = v;
    d["database_distribution"] = db;
    py::dict qd;
    for (const auto& [k, v] : st.qualifier_distribution) qd[py::str(k)] = v;
    d["qualifier_distribution"] = qd;
    d["coverage_percent"] = st.coverage_percent;
    return d;
}
py::dict py_extract_uniprot_accessions(const py::object& model_obj) {
    auto res = bng::atomizer::extract_uniprot_accessions(py_to_sbml_model(model_obj));
    py::dict out;
    for (const auto& [k, lst] : res) {
        py::list items;
        for (const auto& x : lst) items.append(x);
        out[py::str(k)] = items;
    }
    return out;
}
std::string py_annotations_to_yaml(const py::object& model_obj, const py::object& ann_map_obj) {
    return bng::atomizer::annotations_to_yaml(py_to_sbml_model(model_obj), py_to_ann_map(ann_map_obj));
}
std::string py_annotations_to_json(const py::object& model_obj, const py::object& ann_map_obj) {
    return bng::atomizer::annotations_to_json(py_to_sbml_model(model_obj), py_to_ann_map(ann_map_obj));
}

// --- metadata helpers ---
py::dict py_extract_package_metadata_xml(const std::string& sbml_xml) {
    bng::atomizer::XmlDocument doc;
    std::string err;
    if (!doc.parse(sbml_xml, err) || doc.root() == nullptr) {
        return py::dict();
    }
    auto dpkgs = bng::atomizer::declared_package_uris(sbml_xml);
    std::string raw = bng::atomizer::extract_package_metadata_json(doc.root(), dpkgs);
    py::object json_loads = py::module_::import("json").attr("loads");
    return parse_json_or_empty_dict(raw, json_loads);
}
py::dict py_recover_package_metadata_from_payload(const std::string& payload_text) {
    std::string raw = bng::atomizer::recover_package_metadata_from_payload(payload_text);
    py::object json_loads = py::module_::import("json").attr("loads");
    return parse_json_or_empty_dict(raw, json_loads);
}
std::string py_attach_preserved_package_metadata(const std::string& sbml_xml, const std::string& source_metadata_json) {
    py::gil_scoped_release release;
    return bng::atomizer::attach_preserved_package_metadata(sbml_xml, source_metadata_json);
}
py::dict py_source_metadata_summary(const py::object& model_obj) {
    auto m = py_to_sbml_model(model_obj);
    std::string raw = bng::atomizer::source_metadata_summary_json(m);
    py::object json_loads = py::module_::import("json").attr("loads");
    return parse_json_or_empty_dict(raw, json_loads);
}
py::dict py_metadata_payload(const py::object& model_obj) {
    auto m = py_to_sbml_model(model_obj);
    std::string raw = bng::atomizer::metadata_payload_json(m);
    py::object json_loads = py::module_::import("json").attr("loads");
    return parse_json_or_empty_dict(raw, json_loads);
}
std::string py_source_metadata_payload(const py::object& model_obj) {
    auto m = py_to_sbml_model(model_obj);
    py::gil_scoped_release release;
    return bng::atomizer::source_metadata_payload(m);
}

// --- units helpers ---
double py_unit_conversion_factor(const py::object& terms_obj) {
    std::vector<bng::atomizer::SBMLUnit> terms;
    for (auto item : terms_obj) terms.push_back(py_to_sbml_unit(item));
    return bng::atomizer::unit_conversion_factor(terms);
}
py::object py_decimal_conversion_factor_str(const py::object& terms_obj) {
    std::vector<bng::atomizer::SBMLUnit> terms;
    for (auto item : terms_obj) terms.push_back(py_to_sbml_unit(item));
    auto res = bng::atomizer::decimal_conversion_factor(terms);
    if (!res.has_value()) return py::none();
    return py::str(res->to_string());
}
double py_resolve_unit_factor(const std::string& unit_id, const py::object& model_obj) {
    auto m = py_to_sbml_model(model_obj);
    return bng::atomizer::resolve_unit_factor(unit_id, m);
}
py::object py_resolve_decimal_unit_factor_str(const std::string& unit_id, const py::object& model_obj) {
    auto m = py_to_sbml_model(model_obj);
    auto res = bng::atomizer::resolve_decimal_unit_factor(unit_id, m);
    if (!res.has_value()) return py::none();
    return py::str(res->to_string());
}
double py_scaled_value_str(double value, const std::optional<std::string>& factor_str, double fallback) {
    std::optional<bng::atomizer::Decimal60> dec;
    if (factor_str.has_value()) {
        dec = bng::atomizer::Decimal60::from_string(*factor_str);
    }
    return bng::atomizer::scaled_value(value, dec, fallback);
}
py::dict py_apply_unit_scaling(const py::object& model_obj) {
    auto m = py_to_sbml_model(model_obj);
    std::vector<bng::atomizer::SBMLImportWarning> warnings;
    try {
        py::gil_scoped_release release;
        warnings = bng::atomizer::apply_unit_scaling(m);
    } catch (const std::invalid_argument& e) {
        throw py::value_error(e.what());
    } catch (const std::runtime_error& e) {
        throw py::value_error(e.what());
    }
    py::dict res;
    py::list wlist;
    for (const auto& w : warnings) wlist.append(warning_to_py(w));
    res["warnings"] = wlist;
    res["model"] = sbml_model_to_py(m);
    return res;
}

// --- arrays helpers ---
bool py_has_arrays_constructs(const std::string& sbml_xml) {
    py::gil_scoped_release release;
    return bng::atomizer::has_arrays_constructs(sbml_xml);
}
py::dict py_flatten_arrays_sbml(const std::string& sbml_xml) {
    std::vector<bng::atomizer::SBMLImportWarning> warnings;
    std::string out;
    try {
        py::gil_scoped_release release;
        out = bng::atomizer::flatten_arrays_sbml(sbml_xml, &warnings);
    } catch (const bng::atomizer::ArraysFlatteningError& e) {
        throw py::value_error(e.what());
    } catch (const std::runtime_error& e) {
        throw py::value_error(e.what());
    }
    py::dict d;
    d["sbml_xml"] = out;
    py::list wlist;
    for (const auto& w : warnings) wlist.append(warning_to_py(w));
    d["warnings"] = wlist;
    return d;
}
py::dict py_flatten_arrays_package(const std::string& sbml_xml) {
    bng::atomizer::ArraysFlattenResult res;
    {
        py::gil_scoped_release release;
        res = bng::atomizer::flatten_arrays_package(sbml_xml);
    }
    py::dict d;
    d["sbml_xml"] = res.sbml_xml;
    py::list wlist;
    for (const auto& w : res.warnings) wlist.append(warning_to_py(w));
    d["warnings"] = wlist;
    d["flattened_any"] = res.flattened_any;
    d["error"] = opt_str_to_py(res.error);
    return d;
}

// --- multi helpers ---
bool py_has_multi_constructs(const std::string& sbml_xml) {
    py::gil_scoped_release release;
    return bng::atomizer::has_multi_constructs(sbml_xml);
}
py::dict py_parse_multi_package(const std::string& sbml_xml) {
    bng::atomizer::MultiParseResult res;
    {
        py::gil_scoped_release release;
        bng::atomizer::XmlDocument doc;
        std::string err;
        if (!sbml_xml.empty() && doc.parse(sbml_xml, err) && doc.root() != nullptr) {
            res = bng::atomizer::parse_multi_package(doc.root(), sbml_xml);
        } else {
            res = bng::atomizer::parse_multi_package(sbml_xml);
        }
    }
    py::object json_loads = py::module_::import("json").attr("loads");
    py::dict d;
    d["present"] = res.present;
    d["deep"] = res.deep;

    py::list mmt;
    for (const auto& x : res.bngl_molecule_types) mmt.append(x);
    d["bngl_molecule_types"] = mmt;

    py::list cp;
    for (const auto& item : res.complex_patterns) cp.append(py::make_tuple(item.type_id, item.pattern));
    d["complex_patterns"] = cp;

    py::list sp;
    for (const auto& item : res.seed_patterns) sp.append(py::make_tuple(item.first, item.second));
    d["seed_patterns"] = sp;

    py::dict spp;
    for (const auto& [k, v] : res.species_patterns) spp[py::str(k)] = v;
    d["species_patterns"] = spp;

    py::dict spv;
    for (const auto& [k, lst] : res.species_pattern_variants) {
        py::list items;
        for (const auto& x : lst) items.append(x);
        spv[py::str(k)] = items;
    }
    d["species_pattern_variants"] = spv;

    py::dict scp;
    for (const auto& [k, lst] : res.species_component_positions) {
        py::list items;
        for (const auto& p : lst) items.append(py::make_tuple(p.first, p.second));
        scp[py::str(k)] = items;
    }
    d["species_component_positions"] = scp;

    py::dict svcp;
    for (const auto& [k, vlist] : res.species_variant_component_positions) {
        py::list outer;
        for (const auto& inner : vlist) {
            py::list items;
            for (const auto& p : inner) items.append(py::make_tuple(p.first, p.second));
            outer.append(items);
        }
        svcp[py::str(k)] = outer;
    }
    d["species_variant_component_positions"] = svcp;

    py::dict sebp;
    for (const auto& [k, lst] : res.species_explicit_binding_positions) {
        py::list items;
        for (const auto& p : lst) items.append(py::make_tuple(p.first, p.second));
        sebp[py::str(k)] = items;
    }
    d["species_explicit_binding_positions"] = sebp;

    py::dict safs;
    for (const auto& [k, inner] : res.species_allowed_feature_states) {
        py::dict idict;
        for (const auto& [pk, vals] : inner) {
            py::list vlist;
            for (const auto& s : vals) vlist.append(s);
            idict[py::make_tuple(pk.first, pk.second)] = vlist;
        }
        safs[py::str(k)] = idict;
    }
    d["species_allowed_feature_states"] = safs;

    py::list asi;
    for (const auto& x : res.abstract_species_ids) asi.append(x);
    d["abstract_species_ids"] = asi;

    py::dict tp;
    for (const auto& [k, v] : res.type_patterns) tp[py::str(k)] = v;
    d["type_patterns"] = tp;

    py::dict ca;
    for (const auto& [k, raw] : res.component_aliases_json()) {
        ca[py::str(k)] = parse_json_or_empty_dict(raw, json_loads);
    }
    d["component_aliases"] = ca;

    py::dict rpm;
    for (const auto& [k, raw] : res.reaction_mappings_json()) {
        rpm[py::str(k)] = parse_json_or_empty_dict(raw, json_loads);
    }
    d["reaction_product_maps"] = rpm;

    py::dict cr;
    for (const auto& [k, inner] : res.compartment_references) {
        py::dict idict;
        for (const auto& [ik, iv] : inner) idict[py::str(ik)] = iv;
        cr[py::str(k)] = idict;
    }
    d["compartment_references"] = cr;

    py::dict bsp;
    for (const auto& [k, inner] : res.binding_site_placements_json()) {
        py::dict idict;
        for (const auto& [ik, iv] : inner) idict[py::str(ik)] = iv;
        bsp[py::str(k)] = idict;
    }
    d["binding_site_placements"] = bsp;

    py::dict nv;
    for (const auto& [k, v] : res.numeric_values) nv[py::str(k)] = v;
    d["numeric_values"] = nv;

    py::dict sro;
    for (const auto& [k, v] : res.species_ref_observables) {
        sro[py::make_tuple(k.first, k.second)] = py::make_tuple(v.first, v.second);
    }
    d["species_ref_observables"] = sro;

    py::dict fcs;
    for (const auto& [kt, spec] : res.feature_count_specs) {
        py::dict sd;
        sd["feature_id"] = spec.feature_id;
        sd["component"] = spec.component;
        sd["occur"] = spec.occur;
        sd["max_occur"] = spec.max_occur;
        py::list vals;
        for (const auto& v : spec.values) vals.append(v);
        sd["values"] = vals;
        sd["species"] = spec.species;
        sd["fixed_count"] = opt_int_to_py(spec.fixed_count);
        py::list vc;
        for (int v : spec.variant_counts) vc.append(v);
        sd["variant_counts"] = vc;
        fcs[py::make_tuple(std::get<0>(kt), std::get<1>(kt), std::get<2>(kt))] = sd;
    }
    d["feature_count_specs"] = fcs;

    py::dict al;
    for (const auto& [k, lst] : res.anchor_links) {
        py::list items;
        for (const auto& x : lst) items.append(x);
        al[py::str(k)] = items;
    }
    d["anchor_links"] = al;
    d["executable"] = res.executable;

    py::list warnings;
    for (const auto& w : res.warnings) warnings.append(warning_to_py(w));
    d["warnings"] = warnings;
    return d;
}

// --- fast_reactions helper ---
py::dict py_lower_fast_reactions(const py::object& model_obj, bool native_dae_runtime) {
    auto m = py_to_sbml_model(model_obj);
    bng::atomizer::OrderedMap<std::string, bng::atomizer::FastReactionOutcome> outcomes;
    {
        py::gil_scoped_release release;
        outcomes = bng::atomizer::lower_fast_reactions(m, native_dae_runtime);
    }
    py::dict out_map;
    for (const auto& [k, v] : outcomes) {
        py::dict od;
        od["reaction_id"] = v.reaction_id;
        od["reduced"] = v.reduced;
        od["detail"] = v.detail;
        od["reason"] = v.reason;
        out_map[py::str(k)] = od;
    }
    py::dict res;
    res["outcomes"] = out_map;
    res["model"] = sbml_model_to_py(m);
    return res;
}

// --- rulifier helpers ---
py::dict py_build_state_transition_diagram(const py::sequence& rules_obj, const std::string& mol_name, const std::string& comp_name) {
    std::vector<bng::atomizer::Rule> rules;
    for (auto item : rules_obj) rules.push_back(py_to_rule_struct(item));
    auto std_res = bng::atomizer::build_state_transition_diagram(rules, mol_name, comp_name);
    py::dict d;
    py::set states;
    for (const auto& s : std_res.states) states.add(s);
    d["states"] = states;
    d["initial_state"] = std_res.initial_state;
    py::list transitions;
    for (const auto& t : std_res.transitions) {
        py::dict td;
        td["from_state"] = t.from_state;
        td["to_state"] = t.to_state;
        td["molecule"] = t.molecule;
        td["component"] = t.component;
        td["rate"] = t.rate;
        td["rule"] = rule_struct_to_py(t.rule);
        transitions.append(td);
    }
    d["transitions"] = transitions;
    return d;
}
py::dict py_extract_transformation_center(const py::object& rule_obj) {
    auto c = bng::atomizer::extract_transformation_center(py_to_rule_struct(rule_obj));
    py::dict d;
    d["action"] = c.action;
    d["site1"] = c.site1;
    d["site2"] = c.site2;
    py::list mols;
    for (const auto& m : c.molecules) mols.append(m);
    d["molecules"] = mols;
    return d;
}
py::dict py_extract_transformation_context(const py::object& rule_obj) {
    auto ctx = bng::atomizer::extract_transformation_context(py_to_rule_struct(rule_obj));
    py::dict d;
    py::list pats;
    for (const auto& p : ctx.patterns) pats.append(species_struct_to_py(p));
    d["patterns"] = pats;
    py::list mods;
    for (const auto& m : ctx.modifiers) mods.append(m);
    d["modifiers"] = mods;
    return d;
}
bool py_species_equal(const py::object& first, const py::object& second) {
    return bng::atomizer::species_equal(py_to_species_struct(first), py_to_species_struct(second));
}
py::dict py_group_by_reaction_center(const py::sequence& rules_obj) {
    std::vector<bng::atomizer::Rule> rules;
    for (auto item : rules_obj) rules.push_back(py_to_rule_struct(item));
    auto res = bng::atomizer::group_by_reaction_center(rules);
    py::dict out;
    for (const auto& [k, grp] : res) {
        py::list lst;
        for (const auto& r : grp) lst.append(rule_struct_to_py(r));
        out[py::str(k)] = lst;
    }
    return out;
}
py::dict py_find_redundant_rules(const py::sequence& rules_obj) {
    std::vector<bng::atomizer::Rule> rules;
    for (auto item : rules_obj) rules.push_back(py_to_rule_struct(item));
    auto res = bng::atomizer::find_redundant_rules(rules);
    py::dict out;
    for (const auto& [k, grp] : res) {
        py::list lst;
        for (const auto& r : grp) lst.append(rule_struct_to_py(r));
        out[py::str(k)] = lst;
    }
    return out;
}
py::list py_collapse_redundant_rules(const py::sequence& rules_obj) {
    std::vector<bng::atomizer::Rule> rules;
    for (auto item : rules_obj) rules.push_back(py_to_rule_struct(item));
    auto res = bng::atomizer::collapse_redundant_rules(rules);
    py::list out;
    for (const auto& r : res) out.append(rule_struct_to_py(r));
    return out;
}
py::set py_extract_parameters_from_rules(const py::sequence& rules_obj) {
    std::vector<bng::atomizer::Rule> rules;
    for (auto item : rules_obj) rules.push_back(py_to_rule_struct(item));
    auto res = bng::atomizer::extract_parameters(rules);
    py::set out;
    for (const auto& p : res) out.add(p);
    return out;
}
py::dict py_analyze_rate_law(const std::string& rate, const std::vector<std::string>& reactant_species) {
    auto res = bng::atomizer::analyze_rate_law(rate, reactant_species);
    py::dict d;
    d["order"] = res.order;
    d["mass_action"] = res.mass_action;
    d["rate_constant"] = opt_str_to_py(res.rate_constant);
    return d;
}

// --- core helpers ---
int py_levenshtein(const std::string& left, const std::string& right) {
    return bng::atomizer::levenshtein(left, right);
}
double py_similarity(const std::string& left, const std::string& right) {
    return bng::atomizer::similarity(left, right);
}
std::string py_longest_common_substring(const std::string& left, const std::string& right) {
    return bng::atomizer::longest_common_substring(left, right);
}
std::string py_find_longest_substring(const std::string& left, const std::string& right) {
    return bng::atomizer::find_longest_substring(left, right);
}
py::list py_get_differences(const std::string& shorter, const std::string& longer) {
    py::list out;
    for (const auto& s : bng::atomizer::get_differences(shorter, longer)) out.append(s);
    return out;
}
py::dict py_define_edit_distance_matrix(const std::vector<std::string>& names, int threshold) {
    auto res = bng::atomizer::define_edit_distance_matrix(names, threshold);
    py::dict d;
    py::list mat;
    for (const auto& row : res.matrix) {
        py::list r;
        for (int v : row) r.append(v);
        mat.append(r);
    }
    d["matrix"] = mat;
    py::list pairs;
    for (const auto& [a, b] : res.pairs) pairs.append(py::make_tuple(a, b));
    d["pairs"] = pairs;
    py::list diffs;
    for (const auto& df : res.differences) {
        py::list item;
        for (const auto& s : df) item.append(s);
        diffs.append(item);
    }
    d["differences"] = diffs;
    return d;
}
py::dict py_analyze_naming_conventions(const std::vector<std::string>& names, const py::object& patterns_obj, int threshold) {
    bng::atomizer::NamingConventions nc;
    const bng::atomizer::NamingConventions* nc_ptr = nullptr;
    if (!patterns_obj.is_none()) {
        nc = parse_naming_pattern_config_py(patterns_obj);
        nc_ptr = &nc;
    }
    bng::atomizer::NamingAnalysisResult res;
    {
        py::gil_scoped_release release;
        res = bng::atomizer::analyze_naming_conventions(names, nc_ptr, threshold);
    }
    py::dict d;
    py::dict pc;
    for (const auto& [k, lst] : res.pair_classification) {
        py::list items;
        for (const auto& [a, b] : lst) items.append(py::make_tuple(a, b));
        pc[py::str(k)] = items;
    }
    d["pair_classification"] = pc;
    py::list keys;
    for (const auto& k : res.keys) keys.append(k);
    d["keys"] = keys;
    py::dict pats;
    for (const auto& [kvec, val] : res.patterns) {
        py::tuple kt = py::cast(kvec);
        pats[kt] = val;
    }
    d["patterns"] = pats;
    return d;
}
py::object py_normalize_sbo_term(const py::object& val) {
    if (val.is_none()) return py::none();
    return opt_str_to_py(bng::atomizer::normalize_sbo_term(py_str_val(val)));
}
py::object py_sbo_modification(const py::object& val) {
    if (val.is_none()) return py::none();
    auto res = bng::atomizer::sbo_modification(py_str_val(val));
    if (!res.has_value()) return py::none();
    return py::make_tuple(res->first, res->second);
}
py::dict py_infer_modification(const std::string& species_name, const std::vector<std::string>& base_species, const py::object& patterns_obj) {
    bng::atomizer::NamingConventions nc;
    const bng::atomizer::NamingConventions* nc_ptr = nullptr;
    if (!patterns_obj.is_none()) {
        nc = parse_naming_pattern_config_py(patterns_obj);
        nc_ptr = &nc;
    }
    auto res = bng::atomizer::infer_modification(species_name, base_species, nc_ptr);
    py::dict d;
    d["base"] = opt_str_to_py(res.base);
    d["modification"] = opt_str_to_py(res.modification);
    d["confidence"] = res.confidence;
    return d;
}
py::dict reaction_pattern_to_py(const bng::atomizer::ReactionPattern& rp) {
    py::dict d;
    d["type"] = rp.type;
    py::list reacts;
    for (const auto& r : rp.reactants) reacts.append(r);
    d["reactants"] = reacts;
    py::list prods;
    for (const auto& p : rp.products) prods.append(p);
    d["products"] = prods;
    py::list mods;
    for (const auto& m : rp.modifiers) mods.append(m);
    d["modifiers"] = mods;
    d["catalyst"] = opt_str_to_py(rp.catalyst);
    return d;
}
py::dict py_classify_reaction(const py::object& rxn_obj, const py::object& model_obj) {
    auto rxn = py_to_sbml_reaction(rxn_obj);
    std::optional<bng::atomizer::SBMLModel> model;
    if (!model_obj.is_none()) model = py_to_sbml_model(model_obj);
    return reaction_pattern_to_py(bng::atomizer::classify_reaction(rxn, model ? &*model : nullptr));
}
py::dict py_analyze_reactions(const py::object& model_obj) {
    auto m = py_to_sbml_model(model_obj);
    bng::atomizer::ReactionAnalysisResult res;
    {
        py::gil_scoped_release release;
        res = bng::atomizer::analyze_reactions(m);
    }
    py::dict d;
    py::dict br;
    for (const auto& [k, lst] : res.binding_reactions) {
        py::list items;
        for (const auto& x : lst) items.append(x);
        br[py::str(k)] = items;
    }
    d["binding_reactions"] = br;
    py::dict mr;
    for (const auto& [k, v] : res.modification_reactions) mr[py::str(k)] = v;
    d["modification_reactions"] = mr;
    py::dict deps;
    for (const auto& [k, sv] : res.dependencies) {
        py::set s;
        for (const auto& x : sv) s.add(x);
        deps[py::str(k)] = s;
    }
    d["dependencies"] = deps;
    py::dict pats;
    for (const auto& [k, rp] : res.patterns) pats[py::str(k)] = reaction_pattern_to_py(rp);
    d["patterns"] = pats;
    return d;
}
py::dict py_analyze_structural_topology(const py::object& model_obj) {
    auto m = py_to_sbml_model(model_obj);
    bng::atomizer::StructuralTopologyResult res;
    {
        py::gil_scoped_release release;
        res = bng::atomizer::analyze_structural_topology(m);
    }
    py::dict d;
    py::dict cplx;
    for (const auto& [k, lst] : res.complexes) {
        py::list items;
        for (const auto& x : lst) items.append(x);
        cplx[py::str(k)] = items;
    }
    d["complexes"] = cplx;
    py::dict mods;
    for (const auto& [k, info] : res.modifications) {
        py::dict idict;
        idict["reactant"] = info.reactant;
        idict["sbo"] = opt_str_to_py(info.sbo);
        idict["reaction"] = info.reaction;
        mods[py::str(k)] = idict;
    }
    d["modifications"] = mods;
    py::dict unb;
    for (const auto& [k, lst] : res.unbindings) {
        py::list items;
        for (const auto& x : lst) items.append(x);
        unb[py::str(k)] = items;
    }
    d["unbindings"] = unb;
    py::dict rej;
    for (const auto& [k, v] : res.rejected) rej[py::str(k)] = v;
    d["rejected"] = rej;
    return d;
}
py::dict py_topological_sort(const std::vector<std::string>& species_ids, const py::object& deps_obj) {
    bng::atomizer::OrderedMap<std::string, std::set<std::string>> deps;
    for (auto kv : py::dict(deps_obj)) {
        std::set<std::string> s;
        for (auto item : kv.second) s.insert(py_str_val(item));
        deps.insert_or_assign(py_str_val(kv.first), std::move(s));
    }
    std::vector<std::string> cycle_warnings;
    auto sorted = bng::atomizer::topological_sort(species_ids, deps, &cycle_warnings);
    py::dict d;
    py::list sl;
    for (const auto& s : sorted) sl.append(s);
    d["sorted"] = sl;
    py::list wl;
    for (const auto& w : cycle_warnings) wl.append(w);
    d["cycle_warnings"] = wl;
    return d;
}
py::dict py_compute_weights(const std::vector<std::string>& species_ids, const py::object& deps_obj) {
    bng::atomizer::OrderedMap<std::string, std::set<std::string>> deps;
    for (auto kv : py::dict(deps_obj)) {
        std::set<std::string> s;
        for (auto item : kv.second) s.insert(py_str_val(item));
        deps.insert_or_assign(py_str_val(kv.first), std::move(s));
    }
    auto res = bng::atomizer::compute_weights(species_ids, deps);
    py::dict out;
    for (const auto& [k, v] : res) out[py::str(k)] = v;
    return out;
}
py::dict py_build_species_composition_table(
    const py::object& model_obj,
    bool use_id,
    bool use_annotations,
    bool atomize,
    const py::object& naming_conventions) {
    auto m = py_to_sbml_model(model_obj);
    bng::atomizer::NamingConventions nc;
    const bng::atomizer::NamingConventions* nc_ptr = nullptr;
    if (!naming_conventions.is_none()) {
        nc = parse_naming_pattern_config_py(naming_conventions);
        nc_ptr = &nc;
    }
    std::vector<bng::atomizer::SBMLImportWarning> warnings;
    bng::atomizer::CoreSCT sct;
    {
        py::gil_scoped_release release;
        sct = bng::atomizer::build_species_composition_table(
            m, use_id, use_annotations, atomize, nc_ptr, &warnings);
    }
    py::object json_loads = py::module_::import("json").attr("loads");
    py::dict res;
    res["sct"] = core_sct_to_py(sct, json_loads);
    py::list wl;
    for (const auto& w : warnings) wl.append(warning_to_py(w));
    res["warnings"] = wl;
    return res;
}
py::dict py_disambiguate_colliding_species(const py::object& sct_obj, const py::object& model_obj, bool atomize) {
    auto sct = py_to_core_sct(sct_obj);
    auto m = py_to_sbml_model(model_obj);
    int count = 0;
    {
        py::gil_scoped_release release;
        count = bng::atomizer::disambiguate_colliding_species(sct, m, atomize);
    }
    py::object json_loads = py::module_::import("json").attr("loads");
    py::dict res;
    res["count"] = count;
    res["sct"] = core_sct_to_py(sct, json_loads);
    return res;
}
py::list py_get_molecule_types(const py::object& sct_obj, const py::object& explicit_patterns_obj) {
    auto sct = py_to_core_sct(sct_obj);
    std::vector<std::string> explicit_patterns;
    const std::vector<std::string>* ep_ptr = nullptr;
    if (!explicit_patterns_obj.is_none()) {
        for (auto item : explicit_patterns_obj) explicit_patterns.push_back(py_str_val(item));
        ep_ptr = &explicit_patterns;
    }
    std::vector<bng::atomizer::Molecule> mts;
    {
        py::gil_scoped_release release;
        mts = bng::atomizer::get_molecule_types(sct, ep_ptr);
    }
    py::list out;
    for (const auto& mt : mts) out.append(molecule_to_py(mt));
    return out;
}
py::dict py_reconcile_sct(const py::object& sct_obj, const py::object& mts_obj, bool preserve_partial) {
    auto sct = py_to_core_sct(sct_obj);
    std::vector<bng::atomizer::Molecule> mts;
    for (auto item : mts_obj) mts.push_back(py_to_molecule(item));
    {
        py::gil_scoped_release release;
        bng::atomizer::reconcile_sct(sct, mts, preserve_partial);
    }
    py::object json_loads = py::module_::import("json").attr("loads");
    return core_sct_to_py(sct, json_loads);
}
py::list py_get_seed_species(const py::object& sct_obj, const py::object& model_obj) {
    auto sct = py_to_core_sct(sct_obj);
    auto m = py_to_sbml_model(model_obj);
    std::vector<bng::atomizer::CoreSeedSpeciesEntry> seeds;
    {
        py::gil_scoped_release release;
        seeds = bng::atomizer::get_seed_species(sct, m);
    }
    return core_seeds_to_py(seeds);
}
py::dict py_structural_report(const py::object& sct_obj) {
    auto sct = py_to_core_sct(sct_obj);
    bng::atomizer::StructuralInferenceReport rep;
    {
        py::gil_scoped_release release;
        rep = bng::atomizer::structural_report(sct);
    }
    py::object json_loads = py::module_::import("json").attr("loads");
    return structural_report_to_py(rep, json_loads);
}

// --- writer helpers ---
py::set py_id_runs(const std::string& expression) {
    py::set out;
    for (const auto& s : bng::atomizer::id_runs(expression)) out.add(s);
    return out;
}
std::string py_rewrite_declared_id_runs_append_parens(const std::string& expression, const std::vector<std::string>& names) {
    std::set<std::string> name_set(names.begin(), names.end());
    return bng::atomizer::rewrite_declared_id_runs(
        expression,
        name_set,
        [](std::string_view name) { return std::string(name) + "()"; },
        true);
}
std::string py_bngl_reaction(
    const py::object& reactants_obj,
    const py::object& products_obj,
    const std::string& rate,
    const py::object& tags_obj,
    const py::object& translator_obj,
    bool is_compartments,
    bool reversible,
    const std::string& comment,
    const std::optional<std::string>& reaction_name) {
    std::vector<std::tuple<std::string, double, std::string>> reacts, prods;
    for (auto item : reactants_obj) {
        py::sequence seq = item.cast<py::sequence>();
        reacts.emplace_back(py_str_val(seq[0]), py_double_val(seq[1]), py_str_val(seq[2]));
    }
    for (auto item : products_obj) {
        py::sequence seq = item.cast<py::sequence>();
        prods.emplace_back(py_str_val(seq[0]), py_double_val(seq[1]), py_str_val(seq[2]));
    }
    bng::atomizer::OrderedMap<std::string, std::string> tags;
    if (!tags_obj.is_none()) {
        for (auto kv : py::dict(tags_obj)) tags.insert_or_assign(py_str_val(kv.first), py_str_val(kv.second));
    }
    bng::atomizer::OrderedMap<std::string, bng::atomizer::Species> translator;
    const bng::atomizer::OrderedMap<std::string, bng::atomizer::Species>* tr_ptr = nullptr;
    if (!translator_obj.is_none()) {
        for (auto kv : py::dict(translator_obj)) translator.insert_or_assign(py_str_val(kv.first), py_to_species_struct(kv.second));
        tr_ptr = &translator;
    }
    std::optional<std::string_view> rname;
    if (reaction_name.has_value()) rname = *reaction_name;
    return bng::atomizer::bngl_reaction(reacts, prods, rate, tags, tr_ptr, is_compartments, reversible, comment, rname);
}
std::string py_convert_math_expression(const std::string& expression, const py::object& protected_obj) {
    std::set<std::string> prot;
    if (!protected_obj.is_none()) {
        for (auto item : protected_obj) prot.insert(py_str_val(item));
    }
    return bng::atomizer::convert_math_expression(expression, prot);
}
std::string py_extend_function(const std::string& fn_str, const py::object& param_dict_obj, const py::object& fn_defs_obj) {
    bng::atomizer::OrderedMap<std::string, bng::atomizer::SBMLParameter> params;
    if (!param_dict_obj.is_none()) {
        for (auto kv : py::dict(param_dict_obj)) {
            std::string k = py_str_val(kv.first);
            if (py::isinstance<py::float_>(kv.second) || py::isinstance<py::int_>(kv.second)) {
                bng::atomizer::SBMLParameter p;
                p.id = k;
                p.value = py_double_val(kv.second);
                params.insert_or_assign(k, std::move(p));
            } else if (py::isinstance<py::str>(kv.second)) {
                bng::atomizer::SBMLParameter p;
                p.id = k;
                try {
                    p.value = std::stod(py::str(as_obj(kv.second)).cast<std::string>());
                    p.value_set = true;
                } catch (...) {
                    p.value = 0.0;
                    p.value_set = false;
                }
                params.insert_or_assign(k, std::move(p));
            } else {
                params.insert_or_assign(k, py_to_sbml_parameter(kv.second));
            }
        }
    }
    bng::atomizer::OrderedMap<std::string, bng::atomizer::SBMLFunctionDefinition> fns;
    if (!fn_defs_obj.is_none()) {
        for (auto kv : py::dict(fn_defs_obj)) {
            fns.insert_or_assign(py_str_val(kv.first), py_to_sbml_fn(kv.second));
        }
    }
    return bng::atomizer::extend_function(fn_str, params, fns);
}
std::string py_inline_sbml_functions(const std::string& expression, const py::object& fn_defs_obj) {
    bng::atomizer::OrderedMap<std::string, bng::atomizer::SBMLFunctionDefinition> fns;
    if (!fn_defs_obj.is_none()) {
        for (auto kv : py::dict(fn_defs_obj)) {
            fns.insert_or_assign(py_str_val(kv.first), py_to_sbml_fn(kv.second));
        }
    }
    return bng::atomizer::inline_sbml_functions(expression, fns);
}
py::set py_reserved_model_names(const py::object& model_obj) {
    auto m = py_to_sbml_model(model_obj);
    py::set out;
    for (const auto& s : bng::atomizer::_reserved_model_names(m)) out.add(s);
    return out;
}
std::string py_synthetic_amount_observable_name(const std::string& identifier, const py::object& reserved_obj) {
    std::set<std::string> res;
    if (!reserved_obj.is_none()) for (auto item : reserved_obj) res.insert(py_str_val(item));
    return bng::atomizer::_synthetic_amount_observable_name(identifier, res);
}
py::dict py_curate_parameters(const py::object& params_obj) {
    bng::atomizer::OrderedMap<std::string, bng::atomizer::SBMLParameter> params;
    for (auto kv : py::dict(params_obj)) {
        std::string k = py_str_val(kv.first);
        if (py::isinstance<py::float_>(kv.second) || py::isinstance<py::int_>(kv.second)) {
            bng::atomizer::SBMLParameter p;
            p.id = k;
            p.value = py_double_val(kv.second);
            params.insert_or_assign(k, std::move(p));
        } else if (py::isinstance<py::str>(kv.second)) {
            bng::atomizer::SBMLParameter p;
            p.id = k;
            try {
                p.value = std::stod(py::str(as_obj(kv.second)).cast<std::string>());
                p.value_set = true;
            } catch (...) {
                p.value = 0.0;
                p.value_set = false;
            }
            params.insert_or_assign(k, std::move(p));
        } else {
            params.insert_or_assign(k, py_to_sbml_parameter(kv.second));
        }
    }
    auto res = bng::atomizer::curate_parameters(params);
    py::dict out;
    for (const auto& [k, v] : res) out[py::str(k)] = v;
    return out;
}
std::string py_bngl_function(
    const std::string& rule,
    const std::string& function_title,
    const py::object& reactants_obj,
    const py::object& compartments_obj,
    const py::object& parameter_dict_obj,
    const py::object& reaction_dict_obj,
    const py::object& assignment_rule_vars_obj,
    const py::object& observable_ids_obj,
    const py::object& species_hsu_obj,
    const py::object& obs_converted_rules_obj,
    const py::object& species_with_conc_fns_obj,
    const py::object& sbml_to_bngl_id_obj,
    const py::object& rate_rule_vars_obj,
    const py::object& reserved_amt_names_obj,
    const py::object& protected_obj) {
    (void)observable_ids_obj;
    (void)species_hsu_obj;
    bng::atomizer::BnglFunctionContext ctx;
    ctx.function_title = function_title;
    if (!reactants_obj.is_none()) for (auto item : reactants_obj) ctx.reactants.push_back(py_str_val(item));
    if (!compartments_obj.is_none()) for (auto item : compartments_obj) ctx.compartments.push_back(py_str_val(item));
    if (!parameter_dict_obj.is_none()) {
        for (auto kv : py::dict(parameter_dict_obj)) ctx.parameter_names.push_back(py_str_val(kv.first));
    }
    if (!reaction_dict_obj.is_none()) {
        for (auto kv : py::dict(reaction_dict_obj)) ctx.reaction_dict.insert_or_assign(py_str_val(kv.first), py_str_val(kv.second));
    }
    if (!assignment_rule_vars_obj.is_none()) {
        for (auto item : assignment_rule_vars_obj) ctx.assignment_rule_variables.insert(py_str_val(item));
    }
    if (!obs_converted_rules_obj.is_none()) {
        for (auto item : obs_converted_rules_obj) ctx.observable_converted_rules.insert(py_str_val(item));
    }
    if (!species_with_conc_fns_obj.is_none()) {
        for (auto item : species_with_conc_fns_obj) ctx.species_with_conc_functions.insert(py_str_val(item));
    }
    if (!sbml_to_bngl_id_obj.is_none()) {
        for (auto kv : py::dict(sbml_to_bngl_id_obj)) ctx.sbml_to_bngl_id.insert_or_assign(py_str_val(kv.first), py_str_val(kv.second));
    }
    if (!rate_rule_vars_obj.is_none()) {
        for (auto item : rate_rule_vars_obj) ctx.rate_rule_variables.insert(py_str_val(item));
    }
    if (!reserved_amt_names_obj.is_none()) {
        for (auto item : reserved_amt_names_obj) ctx.reserved_amt_names.insert(py_str_val(item));
    }
    if (!protected_obj.is_none()) {
        for (auto item : protected_obj) ctx.protected_names.insert(py_str_val(item));
    }
    return bng::atomizer::bngl_function(rule, ctx);
}
py::dict py_split_reversible_rate(const std::string& rate_expression) {
    auto res = bng::atomizer::split_reversible_rate(rate_expression);
    py::dict d;
    d["success"] = res.success;
    d["forward_rate"] = res.forward_rate;
    d["reverse_rate"] = res.reverse_rate;
    return d;
}
py::object py_check_mass_action(
    const std::string& rate_expression,
    const std::string& divisor_expression,
    const std::string& volume_expression,
    const py::object& param_dict_obj,
    const py::object& compartments_obj,
    const py::object& species_to_comp_obj,
    const py::object& assign_vars_obj,
    const std::optional<int>& reaction_order) {
    bng::atomizer::OrderedMap<std::string, double> params;
    for (auto kv : py::dict(param_dict_obj)) {
        std::string k = py_str_val(kv.first);
        if (py::isinstance<py::float_>(kv.second) || py::isinstance<py::int_>(kv.second)) {
            params.insert_or_assign(k, py_double_val(kv.second));
        } else {
            params.insert_or_assign(k, py_double_field(kv.second, "value", nullptr, 0.0));
        }
    }
    bng::atomizer::OrderedMap<std::string, double> comps;
    for (auto kv : py::dict(compartments_obj)) {
        std::string k = py_str_val(kv.first);
        if (py::isinstance<py::float_>(kv.second) || py::isinstance<py::int_>(kv.second)) {
            comps.insert_or_assign(k, py_double_val(kv.second));
        } else {
            comps.insert_or_assign(k, py_double_field(kv.second, "size", nullptr, 1.0));
        }
    }
    bng::atomizer::OrderedMap<std::string, std::string> stc;
    for (auto kv : py::dict(species_to_comp_obj)) {
        stc.insert_or_assign(py_str_val(kv.first), py_str_val(kv.second));
    }
    std::set<std::string> av;
    if (!assign_vars_obj.is_none()) for (auto item : assign_vars_obj) av.insert(py_str_val(item));
    return opt_double_to_py(bng::atomizer::check_mass_action(
        rate_expression, divisor_expression, volume_expression, params, comps, stc, av, reaction_order));
}
py::dict py_process_reaction_rate(
    const py::object& reaction_obj,
    const std::string& reaction_id,
    const py::object& model_obj,
    const py::object& obs_converted_rules_obj,
    const py::object& reactant_structures_obj,
    const std::optional<std::string>& conversion_factor,
    bool replace_loc_params,
    const py::object& synthetic_rate_rule_vars_obj,
    const py::object& feature_count_overrides_obj) {
    auto rxn = py_to_sbml_reaction(reaction_obj);
    auto m = py_to_sbml_model(model_obj);
    bng::atomizer::ProcessReactionRateOptions opts;
    if (!obs_converted_rules_obj.is_none()) {
        for (auto item : obs_converted_rules_obj) opts.observable_converted_rules.insert(py_str_val(item));
    }
    bng::atomizer::OrderedMap<std::string, bng::atomizer::Species> rstructs;
    if (!reactant_structures_obj.is_none()) {
        for (auto kv : py::dict(reactant_structures_obj)) {
            rstructs.insert_or_assign(py_str_val(kv.first), py_to_species_struct(kv.second));
        }
        opts.reactant_structures = &rstructs;
    }
    opts.conversion_factor = conversion_factor;
    opts.replace_loc_params = replace_loc_params;
    if (!synthetic_rate_rule_vars_obj.is_none()) {
        for (auto item : synthetic_rate_rule_vars_obj) opts.synthetic_rate_rule_variables.insert(py_str_val(item));
    }
    if (!feature_count_overrides_obj.is_none()) {
        for (auto kv : py::dict(feature_count_overrides_obj)) {
            py::sequence kseq = kv.first.cast<py::sequence>();
            opts.feature_count_overrides.insert_or_assign(
                {py_str_val(kseq[0]), py_str_val(kseq[1])}, py_int_val(kv.second));
        }
    }
    auto res = bng::atomizer::process_reaction_rate(rxn, reaction_id, m, opts);
    py::dict d;
    d["rate_string"] = res.rate_string;
    d["force_irreversible"] = res.force_irreversible;
    d["is_split_rxn"] = res.is_split_rxn;
    d["is_total_rate"] = res.is_total_rate;
    d["forward_is_total_rate"] = res.forward_is_total_rate;
    d["reverse_is_total_rate"] = res.reverse_is_total_rate;
    return d;
}
py::list py_write_parameters(const py::object& model_obj, const py::object& assign_vars_obj, bool include_local) {
    auto m = py_to_sbml_model(model_obj);
    std::set<std::string> av;
    if (!assign_vars_obj.is_none()) for (auto item : assign_vars_obj) av.insert(py_str_val(item));
    py::list out;
    for (const auto& l : bng::atomizer::write_parameters(m, av, include_local)) out.append(l);
    return out;
}
py::list py_write_compartments(const py::object& model_obj) {
    auto m = py_to_sbml_model(model_obj);
    py::list out;
    for (const auto& l : bng::atomizer::write_compartments(m)) out.append(l);
    return out;
}
py::list py_write_molecule_types(const py::object& mts_obj) {
    std::vector<bng::atomizer::Molecule> mts;
    for (auto item : mts_obj) mts.push_back(py_to_molecule(item));
    py::list out;
    for (const auto& l : bng::atomizer::write_molecule_types(mts)) out.append(l);
    return out;
}
py::dict py_write_seed_species(const py::object& seeds_obj, const py::object& sct_obj, const py::object& model_obj, const py::object& alg_obj) {
    auto seeds = py_to_core_seeds(seeds_obj);
    auto sct = py_to_core_sct(sct_obj);
    auto m = py_to_sbml_model(model_obj);
    std::set<std::string> alg;
    if (!alg_obj.is_none()) for (auto item : alg_obj) alg.insert(py_str_val(item));
    auto res = bng::atomizer::write_seed_species(seeds, sct, m, alg);
    py::dict d;
    py::list lines;
    for (const auto& l : res.lines) lines.append(l);
    d["lines"] = lines;
    py::dict s2p;
    for (const auto& [k, v] : res.sbml_to_pattern) s2p[py::str(k)] = v;
    d["sbml_to_pattern"] = s2p;
    py::dict p2i;
    for (const auto& [k, v] : res.pattern_to_id) p2i[py::str(k)] = v;
    d["pattern_to_id"] = p2i;
    return d;
}
py::dict py_write_observables(const py::object& model_obj, const py::object& sct_obj, const py::object& s2p_obj) {
    auto m = py_to_sbml_model(model_obj);
    auto sct = py_to_core_sct(sct_obj);
    bng::atomizer::OrderedMap<std::string, std::string> s2p;
    for (auto kv : py::dict(s2p_obj)) s2p.insert_or_assign(py_str_val(kv.first), py_str_val(kv.second));
    auto res = bng::atomizer::write_observables(m, sct, s2p);
    py::dict d;
    py::list lines;
    for (const auto& l : res.lines) lines.append(l);
    d["lines"] = lines;
    py::dict omap;
    for (const auto& [k, v] : res.observable_map) omap[py::str(k)] = v;
    d["observable_map"] = omap;
    return d;
}
py::dict py_write_functions(
    const py::object& model_obj,
    const py::object& synth_vars_obj,
    const py::object& skip_vars_obj,
    bool keep_parameterized,
    bool replace_loc_params,
    bool algebraic_residuals) {
    auto m = py_to_sbml_model(model_obj);
    std::set<std::string> synth, skip;
    if (!synth_vars_obj.is_none()) for (auto item : synth_vars_obj) synth.insert(py_str_val(item));
    if (!skip_vars_obj.is_none()) for (auto item : skip_vars_obj) skip.insert(py_str_val(item));
    std::vector<std::string> lines;
    {
        py::gil_scoped_release release;
        lines = bng::atomizer::write_functions(m, synth, skip, keep_parameterized, replace_loc_params, algebraic_residuals);
    }
    py::dict d;
    py::list out;
    for (const auto& l : lines) out.append(l);
    d["lines"] = out;
    d["model"] = sbml_model_to_py(m);
    return d;
}
bng::atomizer::WriteReactionRulesOptions parse_write_rxn_opts(
    const py::object& obs_converted_obj,
    bool replace_loc_params,
    bool species_compartment_prefix,
    const py::object& synth_vars_obj,
    const py::object& alg_targets_obj) {
    bng::atomizer::WriteReactionRulesOptions opts;
    if (!obs_converted_obj.is_none()) for (auto item : obs_converted_obj) opts.observable_converted_rules.insert(py_str_val(item));
    opts.replace_loc_params = replace_loc_params;
    opts.species_compartment_prefix = species_compartment_prefix;
    if (!synth_vars_obj.is_none()) for (auto item : synth_vars_obj) opts.synthetic_rate_rule_variables.insert(py_str_val(item));
    if (!alg_targets_obj.is_none()) for (auto item : alg_targets_obj) opts.algebraic_targets.insert(py_str_val(item));
    opts.hooks = &shared_writer_hooks();
    return opts;
}
py::dict py_write_reaction_rules(
    const py::object& model_obj,
    const py::object& sct_obj,
    bool atomize,
    const py::object& obs_converted_obj,
    bool replace_loc_params,
    bool species_compartment_prefix,
    const py::object& synth_vars_obj,
    const py::object& alg_targets_obj) {
    auto m = py_to_sbml_model(model_obj);
    auto sct = py_to_core_sct(sct_obj);
    std::vector<std::string> time_rate_functions;
    auto opts = parse_write_rxn_opts(obs_converted_obj, replace_loc_params, species_compartment_prefix, synth_vars_obj, alg_targets_obj);
    opts.time_rate_functions = &time_rate_functions;
    std::vector<std::string> lines;
    {
        py::gil_scoped_release release;
        lines = bng::atomizer::write_reaction_rules(m, sct, atomize, opts);
    }
    py::dict d;
    py::list lout;
    for (const auto& l : lines) lout.append(l);
    d["lines"] = lout;
    py::list trf;
    for (const auto& t : time_rate_functions) trf.append(t);
    d["time_rate_functions"] = trf;
    d["model"] = sbml_model_to_py(m);
    return d;
}
py::dict py_write_reaction_rules_mode(
    const std::string& mode,
    const py::object& model_obj,
    const py::object& sct_obj,
    const py::object& obs_converted_obj,
    bool replace_loc_params,
    bool species_compartment_prefix,
    const py::object& synth_vars_obj,
    const py::object& alg_targets_obj) {
    auto m = py_to_sbml_model(model_obj);
    auto sct = py_to_core_sct(sct_obj);
    std::vector<std::string> time_rate_functions;
    auto opts = parse_write_rxn_opts(obs_converted_obj, replace_loc_params, species_compartment_prefix, synth_vars_obj, alg_targets_obj);
    opts.time_rate_functions = &time_rate_functions;
    std::string text;
    {
        py::gil_scoped_release release;
        if (mode == "flat") {
            text = bng::atomizer::write_reaction_rules_flat(m, sct, opts);
        } else if (mode == "atomized") {
            text = bng::atomizer::write_reaction_rules_atomized(m, sct, opts);
        } else {
            text = bng::atomizer::write_reaction_rules_flat_v2(m, sct, opts);
        }
    }
    py::dict d;
    d["text"] = text;
    py::list trf;
    for (const auto& t : time_rate_functions) trf.append(t);
    d["time_rate_functions"] = trf;
    d["model"] = sbml_model_to_py(m);
    return d;
}
py::dict py_generate_bngl(
    const py::object& model_obj,
    const py::object& sct_obj,
    const py::object& mts_obj,
    const py::object& seeds_obj,
    bool atomize,
    const std::string& actions,
    const py::object& t_end_obj,
    const py::object& n_steps_obj,
    bool replace_loc_params,
    bool native_dae_runtime) {
    auto m = py_to_sbml_model(model_obj);
    auto sct = py_to_core_sct(sct_obj);
    std::vector<bng::atomizer::Molecule> mts;
    for (auto item : mts_obj) mts.push_back(py_to_molecule(item));
    auto seeds = py_to_core_seeds(seeds_obj);

    bng::atomizer::GenerateBnglOptions opts;
    opts.atomize = atomize;
    opts.actions = actions;
    opts.t_end = parse_t_end_option_py(t_end_obj);
    opts.n_steps = parse_n_steps_option_py(n_steps_obj);
    opts.replace_loc_params = replace_loc_params;
    opts.native_dae_runtime = native_dae_runtime;
    opts.hooks = &shared_writer_hooks();

    bng::atomizer::BNGLGenerationResult gen;
    {
        py::gil_scoped_release release;
        gen = bng::atomizer::generate_bngl(m, sct, mts, seeds, opts);
    }
    py::dict d;
    d["bngl"] = gen.bngl;
    py::dict omap;
    for (const auto& [k, v] : gen.observable_map) omap[py::str(k)] = v;
    d["observable_map"] = omap;
    py::list warns;
    for (const auto& w : gen.warnings) warns.append(w);
    d["warnings"] = warns;
    d["model"] = sbml_model_to_py(m);
    return d;
}
py::list py_native_algebraic_targets(const py::object& model_obj) {
    auto m = py_to_sbml_model(model_obj);
    std::vector<std::string> targets;
    try {
        targets = bng::atomizer::native_algebraic_targets(m);
    } catch (const std::invalid_argument& e) {
        throw py::value_error(e.what());
    } catch (const std::runtime_error& e) {
        throw py::value_error(e.what());
    }
    py::list out;
    for (const auto& t : targets) out.append(t);
    return out;
}
std::string py_algebraic_residual_name(std::size_t index) {
    return bng::atomizer::algebraic_residual_name(index);
}
py::dict py_lower_bounded_event_state_delays(const py::object& model_obj, double t_end) {
    auto m = py_to_sbml_model(model_obj);
    int cnt = 0;
    {
        py::gil_scoped_release release;
        cnt = bng::atomizer::lower_bounded_event_state_delays(m, t_end);
    }
    py::dict d;
    d["count"] = cnt;
    d["model"] = sbml_model_to_py(m);
    return d;
}
py::dict py_lowerable_species_assignment_rules(const py::object& model_obj) {
    auto m = py_to_sbml_model(model_obj);
    auto res = bng::atomizer::_lowerable_species_assignment_rules(m);
    py::dict out;
    for (const auto& [k, r] : res) out[py::str(k)] = rule_to_py(r);
    return out;
}
std::string py_rewrite_assignment_rule_references(
    const std::string& expr,
    const py::object& assign_vars_obj,
    const py::object& rate_vars_obj,
    const py::object& reserved_amt_obj) {
    std::set<std::string> av, rv, ra;
    if (!assign_vars_obj.is_none()) for (auto item : assign_vars_obj) av.insert(py_str_val(item));
    if (!rate_vars_obj.is_none()) for (auto item : rate_vars_obj) rv.insert(py_str_val(item));
    if (!reserved_amt_obj.is_none()) for (auto item : reserved_amt_obj) ra.insert(py_str_val(item));
    return bng::atomizer::_rewrite_assignment_rule_references(expr, av, rv, ra);
}
std::string py_rewrite_mass_action_symbols(
    const std::string& expr,
    const py::object& stc_obj,
    const py::object& comps_obj,
    const py::object& assign_vars_obj,
    const py::object& prot_obj) {
    bng::atomizer::OrderedMap<std::string, std::string> stc;
    if (!stc_obj.is_none()) for (auto kv : py::dict(stc_obj)) stc.insert_or_assign(py_str_val(kv.first), py_str_val(kv.second));
    bng::atomizer::OrderedMap<std::string, bng::atomizer::SBMLCompartment> comps;
    const bng::atomizer::OrderedMap<std::string, bng::atomizer::SBMLCompartment>* cptr = nullptr;
    if (!comps_obj.is_none()) {
        for (auto kv : py::dict(comps_obj)) comps.insert_or_assign(py_str_val(kv.first), py_to_sbml_compartment(kv.second));
        cptr = &comps;
    }
    std::set<std::string> av, prot;
    if (!assign_vars_obj.is_none()) for (auto item : assign_vars_obj) av.insert(py_str_val(item));
    if (!prot_obj.is_none()) for (auto item : prot_obj) prot.insert(py_str_val(item));
    return bng::atomizer::_rewrite_mass_action_symbols(expr, stc, cptr, av, prot);
}
bool py_requires_explicit_compartment_flux(const py::object& rxn_obj, const py::object& model_obj) {
    return bng::atomizer::_requires_explicit_compartment_flux(py_to_sbml_reaction(rxn_obj), py_to_sbml_model(model_obj));
}
long long py_bngl_reactant_symmetry_factorial(
    const std::string& species_id,
    int stoichiometry,
    const py::object& product_counts_obj,
    const py::object& reactant_structures_obj,
    const py::object& product_structures_obj) {
    bng::atomizer::OrderedMap<std::string, int> pcounts;
    if (!product_counts_obj.is_none()) for (auto kv : py::dict(product_counts_obj)) pcounts.insert_or_assign(py_str_val(kv.first), py_int_val(kv.second));
    bng::atomizer::OrderedMap<std::string, bng::atomizer::Species> rstructs, pstructs;
    const bng::atomizer::OrderedMap<std::string, bng::atomizer::Species>* rptr = nullptr;
    const bng::atomizer::OrderedMap<std::string, bng::atomizer::Species>* pptr = nullptr;
    if (!reactant_structures_obj.is_none()) {
        for (auto kv : py::dict(reactant_structures_obj)) rstructs.insert_or_assign(py_str_val(kv.first), py_to_species_struct(kv.second));
        rptr = &rstructs;
    }
    if (!product_structures_obj.is_none()) {
        for (auto kv : py::dict(product_structures_obj)) pstructs.insert_or_assign(py_str_val(kv.first), py_to_species_struct(kv.second));
        pptr = &pstructs;
    }
    return bng::atomizer::_bngl_reactant_symmetry_factorial(species_id, stoichiometry, pcounts, rptr, pptr);
}
bool py_contains_static_zero_divisor(const std::string& expression) {
    return bng::atomizer::_contains_static_zero_divisor(expression);
}
py::set py_protected_math_names(const py::object& model_obj) {
    auto m = py_to_sbml_model(model_obj);
    py::set out;
    for (const auto& s : bng::atomizer::_protected_math_names(m)) out.add(s);
    return out;
}
py::object py_safe_numeric_expression(const std::string& expression, const py::object& vars_obj) {
    std::unordered_map<std::string, double> vars;
    if (!vars_obj.is_none()) for (auto kv : py::dict(vars_obj)) vars[py_str_val(kv.first)] = py_double_val(kv.second);
    return opt_double_to_py(bng::atomizer::_safe_numeric_expression(expression, vars));
}

// --- events helpers ---
py::object py_make_event_ns(const bng::atomizer::SBMLEvent& ev) {
    py::object sn = py::module_::import("types").attr("SimpleNamespace");
    py::list assigns;
    for (const auto& ea : ev.assignments) {
        assigns.append(sn(py::arg("variable") = ea.variable, py::arg("math") = ea.math));
    }
    return sn(
        py::arg("id") = ev.id,
        py::arg("name") = ev.name,
        py::arg("trigger") = ev.trigger,
        py::arg("delay") = opt_str_to_py(ev.delay),
        py::arg("use_values_from_trigger_time") = ev.use_values_from_trigger_time,
        py::arg("assignments") = assigns,
        py::arg("trigger_initial_value") = opt_bool_to_py(ev.trigger_initial_value),
        py::arg("trigger_persistent") = opt_bool_to_py(ev.trigger_persistent),
        py::arg("priority") = opt_str_to_py(ev.priority),
        py::arg("metaid") = opt_str_to_py(ev.metaid),
        py::arg("sbo_term") = opt_str_to_py(ev.sbo_term),
        py::arg("notes_xml") = ev.notes_xml,
        py::arg("annotation_xml") = ev.annotation_xml);
}

std::function<std::optional<double>(const std::string&)> wrap_opt_double_fn(py::object fn) {
    return [fn = std::move(fn)](const std::string& s) -> std::optional<double> {
        if (fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::object res = fn(s);
        if (res.is_none()) return std::nullopt;
        return py::float_(res).cast<double>();
    };
}
std::function<std::optional<std::string>(const std::string&)> wrap_opt_str_fn(py::object fn) {
    return [fn = std::move(fn)](const std::string& s) -> std::optional<std::string> {
        if (fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::object res = fn(s);
        if (res.is_none()) return std::nullopt;
        return py::str(res).cast<std::string>();
    };
}
std::function<bool(const std::string&)> wrap_bool_fn(py::object fn) {
    return [fn = std::move(fn)](const std::string& s) -> bool {
        if (fn.is_none()) return false;
        py::gil_scoped_acquire gil;
        return py::bool_(fn(s)).cast<bool>();
    };
}
std::function<std::string(const std::string&)> wrap_str_fn(py::object fn) {
    return [fn = std::move(fn)](const std::string& s) -> std::string {
        if (fn.is_none()) return s;
        py::gil_scoped_acquire gil;
        return py::str(fn(s)).cast<std::string>();
    };
}
std::function<std::optional<std::pair<double, double>>(const std::string&)> wrap_opt_pair_dd_fn(py::object fn) {
    return [fn = std::move(fn)](const std::string& s) -> std::optional<std::pair<double, double>> {
        if (fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::object res = fn(s);
        if (res.is_none()) return std::nullopt;
        py::sequence seq = res.cast<py::sequence>();
        return std::make_pair(py_double_val(seq[0]), py_double_val(seq[1]));
    };
}
std::function<std::optional<std::pair<double, double>>(const std::string&, const bng::atomizer::SBMLEvent&)> wrap_opt_pair_dd_ev_fn(py::object fn) {
    return [fn = std::move(fn)](const std::string& s, const bng::atomizer::SBMLEvent& ev) -> std::optional<std::pair<double, double>> {
        if (fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::object res = fn(s, py_make_event_ns(ev));
        if (res.is_none()) return std::nullopt;
        py::sequence seq = res.cast<py::sequence>();
        return std::make_pair(py_double_val(seq[0]), py_double_val(seq[1]));
    };
}

bng::atomizer::EventTranslationContext py_to_event_context(const py::object& obj) {
    bng::atomizer::EventTranslationContext ctx;
    if (obj.is_none()) return ctx;

    ctx.resolve_species_pattern = wrap_opt_str_fn(py_get(obj, "resolve_species_pattern", "resolveSpeciesPattern"));
    ctx.resolve_param = wrap_opt_double_fn(py_get(obj, "resolve_param", "resolveParam"));
    ctx.is_param = wrap_bool_fn(py_get(obj, "is_param", "isParam"));
    ctx.method = py_str_field(obj, "method", nullptr, "ode");
    ctx.scheduled_events_present = py_bool_field(obj, "scheduled_events_present", nullptr, false);
    py::object set_times = py_get(obj, "scheduled_execution_times");
    if (!set_times.is_none()) for (auto t : set_times) ctx.scheduled_execution_times.push_back(py_double_val(t));
    ctx.seed = py_opt_str_field(obj, "seed");
    ctx.base_t_end = py_double_field(obj, "base_t_end", "baseTEnd", 10.0);
    ctx.base_steps = py_int_field(obj, "base_steps", "baseSteps", 100);
    ctx.horizon_specified = py_bool_field(obj, "horizon_specified", nullptr, true);
    ctx.is_compile_time_constant = wrap_bool_fn(py_get(obj, "is_compile_time_constant", "isCompileTimeConstant"));
    ctx.unapplied_algebraic_rule = py_bool_field(obj, "unapplied_algebraic_rule", nullptr, false);
    ctx.resolve_constant = wrap_opt_double_fn(py_get(obj, "resolve_constant"));
    ctx.expand_functions = wrap_str_fn(py_get(obj, "expand_functions"));
    ctx.is_compartment = wrap_bool_fn(py_get(obj, "is_compartment"));
    ctx.resolve_static_compartment_volume = wrap_opt_double_fn(py_get(obj, "resolve_static_compartment_volume"));
    ctx.resolve_initial_value = wrap_opt_double_fn(py_get(obj, "resolve_initial_value"));

    py::object rre_fn = py_get(obj, "resolve_rate_rule_expression_for_event");
    ctx.resolve_rate_rule_expression_for_event = [rre_fn](const std::string& s, const bng::atomizer::SBMLEvent& ev) -> std::optional<std::string> {
        if (rre_fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::object res = rre_fn(s, py_make_event_ns(ev));
        if (res.is_none()) return std::nullopt;
        return py::str(res).cast<std::string>();
    };
    ctx.resolve_affine_rate = wrap_opt_pair_dd_fn(py_get(obj, "resolve_affine_rate"));
    ctx.resolve_affine_rate_for_event = wrap_opt_pair_dd_ev_fn(py_get(obj, "resolve_affine_rate_for_event"));
    ctx.resolve_affine_priority_rate = wrap_opt_pair_dd_ev_fn(py_get(obj, "resolve_affine_priority_rate"));
    ctx.resolve_exponential_rate = wrap_opt_pair_dd_fn(py_get(obj, "resolve_exponential_rate"));
    ctx.resolve_exponential_rate_for_event = wrap_opt_pair_dd_ev_fn(py_get(obj, "resolve_exponential_rate_for_event"));
    ctx.resolve_square_linear_rate_for_event = wrap_opt_pair_dd_ev_fn(py_get(obj, "resolve_square_linear_rate_for_event"));
    ctx.resolve_species_volume_change_for_event = wrap_opt_pair_dd_ev_fn(py_get(obj, "resolve_species_volume_change_for_event"));

    py::object rvat_fn = py_get(obj, "resolve_event_volume_assignment_targets");
    ctx.resolve_event_volume_assignment_targets = [rvat_fn](const std::string& s, const bng::atomizer::SBMLEvent& ev) -> std::vector<std::string> {
        std::vector<std::string> out;
        if (rvat_fn.is_none()) return out;
        py::gil_scoped_acquire gil;
        py::object res = rvat_fn(s, py_make_event_ns(ev));
        if (!res.is_none()) for (auto item : res) out.push_back(py_str_val(item));
        return out;
    };
    ctx.resolve_compartment_state_pattern = wrap_opt_str_fn(py_get(obj, "resolve_compartment_state_pattern"));
    py::object rscv_fn = py_get(obj, "resolve_species_concentration_volume");
    ctx.resolve_species_concentration_volume = [rscv_fn](const std::string& s, const bng::atomizer::SBMLEvent& ev, double t) -> std::optional<double> {
        if (rscv_fn.is_none()) return 1.0;
        py::gil_scoped_acquire gil;
        py::object res = rscv_fn(s, py_make_event_ns(ev), t);
        if (res.is_none()) return std::nullopt;
        return py::float_(res).cast<double>();
    };

    py::object rqr_fn = py_get(obj, "resolve_quadratic_rate_for_event");
    ctx.resolve_quadratic_rate_for_event = [rqr_fn](const std::string& s, const bng::atomizer::SBMLEvent& ev) -> std::optional<std::array<double, 4>> {
        if (rqr_fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::object res = rqr_fn(s, py_make_event_ns(ev));
        if (res.is_none()) return std::nullopt;
        py::sequence seq = res.cast<py::sequence>();
        return std::array<double, 4>{py_double_val(seq[0]), py_double_val(seq[1]), py_double_val(seq[2]), py_double_val(seq[3])};
    };
    py::object rqsv_fn = py_get(obj, "resolve_quadratic_state_values_for_event");
    ctx.resolve_quadratic_state_values_for_event = [rqsv_fn](const std::string& s, double v, const bng::atomizer::SBMLEvent& ev) -> std::optional<std::unordered_map<std::string, double>> {
        if (rqsv_fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::object res = rqsv_fn(s, v, py_make_event_ns(ev));
        if (res.is_none()) return std::nullopt;
        std::unordered_map<std::string, double> out;
        for (auto kv : py::dict(res)) out[py_str_val(kv.first)] = py_double_val(kv.second);
        return out;
    };
    py::object rqrfs_fn = py_get(obj, "resolve_quadratic_rate_from_state");
    ctx.resolve_quadratic_rate_from_state = [rqrfs_fn](const std::string& s, const bng::atomizer::SBMLEvent& ev, const std::unordered_map<std::string, double>& st) -> std::optional<std::array<double, 4>> {
        if (rqrfs_fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::dict d;
        for (const auto& [k, val] : st) d[py::str(k)] = val;
        py::object res = rqrfs_fn(s, py_make_event_ns(ev), d);
        if (res.is_none()) return std::nullopt;
        py::sequence seq = res.cast<py::sequence>();
        return std::array<double, 4>{py_double_val(seq[0]), py_double_val(seq[1]), py_double_val(seq[2]), py_double_val(seq[3])};
    };
    py::object rqsvfs_fn = py_get(obj, "resolve_quadratic_state_values_from_state");
    ctx.resolve_quadratic_state_values_from_state = [rqsvfs_fn](const std::string& s, double v, const bng::atomizer::SBMLEvent& ev, const std::unordered_map<std::string, double>& st) -> std::optional<std::unordered_map<std::string, double>> {
        if (rqsvfs_fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::dict d;
        for (const auto& [k, val] : st) d[py::str(k)] = val;
        py::object res = rqsvfs_fn(s, v, py_make_event_ns(ev), d);
        if (res.is_none()) return std::nullopt;
        std::unordered_map<std::string, double> out;
        for (auto kv : py::dict(res)) out[py_str_val(kv.first)] = py_double_val(kv.second);
        return out;
    };

    py::object rrr_fn = py_get(obj, "resolve_reaction_rate_for_event");
    ctx.resolve_reaction_rate_for_event = [rrr_fn](const std::string& s, const bng::atomizer::SBMLEvent& ev) -> std::optional<double> {
        if (rrr_fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::object res = rrr_fn(s, py_make_event_ns(ev));
        if (res.is_none()) return std::nullopt;
        return py::float_(res).cast<double>();
    };
    py::object rprr_fn = py_get(obj, "resolve_priority_reaction_rate_for_event");
    ctx.resolve_priority_reaction_rate_for_event = [rprr_fn](const std::string& s, const bng::atomizer::SBMLEvent& ev, const std::unordered_map<std::string, double>* st) -> std::optional<double> {
        if (rprr_fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::object d = py::none();
        if (st != nullptr) {
            py::dict sd;
            for (const auto& [k, val] : *st) sd[py::str(k)] = val;
            d = sd;
        }
        py::object res = rprr_fn(s, py_make_event_ns(ev), d);
        if (res.is_none()) return std::nullopt;
        return py::float_(res).cast<double>();
    };
    py::object rpav_fn = py_get(obj, "resolve_priority_assignment_value");
    ctx.resolve_priority_assignment_value = [rpav_fn](const std::string& s, double t, const bng::atomizer::SBMLEvent& ev, const std::unordered_map<std::string, double>& st) -> std::optional<double> {
        if (rpav_fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::dict d;
        for (const auto& [k, val] : st) d[py::str(k)] = val;
        py::object res = rpav_fn(s, t, py_make_event_ns(ev), d);
        if (res.is_none()) return std::nullopt;
        return py::float_(res).cast<double>();
    };
    py::object rarv_fn = py_get(obj, "resolve_assignment_rule_value_for_event");
    ctx.resolve_assignment_rule_value_for_event = [rarv_fn](const std::string& s, double t, const bng::atomizer::SBMLEvent& ev, const std::unordered_map<std::string, double>& st) -> std::optional<double> {
        if (rarv_fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::dict d;
        for (const auto& [k, val] : st) d[py::str(k)] = val;
        py::object res = rarv_fn(s, t, py_make_event_ns(ev), d);
        if (res.is_none()) return std::nullopt;
        return py::float_(res).cast<double>();
    };
    ctx.resolve_priority_initial_parameter_value = wrap_opt_double_fn(py_get(obj, "resolve_priority_initial_parameter_value"));
    ctx.resolve_rate_reset = wrap_opt_pair_dd_fn(py_get(obj, "resolve_rate_reset"));
    ctx.resolve_rate_rule_state_pattern = wrap_opt_str_fn(py_get(obj, "resolve_rate_rule_state_pattern"));
    ctx.static_event_state = py_bool_field(obj, "static_event_state", nullptr, false);

    py::object rfoc_fn = py_get(obj, "resolve_first_order_cycle_event_system");
    ctx.resolve_first_order_cycle_event_system = [rfoc_fn]() -> std::optional<std::pair<std::array<std::string, 3>, std::array<double, 3>>> {
        if (rfoc_fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::object res = rfoc_fn();
        if (res.is_none()) return std::nullopt;
        py::sequence seq = res.cast<py::sequence>();
        py::sequence sp = seq[0].cast<py::sequence>();
        py::sequence rt = seq[1].cast<py::sequence>();
        return std::make_pair(
            std::array<std::string, 3>{py_str_val(sp[0]), py_str_val(sp[1]), py_str_val(sp[2])},
            std::array<double, 3>{py_double_val(rt[0]), py_double_val(rt[1]), py_double_val(rt[2])});
    };
    py::object rfot_fn = py_get(obj, "resolve_first_order_transfer_event_system");
    ctx.resolve_first_order_transfer_event_system = [rfot_fn]() -> std::optional<std::tuple<std::string, std::string, double>> {
        if (rfot_fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::object res = rfot_fn();
        if (res.is_none()) return std::nullopt;
        py::sequence seq = res.cast<py::sequence>();
        return std::make_tuple(py_str_val(seq[0]), py_str_val(seq[1]), py_double_val(seq[2]));
    };
    py::object rfoch_fn = py_get(obj, "resolve_first_order_chain_event_system");
    ctx.resolve_first_order_chain_event_system = [rfoch_fn]() -> std::optional<std::tuple<std::string, std::string, std::string, double, double>> {
        if (rfoch_fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::object res = rfoch_fn();
        if (res.is_none()) return std::nullopt;
        py::sequence seq = res.cast<py::sequence>();
        return std::make_tuple(py_str_val(seq[0]), py_str_val(seq[1]), py_str_val(seq[2]), py_double_val(seq[3]), py_double_val(seq[4]));
    };

    py::object rns_fn = py_get(obj, "resolve_native_state");
    ctx.resolve_native_state = [rns_fn](const std::string& s) -> std::optional<bng::atomizer::NativeStateTarget> {
        if (rns_fn.is_none()) return std::nullopt;
        py::gil_scoped_acquire gil;
        py::object res = rns_fn(s);
        if (res.is_none()) return std::nullopt;
        bng::atomizer::NativeStateTarget nt;
        nt.observable = py_str_field(res, "observable");
        nt.amount_factor = py_double_field(res, "amount_factor", nullptr, 1.0);
        nt.compartment = py_str_field(res, "compartment");
        nt.volume_observable = py_opt_str_field(res, "volume_observable");
        return nt;
    };
    ctx.resolve_native_parameter = wrap_opt_str_fn(py_get(obj, "resolve_native_parameter"));
    ctx.resolve_native_assignment_function = wrap_opt_str_fn(py_get(obj, "resolve_native_assignment_function"));
    ctx.resolve_explicit_rate_rule_expression = wrap_opt_str_fn(py_get(obj, "resolve_explicit_rate_rule_expression"));
    ctx.has_reactions = py_bool_field(obj, "has_reactions", nullptr, false);
    ctx.has_reaction_reading_rate_rule = py_bool_field(obj, "has_reaction_reading_rate_rule", nullptr, false);

    py::object rcvr_fn = py_get(obj, "resolve_compartment_volume_rescales");
    ctx.resolve_compartment_volume_rescales = [rcvr_fn](const std::string& c, const bng::atomizer::SBMLEvent& ev, double t, double nv, const std::set<std::string>& assigned) {
        std::vector<std::tuple<std::string, std::string, double>> out;
        if (rcvr_fn.is_none()) return out;
        py::gil_scoped_acquire gil;
        py::set aset;
        for (const auto& x : assigned) aset.add(x);
        py::object res = rcvr_fn(c, py_make_event_ns(ev), t, nv, aset);
        if (!res.is_none()) {
            for (auto item : res) {
                py::sequence seq = item.cast<py::sequence>();
                out.emplace_back(py_str_val(seq[0]), py_str_val(seq[1]), py_double_val(seq[2]));
            }
        }
        return out;
    };

    py::object dvs = py_get(obj, "delayed_volume_snapshots");
    if (!dvs.is_none()) {
        for (auto kv : py::dict(dvs)) {
            py::sequence kseq = kv.first.cast<py::sequence>();
            py::sequence vseq = kv.second.cast<py::sequence>();
            std::vector<std::string> snaps;
            for (auto s : vseq[1]) snaps.push_back(py_str_val(s));
            ctx.delayed_volume_snapshots[{py_str_val(kseq[0]), py_str_val(kseq[1]), py_str_val(kseq[2])}] =
                {py_str_val(vseq[0]), std::move(snaps)};
        }
    }
    py::object otv = py_get(obj, "or_trigger_vars");
    if (!otv.is_none()) {
        for (auto kv : py::dict(otv)) {
            py::sequence kseq = kv.first.cast<py::sequence>();
            py::sequence vseq = kv.second.cast<py::sequence>();
            std::vector<std::string> vars;
            for (auto s : vseq[1]) vars.push_back(py_str_val(s));
            ctx.or_trigger_vars[{py_str_val(kseq[0]), py_str_val(kseq[1])}] =
                {py_str_val(vseq[0]), std::move(vars)};
        }
    }
    ctx.resolve_assignment_rule_expression = wrap_opt_str_fn(py_get(obj, "resolve_assignment_rule_expression"));
    ctx.is_algebraic_state = wrap_bool_fn(py_get(obj, "is_algebraic_state"));
    return ctx;
}

py::object py_fold_numeric(const std::string& expression, const py::object& resolve_fn) {
    auto fn = wrap_opt_double_fn(resolve_fn);
    return opt_double_to_py(bng::atomizer::fold_numeric(expression, fn));
}
py::object py_parse_time_threshold(const std::string& trigger) {
    return opt_str_to_py(bng::atomizer::parse_time_threshold(trigger));
}
std::string py_complement_negated_comparison(const std::string& trigger) {
    return bng::atomizer::complement_negated_comparison(trigger);
}
py::dict py_synthesize_event_actions(const py::object& events_obj, const py::object& context_obj) {
    std::vector<bng::atomizer::SBMLEvent> events;
    for (auto item : events_obj) events.push_back(py_to_sbml_event(item));
    auto ctx = py_to_event_context(context_obj);
    bng::atomizer::EventTranslationResult res = bng::atomizer::synthesize_event_actions(events, ctx);
    py::dict d;
    d["actions_block"] = opt_str_to_py(res.actions_block);
    d["converted"] = res.converted;
    py::list untrans;
    for (const auto& [ev, reason] : res.untranslated) {
        untrans.append(py::make_tuple(event_to_py(ev), reason));
    }
    d["untranslated"] = untrans;
    d["horizon_limited"] = res.horizon_limited;
    py::list stimes;
    for (double t : res.scheduled_times) stimes.append(t);
    d["scheduled_times"] = stimes;
    return d;
}
py::dict py_lower_native_events(const py::object& events_obj, const py::object& context_obj) {
    std::vector<bng::atomizer::SBMLEvent> events;
    for (auto item : events_obj) events.push_back(py_to_sbml_event(item));
    auto ctx = py_to_event_context(context_obj);
    auto res = bng::atomizer::lower_native_events(events, ctx);
    py::dict d;
    d["block"] = opt_str_to_py(res.block);
    d["reason"] = opt_str_to_py(res.reason);
    return d;
}
py::list py_expand_cosh_assignment_rule_events(
    const py::object& events_obj,
    const py::object& rules_obj,
    const py::object& resolve_constant_fn,
    const py::object& expand_functions_fn) {
    std::vector<bng::atomizer::SBMLEvent> events;
    for (auto item : events_obj) events.push_back(py_to_sbml_event(item));
    std::vector<bng::atomizer::SBMLRule> rules;
    for (auto item : rules_obj) rules.push_back(py_to_sbml_rule(item));
    auto res = bng::atomizer::expand_cosh_assignment_rule_events(
        events, rules, wrap_opt_double_fn(resolve_constant_fn), wrap_str_fn(expand_functions_fn));
    py::list out;
    for (const auto& ev : res) out.append(event_to_py(ev));
    return out;
}
py::object py_expand_static_parameter_event_system(
    const py::object& events_obj,
    double t_end,
    const std::vector<std::string>& parameter_ids,
    const py::object& resolve_initial_fn,
    const py::object& affine_rate_params_obj,
    const py::object& expand_functions_fn) {
    std::vector<bng::atomizer::SBMLEvent> events;
    for (auto item : events_obj) events.push_back(py_to_sbml_event(item));
    std::unordered_map<std::string, double> affine_params;
    if (!affine_rate_params_obj.is_none()) {
        for (auto kv : py::dict(affine_rate_params_obj)) {
            affine_params[py_str_val(kv.first)] = py_double_val(kv.second);
        }
    }
    auto res = bng::atomizer::expand_static_parameter_event_system(
        events, t_end, parameter_ids, wrap_opt_double_fn(resolve_initial_fn), affine_params, wrap_str_fn(expand_functions_fn));
    if (!res.has_value()) return py::none();
    py::list out;
    for (const auto& ev : *res) out.append(event_to_py(ev));
    return out;
}
py::object py_first_order_cycle_trajectory(const std::vector<double>& state, const std::vector<double>& rates) {
    auto res = bng::atomizer::_first_order_cycle_trajectory(state, rates);
    if (!res.has_value()) return py::none();
    return py::cast(*res);
}
py::object py_first_order_cycle_next_trigger_crossing(
    const std::vector<double>& state,
    const std::vector<double>& rates,
    double threshold,
    const std::string& op,
    double horizon) {
    auto res = bng::atomizer::_first_order_cycle_next_trigger_crossing(state, rates, threshold, op, horizon);
    if (!res.has_value()) return py::none();
    return py::make_tuple(res->first, res->second);
}
py::object py_split_arguments(const std::string& expression) {
    auto res = bng::atomizer::_split_arguments(expression);
    if (!res.has_value()) return py::none();
    py::list out;
    for (const auto& s : *res) out.append(s);
    return out;
}
py::object py_match_comparison_call(const std::string& expression) {
    auto res = bng::atomizer::_match_comparison_call(expression);
    if (!res.has_value()) return py::none();
    return py::make_tuple(res->first, res->second);
}
py::object py_parse_affine_state_threshold(const std::string& trigger) {
    auto res = bng::atomizer::_parse_affine_state_threshold(trigger);
    if (!res.has_value()) return py::none();
    return py::make_tuple(std::get<0>(*res), std::get<1>(*res), std::get<2>(*res));
}
py::object py_parse_delayed_affine_state_interval(const std::string& trigger) {
    auto res = bng::atomizer::_parse_delayed_affine_state_interval(trigger);
    if (!res.has_value()) return py::none();
    py::list pairs;
    for (const auto& [a, b] : std::get<2>(*res)) pairs.append(py::make_tuple(a, b));
    return py::make_tuple(std::get<0>(*res), std::get<1>(*res), pairs);
}
py::object py_parse_gated_affine_state_threshold(const std::string& trigger, const py::object& fold_static_fn) {
    auto res = bng::atomizer::_parse_gated_affine_state_threshold(trigger, wrap_opt_double_fn(fold_static_fn));
    if (!res.has_value()) return py::none();
    py::list l1, l2;
    for (const auto& x : std::get<1>(*res)) l1.append(x);
    for (const auto& x : std::get<2>(*res)) l2.append(x);
    return py::make_tuple(std::get<0>(*res), l1, l2, std::get<3>(*res));
}
py::object py_parse_gated_time_window(const std::string& trigger, const py::object& fold_static_fn) {
    auto res = bng::atomizer::_parse_gated_time_window(trigger, wrap_opt_double_fn(fold_static_fn));
    if (!res.has_value()) return py::none();
    py::list l0, l1;
    for (const auto& x : std::get<0>(*res)) l0.append(x);
    for (const auto& x : std::get<1>(*res)) l1.append(x);
    return py::make_tuple(l0, l1, std::get<2>(*res));
}
py::object py_parse_periodic_reset_trigger(const std::string& trigger) {
    auto res = bng::atomizer::_parse_periodic_reset_trigger(trigger);
    if (!res.has_value()) return py::none();
    return py::make_tuple(std::get<0>(*res), std::get<1>(*res), std::get<2>(*res));
}
py::object py_parse_rate_of_state_threshold(const std::string& trigger) {
    auto res = bng::atomizer::_parse_rate_of_state_threshold(trigger);
    if (!res.has_value()) return py::none();
    return py::make_tuple(std::get<0>(*res), std::get<1>(*res), std::get<2>(*res));
}
py::object py_parse_scaled_state_threshold(const std::string& trigger, const py::object& resolve_scale_fn) {
    auto res = bng::atomizer::_parse_scaled_state_threshold(trigger, wrap_opt_double_fn(resolve_scale_fn));
    if (!res.has_value()) return py::none();
    return py::make_tuple(std::get<0>(*res), std::get<1>(*res), std::get<2>(*res), std::get<3>(*res));
}
py::object py_parse_scaled_time_threshold(const std::string& trigger) {
    auto res = bng::atomizer::_parse_scaled_time_threshold(trigger);
    if (!res.has_value()) return py::none();
    return py::make_tuple(res->first, res->second);
}
py::object py_parse_state_difference_threshold(const std::string& trigger) {
    auto res = bng::atomizer::_parse_state_difference_threshold(trigger);
    if (!res.has_value()) return py::none();
    return py::make_tuple(std::get<0>(*res), std::get<1>(*res), std::get<2>(*res));
}
py::object py_parse_time_window(const std::string& trigger) {
    auto res = bng::atomizer::_parse_time_window(trigger);
    if (!res.has_value()) return py::none();
    py::list l0, l1;
    for (const auto& x : res->first) l0.append(x);
    for (const auto& x : res->second) l1.append(x);
    return py::make_tuple(l0, l1);
}
py::object py_pure_time_trigger_truth_on_tail(
    const std::string& expanded,
    const py::object& is_time_fn,
    const py::object& resolve_constant_fn,
    double time_lower) {
    auto res = bng::atomizer::_pure_time_trigger_truth_on_tail(
        expanded, wrap_bool_fn(is_time_fn), wrap_opt_double_fn(resolve_constant_fn), time_lower);
    return opt_bool_to_py(res);
}
py::object py_quadratic_crossing_time(double initial, double target, double quadratic, double linear, double constant) {
    return opt_double_to_py(bng::atomizer::_quadratic_crossing_time(initial, target, quadratic, linear, constant));
}
py::object py_quadratic_state_at_time(double initial, double quadratic, double linear, double constant, double time) {
    return opt_double_to_py(bng::atomizer::_quadratic_state_at_time(initial, quadratic, linear, constant, time));
}
py::object py_native_trigger_expression(const py::object& event_obj, const py::object& context_obj, bool instantaneous) {
    auto ev = py_to_sbml_event(event_obj);
    auto ctx = py_to_event_context(context_obj);
    return opt_str_to_py(bng::atomizer::_native_trigger_expression(ev, ctx, instantaneous));
}

} // namespace

void bind_atomizer(py::module_& m) {
    py::class_<bng::atomizer::FirstOrderCycleTrajectory>(m, "_FirstOrderCycleTrajectory")
        .def(py::init([](double total,
                         std::array<double, 3> rates,
                         std::array<double, 3> equilibrium,
                         double mu,
                         double discriminant,
                         double u,
                         double w,
                         double v,
                         double z,
                         double a11,
                         double a12,
                         double a21,
                         double a22) {
                 return bng::atomizer::FirstOrderCycleTrajectory{
                     total, rates, equilibrium, mu, discriminant, u, w, v, z, a11, a12, a21, a22};
             }),
             py::arg("total"),
             py::arg("rates"),
             py::arg("equilibrium"),
             py::arg("mu"),
             py::arg("discriminant"),
             py::arg("u"),
             py::arg("w"),
             py::arg("v"),
             py::arg("z"),
             py::arg("a11"),
             py::arg("a12"),
             py::arg("a21"),
             py::arg("a22"))
        .def_readonly("total", &bng::atomizer::FirstOrderCycleTrajectory::total)
        .def_property_readonly("rates", [](const bng::atomizer::FirstOrderCycleTrajectory& t) {
            return py::make_tuple(t.rates[0], t.rates[1], t.rates[2]);
        })
        .def_property_readonly("equilibrium", [](const bng::atomizer::FirstOrderCycleTrajectory& t) {
            return py::make_tuple(t.equilibrium[0], t.equilibrium[1], t.equilibrium[2]);
        })
        .def_readonly("mu", &bng::atomizer::FirstOrderCycleTrajectory::mu)
        .def_readonly("discriminant", &bng::atomizer::FirstOrderCycleTrajectory::discriminant)
        .def_readonly("u", &bng::atomizer::FirstOrderCycleTrajectory::u)
        .def_readonly("w", &bng::atomizer::FirstOrderCycleTrajectory::w)
        .def_readonly("v", &bng::atomizer::FirstOrderCycleTrajectory::v)
        .def_readonly("z", &bng::atomizer::FirstOrderCycleTrajectory::z)
        .def_readonly("a11", &bng::atomizer::FirstOrderCycleTrajectory::a11)
        .def_readonly("a12", &bng::atomizer::FirstOrderCycleTrajectory::a12)
        .def_readonly("a21", &bng::atomizer::FirstOrderCycleTrajectory::a21)
        .def_readonly("a22", &bng::atomizer::FirstOrderCycleTrajectory::a22)
        .def_property_readonly("discriminant_tolerance", &bng::atomizer::FirstOrderCycleTrajectory::discriminant_tolerance)
        .def("state_at", [](const bng::atomizer::FirstOrderCycleTrajectory& t, double elapsed) -> py::object {
            auto res = t.state_at(elapsed);
            if (!res.has_value()) return py::none();
            return py::make_tuple((*res)[0], (*res)[1], (*res)[2]);
        })
        .def("first_derivative", [](const bng::atomizer::FirstOrderCycleTrajectory& t, double elapsed) -> py::object {
            return opt_double_to_py(t.first_derivative(elapsed));
        })
        .def("extrema_times", [](const bng::atomizer::FirstOrderCycleTrajectory& t, double horizon) -> py::object {
            auto res = t.extrema_times(horizon);
            if (!res.has_value()) return py::none();
            py::list out;
            for (double v : *res) out.append(v);
            return out;
        });

    m.def("standardize_name", &py_standardize_name, py::arg("value"));
    m.def("convert_bng_xml_to_bngl_with_diagnostics", &py_convert_bng_xml_to_bngl_with_diagnostics, py::arg("xml"));
    m.def("read_from_string_with_diagnostics", &py_read_from_string_with_diagnostics, py::arg("pattern_str"));

    // Parser helpers
    m.def("flatten_comp_package", &py_flatten_comp_package, py::arg("sbml_xml"), py::arg("source_path") = py::none());
    m.def("mathml_to_formula_xml", &py_mathml_to_formula_xml, py::arg("mathml_xml"), py::arg("parenthesize") = false);
    m.def("evaluate_static_arithmetic", &py_evaluate_static_arithmetic,
          py::arg("expression"), py::arg("symbols"), py::arg("functions") = py::none(), py::arg("function_stack") = std::vector<std::string>{});

    // Math builtins helpers
    m.def("math_builtin_formula", &py_math_builtin_formula, py::arg("name"), py::arg("arguments"));
    m.def("lower_math_builtin", &py_lower_math_builtin, py::arg("name"), py::arg("arguments"));
    m.def("evaluate_math_builtin", &py_evaluate_math_builtin, py::arg("name"), py::arg("values"));
    m.def("evaluate_real_root", &py_evaluate_real_root, py::arg("degree"), py::arg("radicand"));
    m.def("format_number", &py_format_number, py::arg("value"));
    m.def("convert_math_function", &py_convert_math_function, py::arg("math_string"));

    // Annotation helpers
    m.def("parse_resource_uri", &py_parse_resource_uri, py::arg("uri"));
    m.def("extract_uniprot_ids", &py_extract_uniprot_ids, py::arg("resources"));
    m.def("extract_go_terms", &py_extract_go_terms, py::arg("resources"));
    m.def("parse_species_annotations", &py_parse_species_annotations, py::arg("species"));
    m.def("get_all_annotations", &py_get_all_annotations, py::arg("model"));
    m.def("get_annotations_by_database", &py_get_annotations_by_database, py::arg("model"), py::arg("database"));
    m.def("get_annotations_by_qualifier", &py_get_annotations_by_qualifier, py::arg("model"), py::arg("qualifier_type"), py::arg("qualifier") = py::none());
    m.def("get_annotations_by_qualifier_resources", &py_get_annotations_by_qualifier_resources, py::arg("annotations"), py::arg("qualifier"), py::arg("is_biological") = true);
    m.def("find_equivalent_species", &py_find_equivalent_species, py::arg("model"));
    m.def("get_canonical_species", &py_get_canonical_species, py::arg("equivalence_map"), py::arg("model"));
    m.def("build_rdf_database", &py_build_rdf_database, py::arg("model"), py::arg("filter_string") = py::none());
    m.def("get_equivalence", &py_get_equivalence, py::arg("species_id"), py::arg("rdf_database"));
    m.def("compute_annotation_stats", &py_compute_annotation_stats, py::arg("model"));
    m.def("extract_uniprot_accessions", &py_extract_uniprot_accessions, py::arg("model"));
    m.def("annotations_to_yaml", &py_annotations_to_yaml, py::arg("model"), py::arg("annotation_map"));
    m.def("annotations_to_json", &py_annotations_to_json, py::arg("model"), py::arg("annotation_map"));

    // Metadata helpers
    m.def("extract_package_metadata_xml", &py_extract_package_metadata_xml, py::arg("sbml_xml"));
    m.def("recover_package_metadata_from_payload", &py_recover_package_metadata_from_payload, py::arg("payload_text"));
    m.def("attach_preserved_package_metadata", &py_attach_preserved_package_metadata, py::arg("sbml_xml"), py::arg("source_metadata_json"));
    m.def("source_metadata_summary", &py_source_metadata_summary, py::arg("model"));
    m.def("metadata_payload", &py_metadata_payload, py::arg("model"));
    m.def("source_metadata_payload", &py_source_metadata_payload, py::arg("model"));

    // Units helpers
    m.def("unit_conversion_factor", &py_unit_conversion_factor, py::arg("terms"));
    m.def("decimal_conversion_factor_str", &py_decimal_conversion_factor_str, py::arg("terms"));
    m.def("resolve_unit_factor", &py_resolve_unit_factor, py::arg("unit_id"), py::arg("model"));
    m.def("resolve_decimal_unit_factor_str", &py_resolve_decimal_unit_factor_str, py::arg("unit_id"), py::arg("model"));
    m.def("scaled_value_str", &py_scaled_value_str, py::arg("value"), py::arg("factor_str") = py::none(), py::arg("fallback") = 1.0);
    m.def("apply_unit_scaling", &py_apply_unit_scaling, py::arg("model"));

    // Arrays helpers
    m.def("has_arrays_constructs", &py_has_arrays_constructs, py::arg("sbml_xml"));
    m.def("flatten_arrays_sbml", &py_flatten_arrays_sbml, py::arg("sbml_xml"));
    m.def("flatten_arrays_package", &py_flatten_arrays_package, py::arg("sbml_xml"));

    // Multi helpers
    m.def("has_multi_constructs", &py_has_multi_constructs, py::arg("sbml_xml"));
    m.def("parse_multi_package", &py_parse_multi_package, py::arg("sbml_xml"));

    // Fast reactions helper
    m.def("lower_fast_reactions", &py_lower_fast_reactions, py::arg("model"), py::arg("native_dae_runtime") = false);

    // Rulifier helpers
    m.def("build_state_transition_diagram", &py_build_state_transition_diagram, py::arg("rules"), py::arg("molecule_name"), py::arg("component_name"));
    m.def("extract_transformation_center", &py_extract_transformation_center, py::arg("rule"));
    m.def("extract_transformation_context", &py_extract_transformation_context, py::arg("rule"));
    m.def("species_equal", &py_species_equal, py::arg("first"), py::arg("second"));
    m.def("group_by_reaction_center", &py_group_by_reaction_center, py::arg("rules"));
    m.def("find_redundant_rules", &py_find_redundant_rules, py::arg("rules"));
    m.def("collapse_redundant_rules", &py_collapse_redundant_rules, py::arg("rules"));
    m.def("extract_parameters_from_rules", &py_extract_parameters_from_rules, py::arg("rules"));
    m.def("analyze_rate_law", &py_analyze_rate_law, py::arg("rate"), py::arg("reactant_species"));

    // Core helpers
    m.def("levenshtein", &py_levenshtein, py::arg("left"), py::arg("right"));
    m.def("similarity", &py_similarity, py::arg("left"), py::arg("right"));
    m.def("longest_common_substring", &py_longest_common_substring, py::arg("left"), py::arg("right"));
    m.def("find_longest_substring", &py_find_longest_substring, py::arg("left"), py::arg("right"));
    m.def("get_differences", &py_get_differences, py::arg("shorter"), py::arg("longer"));
    m.def("define_edit_distance_matrix", &py_define_edit_distance_matrix, py::arg("species_names"), py::arg("similarity_threshold") = 4);
    m.def("analyze_naming_conventions", &py_analyze_naming_conventions, py::arg("species_names"), py::arg("patterns") = py::none(), py::arg("similarity_threshold") = 4);
    m.def("normalize_sbo_term", &py_normalize_sbo_term, py::arg("value"));
    m.def("sbo_modification", &py_sbo_modification, py::arg("sbo_term"));
    m.def("infer_modification", &py_infer_modification, py::arg("species_name"), py::arg("base_species"), py::arg("patterns") = py::none());
    m.def("classify_reaction", &py_classify_reaction, py::arg("reaction"), py::arg("model") = py::none());
    m.def("analyze_reactions", &py_analyze_reactions, py::arg("model"));
    m.def("analyze_structural_topology", &py_analyze_structural_topology, py::arg("model"));
    m.def("topological_sort_species", &py_topological_sort, py::arg("species_ids"), py::arg("dependencies"));
    m.def("compute_weights", &py_compute_weights, py::arg("species_ids"), py::arg("dependencies"));
    m.def("build_species_composition_table", &py_build_species_composition_table,
          py::arg("model"), py::arg("use_id") = false, py::arg("use_annotations") = true, py::arg("atomize") = false, py::arg("naming_conventions") = py::none());
    m.def("disambiguate_colliding_species", &py_disambiguate_colliding_species, py::arg("sct"), py::arg("model"), py::arg("atomize") = false);
    m.def("get_molecule_types", &py_get_molecule_types, py::arg("sct"), py::arg("explicit_patterns") = py::none());
    m.def("reconcile_sct", &py_reconcile_sct, py::arg("sct"), py::arg("molecule_types"), py::arg("preserve_partial") = false);
    m.def("get_seed_species", &py_get_seed_species, py::arg("sct"), py::arg("model"));
    m.def("structural_report", &py_structural_report, py::arg("sct"));

    // Writer helpers
    m.def("id_runs", &py_id_runs, py::arg("expression"));
    m.def("rewrite_zero_argument_calls", &py_rewrite_declared_id_runs_append_parens, py::arg("expression"), py::arg("names"));
    m.def("bngl_reaction", &py_bngl_reaction,
          py::arg("reactants"), py::arg("products"), py::arg("rate"), py::arg("tags"),
          py::arg("translator") = py::none(), py::arg("is_compartments") = false, py::arg("reversible") = true,
          py::arg("comment") = "", py::arg("reaction_name") = py::none());
    m.def("convert_math_expression", &py_convert_math_expression, py::arg("expression"), py::arg("protected") = py::none());
    m.def("extend_function", &py_extend_function, py::arg("function_string"), py::arg("parameter_dict"), py::arg("function_definitions"));
    m.def("inline_sbml_functions", &py_inline_sbml_functions, py::arg("expression"), py::arg("function_definitions"));
    m.def("_reserved_model_names", &py_reserved_model_names, py::arg("model"));
    m.def("_synthetic_amount_observable_name", &py_synthetic_amount_observable_name, py::arg("identifier"), py::arg("reserved_names"));
    m.def("curate_parameters", &py_curate_parameters, py::arg("parameters"));
    m.def("bngl_function", &py_bngl_function,
          py::arg("rule"), py::arg("function_title") = "", py::arg("reactants") = py::none(), py::arg("compartments") = py::none(),
          py::arg("parameter_dict") = py::none(), py::arg("reaction_dict") = py::none(), py::arg("assignment_rule_variables") = py::none(),
          py::arg("observable_ids") = py::none(), py::arg("species_to_has_only_substance_units") = py::none(),
          py::arg("observable_converted_rules") = py::none(), py::arg("species_with_conc_functions") = py::none(),
          py::arg("sbml_to_bngl_id") = py::none(), py::arg("rate_rule_variables") = py::none(),
          py::arg("reserved_amt_names") = py::none(), py::arg("protected") = py::none());
    m.def("split_reversible_rate", &py_split_reversible_rate, py::arg("rate_expression"));
    m.def("check_mass_action", &py_check_mass_action,
          py::arg("rate_expression"), py::arg("divisor_expression"), py::arg("volume_expression"),
          py::arg("parameter_dict"), py::arg("compartments"), py::arg("species_to_compartment"),
          py::arg("assignment_rule_variables") = py::none(), py::arg("reaction_order") = py::none());
    m.def("process_reaction_rate", &py_process_reaction_rate,
          py::arg("reaction"), py::arg("reaction_id"), py::arg("model"),
          py::arg("observable_converted_rules") = py::none(), py::arg("reactant_structures") = py::none(),
          py::arg("conversion_factor") = py::none(), py::arg("replace_loc_params") = true,
          py::arg("synthetic_rate_rule_variables") = py::none(), py::arg("feature_count_overrides") = py::none());
    m.def("write_parameters", &py_write_parameters, py::arg("model"), py::arg("assignment_variables") = py::none(), py::arg("include_local_parameters") = false);
    m.def("write_compartments", &py_write_compartments, py::arg("model"));
    m.def("write_molecule_types", &py_write_molecule_types, py::arg("molecule_types"));
    m.def("write_seed_species", &py_write_seed_species, py::arg("seed_species"), py::arg("sct"), py::arg("model"), py::arg("algebraic_targets") = py::none());
    m.def("write_observables", &py_write_observables, py::arg("model"), py::arg("sct"), py::arg("species_to_pattern"));
    m.def("write_functions", &py_write_functions,
          py::arg("model"), py::arg("synthetic_rate_rule_variables") = py::none(), py::arg("skip_assignment_rules") = py::none(),
          py::arg("keep_parameterized") = false, py::arg("replace_loc_params") = true, py::arg("algebraic_residuals") = false);
    m.def("write_reaction_rules", &py_write_reaction_rules,
          py::arg("model"), py::arg("sct"), py::arg("atomize"), py::arg("observable_converted_rules") = py::none(),
          py::arg("replace_loc_params") = true, py::arg("species_compartment_prefix") = false,
          py::arg("synthetic_rate_rule_variables") = py::none(), py::arg("algebraic_targets") = py::none());
    m.def("write_reaction_rules_mode", &py_write_reaction_rules_mode,
          py::arg("mode"), py::arg("model"), py::arg("sct"), py::arg("observable_converted_rules") = py::none(),
          py::arg("replace_loc_params") = true, py::arg("species_compartment_prefix") = false,
          py::arg("synthetic_rate_rule_variables") = py::none(), py::arg("algebraic_targets") = py::none());
    m.def("generate_bngl", &py_generate_bngl,
          py::arg("model"), py::arg("sct"), py::arg("molecule_types"), py::arg("seed_species"),
          py::arg("atomize") = false, py::arg("actions") = "", py::arg("t_end") = 10.0, py::arg("n_steps") = 100,
          py::arg("replace_loc_params") = true, py::arg("native_dae_runtime") = false);
    m.def("native_algebraic_targets", &py_native_algebraic_targets, py::arg("model"));
    m.def("algebraic_residual_name", &py_algebraic_residual_name, py::arg("index"));
    m.def("_lower_bounded_event_state_delays", &py_lower_bounded_event_state_delays, py::arg("model"), py::arg("t_end") = 100.0);
    m.def("_lowerable_species_assignment_rules", &py_lowerable_species_assignment_rules, py::arg("model"));
    m.def("_rewrite_assignment_rule_references", &py_rewrite_assignment_rule_references,
          py::arg("expression"), py::arg("assignment_rule_variables"), py::arg("rate_rule_variables") = py::none(), py::arg("reserved_amt_names") = py::none());
    m.def("_rewrite_mass_action_symbols", &py_rewrite_mass_action_symbols,
          py::arg("expression"), py::arg("species_to_compartment"), py::arg("compartments") = py::none(),
          py::arg("assignment_rule_variables") = py::none(), py::arg("protected") = py::none());
    m.def("_requires_explicit_compartment_flux", &py_requires_explicit_compartment_flux, py::arg("reaction"), py::arg("model"));
    m.def("_bngl_reactant_symmetry_factorial", &py_bngl_reactant_symmetry_factorial,
          py::arg("species_id"), py::arg("stoichiometry"), py::arg("product_counts"),
          py::arg("reactant_structures") = py::none(), py::arg("product_structures") = py::none());
    m.def("_contains_static_zero_divisor", &py_contains_static_zero_divisor, py::arg("expression"));
    m.def("_protected_math_names", &py_protected_math_names, py::arg("model"));
    m.def("_safe_numeric_expression", &py_safe_numeric_expression, py::arg("expression"), py::arg("variables"));

    // Events helpers
    m.def("fold_numeric", &py_fold_numeric, py::arg("expression"), py::arg("resolve"));
    m.def("parse_time_threshold", &py_parse_time_threshold, py::arg("trigger"));
    m.def("complement_negated_comparison", &py_complement_negated_comparison, py::arg("trigger"));
    m.def("synthesize_event_actions", &py_synthesize_event_actions, py::arg("events"), py::arg("context"));
    m.def("lower_native_events", &py_lower_native_events, py::arg("events"), py::arg("context"));
    m.def("expand_cosh_assignment_rule_events", &py_expand_cosh_assignment_rule_events,
          py::arg("events"), py::arg("rules"), py::arg("resolve_constant"), py::arg("expand_functions") = py::none());
    m.def("expand_static_parameter_event_system", &py_expand_static_parameter_event_system,
          py::arg("events"), py::arg("t_end"), py::arg("parameter_ids"), py::arg("resolve_initial"),
          py::arg("affine_rate_parameters") = py::none(), py::arg("expand_functions") = py::none());
    m.def("_first_order_cycle_trajectory", &py_first_order_cycle_trajectory, py::arg("state"), py::arg("rates"));
    m.def("_first_order_cycle_next_trigger_crossing", &py_first_order_cycle_next_trigger_crossing,
          py::arg("state"), py::arg("rates"), py::arg("threshold"), py::arg("operator"), py::arg("horizon"));
    m.def("_split_arguments", &py_split_arguments, py::arg("expression"));
    m.def("_match_comparison_call", &py_match_comparison_call, py::arg("expression"));
    m.def("_parse_affine_state_threshold", &py_parse_affine_state_threshold, py::arg("trigger"));
    m.def("_parse_delayed_affine_state_interval", &py_parse_delayed_affine_state_interval, py::arg("trigger"));
    m.def("_parse_gated_affine_state_threshold", &py_parse_gated_affine_state_threshold, py::arg("trigger"), py::arg("fold_static"));
    m.def("_parse_gated_time_window", &py_parse_gated_time_window, py::arg("trigger"), py::arg("fold_static"));
    m.def("_parse_periodic_reset_trigger", &py_parse_periodic_reset_trigger, py::arg("trigger"));
    m.def("_parse_rate_of_state_threshold", &py_parse_rate_of_state_threshold, py::arg("trigger"));
    m.def("_parse_scaled_state_threshold", &py_parse_scaled_state_threshold, py::arg("trigger"), py::arg("resolve_scale") = py::none());
    m.def("_parse_scaled_time_threshold", &py_parse_scaled_time_threshold, py::arg("trigger"));
    m.def("_parse_state_difference_threshold", &py_parse_state_difference_threshold, py::arg("trigger"));
    m.def("_parse_time_window", &py_parse_time_window, py::arg("trigger"));
    m.def("_pure_time_trigger_truth_on_tail", &py_pure_time_trigger_truth_on_tail,
          py::arg("expanded"), py::arg("is_time"), py::arg("resolve_constant"), py::arg("time_lower"));
    m.def("_quadratic_crossing_time", &py_quadratic_crossing_time,
          py::arg("initial"), py::arg("target"), py::arg("quadratic"), py::arg("linear"), py::arg("constant"));
    m.def("_quadratic_state_at_time", &py_quadratic_state_at_time,
          py::arg("initial"), py::arg("quadratic"), py::arg("linear"), py::arg("constant"), py::arg("time"));
    m.def("_native_trigger_expression", &py_native_trigger_expression,
          py::arg("event"), py::arg("context"), py::arg("instantaneous"));
    py::dict ns;
    ns["__builtins__"] = py::module_::import("builtins");
    ns["_parse_sbml_ir_cpp"] = py::cpp_function(
        &py_parse_sbml_ir,
        py::arg("sbml_xml"),
        py::arg("source_path") = py::none(),
        py::arg("native_dae_runtime") = false
    );
    ns["_extract_sbml_from_archive_cpp"] = py::cpp_function(
        &py_extract_sbml_from_archive_impl,
        py::arg("data"),
        py::arg("member") = py::none(),
        py::arg("archive_label") = "COMBINE/OMEX"
    );
    ns["_atomize_species_table_cpp"] = py::cpp_function(
        &py_atomize_species_table,
        py::arg("sbml_xml"),
        py::arg("use_id") = false,
        py::arg("use_annotations") = false,
        py::arg("atomize") = false,
        py::arg("naming_conventions") = py::none()
    );
    ns["_rulify_cpp"] = py::cpp_function(
        &py_rulify,
        py::arg("rules"),
        py::arg("molecule_name") = "",
        py::arg("component_name") = ""
    );
    ns["_convert_bng_xml_to_bngl_cpp"] = py::cpp_function(
        &py_convert_bng_xml_to_bngl,
        py::arg("xml")
    );
    ns["_atomize_sbml_cpp"] = py::cpp_function(
        &py_atomize_sbml,
        py::arg("sbml_xml"),
        py::arg("options") = py::none()
    );
    ns["_atomize_archive_cpp"] = py::cpp_function(
        &py_atomize_archive,
        py::arg("data"),
        py::arg("options") = py::none(),
        py::arg("member") = py::none()
    );
    py::exec(R"(
def parse_sbml_ir(sbml_xml, source_path=None, native_dae_runtime=False):
    '''Parse an SBML XML document into the canonical Stage 1 SBMLModel IR dictionary.'''
    return _parse_sbml_ir_cpp(sbml_xml, source_path, native_dae_runtime)

def extract_sbml_from_archive(data, member=None, archive_label="COMBINE/OMEX"):
    '''Extract the primary SBML document and metadata from a COMBINE/OMEX ZIP archive.'''
    return _extract_sbml_from_archive_cpp(data, member, archive_label)

def extract_sbml_from_combine_archive(data, member=None):
    '''Extract the primary SBML document and metadata from a COMBINE/OMEX ZIP archive.'''
    return _extract_sbml_from_archive_cpp(data, member, "COMBINE/OMEX")

def atomize_species_table(sbml_xml, use_id=False, use_annotations=False, atomize=False, naming_conventions=None):
    '''Parse SBML XML and build the species composition table, molecule types, seed species, and structural inference report.'''
    return _atomize_species_table_cpp(sbml_xml, use_id, use_annotations, atomize, naming_conventions)

def rulify(rules, molecule_name="", component_name=""):
    '''Analyze, group, and collapse redundant rules (accepts BNGL strings or structured rule dicts).'''
    return _rulify_cpp(rules, molecule_name, component_name)

def convert_bng_xml_to_bngl(xml):
    '''Convert BioNetGen BNG-XML (BNG-SBML extension) text into a BNGL model string.'''
    return _convert_bng_xml_to_bngl_cpp(xml)

def atomize_sbml(sbml_xml, options=None):
    '''Translate an SBML XML document into BNGL and structured metadata using the C++ atomizer.'''
    return _atomize_sbml_cpp(sbml_xml, options)

def atomizer_capabilities():
    '''Return the implemented C++ atomizer capability flags.'''
    return {
        "ir": True,
        "atomize_species_table": True,
        "rulify": True,
        "bng_xml": True,
        "core_writer": True,
        "events": True,
        "multi": True,
        "arrays": True,
        "fast_reactions": True,
    }


def atomize_archive(data, options=None, member=None):
    '''Extract and translate the primary SBML document from a COMBINE/OMEX archive.'''
    return _atomize_archive_cpp(data, options, member)
)", ns);
    m.attr("parse_sbml_ir") = ns["parse_sbml_ir"];
    m.attr("extract_sbml_from_archive") = ns["extract_sbml_from_archive"];
    m.attr("extract_sbml_from_combine_archive") = ns["extract_sbml_from_combine_archive"];
    m.attr("atomize_species_table") = ns["atomize_species_table"];
    m.attr("rulify") = ns["rulify"];
    m.attr("convert_bng_xml_to_bngl") = ns["convert_bng_xml_to_bngl"];
    m.attr("atomize_sbml") = ns["atomize_sbml"];
    m.attr("atomize_archive") = ns["atomize_archive"];
    m.attr("atomizer_capabilities") = ns["atomizer_capabilities"];
}
