#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <fstream>
#include <string>

#include "actions/ActionDispatch.hpp"
#include "ast/Model.hpp"
#include "engine/NetworkGenerator.hpp"
#include "io/XmlWriter.hpp"
#include "io/NetWriter.hpp"
#include "io/BnglWriter.hpp"
#include "io/SbmlWriter.hpp"
#include "io/SbmlReader.hpp"
#include "io/MatlabWriter.hpp"
#include "io/LatexWriter.hpp"
#include "io/MexWriter.hpp"

namespace py = pybind11;
using namespace bng::ast;
using namespace bng::engine;
using namespace bng::io;

namespace {

void validateExportTfunPaths(const Model& model) {
    const auto& modelSource = model.getSourcePath();
    if (!modelSource.empty() && modelSource != "<string>" &&
        modelSource.has_parent_path()) {
        bng::actions::validateConfinedModelTfunPaths(
            model, modelSource.parent_path());
    }
}

} // namespace

void bind_io(py::module_& m) {
    auto io = m.def_submodule("io", "I/O writers for various output formats");

    io.def("write_xml", [](const Model& model, const std::string& path) {
        std::string content = XmlWriter::write(model);
        std::ofstream out(path);
        if (!out) throw std::runtime_error("Cannot open file: " + path);
        out << content;
    }, py::arg("model"), py::arg("path"),
       "Write model to BioNetGen XML format");

    io.def("write_xml_string", [](const Model& model) -> std::string {
        return XmlWriter::write(model);
    }, py::arg("model"),
       "Serialize model to BioNetGen XML string");

    io.def("write_xml_string_structural", [](const Model& model) -> std::string {
        return XmlWriter::writeStructural(model);
    }, py::arg("model"),
       "Serialize model to structural BioNetGen XML for modelapi consumers; delay metadata may be omitted from XML");

    io.def("write_net", [](Model& model, const GeneratedNetwork& network,
                           const std::string& path) {
        NetWriter::write(path, model, network);
    }, py::arg("model"), py::arg("network"), py::arg("path"),
       "Write generated network to .net format");

    io.def("write_bngl", [](const Model& model, const std::string& path) {
        std::string content = BnglWriter::write(model);
        std::ofstream out(path);
        if (!out) throw std::runtime_error("Cannot open file: " + path);
        out << content;
    }, py::arg("model"), py::arg("path"),
       "Write model back to BNGL format");

    io.def("write_bngl_string", [](const Model& model) -> std::string {
        return BnglWriter::write(model);
    }, py::arg("model"),
       "Serialize model to BNGL string");

    io.def("format_bngl", [](const std::string& source,
                             std::size_t indent_size,
                             bool align_columns,
                             bool preserve_comments,
                             bool collapse_blank_lines) -> std::string {
        BnglWriter::FormatOptions opts;
        opts.indentSize = indent_size;
        opts.alignColumns = align_columns;
        opts.preserveComments = preserve_comments;
        opts.collapseBlankLines = collapse_blank_lines;
        return BnglWriter::formatSource(source, opts);
    }, py::arg("source"),
       py::arg("indent_size") = 2,
       py::arg("align_columns") = true,
       py::arg("preserve_comments") = true,
       py::arg("collapse_blank_lines") = true,
       "Pretty-format raw BNGL source code with comment preservation and column alignment");

    io.def("write_sbml", [](const Model& model, const GeneratedNetwork& network,
                            const std::string& path,
                            const std::string& source_metadata,
                            double start_time,
                            int level,
                            const std::vector<std::pair<std::string, std::string>>& algebraic_rules,
                            bool export_action_phase_events) {
        validateExportTfunPaths(model);
        SbmlWriter::Options options;
        options.sourceMetadata = source_metadata;
        options.startTime = start_time;
        options.level = level;
        options.algebraicRules = algebraic_rules;
        options.exportActionPhaseEvents = export_action_phase_events;
        std::string content = SbmlWriter::write(model, &network, options);
        std::ofstream out(path);
        if (!out) throw std::runtime_error("Cannot open file: " + path);
        out << content;
    }, py::arg("model"), py::arg("network"), py::arg("path"),
       py::arg("source_metadata") = "",
       py::arg("start_time") = 0.0,
       py::arg("level") = 3,
       py::arg("algebraic_rules") = std::vector<std::pair<std::string, std::string>>{},
       py::arg("export_action_phase_events") = true,
       "Write model to SBML format");

    io.def("read_sbml", [](const std::string& path, bool atomize) {
        const auto result = SbmlReader::parse(path, atomize);
        py::dict value;
        value["success"] = result.success;
        value["error"] = result.error;
        value["species_count"] = result.species.size();
        value["reaction_count"] = result.reactions.size();
        value["absolute_flux_reaction_count"] =
            result.absoluteFluxReactionIndices.size();
        if (const auto& structure = result.sbmlDocumentStructure) {
            py::dict document;
            document["species_count"] = structure->speciesCount;
            document["reaction_count"] = structure->reactionCount;
            value["document_structure"] = std::move(document);
        }
        return value;
    }, py::arg("path"), py::arg("atomize") = false,
       "Read flattened SBML and return native parser status and network counts");

    io.def("write_matlab", [](const Model& model, const GeneratedNetwork& network,
                              const std::string& path) {
        validateExportTfunPaths(model);
        std::string content = MatlabWriter::write(model, network);
        std::ofstream out(path);
        if (!out) throw std::runtime_error("Cannot open file: " + path);
        out << content;
    }, py::arg("model"), py::arg("network"), py::arg("path"),
       "Write model to MATLAB format");

    io.def("write_latex", [](const Model& model, const GeneratedNetwork& network,
                             const std::string& path) {
        std::string content = LatexWriter::write(model, network);
        std::ofstream out(path);
        if (!out) throw std::runtime_error("Cannot open file: " + path);
        out << content;
    }, py::arg("model"), py::arg("network"), py::arg("path"),
       "Write model to LaTeX format");

    io.def("write_mex_string", [](const Model& model, const GeneratedNetwork& network,
                                   double t_start, double t_end, std::size_t n_steps,
                                   double atol, double rtol, int max_num_steps,
                                   double max_step, bool sparse) {
        validateExportTfunPaths(model);
        MexWriter::Options options;
        options.tStart = t_start;
        options.tEnd = t_end;
        options.nSteps = n_steps;
        options.atol = atol;
        options.rtol = rtol;
        options.maxNumSteps = max_num_steps;
        options.maxStep = max_step;
        options.sparse = sparse;
        return MexWriter::write(model, network, options);
    }, py::arg("model"), py::arg("network"),
       py::arg("t_start") = 0.0, py::arg("t_end") = 10.0,
       py::arg("n_steps") = 20, py::arg("atol") = 1e-6,
       py::arg("rtol") = 1e-8, py::arg("max_num_steps") = 2000,
       py::arg("max_step") = 0.0, py::arg("sparse") = false,
       "Serialize a generated MEX ODE implementation");
}
