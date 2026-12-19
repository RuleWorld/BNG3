#include "io/SedmlWriter.hpp"

#include <algorithm>
#include <cctype>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace bng::io {

namespace {

std::string toLowerAscii(std::string s) {
    for (char& c : s) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return s;
}

std::string escapeXml(const std::string& text) {
    std::string out;
    out.reserve(text.size() + 8);
    for (char c : text) {
        switch (c) {
            case '&': out += "&amp;"; break;
            case '<': out += "&lt;"; break;
            case '>': out += "&gt;"; break;
            case '"': out += "&quot;"; break;
            case '\'': out += "&apos;"; break;
            default: out.push_back(c); break;
        }
    }
    return out;
}

std::string sanitizeXmlId(const std::string& name) {
    std::string out;
    out.reserve(name.size());
    for (unsigned char c : name) {
        if (std::isalnum(c) || c == '_') {
            out.push_back(static_cast<char>(c));
        } else {
            out.push_back('_');
        }
    }
    if (out.empty()) out = "obs";
    return out;
}

std::string formatDouble(double val) {
    std::ostringstream oss;
    oss << std::setprecision(15) << val;
    return oss.str();
}

} // namespace

std::string SedmlWriter::kisaoForMethod(const std::string& method) {
    const std::string lower = toLowerAscii(method);
    if (lower == "ode" || lower == "cvode") {
        return "KISAO:0000019";
    }
    if (lower == "ssa") {
        return "KISAO:0000029";
    }
    if (lower == "nf" || lower == "nfsim") {
        return "KISAO:0000263";
    }
    throw std::invalid_argument("Unsupported SED-ML simulation method: " + method);
}

std::string SedmlWriter::write(const ast::Model& model, const SedmlOptions& options) {
    const std::string kisaoId = kisaoForMethod(options.method);
    const std::string modelName = !options.modelName.empty()
        ? options.modelName
        : (!model.getModelName().empty() ? model.getModelName() : "model");
    const std::string modelSource = options.modelSource.empty() ? "model.bngl" : options.modelSource;
    const std::string modelLanguage = options.modelLanguage.empty()
        ? "urn:sedml:language:bngl"
        : options.modelLanguage;

    std::vector<std::string> obsNames = options.observables;
    if (obsNames.empty()) {
        for (const auto& obs : model.getObservables()) {
            obsNames.push_back(obs.getName());
        }
    }

    std::ostringstream xml;
    xml << "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n";
    xml << "<sedML xmlns=\"http://sed-ml.org/sed-ml/level1/version4\"\n";
    xml << "       level=\"1\" version=\"4\">\n";
    xml << "  <listOfModels>\n";
    xml << "    <model id=\"model1\" name=\"" << escapeXml(modelName)
        << "\" language=\"" << escapeXml(modelLanguage)
        << "\" source=\"" << escapeXml(modelSource) << "\"/>\n";
    xml << "  </listOfModels>\n";

    xml << "  <listOfSimulations>\n";
    xml << "    <uniformTimeCourse id=\"sim1\"\n"
        << "      initialTime=\"" << formatDouble(options.tStart)
        << "\" outputStartTime=\"" << formatDouble(options.tStart) << "\"\n"
        << "      outputEndTime=\"" << formatDouble(options.tEnd)
        << "\" numberOfPoints=\"" << options.nSteps << "\">\n";
    if (options.atol.has_value() || options.rtol.has_value()) {
        xml << "      <algorithm kisaoID=\"" << kisaoId << "\">\n";
        xml << "        <listOfAlgorithmParameters>\n";
        if (options.atol.has_value()) {
            xml << "          <algorithmParameter kisaoID=\"KISAO:0000211\" value=\""
                << formatDouble(*options.atol) << "\"/>\n";
        }
        if (options.rtol.has_value()) {
            xml << "          <algorithmParameter kisaoID=\"KISAO:0000209\" value=\""
                << formatDouble(*options.rtol) << "\"/>\n";
        }
        xml << "        </listOfAlgorithmParameters>\n";
        xml << "      </algorithm>\n";
    } else {
        xml << "      <algorithm kisaoID=\"" << kisaoId << "\"/>\n";
    }
    xml << "    </uniformTimeCourse>\n";
    xml << "  </listOfSimulations>\n";

    xml << "  <listOfTasks>\n";
    xml << "    <task id=\"task1\" modelReference=\"model1\" simulationReference=\"sim1\"/>\n";
    xml << "  </listOfTasks>\n";

    xml << "  <listOfDataGenerators>\n";
    xml << "    <dataGenerator id=\"dg_time\" name=\"Time\">\n";
    xml << "      <math xmlns=\"http://www.w3.org/1998/Math/MathML\"><ci>t</ci></math>\n";
    xml << "      <listOfVariables>\n";
    xml << "        <variable id=\"t\" taskReference=\"task1\" symbol=\"urn:sedml:symbol:time\"/>\n";
    xml << "      </listOfVariables>\n";
    xml << "    </dataGenerator>\n";

    std::vector<std::string> sanitizedIds;
    sanitizedIds.reserve(obsNames.size());
    for (std::size_t i = 0; i < obsNames.size(); ++i) {
        const std::string& obs = obsNames[i];
        std::string id = sanitizeXmlId(obs);
        // Ensure unique XML IDs even if sanitization collides
        for (std::size_t prev = 0; prev < i; ++prev) {
            if (sanitizedIds[prev] == id) {
                id += "_" + std::to_string(i);
                break;
            }
        }
        sanitizedIds.push_back(id);

        xml << "    <dataGenerator id=\"dg_" << id << "\" name=\"" << escapeXml(obs) << "\">\n";
        xml << "      <math xmlns=\"http://www.w3.org/1998/Math/MathML\"><ci>var_" << id << "</ci></math>\n";
        xml << "      <listOfVariables>\n";
        xml << "        <variable id=\"var_" << id << "\" taskReference=\"task1\" target=\"#"
            << escapeXml(obs) << "\"/>\n";
        xml << "      </listOfVariables>\n";
        xml << "    </dataGenerator>\n";
    }
    xml << "  </listOfDataGenerators>\n";

    xml << "  <listOfOutputs>\n";
    xml << "    <plot2D id=\"plot1\" name=\"Time Course\">\n";
    for (const auto& id : sanitizedIds) {
        xml << "      <curve id=\"curve_" << id
            << "\" logX=\"false\" logY=\"false\" xDataReference=\"dg_time\" yDataReference=\"dg_"
            << id << "\"/>\n";
    }
    xml << "    </plot2D>\n";
    xml << "  </listOfOutputs>\n";
    xml << "</sedML>\n";

    return xml.str();
}

} // namespace bng::io
