#include "Model.hpp"

#include "ModelOptions.hpp"

#include <algorithm>
#include <sstream>
#include <unordered_set>
#include <cmath>
#include <iostream>
#include <utility>
#include <stdexcept>

namespace bng {
namespace ast {

namespace {

std::string absoluteFluxRuleKey(const ReactionRule& rule) {
    auto key = rule.getLabel().empty() ? rule.getRuleName() : rule.getLabel();
    if (!key.empty() && key.back() == ':') key.pop_back();
    return key;
}

} // namespace

Model::Model() = default;
Model::~Model() = default;

void Model::addCompartment(const Compartment& comp) {
    compartments.push_back(comp);
}

void Model::addMolecule(const Molecule& mol) {
    molecules.push_back(mol);
}

void Model::addParameter(Parameter parameter) {
    parameters_.add(std::move(parameter));
}

void Model::addAction(Action action) {
    actions_.push_back(std::move(action));
}

void Model::addFunction(Function function) {
    functions_.push_back(std::move(function));
}

void Model::addEnergyPattern(EnergyPattern energyPattern) {
    energyPatterns_.push_back(std::move(energyPattern));
}

void Model::addBarrierPattern(BarrierPattern barrierPattern) {
    barrierPatterns_.push_back(std::move(barrierPattern));
}

void Model::addObservable(Observable observable) {
    observables_.push_back(std::move(observable));
}

void Model::upsertObservable(Observable observable) {
    const auto existing = std::find_if(
        observables_.begin(), observables_.end(),
        [&](const auto& candidate) {
            return candidate.getName() == observable.getName();
        });
    if (existing == observables_.end()) {
        observables_.push_back(std::move(observable));
    } else {
        *existing = std::move(observable);
    }
}

void Model::addMoleculeType(MoleculeType moleculeType) {
    moleculeTypes_.push_back(std::move(moleculeType));
}

void Model::addSeedSpecies(SeedSpecies seedSpecies) {
    seedSpecies_.push_back(std::move(seedSpecies));
}

void Model::addReactionRule(ReactionRule reactionRule) {
    const auto provenance = options_.find("BNG3AbsoluteFluxRules");
    if (provenance != options_.end()) {
        std::istringstream names(provenance->second);
        std::string name;
        while (std::getline(names, name, ',')) {
            if (name == absoluteFluxRuleKey(reactionRule)) {
                reactionRule.setAbsoluteFlux(true);
                break;
            }
        }
    }
    reactionRules_.push_back(std::move(reactionRule));
}

void Model::addPopulationMap(PopulationMap populationMap) {
    populationMaps_.push_back(std::move(populationMap));
}

void Model::addEvent(Event event) {
    if (!eventFormatVersion_.has_value()) {
        throw std::runtime_error("cannot add a BNG3 event before setting its format version");
    }
    if (event.id.empty()) {
        throw std::runtime_error("BNG3 event ids must not be empty");
    }
    if (std::any_of(events_.begin(), events_.end(), [&](const auto& existing) {
            return existing.id == event.id;
        })) {
        throw std::runtime_error("duplicate BNG3 event id '" + event.id + "'");
    }
    events_.push_back(std::move(event));
}

void Model::setEventFormatVersion(unsigned version) {
    if (version != 1) {
        throw std::runtime_error("Unsupported BNG3 event format version: " + std::to_string(version));
    }
    eventFormatVersion_ = version;
}

void Model::addProtocolAction(Action action) {
    simulationProtocol_.push_back(std::move(action));
}

void Model::setVersion(std::string version) {
    version_ = std::move(version);
}

void Model::setSubstanceUnits(std::string units) {
    substanceUnits_ = std::move(units);
}

void Model::setModelName(std::string modelName) {
    modelName_ = std::move(modelName);
}

void Model::setSourcePath(std::filesystem::path sourcePath) {
    sourcePath_ = std::move(sourcePath);
}

void Model::setOption(std::string key, std::string value) {
    // Single validation seam. Both entry points reach here: the parser's
    // inline setOption handling (parser/BNGAstVisitor.cpp) and the action
    // dispatcher (actions/ActionDispatch.cpp), plus option copying in
    // engine/HybridModelGenerator.cpp. Validating in the setter rather than in
    // each caller is what keeps an unsupported option from being stored on one
    // path and rejected on another.
    const auto validation = options::validate(key, value);
    if (!validation.accepted()) {
        throw std::runtime_error("setOption(\"" + key + "\",\"" + value +
                                 "\"): " + validation.message);
    }
    if (validation.status == options::Validation::Status::Accepted &&
        !validation.message.empty()) {
        std::cerr << "WARNING: setOption(\"" << key << "\",\"" << value
                  << "\"): " << validation.message << "\n";
    }
    options_[key] = std::move(value);
    if (key == "BNG3AbsoluteFluxRules") {
        for (auto& rule : reactionRules_) {
            rule.setAbsoluteFlux(false);
        }
        std::istringstream names(options_.at(key));
        std::string name;
        while (std::getline(names, name, ',')) {
            for (auto& rule : reactionRules_) {
                if (absoluteFluxRuleKey(rule) == name) {
                    rule.setAbsoluteFlux(true);
                }
            }
        }
    }
}

void Model::validateAbsoluteFluxRuleMetadata() const {
    if (options_.count("BNG3AbsoluteFluxReactionIndices") != 0) {
        throw std::runtime_error(
            "BNG3AbsoluteFluxReactionIndices is .net-only metadata and cannot "
            "be used in a BNGL model");
    }
    const auto provenance = options_.find("BNG3AbsoluteFluxRules");
    if (provenance == options_.end()) return;
    std::istringstream names(provenance->second);
    std::unordered_set<std::string> seen;
    std::string name;
    while (std::getline(names, name, ',')) {
        if (name.empty() || !seen.insert(name).second) {
            throw std::runtime_error(
                "BNG3AbsoluteFluxRules contains an empty or duplicate rule name");
        }
        const auto matches = std::count_if(
            reactionRules_.begin(), reactionRules_.end(),
            [&](const auto& candidate) {
                return absoluteFluxRuleKey(candidate) == name;
            });
        if (matches == 0) {
            throw std::runtime_error(
                "BNG3AbsoluteFluxRules names missing reaction label '" + name + "'");
        }
        if (matches > 1) {
            throw std::runtime_error(
                "BNG3AbsoluteFluxRules reaction label is ambiguous: '" + name + "'");
        }
        const auto rule = std::find_if(
            reactionRules_.begin(), reactionRules_.end(),
            [&](const auto& candidate) {
                return absoluteFluxRuleKey(candidate) == name;
            });
        if (rule == reactionRules_.end()) {
            throw std::runtime_error("internal absolute-flux rule lookup failed");
        }
        if (!rule->isAbsoluteFlux() ||
            std::find(rule->getModifiers().begin(), rule->getModifiers().end(),
                      "TotalRate") == rule->getModifiers().end()) {
            throw std::runtime_error(
                "BNG3AbsoluteFluxRules rule '" + name +
                "' must carry the TotalRate modifier");
        }
    }
}

void Model::defineUnit(std::string id, std::string expression) {
    const auto result = unitSystem_.define(std::move(id), std::move(expression));
    if (!result) throw std::runtime_error("Invalid unit definition: " + result.error);
}

void Model::setUnitDefault(std::string role, std::string unit) {
    if (unitSystem_.find(unit) == nullptr && !unitSystem_.parse(unit)) {
        throw std::runtime_error("Unknown unit '" + unit + "' for " + role);
    }
    if (role == "substanceUnits") {
        substanceUnits_ = unit;
    }
    unitDefaults_[std::move(role)] = std::move(unit);
}

void Model::setParameterUnit(std::string parameter, std::string unit) {
    units::Unit resolvedUnit;
    if (const auto* existing = unitSystem_.find(unit); existing != nullptr) {
        resolvedUnit = *existing;
    } else {
        const auto parsed = unitSystem_.parse(unit);
        if (!parsed) {
            throw std::runtime_error("Unknown unit '" + unit + "' for parameter '" + parameter + "'");
        }
        resolvedUnit = *parsed.unit;
    }
    parameterUnits_[parameter] = unit;
    for (auto& candidate : parameters_.all()) {
        if (candidate.getName() == parameter) {
            candidate.setUnit(resolvedUnit, unit);
            break;
        }
    }
}

void Model::setParameterComment(std::string parameter, std::string comment) {
    parameterComments_[std::move(parameter)] = std::move(comment);
}

void Model::setCompartmentUnit(std::string compartment, std::string unit) {
    units::Unit resolvedUnit;
    if (const auto* existing = unitSystem_.find(unit); existing != nullptr) {
        resolvedUnit = *existing;
    } else {
        const auto parsed = unitSystem_.parse(unit);
        if (!parsed) {
            throw std::runtime_error("Unknown unit '" + unit + "' for compartment '" + compartment + "'");
        }
        resolvedUnit = *parsed.unit;
    }
    compartmentUnits_[compartment] = unit;
    for (auto& candidate : compartments) {
        if (candidate.getName() == compartment) {
            candidate.setUnit(resolvedUnit, unit);
            break;
        }
    }
}

void Model::setSeedUnit(std::size_t index, std::string unit) {
    units::Unit resolvedUnit;
    if (const auto* existing = unitSystem_.find(unit); existing != nullptr) {
        resolvedUnit = *existing;
    } else {
        const auto parsed = unitSystem_.parse(unit);
        if (!parsed) {
            throw std::runtime_error("Unknown unit '" + unit + "' for seed species");
        }
        resolvedUnit = *parsed.unit;
    }
    seedUnits_[index] = unit;
    if (index < seedSpecies_.size()) {
        seedSpecies_[index].setUnit(resolvedUnit, unit);
    }
}

void Model::merge(Model& other) {
    if (eventFormatVersion_.has_value() && other.getEventFormatVersion().has_value() &&
        eventFormatVersion_ != other.getEventFormatVersion()) {
        throw std::runtime_error("cannot merge incompatible BNG3 event format versions");
    }
    // Transfer GraphTypeRegistry entries first so PatternGraph node pointers
    // remain valid after the source model is destroyed.
    graphTypeRegistry_.mergeFrom(other.getGraphTypeRegistry());

    // Unit definitions and model-level defaults are semantic model metadata,
    // not parser-only state.  Transfer custom definitions before copying
    // declarations so attached unit names resolve in the destination model.
    for (const auto& definition : other.getUnitSystem().definitions()) {
        if (definition.builtin) continue;
        if (const auto* existing = unitSystem_.find(definition.id); existing == nullptr) {
            defineUnit(definition.id, definition.expression);
        } else {
            const double existingFactor = existing->factor;
            const double incomingFactor = definition.unit.factor;
            const double scale =
                std::max(std::abs(existingFactor), std::abs(incomingFactor));
            if (existing->dimension != definition.unit.dimension ||
                existing->baseExponents != definition.unit.baseExponents ||
                !std::isfinite(existingFactor) || !std::isfinite(incomingFactor) ||
                std::abs(existingFactor - incomingFactor) > 1e-12 * scale) {
                throw std::runtime_error(
                    "cannot merge conflicting unit definition '" + definition.id + "'");
            }
        }
    }
    for (const auto& [role, unit] : other.getUnitDefaults()) {
        setUnitDefault(role, unit);
    }

    // Merge parameters
    for (const auto& param : other.getParameters().all()) {
        parameters_.add(param);
    }
    parameterComments_.insert(other.parameterComments_.begin(),
                              other.parameterComments_.end());
    for (const auto& [paramName, unitName] : other.parameterUnits_) {
        parameterUnits_[paramName] = unitName;
    }

    // Merge compartments
    for (const auto& comp : other.getCompartments()) {
        compartments.push_back(comp);
    }
    for (const auto& [compName, unitName] : other.compartmentUnits_) {
        compartmentUnits_[compName] = unitName;
    }

    // Merge molecule types
    for (const auto& mt : other.getMoleculeTypes()) {
        moleculeTypes_.push_back(mt);
    }

    // Merge seed species
    const std::size_t seedOffset = seedSpecies_.size();
    for (const auto& ss : other.getSeedSpecies()) {
        seedSpecies_.push_back(ss);
    }
    for (const auto& [seedIdx, unitName] : other.seedUnits_) {
        seedUnits_[seedOffset + seedIdx] = unitName;
    }

    // Merge observables
    for (const auto& obs : other.getObservables()) {
        observables_.push_back(obs);
    }

    // Merge reaction rules (move since ReactionRule has unique_ptr member)
    for (auto& rule : other.getReactionRules()) {
        reactionRules_.push_back(std::move(rule));
    }

    // Merge population maps
    for (const auto& pm : other.getPopulationMaps()) {
        populationMaps_.push_back(pm);
    }

    // Merge functions
    for (const auto& func : other.getFunctions()) {
        functions_.push_back(func);
    }

    // Merge energy patterns
    for (const auto& ep : other.getEnergyPatterns()) {
        energyPatterns_.push_back(ep);
    }

    // Merge barrier patterns (move: each owns a non-copyable ReactionRule)
    for (auto& bp : other.getBarrierPatterns()) {
        barrierPatterns_.push_back(std::move(bp));
    }

    // Merge molecules
    for (const auto& mol : other.getMolecules()) {
        molecules.push_back(mol);
    }

    if (other.getEventFormatVersion().has_value()) {
        setEventFormatVersion(*other.getEventFormatVersion());
    }
    for (const auto& event : other.getEvents()) {
        addEvent(event);
    }

    // Merge options (other's options override if keys conflict)
    for (const auto& [key, value] : other.getOptions()) {
        setOption(key, value);
    }
    if (sourcePath_.empty() && !other.getSourcePath().empty()) {
        sourcePath_ = other.getSourcePath();
    }
}

const std::vector<Compartment>& Model::getCompartments() const {
    return compartments;
}

std::vector<Compartment>& Model::getCompartments() {
    return compartments;
}

void Model::refreshParameterDependentCompartments() {
    updateParameters(parameters_);
}

void Model::updateParameters(ParameterList parameters) {
    parameters.evaluateAll();

    struct RefreshedVolume {
        std::size_t index;
        double volume;
        bool timeDependent;
    };

    std::vector<RefreshedVolume> refreshed;
    refreshed.reserve(compartments.size());
    for (std::size_t index = 0; index < compartments.size(); ++index) {
        const auto& expression = compartments[index].getVolumeExpression();
        if (!expression.has_value()) continue;

        const double volume = expression->evaluate(
            [&parameters](const std::string& name) { return parameters.evaluate(name); });
        const bool timeDependent = parameters.expressionIsTimeDependent(*expression);
        refreshed.push_back({index, volume, timeDependent});
    }

    parameters_ = std::move(parameters);
    for (const auto& update : refreshed) {
        compartments[update.index].setEvaluatedVolume(update.volume);
        compartments[update.index].setVolumeTimeDependent(update.timeDependent);
    }
}

const std::vector<Molecule>& Model::getMolecules() const {
    return molecules;
}

const ParameterList& Model::getParameters() const {
    return parameters_;
}

ParameterList& Model::getParameters() {
    return parameters_;
}

const std::vector<Action>& Model::getActions() const {
    return actions_;
}

std::vector<Action>& Model::getActions() {
    return actions_;
}

const std::vector<Function>& Model::getFunctions() const {
    return functions_;
}

const std::vector<EnergyPattern>& Model::getEnergyPatterns() const {
    return energyPatterns_;
}

const std::vector<BarrierPattern>& Model::getBarrierPatterns() const {
    return barrierPatterns_;
}

std::vector<BarrierPattern>& Model::getBarrierPatterns() {
    return barrierPatterns_;
}

const std::vector<Observable>& Model::getObservables() const {
    return observables_;
}

const std::vector<MoleculeType>& Model::getMoleculeTypes() const {
    return moleculeTypes_;
}

MoleculeType* Model::findMoleculeType(const std::string& name) {
    for (auto& moleculeType : moleculeTypes_) {
        if (moleculeType.getName() == name) {
            return &moleculeType;
        }
    }
    return nullptr;
}

const MoleculeType* Model::findMoleculeType(const std::string& name) const {
    for (const auto& moleculeType : moleculeTypes_) {
        if (moleculeType.getName() == name) {
            return &moleculeType;
        }
    }
    return nullptr;
}

const std::vector<SeedSpecies>& Model::getSeedSpecies() const {
    return seedSpecies_;
}

const std::vector<ReactionRule>& Model::getReactionRules() const {
    return reactionRules_;
}

std::vector<ReactionRule>& Model::getReactionRules() {
    return reactionRules_;
}

const std::vector<PopulationMap>& Model::getPopulationMaps() const {
    return populationMaps_;
}

const std::vector<Event>& Model::getEvents() const {
    return events_;
}

const std::optional<unsigned>& Model::getEventFormatVersion() const {
    return eventFormatVersion_;
}

const std::vector<Action>& Model::getSimulationProtocol() const {
    return simulationProtocol_;
}

const std::string& Model::getVersion() const {
    return version_;
}

const std::string& Model::getSubstanceUnits() const {
    return substanceUnits_;
}

const std::string& Model::getModelName() const {
    return modelName_;
}

const std::filesystem::path& Model::getSourcePath() const {
    return sourcePath_;
}

const std::map<std::string, std::string>& Model::getOptions() const {
    return options_;
}

const units::UnitSystem& Model::getUnitSystem() const {
    return unitSystem_;
}

const std::map<std::string, std::string>& Model::getUnitDefaults() const {
    return unitDefaults_;
}

const std::string* Model::findParameterUnit(const std::string& name) const {
    const auto it = parameterUnits_.find(name);
    return it == parameterUnits_.end() ? nullptr : &it->second;
}

const std::string* Model::findParameterComment(const std::string& name) const {
    const auto it = parameterComments_.find(name);
    return it == parameterComments_.end() ? nullptr : &it->second;
}

const std::string* Model::findCompartmentUnit(const std::string& name) const {
    const auto it = compartmentUnits_.find(name);
    return it == compartmentUnits_.end() ? nullptr : &it->second;
}

const std::string* Model::findSeedUnit(std::size_t index) const {
    const auto it = seedUnits_.find(index);
    return it == seedUnits_.end() ? nullptr : &it->second;
}

GraphTypeRegistry& Model::getGraphTypeRegistry() {
    return graphTypeRegistry_;
}

} // namespace ast
} // namespace bng
