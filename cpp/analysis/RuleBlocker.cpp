#include "analysis/RuleBlocker.hpp"

#include <algorithm>
#include <cctype>
#include <limits>
#include <queue>
#include <set>
#include <sstream>
#include <unordered_map>
#include <unordered_set>

#include "ast/Model.hpp"
#include "engine/NetworkGenerator.hpp"
#include "io/JsonUtils.hpp"

namespace bng::engine {

namespace {

struct PatternFeatures {
    std::set<std::string> molecules;
    std::set<std::string> compartments;
    std::set<std::string> states; // "Mol.comp~state"
    bool hasBonds = false;
};

PatternFeatures extractPatternFeatures(const std::string& pat) {
    PatternFeatures f;
    if (pat.empty() || pat == "0") return f;

    // Extract @Comp references
    for (std::size_t i = 0; i < pat.size(); ++i) {
        if (pat[i] == '@') {
            std::size_t j = i + 1;
            while (j < pat.size() &&
                   (std::isalnum(static_cast<unsigned char>(pat[j])) || pat[j] == '_')) {
                ++j;
            }
            if (j > i + 1) f.compartments.insert(pat.substr(i + 1, j - i - 1));
        } else if (pat[i] == '!' && i + 1 < pat.size() && pat[i + 1] != '?') {
            f.hasBonds = true;
        }
    }

    // Strip leading @Comp: or @Comp:: and $
    std::size_t pos = 0;
    while (pos < pat.size() && (pat[pos] == ' ' || pat[pos] == '\t')) ++pos;
    if (pos < pat.size() && pat[pos] == '@') {
        const auto colon = pat.find(':', pos);
        if (colon != std::string::npos) {
            pos = colon + 1;
            if (pos < pat.size() && pat[pos] == ':') ++pos;
        }
    }
    if (pos < pat.size() && pat[pos] == '$') ++pos;

    int parenDepth = 0;
    std::string cur;
    auto flushMol = [&]() {
        if (cur.empty()) return;
        std::string tok = cur;
        if (!tok.empty() && tok[0] == '%') {
            const auto cpos = tok.find(':');
            if (cpos != std::string::npos) tok = tok.substr(cpos + 1);
        }
        std::size_t nameEnd = 0;
        while (nameEnd < tok.size() &&
               (std::isalnum(static_cast<unsigned char>(tok[nameEnd])) || tok[nameEnd] == '_')) {
            ++nameEnd;
        }
        if (nameEnd == 0) { cur.clear(); return; }
        const std::string molName = tok.substr(0, nameEnd);
        if (molName == "0") { cur.clear(); return; }
        f.molecules.insert(molName);

        const auto lp = tok.find('(', nameEnd);
        const auto rp = tok.rfind(')');
        if (lp != std::string::npos && rp != std::string::npos && rp > lp) {
            const std::string inner = tok.substr(lp + 1, rp - lp - 1);
            std::stringstream ss(inner);
            std::string compTok;
            while (std::getline(ss, compTok, ',')) {
                std::size_t s = 0;
                while (s < compTok.size() && std::isspace(static_cast<unsigned char>(compTok[s]))) ++s;
                std::size_t cEnd = s;
                while (cEnd < compTok.size() &&
                       (std::isalnum(static_cast<unsigned char>(compTok[cEnd])) || compTok[cEnd] == '_')) {
                    ++cEnd;
                }
                const std::string compName = compTok.substr(s, cEnd - s);
                const auto tilde = compTok.find('~', cEnd);
                if (tilde != std::string::npos && tilde + 1 < compTok.size()) {
                    std::size_t stEnd = tilde + 1;
                    while (stEnd < compTok.size() &&
                           (std::isalnum(static_cast<unsigned char>(compTok[stEnd])) || compTok[stEnd] == '_')) {
                        ++stEnd;
                    }
                    const std::string st = compTok.substr(tilde + 1, stEnd - tilde - 1);
                    if (!st.empty() && st != "?") {
                        f.states.insert(molName + "." + compName + "~" + st);
                    }
                }
            }
        }
        cur.clear();
    };

    for (std::size_t i = pos; i < pat.size(); ++i) {
        const char c = pat[i];
        if (c == '(') { ++parenDepth; cur.push_back(c); }
        else if (c == ')') { if (parenDepth > 0) --parenDepth; cur.push_back(c); }
        else if (c == '.' && parenDepth == 0) { flushMol(); }
        else if ((c == ' ' || c == '\t') && parenDepth == 0) { continue; }
        else { cur.push_back(c); }
    }
    flushMol();
    return f;
}

} // namespace

RuleBlockerResult RuleBlocker::analyzeBlockedRules(
    const ast::Model& model,
    const GeneratedNetwork& network) {
    RuleBlockerResult res;
    const auto& rules = model.getReactionRules();
    res.totalRules = rules.size();

    // Count reactions generated per rule origin name
    std::unordered_map<std::string, std::size_t> ruleRxnCounts;
    for (const auto& rxn : network.reactions.all()) {
        if (!rxn.getOriginRuleName().empty()) {
            ruleRxnCounts[rxn.getOriginRuleName()] += 1;
        }
    }

    // Aggregate features present across all generated species
    std::set<std::string> reachedMolecules;
    std::set<std::string> reachedCompartments;
    std::set<std::string> reachedStates;
    std::map<std::string, std::set<std::string>> molCompartments;
    bool anyReachedBonded = false;
    std::vector<PatternFeatures> speciesFeatures;
    speciesFeatures.reserve(network.species.size());

    for (std::size_t i = 0; i < network.species.size(); ++i) {
        const auto& sp = network.species.get(i);
        auto sf = extractPatternFeatures(sp.canonicalName());
        if (!sp.getCompartment().empty()) {
            sf.compartments.insert(sp.getCompartment());
        }
        for (const auto& m : sf.molecules) {
            reachedMolecules.insert(m);
            for (const auto& c : sf.compartments) {
                molCompartments[m].insert(c);
            }
        }
        for (const auto& c : sf.compartments) reachedCompartments.insert(c);
        for (const auto& st : sf.states) reachedStates.insert(st);
        if (sf.hasBonds) anyReachedBonded = true;
        speciesFeatures.push_back(std::move(sf));
    }

    for (std::size_t rIdx = 0; rIdx < rules.size(); ++rIdx) {
        const auto& rule = rules[rIdx];
        const std::string& rname = rule.getRuleName();
        const std::string fallback = "R" + std::to_string(rIdx + 1);
        std::size_t cnt = 0;
        if (!rname.empty() && ruleRxnCounts.count(rname)) cnt += ruleRxnCounts[rname];
        if (ruleRxnCounts.count(fallback)) cnt += ruleRxnCounts[fallback];
        if (!rname.empty() && ruleRxnCounts.count("_reverse_" + rname)) cnt += ruleRxnCounts["_reverse_" + rname];
        if (ruleRxnCounts.count("_reverse_" + fallback)) cnt += ruleRxnCounts["_reverse_" + fallback];

        if (cnt > 0) {
            ++res.activeRules;
            continue;
        }

        BlockedRuleReport br;
        br.ruleIndex = rIdx;
        br.ruleName = !rname.empty() ? rname : fallback;

        const auto& rps = rule.getReactantPatterns();
        for (std::size_t pIdx = 0; pIdx < rps.size(); ++pIdx) {
            const std::string patStr = rps[pIdx].toString();
            if (patStr.empty() || patStr == "0") continue;
            auto pf = extractPatternFeatures(patStr);
            if (!rps[pIdx].getCompartment().empty()) {
                pf.compartments.insert(rps[pIdx].getCompartment());
            }

            BlockedPatternDiagnosis diag;
            diag.patternIndex = pIdx;
            diag.pattern = patStr;

            // 1. Check missing molecule type
            std::string missingMol;
            for (const auto& m : pf.molecules) {
                if (!reachedMolecules.count(m)) {
                    missingMol = m;
                    break;
                }
            }
            if (!missingMol.empty()) {
                diag.reason = "MISSING_MOLECULE_TYPE";
                diag.detail = "Molecule '" + missingMol + "' never appears in any reachable species.";
                br.blockedPatterns.push_back(std::move(diag));
                continue;
            }

            // 2. Check compartment mismatch
            std::string missingComp;
            for (const auto& c : pf.compartments) {
                bool matchedAny = false;
                for (const auto& m : pf.molecules) {
                    if (molCompartments[m].count(c)) {
                        matchedAny = true;
                        break;
                    }
                }
                if (!matchedAny) {
                    missingComp = c;
                    break;
                }
            }
            if (!missingComp.empty()) {
                diag.reason = "COMPARTMENT_MISMATCH";
                diag.detail = "Required compartment '@" + missingComp + "' never contains the reactant molecule(s).";
                br.blockedPatterns.push_back(std::move(diag));
                continue;
            }

            // 3. Check state mismatch
            std::string missingState;
            for (const auto& st : pf.states) {
                if (!reachedStates.count(st)) {
                    missingState = st;
                    break;
                }
            }
            if (!missingState.empty()) {
                diag.reason = "STATE_MISMATCH";
                diag.detail = "Required component state '" + missingState + "' is never reached by any species.";
                br.blockedPatterns.push_back(std::move(diag));
                continue;
            }

            // 4. Check bond mismatch
            if (pf.hasBonds) {
                bool anySpeciesHasAllMolsAndBonds = false;
                for (const auto& sf : speciesFeatures) {
                    if (!sf.hasBonds) continue;
                    bool allMols = true;
                    for (const auto& m : pf.molecules) {
                        if (!sf.molecules.count(m)) { allMols = false; break; }
                    }
                    if (allMols) { anySpeciesHasAllMolsAndBonds = true; break; }
                }
                if (!anyReachedBonded || !anySpeciesHasAllMolsAndBonds) {
                    diag.reason = "BOND_MISMATCH";
                    diag.detail = "Required bond configuration in '" + patStr + "' is never formed.";
                    br.blockedPatterns.push_back(std::move(diag));
                    continue;
                }
            }

            // 5. Check whether at least one generated species satisfies all extracted features of this pattern.
            // If so, this reactant pattern itself is NOT the blocker (another reactant pattern is).
            bool matchedAnySpecies = false;
            for (const auto& sf : speciesFeatures) {
                if (pf.hasBonds && !sf.hasBonds) continue;
                bool ok = true;
                for (const auto& m : pf.molecules) {
                    if (!sf.molecules.count(m)) { ok = false; break; }
                }
                if (!ok) continue;
                for (const auto& c : pf.compartments) {
                    if (!sf.compartments.count(c)) { ok = false; break; }
                }
                if (!ok) continue;
                for (const auto& st : pf.states) {
                    if (!sf.states.count(st)) { ok = false; break; }
                }
                if (ok) {
                    matchedAnySpecies = true;
                    break;
                }
            }
            if (matchedAnySpecies) {
                continue;
            }

            diag.reason = "GRAPH_CONSTRAINT";
            diag.detail = "Pattern '" + patStr + "' did not match any generated species (e.g., unbound site or co-occurrence constraint).";
            br.blockedPatterns.push_back(std::move(diag));
        }

        if (br.blockedPatterns.empty() && !rps.empty()) {
            BlockedPatternDiagnosis fallbackDiag;
            fallbackDiag.patternIndex = 0;
            fallbackDiag.pattern = rps[0].toString();
            fallbackDiag.reason = "GRAPH_CONSTRAINT";
            fallbackDiag.detail = "Rule reactants individually appear reachable, but joint graph/compartment/bond constraints prevented matching.";
            br.blockedPatterns.push_back(std::move(fallbackDiag));
        }

        res.blockedRules.push_back(std::move(br));
    }

    return res;
}

SpeciesProvenanceResult RuleBlocker::traceSpeciesProvenance(
    const GeneratedNetwork& network,
    std::size_t targetSpeciesIndex) {
    SpeciesProvenanceResult res;
    res.targetSpeciesIndex = targetSpeciesIndex;
    const std::size_t nS = network.species.size();
    if (targetSpeciesIndex >= nS) {
        return res;
    }
    res.targetSpeciesName = network.species.get(targetSpeciesIndex).canonicalName();

    constexpr std::size_t kInf = std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> depth(nS, kInf);
    std::vector<std::size_t> genRxn(nS, kInf);

    for (const std::size_t seedIdx : network.seedSpeciesIndices) {
        if (seedIdx < nS) {
            depth[seedIdx] = 0;
        }
    }
    if (depth[targetSpeciesIndex] == 0) {
        res.reachable = true;
        res.isSeedSpecies = true;
        res.minDepth = 0;
        return res;
    }

    // Hypergraph fixed-point BFS (Bellman-Ford-like relaxation by minimal depth)
    const auto& rxns = network.reactions.all();
    bool changed = true;
    while (changed) {
        changed = false;
        for (std::size_t r = 0; r < rxns.size(); ++r) {
            std::size_t maxReactantDepth = 0;
            bool allReached = true;
            for (const std::size_t ri : rxns[r].getReactants()) {
                if (ri >= nS || depth[ri] == kInf) {
                    allReached = false;
                    break;
                }
                maxReactantDepth = std::max(maxReactantDepth, depth[ri]);
            }
            if (!allReached) continue;
            const std::size_t prodDepth = maxReactantDepth + 1;
            for (const std::size_t pi : rxns[r].getProducts()) {
                if (pi < nS && prodDepth < depth[pi]) {
                    depth[pi] = prodDepth;
                    genRxn[pi] = r;
                    changed = true;
                }
            }
        }
    }

    if (depth[targetSpeciesIndex] == kInf) {
        return res;
    }

    res.reachable = true;
    res.minDepth = depth[targetSpeciesIndex];

    // Collect minimal generating reactions backward from targetSpeciesIndex
    std::set<std::size_t> neededRxns;
    std::queue<std::size_t> q;
    std::unordered_set<std::size_t> visitedSpecies;
    q.push(targetSpeciesIndex);
    visitedSpecies.insert(targetSpeciesIndex);

    while (!q.empty()) {
        const std::size_t s = q.front();
        q.pop();
        if (depth[s] == 0 || genRxn[s] == kInf) continue;
        const std::size_t r = genRxn[s];
        neededRxns.insert(r);
        for (const std::size_t ri : rxns[r].getReactants()) {
            if (ri < nS && visitedSpecies.insert(ri).second) {
                q.push(ri);
            }
        }
    }

    for (const std::size_t r : neededRxns) {
        ProvenanceStep step;
        step.reactionIndex = r;
        step.ruleName = rxns[r].getOriginRuleName();
        step.reactantSpeciesIndices = rxns[r].getReactants();
        step.productSpeciesIndices = rxns[r].getProducts();
        std::size_t d = 0;
        for (const std::size_t ri : step.reactantSpeciesIndices) {
            if (ri < nS && depth[ri] != kInf) d = std::max(d, depth[ri]);
        }
        step.depth = d + 1;
        res.steps.push_back(std::move(step));
    }
    std::sort(res.steps.begin(), res.steps.end(), [](const ProvenanceStep& a, const ProvenanceStep& b) {
        if (a.depth != b.depth) return a.depth < b.depth;
        return a.reactionIndex < b.reactionIndex;
    });
    return res;
}

std::string RuleBlockerResult::toJSON() const {
    std::ostringstream oss;
    oss << "{\n"
        << "  \"totalRules\": " << totalRules << ",\n"
        << "  \"activeRules\": " << activeRules << ",\n"
        << "  \"blockedRules\": [\n";
    for (std::size_t i = 0; i < blockedRules.size(); ++i) {
        const auto& br = blockedRules[i];
        oss << "    {\"ruleIndex\": " << br.ruleIndex
            << ", \"ruleName\": \"" << io::escapeJsonString(br.ruleName) << "\""
            << ", \"blockedPatterns\": [";
        for (std::size_t j = 0; j < br.blockedPatterns.size(); ++j) {
            const auto& bp = br.blockedPatterns[j];
            if (j > 0) oss << ", ";
            oss << "{\"patternIndex\": " << bp.patternIndex
                << ", \"pattern\": \"" << io::escapeJsonString(bp.pattern) << "\""
                << ", \"reason\": \"" << io::escapeJsonString(bp.reason) << "\""
                << ", \"detail\": \"" << io::escapeJsonString(bp.detail) << "\"}";
        }
        oss << "]}";
        if (i + 1 < blockedRules.size()) oss << ",";
        oss << "\n";
    }
    oss << "  ]\n}\n";
    return oss.str();
}

std::string SpeciesProvenanceResult::toJSON() const {
    std::ostringstream oss;
    oss << "{\n"
        << "  \"targetSpeciesIndex\": " << targetSpeciesIndex << ",\n"
        << "  \"targetSpeciesName\": \"" << io::escapeJsonString(targetSpeciesName) << "\",\n"
        << "  \"reachable\": " << (reachable ? "true" : "false") << ",\n"
        << "  \"isSeedSpecies\": " << (isSeedSpecies ? "true" : "false") << ",\n"
        << "  \"minDepth\": " << minDepth << ",\n"
        << "  \"steps\": [\n";
    for (std::size_t i = 0; i < steps.size(); ++i) {
        const auto& st = steps[i];
        oss << "    {\"reactionIndex\": " << st.reactionIndex
            << ", \"ruleName\": \"" << io::escapeJsonString(st.ruleName) << "\""
            << ", \"depth\": " << st.depth << "}";
        if (i + 1 < steps.size()) oss << ",";
        oss << "\n";
    }
    oss << "  ]\n}\n";
    return oss.str();
}

} // namespace bng::engine
