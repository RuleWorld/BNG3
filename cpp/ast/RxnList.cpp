#include "RxnList.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cstdlib>
#include <iostream>
#include <string_view>
#include <utility>

namespace bng::ast {

namespace {

inline bool asciiEqualsIgnoreCase(std::string_view lhs, std::string_view rhs) {
    if (lhs.size() != rhs.size()) {
        return false;
    }
    for (std::size_t i = 0; i < lhs.size(); ++i) {
        if (std::tolower(static_cast<unsigned char>(lhs[i])) !=
            std::tolower(static_cast<unsigned char>(rhs[i]))) {
            return false;
        }
    }
    return true;
}

inline void appendSizeT(std::string& out, std::size_t value) {
    char buf[24];
    auto [ptr, ec] = std::to_chars(buf, buf + sizeof(buf), value);
    if (ec == std::errc()) {
        out.append(buf, ptr);
    } else {
        out += std::to_string(value);
    }
}

bool keepOriginRuleInSignature(const Rxn& reaction) {
    if (reaction.getRateLaw().find("|local:") != std::string::npos) {
        return true;
    }
    if (const auto& rateExpr = reaction.getRateExpression();
        rateExpr.has_value() && rateExpr->kind() == ExpressionKind::Function) {
        const auto& fnName = rateExpr->name();
        if (asciiEqualsIgnoreCase(fnName, "arrhenius") ||
            asciiEqualsIgnoreCase(fnName, "functionproduct")) {
            return true;
        }
    }
    return false;
}

std::string reactionSignature(
    const Rxn& reaction,
    const std::size_t* sortedReactants,
    std::size_t nReactants,
    const std::size_t* sortedProducts,
    std::size_t nProducts) {
    std::string out;
    out.reserve(64 + reaction.getRateLaw().size());
    for (std::size_t i = 0; i < nReactants; ++i) {
        if (i != 0) {
            out.push_back(',');
        }
        appendSizeT(out, sortedReactants[i]);
    }
    out += "->";
    for (std::size_t i = 0; i < nProducts; ++i) {
        if (i != 0) {
            out.push_back(',');
        }
        appendSizeT(out, sortedProducts[i]);
    }
    out.push_back('@');
    out += reaction.getRateLaw();
    out += "@totalRate=";
    out.push_back(reaction.isTotalRate() ? '1' : '0');
    out += "@absoluteFlux=";
    out.push_back(reaction.isAbsoluteFlux() ? '1' : '0');
    if (reaction.getDelayExpression()) {
        out += "@delay=";
        out += reaction.getDelayExpression()->toString();
        out += (reaction.isNonConsuming() ? ":nonconsuming" : ":consuming");
    }
    // Fold byte-identical reactions across rules when their rate laws are
    // structurally equivalent (matching BNG2 RxnList::add / RateLaw::equivalent,
    // RuleWorld/bionetgen 3513bca766). Conservatively preserve rule boundaries
    // for per-rule local contexts, Arrhenius, and FunctionProduct rates.
    if (keepOriginRuleInSignature(reaction) && !reaction.getOriginRuleName().empty()) {
        out.push_back('#');
        out += reaction.getOriginRuleName();
    }
    return out;
}

} // namespace

bool RxnList::add(Rxn reaction) {
    // BNG2 (Perl2/RxnList.pm::add) drops null reactions whose reactant and
    // product multisets are identical (e.g. a wildcard-state rule matching
    // a species already in the target state, as in Hawse_full). Skip before
    // dedup so generated and loaded networks match Perl on both paths.
    // Zero-effect rules (0 -> 0, from SBML import of empty reactions) are
    // exempt: BNG3 deliberately preserves them as rate-carrying no-ops.
    const auto& rawReactants = reaction.getReactants();
    const auto& rawProducts = reaction.getProducts();
    const std::size_t nR = rawReactants.size();
    const std::size_t nP = rawProducts.size();

    constexpr std::size_t kStackMax = 8;
    std::size_t rStack[kStackMax];
    std::size_t pStack[kStackMax];
    std::vector<std::size_t> rHeap;
    std::vector<std::size_t> pHeap;

    const std::size_t* rPtr = rawReactants.data();
    if (nR > 1) {
        std::size_t* dst = rStack;
        if (nR > kStackMax) {
            rHeap.resize(nR);
            dst = rHeap.data();
        }
        std::copy(rawReactants.begin(), rawReactants.end(), dst);
        if (nR == 2) {
            if (dst[0] > dst[1]) std::swap(dst[0], dst[1]);
        } else {
            std::sort(dst, dst + nR);
        }
        rPtr = dst;
    }

    const std::size_t* pPtr = rawProducts.data();
    if (nP > 1) {
        std::size_t* dst = pStack;
        if (nP > kStackMax) {
            pHeap.resize(nP);
            dst = pHeap.data();
        }
        std::copy(rawProducts.begin(), rawProducts.end(), dst);
        if (nP == 2) {
            if (dst[0] > dst[1]) std::swap(dst[0], dst[1]);
        } else {
            std::sort(dst, dst + nP);
        }
        pPtr = dst;
    }

    const bool isConsumingDelayed =
        reaction.getDelayExpression().has_value() && !reaction.isNonConsuming();
    if (nR > 0 && nR == nP && !isConsumingDelayed && std::equal(rPtr, rPtr + nR, pPtr)) {
        return false;
    }
    const auto signature = reactionSignature(reaction, rPtr, nR, pPtr, nP);
    const auto existing = indexBySignature_.find(signature);
    if (existing != indexBySignature_.end()) {
        static const bool debugFactors = (std::getenv("BNG_DEBUG_FACTORS") != nullptr);
        if (debugFactors) {
            std::cerr << "[FACTOR] Merging dup: sig=" << signature
                      << " existing_factor=" << reactions_[existing->second].getFactor()
                      << " + incoming=" << reaction.getFactor()
                      << " rule=" << reaction.getOriginRuleName() << "\n";
        }
        reactions_[existing->second].addFactor(reaction.getFactor());
        reactions_[existing->second].addOriginRuleName(reaction.getOriginRuleName());
        return false;
    }
    indexBySignature_[signature] = reactions_.size();
    reactions_.push_back(std::move(reaction));
    return true;
}

bool RxnList::containsLabel(const std::string& label) const {
    for (const auto& reaction : reactions_) {
        if (reaction.getLabel() == label) {
            return true;
        }
    }
    return false;
}

std::size_t RxnList::size() const {
    return reactions_.size();
}

const std::vector<Rxn>& RxnList::all() const {
    return reactions_;
}

} // namespace bng::ast
