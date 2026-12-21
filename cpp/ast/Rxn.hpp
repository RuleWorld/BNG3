#pragma once

#include <optional>
#include <string>
#include <vector>

#include "Expression.hpp"

namespace bng::ast {

class Rxn {
public:
    Rxn(
        std::string label,
        std::vector<std::size_t> reactants,
        std::vector<std::size_t> products,
        std::string rateLaw,
        double factor = 1.0,
        std::string originRuleName = {},
        std::optional<Expression> rateExpression = std::nullopt,
        std::optional<Expression> delayExpression = std::nullopt,
        bool nonConsuming = false,
        bool absoluteFlux = false,
        bool totalRate = false);

    Rxn(const Rxn&) = default;
    Rxn& operator=(const Rxn&) = default;
    Rxn(Rxn&&) noexcept = default;
    Rxn& operator=(Rxn&&) noexcept = default;

    const std::string& getLabel() const;
    const std::vector<std::size_t>& getReactants() const;
    const std::vector<std::size_t>& getProducts() const;
    const std::string& getRateLaw() const;
    const std::string& getOriginRuleName() const;
    const std::vector<std::string>& getOriginRuleNames() const;
    std::string getOriginRuleComment() const;
    void addOriginRuleName(const std::string& name);
    double getFactor() const;
    void addFactor(double factor);
    const std::optional<Expression>& getRateExpression() const;
    const std::optional<Expression>& getDelayExpression() const;
    bool isNonConsuming() const;
    bool isAbsoluteFlux() const;
    bool isTotalRate() const;

private:
    std::string label_;
    std::vector<std::size_t> reactants_;
    std::vector<std::size_t> products_;
    std::string rateLaw_;
    double factor_;
    std::string originRuleName_;
    std::vector<std::string> originRuleNames_;
    std::optional<Expression> rateExpression_;
    std::optional<Expression> delayExpression_;
    bool nonConsuming_;
    bool absoluteFlux_;
    bool totalRate_;
};

} // namespace bng::ast
