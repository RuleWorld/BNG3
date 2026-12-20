#include "NetReader.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace bng::io {

namespace {

std::string trim(const std::string& str) {
    auto start = std::find_if_not(str.begin(), str.end(), [](unsigned char c) {
        return std::isspace(c) != 0;
    });
    auto end = std::find_if_not(str.rbegin(), str.rend(), [](unsigned char c) {
        return std::isspace(c) != 0;
    }).base();
    return (start < end) ? std::string(start, end) : std::string();
}

std::vector<std::string> split(const std::string& str, char delim) {
    std::vector<std::string> tokens;
    std::stringstream ss(str);
    std::string token;
    while (std::getline(ss, token, delim)) {
        tokens.push_back(token);
    }
    return tokens;
}

std::vector<std::string> splitWhitespace(const std::string& str) {
    std::vector<std::string> tokens;
    std::size_t i = 0;
    const std::size_t n = str.size();
    while (i < n) {
        while (i < n && std::isspace(static_cast<unsigned char>(str[i])) != 0) {
            ++i;
        }
        if (i >= n) break;
        const std::size_t start = i;
        while (i < n && std::isspace(static_cast<unsigned char>(str[i])) == 0) {
            ++i;
        }
        tokens.push_back(str.substr(start, i - start));
    }
    return tokens;
}

bool isValidNetIdentifier(const std::string& name) {
    if (name.empty()) return false;
    const unsigned char first = static_cast<unsigned char>(name[0]);
    if (std::isalpha(first) == 0 && first != '_') return false;
    return std::all_of(name.begin() + 1, name.end(), [](unsigned char c) {
        return std::isalnum(c) != 0 || c == '_';
    });
}

void validateNetFunctionSignature(const std::string& signature) {
    const auto lparen = signature.find('(');
    if (lparen == std::string::npos) {
        if (!isValidNetIdentifier(signature)) {
            throw std::runtime_error("Invalid function identifier in .net file: " + signature);
        }
        return;
    }
    if (signature.back() != ')') {
        throw std::runtime_error("Invalid function signature in .net file: " + signature);
    }
    const std::string baseName = signature.substr(0, lparen);
    if (!isValidNetIdentifier(baseName)) {
        throw std::runtime_error("Invalid function identifier in .net file: " + baseName);
    }
    const std::string argList = trim(signature.substr(lparen + 1, signature.size() - lparen - 2));
    if (!argList.empty()) {
        for (const auto& rawArg : split(argList, ',')) {
            const std::string arg = trim(rawArg);
            if (!isValidNetIdentifier(arg)) {
                throw std::runtime_error("Invalid function argument identifier in .net file: " + arg);
            }
        }
    }
}

std::pair<std::string, std::string> extractParameterNameAndExpression(const std::string& line) {
    // Format: <index> <name> <expression...>
    const std::size_t n = line.size();
    std::size_t pos = 0;
    while (pos < n && std::isspace(static_cast<unsigned char>(line[pos])) != 0) ++pos;
    const std::size_t idxEnd = pos;
    while (pos < n && std::isspace(static_cast<unsigned char>(line[pos])) == 0) ++pos;
    if (pos == idxEnd) {
        throw std::runtime_error("Invalid parameter format: " + line);
    }
    while (pos < n && std::isspace(static_cast<unsigned char>(line[pos])) != 0) ++pos;
    const std::size_t nameStart = pos;
    while (pos < n && std::isspace(static_cast<unsigned char>(line[pos])) == 0) ++pos;
    if (pos == nameStart) {
        throw std::runtime_error("Invalid parameter format: " + line);
    }
    std::string name = line.substr(nameStart, pos - nameStart);
    if (!isValidNetIdentifier(name)) {
        throw std::runtime_error("Invalid parameter identifier in .net file: " + name);
    }
    std::string exprText = trim(line.substr(pos));
    if (exprText.empty()) {
        throw std::runtime_error("Invalid parameter format: " + line);
    }
    return {std::move(name), std::move(exprText)};
}

class SimpleNetExprParser {
public:
    explicit SimpleNetExprParser(const std::string& input) : text_(input) {}

    ast::Expression parse() {
        ast::Expression expr = parseExpr(0);
        skipWs();
        if (pos_ != text_.size()) {
            throw std::runtime_error("Unexpected trailing token in parameter expression: " + text_);
        }
        return expr;
    }

    std::pair<ast::Expression, std::string> parseWithRemainder() {
        ast::Expression expr = parseExpr(0);
        skipWs();
        std::string remainder = trim(text_.substr(pos_));
        return {std::move(expr), std::move(remainder)};
    }

private:
    static constexpr int kMaxDepth = 256;
    const std::string& text_;
    std::size_t pos_ = 0;

    void skipWs() {
        while (pos_ < text_.size() && std::isspace(static_cast<unsigned char>(text_[pos_])) != 0) {
            ++pos_;
        }
    }

    bool match(const char* tok) {
        skipWs();
        const std::size_t len = std::char_traits<char>::length(tok);
        if (pos_ + len <= text_.size() && text_.compare(pos_, len, tok) == 0) {
            pos_ += len;
            return true;
        }
        return false;
    }

    ast::Expression parseExpr(int depth) {
        return parseLogicalOr(depth);
    }

    ast::Expression parseLogicalOr(int depth) {
        if (depth > kMaxDepth) throw std::runtime_error("Expression depth limit exceeded");
        auto lhs = parseLogicalXor(depth + 1);
        while (match("||")) {
            auto rhs = parseLogicalXor(depth + 1);
            lhs = ast::Expression::binary("||", std::move(lhs), std::move(rhs));
        }
        return lhs;
    }

    ast::Expression parseLogicalXor(int depth) {
        if (depth > kMaxDepth) throw std::runtime_error("Expression depth limit exceeded");
        auto lhs = parseLogicalAnd(depth + 1);
        while (match("^^")) {
            auto rhs = parseLogicalAnd(depth + 1);
            lhs = ast::Expression::binary("^^", std::move(lhs), std::move(rhs));
        }
        return lhs;
    }

    ast::Expression parseLogicalAnd(int depth) {
        if (depth > kMaxDepth) throw std::runtime_error("Expression depth limit exceeded");
        auto lhs = parseEquality(depth + 1);
        while (match("&&")) {
            auto rhs = parseEquality(depth + 1);
            lhs = ast::Expression::binary("&&", std::move(lhs), std::move(rhs));
        }
        return lhs;
    }

    ast::Expression parseEquality(int depth) {
        if (depth > kMaxDepth) throw std::runtime_error("Expression depth limit exceeded");
        auto lhs = parseRelational(depth + 1);
        for (;;) {
            if (match("==")) {
                auto rhs = parseRelational(depth + 1);
                lhs = ast::Expression::binary("==", std::move(lhs), std::move(rhs));
            } else if (match("!=")) {
                auto rhs = parseRelational(depth + 1);
                lhs = ast::Expression::binary("!=", std::move(lhs), std::move(rhs));
            } else if (match("~=")) {
                auto rhs = parseRelational(depth + 1);
                lhs = ast::Expression::binary("~=", std::move(lhs), std::move(rhs));
            } else {
                break;
            }
        }
        return lhs;
    }

    ast::Expression parseRelational(int depth) {
        if (depth > kMaxDepth) throw std::runtime_error("Expression depth limit exceeded");
        auto lhs = parseAddSub(depth + 1);
        for (;;) {
            if (match("<=")) {
                auto rhs = parseAddSub(depth + 1);
                lhs = ast::Expression::binary("<=", std::move(lhs), std::move(rhs));
            } else if (match(">=")) {
                auto rhs = parseAddSub(depth + 1);
                lhs = ast::Expression::binary(">=", std::move(lhs), std::move(rhs));
            } else if (match("<")) {
                auto rhs = parseAddSub(depth + 1);
                lhs = ast::Expression::binary("<", std::move(lhs), std::move(rhs));
            } else if (match(">")) {
                auto rhs = parseAddSub(depth + 1);
                lhs = ast::Expression::binary(">", std::move(lhs), std::move(rhs));
            } else {
                break;
            }
        }
        return lhs;
    }

    ast::Expression parseAddSub(int depth) {
        if (depth > kMaxDepth) throw std::runtime_error("Expression depth limit exceeded");
        auto lhs = parseMulDiv(depth + 1);
        for (;;) {
            skipWs();
            if (pos_ < text_.size() && (text_[pos_] == '+' || text_[pos_] == '-')) {
                const std::string op(1, text_[pos_++]);
                auto rhs = parseMulDiv(depth + 1);
                lhs = ast::Expression::binary(op, std::move(lhs), std::move(rhs));
            } else {
                break;
            }
        }
        return lhs;
    }

    ast::Expression parseMulDiv(int depth) {
        if (depth > kMaxDepth) throw std::runtime_error("Expression depth limit exceeded");
        auto lhs = parsePower(depth + 1);
        for (;;) {
            skipWs();
            if (pos_ < text_.size() &&
                (text_[pos_] == '*' || text_[pos_] == '/' || text_[pos_] == '%')) {
                if (text_[pos_] == '*' && pos_ + 1 < text_.size() && text_[pos_ + 1] == '*') {
                    break;
                }
                const std::string op(1, text_[pos_++]);
                auto rhs = parsePower(depth + 1);
                lhs = ast::Expression::binary(op, std::move(lhs), std::move(rhs));
            } else {
                break;
            }
        }
        return lhs;
    }

    ast::Expression parsePower(int depth) {
        if (depth > kMaxDepth) throw std::runtime_error("Expression depth limit exceeded");
        // Match BNGParser.g4 / BNG2.pl: unary binds tighter than ^, and ^ is left-associative.
        auto base = parseUnary(depth + 1);
        for (;;) {
            skipWs();
            if (match("**")) {
                auto exp = parseUnary(depth + 1);
                base = ast::Expression::binary("^", std::move(base), std::move(exp));
            } else if (pos_ < text_.size() && text_[pos_] == '^' &&
                       !(pos_ + 1 < text_.size() && text_[pos_ + 1] == '^')) {
                ++pos_;
                auto exp = parseUnary(depth + 1);
                base = ast::Expression::binary("^", std::move(base), std::move(exp));
            } else {
                break;
            }
        }
        return base;
    }

    ast::Expression parseUnary(int depth) {
        if (depth > kMaxDepth) throw std::runtime_error("Expression depth limit exceeded");
        skipWs();
        if (pos_ < text_.size() &&
            (text_[pos_] == '+' || text_[pos_] == '-' ||
             text_[pos_] == '!' || text_[pos_] == '~')) {
            // Do not treat "!=" or "~=" as unary operators.
            if ((text_[pos_] == '!' || text_[pos_] == '~') &&
                pos_ + 1 < text_.size() && text_[pos_ + 1] == '=') {
                return parsePrimary(depth + 1);
            }
            const std::string op(1, text_[pos_++]);
            return ast::Expression::unary(op, parseUnary(depth + 1));
        }
        return parsePrimary(depth + 1);
    }

    std::string parseQuotedString() {
        skipWs();
        if (pos_ >= text_.size() || (text_[pos_] != '\'' && text_[pos_] != '"')) {
            throw std::runtime_error("Expected quoted string in TFUN expression: " + text_);
        }
        const char quote = text_[pos_++];
        std::string value;
        while (pos_ < text_.size() && text_[pos_] != quote) {
            if (text_[pos_] == '\\' && pos_ + 1 < text_.size()) {
                ++pos_;
            }
            value.push_back(text_[pos_++]);
        }
        if (pos_ >= text_.size() || text_[pos_] != quote) {
            throw std::runtime_error("Unterminated string literal in TFUN expression: " + text_);
        }
        ++pos_;
        return value;
    }

    std::vector<double> parseNumericList(int depth) {
        if (depth > kMaxDepth) throw std::runtime_error("Expression depth limit exceeded");
        if (!match("[")) {
            throw std::runtime_error("Expected '[' in TFUN array: " + text_);
        }
        std::vector<double> values;
        if (!match("]")) {
            do {
                const auto elem = parseExpr(depth + 1);
                const double val = elem.evaluate([](const std::string& id) -> double {
                    throw std::runtime_error(
                        "TFUN array elements must be constant numeric values, got '" + id + "'");
                });
                if (!std::isfinite(val)) {
                    throw std::runtime_error("TFUN arrays must contain finite numeric values");
                }
                values.push_back(val);
            } while (match(","));
            if (!match("]")) {
                throw std::runtime_error("Missing ']' in TFUN array: " + text_);
            }
        }
        return values;
    }

    bool tryParseMethodOption(std::string& methodOut) {
        const std::size_t saved = pos_;
        skipWs();
        const std::size_t start = pos_;
        while (pos_ < text_.size() &&
               (std::isalnum(static_cast<unsigned char>(text_[pos_])) != 0 || text_[pos_] == '_')) {
            ++pos_;
        }
        std::string key = text_.substr(start, pos_ - start);
        std::transform(key.begin(), key.end(), key.begin(), [](unsigned char c) {
            return static_cast<char>(std::tolower(c));
        });
        if (key != "method" || !match("=>")) {
            pos_ = saved;
            return false;
        }
        skipWs();
        std::string val;
        if (pos_ < text_.size() && (text_[pos_] == '\'' || text_[pos_] == '"')) {
            val = parseQuotedString();
        } else {
            const std::size_t vStart = pos_;
            while (pos_ < text_.size() &&
                   (std::isalnum(static_cast<unsigned char>(text_[pos_])) != 0 || text_[pos_] == '_')) {
                ++pos_;
            }
            val = text_.substr(vStart, pos_ - vStart);
        }
        std::transform(val.begin(), val.end(), val.begin(), [](unsigned char c) {
            return static_cast<char>(std::tolower(c));
        });
        if (val != "linear" && val != "step") {
            throw std::runtime_error("TFUN method must be linear or step");
        }
        methodOut = std::move(val);
        return true;
    }

    ast::Expression parseTfunCall(int depth) {
        if (depth > kMaxDepth) throw std::runtime_error("Expression depth limit exceeded");
        std::vector<std::vector<double>> lists;
        std::vector<std::string> files;
        std::vector<ast::Expression> counters;
        std::string method = "linear";

        if (!match(")")) {
            do {
                skipWs();
                if (pos_ >= text_.size()) {
                    throw std::runtime_error("Unexpected end of TFUN arguments: " + text_);
                }
                std::string parsedMethod;
                if (tryParseMethodOption(parsedMethod)) {
                    method = std::move(parsedMethod);
                } else if (text_[pos_] == '[') {
                    lists.push_back(parseNumericList(depth + 1));
                } else if (text_[pos_] == '\'' || text_[pos_] == '"') {
                    files.push_back(parseQuotedString());
                } else {
                    counters.push_back(parseExpr(depth + 1));
                }
            } while (match(","));
            if (!match(")")) {
                throw std::runtime_error("Missing ')' after TFUN arguments: " + text_);
            }
        }

        if (!lists.empty()) {
            if (lists.size() != 2 || !files.empty() || counters.size() != 1) {
                throw std::runtime_error(
                    "inline TFUN requires x data, y data, and a counter: " + text_);
            }
            auto& xVals = lists[0];
            auto& yVals = lists[1];
            if (xVals.empty() || xVals.size() != yVals.size()) {
                throw std::runtime_error("TFUN arrays must have equal, non-zero lengths");
            }
            for (std::size_t i = 1; i < xVals.size(); ++i) {
                if (xVals[i] < xVals[i - 1]) {
                    throw std::runtime_error("TFUN x-values must be monotonically non-decreasing");
                }
            }
            return ast::Expression::tableFunction(
                std::move(xVals), std::move(yVals), {}, std::move(counters.front()),
                std::move(method));
        }

        if (files.size() == 1 && counters.size() <= 1) {
            if (files.front().empty()) {
                throw std::runtime_error("TFUN file path cannot be empty");
            }
            ast::Expression counter = counters.empty()
                ? ast::Expression::identifier("time")
                : std::move(counters.front());
            return ast::Expression::tableFunction(
                {}, {}, std::move(files.front()), std::move(counter), std::move(method));
        }

        throw std::runtime_error(
            "TFUN requires inline numeric arrays or a quoted file path, plus a counter: " + text_);
    }

    ast::Expression parsePrimary(int depth) {
        if (depth > kMaxDepth) throw std::runtime_error("Expression depth limit exceeded");
        skipWs();
        if (pos_ >= text_.size()) {
            throw std::runtime_error("Unexpected end of parameter expression: " + text_);
        }
        if (text_[pos_] == '(') {
            ++pos_;
            auto inner = parseExpr(depth + 1);
            if (!match(")")) {
                throw std::runtime_error("Missing ')' in parameter expression: " + text_);
            }
            return inner;
        }
        const char ch = text_[pos_];
        if (std::isdigit(static_cast<unsigned char>(ch)) != 0 || ch == '.') {
            const char* startPtr = text_.c_str() + pos_;
            char* endPtr = nullptr;
            const double val = std::strtod(startPtr, &endPtr);
            if (endPtr == startPtr || !std::isfinite(val)) {
                throw std::runtime_error("Invalid numeric literal in parameter expression: " + text_);
            }
            pos_ = static_cast<std::size_t>(endPtr - text_.c_str());
            return ast::Expression::number(val);
        }
        if (std::isalpha(static_cast<unsigned char>(ch)) != 0 || ch == '_') {
            const std::size_t start = pos_;
            while (pos_ < text_.size() &&
                   (std::isalnum(static_cast<unsigned char>(text_[pos_])) != 0 || text_[pos_] == '_')) {
                ++pos_;
            }
            std::string ident = text_.substr(start, pos_ - start);
            if (match("(")) {
                std::string lowerIdent = ident;
                std::transform(lowerIdent.begin(), lowerIdent.end(), lowerIdent.begin(),
                               [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
                if (lowerIdent == "tfun") {
                    return parseTfunCall(depth + 1);
                }
                std::vector<ast::Expression> args;
                if (!match(")")) {
                    do {
                        args.push_back(parseExpr(depth + 1));
                    } while (match(","));
                    if (!match(")")) {
                        throw std::runtime_error("Missing ')' after function arguments: " + text_);
                    }
                }
                return ast::Expression::function(std::move(ident), std::move(args));
            }
            return ast::Expression::identifier(std::move(ident));
        }
        throw std::runtime_error("Unexpected character in parameter expression: " + text_);
    }
};

ast::Expression parseNetParameterExpression(const std::string& exprText) {
    try {
        std::size_t consumed = 0;
        const double value = std::stod(exprText, &consumed);
        if (consumed == exprText.size() && std::isfinite(value)) {
            return ast::Expression::number(value);
        }
    } catch (...) {
        // Fall through to symbolic arithmetic expression parser.
    }
    SimpleNetExprParser parser(exprText);
    return parser.parse();
}

} // anonymous namespace

NetReader::ParseResult NetReader::parse(const std::filesystem::path& filepath) {
#ifdef BNG3_HOSTED_PROFILE
    (void)filepath;
    ParseResult result;
    result.error = "HOST_FS_UNSUPPORTED: NetReader::parse(path) is disabled in hosted profile; use parseString()";
    return result;
#else
    std::ifstream infile(filepath);
    if (!infile) {
        ParseResult result;
        result.error = "Failed to open file: " + filepath.string();
        return result;
    }
    return parse(infile);
#endif
}

NetReader::ParseResult NetReader::parseString(const std::string& text) {
    std::istringstream iss(text);
    return parse(iss);
}

NetReader::ParseResult NetReader::parse(std::istream& infile) {
    ParseResult result;

    std::string line;
    std::string currentSection;
    ast::ParameterList parsedParameters;
    int lineNum = 0;

    try {
        while (std::getline(infile, line)) {
            lineNum++;

            // Remove comments (everything after '#' outside quoted strings)
            std::size_t commentPos = std::string::npos;
            {
                char quote = '\0';
                for (std::size_t i = 0; i < line.size(); ++i) {
                    const char ch = line[i];
                    if (quote != '\0') {
                        if (ch == '\\' && i + 1 < line.size()) {
                            ++i;
                            continue;
                        }
                        if (ch == quote) quote = '\0';
                    } else if (ch == '\'' || ch == '"') {
                        quote = ch;
                    } else if (ch == '#') {
                        commentPos = i;
                        break;
                    }
                }
            }
            const auto inlineComment = commentPos == std::string::npos
                ? std::string() : trim(line.substr(commentPos));
            if (commentPos != std::string::npos) {
                line = line.substr(0, commentPos);
            }

            line = trim(line);
            if (line.empty()) continue;

            if (currentSection.empty() &&
                line.find("BNG3AbsoluteFluxReactionIndices") != std::string::npos) {
                const auto firstQuote = line.find('"');
                const auto secondQuote = firstQuote == std::string::npos
                    ? std::string::npos : line.find('"', firstQuote + 1);
                const auto thirdQuote = secondQuote == std::string::npos
                    ? std::string::npos : line.find('"', secondQuote + 1);
                const auto fourthQuote = thirdQuote == std::string::npos
                    ? std::string::npos : line.find('"', thirdQuote + 1);
                if (line.rfind("setOption(", 0) != 0 ||
                    firstQuote == std::string::npos ||
                    secondQuote == std::string::npos ||
                    thirdQuote == std::string::npos ||
                    fourthQuote == std::string::npos ||
                    secondQuote <= firstQuote || thirdQuote <= secondQuote ||
                    fourthQuote <= thirdQuote ||
                    trim(line.substr(fourthQuote + 1)) != ")") {
                    throw std::runtime_error(
                        "malformed BNG3AbsoluteFluxReactionIndices option");
                }
                const auto key = line.substr(firstQuote + 1,
                                             secondQuote - firstQuote - 1);
                if (key != "BNG3AbsoluteFluxReactionIndices") {
                    throw std::runtime_error(
                        "malformed BNG3AbsoluteFluxReactionIndices option");
                }
                const auto value = line.substr(thirdQuote + 1,
                                               fourthQuote - thirdQuote - 1);
                for (const auto& rawToken : split(value, ',')) {
                    const auto token = trim(rawToken);
                    if (token.empty() ||
                        !std::all_of(token.begin(), token.end(), [](unsigned char c) {
                            return std::isdigit(c) != 0;
                        })) {
                        throw std::runtime_error(
                            "invalid or duplicate absolute-flux reaction index");
                    }
                    std::size_t parsedLength = 0;
                    const auto index = std::stoull(token, &parsedLength);
                    if (parsedLength != token.size() || index == 0 ||
                        index > static_cast<unsigned long long>(
                                    std::numeric_limits<std::size_t>::max()) ||
                        !result.absoluteFluxReactionIndices.insert(
                            static_cast<std::size_t>(index)).second) {
                        throw std::runtime_error(
                            "invalid or duplicate absolute-flux reaction index");
                    }
                }
            }

            // Check for section headers (handling spaces and tabs)
            const auto headerTokens = splitWhitespace(line);
            if (!headerTokens.empty() && headerTokens[0] == "begin") {
                if (headerTokens.size() >= 2) {
                    currentSection = headerTokens[1];
                }
                continue;
            }

            if (!headerTokens.empty() && headerTokens[0] == "end") {
                currentSection.clear();
                continue;
            }

            // Parse section content
            if (currentSection == "parameters") {
                auto [name, exprText] = extractParameterNameAndExpression(line);
                parsedParameters.add(
                    ast::Parameter(name, parseNetParameterExpression(exprText)));
                result.parameterExpressions[name] = exprText;
                if (!inlineComment.empty()) {
                    result.parameterComments[name] = inlineComment;
                }
            } else if (currentSection == "compartments") {
                parseCompartmentLine(line, result);
            } else if (currentSection == "species") {
                parseSpeciesLine(line, result.species);
            } else if (currentSection == "reactions") {
                parseReactionLine(line, result.reactions);
            } else if (currentSection == "groups") {
                parseGroupLine(line, result);
                result.rawGroupLines.push_back(line);
            } else if (currentSection == "functions") {
                // Parse function: <index> <name>(<args>) <expression>
                // e.g. "1 ratefn() kcat/(Km+Sa0)" or "1 add2(x, y) x + 2*y"
                result.rawFunctionLines.push_back(line);
                const std::size_t n = line.size();
                std::size_t pos = 0;
                while (pos < n && std::isspace(static_cast<unsigned char>(line[pos])) == 0) ++pos;
                while (pos < n && std::isspace(static_cast<unsigned char>(line[pos])) != 0) ++pos;
                const std::size_t nameStart = pos;
                int parenDepth = 0;
                while (pos < n) {
                    const char ch = line[pos];
                    if (ch == '(') {
                        ++parenDepth;
                        ++pos;
                    } else if (ch == ')' && parenDepth > 0) {
                        --parenDepth;
                        ++pos;
                        if (parenDepth == 0) break;
                    } else if (parenDepth == 0 && std::isspace(static_cast<unsigned char>(ch)) != 0) {
                        break;
                    } else {
                        ++pos;
                    }
                }
                if (parenDepth != 0 || pos <= nameStart || pos >= n) {
                    throw std::runtime_error("Invalid function format in .net file: " + line);
                }
                auto name = line.substr(nameStart, pos - nameStart);
                validateNetFunctionSignature(name);
                auto expr = trim(line.substr(pos));
                if (expr.empty()) {
                    throw std::runtime_error("Invalid function format in .net file: " + line);
                }
                result.functions.emplace_back(std::move(name), std::move(expr));
            } else if (currentSection == "molecule") {
                result.rawMoleculeTypeLines.push_back(line);
            } else if (currentSection == "reaction") {
                // "reaction rules" section - store raw lines for passthrough
                result.rawReactionRuleLines.push_back(line);
            }
        }

        if (parsedParameters.size() > 0) {
            auto hasFileBackedTfun = [](auto& self, const ast::Expression& expr) -> bool {
                if (expr.kind() == ast::ExpressionKind::TableFunction &&
                    !expr.tableFilePath().empty()) {
                    return true;
                }
                for (const auto& child : expr.args()) {
                    if (self(self, child)) return true;
                }
                return false;
            };
            std::set<std::string> deferredParams;
            for (const auto& param : parsedParameters.all()) {
                if (hasFileBackedTfun(hasFileBackedTfun, param.getExpression())) {
                    deferredParams.insert(param.getName());
                }
            }
            // Propagate transitively to any parameter depending on a file-backed tfun parameter.
            bool changed = !deferredParams.empty();
            while (changed) {
                changed = false;
                for (const auto& param : parsedParameters.all()) {
                    if (deferredParams.count(param.getName()) != 0) continue;
                    for (const auto& dep : param.getExpression().getDependencies()) {
                        if (deferredParams.count(dep) != 0) {
                            deferredParams.insert(param.getName());
                            changed = true;
                            break;
                        }
                    }
                }
            }

            result.parameterAsts.reserve(parsedParameters.size());
            if (deferredParams.empty()) {
                parsedParameters.evaluateAll();
                for (const auto& param : parsedParameters.all()) {
                    const double val = parsedParameters.isTimeDependent(param.getName())
                        ? parsedParameters.evaluate(param.getName(), 0.0)
                        : param.getValue();
                    if (!std::isfinite(val)) {
                        throw std::runtime_error(
                            "Non-finite parameter value for '" + param.getName() + "'");
                    }
                    result.parameters[param.getName()] = val;
                    result.parameterAsts.push_back(param);
                }
            } else {
                for (const auto& param : parsedParameters.all()) {
                    if (deferredParams.count(param.getName()) == 0) {
                        const double val = parsedParameters.evaluate(param.getName(), 0.0);
                        if (!std::isfinite(val)) {
                            throw std::runtime_error(
                                "Non-finite parameter value for '" + param.getName() + "'");
                        }
                        result.parameters[param.getName()] = val;
                    }
                    result.parameterAsts.push_back(param);
                }
            }
        }

        // Parse compartment declarations into structured ast::Compartment records
        // now that all parameters have been evaluated.
        for (const auto& rawComp : result.compartments) {
            const std::size_t n = rawComp.size();
            std::size_t pos = 0;
            auto nextToken = [&]() -> std::string {
                while (pos < n && std::isspace(static_cast<unsigned char>(rawComp[pos])) != 0) ++pos;
                if (pos >= n) return {};
                const std::size_t start = pos;
                if (rawComp[pos] == '(') {
                    int depth = 0;
                    while (pos < n) {
                        if (rawComp[pos] == '(') ++depth;
                        else if (rawComp[pos] == ')') {
                            --depth;
                            ++pos;
                            if (depth == 0) break;
                            continue;
                        }
                        ++pos;
                    }
                } else {
                    while (pos < n && std::isspace(static_cast<unsigned char>(rawComp[pos])) == 0) ++pos;
                }
                return rawComp.substr(start, pos - start);
            };
            std::string first = nextToken();
            if (first.empty()) continue;
            const bool firstAllDigits = std::all_of(first.begin(), first.end(), [](unsigned char ch) {
                return std::isdigit(ch) != 0;
            });
            std::string compName = first;
            std::string dimTok = nextToken();
            if (firstAllDigits && !dimTok.empty() &&
                !std::all_of(dimTok.begin(), dimTok.end(), [](unsigned char ch) {
                    return std::isdigit(ch) != 0;
                })) {
                // Optional leading numeric index: "<idx> <name> <dim> <vol> [parent]"
                compName = dimTok;
                dimTok = nextToken();
            }
            const std::string rest = trim(rawComp.substr(pos));
            if (compName.empty() || dimTok.empty() || rest.empty()) {
                throw std::runtime_error("Invalid compartment format in .net file: " + rawComp);
            }
            if (!isValidNetIdentifier(compName)) {
                throw std::runtime_error(
                    "Invalid compartment identifier '" + compName + "' in .net file: " + rawComp);
            }
            std::size_t dimConsumed = 0;
            const int dim = std::stoi(dimTok, &dimConsumed);
            if (dimConsumed != dimTok.size() || dim < 0 || dim > 3) {
                throw std::runtime_error(
                    "Invalid compartment dimension '" + dimTok + "' in .net file: " + rawComp);
            }
            // Parse the full volume expression (which may contain whitespace
            // such as "2 * V0" or "(a + b) * V0") and treat any single trailing
            // identifier token as the optional parent compartment name.
            auto [volExpr, parentTok] = SimpleNetExprParser(rest).parseWithRemainder();
            if (!parentTok.empty() && !isValidNetIdentifier(parentTok)) {
                throw std::runtime_error(
                    "Invalid compartment parent '" + parentTok + "' in .net file: " + rawComp);
            }
            const double volVal = volExpr.evaluate([&](const std::string& dep) {
                const auto it = result.parameters.find(dep);
                if (it != result.parameters.end()) {
                    return it->second;
                }
                if (dep == "_pi" || dep == "_PI") {
                    return 3.14159265358979323846;
                }
                if (dep == "_e") {
                    return 2.71828182845904523536;
                }
                throw std::runtime_error(
                    "Unknown parameter '" + dep + "' in compartment volume: " + rawComp);
            }, 0.0);
            if (!std::isfinite(volVal) || volVal <= 0.0) {
                throw std::runtime_error(
                    "Compartment '" + compName + "' volume must be finite and positive: " + rawComp);
            }
            result.compartmentDimensions[compName] = dim;
            result.compartmentSizes[compName] = volVal;
            ast::Compartment comp(compName, volVal, dim, parentTok);
            if (volExpr.kind() != ast::ExpressionKind::Number) {
                comp.setVolumeExpression(volExpr);
            }
            result.parsedCompartments.push_back(std::move(comp));
        }

        for (const auto index : result.absoluteFluxReactionIndices) {
            if (index > result.reactions.size()) {
                throw std::runtime_error(
                    "absolute-flux reaction index is outside the reaction table");
            }
            std::istringstream row(result.reactions[index - 1]);
            std::size_t rowIndex = 0;
            if (!(row >> rowIndex) || rowIndex != index) {
                throw std::runtime_error(
                    "absolute-flux reaction index does not match its channel row");
            }
        }

        result.success = true;

    } catch (const std::exception& e) {
        result.success = false;
        result.error = "Parse error at line " + std::to_string(lineNum) + ": " + e.what();
    }

    return result;
}

void NetReader::parseCompartmentLine(const std::string& line, ParseResult& result) {
    // Format: <index> <name> <dimension> <size> [<parent>]
    // Example: "1 EC 3 1.0e-10"
    // Just store the line for now
    result.compartments.push_back(line);
}

void NetReader::parseSpeciesLine(const std::string& line, std::vector<std::pair<std::string, std::string>>& species) {
    // Format: <index> <pattern> <concentration>
    // Example: "1 EGFR(L,CR1,Y1068~U) 1.8e5" or "1 S(a~0,c~R) S0"
    // Note: concentration can be a numeric literal or a parameter reference

    // Split at the first whitespace after the species pattern. Concentrations
    // may be expressions containing whitespace, so they must remain intact.
    auto indexEnd = line.find_first_of(" \t");
    if (indexEnd == std::string::npos) {
        throw std::runtime_error("Invalid species format: " + line);
    }

    const auto patternStart = line.find_first_not_of(" \t", indexEnd);
    if (patternStart == std::string::npos) {
        throw std::runtime_error("Invalid species format: " + line);
    }
    const auto patternEnd = line.find_first_of(" \t", patternStart);
    if (patternEnd == std::string::npos) {
        throw std::runtime_error("Invalid species format: " + line);
    }

    std::string pattern = line.substr(patternStart, patternEnd - patternStart);
    std::string concentration = trim(line.substr(patternEnd + 1));
    if (concentration.empty()) {
        throw std::runtime_error("Invalid species format: " + line);
    }

    species.emplace_back(pattern, concentration);
}

void NetReader::parseReactionLine(const std::string& line, std::vector<std::string>& reactions) {
    // Format: <index> <reactants> <products> <rate> [<label>]
    // Example: "1 S1,S2 S3 k1*S1*S2"

    // Just store the raw line for now - full parsing needs more complex handling
    reactions.push_back(line);
}

void NetReader::parseGroupLine(const std::string& line, ParseResult& result) {
    // Two formats are supported:
    // Format A (from BNGL): <index> <name> <type> <patterns...>
    //   Example: "1 Dimers Molecules EGFR(CR1!+)"
    // Format B (from .net):  <index> <name> <weights>
    //   Example: "1 Sa0  1,4"  (weight-based species references)

    auto filtered = splitWhitespace(line);

    if (filtered.size() < 2) {
        throw std::runtime_error("Invalid observable format: " + line);
    }

    std::string name = filtered[1];
    if (!isValidNetIdentifier(name)) {
        throw std::runtime_error("Invalid group identifier in .net file: " + name);
    }

    if (filtered.size() == 2) {
        // Empty observables have a name but no species weights in .net files.
        result.observables.emplace_back(name, std::vector<std::string>{});
    } else if (filtered.size() >= 4) {
        // Format A: <index> <name> <type> <patterns...>
        std::vector<std::string> patterns;
        for (std::size_t i = 3; i < filtered.size(); ++i) {
            patterns.push_back(filtered[i]);
        }
        result.observables.emplace_back(name, patterns);
    } else {
        // Format B: <index> <name> <weights>
        // Third token is comma-separated species indices (possibly with weight multipliers)
        // e.g., "1,4" or "2*1,3*2"
        std::vector<std::string> weights;
        weights.push_back(filtered[2]);
        result.observables.emplace_back(name, weights);
    }
}

} // namespace bng::io
