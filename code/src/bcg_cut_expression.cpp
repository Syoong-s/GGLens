#include "bcg_cut_expression.hpp"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdlib>
#include <iterator>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace bcg {
namespace {
struct Operator {
    std::string_view token;
    CutOp op;
    int precedence;
};

constexpr Operator binary_operators[] = {
    {"||", CutOp::jump_if_true, 1}, {"&&", CutOp::jump_if_false, 2},
    {"==", CutOp::equal, 3}, {"!=", CutOp::not_equal, 3},
    {"<=", CutOp::less_equal, 4}, {">=", CutOp::greater_equal, 4},
    {"<", CutOp::less, 4}, {">", CutOp::greater, 4},
    {"+", CutOp::add, 5}, {"-", CutOp::subtract, 5},
    {"*", CutOp::multiply, 6}, {"/", CutOp::divide, 6}, {"%", CutOp::remainder, 6},
    {"^", CutOp::power, 8},
};

struct Function {
    std::string_view name;
    CutOp op;
    int arguments;
};

constexpr Function functions[] = {
    {"sqrt", CutOp::square_root, 1}, {"abs", CutOp::absolute, 1},
    {"min", CutOp::minimum, 2}, {"max", CutOp::maximum, 2}, {"pow", CutOp::power, 2},
    {"log", CutOp::log, 1}, {"log10", CutOp::log10, 1}, {"exp", CutOp::exponential, 1},
};

// ==========================================
// Class: CutCompiler
// Method: Compile a precedence-ordered expression to stack instructions and short-circuit jumps.
// ==========================================
class CutCompiler {
public:
    CutCompiler(const std::string &text, const std::function<int(const std::string &)> &resolve,
                bool use_headers = false)
        : text_(text), resolve_(resolve), use_headers_(use_headers) {}

    // Compile one complete expression. Trailing tokens must also be consumed.
    std::vector<CutInstruction> compile() {
        expression(1, 0);
        space();
        if (pos_ != text_.size()) fail("unexpected token");
        return std::move(code_);
    }

private:
    const std::string &text_;
    const std::function<int(const std::string &)> &resolve_;
    bool use_headers_;
    std::vector<CutInstruction> code_;
    std::size_t pos_ = 0;

    // Point to the failing token in the expression printed by the caller.
    [[noreturn]] void fail(const std::string &message) const {
        throw std::invalid_argument(message + " at expression character " + std::to_string(pos_ + 1));
    }

    void space() {
        while (pos_ < text_.size() && std::isspace(static_cast<unsigned char>(text_[pos_]))) ++pos_;
    }

    bool consume(char token) {
        space();
        if (pos_ == text_.size() || text_[pos_] != token) return false;
        ++pos_;
        return true;
    }

    void expect(char token) {
        if (!consume(token)) fail(std::string("expected '") + token + "'");
    }

    // Longer comparison tokens precede their single-character prefixes.
    const Operator *next_operator() {
        space();
        for (const auto &op : binary_operators)
            if (text_.compare(pos_, op.token.size(), op.token) == 0) return &op;
        return nullptr;
    }

    // The minimum precedence separates operands without changing their evaluation order.
    void expression(int minimum_precedence, int depth) {
        if (depth > 256) fail("expression nesting exceeds 256 levels");
        primary(depth);
        while (const auto *op = next_operator()) {
            if (op->precedence < minimum_precedence) break;
            pos_ += op->token.size();
            const bool short_circuit = op->op == CutOp::jump_if_false || op->op == CutOp::jump_if_true;
            const auto jump = code_.size();
            if (short_circuit) code_.push_back({op->op});
            expression(op->precedence + (op->op != CutOp::power), depth + 1);
            if (short_circuit) {
                code_.push_back({CutOp::truth, 1});
                if (code_.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
                    fail("expression exceeds instruction limit");
                code_[jump].index = static_cast<int>(code_.size());
            } else {
                code_.push_back({op->op, 2});
            }
        }
    }

    // Resolve columns exactly once and place function arguments on the evaluation stack.
    void primary(int depth) {
        constexpr int unary_precedence = 7;
        if (consume('+')) { expression(unary_precedence, depth + 1); return; }
        if (consume('-')) {
            expression(unary_precedence, depth + 1);
            code_.push_back({CutOp::negate, 1});
            return;
        }
        if (consume('!')) {
            expression(unary_precedence, depth + 1);
            code_.push_back({CutOp::logical_not, 1});
            return;
        }
        if (consume('(')) {
            expression(1, depth + 1);
            expect(')');
            return;
        }
        if (consume('`')) {
            const auto end = text_.find('`', pos_);
            if (end == std::string::npos || end == pos_) fail("expected a backtick-quoted column key");
            const auto key = text_.substr(pos_, end - pos_);
            if (!use_headers_ && (key.size() <= 4 || (key.compare(0, 4, "int-") && key.compare(0, 4, "ext-") &&
                                                     key.compare(0, 4, "grp-"))))
                fail("column references must use their full int-*, ext-* or grp-* configuration key");
            code_.push_back({CutOp::column, resolve_(key)});
            pos_ = end + 1;
            return;
        }
        if (pos_ == text_.size()) fail("expected an operand");
        const auto first = static_cast<unsigned char>(text_[pos_]);
        if (std::isdigit(first) || first == '.') {
            const auto *start = text_.c_str() + pos_;
            char *end = nullptr;
            const double value = std::strtod(start, &end);
            if (end == start || !std::isfinite(value)) fail("expected a finite number");
            pos_ += static_cast<std::size_t>(end - start);
            code_.push_back({CutOp::constant, 0, value});
            return;
        }
        if (!std::isalpha(first) && first != '_') fail("expected an operand");
        function(depth);
    }

    // Bare names identify supported functions. Columns must use backticks.
    void function(int depth) {
        const auto begin = pos_;
        while (pos_ < text_.size()) {
            const auto ch = static_cast<unsigned char>(text_[pos_]);
            if (!std::isalnum(ch) && ch != '_') break;
            ++pos_;
        }
        const auto name = std::string_view(text_).substr(begin, pos_ - begin);
        const auto *function = std::find_if(std::begin(functions), std::end(functions),
            [name](const Function &candidate) { return candidate.name == name; });
        if (function == std::end(functions)) fail("unknown function or unquoted column " + std::string(name));
        expect('(');
        for (int argument = 0; argument < function->arguments; ++argument) {
            if (argument) expect(',');
            expression(1, depth + 1);
        }
        expect(')');
        code_.push_back({function->op, function->arguments});
    }
};

// ==========================================
// Function: compute
// Method: Evaluate a numeric, comparison, or unary operation on stack operands.
// ==========================================
double compute(CutOp op, double a, double b) {
    switch (op) {
    case CutOp::negate: return -a;
    case CutOp::logical_not: return a == 0;
    case CutOp::truth: return a != 0;
    case CutOp::add: return a + b;
    case CutOp::subtract: return a - b;
    case CutOp::multiply: return a * b;
    case CutOp::divide: return a / b;
    case CutOp::remainder: return std::fmod(a, b);
    case CutOp::power: return std::pow(a, b);
    case CutOp::less: return a < b;
    case CutOp::less_equal: return a <= b;
    case CutOp::greater: return a > b;
    case CutOp::greater_equal: return a >= b;
    case CutOp::equal: return a == b;
    case CutOp::not_equal: return a != b;
    case CutOp::square_root: return std::sqrt(a);
    case CutOp::absolute: return std::abs(a);
    case CutOp::minimum: return std::min(a, b);
    case CutOp::maximum: return std::max(a, b);
    case CutOp::log: return std::log(a);
    case CutOp::log10: return std::log10(a);
    case CutOp::exponential: return std::exp(a);
    default: throw std::logic_error("Invalid numeric cut instruction");
    }
}
} // namespace

// ==========================================
// Function: compile_cut_expression
// Method: Validate syntax and bind backtick references to physical column indices.
// ==========================================
std::vector<CutInstruction> compile_cut_expression(
    const std::string &expression, const std::function<int(const std::string &)> &resolve_column) {
    return CutCompiler(expression, resolve_column).compile();
}

std::vector<CutInstruction> compile_header_expression(
    const std::string &expression, const std::function<int(const std::string &)> &resolve_header) {
    return CutCompiler(expression, resolve_header, true).compile();
}

// ==========================================
// Function: evaluate_expression
// Method: Evaluate one row with a reusable stack, rejecting invalid executed operations.
// ==========================================
bool evaluate_expression(const std::vector<CutInstruction> &code, const std::vector<double> &values,
                         std::vector<double> &stack, double &result) {
    stack.clear();
    std::size_t pc = 0;
    while (pc < code.size()) {
        const auto &instruction = code[pc++];
        switch (instruction.op) {
        case CutOp::constant:
            stack.push_back(instruction.value);
            break;
        case CutOp::column:
            stack.push_back(values[instruction.index]);
            break;
        case CutOp::jump_if_false:
        case CutOp::jump_if_true: {
            const bool value = stack.back() != 0;
            if (value == (instruction.op == CutOp::jump_if_true)) {
                stack.back() = value;
                pc = static_cast<std::size_t>(instruction.index);
            } else {
                stack.pop_back();
            }
            break;
        }
        default: {
            const double b = stack.back();
            if ((instruction.op == CutOp::divide || instruction.op == CutOp::remainder) && b == 0)
                return false;
            if (instruction.index == 2) stack.pop_back();
            auto &result = stack.back();
            result = compute(instruction.op, result, b);
            if (!std::isfinite(result)) return false;
        }
        }
    }
    result = stack.back();
    return true;
}

bool evaluate_cut_expression(const std::vector<CutInstruction> &code, const std::vector<double> &values,
                             std::vector<double> &stack, double low, double high) {
    double value;
    return evaluate_expression(code, values, stack, value) && value >= low && value <= high;
}
} // namespace bcg
