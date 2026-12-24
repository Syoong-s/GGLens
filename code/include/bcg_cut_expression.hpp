#pragma once
#include <functional>
#include <string>
#include <optional>
#include <vector>

namespace bcg {
enum class CutOp {
    constant, column, negate, logical_not, truth,
    add, subtract, multiply, divide, remainder, power,
    less, less_equal, greater, greater_equal, equal, not_equal,
    jump_if_false, jump_if_true,
    square_root, absolute, minimum, maximum, log, log10, exponential
};

// ==========================================
// Structure: CutInstruction
// Method: Store an operation with its constant, column index, jump target, or operand count.
// ==========================================
struct CutInstruction {
    CutOp op;
    int index = 0;
    double value = 0;
};

struct ExpressionCut {
    std::string key, expression;
    int line;
    std::optional<double> low, high;
};

struct CutRule {
    std::vector<CutInstruction> code;
    double low, high;
};

std::vector<CutInstruction> compile_cut_expression(
    const std::string &expression, const std::function<int(const std::string &)> &resolve_column);
std::vector<CutInstruction> compile_header_expression(
    const std::string &expression, const std::function<int(const std::string &)> &resolve_header);
bool evaluate_expression(const std::vector<CutInstruction> &code, const std::vector<double> &values,
                         std::vector<double> &stack, double &result);
bool evaluate_cut_expression(const std::vector<CutInstruction> &code, const std::vector<double> &values,
                             std::vector<double> &stack, double low, double high);
} // namespace bcg
