#pragma once
#include "bcg_catalog.hpp"
#include <optional>

namespace bcg {
struct ColumnMapping {
    std::string name;
    std::optional<int> position; // One-based catalog position.
    std::string expression{}; // Only ext-color can be derived from several header columns.
};
using ColumnMappings = std::unordered_map<std::string, ColumnMapping>;

// Internal indices start at zero. Empty selectors are omitted.
using ResolvedColumns = std::unordered_map<std::string, int>;
ResolvedColumns resolve_catalog_columns(const std::string &path, const ColumnMappings &columns,
                                        const std::vector<std::string> &header, int width,
                                        bool is_group_file);
int require_column(const ResolvedColumns &columns, const std::string &key, const std::string &path);

// The field lies within a null-terminated catalog line. Reject partial tokens,
// but let numeric overflow through as infinity for the row validity check.
inline bool parse_mapped_number(const char *first, const char *last, double &value) {
    if (first == last) return false;
    char *end = nullptr;
    value = std::strtod(first, &end);
    return end == last;
}

inline bool valid_catalog_value(double value) {
    return std::isfinite(value) && std::abs(value) <= 1e300;
}
} // namespace bcg
