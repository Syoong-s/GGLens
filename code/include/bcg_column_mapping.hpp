#pragma once
#include "bcg_catalog.hpp"
#include <optional>

namespace bcg {
struct ColumnMapping {
    std::string name;
    std::optional<int> position; // One-based catalog position.
};
using ColumnMappings = std::unordered_map<std::string, ColumnMapping>;

// Internal indices start at zero. Empty selectors are bound only if requested.
using ResolvedColumns = std::unordered_map<std::string, int>;
ResolvedColumns resolve_catalog_columns(const std::string &path, const ColumnMappings &columns,
                                        const std::vector<std::string> &header, int width,
                                        bool is_group_file);
int require_column(const ResolvedColumns &columns, const std::string &key, const std::string &path);
} // namespace bcg
