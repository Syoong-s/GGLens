#include "bcg_column_mapping.hpp"

namespace bcg {
namespace {
// ==========================================
// Function: normalized_header_name
// Method: Match table headers without changing the spelling of INI keys.
// ==========================================
std::string normalized_header_name(std::string name) {
    std::transform(name.begin(), name.end(), name.begin(),
        [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return name;
}

std::string column_section(const std::string &key) {
    if (key.compare(0, 4, "grp-") == 0) return "group_file_columns.";
    return key.compare(0, 4, "int-") == 0 ? "shear_columns." : "external_columns.";
}
} // namespace

ResolvedColumns resolve_catalog_columns(const std::string &path, const ColumnMappings &columns,
                                        const std::vector<std::string> &header_columns, int width,
                                        bool is_group_file) {
    const std::string kind = is_group_file ? "group" : "shear";
    std::unordered_map<std::string, std::vector<int>> positions_by_name;
    for (std::size_t i = 0; i < header_columns.size(); ++i)
        positions_by_name[normalized_header_name(header_columns[i])].push_back(static_cast<int>(i));
    ResolvedColumns mapped;
    for (const auto &[key, mapping] : columns) {
        const auto &name = mapping.name;
        if (!mapping.position && name.empty()) continue;
        const auto setting = column_section(key) + key;
        if (!name.empty() && header_columns.empty())
            throw std::runtime_error(setting + " specifies a header name with fmt-header=false in " + path);
        if (mapping.position) {
            const int position = *mapping.position;
            if (position < 1 || position > width)
                throw std::runtime_error("Column " + std::to_string(position) + " is out of range for " +
                    setting + " in " + path + (header_columns.empty() ? " (table has " : " (header has ") +
                    std::to_string(width) + " columns)");
            if (!name.empty()) {
                const auto &actual = header_columns.at(position - 1);
                if (normalized_header_name(actual) != normalized_header_name(name))
                    throw std::runtime_error("Header mismatch for " + setting + " in " + path +
                        ": column " + std::to_string(position) + " is '" + actual + "', expected '" + name + "'");
            }
            mapped.emplace(key, position - 1);
            continue;
        }
        const auto candidates = positions_by_name.find(normalized_header_name(name));
        if (candidates == positions_by_name.end())
            throw std::runtime_error("Missing " + kind + " header '" + name + "' for " + setting + ": " + path);
        if (candidates->second.size() > 1) {
            std::ostringstream positions;
            for (std::size_t i = 0; i < candidates->second.size(); ++i) {
                if (i) positions << ", ";
                positions << candidates->second[i] + 1;
            }
            throw std::runtime_error("Ambiguous " + kind + " header '" + name + "' for " + setting + " in " +
                                     path + " at columns " + positions.str());
        }
        mapped.emplace(key, candidates->second.front());
    }
    return mapped;
}

int require_column(const ResolvedColumns &columns, const std::string &key, const std::string &path) {
    if (const auto column = columns.find(key); column != columns.end()) return column->second;
    throw std::invalid_argument("Missing or empty column mapping " + column_section(key) + key + ": " + path);
}
} // namespace bcg
