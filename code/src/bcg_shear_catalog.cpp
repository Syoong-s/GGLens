#include "bcg_shear_cuts.hpp"

namespace bcg {
namespace {
using Field = ShearRow::Field;

// ==========================================
// Function: normalized_header_name
// Method: Match table headers without changing the spelling of INI keys.
// ==========================================
std::string normalized_header_name(std::string name) {
    std::transform(name.begin(), name.end(), name.begin(),
        [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return name;
}

// ==========================================
// Function: detect_shear_layout
// Method: Validate the first header, bind inputs and compile configured cut expressions.
// ==========================================
ShearLayout detect_shear_layout(const std::string &path, const ShearColumns &shear_columns,
                                const Cuts &cuts, bool use_pair_redshift_error) {
    std::ifstream in(path);
    std::string header;
    if (!std::getline(in, header)) throw std::runtime_error("Cannot read shear header: " + path);
    header = trim(header);
    if (!header.empty() && header.front() == '#') header.erase(0, 1);
    std::istringstream input(header);
    std::vector<std::string> header_columns;
    std::unordered_map<std::string, std::vector<int>> positions_by_name;
    for (std::string name; input >> name;) {
        if (header_columns.size() >= static_cast<std::size_t>(std::numeric_limits<int>::max()) /
                                     sizeof(ShearLayout::Column))
            throw std::runtime_error("Shear header exceeds MPI count limit: " + path);
        const int index = static_cast<int>(header_columns.size());
        positions_by_name[normalized_header_name(name)].push_back(index);
        header_columns.push_back(std::move(name));
    }
    if (header_columns.empty()) throw std::runtime_error("Empty shear header: " + path);

    const auto section = [](const std::string &key) {
        return key.compare(0, 4, "int-") == 0 ? "shear_columns." : "external_columns.";
    };
    std::unordered_map<std::string, int> mapped;
    for (const auto &[key, mapping] : shear_columns) {
        const auto &name = mapping.name;
        if (!mapping.position && name.empty()) continue;
        const auto setting = std::string(section(key)) + key;
        if (mapping.position) {
            const int position = *mapping.position;
            if (position < 1 || static_cast<std::size_t>(position) > header_columns.size())
                throw std::runtime_error("Column " + std::to_string(position) + " is out of range for " +
                    setting + " in " + path + " (header has " + std::to_string(header_columns.size()) + " columns)");
            const auto &actual = header_columns[position - 1];
            if (!name.empty() && normalized_header_name(actual) != normalized_header_name(name))
                throw std::runtime_error("Header mismatch for " + setting + " in " + path +
                    ": column " + std::to_string(position) + " is '" + actual + "', expected '" + name + "'");
            mapped.emplace(key, position - 1);
            continue;
        }
        const auto candidates = positions_by_name.find(normalized_header_name(name));
        if (candidates == positions_by_name.end())
            throw std::runtime_error("Missing shear header '" + name + "' for " + setting + ": " + path);
        if (candidates->second.size() > 1) {
            std::ostringstream positions;
            for (std::size_t i = 0; i < candidates->second.size(); ++i) {
                if (i) positions << ", ";
                positions << candidates->second[i] + 1;
            }
            throw std::runtime_error("Ambiguous shear header '" + name + "' for " + setting + " in " +
                                     path + " at columns " + positions.str());
        }
        mapped.emplace(key, candidates->second.front());
    }

    ShearLayout layout;
    layout.columns.resize(header_columns.size());
    const auto resolve = [&](const std::string &key) {
        if (const auto column = mapped.find(key); column != mapped.end()) return column->second;
        throw std::invalid_argument("Missing or empty column mapping " + std::string(section(key)) + key + ": " + path);
    };
    const auto assign = [&](const char *key, Field field) {
        const int index = resolve(key);
        auto &column = layout.columns[index];
        if (column.destination >= 0)
            throw std::runtime_error("Shear column assigned twice: " + std::to_string(index + 1) +
                                     " while assigning " + key + ": " + path);
        column.destination = field;
    };
    assign("ext-ra", Field::ra);
    assign("ext-dec", Field::dec);
    assign("ext-zp", Field::zp);
    if (use_pair_redshift_error) assign("ext-zp-err", Field::zp_err);
    if (cuts.ccd_cut_enabled()) assign("ext-ccd-num", Field::ccd_num);
    if (cuts.exposure_bar_enabled()) assign("ext-expo-num", Field::expo_num);
    if (cuts.bar_enabled()) {
        assign("ext-mag-stellar-locus", Field::mag_stellar_locus);
        assign("int-half_light_flux", Field::half_light_flux);
        assign("int-half_light_area", Field::half_light_area);
        assign("int-psf_FWHM", Field::psf_fwhm);
    }
    assign("int-g1", Field::g1);
    assign("int-g2", Field::g2);
    assign("int-de", Field::de);
    assign("int-h1", Field::h1);
    assign("int-h2", Field::h2);
    assign("int-gf1", Field::gf1);
    assign("int-gf2", Field::gf2);

    for (const auto &cut : cuts.expressions) {
        try {
            auto code = compile_cut_expression(cut.expression, [&](const std::string &key) {
                const int index = resolve(key);
                layout.columns[index].expression_input = true;
                return index;
            });
            const double inf = std::numeric_limits<double>::infinity();
            layout.rules.push_back({std::move(code), cut.low.value_or(-inf), cut.high.value_or(inf)});
        } catch (const std::invalid_argument &error) {
            throw std::runtime_error("INI line " + std::to_string(cut.line) + ": " + cut.key + ": " + error.what());
        }
    }
    return layout;
}

// ==========================================
// Function: parse_shear_values
// Method: Decode used columns once and keep finite rows in the duplicate stream.
// ==========================================
bool parse_shear_values(const std::string &line, ShearRow &row, const ShearLayout &layout,
                        std::vector<double> &values, const std::string &path, std::size_t lineno) {
    const char *p = line.c_str();
    while (std::isspace(static_cast<unsigned char>(*p))) ++p;
    if (!*p || *p == '#') return false;
    bool finite_row = true;
    for (std::size_t i = 0; i < layout.columns.size(); ++i) {
        const char *start = p;
        while (*p && *p != '#' && !std::isspace(static_cast<unsigned char>(*p))) ++p;
        const auto &column = layout.columns[i];
        if (column.used()) {
            char *end = nullptr;
            const double value = std::strtod(start, &end);
            if (end == start || end != p)
                throw std::runtime_error("Invalid numeric shear value at " + path + ":" +
                    std::to_string(lineno) + ", column " + std::to_string(i + 1));
            if (!std::isfinite(value) || std::abs(value) > 1e300) finite_row = false;
            if (column.destination >= 0) row.values[static_cast<std::size_t>(column.destination)] = value;
            if (column.expression_input) values[i] = value;
        }
        while (std::isspace(static_cast<unsigned char>(*p))) ++p;
    }
    return finite_row;
}

// ==========================================
// Function: broadcast_records
// Method: Send only POD column mappings or compiled instructions.
// ==========================================
template <typename T>
void broadcast_records(std::vector<T> &records, int rank, MPI_Comm comm) {
    static_assert(std::is_trivially_copyable_v<T>, "MPI layouts require trivially copyable records");
    if (records.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()) / sizeof(T))
        throw std::runtime_error("Shear layout exceeds MPI count limit");
    int count = static_cast<int>(records.size());
    MPI_Bcast(&count, 1, MPI_INT, 0, comm);
    if (rank != 0) records.resize(static_cast<std::size_t>(count));
    MPI_Bcast(records.data(), static_cast<int>(records.size() * sizeof(T)), MPI_BYTE, 0, comm);
}
} // namespace

// ==========================================
// Function: read_shear_layout
// Method: Read the first header on rank zero and broadcast the shared layout and code.
// ==========================================
ShearLayout read_shear_layout(const std::string &first_path, const ShearColumns &shear_columns,
                              const Cuts &cuts, bool use_pair_redshift_error, MPI_Comm comm) {
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    ShearLayout layout;
    if (rank == 0) {
        layout = detect_shear_layout(first_path, shear_columns, cuts, use_pair_redshift_error);
    } else {
        const double inf = std::numeric_limits<double>::infinity();
        for (const auto &cut : cuts.expressions)
            layout.rules.push_back({{}, cut.low.value_or(-inf), cut.high.value_or(inf)});
    }
    broadcast_records(layout.columns, rank, comm);
    for (auto &rule : layout.rules) broadcast_records(rule.code, rank, comm);
    return layout;
}

// ==========================================
// Function: for_each_shear_row
// Method: Decode one catalog and evaluate row cuts using reusable expression buffers.
// ==========================================
void for_each_shear_row(const std::string &path, const ShearLayout &layout,
                        const std::function<void(const ShearRow &)> &visit) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot read shear catalog: " + path);
    in.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
    std::vector<double> values(layout.rules.empty() ? 0 : layout.columns.size());
    std::vector<double> stack;
    std::string line;
    std::size_t lineno = 1;
    while (std::getline(in, line)) {
        ++lineno;
        ShearRow row;
        if (!parse_shear_values(line, row, layout, values, path, lineno)) continue;
        row.passes_column_cuts = std::all_of(layout.rules.begin(), layout.rules.end(),
            [&](const auto &rule) { return evaluate_cut_expression(rule.code, values, stack, rule.low, rule.high); });
        visit(row);
    }
    if (!in.eof()) throw std::runtime_error("I/O failure reading: " + path);
}
} // namespace bcg
