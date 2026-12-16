#include "bcg_dr9_rows.hpp"
#include <iostream>

namespace bcg {
int first_row_width(const std::string &path, const CatalogTextFormat &format, std::string *header) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("Cannot open catalog: " + path);
    if (format.header) {
        if (!header) in.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
        else if (!std::getline(in, *header) || trim(*header).empty())
            throw std::runtime_error("Empty group header: " + path);
    }
    std::string line;
    while (std::getline(in, line)) {
        if (!is_catalog_data_row(line)) continue;
        std::string_view remaining = line;
        std::size_t width = 0;
        while (take_catalog_field(remaining, format.delimiter).data()) ++width;
        if (width > static_cast<std::size_t>(std::numeric_limits<int>::max()))
            throw std::runtime_error("Too many catalog columns: " + path);
        return static_cast<int>(width);
    }
    if (!in.eof() || in.bad()) throw std::runtime_error("Read failed for catalog: " + path);
    throw std::runtime_error("No data row in first catalog: " + path);
}

std::vector<std::string> group_header_fields(std::string_view line, CatalogDelimiter delimiter) {
    const auto start = line.find_first_not_of(catalog_whitespace);
    if (start != std::string_view::npos && line[start] == '#') line.remove_prefix(start + 1);
    std::vector<std::string> fields;
    for (;;) {
        auto field = take_catalog_field(line, delimiter);
        if (!field.data()) break;
        std::string name(trim_catalog_field(field));
        if (delimiter == CatalogDelimiter::comma && name.size() >= 2 && name.front() == '"' && name.back() == '"') {
            name = name.substr(1, name.size() - 2);
            for (auto pos = name.find("\"\""); pos != std::string::npos; pos = name.find("\"\"", pos + 1))
                name.erase(pos, 1);
        }
        fields.push_back(std::move(name));
    }
    return fields;
}

namespace {
int resolve_column(int column, int width, const char *key, bool allow_zero = false) {
    if (column == 0 && allow_zero) return 0;
    const int resolved = column < 0 ? width + column + 1 : column;
    if (resolved < 1 || resolved > width) {
        throw std::runtime_error(std::string(key) + " = " + std::to_string(column) +
                                 " is outside the catalog's " + std::to_string(width) + " columns");
    }
    return resolved;
}
} // namespace

GroupColumns read_group_file_columns(const std::vector<CatalogTriple> &triples,
                                     const GroupFileColumns &settings, Center center, MPI_Comm comm) {
    int rank = 0, width = 0;
    MPI_Comm_rank(comm, &rank);
    std::vector<std::string> metadata;
    if (!rank) {
        const auto &path = triples.front().group;
        std::string header;
        width = first_row_width(path, settings.text, &header);
        metadata.push_back(path);
        if (settings.text.header) metadata.push_back(std::move(header));
    }
    MPI_Bcast(&width, 1, MPI_INT, 0, comm);
    broadcast_paths(metadata, comm);
    const auto &path = metadata.at(0);
    std::vector<std::string> header;
    if (settings.text.header) {
        header = group_header_fields(metadata.at(1), settings.text.delimiter);
        if (header.size() != static_cast<std::size_t>(width))
            throw std::runtime_error("Group header and first row have different column counts: " + path);
    }
    const auto mapped = resolve_catalog_columns(path, settings.mappings, header, width, true);
    std::unordered_set<int> assigned;
    const auto bind = [&](const std::string &key) {
        const int column = require_column(mapped, key, path) + 1;
        if (!assigned.insert(column).second)
            throw std::runtime_error("Group column assigned twice: " + std::to_string(column) +
                                     " while assigning " + key + ": " + path);
        return column;
    };
    GroupColumns group{};
    group.text = settings.text;
    group.mass_format = settings.mass_format;
    group.id = mapped.count("grp-id") ? bind("grp-id") : 0;
    group.redshift = bind("grp-zp");
    group.halo_mass = bind("grp-log-halo-mass");
    if (mapped.count("grp-richness")) group.richness = mapped.at("grp-richness") + 1;
    auto &d = group.direct.emplace();
    d.stellar_unit = settings.stellar_unit;
    d.stellar_format = settings.stellar_format.value_or(settings.mass_format);
    const std::string prefix = center == Center::group ? "grp-" : "grp-" + std::string(center_name(center)) + "-";
    d.ra = bind(prefix + "ra");
    d.dec = bind(prefix + "dec");
    if (center == Center::bcg) d.stellar_mass = bind("grp-log-stellar-mass");

    // Validate aliases once and keep the cache key independent of map iteration order.
    auto &positions = d.mapped_columns;
    for (const auto &entry : mapped) positions.push_back(entry.second + 1);
    std::sort(positions.begin(), positions.end());
    positions.erase(std::unique(positions.begin(), positions.end()), positions.end());

    for (const auto &cut : settings.cuts) {
        try {
            auto code = compile_cut_expression(cut.expression, [&](const std::string &key) {
                if (key.compare(0, 4, "grp-") != 0)
                    throw std::invalid_argument("Cannot mix grp-* and int-*/ext-* in the same cut");
                return require_column(mapped, key, path);
            });
            const double inf = std::numeric_limits<double>::infinity();
            d.rules.push_back({std::move(code), cut.low.value_or(-inf), cut.high.value_or(inf)});
        } catch (const std::invalid_argument &error) {
            throw std::runtime_error("INI line " + std::to_string(cut.line) + ": " + cut.key + ": " + error.what());
        }
    }
    return group;
}

LensColumns read_lens_columns(const std::vector<CatalogTriple> &triples,
                              LensColumns columns, Center center, MPI_Comm comm) {
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    std::array<int, 3> widths{};
    auto &[group, galaxy, member] = columns;
    if (rank == 0) {
        const auto &first = triples.front();
        widths = {first_row_width(first.group, group.text), first_row_width(first.galaxy, galaxy.text),
                  first_row_width(first.member, member.text)};
        std::cout << "First catalog columns: Group " << widths[0] << ", Galaxy " << widths[1]
                  << ", Member " << widths[2] << std::endl;
    }
    MPI_Bcast(widths.data(), static_cast<int>(widths.size()), MPI_INT, 0, comm);
    const auto [group_width, galaxy_width, member_width] = widths;
    group.id = resolve_column(group.id, group_width, "group_columns.id", true);
    group.redshift = resolve_column(group.redshift, group_width, "group_columns.redshift");
    group.halo_mass = resolve_column(group.halo_mass, group_width, "group_columns.log-halo-mass");
    if (group.richness) group.richness = resolve_column(group.richness, group_width, "group_columns.richness");
    galaxy.id = resolve_column(galaxy.id, galaxy_width, "galaxy_columns.id", true);
    galaxy.ra = resolve_column(galaxy.ra, galaxy_width, "galaxy_columns.ra");
    galaxy.dec = resolve_column(galaxy.dec, galaxy_width, "galaxy_columns.dec");
    member.galaxy_id = resolve_column(member.galaxy_id, member_width, "member_columns.galaxy-id");
    member.group_id = resolve_column(member.group_id, member_width, "member_columns.group-id");
    galaxy.luminosity = center == Center::lwc ?
        resolve_column(galaxy.luminosity, galaxy_width, "galaxy_columns.luminosity") : 0;
    if (center == Center::bcg) {
        galaxy.stellar_mass = resolve_column(galaxy.stellar_mass, galaxy_width, "galaxy_columns.log-stellar-mass");
        galaxy.photometry_select = resolve_column(galaxy.photometry_select, galaxy_width,
                                                  "galaxy_columns.photometry-select", true);
        member.brightest = resolve_column(member.brightest, member_width, "member_columns.brightest-flag");
    } else {
        galaxy.stellar_mass = galaxy.photometry_select = member.brightest = 0;
    }
    return columns;
}

std::int64_t preceding_catalog_rows(std::int64_t local_rows, MPI_Comm comm) {
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    std::int64_t offset = 0;
    MPI_Exscan(&local_rows, &offset, 1, MPI_INT64_T, MPI_SUM, comm);
    return rank == 0 ? 0 : offset;
}

std::int64_t galaxy_row_offset(const std::string &path, const GalaxyColumns &columns, MPI_Comm comm) {
    if (columns.id != 0) return 0;
    int rank = 0, ranks = 1;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &ranks);
    if (ranks == 1) return 0;

    // Galaxy matches need the global ID before parsing any fields.
    std::int64_t rows = 0;
    if (rank < ranks - 1) {
        Dr9Rows input(path, columns.text.header, comm);
        std::string line;
        while (input.next(line)) {}
        rows = input.row_number();
    }
    return preceding_catalog_rows(rows, comm);
}
} // namespace bcg
