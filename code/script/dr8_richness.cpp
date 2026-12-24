// Join the NGC and SGC DR8 group tables to their concatenated 12-column
// measurement file. The output preserves every group and its original row ID.
#include <array>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>

namespace fs = std::filesystem;
using Row = std::array<double, 6>; // BCG ra, dec, group z, logMh, richness, finite stellar mass

template <std::size_t N>
std::array<double, N> numbers(const std::string &line) {
    const char *p = line.data(), *end = p + line.size();
    auto space = [&] { while (p != end && (*p == ' ' || *p == '\t' || *p == '\r')) ++p; };
    std::array<double, N> result{};
    for (auto &x : result) {
        space();
        if (p != end && *p == '+') ++p;
        auto parsed = std::from_chars(p, end, x);
        if (parsed.ec != std::errc{}) throw std::runtime_error("Invalid DR8 field: " + line);
        p = parsed.ptr;
    }
    space();
    if (p != end) throw std::runtime_error("Unexpected DR8 column: " + line);
    return result;
}

int main(int argc, char **argv) {
    long long total = 0;
    try {
        if (argc != 4) throw std::runtime_error("Usage: dr8_richness DR8_DIR WORK_DIR OUTPUT_DIR");
        const fs::path input(argv[1]), work(argv[2]), output(argv[3]);
        std::ifstream merged(input / "DR8_merged.txt");
        std::ofstream table, binary, counts;
        for (auto stream : {&table, &binary, &counts})
            stream->exceptions(std::ios::badbit | std::ios::failbit);
        table.open(output / "DR8_merged_richness.txt.part");
        binary.open(work / "bcg.bin.part", std::ios::binary);
        counts.open(work / "caps.txt.part");
        std::string line, raw;
        for (const std::string cap : {"NGC", "SGC"}) {
            std::ifstream groups(input / ("DESI_" + cap + "P_group"));
            long long count = 0, members = 0, missing = 0;
            while (std::getline(groups, raw)) {
                if (!std::getline(merged, line)) throw std::runtime_error("Short merged file");
                const auto g = numbers<7>(raw);
                const auto m = numbers<12>(line);
                ++count;
                ++total;
                if (g[0] != count || m[0] != count || (g[2] == 360 ? 0 : g[2]) != m[1] ||
                    g[3] != m[2] || g[4] != m[3] || g[5] != m[4])
                    throw std::runtime_error(cap + " ID or group property mismatch: " + line);
                if (!(g[1] >= 1 && g[1] <= 1e7 && g[1] == std::floor(g[1]) &&
                      m[5] >= 0 && m[5] < 360 && std::abs(m[6]) <= 90 &&
                      m[3] > 0 && m[3] <= 5 && std::isfinite(m[4])))
                    throw std::runtime_error("Invalid group value: " + line);
                for (int i = 8; i < 12; ++i)
                    if (!std::isfinite(m[i])) throw std::runtime_error("Invalid centroid: " + line);
                const int richness = static_cast<int>(g[1]);
                members += richness;
                const bool usable = std::isfinite(m[7]);
                missing += !usable;
                const Row record{m[5], m[6], m[3], m[4], g[1], usable ? 1. : 0.};
                binary.write(reinterpret_cast<const char *>(record.data()), sizeof(record));
                table << line << ' ' << richness << '\n';
                if (total % 10000000 == 0) std::cout << "Checked " << total << std::endl;
            }
            if (!count || !groups.eof()) throw std::runtime_error("Cannot read group catalog " + cap);
            std::cout << cap << " groups, members, missing stellar masses: "
                      << count << ' ' << members << ' ' << missing << std::endl;
            counts << cap << ' ' << count << ' ' << members << ' ' << missing << '\n';
        }
        if (std::getline(merged, line) || !merged.eof()) throw std::runtime_error("Extra or unreadable merged rows");
        table.close();
        binary.close();
        counts.close();
        fs::rename(work / "bcg.bin.part", work / "bcg.bin");
        fs::rename(work / "caps.txt.part", work / "caps.txt");
        fs::rename(output / "DR8_merged_richness.txt.part", output / "DR8_merged_richness.txt");
    } catch (const std::exception &e) {
        std::cerr << "Merged row " << total << ": " << e.what() << std::endl;
        return 1;
    }
}
