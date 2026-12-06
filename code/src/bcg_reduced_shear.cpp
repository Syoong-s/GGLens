#include "bcg_reduced_shear.hpp"
#include "bcg_archive.hpp"
#include <numeric>
#include <random>

namespace bcg {
namespace {
constexpr std::size_t maximum_pilot = 65536;
constexpr std::size_t minimum_pilot = 512;
constexpr std::array<double, 3> bandwidth_factors{0.5, 1.0, 2.0};
constexpr double minimum_information_ratio = 9.0;
constexpr double maximum_information_change = 0.25;
constexpr double maximum_response_change = 0.05;

struct Coefficients {
    double beta1 = std::numeric_limits<double>::quiet_NaN(), beta2 = beta1;
    double information = beta1, noise = beta1;
    bool finite = false;
};

// One uniformly selected index in each stratum avoids collecting M samples
// from every MPI rank. The complete pilot always has min(M,N) elements, with
// a fixed seed; rank-local storage is bounded by that same number.
std::vector<std::uint64_t> pilot_indices(std::uint64_t total, std::size_t target) {
    std::vector<std::uint64_t> indices;
    indices.reserve(target);
    std::mt19937_64 random(0x525350444653594dULL);
    const auto quotient = total / target, remainder = total % target;
    const auto boundary = [&](std::uint64_t j) {
        return quotient*j + (remainder*j)/target;
    };
    for (std::size_t j = 0; j < target; ++j) {
        std::uniform_int_distribution<std::uint64_t> choose(boundary(j), boundary(j+1)-1);
        indices.push_back(choose(random));
    }
    return indices;
}

// Epanechnikov density estimate at a signed-bin boundary. A common kernel is
// multiplied by D, D*beta and D*beta^2, preserving constant-beta identities.
double kernel(double residual, double boundary, double width) {
    const double u = (residual-boundary)/width;
    return std::abs(u) < 1 ? 0.75*(1-u*u)/width : 0;
}

class ResponseSums {
    std::size_t bins_, slots_, stride_;
    std::vector<long double> data_;
public:
    ResponseSums(std::size_t bins, std::size_t slots)
        : bins_(bins), slots_(slots), stride_(bins*(1+4*bandwidth_factors.size())) {
        if (stride_ > static_cast<std::size_t>(std::numeric_limits<int>::max())/slots_)
            throw std::runtime_error("Reduced-shear response MPI count overflow");
        data_.assign(stride_*slots_, 0);
    }

    void add_count(std::size_t bin, std::size_t region) {
        ++data_[bin];
        ++data_[region*stride_+bin];
    }

    void add(std::size_t level, std::size_t bin, std::size_t region,
             long double response, long double beta) {
        const auto first = bins_ + 4*level*bins_ + bin;
        const std::array<long double, 4> values{
            response, response*beta, response*beta*beta, response*response};
        for (std::size_t q = 0; q < values.size(); ++q) {
            const auto at = first + q*bins_;
            data_[at] += values[q];
            data_[region*stride_+at] += values[q];
        }
    }

    void reduce(MPI_Comm comm) {
        MPI_Allreduce(MPI_IN_PLACE, data_.data(), static_cast<int>(data_.size()),
                      MPI_LONG_DOUBLE, MPI_SUM, comm);
    }

    Coefficients coefficients(std::size_t level, std::size_t omitted = 0) const {
        const auto value = [&](std::size_t offset) {
            return data_[offset] - (omitted ? data_[omitted*stride_+offset] : 0);
        };
        long double information = 0, noise = 0, numerator1 = 0, numerator2 = 0;
        for (std::size_t b = 0; b < bins_; ++b) {
            const auto n = value(b);
            if (!(n > 0)) continue; // The original PDF target also skips empty bins.
            const auto first = bins_ + 4*level*bins_ + b;
            const auto a0 = value(first), a1 = value(first+bins_), a2 = value(first+2*bins_);
            information += a0*a0/n;
            numerator1 += a0*a1/n;
            numerator2 += a0*a2/n;
            noise += value(first+3*bins_)/n;
        }
        Coefficients out;
        if (!(information > 0 && noise >= 0 && std::isfinite(information) && std::isfinite(noise)))
            return out;
        out.beta1 = static_cast<double>(numerator1/information);
        out.beta2 = static_cast<double>(numerator2/information);
        out.information = static_cast<double>(information);
        out.noise = static_cast<double>(noise);
        out.finite = std::isfinite(out.beta1) && std::isfinite(out.beta2) &&
                     std::isfinite(out.information) && std::isfinite(out.noise);
        return out;
    }
};

bool informative(const Coefficients &c) {
    return c.finite && c.information > minimum_information_ratio*c.noise;
}

std::pair<double, double> changes(const Coefficients &a, const Coefficients &b, double beta_max) {
    if (!(a.finite && b.finite))
        return {std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
    const double information = std::abs(a.information-b.information)/std::max(a.information,b.information);
    const double first_scale = std::max({std::abs(a.beta1), std::abs(b.beta1), beta_max});
    const double second_scale = std::max({std::abs(a.beta2), std::abs(b.beta2), beta_max*beta_max});
    const double response = std::max(std::abs(a.beta1-b.beta1)/first_scale,
                                     std::abs(a.beta2-b.beta2)/second_scale);
    return {information, response};
}
} // namespace

ReducedShearResponse measure_reduced_shear_response(const PairStore &pairs,
    const std::vector<int> &labels, const std::vector<double> &edges,
    const ReplicaFit &fit, int regions, MPI_Comm comm) {
    ReducedShearResponse out;
    if (fit.status != PdfStatus::valid || !std::isfinite(fit.value)) {
        out.status = ReducedShearStatus::invalid_pdf;
        return out;
    }
    if (regions <= 0 || edges.empty() || !std::is_sorted(edges.begin(), edges.end()) ||
        std::adjacent_find(edges.begin(), edges.end()) != edges.end() ||
        !std::all_of(edges.begin(), edges.end(), [](double x) { return x > 0 && std::isfinite(x); })) {
        out.status = ReducedShearStatus::invalid_input;
        return out;
    }

    int rank = 0, ranks = 0;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &ranks);
    std::vector<std::int64_t> counts(ranks);
    MPI_Allgather(&pairs.count, 1, MPI_INT64_T, counts.data(), 1, MPI_INT64_T, comm);
    std::uint64_t total = 0, local_begin = 0;
    for (int r = 0; r < ranks; ++r) {
        if (counts[r] < 0 || static_cast<std::uint64_t>(counts[r]) >
            static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max())-total)
            throw std::runtime_error("Reduced-shear pair count overflow");
        if (r == rank) local_begin = total;
        total += static_cast<std::uint64_t>(counts[r]);
    }
    if (!total) { out.status = ReducedShearStatus::too_few; return out; }
    const auto pilot_size = static_cast<std::size_t>(std::min<std::uint64_t>(maximum_pilot,total));
    const auto indices = pilot_indices(total,pilot_size);
    auto next = std::lower_bound(indices.begin(), indices.end(), local_begin);
    const auto end = std::lower_bound(indices.begin(), indices.end(), local_begin+pairs.count);
    std::vector<double> pilot;
    pilot.reserve(end-next);
    std::uint64_t position = local_begin;
    int invalid = 0;
    std::vector<std::int64_t> region_count(regions,0);
    double beta_min = std::numeric_limits<double>::infinity(), beta_max = 0;
    pairs.scan([&](const PairRecord &p) {
        const double residual = std::fma(-fit.value,p.det,p.gt);
        const bool valid = std::isfinite(residual) && std::isfinite(p.det) &&
              std::isfinite(p.beta) && p.beta > 0 && p.lens >= 0 &&
              static_cast<std::size_t>(p.lens) < labels.size() &&
              labels[p.lens] >= 0 && labels[p.lens] < regions;
        if (!valid) invalid = 1;
        else ++region_count[labels[p.lens]];
        beta_min = std::min(beta_min,static_cast<double>(p.beta));
        beta_max = std::max(beta_max,static_cast<double>(p.beta));
        if (next != end && *next == position) { pilot.push_back(residual); ++next; }
        ++position;
    });
    if (next != end || position != local_begin+static_cast<std::uint64_t>(pairs.count)) invalid = 1;
    MPI_Allreduce(MPI_IN_PLACE, &invalid, 1, MPI_INT, MPI_MAX, comm);
    MPI_Allreduce(MPI_IN_PLACE, &beta_min, 1, MPI_DOUBLE, MPI_MIN, comm);
    MPI_Allreduce(MPI_IN_PLACE, &beta_max, 1, MPI_DOUBLE, MPI_MAX, comm);
    MPI_Allreduce(MPI_IN_PLACE,region_count.data(),regions,MPI_INT64_T,MPI_SUM,comm);
    out.beta_min = beta_min;
    out.beta_max = beta_max;
    out.pilot_count = static_cast<std::int64_t>(pilot_size);
    if (invalid) { out.status = ReducedShearStatus::invalid_input; return out; }
    out.beta1_replicas.assign(regions,out.beta1);
    out.beta2_replicas.assign(regions,out.beta2);
    if (beta_min == beta_max) {
        // For fixed edges Q(s,epsilon)=Q(s-epsilon*beta^q,0), exactly.
        // No density estimate or response-identifiability test is necessary.
        out.constant_beta = true;
        out.beta1 = beta_min;
        out.beta2 = beta_min*beta_min;
        for (int region = 0; region < regions; ++region) if (total > static_cast<std::uint64_t>(region_count[region])) {
            out.beta1_replicas[region] = out.beta1;
            out.beta2_replicas[region] = out.beta2;
        }
        out.bandwidth_change = out.response_change = 0;
        out.status = ReducedShearStatus::valid;
        return out;
    }
    if (pilot_size < minimum_pilot) { out.status = ReducedShearStatus::too_few; return out; }

    std::vector<int> sample_counts(ranks), displacements(ranks);
    const int local_samples = static_cast<int>(pilot.size());
    MPI_Allgather(&local_samples,1,MPI_INT,sample_counts.data(),1,MPI_INT,comm);
    for (int r = 1; r < ranks; ++r) displacements[r] = displacements[r-1]+sample_counts[r-1];
    if (displacements.back()+sample_counts.back() != static_cast<int>(pilot_size))
        throw std::runtime_error("Incomplete reduced-shear pilot sample");
    std::vector<double> global_pilot(pilot_size);
    MPI_Allgatherv(pilot.data(),local_samples,MPI_DOUBLE,global_pilot.data(),
                   sample_counts.data(),displacements.data(),MPI_DOUBLE,comm);

    std::vector<double> boundaries{0};
    boundaries.insert(boundaries.end(),edges.begin(),edges.end());
    for (double edge : edges) boundaries.push_back(-edge);
    const auto neighbour = std::max<std::size_t>(16,std::min<std::size_t>(256,pilot_size/128));
    std::vector<double> widths(boundaries.size()), distances(pilot_size);
    for (std::size_t j = 0; j < boundaries.size(); ++j) {
        for (std::size_t i = 0; i < pilot_size; ++i) distances[i] = std::abs(global_pilot[i]-boundaries[j]);
        std::nth_element(distances.begin(),distances.begin()+neighbour,distances.end());
        widths[j] = distances[neighbour];
        if (!(widths[j] > 0 && std::isfinite(widths[j]) &&
              std::isfinite(1/(bandwidth_factors.front()*widths[j])) &&
              std::isfinite(bandwidth_factors.back()*widths[j]))) {
            out.status = ReducedShearStatus::bandwidth_failure;
            return out;
        }
    }

    const auto bins = edges.size()+1;
    ResponseSums sums(bins,static_cast<std::size_t>(regions)+1);
    std::vector<double> gradient(bins);
    pairs.scan([&](const PairRecord &p) {
        const auto region = static_cast<std::size_t>(labels[p.lens])+1;
        const double residual = std::fma(-fit.value,p.det,p.gt);
        const auto bin = std::lower_bound(edges.begin(),edges.end(),std::abs(residual))-edges.begin();
        sums.add_count(static_cast<std::size_t>(bin),region);
        for (std::size_t level = 0; level < bandwidth_factors.size(); ++level) {
            std::fill(gradient.begin(),gradient.end(),0);
            const double factor = bandwidth_factors[level];
            gradient[0] = 2*kernel(residual,0,factor*widths[0]);
            for (std::size_t j = 1; j < boundaries.size(); ++j) {
                const auto magnitude_bin = j <= edges.size() ? j : j-edges.size();
                const double density = kernel(residual,boundaries[j],factor*widths[j]);
                gradient[magnitude_bin-1] -= density;
                gradient[magnitude_bin] += density;
            }
            for (std::size_t b = 0; b < bins; ++b)
                sums.add(level,b,region,static_cast<long double>(p.det)*gradient[b],p.beta);
        }
    });
    sums.reduce(comm);
    std::array<Coefficients,bandwidth_factors.size()> coefficients;
    for (std::size_t j = 0; j < coefficients.size(); ++j) coefficients[j] = sums.coefficients(j);
    std::size_t selected = coefficients.size()-1;
    out.status = informative(coefficients[selected]) ? ReducedShearStatus::unstable_response
                                                    : ReducedShearStatus::weak_response;
    for (std::size_t j = coefficients.size()-1; j > 0; --j) {
        const auto change = changes(coefficients[j],coefficients[j-1],beta_max);
        if (informative(coefficients[j]) && informative(coefficients[j-1]) &&
            change.first <= maximum_information_change && change.second <= maximum_response_change) {
            selected = j;
            out.status = ReducedShearStatus::valid;
            break;
        }
    }
    const auto &chosen = coefficients[selected];
    out.beta1 = chosen.beta1;
    out.beta2 = chosen.beta2;
    out.information = chosen.information;
    out.noise_information = chosen.noise;
    const auto change = changes(chosen,coefficients[selected-1],beta_max);
    out.bandwidth_change = change.first;
    out.response_change = change.second;
    out.bandwidths = widths;
    for (auto &width : out.bandwidths) width *= bandwidth_factors[selected];
    for (int region = 0; region < regions; ++region) {
        const auto replica = sums.coefficients(selected,static_cast<std::size_t>(region)+1);
        if (informative(replica)) {
            out.beta1_replicas[region] = replica.beta1;
            out.beta2_replicas[region] = replica.beta2;
        }
    }
    return out;
}

void write_reduced_shear_diagnostics(const PairStore &pairs,
    const std::vector<int> &labels, const std::vector<double> &edges,
    const ReplicaFit &fit, const ReducedShearResponse &response,
    int regions, MPI_Comm comm, const std::string &path) {
    int rank = 0, ranks = 0;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &ranks);
    if (ranks <= 0) throw std::runtime_error("Invalid reduced-shear diagnostic communicator");
    std::vector<std::int64_t> counts(static_cast<std::size_t>(ranks));
    MPI_Allgather(&pairs.count, 1, MPI_INT64_T, counts.data(), 1, MPI_INT64_T, comm);
    std::uint64_t total = 0, local_begin = 0;
    for (int r = 0; r < ranks; ++r) {
        if (counts[r] < 0 || static_cast<std::uint64_t>(counts[r]) >
            static_cast<std::uint64_t>(std::numeric_limits<std::int64_t>::max())-total)
            throw std::runtime_error("Reduced-shear diagnostic pair count overflow");
        if (r == rank) local_begin = total;
        total += static_cast<std::uint64_t>(counts[r]);
    }
    constexpr std::size_t columns = 5; // Gt, Dt, beta, internal lens index, region.
    const auto samples = static_cast<std::size_t>(std::min<std::uint64_t>(maximum_pilot, total));
    const auto indices = samples ? pilot_indices(total, samples) : std::vector<std::uint64_t>{};
    const auto local_end = local_begin+static_cast<std::uint64_t>(pairs.count);
    auto next = std::lower_bound(indices.begin(), indices.end(), local_begin);
    const auto end = std::lower_bound(indices.begin(), indices.end(), local_end);
    const auto local_samples = static_cast<std::size_t>(end-next);
    if (samples > static_cast<std::size_t>(std::numeric_limits<int>::max())/columns)
        throw std::runtime_error("Reduced-shear diagnostic MPI count overflow");
    std::vector<double> local(columns*local_samples);
    std::size_t kept = 0;
    std::uint64_t position = local_begin;
    int invalid = regions <= 0;
    pairs.scan([&](const PairRecord &pair) {
        const bool valid_lens = pair.lens >= 0 && static_cast<std::size_t>(pair.lens) < labels.size();
        const int region = valid_lens ? labels[pair.lens] : -1;
        if (!valid_lens || region < 0 || region >= regions || position >= local_end) invalid = 1;
        if (next != end && *next == position) {
            const auto first = columns*kept;
            local[first] = pair.gt;
            local[first+1] = pair.det;
            local[first+2] = pair.beta;
            local[first+3] = pair.lens;
            local[first+4] = region;
            ++kept;
            ++next;
        }
        ++position;
    });
    if (next != end || kept != local_samples || position != local_end) invalid = 1;
    MPI_Allreduce(MPI_IN_PLACE, &invalid, 1, MPI_INT, MPI_MAX, comm);
    if (invalid)
        throw std::runtime_error("Invalid pair counts or lens/region labels in reduced-shear diagnostic export");

    // Requested indices and contiguous rank ranges determine receive sizes
    // without broadcasting any sampled rows. Gatherv preserves rank order, so
    // the root can attach exact uint64 indices without casting them to double.
    std::vector<int> receive_counts, displacements;
    std::vector<double> gathered;
    if (rank == 0) {
        receive_counts.resize(static_cast<std::size_t>(ranks));
        displacements.resize(static_cast<std::size_t>(ranks));
        std::uint64_t start = 0;
        std::size_t offset = 0;
        for (int r = 0; r < ranks; ++r) {
            const auto finish = start+static_cast<std::uint64_t>(counts[r]);
            const auto first = std::lower_bound(indices.begin(), indices.end(), start);
            const auto last = std::lower_bound(indices.begin(), indices.end(), finish);
            const auto number = columns*static_cast<std::size_t>(last-first);
            receive_counts[r] = static_cast<int>(number);
            displacements[r] = static_cast<int>(offset);
            offset += number;
            start = finish;
        }
        if (offset != columns*samples)
            throw std::runtime_error("Incomplete reduced-shear diagnostic sample partition");
        gathered.resize(columns*samples);
    }
    MPI_Gatherv(local.data(), static_cast<int>(local.size()), MPI_DOUBLE,
                gathered.data(), receive_counts.data(), displacements.data(), MPI_DOUBLE, 0, comm);
    if (rank != 0) return;
    if (path.empty()) throw std::runtime_error("Empty reduced-shear diagnostic output path");
    archive::publish(fs::path(path), [&](const auto &temporary) {
        std::ofstream out(temporary, std::ios::out | std::ios::trunc);
        if (!out) throw std::runtime_error("Cannot write reduced-shear diagnostics: " + path);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out << std::setprecision(std::numeric_limits<double>::max_digits10)
            << "# format=FQ_REDUCED_SHEAR_DIAGNOSTICS_V1\n"
            << "# method=pdf-sym-boundary-knn-v1\n"
            << "# sampling_method=stratified-global-index-mt19937_64-v1\n"
            << "# sampling_seed=0x525350444653594d\n"
            << "# total_pairs=" << total << '\n'
            << "# sample_count=" << samples << '\n'
            << "# complete_sample=" << (total == samples ? 1 : 0) << '\n'
            << "# sample_note=" << (total == samples ? "All projected pairs are present."
                  : "Random stratified subset only; this is not the full PDF-SYM data.") << '\n'
            << "# global_index_definition=Zero-based concatenation by MPI rank and PairStore scan order; not a source ID.\n"
            << "# lens_index_definition=Zero-based internal selected-lens index; not a catalog group ID.\n"
            << "# determinism=Fixed seed for the same global scan order and C++ library implementation.\n"
            << "# mpi_ranks=" << ranks << '\n'
            << "# regions=" << regions << '\n'
            << "# full_fit=" << fit.value << '\n'
            << "# full_fit_status=" << static_cast<unsigned>(fit.status) << '\n'
            << "# status=" << reduced_shear_status_name(response.status) << '\n'
            << "# status_code=" << static_cast<unsigned>(response.status) << '\n'
            << "# constant_beta=" << response.constant_beta << '\n'
            << "# response_pilot_count=" << response.pilot_count << '\n'
            << "# L1=" << response.beta1 << '\n'
            << "# L2=" << response.beta2 << '\n'
            << "# beta_min=" << response.beta_min << '\n'
            << "# beta_max=" << response.beta_max << '\n'
            << "# H=" << response.information << '\n'
            << "# V=" << response.noise_information << '\n'
            << "# dH=" << response.bandwidth_change << '\n'
            << "# dL=" << response.response_change << '\n'
            << "# pdf_edges=";
        for (std::size_t i = 0; i < edges.size(); ++i) out << (i ? " " : "") << edges[i];
        out << "\n# kernel_widths=";
        for (std::size_t i = 0; i < response.bandwidths.size(); ++i)
            out << (i ? " " : "") << response.bandwidths[i];
        out << "\n# kernel_width_order=0, positive PDF edges, then negative PDF edges\n"
            << "global_index\tG_t\tD_t\tbeta\tlens_index\tregion\n";
        for (std::size_t i = 0; i < samples; ++i) {
            const auto first = columns*i;
            out << indices[i] << '\t' << gathered[first] << '\t' << gathered[first+1]
                << '\t' << gathered[first+2] << '\t' << static_cast<std::int64_t>(gathered[first+3])
                << '\t' << static_cast<int>(gathered[first+4]) << '\n';
        }
        out.close();
    });
}
} // namespace bcg
