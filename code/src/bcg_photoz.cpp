#include "bcg_esd.hpp"
#include "bcg_archive.hpp"
#include "bcg_dr9_rows.hpp"
#include "bcg_physics.hpp"
#include <iostream>
#include <map>
#include <set>
#include <unordered_map>

namespace bcg_esd {
namespace {
using Cell = std::array<int,4>;
using Vector = std::vector<double>;
using Hist = std::array<Vector,3>;

bool inside(double x, const std::optional<double> &lo, const std::optional<double> &hi) {
    return (!lo || x >= *lo) && (!hi || x < *hi);
}

// Fine z, mass/magnitude, richness/color, relative photo-z error class.
// Keep open-ended mass, magnitude and color bins so unobserved tails stay visible.
Cell features(bool lens, double z, double a, double b, double err) {
    if (!(z >= 0 && z <= 5 && std::abs(a) < 1e4 && std::isfinite(b) &&
          (lens ? b >= 0 : (std::abs(b) < 1e4 && err >= 0))))
        throw std::runtime_error("Invalid photo-z redshift, richness, magnitude, color or error");
    if (lens)
        return {int(std::floor(100*z+1e-10)), int(std::floor((a-13.27)/.36)),
                (b>=10)+(b>=25), 0};
    return {int(std::floor(50*z+1e-10)), int(std::floor((a-20.875)/.75)),
            int(std::floor((b+.025)/.55)), err/(1+z)>=.05};
}
Cell coarse(bool lens, Cell x) {
    x[0] /= lens ? 2 : 5;
    if (!lens) x[1] = int(std::floor(.5*x[1]));
    return x;
}
using Label = std::pair<int,int>;
std::array<Label,3> axes(bool lens, const Cell &x) {
    if (lens) return {{{x[0],0},{x[0]/10,x[1]},{x[0]/10,x[2]}}};
    return {{{x[0],0},{x[1],x[2]},{x[3],0}}};
}

struct Spectrum {
    Cell cell;
    PhotozIndex index;
    double zp, zs, cp, cs, base;
};

struct Table {
    bool lens;
    const PhotozCatalog &cfg;
    std::vector<Spectrum> spec; // Rank zero only, one entry per independent object.
    // Slots enumerate possible fine cells within supported coarse cells.
    // The deterministic keys let ranks sum responses without storing pairs.
    std::map<Cell,std::uint32_t> slots;
    std::vector<PhotozIndex> cells;
    Vector counts;
    std::array<std::map<Label,int>,3> labels;
    Hist parent;
    int duplicates = 0;
    double source_floor, error_factor;

    bool eligible(double z, double a, double err=0) const {
        return inside(z,cfg.min_z,cfg.max_z) &&
               (lens || (z>source_floor+error_factor*err && inside(a,cfg.min_mag,cfg.max_mag)));
    }
    PhotozIndex lookup(const Cell &cell) const {
        PhotozIndex index;
        index.cell=cell;
        const auto it=slots.find(cell);
        return it==slots.end() ? index : cells[it->second];
    }
    void read(const Config &c) {
        std::string line;
        const int width = bcg::first_row_width(cfg.path,cfg.format,&line);
        std::vector<std::string> header;
        if (cfg.format.header) {
            header = bcg::group_header_fields(line,cfg.format.delimiter);
            if (int(header.size())!=width) throw std::runtime_error("Photo-z header width mismatch: "+cfg.path);
        }
        const auto mapped = bcg::resolve_catalog_columns(cfg.path,cfg.columns,header,width,true);
        std::set<int> used;
        auto col = [&](const char *name) {
            const auto it = mapped.find(name);
            if (it==mapped.end() || !used.insert(it->second).second)
                throw std::runtime_error("Missing or repeated photo-z column "+std::string(name)+" in "+cfg.path);
            return it->second+1;
        };
        const int ra=col("ra"), dec=col("dec"), zp=col("z-phot"), zs=col("z-spec");
        const int a=col(lens?"log-mh":"mag"), b=col(lens?"richness":"color");
        const int err=lens?0:col("z-phot-err"), id=mapped.count("id")?col("id"):0;
        const int weight=mapped.count("weight")?col("weight"):0;
        std::ifstream input(cfg.path);
        if (cfg.format.header) std::getline(input,line);
        bcg::Dr9Fields row(cfg.path,cfg.format.delimiter);
        std::unordered_set<std::int64_t> ids;
        std::set<std::pair<double,double>> positions;
        bcg::Cosmology cosmo(c.cosmology.omega_m,c.cosmology.h);
        while (std::getline(input,line)) {
            if (!bcg::is_catalog_data_row(line)) continue;
            row.reset(line);
            auto value = [&](int pos) {
                double v=row.mapped_number(pos);
                if (!bcg::valid_catalog_value(v)) throw std::runtime_error("Non-finite photo-z field: "+cfg.path);
                return v;
            };
            const double r=value(ra), d=value(dec), z=value(zp), t=value(zs);
            const double x=value(a), y=value(b), e=err?value(err):0, w=weight?value(weight):1;
            if (!(r>=0 && r<360 && std::abs(d)<=90 && z>0 && z<=5 && t>=0 && t<=5 &&
                  (!lens || t>0) && w>=0))
                throw std::runtime_error("Invalid photo-z position, redshift or weight: "+cfg.path);
            if (!w || !eligible(z,x,e) || (lens && (z<c.zmin || z>=c.zmax || x<c.mmin || x>=c.mmax))) continue;
            const bool unique = id ? ids.insert(row.number<std::int64_t>(id)).second
                                   : positions.emplace(r,d).second;
            if (!unique) { ++duplicates; continue; }
            spec.push_back({features(lens,z,x,y,e),{},z,t,cosmo.chi(z),cosmo.chi(t),w});
        }
        if (input.bad() || !input.eof() || spec.empty())
            throw std::runtime_error("Cannot read any usable photo-z spectra from "+cfg.path);
    }
    Table(const Config &c, bool is_lens, MPI_Comm comm)
        : lens(is_lens), cfg(is_lens?c.photoz.lens:c.photoz.source),
          source_floor(c.zmin+c.dzmin), error_factor(c.uses_pair_redshift_error()?c.dz_err_k:0.) {
        int rank=0;
        MPI_Comm_rank(comm,&rank);
        if (!rank) read(c);
        std::set<Cell> unique;
        for (const auto &s:spec) unique.insert(s.cell);
        const std::vector<Cell> present(unique.begin(),unique.end());
        std::set<Cell> support;
        for (const auto &cell:bcg::allgather_rows(present,comm)) {
            support.insert(coarse(lens,cell));
            const auto keys=axes(lens,cell);
            for (int k=0;k<3;++k) labels[k].emplace(keys[k],int(labels[k].size()));
        }
        const int nz=lens?2:5, nm=lens?1:2;
        for (const auto &key:support) {
            for (int i=0;i<nz;++i) for (int j=0;j<nm;++j) {
                PhotozIndex idx;
                idx.cell={key[0]*nz+i,key[1]*nm+j,key[2],key[3]};
                const auto tags=axes(lens,idx.cell);
                idx.covered=true;
                for (int k=0;k<3;++k) {
                    const auto it=labels[k].find(tags[k]);
                    if (it==labels[k].end()) { idx.covered=false; break; }
                    idx.axis[k]=it->second;
                }
                if (!idx.covered) continue;
                if (cells.size()>=UINT32_MAX) throw std::runtime_error("Too many photo-z cells");
                idx.slot=static_cast<std::uint32_t>(cells.size());
                slots.emplace(idx.cell,idx.slot);
                cells.push_back(idx);
            }
        }
        counts.resize(cells.size());
        for (int k=0;k<3;++k) parent[k].resize(labels[k].size());
        for (auto &s:spec) s.index=lookup(s.cell);
    }
};

void add(Hist &hist, const PhotozIndex &index, double w) {
    for (int k=0;k<3;++k) hist[k][index.axis[k]]+=w;
}
void reduce(Vector &v, int rank, MPI_Comm comm) {
    if (v.size()>std::size_t(std::numeric_limits<int>::max())) throw std::runtime_error("Photo-z grid too large");
    MPI_Reduce(rank?v.data():MPI_IN_PLACE,v.data(),int(v.size()),MPI_DOUBLE,MPI_SUM,0,comm);
}
double total(const Vector &v) { return std::accumulate(v.begin(),v.end(),0.); }

struct Balance {
    Vector weights;
    std::vector<bool> supported;
    double neff=0, residual=0, max_weight=0, p95=0, p99=0;
    std::size_t active=0;
};
Hist marginals(const Table &table, const Vector &w) {
    Hist h;
    for (int k=0;k<3;++k) h[k].resize(table.labels[k].size());
    for (std::size_t i=0;i<w.size();++i) add(h,table.spec[i].index,w[i]);
    return h;
}

// Fit the parent population first. The bin pass transfers the actual angular,
// source-selection and Q*beta contributions to the same independent spectra.
Balance rake(const Table &table, const Hist &target, Vector w, int passes,
             int bin, std::ostream &out) {
    const double norm=total(target[0]);
    Balance result;
    if (norm>0) {
        for (int pass=0;pass<passes;++pass) {
            for (int k : {1,2,0}) { // Close each pass on the fine redshift marginal.
                Vector ratio(target[k].size());
                for (std::size_t i=0;i<w.size();++i) ratio[table.spec[i].index.axis[k]]+=w[i];
                for (std::size_t j=0;j<ratio.size();++j)
                    ratio[j]=ratio[j]>0 ? (target[k][j]/norm)/ratio[j] : 0;
                for (std::size_t i=0;i<w.size();++i) w[i]*=ratio[table.spec[i].index.axis[k]];
            }
        }
    } else std::fill(w.begin(),w.end(),0.);
    double sum=total(w);
    if (!std::isfinite(sum)) throw std::runtime_error("Invalid photo-z balance weights");
    double squares=0;
    for (auto &v:w) {
        if (sum>0) v/=sum;
        if (v>0) ++result.active;
        result.max_weight=std::max(result.max_weight,v);
        squares+=v*v;
    }
    if (squares>0) result.neff=1/squares;
    const auto before=marginals(table, [&] {
        Vector base;
        for (const auto &s:table.spec) base.push_back(s.base);
        return base;
    }());
    const auto after=marginals(table,w);
    std::set<Cell> occupied;
    for (std::size_t i=0;i<w.size();++i)
        if (w[i]>0) occupied.insert(coarse(table.lens,table.spec[i].cell));
    for (const auto &cell:table.cells) {
        const auto &a=cell.axis;
        result.supported.push_back(occupied.count(coarse(table.lens,cell.cell)) &&
                                   after[0][a[0]]>0 && after[1][a[1]]>0 && after[2][a[2]]>0);
    }
    for (int k=0;k<3;++k) {
        double tv=0;
        const double initial=total(before[k]);
        for (const auto &[key,j]:table.labels[k]) {
            const double p=norm>0 ? target[k][j]/norm : 0;
            tv+=std::abs(after[k][j]-p);
            out<<bin<<' '<<(table.lens?"lens":"source")<<' '<<k<<' '<<key.first<<' '<<key.second
               <<' '<<p<<' '<<before[k][j]/initial<<' '<<after[k][j]<<'\n';
        }
        result.residual=std::max(result.residual,tv*.5);
    }
    if (result.active) {
        Vector active;
        active.reserve(result.active);
        for (double v:w) if (v>0) active.push_back(v);
        const auto quantile=[&](double p) {
            auto it=active.begin()+std::size_t(p*(active.size()-1));
            std::nth_element(active.begin(),it,active.end());
            return *it;
        };
        result.p95=quantile(.95);
        result.p99=quantile(.99);
    }
    result.weights=std::move(w);
    return result;
}

// For every observed source-z bin keep the upper-tail probability and
// inverse-distance moment. The true foreground then has exactly zero efficiency.
struct Tail {
    Vector distance, prob, inverse;
    void build(std::vector<std::pair<double,double>> &points) {
        std::sort(points.begin(),points.end());
        prob.resize(points.size()+1);
        inverse.resize(points.size()+1);
        for (const auto &[d,w]:points) distance.push_back(d);
        for (std::size_t i=points.size();i--;) {
            const auto [d,w]=points[i];
            prob[i]=prob[i+1]+w;
            inverse[i]=inverse[i+1]+(d>0?w/d:0);
        }
    }
    double response(double z, double chi) const {
        const auto i=std::upper_bound(distance.begin(),distance.end(),chi)-distance.begin();
        return (1+z)*chi*std::max(0.,prob[i]-chi*inverse[i]);
    }
};

struct Bin {
    Hist lens, source;
    std::unordered_map<std::uint64_t,double> blocks;
    std::map<Cell,double> missing_lens, missing_source;
    Vector joint, stats=Vector(6); // total, L, S, joint, negative response, pairs
};

// Collapse overlaps at the pair level. A missing redshift combination takes
// precedence over a simultaneous loss of support in any other attribute.
struct SupportLoss {
    double redshift=0, attributes=0, lens=0, source=0;
};

// Route sparse sums to rank zero one radial bin at a time. Bound the receive
// buffer independently of the number of ranks and the size of the sky catalog.
void collect_blocks(Bin &bin, int rank, MPI_Comm comm, std::size_t budget) {
    struct Row { std::uint64_t key; double weight; };
    int ranks=1;
    MPI_Comm_size(comm,&ranks);
    if (ranks==1) return;
    const std::size_t chunk=std::max<std::size_t>(1,budget/(sizeof(Row)*ranks));
    auto it=bin.blocks.begin();
    std::uint64_t rounds=rank?(bin.blocks.size()+chunk-1)/chunk:0;
    MPI_Allreduce(MPI_IN_PLACE,&rounds,1,MPI_UINT64_T,MPI_MAX,comm);
    for (std::uint64_t i=0;i<rounds;++i) {
        std::vector<std::vector<Row>> send(ranks);
        if (rank) {
            for (;it!=bin.blocks.end() && send[0].size()<chunk;++it)
                send[0].push_back({it->first,it->second});
        }
        for (const auto &row:bcg::exchange_rows(send,comm)) bin.blocks[row.key]+=row.weight;
    }
    if (rank) bin.blocks.clear();
}
// Cumulative fraction of initially covered pair response, per radial bin.
constexpr double max_missing_z_fraction = 1e-5;

SupportLoss project(const Table &l, const Table &s, const Balance &left, const Balance &right,
                    const Bin &bin, PhotozBin &out) {
    out.scales.fill(1);
    SupportLoss loss;
    if (bin.stats[3]<=0) return loss;
    const auto ns=s.labels[0].size();
    std::vector<Tail> true_z(ns), observed(ns);
    for (bool truth:{false,true}) {
        std::vector<std::vector<std::pair<double,double>>> lists(ns);
        for (std::size_t i=0;i<s.spec.size();++i) {
            const auto &v=s.spec[i];
            if (right.weights[i]>0)
                lists[v.index.axis[0]].emplace_back(truth?v.cs:v.cp,right.weights[i]);
        }
        for (std::size_t j=0;j<ns;++j) (truth?true_z:observed)[j].build(lists[j]);
    }
    // Within an observed z_l,z_s block compute the ratio of summed efficiencies.
    // Combine the blocks with the measured Q*beta fractions, including all cuts.
    Vector denominator(bin.joint.size());
    for (std::size_t i=0;i<l.spec.size();++i) {
        if (!left.weights[i]) continue;
        const auto &v=l.spec[i];
        const auto start=v.index.axis[0]*ns;
        for (std::size_t j=0;j<ns;++j)
            if (bin.joint[start+j]>0)
                denominator[start+j]+=left.weights[i]*observed[j].response(v.zp,v.cp);
    }
    // Raking can remove the last spectrum from an occupied redshift block.
    // Count these blocks together, without imputing a response for any of them.
    for (double d:denominator)
        if (!std::isfinite(d) || d<0)
            throw std::runtime_error("Invalid observed photo-z efficiency");
    Vector retained(bin.joint.size());
    for (const auto &[key,a]:bin.blocks) {
        const auto il=key/s.cells.size(), is=key%s.cells.size();
        const auto k=l.cells[il].axis[0]*ns+s.cells[is].axis[0];
        const bool ok_l=left.supported[il], ok_s=right.supported[is];
        if (!ok_l) loss.lens+=a;
        if (!ok_s) loss.source+=a;
        if (denominator[k]==0) loss.redshift+=a;
        else if (!ok_l || !ok_s) loss.attributes+=a;
        else retained[k]+=a;
    }
    const double supported=total(retained);
    if (loss.redshift>max_missing_z_fraction*bin.stats[3] || supported<=0) return loss;
    for (std::size_t k=0;k<denominator.size();++k)
        if (denominator[k]>0) denominator[k]=(retained[k]/supported)/denominator[k];
    constexpr int mid=photoz_nodes/2;
    std::array<double,photoz_nodes> log_sum{};
    for (std::size_t i=0;i<l.spec.size();++i) {
        if (!left.weights[i]) continue;
        const auto &v=l.spec[i];
        const auto start=v.index.axis[0]*ns;
        double w=0;
        for (std::size_t j=0;j<ns;++j)
            if (denominator[start+j]>0) w+=denominator[start+j]*true_z[j].response(v.zs,v.cs);
        w*=left.weights[i];
        const double shift=std::log(v.cs/v.cp);
        // Narrow core and wider tails. Use a weighted centroid, never clip the actual radius.
        const int node=mid+int(std::round(std::clamp(std::asinh(shift/.06)*5.,-double(mid),double(mid))));
        out.weights[node]+=w;
        log_sum[node]+=shift*w;
    }
    for (int j=0;j<photoz_nodes;++j)
        if (out.weights[j]>0) out.scales[j]=std::exp(log_sum[j]/out.weights[j]);
    return loss;
}

void publish(const std::string &path,const std::string &text) {
    bcg::archive::publish(path,[&](const auto &temp) {
        std::ofstream out(temp);
        out.exceptions(std::ios::badbit|std::ios::failbit);
        out<<text;
        out.close();
    });
}
} // namespace

struct PhotozCollector::State {
    const Config &config;
    Table lenses, sources;
    std::vector<PhotozIndex> indices;
    std::vector<Bin> bins;
    State(const Config &c, MPI_Comm comm)
        :config(c),lenses(c,true,comm),sources(c,false,comm),bins(c.n_r_bins) {
        const auto joint_size=lenses.labels[0].size()*sources.labels[0].size();
        std::size_t per_bin=joint_size+6;
        for (int i=0;i<3;++i) per_bin+=lenses.labels[i].size()+sources.labels[i].size();
        if (per_bin*bins.size()*sizeof(double)>c.memory_bytes()/4)
            throw std::runtime_error("Photo-z histogram grid exceeds one quarter of run.memory-mb");
        for (auto &bin:bins) {
            bin.lens=lenses.parent;
            bin.source=sources.parent;
            bin.joint.resize(joint_size);
        }
    }
};
PhotozCollector::~PhotozCollector() = default;

PhotozCollector::PhotozCollector(const Config &cfg,const std::vector<bcg::Lens> &lenses,MPI_Comm comm)
    :state_(std::make_unique<State>(cfg,comm)) {
    auto &t=state_->lenses;
    int rank=0;
    MPI_Comm_rank(comm,&rank);
    for (const auto &l:lenses) {
        PhotozIndex idx;
        idx=t.lookup(features(true,l.z,l.log_mh,l.richness,0));
        idx.covered &= t.eligible(l.z,l.log_mh);
        if (!rank && idx.covered) { add(t.parent,idx,1.); ++t.counts[idx.slot]; }
        state_->indices.push_back(idx);
    }
}

PhotozIndex PhotozCollector::source(const bcg::Source &s) {
    auto &t=state_->sources;
    if (s.zp<=0 || s.zp_err<0) return {};
    auto idx=t.lookup(features(false,s.zp,s.mag_i,s.color,s.zp_err));
    idx.covered &= t.eligible(s.zp,s.mag_i,s.zp_err);
    if (idx.covered) { add(t.parent,idx,1.); ++t.counts[idx.slot]; }
    return idx;
}
void PhotozCollector::pair(int bin, int lens, const PhotozIndex &s, double response) {
    const auto &l=state_->indices[lens];
    auto &b=state_->bins[bin];
    const double a=std::abs(response);
    b.stats[0]+=a;
    if (l.covered) b.stats[1]+=a;
    else if (a>0) b.missing_lens[l.cell]+=a;
    if (s.covered) b.stats[2]+=a;
    else if (a>0) b.missing_source[s.cell]+=a;
    if (response<0) b.stats[4]+=a;
    ++b.stats[5];
    if (!s.covered || !l.covered || !a) return;
    b.stats[3]+=a;
    add(b.lens,l,a);
    add(b.source,s,a);
    b.joint[l.axis[0]*state_->sources.labels[0].size()+s.axis[0]]+=a;
    b.blocks[l.slot*state_->sources.cells.size()+s.slot]+=a;
}
bool PhotozBin::passes(const PhotozConfig &c) const {
    return coverage>=c.min_coverage && lens_neff+1e-8>=c.min_lens && source_neff+1e-8>=c.min_source &&
           std::accumulate(weights.begin(),weights.end(),0.)>0;
}

PhotozResult PhotozCollector::finish(MPI_Comm comm) {
    auto &p=*state_;
    auto &l=p.lenses;
    auto &s=p.sources;
    const auto &cfg=p.config.photoz;
    int rank=0;
    MPI_Comm_rank(comm,&rank);
    for (auto *t:{&l,&s}) {
        reduce(t->counts,rank,comm);
        for (auto &v:t->parent) reduce(v,rank,comm);
    }
    for (auto &b:p.bins) {
        reduce(b.stats,rank,comm);
        reduce(b.joint,rank,comm);
        collect_blocks(b,rank,comm,p.config.memory_bytes()/16);
        for (auto *missing:{&b.missing_lens,&b.missing_source}) {
            struct Gap { Cell cell; double weight; };
            std::vector<Gap> local;
            for (const auto &[cell,w]:*missing) local.push_back({cell,w});
            missing->clear();
            const auto all=bcg::allgather_rows(local,comm);
            if (!rank) for (const auto &gap:all) (*missing)[gap.cell]+=gap.weight;
        }
        for (auto *side:{&b.lens,&b.source})
            for (auto &v:*side) reduce(v,rank,comm);
    }
    PhotozResult result;
    if (rank) return result;
    if (cfg.save_support) {
        bcg::archive::publish(cfg.support_path,[&](const auto &temp) {
            std::ofstream file(temp);
            file.exceptions(std::ios::badbit|std::ios::failbit);
            file<<std::setprecision(17)<<"# cell: side slot z a b error parent_count\n"
                  "# pair: bin lens_slot source_slot absolute_response\n";
            for (const auto *t:{&l,&s}) for (const auto &idx:t->cells) {
                file<<(t->lens?"lens ":"source ")<<idx.slot;
                for (int code:idx.cell) file<<' '<<code;
                file<<' '<<t->counts[idx.slot]<<'\n';
            }
            for (std::size_t i=0;i<p.bins.size();++i)
                for (auto [key,w]:p.bins[i].blocks)
                    file<<i+1<<' '<<key/s.cells.size()<<' '<<key%s.cells.size()<<' '<<w<<'\n';
            file.close();
        });
    }
    result.verified=cfg.selection=="verified";
    std::ostringstream qc,hist,kernel;
    for (auto *file:{&qc,&hist,&kernel}) *file<<std::setprecision(17);
    qc<<"# photoz_v3 selection="<<cfg.selection<<" passes="<<cfg.passes
      <<" max_missing_z_fraction="<<max_missing_z_fraction
      <<" min_coverage="<<cfg.min_coverage<<" min_neff_lens="<<cfg.min_lens<<" min_neff_source="<<cfg.min_source
      <<" lens_spec="<<l.spec.size()<<" source_spec="<<s.spec.size()
      <<" duplicates_lens="<<l.duplicates<<" duplicates_source="<<s.duplicates<<"\n"
      <<"# bin r_min r_max pairs coverage_lens coverage_source coverage neff_lens neff_source "
        "active_lens active_source max_weight_lens max_weight_source residual_lens residual_source "
        "negative_response_fraction D status p95_lens p99_lens p95_source p99_source "
        "coverage_before_projection missing_z_fraction coverage_initial lost_attributes "
        "lost_lens lost_source total_response\n";
    hist<<"# bin side axis key1 key2 target unweighted_or_base raked\n";
    kernel<<"# bin chi_true_over_observed weight\n";
    auto parent = [&](const Table &t) {
        Vector w;
        for (auto &row:t.spec) w.push_back(row.base);
        return rake(t,t.parent,std::move(w),cfg.passes,0,hist).weights;
    };
    auto lw=parent(l),sw=parent(s);
    const auto edges=radial_edges(p.config);
    for (std::size_t i=0;i<p.bins.size();++i) {
        auto &b=p.bins[i];
        auto &v=result.bins.emplace_back();
        const auto &stats=b.stats;
        if (!std::isfinite(stats[0])) throw std::runtime_error("Invalid photo-z response");
        auto frac=[&](int k) {return stats[0]>0?stats[k]/stats[0]:0.;};
        auto x=rake(l,b.lens,lw,cfg.passes,i+1,hist);
        auto y=rake(s,b.source,sw,cfg.passes,i+1,hist);
        v.lens_neff=x.neff;
        v.source_neff=y.neff;
        const auto loss=project(l,s,x,y,b,v);
        auto share=[&](double a) {return stats[0]>0?a/stats[0]:0.;};
        const double missing_z=stats[3]>0?std::min(1.,loss.redshift/stats[3]):0.;
        const double before=std::max(0.,frac(3)-share(loss.attributes));
        v.coverage=std::max(0.,before-share(loss.redshift));
        double d=0;
        for (int k=0;k<photoz_nodes;++k) {
            if (v.weights[k]>0) kernel<<i+1<<' '<<v.scales[k]<<' '<<v.weights[k]<<'\n';
            d+=v.weights[k];
        }
        if (!std::isfinite(d)) throw std::runtime_error("Non-finite photo-z kernel");
        const auto status=!v.passes(cfg)?"insufficient":!result.verified?"selection_risk":"ready";
        qc<<i+1<<' '<<edges[i]<<' '<<edges[i+1]<<' '<<stats[5]<<' '<<frac(1)<<' '<<frac(2)<<' '
          <<v.coverage<<' '<<v.lens_neff<<' '<<v.source_neff<<' '<<x.active<<' '<<y.active<<' '
          <<x.max_weight<<' '<<y.max_weight<<' '<<x.residual<<' '<<y.residual<<' '<<frac(4)<<' '<<d<<' '<<status
          <<' '<<x.p95<<' '<<x.p99<<' '<<y.p95<<' '<<y.p99<<' '<<before<<' '<<missing_z
          <<' '<<frac(3)<<' '<<share(loss.attributes)<<' '<<share(loss.lens)<<' '<<share(loss.source)
          <<' '<<stats[0]<<'\n';
        for (auto *missing:{&b.missing_lens,&b.missing_source}) {
            if (missing->empty()) continue;
            const auto &[cell,value]=*std::max_element(missing->begin(),missing->end(),
                [](const auto &a,const auto &b) {return a.second<b.second;});
            qc<<"# largest_gap "<<i+1<<' '<<(missing==&b.missing_lens?"lens":"source");
            for (int code:cell) qc<<' '<<code;
            qc<<' '<<value/stats[0]<<'\n';
        }
    }
    publish(cfg.weights_path,hist.str());
    publish(cfg.kernel_path,kernel.str());
    publish(cfg.coverage_path,qc.str());
    std::cout<<"Photo-z calibration ("<<cfg.mode<<", selection="<<cfg.selection<<"): "<<cfg.coverage_path<<std::endl;
    return result;
}
} // namespace bcg_esd
