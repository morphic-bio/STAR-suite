// PIP-seq guide counter. Cell barcodes come from the barcode read (R1) through
// the decoder of the PIP RNA mode (PipSeq.cpp), so cell IDs equal that mode's.
// Guides come from R2: a target ("hook") sequence, or the read start, and a
// displacement to the spacer, as in the published direct-capture reference
// format. Counts are reads per cell and guide; BI bins are reported beside them.
// The public CLI is scripts/count_pipseq_guides.py, which normalizes the panel.
#include "PipSeq.h"
#include <zlib.h>
#include <array>
#include <climits>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
using std::string;
using std::runtime_error;

// Four-line FASTQ. gzopen accepts both plain and gzip-compressed files.
class Fastq {
    gzFile file;
    string path, plus;
    bool line(string& value) {
        char buf[4096];
        value.clear();
        while (gzgets(file, buf, sizeof(buf))) {
            value += buf;
            if (value.back() == '\n') {
                value.pop_back();
                if (!value.empty() && value.back() == '\r') value.pop_back();
                return true;
            }
        }
        int error;
        const char* message = gzerror(file, &error);
        if (error != Z_OK && error != Z_STREAM_END)
            throw runtime_error(path + ": " + message);
        return !value.empty();
    }
public:
    string id, seq, qual;
    explicit Fastq(const string& p) : file(gzopen(p.c_str(), "rb")), path(p) {
        if (!file) throw runtime_error("cannot open " + p);
        gzbuffer(file, 1 << 20);
    }
    ~Fastq() { gzclose(file); }
    bool next() {
        if (!line(id)) return false;
        if (id.empty() || id[0] != '@' || !line(seq) || !line(plus) || plus.empty() ||
            plus[0] != '+' || !line(qual) || qual.size() != seq.size())
            throw runtime_error("invalid FASTQ record in " + path + " " + id);
        auto end = id.find_first_of(" \t");
        if (end != string::npos) id.resize(end);
        return true;
    }
};

bool paired(const string& a, const string& b) {
    return a == b || (a.size() == b.size() && a.size() >= 3 &&
        a.compare(a.size()-2, 2, "/1") == 0 && b.compare(b.size()-2, 2, "/2") == 0 &&
        a.compare(0, a.size()-2, b, 0, b.size()-2) == 0);
}

// Mismatches between read[pos, pos+motif) and motif, counted up to limit+1.
unsigned mismatches(const string& read, size_t pos, const string& motif, unsigned limit) {
    unsigned n = 0;
    for (size_t i = 0; i < motif.size(); ++i)
        if (read[pos+i] != motif[i] && ++n > limit) break;
    return n;
}

enum Outcome { NoTarget, NoGuide, Ambiguous, Assigned };

// Guides that share a target and a displacement. A spacer matches a guide
// exactly or, failing that, the one guide one substitution away (N counts as
// a substitution); a sequence one substitution from two guides matches none.
struct Group {
    string target; // empty: the read start ("5p")
    long position = 0;
    size_t length = 0;
    std::unordered_map<string, int> exact, neighbors;
    void add(const string& spacer, int guide) {
        if (!exact.emplace(spacer, guide).second) throw runtime_error("duplicate spacer in one target group");
        string variant = spacer;
        for (size_t j = 0; j < variant.size(); ++j) {
            for (char base : string("ACGTN")) {
                if (base == spacer[j]) continue;
                variant[j] = base;
                auto entry = neighbors.emplace(variant, guide);
                if (!entry.second && entry.first->second != guide) entry.first->second = -1;
            }
            variant[j] = spacer[j];
        }
    }
};

class Panel {
    std::vector<Group> groups;
public:
    std::vector<string> ids;
    // Normalized by the CLI: a count, then one "id target position spacer"
    // row per guide; target "5p" means the read start.
    explicit Panel(const string& path) {
        std::ifstream in(path);
        size_t count;
        if (!(in >> count) || !count) throw runtime_error("invalid guide panel");
        std::map<std::pair<string, long>, size_t> index;
        for (size_t i = 0; i < count; ++i) {
            string id, target, spacer;
            long position;
            if (!(in >> id >> target >> position >> spacer) || spacer.empty() ||
                spacer.find_first_not_of("ACGT") != string::npos)
                throw runtime_error("invalid guide row");
            if (target == "5p") target.clear();
            else if (target.empty() || target.find_first_not_of("ACGT") != string::npos)
                throw runtime_error("invalid target for " + id);
            auto key = std::make_pair(target, position);
            auto found = index.find(key);
            if (found == index.end()) {
                found = index.emplace(key, groups.size()).first;
                groups.emplace_back();
                groups.back().target = target;
                groups.back().position = position;
                groups.back().length = spacer.size();
            }
            Group& group = groups[found->second];
            if (spacer.size() != group.length) throw runtime_error("spacers of one target group differ in length");
            group.add(spacer, static_cast<int>(i));
            ids.push_back(id);
        }
    }
    // Every placement of every group's target with at most one substitution
    // is a candidate; the guide with the fewest target plus spacer
    // substitutions wins, and a tie between different guides assigns none.
    std::pair<Outcome, int> assign(const string& read) const {
        unsigned best = UINT_MAX;
        int guide = -1;
        bool tie = false, targetFound = false, ambiguousSpacer = false;
        for (const Group& g : groups) {
            auto consider = [&](long start, unsigned targetMismatches) {
                targetFound = true;
                const long s = start + g.position;
                if (s < 0 || static_cast<size_t>(s) + g.length > read.size()) return;
                const string spacer = read.substr(static_cast<size_t>(s), g.length);
                int found;
                unsigned d = 0;
                auto e = g.exact.find(spacer);
                if (e != g.exact.end()) found = e->second;
                else {
                    auto n = g.neighbors.find(spacer);
                    if (n == g.neighbors.end()) return;
                    if (n->second < 0) { ambiguousSpacer = true; return; }
                    found = n->second;
                    d = 1;
                }
                const unsigned score = targetMismatches + d;
                if (score < best) { best = score; guide = found; tie = false; }
                else if (score == best && found != guide) tie = true;
            };
            if (g.target.empty()) consider(0, 0);
            else for (size_t p = 0; p + g.target.size() <= read.size(); ++p) {
                const unsigned d = mismatches(read, p, g.target, 1);
                if (d <= 1) consider(static_cast<long>(p), d);
            }
        }
        if (guide >= 0 && !tie) return {Assigned, guide};
        if (guide >= 0 || ambiguousSpacer) return {Ambiguous, -1};
        return {targetFound ? NoGuide : NoTarget, -1};
    }
};

uint64_t packCell(const string& s) {
    uint64_t v = 0;
    for (char c : s) {
        const auto b = string("ACGT").find(c);
        if (b == string::npos) throw runtime_error("invalid base in cell barcode " + s);
        v = (v << 2) | b;
    }
    return v;
}

struct Count {
    uint64_t reads = 0, exact = 0, bins = 0; // bins: bit per BI value seen
};

const char* outcomeNames[] = {"target_not_found", "target_without_guide", "guide_ambiguous", "guide_assigned"};

int run(int argc, char** argv) {
    string panelPath, metricsPath, cellsPath, multiMatch = "reject";
    std::vector<string> tiers, reads;
    size_t offset = 0;
    bool guideOnly = false;
    for (int i = 1; i < argc; ++i) {
        const string a = argv[i];
        auto value = [&]() -> string {
            if (i + 1 >= argc) throw runtime_error(a + " needs a value");
            return argv[++i];
        };
        if (a == "--panel") panelPath = value();
        else if (a == "--metrics") metricsPath = value();
        else if (a == "--cells") cellsPath = value();
        else if (a == "--multi-match") multiMatch = value();
        else if (a == "--barcode-offset") offset = std::stoul(value());
        else if (a == "--guide-reads-only") guideOnly = true;
        else if (a == "--tiers") { for (int t = 0; t < 4; ++t) tiers.push_back(value()); }
        else if (a == "--reads") { while (i + 1 < argc) reads.push_back(argv[++i]); }
        else throw runtime_error("unknown argument " + a + "; use scripts/count_pipseq_guides.py --help");
    }
    if (panelPath.empty() || metricsPath.empty() || reads.empty())
        throw runtime_error("use scripts/count_pipseq_guides.py --help");
    if (multiMatch != "reject" && multiMatch != "first-listed") throw runtime_error("invalid multi-match policy");
    if (!guideOnly && (tiers.size() != 4 || reads.size() % 2))
        throw runtime_error("paired mode needs four tier lists and R1 R2 pairs");
    Panel panel(panelPath);

    std::array<uint64_t, 4> outcomes{};
    std::map<string, uint64_t> metrics;
    if (guideOnly) {
        std::vector<uint64_t> totals(panel.ids.size(), 0);
        uint64_t n = 0;
        for (const auto& path : reads) {
            Fastq r2(path);
            while (r2.next()) {
                ++n;
                auto hit = panel.assign(r2.seq);
                ++outcomes[hit.first];
                if (hit.first == Assigned) ++totals[hit.second];
            }
        }
        std::cout << "guide\treads\n";
        for (size_t g = 0; g < totals.size(); ++g) std::cout << panel.ids[g] << '\t' << totals[g] << '\n';
        metrics["reads"] = n;
    } else {
        pipseq::Decoder decoder(tiers, multiMatch == "first-listed" ? pipseq::MultiMatch::FirstListed
                                                                    : pipseq::MultiMatch::Reject);
        std::set<uint64_t> cells;
        const bool restrict = !cellsPath.empty();
        if (restrict) {
            std::ifstream in(cellsPath);
            if (!in) throw runtime_error("cannot open cell list");
            string cell;
            while (in >> cell) {
                if (cell.size() != 28) throw runtime_error("expected 28-base PIP cell barcode: " + cell);
                cells.insert(packCell(cell));
            }
            if (!in.eof()) throw runtime_error("cannot read cell list");
        }
        std::map<std::pair<uint64_t, uint32_t>, Count> counts;
        uint64_t pairs = 0, exact = 0, corrected = 0, invalid = 0, nonmatch = 0, phaseTie = 0, ambiguous = 0,
                 binInvalid = 0, outside = 0;
        for (size_t i = 0; i < reads.size(); i += 2) {
            Fastq r1(reads[i]), r2(reads[i+1]);
            while (r1.next()) {
                if (!r2.next() || !paired(r1.id, r2.id))
                    throw runtime_error("FASTQ mate mismatch at " + r1.id);
                ++pairs;
                const auto decoded = decoder.decode(offset < r1.seq.size() ? r1.seq.substr(offset) : string());
                switch (decoded.status) {
                    case pipseq::DecodeStatus::Accepted: ++(decoded.mismatches ? corrected : exact); break;
                    case pipseq::DecodeStatus::InvalidBarcode: ++invalid; continue;
                    case pipseq::DecodeStatus::NoMatch: ++nonmatch; continue;
                    case pipseq::DecodeStatus::PhaseTie: ++phaseTie; continue;
                    case pipseq::DecodeStatus::Ambiguous: ++ambiguous; continue;
                }
                if (decoded.bin < 0) ++binInvalid;
                auto hit = panel.assign(r2.seq);
                ++outcomes[hit.first];
                if (hit.first != Assigned) continue;
                if (restrict && !cells.count(decoded.cell)) { ++outside; continue; }
                Count& c = counts[{decoded.cell, static_cast<uint32_t>(hit.second)}];
                ++c.reads;
                if (!decoded.mismatches) ++c.exact;
                if (decoded.bin >= 0) c.bins |= uint64_t(1) << decoded.bin;
            }
            if (r2.next()) throw runtime_error("extra R2 records in " + reads[i+1]);
        }
        std::cout << "barcode\tguide\treads\texact_barcode_reads\tbi_bins\n";
        for (const auto& entry : counts)
            std::cout << pipseq::Decoder::cellSequence(entry.first.first) << '\t' << panel.ids[entry.first.second]
                      << '\t' << entry.second.reads << '\t' << entry.second.exact << '\t'
                      << __builtin_popcountll(entry.second.bins) << '\n';
        metrics["pairs"] = pairs;
        metrics["barcode_exact"] = exact;
        metrics["barcode_corrected"] = corrected;
        metrics["barcode_invalid"] = invalid;
        metrics["barcode_nonmatch"] = nonmatch;
        metrics["barcode_phase_tie"] = phaseTie;
        metrics["barcode_ambiguous"] = ambiguous;
        metrics["bi_invalid_with_valid_barcode"] = binInvalid;
        if (restrict) {
            metrics["listed_cells"] = cells.size();
            metrics["assigned_outside_listed_cells"] = outside;
        }
        metrics["cell_guide_pairs"] = counts.size();
    }
    std::cout.flush();
    if (!std::cout) throw runtime_error("could not write count table");
    for (int k = 0; k < 4; ++k) metrics[outcomeNames[k]] = outcomes[k];
    std::ofstream out(metricsPath);
    out << "metric\tvalue\n";
    // Fixed order: inputs, barcode outcomes, guide outcomes, then the rest.
    const char* order[] = {"reads", "pairs", "barcode_exact", "barcode_corrected", "barcode_invalid",
                           "barcode_nonmatch", "barcode_phase_tie", "barcode_ambiguous",
                           "bi_invalid_with_valid_barcode", "target_not_found", "target_without_guide",
                           "guide_ambiguous", "guide_assigned", "listed_cells", "assigned_outside_listed_cells",
                           "cell_guide_pairs"};
    for (const char* key : order) {
        auto m = metrics.find(key);
        if (m != metrics.end()) out << key << '\t' << m->second << '\n';
    }
    out.close();
    if (!out) throw runtime_error("could not write metrics");
    return 0;
}
} // namespace

int main(int argc, char** argv) {
    try { return run(argc, argv); }
    catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
