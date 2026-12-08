#include "SplitSeq.h"
#include <zlib.h>
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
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

int distance(const string& read, size_t pos, const string& motif) {
    if (pos > read.size() || read.size() - pos < motif.size()) return 2;
    int mismatches = 0;
    for (size_t i = 0; i < motif.size(); ++i)
        if (read[pos+i] != motif[i] && ++mismatches > 1) break;
    return mismatches;
}

enum class Source { None, Anchor, Immediate, Overlap, Fixed };
struct Assignment { int guide = -1; Source source = Source::None; };
struct Guide {
    string name, spacer, scaffold;
    std::vector<std::pair<int, unsigned>> overlaps;
};

class Panel {
    string anchor;
    std::unordered_map<string, int> exact, neighbors;
    struct SpacerMatch { int guide = -1; unsigned mismatches = 2; };
    SpacerMatch matchAt(const string& read, size_t p) const {
        if (p > read.size() || read.size() - p < 20) return {};
        auto spacer = read.substr(p, 20);
        auto e = exact.find(spacer);
        if (e != exact.end()) return {e->second, 0};
        auto n = neighbors.find(spacer);
        if (n != neighbors.end()) return {n->second, 1};
        return {};
    }
    int guideAt(const string& read, size_t p) const { return matchAt(read, p).guide; }
    int fixedGuide(const string& read, size_t center, size_t tolerance) const {
        auto best = matchAt(read, center);
        if (!tolerance || !best.mismatches || read.size() < 20) return best.guide;
        const size_t first = center > tolerance ? center - tolerance : 0;
        const size_t lastStart = read.size() - 20;
        const size_t last = center < lastStart ? center + std::min(tolerance, lastStart - center) : lastStart;
        size_t bestShift = 0;
        for (size_t pos = first; pos <= last; ++pos) {
            if (pos == center) continue;
            const auto match = matchAt(read, pos);
            if (match.mismatches == 2) continue;
            const size_t shift = pos < center ? center - pos : pos - center;
            if (match.mismatches < best.mismatches ||
                (match.mismatches == best.mismatches && shift < bestShift)) {
                best = match;
                bestShift = shift;
            } else if (match.mismatches == best.mismatches && shift == bestShift && match.guide != best.guide) {
                best.guide = -1;
            }
        }
        return best.guide;
    }
public:
    std::vector<Guide> guides;
    // Config is normalized and validated by the public CLI.
    explicit Panel(const string& path) {
        std::ifstream in(path);
        size_t count;
        if (!(in >> anchor >> count) || !count) throw runtime_error("invalid guide panel");
        for (size_t i = 0; i < count; ++i) {
            Guide g;
            if (!(in >> g.name >> g.spacer >> g.scaffold) || g.spacer.size() != 20)
                throw runtime_error("invalid guide row");
            exact.emplace(g.spacer, i);
            string variant = g.spacer;
            for (size_t j = 0; j < variant.size(); ++j) {
                for (char base : string("ACGTN")) {
                    if (base == g.spacer[j]) continue;
                    variant[j] = base;
                    auto entry = neighbors.emplace(variant, i);
                    if (!entry.second) entry.first->second = -1;
                }
                variant[j] = g.spacer[j];
            }
            guides.push_back(std::move(g));
        }
        size_t first, second;
        unsigned shift;
        while (in >> first >> second >> shift) guides.at(first).overlaps.emplace_back(second, shift);
    }
    Assignment assign(const string& read, size_t center, bool fixedPosition, size_t tolerance) const {
        if (fixedPosition) {
            int guide = fixedGuide(read, center, tolerance);
            return {guide, guide >= 0 ? Source::Fixed : Source::None};
        }
        // First exact upstream anchor takes precedence, as in the evaluated rule.
        auto hit = read.find(anchor);
        size_t start = hit == string::npos ? string::npos : hit + anchor.size();
        int g = -1;
        if (start >= 20 && start <= 110) {
            g = guideAt(read, start);
        } else {
            for (size_t p = 20; p <= 110 && p + 20 <= read.size(); ++p) {
                if (distance(read, p - anchor.size(), anchor) != 1) continue;
                int candidate = guideAt(read, p);
                if (candidate < 0) continue;
                if (g >= 0 && g != candidate) { g = -1; break; }
                g = candidate;
            }
        }
        if (g >= 0) return {g, Source::Anchor};

        // Choose the nearest unambiguous spacer first, then corroborate that placement.
        size_t pos = center;
        g = guideAt(read, pos);
        if (g < 0) {
            int left = guideAt(read, center - 1), right = guideAt(read, center + 1);
            if (left >= 0 && right >= 0 && left != right) return {};
            g = left >= 0 ? left : right;
            pos = left >= 0 ? center - 1 : center + 1;
        }
        if (g < 0) return {};
        if (distance(read, pos + 20, guides[g].scaffold) <= 1) return {g, Source::Immediate};
        for (auto overlap : guides[g].overlaps) {
            const Guide& partner = guides[overlap.first];
            size_t next = pos + overlap.second;
            if (distance(read, next, partner.spacer) <= 1 &&
                distance(read, next + 20, partner.scaffold) <= 1) return {g, Source::Overlap};
        }
        return {};
    }
};

struct Counts {
    std::unordered_map<unsigned, uint64_t> families;
    uint64_t exact = 0;
};

// Pair each two-read UMI with at most one single-read neighbor. Sorting the
// parents and choosing the smallest available child makes collisions reproducible.
size_t mergeTwoPlusOne(Counts& counts) {
    auto& families = counts.families;
    std::vector<unsigned> parents;
    for (const auto& family : families)
        if (family.second == 2) parents.push_back(family.first);
    std::sort(parents.begin(), parents.end());
    size_t merged = 0;
    for (unsigned parent : parents) {
        auto best = families.end();
        for (unsigned shift = 0; shift < 20; shift += 2) {
            for (unsigned delta = 1; delta <= 3; ++delta) {
                auto neighbor = families.find(parent ^ (delta << shift));
                if (neighbor != families.end() && neighbor->second == 1 &&
                    (best == families.end() || neighbor->first < best->first))
                    best = neighbor;
            }
        }
        if (best != families.end()) {
            families.erase(best);
            ++families.at(parent);
            ++merged;
        }
    }
    return merged;
}

// Directional merge, as in UMI-tools. UMIs are visited from most to fewest
// reads, ties by ascending 2-bit code. Each UMI not yet merged starts a family.
// A one-substitution neighbor of a family member joins it when twice the
// neighbor's reads minus one is at most the member's reads; the neighbor's own
// neighbors are then tested the same way. Returns the number of UMIs absorbed.
size_t mergeDirectional(Counts& counts) {
    std::vector<std::pair<unsigned, uint64_t>> umis(counts.families.begin(), counts.families.end());
    std::sort(umis.begin(), umis.end(), [](const auto& a, const auto& b) {
        return a.second != b.second ? a.second > b.second : a.first < b.first;
    });
    std::unordered_map<unsigned, size_t> index;
    for (size_t i = 0; i < umis.size(); ++i) index.emplace(umis[i].first, i);
    std::vector<char> merged(umis.size(), 0);
    std::vector<size_t> pending;
    std::unordered_map<unsigned, uint64_t> families;
    size_t absorbed = 0;
    for (size_t root = 0; root < umis.size(); ++root) {
        if (merged[root]) continue;
        merged[root] = 1;
        uint64_t reads = umis[root].second;
        pending.assign(1, root);
        while (!pending.empty()) {
            const size_t member = pending.back();
            pending.pop_back();
            for (unsigned shift = 0; shift < 20; shift += 2) {
                for (unsigned delta = 1; delta <= 3; ++delta) {
                    auto neighbor = index.find(umis[member].first ^ (delta << shift));
                    if (neighbor == index.end()) continue;
                    const size_t j = neighbor->second;
                    if (merged[j] || 2 * umis[j].second - 1 > umis[member].second) continue;
                    merged[j] = 1;
                    reads += umis[j].second;
                    ++absorbed;
                    pending.push_back(j);
                }
            }
        }
        families.emplace(umis[root].first, reads);
    }
    counts.families.swap(families);
    return absorbed;
}

enum class UmiPolicy { Raw, TwoPlusOne, Directional };

int run(int argc, char** argv) {
    // Normalized panel, cells, offset, family floor, round lists and positions, optional thresholds, then mates.
    int firstMate = 11;
    unsigned minUmis = 4, familyPercent = 3, minExact = 3, exactPercent = 10;
    if (argc > 15 && string(argv[11]) == "--thresholds") {
        minUmis = std::stoul(argv[12]);
        familyPercent = std::stoul(argv[13]);
        minExact = std::stoul(argv[14]);
        exactPercent = std::stoul(argv[15]);
        firstMate = 16;
    }
    bool fixedPosition = false;
    UmiPolicy umiPolicy = UmiPolicy::Raw;
    if (argc >= firstMate + 3 && string(argv[firstMate]) == "--policies") {
        string position = argv[firstMate + 1], umi = argv[firstMate + 2];
        if ((position != "anchored" && position != "fixed") ||
            (umi != "raw" && umi != "merge-2-plus-1" && umi != "directional"))
            throw runtime_error("invalid guide position or UMI policy");
        fixedPosition = position == "fixed";
        if (umi == "merge-2-plus-1") umiPolicy = UmiPolicy::TwoPlusOne;
        if (umi == "directional") umiPolicy = UmiPolicy::Directional;
        firstMate += 3;
    }
    size_t tolerance = 0;
    if (argc >= firstMate + 2 && string(argv[firstMate]) == "--offset-tolerance") {
        if (!fixedPosition) throw runtime_error("offset tolerance requires fixed guide positions");
        tolerance = std::stoul(argv[firstMate + 1]);
        firstMate += 2;
    }
    if (argc < firstMate + 2 || (argc - firstMate) % 2)
        throw runtime_error("use scripts/count_splitseq_guides.py --help");
    Panel panel(argv[1]);
    std::set<string> selected;
    bool restrictCells = string(argv[2]) != "-";
    if (restrictCells) {
        std::ifstream in(argv[2]);
        if (!in) throw runtime_error("cannot open expression cell list");
        string cell;
        while (in >> cell) {
            if (cell.size() != 24 || cell.find_first_not_of("ACGT") != string::npos)
                throw runtime_error("expected canonical 24-base expression barcode: " + cell);
            selected.insert(cell);
        }
        if (!in.eof()) throw runtime_error("cannot read expression cell list");
    }
    const unsigned center = std::stoul(argv[3]), minReads = std::stoul(argv[4]);
    splitseq::Decoder decoder({argv[8],argv[9],argv[10]}, "0_10", {argv[5],argv[6],argv[7]}, splitseq::Policy::Edit2);
    splitseq::ExactCounts full, prefix;
    uint64_t priorReads = 0;
    for (int i = firstMate; i < argc; i += 2) {
        Fastq r2(argv[i+1]);
        while (r2.next()) {
            splitseq::countExact(decoder.decode(r2.seq), full,
                priorReads < splitseq::frequencyPrefixReads ? &prefix : nullptr);
            ++priorReads;
        }
    }

    std::map<string, std::map<int, Counts>> counts;
    std::array<uint64_t, 5> sources{};
    uint64_t pairs = 0;
    for (int i = firstMate; i < argc; i += 2) {
        Fastq r1(argv[i]), r2(argv[i+1]);
        while (r1.next()) {
            if (!r2.next() || !paired(r1.id,r2.id))
                throw runtime_error("FASTQ mate mismatch at " + r1.id);
            ++pairs;
            auto cell = decoder.decode(r2.seq);
            if (cell.status == splitseq::Status::Ambiguous) {
                string qualities;
                for (auto region : decoder.regions()) qualities.append(r2.qual, region.offset, region.length);
                decoder.resolveTie(cell, qualities, full, .95, &prefix);
            }
            if (cell.status != splitseq::Status::Accepted ||
                (restrictCells && !selected.count(cell.canonicalCell))) continue;
            const string& umi = cell.umi;
            if (umi.find_first_not_of("ACGT") != string::npos || umi.find_first_not_of(umi.front()) == string::npos) continue;
            auto match = panel.assign(r1.seq, center, fixedPosition, tolerance);
            ++sources[static_cast<size_t>(match.source)];
            if (match.guide < 0) continue;
            unsigned key = 0;
            for (char base : umi) key = (key << 2) | std::string_view("ACGT").find(base);
            auto& group = counts[cell.canonicalCell][match.guide];
            ++group.families[key];
            if (cell.totalDistance == 0) ++group.exact;
        }
        if (r2.next()) throw runtime_error("extra R2 records in " + string(argv[i+1]));
    }
    if (pairs != priorReads) throw runtime_error("R2 count changed between passes");
    std::cout << "barcode\tguide\treads\texact_barcode_reads\traw_umis\tqualifying_umis\tcalled\n";
    uint64_t mergedUmis = 0;
    for (auto& cell : counts) for (auto& entry : cell.second) {
        auto& group = entry.second;
        const size_t rawUmis = group.families.size();
        if (umiPolicy == UmiPolicy::TwoPlusOne) mergedUmis += mergeTwoPlusOne(group);
        if (umiPolicy == UmiPolicy::Directional) mergedUmis += mergeDirectional(group);
        uint64_t top = 0, total = 0, qualified = 0;
        for (const auto& family : group.families) {
            top = std::max(top, family.second);
            total += family.second;
        }
        for (const auto& family : group.families)
            if (family.second >= minReads && 100 * family.second >= familyPercent * top) ++qualified;
        bool called = qualified >= minUmis && group.exact >= minExact && 100 * group.exact >= exactPercent * total;
        std::cout << cell.first << '\t' << panel.guides[entry.first].name << '\t' << total << '\t' << group.exact
                  << '\t' << rawUmis << '\t' << qualified << '\t' << called << '\n';
    }
    std::cout.flush();
    if (!std::cout) throw runtime_error("could not write count table");
    std::cerr << "pairs\t" << pairs << "\nupstream_anchor\t" << sources[1] << "\nimmediate_scaffold\t" << sources[2]
              << "\noverlapping_spacer\t" << sources[3] << "\nunassigned_after_cell_and_umi_filters\t" << sources[0] << '\n';
    if (fixedPosition) std::cerr << "fixed_position\t" << sources[4] << '\n';
    if (umiPolicy == UmiPolicy::TwoPlusOne) std::cerr << "merged_two_plus_one\t" << mergedUmis << '\n';
    if (umiPolicy == UmiPolicy::Directional) std::cerr << "merged_directional\t" << mergedUmis << '\n';
    return 0;
}
} // namespace

int main(int argc, char** argv) {
    try { return run(argc,argv); }
    catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
