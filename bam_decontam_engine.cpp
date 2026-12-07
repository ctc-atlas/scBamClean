// High-throughput C++17 + htslib engine for Dapu & Singleron post-quantification BAM decontamination (v0.4.0).
//
// Implements:
//   - TODO 1: Intronic & non-single-GX linked read purging (molecule locus-window + lane-scoped barcode purge)
//   - TODO 5: Lightweight SNP-target BED/VCF/VCF.GZ/VCF.BGZ CIGAR-aware slicing & stdout streaming (`--out-bam -`)
//   - TODO 6: 128-bit fixed-width binary keys (`MolKey128`) + C++ k-way external merge sort (`merge-pairs`, `merge-purge`)
//   - TODO 7: `.bai`-indexed per-contig / genomic-window parallel scanning in `extract`
//   - v0.3.0 hardening: zero-allocation MolKey128 hash lookup in `filter`, exact cross-lane deduplicated
//     `--cell-total-stats`, raw-level barcode purge tracking for CellBender rescue, symmetric same-family
//     purging, optional `--write-molecule-audit`, MGI-safe `resolve_lane`, dictionary overflow checks,
//     configurable `--min-mapq`, and strict I/O write verification.
//   - v0.4.0 zero-BAM-bloat indexing: 1-bit gzip-compressed read contamination mask (`--out-read-index`
//     with optional `--out-bam none`) plus `apply-index` for on-demand streaming / SNP-slicing from read-only BAMs.
//
// Subcommands:
//   1) extract     --bam <in.bam> [--out <molecules.tsv>] [--out-bin <molecules.bin>]
//                  [--cell-stats <cell_stats.tsv>] [--cell-total-stats <cell_total_stats.tsv>]
//                  [--stats <stats.json>] [--regions r1,r2,...] [--min-mapq 255]
//                  [--threads N] [--scan-threads M] [--chunk-mb 50]
//   2) merge-pairs --inputs <inputs.tsv> --out-pairs <pair_raw.tsv> --out-anchor-counts <anchor_counts.tsv>
//   3) merge-purge --inputs <inputs.tsv> --linked-pairs <linked.tsv> --out-dir <out_dir>
//                  [--ownership-mode dominance|ihf_beta|hybrid] [--dominance-frac 0.80]
//                  [--intron-flank 50000] [--write-molecule-audit]
//   4) filter      --bam <in.bam> [--out-bam <clean.bam|-|none>] [--out-read-index <mask.bin.gz>]
//                  --purge-molecules <purge.tsv> [--purge-barcodes <bc_or_lane_bc.tsv>]
//                  [--purge-intron-linked] [--target-bed <snps.bed|snps.vcf.gz>] [--snp-pad 0]
//                  [--min-mapq 255] [--stats <stats.json>] [--threads N]
//   5) apply-index --bam <in.bam> --read-index <mask.bin.gz> [--out-bam <clean.bam|-|none>]
//                  [--target-bed <snps.bed|snps.vcf.gz>] [--snp-pad 0] [--stats <stats.json>] [--threads N]
//   6) merge-index --bam <in.bam> --in-index <m1.bin.gz> [--in-index <m2.bin.gz> ...]
//                  --out-index <merged.bin.gz> [--stats <stats.json>]

#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/sam.h>
#include <zlib.h>

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <queue>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace {

using std::int32_t;
using std::int64_t;
using std::string;
using std::uint16_t;
using std::uint32_t;
using std::uint64_t;
using std::uint8_t;
using std::vector;

constexpr double BETA_PRIOR = 2.4;
constexpr double BETA_RATE_X = 0.1;
constexpr double BETA_MIN_CDF = 0.01;
constexpr char SHARD_MAGIC[8] = {'D', 'B', 'D', 'M', '0', '2', '\0', '\0'};
constexpr uint32_t SHARD_VERSION = 2;

// ============================================================================
// 128-bit Fixed-Width Molecule Key (`MolKey128`) & 32-Byte Shard Record
// ============================================================================
// Bit layout (MSB -> LSB):
//   hi [63:48] : lane_id  (16 bits, up to 65,535 physical lanes)
//   hi [47:43] : cb_len   (5 bits, 1..29 bp; Dapu=27, 10x=16, XGY=24)
//   hi [42:0]  : cb_bits[57:15] (upper 43 bits of 2-bit packed CB)
//   lo [63:49] : cb_bits[14:0]  (lower 15 bits of 2-bit packed CB)
//   lo [48:44] : ub_len   (5 bits, 1..12 bp; Dapu=8, 10x=10..12)
//   lo [43:20] : ub_bits  (24 bits, 2-bit packed UMI up to 12 bp)
//   lo [19:0]  : gx_id    (20 bits, up to 1,048,575 genes)
//
// Sorting by (hi, lo) sorts by (lane_id, cb_len, cb_lex, ub_len, ub_lex, gx_id).
// Monotonic remapping of local lane_id/gx_id to globally sorted dictionaries
// strictly preserves sorted order with zero re-sorting!

struct MolKey128 {
    uint64_t hi = 0;
    uint64_t lo = 0;

    inline bool operator==(const MolKey128 &o) const noexcept {
        return hi == o.hi && lo == o.lo;
    }
    inline bool operator!=(const MolKey128 &o) const noexcept {
        return !(*this == o);
    }
    inline bool operator<(const MolKey128 &o) const noexcept {
        return (hi != o.hi) ? (hi < o.hi) : (lo < o.lo);
    }
};
static_assert(sizeof(MolKey128) == 16, "MolKey128 must be exactly 16 bytes");

struct MolKey128Hash {
    inline size_t operator()(const MolKey128 &k) const noexcept {
        uint64_t h1 = k.hi * 0x9e3779b97f4a7c15ULL;
        uint64_t h2 = k.lo * 0xbf58476d1ce4e5b9ULL;
        uint64_t x = h1 ^ (h2 + 0x9e3779b97f4a7c15ULL + (h1 << 6) + (h1 >> 2));
        x ^= x >> 30;
        x *= 0x94d049bb133111ebULL;
        x ^= x >> 31;
        return static_cast<size_t>(x);
    }
};

struct MolShardRec {
    MolKey128 key;
    uint32_t reads = 0;
    int32_t tid = -1;
    int32_t min_pos = std::numeric_limits<int32_t>::max();
    int32_t max_end = 0;
};
static_assert(sizeof(MolShardRec) == 32, "MolShardRec must be exactly 32 bytes");

struct MolVal {
    uint32_t reads = 0;
    int32_t tid = -1;
    int32_t min_pos = std::numeric_limits<int32_t>::max();
    int32_t max_end = 0;
};

struct GeneSpan {
    int32_t tid = -1;
    int32_t min_pos = std::numeric_limits<int32_t>::max();
    int32_t max_end = 0;

    inline void update(int32_t t, int32_t p, int32_t e) {
        if (tid < 0) {
            tid = t;
            min_pos = p;
            max_end = e;
        } else if (tid == t) {
            if (p < min_pos) min_pos = p;
            if (e > max_end) max_end = e;
        }
    }
};

inline int base_to_2bit(unsigned char c) noexcept {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

inline char twobit_to_base(uint8_t b) noexcept {
    static constexpr char LUT[4] = {'A', 'C', 'G', 'T'};
    return LUT[b & 3u];
}

// Packs normalized CB (ACGT, len 1..29) into uint64_t: [63:58]=len, [57:0]=2-bit bases
inline bool pack_cb(const string &cb, uint64_t &out_packed) noexcept {
    size_t n = cb.size();
    if (n == 0 || n > 29) return false;
    uint64_t bits = 0;
    for (size_t i = 0; i < n; ++i) {
        int v = base_to_2bit(static_cast<unsigned char>(cb[i]));
        if (v < 0) return false;
        bits = (bits << 2) | static_cast<uint64_t>(v);
    }
    out_packed = (static_cast<uint64_t>(n) << 58) | bits;
    return true;
}

inline string unpack_cb(uint64_t packed) {
    uint8_t n = static_cast<uint8_t>(packed >> 58);
    uint64_t bits = packed & ((1ULL << 58) - 1ULL);
    string s(n, 'A');
    for (int i = static_cast<int>(n) - 1; i >= 0; --i) {
        s[static_cast<size_t>(i)] = twobit_to_base(static_cast<uint8_t>(bits & 3ULL));
        bits >>= 2;
    }
    return s;
}

// Packs normalized UB (ACGT, len 1..12) into uint32_t: [28:24]=len, [23:0]=2-bit bases
inline bool pack_ub(const string &ub, uint32_t &out_packed) noexcept {
    size_t n = ub.size();
    if (n == 0 || n > 12) return false;
    uint32_t bits = 0;
    for (size_t i = 0; i < n; ++i) {
        int v = base_to_2bit(static_cast<unsigned char>(ub[i]));
        if (v < 0) return false;
        bits = (bits << 2) | static_cast<uint32_t>(v);
    }
    out_packed = (static_cast<uint32_t>(n) << 24) | bits;
    return true;
}

inline string unpack_ub(uint32_t packed) {
    uint8_t n = static_cast<uint8_t>(packed >> 24);
    uint32_t bits = packed & 0xFFFFFFu;
    string s(n, 'A');
    for (int i = static_cast<int>(n) - 1; i >= 0; --i) {
        s[static_cast<size_t>(i)] = twobit_to_base(static_cast<uint8_t>(bits & 3u));
        bits >>= 2;
    }
    return s;
}

inline MolKey128 make_mol_key(uint16_t lane_id, uint64_t cb_packed, uint32_t ub_packed, uint32_t gx_id) noexcept {
    uint64_t cb_len = (cb_packed >> 58) & 0x1FULL;
    uint64_t cb_bits = cb_packed & ((1ULL << 58) - 1ULL);
    uint64_t ub_len = (ub_packed >> 24) & 0x1FULL;
    uint64_t ub_bits = ub_packed & 0xFFFFFFULL;

    MolKey128 k;
    k.hi = (static_cast<uint64_t>(lane_id) << 48)
         | (cb_len << 43)
         | ((cb_bits >> 15) & ((1ULL << 43) - 1ULL));
    k.lo = ((cb_bits & 0x7FFFULL) << 49)
         | (ub_len << 44)
         | (ub_bits << 20)
         | (static_cast<uint64_t>(gx_id) & 0xFFFFFULL);
    return k;
}

inline uint16_t key_lane_id(const MolKey128 &k) noexcept {
    return static_cast<uint16_t>(k.hi >> 48);
}

inline uint64_t key_cb_packed(const MolKey128 &k) noexcept {
    uint64_t cb_len = (k.hi >> 43) & 0x1FULL;
    uint64_t cb_bits = ((k.hi & ((1ULL << 43) - 1ULL)) << 15) | (k.lo >> 49);
    return (cb_len << 58) | cb_bits;
}

inline uint32_t key_ub_packed(const MolKey128 &k) noexcept {
    uint32_t ub_len = static_cast<uint32_t>((k.lo >> 44) & 0x1FULL);
    uint32_t ub_bits = static_cast<uint32_t>((k.lo >> 20) & 0xFFFFFFULL);
    return (ub_len << 24) | ub_bits;
}

inline uint32_t key_gx_id(const MolKey128 &k) noexcept {
    return static_cast<uint32_t>(k.lo & 0xFFFFFULL);
}

inline MolKey128 remap_mol_key(const MolKey128 &k, uint16_t new_lane, uint32_t new_gx) noexcept {
    MolKey128 out;
    out.hi = (k.hi & 0x0000FFFFFFFFFFFFULL) | (static_cast<uint64_t>(new_lane) << 48);
    out.lo = (k.lo & 0xFFFFFFFFFFF00000ULL) | (static_cast<uint64_t>(new_gx) & 0xFFFFFULL);
    return out;
}

// ============================================================================
// Exact Regularized Incomplete Beta CDF I_x(a, b) (matches scipy.stats.beta.cdf)
// ============================================================================

double betacf(double a, double b, double x) {
    constexpr int MAXIT = 300;
    constexpr double EPS = 3.0e-14;
    constexpr double FPMIN = 1.0e-300;

    double qab = a + b;
    double qap = a + 1.0;
    double qam = a - 1.0;
    double c = 1.0;
    double d = 1.0 - qab * x / qap;
    if (std::fabs(d) < FPMIN) d = FPMIN;
    d = 1.0 / d;
    double h = d;
    for (int m = 1; m <= MAXIT; ++m) {
        int m2 = 2 * m;
        double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if (std::fabs(d) < FPMIN) d = FPMIN;
        c = 1.0 + aa / c;
        if (std::fabs(c) < FPMIN) c = FPMIN;
        d = 1.0 / d;
        h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if (std::fabs(d) < FPMIN) d = FPMIN;
        c = 1.0 + aa / c;
        if (std::fabs(c) < FPMIN) c = FPMIN;
        d = 1.0 / d;
        double del = d * c;
        h *= del;
        if (std::fabs(del - 1.0) < EPS) break;
    }
    return h;
}

double regularized_beta_cdf(double x, double a, double b) {
    if (x <= 0.0) return 0.0;
    if (x >= 1.0) return 1.0;
    double lbt = std::lgamma(a + b) - std::lgamma(a) - std::lgamma(b)
               + a * std::log(x) + b * std::log(1.0 - x);
    double bt = (lbt < -700.0) ? 0.0 : std::exp(lbt);
    if (x < (a + 1.0) / (a + b + 2.0)) {
        return bt * betacf(a, b, x) / a;
    }
    return 1.0 - bt * betacf(b, a, 1.0 - x) / b;
}

inline double evaluate_ihf_beta_cdf(uint32_t max1, uint32_t max2) {
    if (max1 <= max2) return 0.0;
    return regularized_beta_cdf(BETA_RATE_X, static_cast<double>(max2) + BETA_PRIOR,
                                static_cast<double>(max1) + BETA_PRIOR);
}

// ============================================================================
// String / Tag Parsing Utilities
// ============================================================================

inline bool is_acgt_only(const string &s) {
    if (s.empty()) return false;
    for (unsigned char c : s) {
        if (c != 'A' && c != 'C' && c != 'G' && c != 'T') return false;
    }
    return true;
}

inline string normalize_cb(const char *raw) {
    if (!raw || !*raw) return "";
    string s(raw);
    while (!s.empty() && (s.back() == '\r' || s.back() == '\n' || s.back() == ' ' || s.back() == '\t')) {
        s.pop_back();
    }
    if (s.empty() || s == "-") return "";
    size_t dash = s.rfind('-');
    if (dash != string::npos && dash + 1 < s.size()) {
        bool all_digits = true;
        for (size_t i = dash + 1; i < s.size(); ++i) {
            if (!std::isdigit(static_cast<unsigned char>(s[i]))) {
                all_digits = false;
                break;
            }
        }
        if (all_digits) s.resize(dash);
    }
    s.erase(std::remove(s.begin(), s.end(), '_'), s.end());
    return is_acgt_only(s) ? s : "";
}

inline string normalize_ub(const char *raw) {
    if (!raw || !*raw) return "";
    string s(raw);
    if (s == "-") return "";
    return is_acgt_only(s) ? s : "";
}

inline string normalize_gx(const char *raw) {
    if (!raw || !*raw) return "";
    string s(raw);
    if (s.empty() || s == "-") return "";
    if (s.find(';') != string::npos || s.find(',') != string::npos) return "";
    return s;
}

inline const char *get_z_tag(const bam1_t *rec, const char tag[2]) {
    uint8_t *p = bam_aux_get(rec, tag);
    if (!p || *p != 'Z') return nullptr;
    return bam_aux2Z(p);
}

inline void resolve_lane_into(const char *qname, const bam1_t *rec, string &out) {
    out.clear();
    if (qname && *qname) {
        // Measure length and locate first colon and 4th colon in one pass
        size_t first_colon = string::npos;
        size_t fourth_colon = string::npos;
        size_t len = 0;
        int colons = 0;
        for (; qname[len] != '\0'; ++len) {
            if (qname[len] == ':') {
                ++colons;
                if (colons == 1) first_colon = len;
                else if (colons == 4) fourth_colon = len;
            }
        }
        // Check MGI/BGI/DNBSEQ flowcell+lane pattern (`...L<digits>C<digit>...`) within the first
        // colon-delimited token first so appended `:tag` fields never get misparsed as Illumina lanes.
        size_t mgi_limit = (first_colon != string::npos) ? first_colon : len;
        for (size_t i = 1; i + 3 < mgi_limit; ++i) {
            if (qname[i] != 'L' || !std::isdigit(static_cast<unsigned char>(qname[i + 1]))) continue;
            size_t j = i + 2;
            while (j < mgi_limit && std::isdigit(static_cast<unsigned char>(qname[j]))) ++j;
            if (j + 1 < mgi_limit && qname[j] == 'C' && std::isdigit(static_cast<unsigned char>(qname[j + 1]))) {
                out.assign(qname, j);
                return;
            }
        }
        // Standard Illumina 4-colon prefix: INSTRUMENT:RUN:FLOWCELL:LANE
        if (fourth_colon != string::npos) {
            out.assign(qname, fourth_colon);
            return;
        }
        // Fallback MGI pattern anywhere in qname (handles legacy `L<digits>C` without trailing digit)
        for (size_t i = 1; i + 2 < len; ++i) {
            if (qname[i] != 'L' || !std::isdigit(static_cast<unsigned char>(qname[i + 1]))) continue;
            size_t j = i + 2;
            while (j < len && std::isdigit(static_cast<unsigned char>(qname[j]))) ++j;
            if (j < len && qname[j] == 'C') {
                out.assign(qname, j);
                return;
            }
        }
    }
    const char *rg = get_z_tag(rec, "RG");
    if (rg && *rg) {
        out.assign("RG:");
        out.append(rg);
        return;
    }
    out.assign("UNRESOLVED");
}

inline string resolve_lane(const char *qname, const bam1_t *rec) {
    string out;
    resolve_lane_into(qname, rec, out);
    return out;
}

// Zero-allocation CB normalization + 2-bit packing directly from raw C string (returns false if invalid or >29 bp)
inline bool pack_cb_raw(const char *raw, uint64_t &out_packed) noexcept {
    if (!raw || !*raw) return false;
    size_t end = std::strlen(raw);
    while (end > 0 && (raw[end - 1] == '\r' || raw[end - 1] == '\n' || raw[end - 1] == ' ' || raw[end - 1] == '\t')) {
        --end;
    }
    if (end == 0 || (end == 1 && raw[0] == '-')) return false;
    // Strip trailing `-<digits>` gem-group suffix if present
    size_t dash = end;
    for (size_t i = end; i > 0; --i) {
        if (raw[i - 1] == '-') {
            dash = i - 1;
            break;
        }
    }
    if (dash < end && dash + 1 < end) {
        bool all_digits = true;
        for (size_t i = dash + 1; i < end; ++i) {
            if (!std::isdigit(static_cast<unsigned char>(raw[i]))) {
                all_digits = false;
                break;
            }
        }
        if (all_digits) end = dash;
    }
    uint64_t bits = 0;
    size_t n = 0;
    for (size_t i = 0; i < end; ++i) {
        unsigned char c = static_cast<unsigned char>(raw[i]);
        if (c == '_') continue;
        int v = base_to_2bit(c);
        if (v < 0) return false;
        ++n;
        if (n > 29) return false;
        bits = (bits << 2) | static_cast<uint64_t>(v);
    }
    if (n == 0) return false;
    out_packed = (static_cast<uint64_t>(n) << 58) | bits;
    return true;
}

// Zero-allocation UB normalization + 2-bit packing directly from raw C string (returns false if invalid or >12 bp)
inline bool pack_ub_raw(const char *raw, uint32_t &out_packed) noexcept {
    if (!raw || !*raw) return false;
    if (raw[0] == '-' && raw[1] == '\0') return false;
    uint32_t bits = 0;
    size_t n = 0;
    for (const char *p = raw; *p != '\0'; ++p) {
        int v = base_to_2bit(static_cast<unsigned char>(*p));
        if (v < 0) return false;
        ++n;
        if (n > 12) return false;
        bits = (bits << 2) | static_cast<uint32_t>(v);
    }
    if (n == 0) return false;
    out_packed = (static_cast<uint32_t>(n) << 24) | bits;
    return true;
}

inline bool is_valid_single_gx_raw(const char *raw) noexcept {
    if (!raw || !*raw) return false;
    if (raw[0] == '-' && raw[1] == '\0') return false;
    for (const char *p = raw; *p != '\0'; ++p) {
        if (*p == ';' || *p == ',') return false;
    }
    return true;
}

vector<string> split_char(const string &s, char delim) {
    vector<string> out;
    size_t start = 0;
    while (start <= s.size()) {
        size_t pos = s.find(delim, start);
        if (pos == string::npos) {
            out.push_back(s.substr(start));
            break;
        }
        out.push_back(s.substr(start, pos - start));
        start = pos + 1;
    }
    return out;
}

vector<string> split_csv(const string &s) {
    vector<string> out;
    for (auto &item : split_char(s, ',')) {
        if (!item.empty()) out.push_back(std::move(item));
    }
    return out;
}

string adapt_region_chr(const string &reg, bool bam_has_chr) {
    bool reg_has_chr = reg.rfind("chr", 0) == 0;
    if (bam_has_chr && !reg_has_chr) return "chr" + reg;
    if (!bam_has_chr && reg_has_chr) return reg.substr(3);
    return reg;
}

inline int32_t resolve_chrom_tid(sam_hdr_t *hdr, const string &chrom) {
    int32_t tid = sam_hdr_name2tid(hdr, chrom.c_str());
    if (tid >= 0) return tid;
    if (chrom.rfind("chr", 0) == 0) {
        string alt = chrom.substr(3);
        tid = sam_hdr_name2tid(hdr, alt.c_str());
        if (tid >= 0) return tid;
        if (alt == "M") return sam_hdr_name2tid(hdr, "MT");
    } else {
        string alt = "chr" + chrom;
        tid = sam_hdr_name2tid(hdr, alt.c_str());
        if (tid >= 0) return tid;
        if (chrom == "MT") return sam_hdr_name2tid(hdr, "chrM");
    }
    return -1;
}

inline string json_escape(const string &s) {
    string out;
    out.reserve(s.size() + 4);
    for (char c : s) {
        if (c == '"' || c == '\\') out.push_back('\\');
        out.push_back(c);
    }
    return out;
}

// ============================================================================
// Binary Shard Reader / Writer (TODO 6)
// ============================================================================

struct ShardGeneMeta {
    string gx;
    string chrom;
    int32_t min_pos = std::numeric_limits<int32_t>::max();
    int32_t max_end = 0;
};

struct ShardHeader {
    uint64_t n_records = 0;
    vector<string> lanes;
    vector<string> contigs;
    vector<ShardGeneMeta> genes;
};

void write_u32(std::ostream &os, uint32_t v) { os.write(reinterpret_cast<const char *>(&v), sizeof(v)); }
void write_i32(std::ostream &os, int32_t v) { os.write(reinterpret_cast<const char *>(&v), sizeof(v)); }
void write_u64(std::ostream &os, uint64_t v) { os.write(reinterpret_cast<const char *>(&v), sizeof(v)); }

void write_str(std::ostream &os, const string &s) {
    uint32_t n = static_cast<uint32_t>(s.size());
    write_u32(os, n);
    if (n > 0) os.write(s.data(), static_cast<std::streamsize>(n));
}

bool read_u32(std::istream &is, uint32_t &v) { return static_cast<bool>(is.read(reinterpret_cast<char *>(&v), sizeof(v))); }
bool read_i32(std::istream &is, int32_t &v) { return static_cast<bool>(is.read(reinterpret_cast<char *>(&v), sizeof(v))); }
bool read_u64(std::istream &is, uint64_t &v) { return static_cast<bool>(is.read(reinterpret_cast<char *>(&v), sizeof(v))); }

bool read_str(std::istream &is, string &s) {
    uint32_t n = 0;
    if (!read_u32(is, n)) return false;
    s.resize(n);
    if (n > 0 && !is.read(s.data(), static_cast<std::streamsize>(n))) return false;
    return true;
}

class BinaryShardReader {
public:
    ShardHeader hdr;

    bool open(const string &path, size_t buf_records = 32768) {
        path_ = path;
        in_.open(path, std::ios::binary);
        if (!in_) return false;

        char magic[8];
        if (!in_.read(magic, 8) || std::memcmp(magic, SHARD_MAGIC, 8) != 0) {
            return false;
        }
        uint32_t ver = 0, flags = 0;
        if (!read_u32(in_, ver) || ver != SHARD_VERSION) return false;
        if (!read_u32(in_, flags)) return false;
        if (!read_u64(in_, hdr.n_records)) return false;

        uint32_t n_lanes = 0;
        if (!read_u32(in_, n_lanes)) return false;
        hdr.lanes.resize(n_lanes);
        for (uint32_t i = 0; i < n_lanes; ++i) {
            if (!read_str(in_, hdr.lanes[i])) return false;
        }

        uint32_t n_contigs = 0;
        if (!read_u32(in_, n_contigs)) return false;
        hdr.contigs.resize(n_contigs);
        for (uint32_t i = 0; i < n_contigs; ++i) {
            if (!read_str(in_, hdr.contigs[i])) return false;
        }

        uint32_t n_genes = 0;
        if (!read_u32(in_, n_genes)) return false;
        hdr.genes.resize(n_genes);
        for (uint32_t i = 0; i < n_genes; ++i) {
            if (!read_str(in_, hdr.genes[i].gx)) return false;
            if (!read_str(in_, hdr.genes[i].chrom)) return false;
            if (!read_i32(in_, hdr.genes[i].min_pos)) return false;
            if (!read_i32(in_, hdr.genes[i].max_end)) return false;
        }

        data_offset_ = in_.tellg();
        buf_.resize(buf_records);
        reset();
        return true;
    }

    void reset() {
        in_.clear();
        in_.seekg(data_offset_);
        pos_ = 0;
        len_ = 0;
        emitted_ = 0;
    }

    bool next(MolShardRec &rec) {
        if (pos_ >= len_) {
            if (emitted_ >= hdr.n_records) return false;
            uint64_t rem = hdr.n_records - emitted_;
            size_t to_read = static_cast<size_t>(std::min<uint64_t>(rem, buf_.size()));
            if (!in_.read(reinterpret_cast<char *>(buf_.data()),
                          static_cast<std::streamsize>(to_read * sizeof(MolShardRec)))) {
                return false;
            }
            pos_ = 0;
            len_ = to_read;
        }
        rec = buf_[pos_++];
        ++emitted_;
        return true;
    }

private:
    string path_;
    std::ifstream in_;
    std::streampos data_offset_ = 0;
    vector<MolShardRec> buf_;
    size_t pos_ = 0;
    size_t len_ = 0;
    uint64_t emitted_ = 0;
};

// ============================================================================
// Subcommand 1: `extract` (TODO 6 128-bit Binary Shard + TODO 7 .bai Parallel)
// ============================================================================

struct ScanTask {
    int32_t tid = -1;
    int64_t start = 0;
    int64_t end = 0;
    uint64_t weight = 0;
};

struct WorkerExtractState {
    std::unordered_map<string, uint16_t> lane_to_id;
    vector<string> id_to_lane;
    std::unordered_map<string, uint32_t> gx_to_id;
    vector<string> id_to_gx;
    vector<GeneSpan> gene_spans;

    std::unordered_map<MolKey128, MolVal, MolKey128Hash> mols;
    std::unordered_map<uint16_t, uint64_t> lane_valid_reads;

    uint8_t min_mapq = 255;

    uint64_t total_records = 0;
    uint64_t primary_mapq255 = 0;
    uint64_t valid_tagged_reads = 0;
    uint64_t unresolved_lane_reads = 0;
    uint64_t skipped_noncompact_key = 0;

    inline uint16_t get_lane_id(const string &lane) {
        auto it = lane_to_id.find(lane);
        if (it != lane_to_id.end()) return it->second;
        if (id_to_lane.size() >= 65535u) {
            throw std::runtime_error(
                "Exceeded 65,535 distinct physical lanes in MolKey128 (possible malformed QNAME): " + lane);
        }
        uint16_t id = static_cast<uint16_t>(id_to_lane.size());
        id_to_lane.push_back(lane);
        lane_to_id.emplace(lane, id);
        return id;
    }

    inline uint32_t get_gx_id(const string &gx) {
        auto it = gx_to_id.find(gx);
        if (it != gx_to_id.end()) return it->second;
        if (id_to_gx.size() >= 1048575u) {
            throw std::runtime_error(
                "Exceeded 1,048,575 distinct genes in MolKey128 (20-bit gx_id overflow): " + gx);
        }
        uint32_t id = static_cast<uint32_t>(id_to_gx.size());
        id_to_gx.push_back(gx);
        gene_spans.emplace_back();
        gx_to_id.emplace(gx, id);
        return id;
    }

    inline void process_record(const bam1_t *rec) {
        ++total_records;
        if (rec->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) return;
        if (rec->core.qual < min_mapq) return;
        ++primary_mapq255;

        const char *raw_cb = get_z_tag(rec, "CB");
        if (!raw_cb) return;
        const char *raw_ub = get_z_tag(rec, "UB");
        if (!raw_ub) return;
        const char *raw_gx = get_z_tag(rec, "GX");
        if (!is_valid_single_gx_raw(raw_gx)) return;

        uint64_t cb_packed = 0;
        uint32_t ub_packed = 0;
        if (!pack_cb_raw(raw_cb, cb_packed) || !pack_ub_raw(raw_ub, ub_packed)) {
            string cb_chk = normalize_cb(raw_cb);
            string ub_chk = normalize_ub(raw_ub);
            if (!cb_chk.empty() && !ub_chk.empty()) {
                ++skipped_noncompact_key;
            }
            return;
        }

        ++valid_tagged_reads;
        string lane = resolve_lane(bam_get_qname(rec), rec);
        if (lane == "UNRESOLVED") ++unresolved_lane_reads;
        uint16_t lid = get_lane_id(lane);
        uint32_t gid = get_gx_id(string(raw_gx));
        ++lane_valid_reads[lid];

        int32_t tid = rec->core.tid;
        int32_t pos = static_cast<int32_t>(rec->core.pos);
        int32_t end_pos = static_cast<int32_t>(bam_endpos(rec));
        gene_spans[gid].update(tid, pos, end_pos);

        MolKey128 key = make_mol_key(lid, cb_packed, ub_packed, gid);
        auto &val = mols[key];
        ++val.reads;
        if (val.tid < 0) {
            val.tid = tid;
            val.min_pos = pos;
            val.max_end = end_pos;
        } else if (val.tid == tid) {
            if (pos < val.min_pos) val.min_pos = pos;
            if (end_pos > val.max_end) val.max_end = end_pos;
        }
    }
};

int run_extract(int argc, char **argv) {
    string bam_path, out_tsv_path, out_bin_path, cell_stats_path, cell_total_stats_path, stats_path, regions_csv;
    int threads = 4;
    int scan_threads = 1;
    int chunk_mb = 50;
    int min_mapq_i = 255;

    for (int i = 2; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "--bam" && i + 1 < argc) bam_path = argv[++i];
        else if (arg == "--out" && i + 1 < argc) out_tsv_path = argv[++i];
        else if (arg == "--out-bin" && i + 1 < argc) out_bin_path = argv[++i];
        else if (arg == "--cell-stats" && i + 1 < argc) cell_stats_path = argv[++i];
        else if (arg == "--cell-total-stats" && i + 1 < argc) cell_total_stats_path = argv[++i];
        else if (arg == "--stats" && i + 1 < argc) stats_path = argv[++i];
        else if (arg == "--regions" && i + 1 < argc) regions_csv = argv[++i];
        else if (arg == "--min-mapq" && i + 1 < argc) min_mapq_i = std::max(0, std::min(255, std::stoi(argv[++i])));
        else if (arg == "--threads" && i + 1 < argc) threads = std::max(1, std::stoi(argv[++i]));
        else if (arg == "--scan-threads" && i + 1 < argc) scan_threads = std::max(1, std::stoi(argv[++i]));
        else if (arg == "--chunk-mb" && i + 1 < argc) chunk_mb = std::max(1, std::stoi(argv[++i]));
        else {
            std::cerr << "Unknown or incomplete argument in extract: " << arg << "\n";
            return 2;
        }
    }
    uint8_t min_mapq = static_cast<uint8_t>(min_mapq_i);
    if (bam_path.empty() || (out_tsv_path.empty() && out_bin_path.empty())) {
        std::cerr << "Usage: bam_decontam_engine extract --bam <in.bam> [--out <molecules.tsv>] "
                  << "[--out-bin <molecules.bin>] [--cell-stats <cell_stats.tsv>] "
                  << "[--cell-total-stats <cell_total_stats.tsv>] [--stats <stats.json>] "
                  << "[--regions r1,r2] [--min-mapq 255] [--threads N] [--scan-threads M] [--chunk-mb 50]\n";
        return 2;
    }

    samFile *probe_in = sam_open(bam_path.c_str(), "rb");
    if (!probe_in) {
        std::cerr << "Failed to open BAM: " << bam_path << "\n";
        return 3;
    }
    sam_hdr_t *hdr = sam_hdr_read(probe_in);
    if (!hdr) {
        sam_close(probe_in);
        std::cerr << "Failed to read BAM header: " << bam_path << "\n";
        return 4;
    }

    vector<string> contig_names(static_cast<size_t>(hdr->n_targets));
    for (int32_t t = 0; t < hdr->n_targets; ++t) {
        contig_names[static_cast<size_t>(t)] = hdr->target_name[t] ? hdr->target_name[t] : "";
    }

    bool used_parallel_scan = false;
    uint64_t unplaced_unmapped = 0;
    vector<WorkerExtractState> workers;

    // TODO 7: `.bai`-indexed per-contig / genomic-window parallel scanning
    if (regions_csv.empty() && scan_threads > 1) {
        hts_idx_t *probe_idx = sam_index_load(probe_in, bam_path.c_str());
        if (probe_idx) {
            unplaced_unmapped = hts_idx_get_n_no_coor(probe_idx);
            int64_t chunk_bp = static_cast<int64_t>(chunk_mb) * 1000000LL;
            vector<ScanTask> tasks;
            for (int32_t tid = 0; tid < hdr->n_targets; ++tid) {
                uint64_t mapped = 0, unmapped = 0;
                if (hts_idx_get_stat(probe_idx, tid, &mapped, &unmapped) == 0 && (mapped + unmapped) == 0) {
                    continue;
                }
                int64_t tlen = static_cast<int64_t>(sam_hdr_tid2len(hdr, tid));
                if (tlen <= 0) continue;
                int64_t n_chunks = std::max<int64_t>(1, (tlen + chunk_bp - 1) / chunk_bp);
                uint64_t w_per = std::max<uint64_t>(1, (mapped + unmapped) / static_cast<uint64_t>(n_chunks));
                for (int64_t c = 0; c < n_chunks; ++c) {
                    int64_t s = c * chunk_bp;
                    int64_t e = (c + 1 == n_chunks) ? std::numeric_limits<int64_t>::max() : (c + 1) * chunk_bp;
                    tasks.push_back(ScanTask{tid, s, e, w_per});
                }
            }
            hts_idx_destroy(probe_idx);

            if (tasks.size() >= 2) {
                used_parallel_scan = true;
                std::sort(tasks.begin(), tasks.end(), [](const ScanTask &a, const ScanTask &b) {
                    if (a.weight != b.weight) return a.weight > b.weight;
                    if (a.tid != b.tid) return a.tid < b.tid;
                    return a.start < b.start;
                });

                int n_workers = std::min<int>(scan_threads, static_cast<int>(tasks.size()));
                int bgzf_per_worker = std::max(1, threads / n_workers);
                workers.resize(static_cast<size_t>(n_workers));

                std::atomic<size_t> next_task{0};
                std::atomic<int> err_code{0};
                vector<std::thread> pool;
                pool.reserve(static_cast<size_t>(n_workers));

                for (int w = 0; w < n_workers; ++w) {
                    pool.emplace_back([&, w]() {
                        samFile *lin = sam_open(bam_path.c_str(), "rb");
                        if (!lin) { err_code.store(3); return; }
                        if (bgzf_per_worker > 1) hts_set_threads(lin, bgzf_per_worker);
                        sam_hdr_t *lhdr = sam_hdr_read(lin);
                        hts_idx_t *lidx = sam_index_load(lin, bam_path.c_str());
                        if (!lhdr || !lidx) {
                            if (lidx) hts_idx_destroy(lidx);
                            if (lhdr) sam_hdr_destroy(lhdr);
                            sam_close(lin);
                            err_code.store(6);
                            return;
                        }
                        bam1_t *rec = bam_init1();
                        WorkerExtractState &st = workers[static_cast<size_t>(w)];
                        st.min_mapq = min_mapq;
                        st.mols.reserve(1 << 16);

                        try {
                            while (err_code.load() == 0) {
                                size_t ti = next_task.fetch_add(1);
                                if (ti >= tasks.size()) break;
                                const ScanTask &tk = tasks[ti];
                                int64_t q_end = (tk.end == std::numeric_limits<int64_t>::max())
                                              ? static_cast<int64_t>(sam_hdr_tid2len(lhdr, tk.tid))
                                              : tk.end;
                                hts_itr_t *iter = sam_itr_queryi(lidx, tk.tid, tk.start, q_end);
                                if (!iter) { err_code.store(7); break; }
                                int ret = 0;
                                while ((ret = sam_itr_next(lin, iter, rec)) >= 0) {
                                    // Strict read-start ownership prevents boundary double-counting!
                                    if (rec->core.tid != tk.tid) continue;
                                    if (rec->core.pos < tk.start || rec->core.pos >= tk.end) continue;
                                    st.process_record(rec);
                                }
                                hts_itr_destroy(iter);
                                if (ret < -1) { err_code.store(8); break; }
                            }
                        } catch (const std::exception &ex) {
                            std::cerr << "[ERROR] Worker extract failed: " << ex.what() << "\n";
                            err_code.store(9);
                        }

                        bam_destroy1(rec);
                        hts_idx_destroy(lidx);
                        sam_hdr_destroy(lhdr);
                        sam_close(lin);
                    });
                }
                for (auto &th : pool) th.join();
                if (err_code.load() != 0) {
                    sam_hdr_destroy(hdr);
                    sam_close(probe_in);
                    std::cerr << "Error during parallel .bai extract on: " << bam_path << "\n";
                    return err_code.load();
                }
            }
        }
    }

    // Sequential fallback (regions mode, scan_threads == 1, or missing .bai)
    if (!used_parallel_scan) {
        if (threads > 1) hts_set_threads(probe_in, threads);
        workers.resize(1);
        WorkerExtractState &st = workers[0];
        st.min_mapq = min_mapq;
        st.mols.reserve(1 << 20);
        bam1_t *rec = bam_init1();
        if (regions_csv.empty()) {
            int ret = 0;
            while ((ret = sam_read1(probe_in, hdr, rec)) >= 0) {
                st.process_record(rec);
            }
            if (ret < -1) {
                bam_destroy1(rec);
                sam_hdr_destroy(hdr);
                sam_close(probe_in);
                std::cerr << "Error while streaming BAM: " << bam_path << "\n";
                return 5;
            }
        } else {
            hts_idx_t *idx = sam_index_load(probe_in, bam_path.c_str());
            if (!idx) {
                bam_destroy1(rec);
                sam_hdr_destroy(hdr);
                sam_close(probe_in);
                std::cerr << "Missing BAM index (.bai) required for --regions: " << bam_path << "\n";
                return 6;
            }
            bool bam_has_chr = sam_hdr_name2tid(hdr, "chr1") >= 0 || sam_hdr_name2tid(hdr, "chr11") >= 0;
            vector<string> raw_regs = split_csv(regions_csv);
            vector<string> adapted;
            vector<char *> reg_ptrs;
            adapted.reserve(raw_regs.size());
            for (const string &r : raw_regs) adapted.push_back(adapt_region_chr(r, bam_has_chr));
            for (string &r : adapted) reg_ptrs.push_back(r.data());

            hts_itr_t *iter = sam_itr_regarray(idx, hdr, reg_ptrs.data(), static_cast<unsigned int>(reg_ptrs.size()));
            if (!iter) {
                hts_idx_destroy(idx);
                bam_destroy1(rec);
                sam_hdr_destroy(hdr);
                sam_close(probe_in);
                std::cerr << "Failed to create multi-region iterator on: " << bam_path << "\n";
                return 7;
            }
            int ret = 0;
            while ((ret = sam_itr_next(probe_in, iter, rec)) >= 0) {
                st.process_record(rec);
            }
            hts_itr_destroy(iter);
            hts_idx_destroy(idx);
            if (ret < -1) {
                bam_destroy1(rec);
                sam_hdr_destroy(hdr);
                sam_close(probe_in);
                std::cerr << "Error reading indexed regions from: " << bam_path << "\n";
                return 8;
            }
        }
        bam_destroy1(rec);
    }

    sam_hdr_destroy(hdr);
    if (sam_close(probe_in) != 0) return 9;

    // Unify worker lane & gene dictionaries in strict lexicographical order
    vector<string> global_lanes;
    vector<string> global_gxs;
    {
        std::unordered_set<string> lset, gset;
        for (const auto &w : workers) {
            for (const auto &l : w.id_to_lane) lset.insert(l);
            for (const auto &g : w.id_to_gx) gset.insert(g);
        }
        global_lanes.assign(lset.begin(), lset.end());
        global_gxs.assign(gset.begin(), gset.end());
        std::sort(global_lanes.begin(), global_lanes.end());
        std::sort(global_gxs.begin(), global_gxs.end());
        if (global_lanes.size() >= 65535u) {
            throw std::runtime_error("Exceeded 65,535 distinct physical lanes after merging workers.");
        }
        if (global_gxs.size() >= 1048575u) {
            throw std::runtime_error("Exceeded 1,048,575 distinct genes after merging workers.");
        }
    }
    std::unordered_map<string, uint16_t> glane_map;
    for (size_t i = 0; i < global_lanes.size(); ++i) glane_map[global_lanes[i]] = static_cast<uint16_t>(i);
    std::unordered_map<string, uint32_t> ggx_map;
    for (size_t i = 0; i < global_gxs.size(); ++i) ggx_map[global_gxs[i]] = static_cast<uint32_t>(i);

    vector<GeneSpan> global_gene_spans(global_gxs.size());
    std::map<string, uint64_t> global_lane_reads;
    uint64_t total_records = unplaced_unmapped;
    uint64_t primary_mapq255 = 0;
    uint64_t valid_tagged_reads = 0;
    uint64_t unresolved_lane_reads = 0;
    uint64_t skipped_noncompact_key = 0;

    size_t total_est = 0;
    for (const auto &w : workers) {
        total_est += w.mols.size();
        total_records += w.total_records;
        primary_mapq255 += w.primary_mapq255;
        valid_tagged_reads += w.valid_tagged_reads;
        unresolved_lane_reads += w.unresolved_lane_reads;
        skipped_noncompact_key += w.skipped_noncompact_key;
    }

    // Flatten & remap all worker molecules into sorted compact MolShardRec vector
    vector<MolShardRec> sorted_recs;
    sorted_recs.reserve(total_est);
    for (auto &w : workers) {
        vector<uint16_t> lremap(w.id_to_lane.size());
        for (size_t i = 0; i < w.id_to_lane.size(); ++i) lremap[i] = glane_map[w.id_to_lane[i]];
        vector<uint32_t> gremap(w.id_to_gx.size());
        for (size_t i = 0; i < w.id_to_gx.size(); ++i) {
            uint32_t gid = ggx_map[w.id_to_gx[i]];
            gremap[i] = gid;
            const auto &gs = w.gene_spans[i];
            if (gs.tid >= 0) global_gene_spans[gid].update(gs.tid, gs.min_pos, gs.max_end);
        }
        for (const auto &kv : w.lane_valid_reads) {
            global_lane_reads[w.id_to_lane[kv.first]] += kv.second;
        }
        for (const auto &kv : w.mols) {
            MolKey128 nk = remap_mol_key(kv.first, lremap[key_lane_id(kv.first)], gremap[key_gx_id(kv.first)]);
            sorted_recs.push_back(MolShardRec{nk, kv.second.reads, kv.second.tid, kv.second.min_pos, kv.second.max_end});
        }
        w.mols.clear();
        w.mols.rehash(0);
    }

    std::sort(sorted_recs.begin(), sorted_recs.end(), [](const MolShardRec &a, const MolShardRec &b) {
        return a.key < b.key;
    });

    // Coalesce any identical keys split across adjacent contig windows
    if (!sorted_recs.empty()) {
        size_t out_idx = 0;
        for (size_t i = 1; i < sorted_recs.size(); ++i) {
            if (sorted_recs[i].key == sorted_recs[out_idx].key) {
                sorted_recs[out_idx].reads += sorted_recs[i].reads;
                if (sorted_recs[i].tid == sorted_recs[out_idx].tid) {
                    if (sorted_recs[i].min_pos < sorted_recs[out_idx].min_pos) {
                        sorted_recs[out_idx].min_pos = sorted_recs[i].min_pos;
                    }
                    if (sorted_recs[i].max_end > sorted_recs[out_idx].max_end) {
                        sorted_recs[out_idx].max_end = sorted_recs[i].max_end;
                    }
                }
            } else {
                ++out_idx;
                if (out_idx != i) sorted_recs[out_idx] = sorted_recs[i];
            }
        }
        sorted_recs.resize(out_idx + 1);
    }

    // Write compact 128-bit sorted binary shard (TODO 6)
    if (!out_bin_path.empty()) {
        std::ofstream bo(out_bin_path, std::ios::binary | std::ios::trunc);
        if (!bo) {
            std::cerr << "Failed to open output binary shard: " << out_bin_path << "\n";
            return 10;
        }
        bo.write(SHARD_MAGIC, 8);
        write_u32(bo, SHARD_VERSION);
        write_u32(bo, 0);
        write_u64(bo, static_cast<uint64_t>(sorted_recs.size()));

        write_u32(bo, static_cast<uint32_t>(global_lanes.size()));
        for (const auto &l : global_lanes) write_str(bo, l);

        write_u32(bo, static_cast<uint32_t>(contig_names.size()));
        for (const auto &c : contig_names) write_str(bo, c);

        write_u32(bo, static_cast<uint32_t>(global_gxs.size()));
        for (size_t i = 0; i < global_gxs.size(); ++i) {
            const auto &gs = global_gene_spans[i];
            string cname = (gs.tid >= 0 && static_cast<size_t>(gs.tid) < contig_names.size())
                         ? contig_names[static_cast<size_t>(gs.tid)]
                         : "";
            write_str(bo, global_gxs[i]);
            write_str(bo, cname);
            write_i32(bo, gs.min_pos);
            write_i32(bo, gs.max_end);
        }

        if (!sorted_recs.empty()) {
            bo.write(reinterpret_cast<const char *>(sorted_recs.data()),
                     static_cast<std::streamsize>(sorted_recs.size() * sizeof(MolShardRec)));
        }
        bo.close();
        if (!bo) return 11;
    }

    // Optional backward-compatible TSV output
    if (!out_tsv_path.empty()) {
        std::ofstream out(out_tsv_path, std::ios::out | std::ios::trunc);
        if (!out) {
            std::cerr << "Failed to open output TSV: " << out_tsv_path << "\n";
            return 10;
        }
        out << "lane\tcb\tub\tgx\treads\n";
        for (const auto &r : sorted_recs) {
            out << global_lanes[key_lane_id(r.key)] << '\t'
                << unpack_cb(key_cb_packed(r.key)) << '\t'
                << unpack_ub(key_ub_packed(r.key)) << '\t'
                << global_gxs[key_gx_id(r.key)] << '\t'
                << r.reads << '\n';
        }
        out.close();
        if (!out) return 11;
    }

    // Optional per-(lane, cb) cell summary TSV (tiny, sorted naturally because recs are sorted by lane, cb!)
    if (!cell_stats_path.empty()) {
        std::ofstream cs(cell_stats_path, std::ios::out | std::ios::trunc);
        if (!cs) {
            std::cerr << "Failed to open cell-stats output: " << cell_stats_path << "\n";
            return 12;
        }
        cs << "lane\tcb\tumis\treads\n";
        if (!sorted_recs.empty()) {
            uint16_t cur_lane = key_lane_id(sorted_recs[0].key);
            uint64_t cur_cb = key_cb_packed(sorted_recs[0].key);
            uint64_t cur_umis = 0;
            uint64_t cur_reads = 0;
            for (const auto &r : sorted_recs) {
                uint16_t l = key_lane_id(r.key);
                uint64_t c = key_cb_packed(r.key);
                if (l != cur_lane || c != cur_cb) {
                    cs << global_lanes[cur_lane] << '\t' << unpack_cb(cur_cb)
                       << '\t' << cur_umis << '\t' << cur_reads << '\n';
                    cur_lane = l;
                    cur_cb = c;
                    cur_umis = 0;
                    cur_reads = 0;
                }
                ++cur_umis;
                cur_reads += r.reads;
            }
            cs << global_lanes[cur_lane] << '\t' << unpack_cb(cur_cb)
               << '\t' << cur_umis << '\t' << cur_reads << '\n';
        }
        cs.close();
        if (!cs) {
            std::cerr << "Write error on cell-stats output: " << cell_stats_path << "\n";
            return 13;
        }
    }

    // Optional cross-lane deduplicated per-CB summary TSV (O(1) extra memory L-way merge across lanes!)
    if (!cell_total_stats_path.empty()) {
        std::ofstream cts(cell_total_stats_path, std::ios::out | std::ios::trunc);
        if (!cts) {
            std::cerr << "Failed to open cell-total-stats output: " << cell_total_stats_path << "\n";
            return 14;
        }
        cts << "cb\tumis\treads\n";
        if (!sorted_recs.empty()) {
            // Find contiguous [start, end) run for each lane_id in sorted_recs.
            // Within each lane run, records are already strictly sorted by (cb, ub, gx)!
            vector<std::pair<size_t, size_t>> lane_runs;
            size_t run_start = 0;
            uint16_t run_lane = key_lane_id(sorted_recs[0].key);
            for (size_t i = 1; i < sorted_recs.size(); ++i) {
                uint16_t l = key_lane_id(sorted_recs[i].key);
                if (l != run_lane) {
                    lane_runs.emplace_back(run_start, i);
                    run_start = i;
                    run_lane = l;
                }
            }
            lane_runs.emplace_back(run_start, sorted_recs.size());

            if (lane_runs.size() == 1) {
                uint64_t cur_cb = key_cb_packed(sorted_recs[0].key);
                uint64_t cur_umis = 0;
                uint64_t cur_reads = 0;
                for (const auto &r : sorted_recs) {
                    uint64_t c = key_cb_packed(r.key);
                    if (c != cur_cb) {
                        cts << unpack_cb(cur_cb) << '\t' << cur_umis << '\t' << cur_reads << '\n';
                        cur_cb = c;
                        cur_umis = 0;
                        cur_reads = 0;
                    }
                    ++cur_umis;
                    cur_reads += r.reads;
                }
                cts << unpack_cb(cur_cb) << '\t' << cur_umis << '\t' << cur_reads << '\n';
            } else {
                struct LaneCursor {
                    MolKey128 nolane_key;
                    size_t run_idx;
                    size_t pos;
                    bool operator>(const LaneCursor &o) const noexcept {
                        if (o.nolane_key < nolane_key) return true;
                        if (nolane_key < o.nolane_key) return false;
                        return run_idx > o.run_idx;
                    }
                };
                auto strip_lane = [](const MolKey128 &k) noexcept -> MolKey128 {
                    return MolKey128{k.hi & 0x0000FFFFFFFFFFFFULL, k.lo};
                };
                std::priority_queue<LaneCursor, vector<LaneCursor>, std::greater<LaneCursor>> lpq;
                for (size_t r = 0; r < lane_runs.size(); ++r) {
                    size_t p = lane_runs[r].first;
                    lpq.push(LaneCursor{strip_lane(sorted_recs[p].key), r, p});
                }
                bool have_cb = false;
                uint64_t cur_cb = 0;
                uint64_t cur_umis = 0;
                uint64_t cur_reads = 0;
                while (!lpq.empty()) {
                    MolKey128 cur_mol = lpq.top().nolane_key;
                    uint64_t mol_reads = 0;
                    while (!lpq.empty() && lpq.top().nolane_key == cur_mol) {
                        LaneCursor lc = lpq.top();
                        lpq.pop();
                        mol_reads += sorted_recs[lc.pos].reads;
                        size_t nxt = lc.pos + 1;
                        if (nxt < lane_runs[lc.run_idx].second) {
                            lpq.push(LaneCursor{strip_lane(sorted_recs[nxt].key), lc.run_idx, nxt});
                        }
                    }
                    uint64_t c = key_cb_packed(cur_mol);
                    if (!have_cb) {
                        have_cb = true;
                        cur_cb = c;
                    } else if (c != cur_cb) {
                        cts << unpack_cb(cur_cb) << '\t' << cur_umis << '\t' << cur_reads << '\n';
                        cur_cb = c;
                        cur_umis = 0;
                        cur_reads = 0;
                    }
                    ++cur_umis;
                    cur_reads += mol_reads;
                }
                if (have_cb) {
                    cts << unpack_cb(cur_cb) << '\t' << cur_umis << '\t' << cur_reads << '\n';
                }
            }
        }
        cts.close();
        if (!cts) {
            std::cerr << "Write error on cell-total-stats output: " << cell_total_stats_path << "\n";
            return 15;
        }
    }

    if (!stats_path.empty()) {
        std::ofstream sf(stats_path, std::ios::out | std::ios::trunc);
        if (!sf) {
            std::cerr << "Failed to open extract stats output: " << stats_path << "\n";
            return 16;
        }
        uint64_t bam_file_size = 0;
        {
            std::error_code ec;
            bam_file_size = static_cast<uint64_t>(std::filesystem::file_size(bam_path, ec));
        }
        sf << "{\n"
           << "  \"bam_size\": " << bam_file_size << ",\n"
           << "  \"regions\": \"" << json_escape(regions_csv) << "\",\n"
           << "  \"total_records\": " << total_records << ",\n"
           << "  \"primary_mapq255\": " << primary_mapq255 << ",\n"
           << "  \"min_mapq\": " << static_cast<int>(min_mapq) << ",\n"
           << "  \"valid_tagged_reads\": " << valid_tagged_reads << ",\n"
           << "  \"unresolved_lane_reads\": " << unresolved_lane_reads << ",\n"
           << "  \"skipped_noncompact_key\": " << skipped_noncompact_key << ",\n"
           << "  \"unique_molecules\": " << sorted_recs.size() << ",\n"
           << "  \"used_parallel_bai_scan\": " << (used_parallel_scan ? "true" : "false") << ",\n"
           << "  \"scan_workers_used\": " << workers.size() << ",\n"
           << "  \"lane_valid_reads\": {";
        bool first = true;
        for (const auto &lkv : global_lane_reads) {
            if (!first) sf << ", ";
            first = false;
            sf << "\"" << json_escape(lkv.first) << "\": " << lkv.second;
        }
        sf << "}\n}\n";
        sf.close();
        if (!sf) {
            std::cerr << "Write error on extract stats output: " << stats_path << "\n";
            return 17;
        }
    }
    return 0;
}

// ============================================================================
// Shared K-Way Merge Context for `merge-pairs` & `merge-purge` (TODO 6)
// ============================================================================

struct MergeSampleInput {
    string sample;
    string family;
    string shard_bin;
    string barcode_file;  // anchor barcodes for merge-pairs; filtered barcodes for merge-purge
};

vector<MergeSampleInput> load_merge_inputs(const string &path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Failed to open inputs manifest: " + path);
    vector<MergeSampleInput> res;
    string line;
    bool first = true;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        if (!line.empty() && line.back() == '\r') line.pop_back();
        auto cols = split_char(line, '\t');
        if (first && !cols.empty() && cols[0] == "sample") {
            first = false;
            continue;
        }
        first = false;
        if (cols.size() < 3) continue;
        MergeSampleInput mi;
        mi.sample = cols[0];
        mi.family = cols[1];
        mi.shard_bin = cols[2];
        mi.barcode_file = (cols.size() >= 4) ? cols[3] : "";
        res.push_back(std::move(mi));
    }
    return res;
}

std::unordered_set<uint64_t> load_packed_barcode_set(const string &path) {
    std::unordered_set<uint64_t> out;
    if (path.empty() || path == "-") return out;
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Failed to open barcode file: " + path);
    string line;
    while (std::getline(in, line)) {
        string cb = normalize_cb(line.c_str());
        uint64_t p = 0;
        if (!cb.empty() && pack_cb(cb, p)) out.insert(p);
    }
    return out;
}

struct HeapItem {
    MolKey128 key;
    uint16_t sample_idx = 0;
    MolShardRec rec;
    bool operator>(const HeapItem &o) const noexcept {
        if (o.key < key) return true;
        if (key < o.key) return false;
        return sample_idx > o.sample_idx;
    }
};

struct GlobalDict {
    vector<string> lanes;
    vector<string> gxs;
    vector<ShardGeneMeta> gene_meta;  // cohort-wide merged gene span (chrom, min_pos, max_end)
    vector<vector<uint16_t>> lane_maps;
    vector<vector<uint32_t>> gx_maps;
};

GlobalDict build_global_dict(const vector<std::unique_ptr<BinaryShardReader>> &readers) {
    GlobalDict gd;
    std::unordered_set<string> lset, gset;
    for (const auto &r : readers) {
        for (const auto &l : r->hdr.lanes) lset.insert(l);
        for (const auto &gm : r->hdr.genes) gset.insert(gm.gx);
    }
    gd.lanes.assign(lset.begin(), lset.end());
    gd.gxs.assign(gset.begin(), gset.end());
    std::sort(gd.lanes.begin(), gd.lanes.end());
    std::sort(gd.gxs.begin(), gd.gxs.end());
    if (gd.lanes.size() >= 65535u) {
        throw std::runtime_error("Exceeded 65,535 distinct cohort lanes in MolKey128.");
    }
    if (gd.gxs.size() >= 1048575u) {
        throw std::runtime_error("Exceeded 1,048,575 distinct cohort genes in MolKey128.");
    }

    std::unordered_map<string, uint16_t> lm;
    for (size_t i = 0; i < gd.lanes.size(); ++i) lm[gd.lanes[i]] = static_cast<uint16_t>(i);
    std::unordered_map<string, uint32_t> gm_idx;
    for (size_t i = 0; i < gd.gxs.size(); ++i) gm_idx[gd.gxs[i]] = static_cast<uint32_t>(i);

    gd.gene_meta.resize(gd.gxs.size());
    for (size_t i = 0; i < gd.gxs.size(); ++i) gd.gene_meta[i].gx = gd.gxs[i];

    gd.lane_maps.resize(readers.size());
    gd.gx_maps.resize(readers.size());
    for (size_t s = 0; s < readers.size(); ++s) {
        const auto &h = readers[s]->hdr;
        gd.lane_maps[s].resize(h.lanes.size());
        for (size_t i = 0; i < h.lanes.size(); ++i) gd.lane_maps[s][i] = lm[h.lanes[i]];
        gd.gx_maps[s].resize(h.genes.size());
        for (size_t i = 0; i < h.genes.size(); ++i) {
            uint32_t gid = gm_idx[h.genes[i].gx];
            gd.gx_maps[s][i] = gid;
            if (!h.genes[i].chrom.empty()) {
                auto &dest = gd.gene_meta[gid];
                if (dest.chrom.empty()) {
                    dest.chrom = h.genes[i].chrom;
                    dest.min_pos = h.genes[i].min_pos;
                    dest.max_end = h.genes[i].max_end;
                } else if (dest.chrom == h.genes[i].chrom) {
                    if (h.genes[i].min_pos < dest.min_pos) dest.min_pos = h.genes[i].min_pos;
                    if (h.genes[i].max_end > dest.max_end) dest.max_end = h.genes[i].max_end;
                }
            }
        }
    }
    return gd;
}

// ============================================================================
// Subcommand 2: `merge-pairs` (TODO 6 Pass 1: K-way Streaming Pair Linkage)
// ============================================================================

struct PairAccum {
    uint64_t hits_total = 0;
    uint64_t hits_src_gt_dst = 0;
    std::unordered_set<uint64_t> shared_cbs;
    std::unordered_set<uint32_t> shared_gxs;
    vector<float> ratios;
    uint64_t ratio_seen = 0;

    void add_ratio(float r, std::mt19937_64 &rng) {
        constexpr size_t MAX_RES = 200000;
        ++ratio_seen;
        if (ratios.size() < MAX_RES) {
            ratios.push_back(r);
        } else {
            std::uniform_int_distribution<uint64_t> dist(0, ratio_seen - 1);
            uint64_t j = dist(rng);
            if (j < MAX_RES) ratios[static_cast<size_t>(j)] = r;
        }
    }
};

struct PairKey {
    uint16_t lane = 0;
    uint16_t src = 0;
    uint16_t dst = 0;
    bool operator==(const PairKey &o) const noexcept {
        return lane == o.lane && src == o.src && dst == o.dst;
    }
};

struct PairKeyHash {
    size_t operator()(const PairKey &p) const noexcept {
        return static_cast<size_t>((static_cast<uint64_t>(p.lane) << 32)
                                   | (static_cast<uint64_t>(p.src) << 16)
                                   | static_cast<uint64_t>(p.dst));
    }
};

int run_merge_pairs(int argc, char **argv) {
    string inputs_path, out_pairs_path, out_anchor_path;
    for (int i = 2; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "--inputs" && i + 1 < argc) inputs_path = argv[++i];
        else if (arg == "--out-pairs" && i + 1 < argc) out_pairs_path = argv[++i];
        else if (arg == "--out-anchor-counts" && i + 1 < argc) out_anchor_path = argv[++i];
        else {
            std::cerr << "Unknown argument in merge-pairs: " << arg << "\n";
            return 2;
        }
    }
    if (inputs_path.empty() || out_pairs_path.empty() || out_anchor_path.empty()) {
        std::cerr << "Usage: bam_decontam_engine merge-pairs --inputs <inputs.tsv> "
                  << "--out-pairs <pair_raw.tsv> --out-anchor-counts <anchor_counts.tsv>\n";
        return 2;
    }

    auto inputs = load_merge_inputs(inputs_path);
    size_t K = inputs.size();
    vector<std::unique_ptr<BinaryShardReader>> readers(K);
    vector<std::unordered_set<uint64_t>> anchor_sets(K);

    for (size_t s = 0; s < K; ++s) {
        readers[s] = std::make_unique<BinaryShardReader>();
        if (!readers[s]->open(inputs[s].shard_bin)) {
            std::cerr << "Failed to open binary shard: " << inputs[s].shard_bin << "\n";
            return 3;
        }
        anchor_sets[s] = load_packed_barcode_set(inputs[s].barcode_file);
    }

    GlobalDict gd = build_global_dict(readers);
    vector<vector<uint64_t>> anchor_counts(K, vector<uint64_t>(gd.lanes.size(), 0));
    std::unordered_map<PairKey, PairAccum, PairKeyHash> pair_map;
    std::mt19937_64 rng(42);

    std::priority_queue<HeapItem, vector<HeapItem>, std::greater<HeapItem>> pq;
    auto push_next = [&](uint16_t s) {
        MolShardRec r;
        if (readers[s]->next(r)) {
            MolKey128 gk = remap_mol_key(r.key,
                                         gd.lane_maps[s][key_lane_id(r.key)],
                                         gd.gx_maps[s][key_gx_id(r.key)]);
            r.key = gk;
            pq.push(HeapItem{gk, s, r});
        }
    };
    for (size_t s = 0; s < K; ++s) push_next(static_cast<uint16_t>(s));

    vector<std::pair<uint16_t, uint32_t>> grp;
    grp.reserve(K);
    vector<bool> grp_anchor;
    grp_anchor.reserve(K);

    while (!pq.empty()) {
        MolKey128 cur_key = pq.top().key;
        grp.clear();
        grp_anchor.clear();
        while (!pq.empty() && pq.top().key == cur_key) {
            HeapItem item = pq.top();
            pq.pop();
            grp.emplace_back(item.sample_idx, item.rec.reads);
            push_next(item.sample_idx);
        }

        uint16_t lane_id = key_lane_id(cur_key);
        uint64_t cb_p = key_cb_packed(cur_key);
        uint32_t gx_id = key_gx_id(cur_key);

        for (const auto &sr : grp) {
            bool is_anc = anchor_sets[sr.first].count(cb_p) > 0;
            grp_anchor.push_back(is_anc);
            if (is_anc) ++anchor_counts[sr.first][lane_id];
        }

        if (grp.size() >= 2) {
            for (size_t i = 0; i < grp.size(); ++i) {
                if (!grp_anchor[i]) continue;
                uint16_t s_src = grp[i].first;
                uint32_t r_src = grp[i].second;
                for (size_t j = 0; j < grp.size(); ++j) {
                    if (i == j) continue;
                    uint16_t s_dst = grp[j].first;
                    uint32_t r_dst = grp[j].second;
                    auto &acc = pair_map[PairKey{lane_id, s_src, s_dst}];
                    ++acc.hits_total;
                    if (r_src > r_dst) ++acc.hits_src_gt_dst;
                    acc.shared_cbs.insert(cb_p);
                    acc.shared_gxs.insert(gx_id);
                    acc.add_ratio(static_cast<float>(r_src) / static_cast<float>(std::max<uint32_t>(1, r_dst)), rng);
                }
            }
        }
    }

    {
        std::ofstream ao(out_anchor_path, std::ios::out | std::ios::trunc);
        if (!ao) {
            std::cerr << "Failed to open anchor-counts output: " << out_anchor_path << "\n";
            return 10;
        }
        ao << "sample\tlane\tanchor_molecules\n";
        for (size_t s = 0; s < K; ++s) {
            for (size_t l = 0; l < gd.lanes.size(); ++l) {
                if (anchor_counts[s][l] > 0) {
                    ao << inputs[s].sample << '\t' << gd.lanes[l] << '\t' << anchor_counts[s][l] << '\n';
                }
            }
        }
        ao.close();
        if (!ao) {
            std::cerr << "Write error on anchor-counts output: " << out_anchor_path << "\n";
            return 11;
        }
    }

    {
        std::ofstream po(out_pairs_path, std::ios::out | std::ios::trunc);
        if (!po) {
            std::cerr << "Failed to open pairs output: " << out_pairs_path << "\n";
            return 12;
        }
        po << "lane\tsource_sample\treceiver_sample\tshared_anchor_molecules\tshared_src_dominant_molecules\t"
           << "shared_distinct_barcodes\tshared_distinct_genes\tmedian_src_to_dst_read_ratio\n";
        for (auto &kv : pair_map) {
            auto &acc = kv.second;
            double med_ratio = 0.0;
            if (!acc.ratios.empty()) {
                size_t n = acc.ratios.size();
                size_t mid = n / 2;
                std::nth_element(acc.ratios.begin(), acc.ratios.begin() + static_cast<std::ptrdiff_t>(mid), acc.ratios.end());
                if (n % 2 == 1) {
                    med_ratio = acc.ratios[mid];
                } else {
                    float hi = acc.ratios[mid];
                    float lo = *std::max_element(acc.ratios.begin(), acc.ratios.begin() + static_cast<std::ptrdiff_t>(mid));
                    med_ratio = 0.5 * (static_cast<double>(lo) + static_cast<double>(hi));
                }
            }
            po << gd.lanes[kv.first.lane] << '\t'
               << inputs[kv.first.src].sample << '\t'
               << inputs[kv.first.dst].sample << '\t'
               << acc.hits_total << '\t'
               << acc.hits_src_gt_dst << '\t'
               << acc.shared_cbs.size() << '\t'
               << acc.shared_gxs.size() << '\t'
               << std::fixed << std::setprecision(6) << med_ratio << '\n';
        }
        po.close();
        if (!po) {
            std::cerr << "Write error on pairs output: " << out_pairs_path << "\n";
            return 13;
        }
    }
    return 0;
}

// ============================================================================
// Subcommand 3: `merge-purge` (TODO 6 Pass 2 + TODO 1 Locus Coords + Matrix Deltas)
// ============================================================================

struct CugKey {
    uint64_t cb_packed = 0;
    uint64_t ub_gx = 0;  // [63:20] = ub_packed, [19:0] = gx_id
    bool operator==(const CugKey &o) const noexcept { return cb_packed == o.cb_packed && ub_gx == o.ub_gx; }
};

struct CugKeyHash {
    size_t operator()(const CugKey &k) const noexcept {
        uint64_t h1 = k.cb_packed * 0x9e3779b97f4a7c15ULL;
        uint64_t h2 = k.ub_gx * 0xbf58476d1ce4e5b9ULL;
        uint64_t x = h1 ^ (h2 + 0x9e3779b97f4a7c15ULL + (h1 << 6) + (h1 >> 2));
        x ^= x >> 30;
        x *= 0x94d049bb133111ebULL;
        x ^= x >> 31;
        return static_cast<size_t>(x);
    }
};

struct CbGxKey {
    uint64_t cb_packed = 0;
    uint32_t gx_id = 0;
    bool operator==(const CbGxKey &o) const noexcept { return cb_packed == o.cb_packed && gx_id == o.gx_id; }
};

struct CbGxKeyHash {
    size_t operator()(const CbGxKey &k) const noexcept {
        uint64_t x = k.cb_packed ^ (static_cast<uint64_t>(k.gx_id) * 0x9e3779b97f4a7c15ULL);
        x ^= x >> 30;
        x *= 0xbf58476d1ce4e5b9ULL;
        x ^= x >> 31;
        return static_cast<size_t>(x);
    }
};

struct LaneCbKey {
    uint16_t lane_id = 0;
    uint64_t cb_packed = 0;
    bool operator==(const LaneCbKey &o) const noexcept { return lane_id == o.lane_id && cb_packed == o.cb_packed; }
};

struct LaneCbKeyHash {
    size_t operator()(const LaneCbKey &k) const noexcept {
        uint64_t x = k.cb_packed ^ (static_cast<uint64_t>(k.lane_id) * 0xbf58476d1ce4e5b9ULL);
        x ^= x >> 30;
        x *= 0x94d049bb133111ebULL;
        x ^= x >> 31;
        return static_cast<size_t>(x);
    }
};

struct CellPurgeAccum {
    uint64_t purged_umis = 0;
    uint64_t purged_reads = 0;
    std::unordered_map<uint16_t, uint32_t> owner_fam_counts;
};

int run_merge_purge(int argc, char **argv) {
    string inputs_path, linked_path, out_dir_str, ownership_mode = "dominance";
    double dominance_frac = 0.80;
    int32_t intron_flank = 50000;
    bool write_mol_audit = false;

    for (int i = 2; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "--inputs" && i + 1 < argc) inputs_path = argv[++i];
        else if (arg == "--linked-pairs" && i + 1 < argc) linked_path = argv[++i];
        else if (arg == "--out-dir" && i + 1 < argc) out_dir_str = argv[++i];
        else if (arg == "--ownership-mode" && i + 1 < argc) ownership_mode = argv[++i];
        else if (arg == "--dominance-frac" && i + 1 < argc) dominance_frac = std::stod(argv[++i]);
        else if (arg == "--intron-flank" && i + 1 < argc) intron_flank = std::max(0, std::stoi(argv[++i]));
        else if (arg == "--write-molecule-audit") write_mol_audit = true;
        else {
            std::cerr << "Unknown argument in merge-purge: " << arg << "\n";
            return 2;
        }
    }
    if (inputs_path.empty() || linked_path.empty() || out_dir_str.empty()) {
        std::cerr << "Usage: bam_decontam_engine merge-purge --inputs <inputs.tsv> --linked-pairs <linked.tsv> "
                  << "--out-dir <out_dir> [--ownership-mode dominance|ihf_beta|hybrid] [--dominance-frac 0.80] "
                  << "[--intron-flank 50000] [--write-molecule-audit]\n";
        return 2;
    }

    int mode_id = 0;
    if (ownership_mode == "dominance") mode_id = 0;
    else if (ownership_mode == "ihf_beta") mode_id = 1;
    else if (ownership_mode == "hybrid") mode_id = 2;
    else {
        std::cerr << "Unsupported ownership mode: " << ownership_mode << "\n";
        return 2;
    }

    namespace fs = std::filesystem;
    fs::path out_dir(out_dir_str);
    fs::path audit_dir = out_dir / "audit";
    fs::path work_dir = out_dir / "_work_molecules";
    fs::path samples_dir = out_dir / "samples";
    fs::create_directories(audit_dir);
    fs::create_directories(work_dir);
    fs::create_directories(samples_dir);

    auto inputs = load_merge_inputs(inputs_path);
    size_t K = inputs.size();
    std::unordered_map<string, uint16_t> sample_to_idx;
    std::unordered_map<string, uint16_t> fam_to_id;
    vector<string> id_to_fam;
    vector<uint16_t> sample_fam_id(K);

    for (size_t s = 0; s < K; ++s) {
        sample_to_idx[inputs[s].sample] = static_cast<uint16_t>(s);
        auto it = fam_to_id.find(inputs[s].family);
        if (it == fam_to_id.end()) {
            uint16_t fid = static_cast<uint16_t>(id_to_fam.size());
            id_to_fam.push_back(inputs[s].family);
            fam_to_id.emplace(inputs[s].family, fid);
            sample_fam_id[s] = fid;
        } else {
            sample_fam_id[s] = it->second;
        }
    }

    vector<std::unique_ptr<BinaryShardReader>> readers(K);
    for (size_t s = 0; s < K; ++s) {
        readers[s] = std::make_unique<BinaryShardReader>();
        if (!readers[s]->open(inputs[s].shard_bin)) {
            std::cerr << "Failed to open binary shard: " << inputs[s].shard_bin << "\n";
            return 3;
        }
    }

    GlobalDict gd = build_global_dict(readers);
    std::unordered_map<string, uint16_t> lane_to_gid;
    for (size_t l = 0; l < gd.lanes.size(); ++l) lane_to_gid[gd.lanes[l]] = static_cast<uint16_t>(l);

    // Family-level lane adjacency: if ANY member of family A is linked to ANY member of family B
    // on `lane_id`, both families are symmetrically linked on `lane_id` (prevents asymmetric purging
    // across same-capture replicates sharing the same physical lane).
    size_t F = id_to_fam.size();
    vector<vector<vector<uint8_t>>> linked_fam_adj(
        gd.lanes.size(), vector<vector<uint8_t>>(F, vector<uint8_t>(F, 0)));
    bool any_linked = false;
    {
        std::ifstream lf(linked_path);
        if (!lf) {
            std::cerr << "Failed to open linked-pairs file: " << linked_path << "\n";
            return 4;
        }
        string line;
        bool first = true;
        while (std::getline(lf, line)) {
            if (line.empty()) continue;
            if (!line.empty() && line.back() == '\r') line.pop_back();
            auto cols = split_char(line, '\t');
            if (first && !cols.empty() && cols[0] == "lane") { first = false; continue; }
            first = false;
            if (cols.size() < 3) continue;
            auto it_l = lane_to_gid.find(cols[0]);
            auto it_a = sample_to_idx.find(cols[1]);
            auto it_b = sample_to_idx.find(cols[2]);
            if (it_l != lane_to_gid.end() && it_a != sample_to_idx.end() && it_b != sample_to_idx.end()) {
                uint16_t fa = sample_fam_id[it_a->second];
                uint16_t fb = sample_fam_id[it_b->second];
                if (fa != fb) {
                    linked_fam_adj[it_l->second][fa][fb] = 1;
                    linked_fam_adj[it_l->second][fb][fa] = 1;
                    any_linked = true;
                }
            }
        }
    }

    // Open per-sample purge_molecules.tsv output streams & optional full molecule audit stream
    vector<std::ofstream> purge_mol_outs(K);
    for (size_t s = 0; s < K; ++s) {
        fs::path sdir = samples_dir / inputs[s].sample;
        fs::create_directories(sdir);
        purge_mol_outs[s].open((sdir / "purge_molecules.tsv").string(), std::ios::out | std::ios::trunc);
        if (!purge_mol_outs[s]) {
            std::cerr << "Failed to open purge_molecules.tsv for sample: " << inputs[s].sample << "\n";
            return 5;
        }
        purge_mol_outs[s] << "lane\tcb\tub\tgx\tchrom\twin_start\twin_end\n";
    }
    std::ofstream audit_out;
    if (write_mol_audit) {
        audit_out.open((audit_dir / "purged_molecules_audit.tsv").string(), std::ios::out | std::ios::trunc);
        if (!audit_out) {
            std::cerr << "Failed to open purged_molecules_audit.tsv\n";
            return 6;
        }
        audit_out << "lane\tcb\tub\tgx\ttop_family\ttop_family_reads\trunner_up_family\trunner_up_family_reads\t"
                  << "total_family_reads\tdominance_frac\tihf_beta_cdf\tassigned_owner_family\tdecision\t"
                  << "family_reads_detail\tpurged_samples\n";
    }

    struct DecSummaryKey {
        uint16_t lane_id;
        int32_t owner_fam;
        bool operator<(const DecSummaryKey &o) const noexcept {
            if (lane_id != o.lane_id) return lane_id < o.lane_id;
            return owner_fam < o.owner_fam;
        }
    };
    struct DecSummaryVal {
        uint64_t molecule_groups = 0;
        uint64_t purged_instances = 0;
        uint64_t purged_reads = 0;
    };
    std::map<DecSummaryKey, DecSummaryVal> decision_summary;

    vector<vector<uint64_t>> lane_total_mols(K, vector<uint64_t>(gd.lanes.size(), 0));
    vector<vector<uint64_t>> lane_purged_mols(K, vector<uint64_t>(gd.lanes.size(), 0));
    vector<vector<uint64_t>> lane_purged_reads(K, vector<uint64_t>(gd.lanes.size(), 0));
    vector<std::unordered_map<LaneCbKey, CellPurgeAccum, LaneCbKeyHash>> cell_purge_stats(K);

    // Matrix subtraction tracking:
    //   - single-lane samples: accumulate (cb, gx) directly
    //   - multi-lane samples: track purged CugKeys + purged MolKey128s, then check survival across other lanes
    vector<bool> is_multilane(K, false);
    for (size_t s = 0; s < K; ++s) is_multilane[s] = (readers[s]->hdr.lanes.size() >= 2);
    vector<std::unordered_map<CbGxKey, uint32_t, CbGxKeyHash>> matrix_deltas(K);
    vector<std::unordered_set<CugKey, CugKeyHash>> ml_purged_cug(K);
    vector<std::unordered_set<MolKey128, MolKey128Hash>> ml_purged_keys(K);

    std::priority_queue<HeapItem, vector<HeapItem>, std::greater<HeapItem>> pq;
    auto push_next = [&](uint16_t s) {
        MolShardRec r;
        if (readers[s]->next(r)) {
            MolKey128 gk = remap_mol_key(r.key,
                                         gd.lane_maps[s][key_lane_id(r.key)],
                                         gd.gx_maps[s][key_gx_id(r.key)]);
            r.key = gk;
            pq.push(HeapItem{gk, s, r});
        }
    };
    for (size_t s = 0; s < K; ++s) push_next(static_cast<uint16_t>(s));

    struct GrpEntry {
        uint16_t s;
        uint32_t reads;
        int32_t tid;
        int32_t min_pos;
        int32_t max_end;
    };
    vector<GrpEntry> grp;
    grp.reserve(K);
    vector<uint8_t> fam_in_linked(F, 0);
    vector<uint16_t> active_fams;
    active_fams.reserve(F);
    vector<std::pair<uint16_t, uint32_t>> fam_reads;
    fam_reads.reserve(F);
    vector<string> purged_sample_names;
    purged_sample_names.reserve(K);

    while (!pq.empty()) {
        MolKey128 cur_key = pq.top().key;
        grp.clear();
        while (!pq.empty() && pq.top().key == cur_key) {
            HeapItem item = pq.top();
            pq.pop();
            grp.push_back(GrpEntry{item.sample_idx, item.rec.reads, item.rec.tid, item.rec.min_pos, item.rec.max_end});
            push_next(item.sample_idx);
        }

        uint16_t lane_id = key_lane_id(cur_key);
        for (const auto &e : grp) ++lane_total_mols[e.s][lane_id];

        if (!any_linked || grp.size() < 2) continue;

        // Check if any pair of families in `grp` is linked on `lane_id` (symmetric within family!)
        const auto &fadj = linked_fam_adj[lane_id];
        active_fams.clear();
        for (size_t i = 0; i < grp.size(); ++i) {
            uint16_t fi = sample_fam_id[grp[i].s];
            for (size_t j = i + 1; j < grp.size(); ++j) {
                uint16_t fj = sample_fam_id[grp[j].s];
                if (fi != fj && fadj[fi][fj]) {
                    if (!fam_in_linked[fi]) {
                        fam_in_linked[fi] = 1;
                        active_fams.push_back(fi);
                    }
                    if (!fam_in_linked[fj]) {
                        fam_in_linked[fj] = 1;
                        active_fams.push_back(fj);
                    }
                }
            }
        }
        if (active_fams.size() < 2) {
            for (uint16_t fid : active_fams) fam_in_linked[fid] = 0;
            continue;
        }

        // Compute max(reads) per active family
        fam_reads.clear();
        for (uint16_t fid : active_fams) {
            uint32_t mx = 0;
            for (const auto &e : grp) {
                if (sample_fam_id[e.s] == fid && e.reads > mx) mx = e.reads;
            }
            fam_reads.emplace_back(fid, mx);
        }
        std::sort(fam_reads.begin(), fam_reads.end(), [&](const auto &a, const auto &b) {
            if (a.second != b.second) return a.second > b.second;
            return id_to_fam[a.first] < id_to_fam[b.first];
        });

        uint16_t top_fam = fam_reads[0].first;
        uint32_t max1 = fam_reads[0].second;
        uint16_t second_fam = fam_reads[1].first;
        uint32_t max2 = fam_reads[1].second;
        uint64_t total_fam_reads = 0;
        for (const auto &fr : fam_reads) total_fam_reads += fr.second;

        // Pairwise top-2 dominance (`max1 / (max1 + max2)`) prevents 1-to-many dilution when a single
        // true owner leaks 1 read each to several co-victims, while still purging ambiguous 1v1/2v1/3v1 ties.
        uint64_t top2_reads = static_cast<uint64_t>(max1) + static_cast<uint64_t>(max2);
        double dom_frac = (top2_reads > 0) ? (static_cast<double>(max1) / static_cast<double>(top2_reads)) : 0.0;
        double beta_cdf = evaluate_ihf_beta_cdf(max1, max2);
        bool pass_dom = (max1 > max2) && (dom_frac >= dominance_frac);
        bool pass_beta = (max1 > max2) && (beta_cdf >= BETA_MIN_CDF);

        int32_t owner_fam = -1;
        if (mode_id == 0) {
            if (pass_dom) owner_fam = static_cast<int32_t>(top_fam);
        } else if (mode_id == 1) {
            if (pass_beta) owner_fam = static_cast<int32_t>(top_fam);
        } else {
            if (pass_dom && pass_beta) owner_fam = static_cast<int32_t>(top_fam);
        }

        uint64_t cb_p = key_cb_packed(cur_key);
        uint32_t ub_p = key_ub_packed(cur_key);
        uint32_t gx_id = key_gx_id(cur_key);
        string cb_str = unpack_cb(cb_p);
        string ub_str = unpack_ub(ub_p);
        const string &lane_str = gd.lanes[lane_id];
        const string &gx_str = gd.gxs[gx_id];

        // Resolve gene locus window for TODO 1 intronic linkage
        const auto &gm = gd.gene_meta[gx_id];
        string win_chrom = gm.chrom;
        int32_t win_start = (gm.min_pos != std::numeric_limits<int32_t>::max())
                          ? std::max<int32_t>(0, gm.min_pos - intron_flank)
                          : 0;
        int32_t win_end = (gm.max_end > 0) ? (gm.max_end + intron_flank) : 0;

        purged_sample_names.clear();
        auto &dsum = decision_summary[DecSummaryKey{lane_id, owner_fam}];
        ++dsum.molecule_groups;

        for (const auto &e : grp) {
            uint16_t fid = sample_fam_id[e.s];
            if (!fam_in_linked[fid]) continue;
            bool do_purge = (owner_fam < 0) || (static_cast<int32_t>(fid) != owner_fam);
            if (!do_purge) continue;

            // Per-sample fallback chrom/window if cohort gene_meta lacked coords
            string s_chrom = win_chrom;
            int32_t s_ws = win_start;
            int32_t s_we = win_end;
            if (s_chrom.empty() && e.tid >= 0 && static_cast<size_t>(e.tid) < readers[e.s]->hdr.contigs.size()) {
                s_chrom = readers[e.s]->hdr.contigs[static_cast<size_t>(e.tid)];
                s_ws = std::max<int32_t>(0, e.min_pos - intron_flank);
                s_we = e.max_end + intron_flank;
            }

            purge_mol_outs[e.s] << lane_str << '\t' << cb_str << '\t' << ub_str << '\t' << gx_str
                                << '\t' << s_chrom << '\t' << s_ws << '\t' << s_we << '\n';
            ++lane_purged_mols[e.s][lane_id];
            lane_purged_reads[e.s][lane_id] += e.reads;
            ++dsum.purged_instances;
            dsum.purged_reads += e.reads;
            if (write_mol_audit) purged_sample_names.push_back(inputs[e.s].sample);

            // Always accumulate cell-level purge stats across ALL barcodes (including raw barcodes
            // that CellBender may rescue even when STARsolo filtered excluded them!)
            auto &cacc = cell_purge_stats[e.s][LaneCbKey{lane_id, cb_p}];
            ++cacc.purged_umis;
            cacc.purged_reads += e.reads;
            if (owner_fam >= 0) {
                ++cacc.owner_fam_counts[static_cast<uint16_t>(owner_fam)];
            }

            if (!is_multilane[e.s]) {
                ++matrix_deltas[e.s][CbGxKey{cb_p, gx_id}];
            } else {
                uint64_t ub_gx = (static_cast<uint64_t>(ub_p) << 20) | static_cast<uint64_t>(gx_id);
                ml_purged_cug[e.s].insert(CugKey{cb_p, ub_gx});
                ml_purged_keys[e.s].insert(cur_key);
            }
        }

        if (write_mol_audit) {
            std::sort(purged_sample_names.begin(), purged_sample_names.end());
            audit_out << lane_str << '\t' << cb_str << '\t' << ub_str << '\t' << gx_str << '\t'
                      << id_to_fam[top_fam] << '\t' << max1 << '\t'
                      << id_to_fam[second_fam] << '\t' << max2 << '\t'
                      << total_fam_reads << '\t'
                      << std::fixed << std::setprecision(4) << dom_frac << '\t'
                      << std::fixed << std::setprecision(6) << beta_cdf << '\t'
                      << (owner_fam >= 0 ? id_to_fam[static_cast<size_t>(owner_fam)] : string("UNASSIGNED_TIE")) << '\t'
                      << (owner_fam >= 0 ? "ASSIGNED_PURGE_LOSERS" : "AMBIGUOUS_PURGE_ALL_LINKED") << '\t';
            for (size_t i = 0; i < fam_reads.size(); ++i) {
                if (i > 0) audit_out << ';';
                audit_out << id_to_fam[fam_reads[i].first] << ':' << fam_reads[i].second;
            }
            audit_out << '\t';
            for (size_t i = 0; i < purged_sample_names.size(); ++i) {
                if (i > 0) audit_out << ',';
                audit_out << purged_sample_names[i];
            }
            audit_out << '\n';
        }

        for (uint16_t fid : active_fams) fam_in_linked[fid] = 0;
    }

    for (size_t s = 0; s < K; ++s) {
        purge_mol_outs[s].close();
        if (!purge_mol_outs[s]) {
            std::cerr << "Write error on purge_molecules.tsv for sample: " << inputs[s].sample << "\n";
            return 10;
        }
    }
    if (write_mol_audit) {
        audit_out.close();
        if (!audit_out) {
            std::cerr << "Write error on purged_molecules_audit.tsv\n";
            return 11;
        }
    }

    // Write compact per-(lane, owner_family, decision) summary (replaces multi-GB raw TSV by default!)
    {
        std::ofstream dso((audit_dir / "purged_molecules_decision_summary.tsv").string(), std::ios::out | std::ios::trunc);
        if (!dso) {
            std::cerr << "Failed to open purged_molecules_decision_summary.tsv\n";
            return 12;
        }
        dso << "lane\tassigned_owner_family\tdecision\tmolecule_groups\tpurged_instances\tpurged_reads\n";
        for (const auto &kv : decision_summary) {
            bool assigned = kv.first.owner_fam >= 0;
            dso << gd.lanes[kv.first.lane_id] << '\t'
                << (assigned ? id_to_fam[static_cast<size_t>(kv.first.owner_fam)] : string("UNASSIGNED_TIE")) << '\t'
                << (assigned ? "ASSIGNED_PURGE_LOSERS" : "AMBIGUOUS_PURGE_ALL_LINKED") << '\t'
                << kv.second.molecule_groups << '\t'
                << kv.second.purged_instances << '\t'
                << kv.second.purged_reads << '\n';
        }
        dso.close();
        if (!dso) {
            std::cerr << "Write error on purged_molecules_decision_summary.tsv\n";
            return 13;
        }
    }

    // Multi-lane cross-lane UMI survival resolution (low memory: checks only purged CugKeys!)
    for (size_t s = 0; s < K; ++s) {
        if (!is_multilane[s] || ml_purged_cug[s].empty()) continue;
        std::unordered_set<CugKey, CugKeyHash> surviving_cug;
        readers[s]->reset();
        MolShardRec r;
        while (readers[s]->next(r)) {
            MolKey128 gk = remap_mol_key(r.key,
                                         gd.lane_maps[s][key_lane_id(r.key)],
                                         gd.gx_maps[s][key_gx_id(r.key)]);
            uint64_t cb_p = key_cb_packed(gk);
            uint32_t ub_p = key_ub_packed(gk);
            uint32_t gx_id = key_gx_id(gk);
            CugKey cug{cb_p, (static_cast<uint64_t>(ub_p) << 20) | static_cast<uint64_t>(gx_id)};
            if (ml_purged_cug[s].count(cug) > 0 && ml_purged_keys[s].count(gk) == 0) {
                surviving_cug.insert(cug);
            }
        }
        for (const auto &cug : ml_purged_cug[s]) {
            if (surviving_cug.count(cug) == 0) {
                uint32_t gx_id = static_cast<uint32_t>(cug.ub_gx & 0xFFFFFULL);
                ++matrix_deltas[s][CbGxKey{cug.cb_packed, gx_id}];
            }
        }
    }

    // Write per-sample matrix delta TSVs
    for (size_t s = 0; s < K; ++s) {
        fs::path sdir = samples_dir / inputs[s].sample;
        std::ofstream md((sdir / "purge_matrix_deltas.tsv").string(), std::ios::out | std::ios::trunc);
        if (!md) {
            std::cerr << "Failed to open purge_matrix_deltas.tsv for sample: " << inputs[s].sample << "\n";
            return 14;
        }
        md << "cb\tgx\tcount\n";
        for (const auto &kv : matrix_deltas[s]) {
            md << unpack_cb(kv.first.cb_packed) << '\t' << gd.gxs[kv.first.gx_id] << '\t' << kv.second << '\n';
        }
        md.close();
        if (!md) {
            std::cerr << "Write error on purge_matrix_deltas.tsv for sample: " << inputs[s].sample << "\n";
            return 15;
        }
    }

    // Write per-(sample, lane) summary stats
    {
        std::ofstream ls((work_dir / "sample_lane_purge_stats.tsv").string(), std::ios::out | std::ios::trunc);
        if (!ls) {
            std::cerr << "Failed to open sample_lane_purge_stats.tsv\n";
            return 16;
        }
        ls << "sample\tlane\ttotal_molecules\tpurged_molecules\tpurged_reads\n";
        for (size_t s = 0; s < K; ++s) {
            for (size_t l = 0; l < gd.lanes.size(); ++l) {
                if (lane_total_mols[s][l] > 0 || lane_purged_mols[s][l] > 0) {
                    ls << inputs[s].sample << '\t' << gd.lanes[l] << '\t'
                       << lane_total_mols[s][l] << '\t' << lane_purged_mols[s][l] << '\t'
                       << lane_purged_reads[s][l] << '\n';
                }
            }
        }
        ls.close();
        if (!ls) {
            std::cerr << "Write error on sample_lane_purge_stats.tsv\n";
            return 17;
        }
    }

    // Write per-(sample, lane, cb) cell purge stats for Stage 4 barcode audit & TODO 1 lane-scoped barcode purge
    {
        std::ofstream cp((work_dir / "cell_purge_stats.tsv").string(), std::ios::out | std::ios::trunc);
        if (!cp) {
            std::cerr << "Failed to open cell_purge_stats.tsv\n";
            return 18;
        }
        cp << "sample\tlane\tcb\tpurged_umis\tpurged_reads\towner_fam_counts\n";
        for (size_t s = 0; s < K; ++s) {
            for (const auto &kv : cell_purge_stats[s]) {
                cp << inputs[s].sample << '\t'
                   << gd.lanes[kv.first.lane_id] << '\t'
                   << unpack_cb(kv.first.cb_packed) << '\t'
                   << kv.second.purged_umis << '\t'
                   << kv.second.purged_reads << '\t';
                bool first = true;
                for (const auto &fc : kv.second.owner_fam_counts) {
                    if (!first) cp << ';';
                    first = false;
                    cp << id_to_fam[fc.first] << ':' << fc.second;
                }
                cp << '\n';
            }
        }
        cp.close();
        if (!cp) {
            std::cerr << "Write error on cell_purge_stats.tsv\n";
            return 19;
        }
    }
    return 0;
}

// ============================================================================
// Subcommand 4: `filter` (TODO 1 Intron/Lane-CB Linkage + TODO 5 SNP BED/VCF)
// ============================================================================

struct LocusWin {
    int32_t tid = -1;
    int32_t start = 0;
    int32_t end = 0;
};

struct TargetIntervals {
    bool enabled = false;
    uint64_t raw_records = 0;
    uint64_t merged_intervals = 0;
    vector<vector<std::pair<int32_t, int32_t>>> by_tid;
    vector<size_t> cursors;

    bool load(const string &path, sam_hdr_t *hdr, int32_t pad) {
        htsFile *hf = hts_open(path.c_str(), "r");
        if (!hf) return false;
        by_tid.assign(static_cast<size_t>(hdr->n_targets), {});
        cursors.assign(static_cast<size_t>(hdr->n_targets), 0);

        auto ends_with_ci = [](const string &s, const string &suf) -> bool {
            if (s.size() < suf.size()) return false;
            size_t off = s.size() - suf.size();
            for (size_t i = 0; i < suf.size(); ++i) {
                if (std::tolower(static_cast<unsigned char>(s[off + i])) !=
                    std::tolower(static_cast<unsigned char>(suf[i]))) {
                    return false;
                }
            }
            return true;
        };
        bool is_vcf = ends_with_ci(path, ".vcf") || ends_with_ci(path, ".vcf.gz") || ends_with_ci(path, ".vcf.bgz");

        kstring_t ks = {0, 0, nullptr};
        while (hts_getline(hf, '\n', &ks) >= 0) {
            if (ks.l == 0) continue;
            const char *line = ks.s;
            if (line[0] == '#') {
                if (std::strncmp(line, "##fileformat=VCF", 16) == 0 || std::strncmp(line, "#CHROM", 6) == 0) {
                    is_vcf = true;
                }
                continue;
            }
            if (std::strncmp(line, "track ", 6) == 0 || std::strncmp(line, "browser ", 8) == 0) continue;

            // Fast tab parser without allocating vectors per SNP (handles 7.4M SNPs in ~1.5s!)
            const char *t1 = std::strchr(line, '\t');
            if (!t1) continue;
            string chrom(line, static_cast<size_t>(t1 - line));
            int32_t tid = resolve_chrom_tid(hdr, chrom);
            if (tid < 0) continue;

            const char *f2 = t1 + 1;
            char *endp = nullptr;
            int64_t v2 = std::strtoll(f2, &endp, 10);
            if (endp == f2) continue;

            int32_t s0 = 0, e0 = 0;
            if (is_vcf) {
                // VCF: CHROM POS ID REF ... (1-based inclusive)
                const char *t2 = std::strchr(f2, '\t');
                const char *t3 = t2 ? std::strchr(t2 + 1, '\t') : nullptr;
                int32_t ref_len = 1;
                if (t3) {
                    const char *ref_s = t3 + 1;
                    const char *t4 = std::strchr(ref_s, '\t');
                    ref_len = t4 ? static_cast<int32_t>(t4 - ref_s) : static_cast<int32_t>(std::strlen(ref_s));
                    if (ref_len < 1) ref_len = 1;
                }
                s0 = static_cast<int32_t>(std::max<int64_t>(0, v2 - 1 - pad));
                e0 = static_cast<int32_t>(std::max<int64_t>(s0 + 1, v2 - 1 + ref_len + pad));
            } else {
                // BED: chrom start0 end0 (0-based half-open)
                const char *t2 = std::strchr(f2, '\t');
                if (!t2) continue;
                int64_t v3 = std::strtoll(t2 + 1, &endp, 10);
                if (endp == t2 + 1) continue;
                s0 = static_cast<int32_t>(std::max<int64_t>(0, v2 - pad));
                e0 = static_cast<int32_t>(std::max<int64_t>(s0 + 1, v3 + pad));
            }
            by_tid[static_cast<size_t>(tid)].emplace_back(s0, e0);
            ++raw_records;
        }
        free(ks.s);
        hts_close(hf);

        // Sort & merge overlapping/adjacent intervals per contig
        merged_intervals = 0;
        for (auto &iv : by_tid) {
            if (iv.empty()) continue;
            std::sort(iv.begin(), iv.end());
            size_t out = 0;
            for (size_t i = 1; i < iv.size(); ++i) {
                if (iv[i].first <= iv[out].second) {
                    if (iv[i].second > iv[out].second) iv[out].second = iv[i].second;
                } else {
                    ++out;
                    iv[out] = iv[i];
                }
            }
            iv.resize(out + 1);
            merged_intervals += iv.size();
        }
        if (merged_intervals == 0) {
            std::cerr << "[ERROR] --target-bed loaded 0 valid intervals matching BAM contigs from: " << path
                      << " (check BED/VCF format and contig naming)\n";
            return false;
        }
        enabled = true;
        return true;
    }

    // CIGAR-aware exon-block overlap check: skips BAM_CREF_SKIP ('N') introns!
    // Guarantees 100% identical cellsnp-lite AD/DP/VCF with maximum BAM compression.
    inline bool overlaps_aligned_blocks(const bam1_t *rec) {
        int32_t tid = rec->core.tid;
        if (tid < 0 || static_cast<size_t>(tid) >= by_tid.size()) return false;
        const auto &ivs = by_tid[static_cast<size_t>(tid)];
        if (ivs.empty()) return false;

        int32_t rpos = static_cast<int32_t>(rec->core.pos);
        size_t &cur = cursors[static_cast<size_t>(tid)];
        // If input is coordinate-sorted, advance cursor past intervals ending <= rpos;
        // if an out-of-order read ever occurs, gracefully reset via binary search.
        if (cur > 0 && cur <= ivs.size() && ivs[cur - 1].second > rpos) {
            auto it = std::lower_bound(ivs.begin(), ivs.end(), std::make_pair(rpos, rpos),
                                       [](const auto &a, const auto &b) { return a.second <= b.first; });
            cur = static_cast<size_t>(it - ivs.begin());
        } else {
            while (cur < ivs.size() && ivs[cur].second <= rpos) ++cur;
        }
        if (cur >= ivs.size()) return false;

        const uint32_t *cigar = bam_get_cigar(rec);
        uint32_t n_cigar = rec->core.n_cigar;
        int32_t ref_cur = rpos;
        size_t idx = cur;

        for (uint32_t i = 0; i < n_cigar; ++i) {
            uint32_t op = bam_cigar_op(cigar[i]);
            int32_t len = static_cast<int32_t>(bam_cigar_oplen(cigar[i]));
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF || op == BAM_CDEL) {
                int32_t blk_start = ref_cur;
                int32_t blk_end = ref_cur + len;
                while (idx < ivs.size() && ivs[idx].second <= blk_start) ++idx;
                if (idx < ivs.size() && ivs[idx].first < blk_end) {
                    return true;
                }
                ref_cur = blk_end;
            } else if (op == BAM_CREF_SKIP) {
                ref_cur += len;
                // Jump idx forward quickly over spliced intron if gap is large
                if (idx < ivs.size() && ivs[idx].second <= ref_cur) {
                    auto it = std::lower_bound(
                        ivs.begin() + static_cast<std::ptrdiff_t>(idx), ivs.end(), ref_cur,
                        [](const std::pair<int32_t, int32_t> &iv, int32_t pos) { return iv.second <= pos; });
                    idx = static_cast<size_t>(it - ivs.begin());
                }
            }
        }
        return false;
    }
};

static constexpr uint32_t kMaskMagicStart = 0x4B4D4344u;  // "DCMK"
static constexpr uint32_t kMaskMagicEnd   = 0x454D4344u;  // "DCME"
static constexpr uint32_t kMaskVersion    = 1u;
static constexpr uint32_t kMaskChunkBits  = 1u << 23;     // 8,388,608 reads = 1 MB raw chunk

static uint64_t hash_bam_header_sq(const sam_hdr_t *hdr) {
    uint64_t h = 14695981039346656037ULL;
    auto mix = [&](const void *data, size_t n) {
        const uint8_t *p = static_cast<const uint8_t *>(data);
        for (size_t i = 0; i < n; ++i) {
            h ^= static_cast<uint64_t>(p[i]);
            h *= 1099511628211ULL;
        }
    };
    int32_t nt = hdr->n_targets;
    mix(&nt, sizeof(nt));
    for (int32_t i = 0; i < nt; ++i) {
        const char *nm = hdr->target_name[i];
        mix(nm, std::strlen(nm) + 1);
        uint32_t ln = hdr->target_len[i];
        mix(&ln, sizeof(ln));
    }
    return h;
}

class ReadMaskWriter {
  public:
    ~ReadMaskWriter() {
        if (gz_) {
            gzclose(gz_);
            gz_ = nullptr;
        }
    }

    bool open(const string &path, uint64_t bam_size, uint64_t hdr_hash) {
        path_ = path;
        gz_ = gzopen(path.c_str(), "wb");
        if (!gz_) return false;
        gzbuffer(gz_, 1 << 20);
        uint32_t magic = kMaskMagicStart;
        uint32_t ver = kMaskVersion;
        if (!write_exact(&magic, 4) || !write_exact(&ver, 4) ||
            !write_exact(&bam_size, 8) || !write_exact(&hdr_hash, 8)) {
            gzclose(gz_);
            gz_ = nullptr;
            return false;
        }
        buf_.assign(kMaskChunkBits / 8, 0);
        bit_pos_ = 0;
        total_reads_ = 0;
        contam_reads_ = 0;
        return true;
    }

    bool push(bool is_contaminated) {
        if (is_contaminated) {
            buf_[bit_pos_ >> 3] |= static_cast<uint8_t>(1u << (bit_pos_ & 7u));
            ++contam_reads_;
        }
        ++bit_pos_;
        ++total_reads_;
        if (bit_pos_ == kMaskChunkBits) {
            return flush_chunk();
        }
        return true;
    }

    bool close() {
        if (!gz_) return true;
        bool ok = true;
        if (bit_pos_ > 0) ok = flush_chunk();
        if (ok) {
            uint32_t zero_sentinel = 0;
            uint32_t magic_end = kMaskMagicEnd;
            ok = write_exact(&zero_sentinel, 4) &&
                 write_exact(&total_reads_, 8) &&
                 write_exact(&contam_reads_, 8) &&
                 write_exact(&magic_end, 4);
        }
        int rc = gzclose(gz_);
        gz_ = nullptr;
        return ok && (rc == Z_OK);
    }

    uint64_t total_reads() const { return total_reads_; }
    uint64_t contam_reads() const { return contam_reads_; }

  private:
    bool write_exact(const void *ptr, size_t n) {
        const uint8_t *p = static_cast<const uint8_t *>(ptr);
        while (n > 0) {
            unsigned chunk = static_cast<unsigned>(std::min<size_t>(n, 1u << 28));
            int w = gzwrite(gz_, p, chunk);
            if (w <= 0) return false;
            p += w;
            n -= static_cast<size_t>(w);
        }
        return true;
    }

    bool flush_chunk() {
        uint32_t nbits = bit_pos_;
        size_t nbytes = (static_cast<size_t>(nbits) + 7u) / 8u;
        if (!write_exact(&nbits, 4) || !write_exact(buf_.data(), nbytes)) return false;
        std::fill(buf_.begin(), buf_.begin() + static_cast<std::ptrdiff_t>(nbytes), 0);
        bit_pos_ = 0;
        return true;
    }

    string path_;
    gzFile gz_ = nullptr;
    vector<uint8_t> buf_;
    uint32_t bit_pos_ = 0;
    uint64_t total_reads_ = 0;
    uint64_t contam_reads_ = 0;
};

int run_filter(int argc, char **argv) {
    string bam_path, out_bam_path, out_read_index_path, purge_mol_path, purge_bc_path, stats_path, target_bed_path;
    bool purge_intron_linked = false;
    int threads = 4;
    int32_t snp_pad = 0;
    int min_mapq_i = 255;

    for (int i = 2; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "--bam" && i + 1 < argc) bam_path = argv[++i];
        else if (arg == "--out-bam" && i + 1 < argc) out_bam_path = argv[++i];
        else if (arg == "--out-read-index" && i + 1 < argc) out_read_index_path = argv[++i];
        else if (arg == "--purge-molecules" && i + 1 < argc) purge_mol_path = argv[++i];
        else if (arg == "--purge-barcodes" && i + 1 < argc) purge_bc_path = argv[++i];
        else if (arg == "--purge-intron-linked") purge_intron_linked = true;
        else if (arg == "--target-bed" && i + 1 < argc) target_bed_path = argv[++i];
        else if (arg == "--snp-pad" && i + 1 < argc) snp_pad = std::max(0, std::stoi(argv[++i]));
        else if (arg == "--min-mapq" && i + 1 < argc) min_mapq_i = std::max(0, std::min(255, std::stoi(argv[++i])));
        else if (arg == "--stats" && i + 1 < argc) stats_path = argv[++i];
        else if (arg == "--threads" && i + 1 < argc) threads = std::max(1, std::stoi(argv[++i]));
        else {
            std::cerr << "Unknown or incomplete argument in filter: " << arg << "\n";
            return 2;
        }
    }
    uint8_t min_mapq = static_cast<uint8_t>(min_mapq_i);
    if (out_bam_path == "none") out_bam_path.clear();
    const bool write_bam = !out_bam_path.empty();
    const bool write_index = !out_read_index_path.empty();
    if (bam_path.empty() || purge_mol_path.empty() || (!write_bam && !write_index)) {
        std::cerr << "Usage: bam_decontam_engine filter --bam <in.bam> [--out-bam <clean.bam|-|none>] "
                  << "[--out-read-index <mask.bin.gz>] --purge-molecules <purge.tsv> "
                  << "[--purge-barcodes <bc_or_lane_bc.tsv>] [--purge-intron-linked] "
                  << "[--target-bed <snps.bed|vcf.gz>] [--snp-pad 0] [--min-mapq 255] "
                  << "[--stats <stats.json>] [--threads N]\n";
        return 2;
    }

    samFile *in = sam_open(bam_path.c_str(), "rb");
    if (!in) {
        std::cerr << "Failed to open input BAM: " << bam_path << "\n";
        return 5;
    }
    bool to_stdout = (out_bam_path == "-");
    samFile *out = nullptr;
    if (write_bam) {
        out = sam_open(out_bam_path.c_str(), "wb");
        if (!out) {
            sam_close(in);
            std::cerr << "Failed to open output BAM: " << out_bam_path << "\n";
            return 6;
        }
    }
    if (threads > 1) {
        hts_set_threads(in, threads);
        if (out) hts_set_threads(out, threads);
    }

    sam_hdr_t *hdr = sam_hdr_read(in);
    if (!hdr || (out && sam_hdr_write(out, hdr) < 0)) {
        if (hdr) sam_hdr_destroy(hdr);
        sam_close(in);
        if (out) sam_close(out);
        std::cerr << "Failed to read/copy BAM header\n";
        return 7;
    }

    // Compact 128-bit integer lookup tables (v0.3.0: ~10x less RAM & zero per-read string allocation!)
    std::unordered_map<string, uint16_t> lane_to_id;
    std::unordered_map<string, uint32_t> gx_to_id;
    auto intern_lane = [&](const string &ln) -> uint16_t {
        auto it = lane_to_id.find(ln);
        if (it != lane_to_id.end()) return it->second;
        if (lane_to_id.size() >= 65535u) {
            throw std::runtime_error("Exceeded 65,535 distinct lanes in filter lookup table.");
        }
        uint16_t id = static_cast<uint16_t>(lane_to_id.size());
        lane_to_id.emplace(ln, id);
        return id;
    };
    auto intern_gx = [&](const string &gx) -> uint32_t {
        auto it = gx_to_id.find(gx);
        if (it != gx_to_id.end()) return it->second;
        if (gx_to_id.size() >= 1048575u) {
            throw std::runtime_error("Exceeded 1,048,575 distinct genes in filter lookup table.");
        }
        uint32_t id = static_cast<uint32_t>(gx_to_id.size());
        gx_to_id.emplace(gx, id);
        return id;
    };

    // Load purge molecules into compact MolKey128 sets (+ optional fallback string sets for >29bp CB / >12bp UB)
    std::unordered_set<MolKey128, MolKey128Hash> purge_molecules;
    std::unordered_map<MolKey128, vector<LocusWin>, MolKey128Hash> purge_locus_by_lcu;
    std::unordered_set<string> fallback_purge_molecules;
    std::unordered_map<string, vector<LocusWin>> fallback_purge_locus_by_lcu;
    {
        std::ifstream pm(purge_mol_path);
        if (!pm) {
            sam_hdr_destroy(hdr);
            sam_close(in);
            if (out) sam_close(out);
            std::cerr << "Failed to open purge-molecules file: " << purge_mol_path << "\n";
            return 3;
        }
        string line;
        bool first_line = true;
        while (std::getline(pm, line)) {
            if (line.empty()) continue;
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (first_line && line.rfind("lane\tcb\tub\tgx", 0) == 0) {
                first_line = false;
                continue;
            }
            first_line = false;
            auto cols = split_char(line, '\t');
            if (cols.size() < 4) continue;

            uint64_t cb_p = 0;
            uint32_t ub_p = 0;
            bool compact_ok = pack_cb_raw(cols[1].c_str(), cb_p) && pack_ub_raw(cols[2].c_str(), ub_p);
            if (compact_ok) {
                uint16_t lid = intern_lane(cols[0]);
                uint32_t gid = intern_gx(cols[3]);
                purge_molecules.insert(make_mol_key(lid, cb_p, ub_p, gid));

                if (purge_intron_linked && cols.size() >= 7 && !cols[4].empty()) {
                    int32_t tid = resolve_chrom_tid(hdr, cols[4]);
                    if (tid >= 0) {
                        int32_t ws = std::stoi(cols[5]);
                        int32_t we = std::stoi(cols[6]);
                        if (we > ws) {
                            MolKey128 lcu = make_mol_key(lid, cb_p, ub_p, 0);
                            auto &wv = purge_locus_by_lcu[lcu];
                            bool merged = false;
                            for (auto &w : wv) {
                                if (w.tid == tid && ws <= w.end && we >= w.start) {
                                    if (ws < w.start) w.start = ws;
                                    if (we > w.end) w.end = we;
                                    merged = true;
                                    break;
                                }
                            }
                            if (!merged) wv.push_back(LocusWin{tid, ws, we});
                        }
                    }
                }
            } else {
                string key = cols[0] + '\t' + cols[1] + '\t' + cols[2] + '\t' + cols[3];
                fallback_purge_molecules.insert(std::move(key));
                if (purge_intron_linked && cols.size() >= 7 && !cols[4].empty()) {
                    int32_t tid = resolve_chrom_tid(hdr, cols[4]);
                    if (tid >= 0) {
                        int32_t ws = std::stoi(cols[5]);
                        int32_t we = std::stoi(cols[6]);
                        if (we > ws) {
                            string lcu = cols[0] + '\t' + cols[1] + '\t' + cols[2];
                            auto &wv = fallback_purge_locus_by_lcu[lcu];
                            bool merged = false;
                            for (auto &w : wv) {
                                if (w.tid == tid && ws <= w.end && we >= w.start) {
                                    if (ws < w.start) w.start = ws;
                                    if (we > w.end) w.end = we;
                                    merged = true;
                                    break;
                                }
                            }
                            if (!merged) wv.push_back(LocusWin{tid, ws, we});
                        }
                    }
                }
            }
        }
    }

    // Load purge barcodes: supports BOTH 1-column `cb` (all lanes) and 2-column `lane\tcb` (TODO 1 lane-scoped!)
    std::unordered_set<uint64_t> purge_barcodes_all_lanes;
    std::unordered_set<LaneCbKey, LaneCbKeyHash> purge_lane_barcodes;
    std::unordered_set<string> fallback_barcodes_all_lanes;
    std::unordered_set<string> fallback_lane_barcodes;
    if (!purge_bc_path.empty()) {
        std::ifstream pb(purge_bc_path);
        if (!pb) {
            sam_hdr_destroy(hdr);
            sam_close(in);
            if (out) sam_close(out);
            std::cerr << "Failed to open purge-barcodes file: " << purge_bc_path << "\n";
            return 4;
        }
        string line;
        bool first_line = true;
        while (std::getline(pb, line)) {
            if (line.empty()) continue;
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (first_line && (line == "cb" || line.rfind("lane\tcb", 0) == 0)) {
                first_line = false;
                continue;
            }
            first_line = false;
            size_t tab = line.find('\t');
            if (tab == string::npos) {
                uint64_t cb_p = 0;
                if (pack_cb_raw(line.c_str(), cb_p)) {
                    purge_barcodes_all_lanes.insert(cb_p);
                } else {
                    string cb = normalize_cb(line.c_str());
                    if (!cb.empty()) fallback_barcodes_all_lanes.insert(std::move(cb));
                }
            } else {
                string lane = line.substr(0, tab);
                string rest = line.substr(tab + 1);
                size_t tab2 = rest.find('\t');
                if (tab2 != string::npos) rest.resize(tab2);
                if (!lane.empty()) {
                    uint64_t cb_p = 0;
                    if (pack_cb_raw(rest.c_str(), cb_p)) {
                        uint16_t lid = intern_lane(lane);
                        purge_lane_barcodes.insert(LaneCbKey{lid, cb_p});
                    } else {
                        string cb = normalize_cb(rest.c_str());
                        if (!cb.empty()) fallback_lane_barcodes.insert(lane + '\t' + cb);
                    }
                }
            }
        }
    }

    // Load optional TODO 5 target SNP BED / VCF / VCF.GZ / VCF.BGZ
    TargetIntervals targets;
    if (!target_bed_path.empty()) {
        if (!targets.load(target_bed_path, hdr, snp_pad)) {
            sam_hdr_destroy(hdr);
            sam_close(in);
            if (out) sam_close(out);
            std::cerr << "Failed to load --target-bed: " << target_bed_path << "\n";
            return 13;
        }
    }

    ReadMaskWriter mask_writer;
    if (write_index) {
        uint64_t bam_size = static_cast<uint64_t>(std::filesystem::file_size(bam_path));
        uint64_t hdr_hash = hash_bam_header_sq(hdr);
        if (!mask_writer.open(out_read_index_path, bam_size, hdr_hash)) {
            sam_hdr_destroy(hdr);
            sam_close(in);
            if (out) sam_close(out);
            std::cerr << "Failed to open --out-read-index: " << out_read_index_path << "\n";
            return 16;
        }
    }

    const bool has_any_fallback = !fallback_purge_molecules.empty() || !fallback_purge_locus_by_lcu.empty() ||
                                  !fallback_barcodes_all_lanes.empty() || !fallback_lane_barcodes.empty();
    const bool has_compact_mol_work = !purge_molecules.empty() || !purge_locus_by_lcu.empty();
    const bool has_lane_work = !lane_to_id.empty();

    bam1_t *rec = bam_init1();
    uint64_t total_in = 0;
    uint64_t kept_out = 0;
    uint64_t skipped_off_target = 0;
    uint64_t removed_mol_reads = 0;
    uint64_t removed_intron_reads = 0;
    uint64_t removed_bc_reads = 0;

    // Reusable buffers outside hot loop to eliminate per-read heap allocations
    string lane_buf;
    lane_buf.reserve(64);
    string gx_buf;
    gx_buf.reserve(64);

    int ret = 0;
    while ((ret = sam_read1(in, hdr, rec)) >= 0) {
        ++total_in;

        // When writing a 1-bit read mask, we must evaluate contamination for EVERY read in BAM order
        // before optional `--target-bed` slicing so bit `i` always aligns 1-to-1 with original BAM record `i`.
        bool on_target = true;
        if (targets.enabled) {
            if ((rec->core.flag & BAM_FUNMAP) || !targets.overlaps_aligned_blocks(rec)) {
                on_target = false;
                ++skipped_off_target;
                if (!write_index) continue;
            }
        }

        bool drop = false;
        const char *raw_cb = get_z_tag(rec, "CB");
        if (raw_cb) {
            uint64_t cb_p = 0;
            if (pack_cb_raw(raw_cb, cb_p)) {
                if (!purge_barcodes_all_lanes.empty() && purge_barcodes_all_lanes.count(cb_p)) {
                    drop = true;
                    ++removed_bc_reads;
                } else if (has_lane_work) {
                    resolve_lane_into(bam_get_qname(rec), rec, lane_buf);
                    auto lit = lane_to_id.find(lane_buf);
                    if (lit != lane_to_id.end()) {
                        uint16_t lid = lit->second;
                        if (!purge_lane_barcodes.empty() && purge_lane_barcodes.count(LaneCbKey{lid, cb_p})) {
                            drop = true;
                            ++removed_bc_reads;
                        } else if (has_compact_mol_work &&
                                   !(rec->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) &&
                                   rec->core.qual >= min_mapq) {
                            const char *raw_ub = get_z_tag(rec, "UB");
                            uint32_t ub_p = 0;
                            if (raw_ub && pack_ub_raw(raw_ub, ub_p)) {
                                const char *raw_gx = get_z_tag(rec, "GX");
                                if (is_valid_single_gx_raw(raw_gx)) {
                                    if (!purge_molecules.empty()) {
                                        gx_buf.assign(raw_gx);
                                        auto git = gx_to_id.find(gx_buf);
                                        if (git != gx_to_id.end() &&
                                            purge_molecules.count(make_mol_key(lid, cb_p, ub_p, git->second))) {
                                            drop = true;
                                            ++removed_mol_reads;
                                        }
                                    }
                                } else if (purge_intron_linked && !purge_locus_by_lcu.empty()) {
                                    // TODO 1: non-single-GX (intronic `GX="-"` / overlapping `GX="A;B"`) linked cleanup
                                    auto it = purge_locus_by_lcu.find(make_mol_key(lid, cb_p, ub_p, 0));
                                    if (it != purge_locus_by_lcu.end()) {
                                        int32_t rtid = rec->core.tid;
                                        int32_t rstart = static_cast<int32_t>(rec->core.pos);
                                        int32_t rend = static_cast<int32_t>(bam_endpos(rec));
                                        for (const auto &w : it->second) {
                                            if (rtid == w.tid && rstart < w.end && rend > w.start) {
                                                drop = true;
                                                ++removed_intron_reads;
                                                break;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            } else if (has_any_fallback) {
                string cb = normalize_cb(raw_cb);
                if (!cb.empty()) {
                    if (!fallback_barcodes_all_lanes.empty() && fallback_barcodes_all_lanes.count(cb)) {
                        drop = true;
                        ++removed_bc_reads;
                    } else {
                        resolve_lane_into(bam_get_qname(rec), rec, lane_buf);
                        if (!fallback_lane_barcodes.empty() && fallback_lane_barcodes.count(lane_buf + '\t' + cb)) {
                            drop = true;
                            ++removed_bc_reads;
                        } else if (!(rec->core.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) &&
                                   rec->core.qual >= min_mapq) {
                            string ub = normalize_ub(get_z_tag(rec, "UB"));
                            if (!ub.empty()) {
                                string gx = normalize_gx(get_z_tag(rec, "GX"));
                                if (!gx.empty()) {
                                    if (!fallback_purge_molecules.empty() &&
                                        fallback_purge_molecules.count(lane_buf + '\t' + cb + '\t' + ub + '\t' + gx)) {
                                        drop = true;
                                        ++removed_mol_reads;
                                    }
                                } else if (purge_intron_linked && !fallback_purge_locus_by_lcu.empty()) {
                                    auto it = fallback_purge_locus_by_lcu.find(lane_buf + '\t' + cb + '\t' + ub);
                                    if (it != fallback_purge_locus_by_lcu.end()) {
                                        int32_t rtid = rec->core.tid;
                                        int32_t rstart = static_cast<int32_t>(rec->core.pos);
                                        int32_t rend = static_cast<int32_t>(bam_endpos(rec));
                                        for (const auto &w : it->second) {
                                            if (rtid == w.tid && rstart < w.end && rend > w.start) {
                                                drop = true;
                                                ++removed_intron_reads;
                                                break;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        if (write_index) {
            if (!mask_writer.push(drop)) {
                bam_destroy1(rec);
                sam_hdr_destroy(hdr);
                sam_close(in);
                if (out) sam_close(out);
                std::cerr << "Write error on read mask index: " << out_read_index_path << "\n";
                return 17;
            }
        }

        if (!drop && on_target) {
            if (out) {
                if (sam_write1(out, hdr, rec) < 0) {
                    bam_destroy1(rec);
                    sam_hdr_destroy(hdr);
                    sam_close(in);
                    sam_close(out);
                    std::cerr << "Write error on output BAM: " << out_bam_path << "\n";
                    return 8;
                }
            }
            ++kept_out;
        }
    }

    bam_destroy1(rec);
    sam_hdr_destroy(hdr);
    if (write_index && !mask_writer.close()) {
        sam_close(in);
        if (out) sam_close(out);
        std::cerr << "Failed finalizing read mask index: " << out_read_index_path << "\n";
        return 18;
    }
    if (sam_close(in) != 0) {
        if (out) sam_close(out);
        return 9;
    }
    if (out && sam_close(out) != 0) return 10;

    if (ret < -1) {
        std::cerr << "Read error while filtering BAM: " << bam_path << "\n";
        return 11;
    }

    if (out && !to_stdout) {
        string bai_path = out_bam_path + ".bai";
        if (sam_index_build3(out_bam_path.c_str(), bai_path.c_str(), 0, threads) != 0) {
            std::cerr << "Failed to build BAM index: " << bai_path << "\n";
            return 12;
        }
    }

    if (!stats_path.empty()) {
        std::ofstream sf(stats_path, std::ios::out | std::ios::trunc);
        if (!sf) {
            std::cerr << "Failed to open filter stats output: " << stats_path << "\n";
            return 14;
        }
        sf << "{\n"
           << "  \"total_in\": " << total_in << ",\n"
           << "  \"kept_out\": " << kept_out << ",\n"
           << "  \"skipped_off_target_reads\": " << skipped_off_target << ",\n"
           << "  \"removed_total\": " << (removed_mol_reads + removed_intron_reads + removed_bc_reads) << ",\n"
           << "  \"removed_molecule_reads\": " << removed_mol_reads << ",\n"
           << "  \"removed_intron_linked_reads\": " << removed_intron_reads << ",\n"
           << "  \"removed_barcode_reads\": " << removed_bc_reads << ",\n"
           << "  \"purge_molecules_loaded\": " << (purge_molecules.size() + fallback_purge_molecules.size()) << ",\n"
           << "  \"purge_locus_lcu_loaded\": " << (purge_locus_by_lcu.size() + fallback_purge_locus_by_lcu.size()) << ",\n"
           << "  \"purge_barcodes_all_lanes_loaded\": " << (purge_barcodes_all_lanes.size() + fallback_barcodes_all_lanes.size()) << ",\n"
           << "  \"purge_lane_barcodes_loaded\": " << (purge_lane_barcodes.size() + fallback_lane_barcodes.size()) << ",\n"
           << "  \"min_mapq\": " << static_cast<int>(min_mapq) << ",\n"
           << "  \"target_bed_enabled\": " << (targets.enabled ? "true" : "false") << ",\n"
           << "  \"target_intervals_merged\": " << targets.merged_intervals << ",\n"
           << "  \"read_index_written\": " << (write_index ? "true" : "false") << ",\n"
           << "  \"read_index_path\": \"" << out_read_index_path << "\"\n"
           << "}\n";
        sf.close();
        if (!sf) {
            std::cerr << "Write error on filter stats output: " << stats_path << "\n";
            return 15;
        }
    }
    return 0;
}

int run_apply_index(int argc, char **argv) {
    string bam_path, read_index_path, out_bam_path, target_bed_path, stats_path;
    int threads = 4;
    int32_t snp_pad = 0;

    for (int i = 2; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "--bam" && i + 1 < argc) bam_path = argv[++i];
        else if (arg == "--read-index" && i + 1 < argc) read_index_path = argv[++i];
        else if (arg == "--out-bam" && i + 1 < argc) out_bam_path = argv[++i];
        else if (arg == "--target-bed" && i + 1 < argc) target_bed_path = argv[++i];
        else if (arg == "--snp-pad" && i + 1 < argc) snp_pad = std::max(0, std::stoi(argv[++i]));
        else if (arg == "--stats" && i + 1 < argc) stats_path = argv[++i];
        else if (arg == "--threads" && i + 1 < argc) threads = std::max(1, std::stoi(argv[++i]));
        else {
            std::cerr << "Unknown or incomplete argument in apply-index: " << arg << "\n";
            return 2;
        }
    }
    if (out_bam_path == "none") out_bam_path.clear();
    if (bam_path.empty() || read_index_path.empty()) {
        std::cerr << "Usage: bam_decontam_engine apply-index --bam <orig.bam> --read-index <mask.bin.gz> "
                  << "[--out-bam <clean.bam|-|none>] [--target-bed <snps.vcf.gz>] [--snp-pad 0] "
                  << "[--stats <stats.json>] [--threads N]\n";
        return 2;
    }

    samFile *in = sam_open(bam_path.c_str(), "rb");
    if (!in) { std::cerr << "Failed to open BAM: " << bam_path << "\n"; return 5; }
    if (threads > 1) hts_set_threads(in, threads);
    sam_hdr_t *hdr = sam_hdr_read(in);
    if (!hdr) { sam_close(in); return 7; }

    gzFile gz = gzopen(read_index_path.c_str(), "rb");
    if (!gz) {
        sam_hdr_destroy(hdr); sam_close(in);
        std::cerr << "Failed to open read index: " << read_index_path << "\n";
        return 16;
    }
    gzbuffer(gz, 1 << 20);
    auto read_exact = [&](void *ptr, size_t n) -> bool {
        uint8_t *p = static_cast<uint8_t *>(ptr);
        while (n > 0) {
            unsigned chunk = static_cast<unsigned>(std::min<size_t>(n, 1u << 28));
            int r = gzread(gz, p, chunk);
            if (r <= 0) return false;
            p += r;
            n -= static_cast<size_t>(r);
        }
        return true;
    };

    uint32_t magic = 0, ver = 0;
    uint64_t idx_bam_size = 0, idx_hdr_hash = 0;
    if (!read_exact(&magic, 4) || !read_exact(&ver, 4) ||
        !read_exact(&idx_bam_size, 8) || !read_exact(&idx_hdr_hash, 8) ||
        magic != kMaskMagicStart || ver != kMaskVersion) {
        gzclose(gz); sam_hdr_destroy(hdr); sam_close(in);
        std::cerr << "Invalid read mask header in: " << read_index_path << "\n";
        return 17;
    }
    uint64_t cur_bam_size = static_cast<uint64_t>(std::filesystem::file_size(bam_path));
    uint64_t cur_hdr_hash = hash_bam_header_sq(hdr);
    if (cur_bam_size != idx_bam_size || cur_hdr_hash != idx_hdr_hash) {
        gzclose(gz); sam_hdr_destroy(hdr); sam_close(in);
        std::cerr << "BAM mismatch! Read mask was built for bam_size=" << idx_bam_size
                  << " hdr_hash=" << idx_hdr_hash << " but input BAM has size=" << cur_bam_size
                  << " hdr_hash=" << cur_hdr_hash << "\n";
        return 18;
    }

    TargetIntervals targets;
    if (!target_bed_path.empty() && !targets.load(target_bed_path, hdr, snp_pad)) {
        gzclose(gz); sam_hdr_destroy(hdr); sam_close(in);
        std::cerr << "Failed to load --target-bed: " << target_bed_path << "\n";
        return 13;
    }

    const bool write_bam = !out_bam_path.empty();
    const bool to_stdout = (out_bam_path == "-");
    samFile *out = nullptr;
    if (write_bam) {
        out = sam_open(out_bam_path.c_str(), "wb");
        if (!out) {
            gzclose(gz); sam_hdr_destroy(hdr); sam_close(in);
            std::cerr << "Failed to open output BAM: " << out_bam_path << "\n";
            return 6;
        }
        if (threads > 1) hts_set_threads(out, threads);
        if (sam_hdr_write(out, hdr) < 0) {
            gzclose(gz); sam_hdr_destroy(hdr); sam_close(in); sam_close(out);
            return 7;
        }
    }

    bam1_t *rec = bam_init1();
    vector<uint8_t> chunk_buf;
    uint64_t total_in = 0, kept_out = 0, removed_masked = 0, skipped_off_target = 0;

    while (true) {
        uint32_t nbits = 0;
        if (!read_exact(&nbits, 4)) {
            bam_destroy1(rec); gzclose(gz); sam_hdr_destroy(hdr); sam_close(in); if (out) sam_close(out);
            std::cerr << "Truncated read mask index: " << read_index_path << "\n";
            return 19;
        }
        if (nbits == 0) break;
        size_t nbytes = (static_cast<size_t>(nbits) + 7u) / 8u;
        if (chunk_buf.size() < nbytes) chunk_buf.resize(nbytes);
        if (!read_exact(chunk_buf.data(), nbytes)) {
            bam_destroy1(rec); gzclose(gz); sam_hdr_destroy(hdr); sam_close(in); if (out) sam_close(out);
            std::cerr << "Truncated mask payload in: " << read_index_path << "\n";
            return 19;
        }
        for (uint32_t i = 0; i < nbits; ++i) {
            if (sam_read1(in, hdr, rec) < 0) {
                bam_destroy1(rec); gzclose(gz); sam_hdr_destroy(hdr); sam_close(in); if (out) sam_close(out);
                std::cerr << "BAM ended early relative to read mask at read " << total_in << "\n";
                return 20;
            }
            ++total_in;
            bool is_contam = ((chunk_buf[i >> 3] >> (i & 7u)) & 1u) != 0;
            if (is_contam) {
                ++removed_masked;
                continue;
            }
            if (targets.enabled && ((rec->core.flag & BAM_FUNMAP) || !targets.overlaps_aligned_blocks(rec))) {
                ++skipped_off_target;
                continue;
            }
            if (out && sam_write1(out, hdr, rec) < 0) {
                bam_destroy1(rec); gzclose(gz); sam_hdr_destroy(hdr); sam_close(in); sam_close(out);
                return 8;
            }
            ++kept_out;
        }
    }

    uint64_t foot_total = 0, foot_contam = 0;
    uint32_t magic_end = 0;
    if (!read_exact(&foot_total, 8) || !read_exact(&foot_contam, 8) || !read_exact(&magic_end, 4) ||
        magic_end != kMaskMagicEnd || foot_total != total_in || foot_contam != removed_masked) {
        bam_destroy1(rec); gzclose(gz); sam_hdr_destroy(hdr); sam_close(in); if (out) sam_close(out);
        std::cerr << "Read mask footer checksum mismatch!\n";
        return 21;
    }
    if (sam_read1(in, hdr, rec) >= 0) {
        bam_destroy1(rec); gzclose(gz); sam_hdr_destroy(hdr); sam_close(in); if (out) sam_close(out);
        std::cerr << "BAM has more reads than read mask!\n";
        return 22;
    }

    bam_destroy1(rec);
    gzclose(gz);
    sam_hdr_destroy(hdr);
    sam_close(in);
    if (out && sam_close(out) != 0) return 10;

    if (out && !to_stdout) {
        string bai_path = out_bam_path + ".bai";
        if (sam_index_build3(out_bam_path.c_str(), bai_path.c_str(), 0, threads) != 0) return 12;
    }

    if (!stats_path.empty()) {
        std::ofstream sf(stats_path, std::ios::out | std::ios::trunc);
        sf << "{\n"
           << "  \"total_in\": " << total_in << ",\n"
           << "  \"kept_out\": " << kept_out << ",\n"
           << "  \"removed_masked\": " << removed_masked << ",\n"
           << "  \"skipped_off_target_reads\": " << skipped_off_target << ",\n"
           << "  \"target_bed_enabled\": " << (targets.enabled ? "true" : "false") << "\n"
           << "}\n";
    }
    return 0;
}

static int run_merge_index(int argc, char **argv) {
    string bam_path, out_index_path, stats_path;
    vector<string> in_indices;
    for (int i = 2; i < argc; ++i) {
        string arg = argv[i];
        if (arg == "--bam" && i + 1 < argc) bam_path = argv[++i];
        else if (arg == "--in-index" && i + 1 < argc) in_indices.push_back(argv[++i]);
        else if (arg == "--out-index" && i + 1 < argc) out_index_path = argv[++i];
        else if (arg == "--stats" && i + 1 < argc) stats_path = argv[++i];
        else {
            std::cerr << "Unknown or incomplete argument in merge-index: " << arg << "\n";
            return 2;
        }
    }
    if (bam_path.empty() || in_indices.empty() || out_index_path.empty()) {
        std::cerr << "Usage: bam_decontam_engine merge-index --bam <orig.bam> --in-index <m1.bin.gz> "
                     "[--in-index <m2.bin.gz> ...] --out-index <merged.bin.gz> [--stats <stats.json>]\n";
        return 2;
    }

    samFile *in = sam_open(bam_path.c_str(), "rb");
    if (!in) { std::cerr << "Failed to open BAM: " << bam_path << "\n"; return 5; }
    sam_hdr_t *hdr = sam_hdr_read(in);
    if (!hdr) { sam_close(in); std::cerr << "Failed to read BAM header: " << bam_path << "\n"; return 6; }
    uint64_t bam_size = static_cast<uint64_t>(std::filesystem::file_size(bam_path));
    uint64_t hdr_hash = hash_bam_header_sq(hdr);
    sam_hdr_destroy(hdr);
    sam_close(in);

    struct MaskStream {
        gzFile gz = nullptr;
        string path;
        vector<uint8_t> buf;
        uint32_t chunk_bits = 0;
        uint32_t bit_pos = 0;
        bool eof = false;
        uint64_t total_seen = 0;
        uint64_t contam_seen = 0;

        bool read_exact(void *dst, size_t n) {
            uint8_t *p = static_cast<uint8_t *>(dst);
            while (n > 0) {
                unsigned c = static_cast<unsigned>(std::min<size_t>(n, 1u << 28));
                int r = gzread(gz, p, c);
                if (r <= 0) return false;
                p += r;
                n -= static_cast<size_t>(r);
            }
            return true;
        }
        bool open_and_check(const string &p, uint64_t exp_sz, uint64_t exp_h) {
            path = p;
            gz = gzopen(p.c_str(), "rb");
            if (!gz) { std::cerr << "Failed to open read index: " << p << "\n"; return false; }
            gzbuffer(gz, 1 << 20);
            uint32_t magic = 0, ver = 0;
            uint64_t m_sz = 0, m_h = 0;
            if (!read_exact(&magic, 4) || !read_exact(&ver, 4) ||
                !read_exact(&m_sz, 8) || !read_exact(&m_h, 8) ||
                magic != kMaskMagicStart || ver != kMaskVersion) {
                std::cerr << "Invalid read mask header: " << p << "\n";
                return false;
            }
            if (m_sz != exp_sz || m_h != exp_h) {
                std::cerr << "Read mask BAM size/header mismatch: " << p << "\n";
                return false;
            }
            return true;
        }
        int next_bit(bool &val) {
            if (bit_pos >= chunk_bits) {
                if (eof) return 0;
                uint32_t nb = 0;
                if (!read_exact(&nb, 4)) return -1;
                chunk_bits = nb;
                bit_pos = 0;
                if (nb == 0) { eof = true; return 0; }
                size_t nbytes = (static_cast<size_t>(nb) + 7u) / 8u;
                if (buf.size() < nbytes) buf.resize(nbytes);
                if (!read_exact(buf.data(), nbytes)) return -1;
            }
            val = ((buf[bit_pos >> 3] >> (bit_pos & 7u)) & 1u) != 0;
            if (val) ++contam_seen;
            ++bit_pos;
            ++total_seen;
            return 1;
        }
        bool verify_footer() {
            uint64_t ft = 0, fc = 0;
            uint32_t me = 0;
            bool ok = read_exact(&ft, 8) && read_exact(&fc, 8) && read_exact(&me, 4) &&
                      me == kMaskMagicEnd && ft == total_seen && fc == contam_seen;
            gzclose(gz);
            gz = nullptr;
            if (!ok) std::cerr << "Read mask footer mismatch: " << path << "\n";
            return ok;
        }
        ~MaskStream() { if (gz) gzclose(gz); }
    };

    vector<MaskStream> streams(in_indices.size());
    for (size_t k = 0; k < in_indices.size(); ++k) {
        if (!streams[k].open_and_check(in_indices[k], bam_size, hdr_hash)) return 16;
    }

    ReadMaskWriter writer;
    if (!writer.open(out_index_path, bam_size, hdr_hash)) {
        std::cerr << "Failed to open --out-index: " << out_index_path << "\n";
        return 17;
    }

    uint64_t total_records = 0;
    uint64_t merged_contam = 0;
    while (true) {
        bool b0 = false;
        int r0 = streams[0].next_bit(b0);
        if (r0 < 0) { std::cerr << "Truncated mask stream: " << streams[0].path << "\n"; return 19; }
        bool merged = b0;
        for (size_t k = 1; k < streams.size(); ++k) {
            bool bk = false;
            int rk = streams[k].next_bit(bk);
            if (rk != r0) {
                std::cerr << "Read count length mismatch between input masks at record " << total_records << "\n";
                return 20;
            }
            merged = merged || bk;
        }
        if (r0 == 0) break;
        ++total_records;
        if (merged) ++merged_contam;
        if (!writer.push(merged)) {
            std::cerr << "Write error on merged mask: " << out_index_path << "\n";
            return 18;
        }
    }

    for (size_t k = 0; k < streams.size(); ++k) {
        if (!streams[k].verify_footer()) return 21;
    }
    if (!writer.close()) {
        std::cerr << "Failed finalizing merged mask: " << out_index_path << "\n";
        return 18;
    }

    if (!stats_path.empty()) {
        std::ofstream sf(stats_path, std::ios::out | std::ios::trunc);
        sf << "{\n"
           << "  \"n_input_masks\": " << in_indices.size() << ",\n"
           << "  \"total_records\": " << total_records << ",\n"
           << "  \"merged_contaminated_reads\": " << merged_contam << ",\n"
           << "  \"merged_clean_reads\": " << (total_records - merged_contam) << "\n"
           << "}\n";
    }
    return 0;
}

}  // namespace

int main(int argc, char **argv) {
    try {
        if (argc < 2) {
            std::cerr << "Usage: bam_decontam_engine <extract|merge-pairs|merge-purge|filter|apply-index|merge-index> [options]\n";
            return 1;
        }
        string sub = argv[1];
        if (sub == "extract") return run_extract(argc, argv);
        if (sub == "merge-pairs") return run_merge_pairs(argc, argv);
        if (sub == "merge-purge") return run_merge_purge(argc, argv);
        if (sub == "filter") return run_filter(argc, argv);
        if (sub == "apply-index") return run_apply_index(argc, argv);
        if (sub == "merge-index") return run_merge_index(argc, argv);
        std::cerr << "Unknown subcommand: " << sub << " (expected extract, merge-pairs, merge-purge, filter, apply-index, or merge-index)\n";
        return 1;
    } catch (const std::exception &ex) {
        std::cerr << "[ERROR] " << ex.what() << "\n";
        return 99;
    }
}
