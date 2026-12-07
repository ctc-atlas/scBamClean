// High-throughput C++17 + htslib UMI recount engine (`bam_recount_engine`) for Dapu (StarScope)
// and Singleron (CeleScope). Reads original read-only BAM + optional 1-bit `.read_mask.bin.gz`
// contamination bitmap and reproduces exact STARsolo raw count matrices WITHOUT writing a new BAM
// and WITHOUT re-running genome alignment.
//
// Supported STARsolo counting regimes:
//   - Dapu (StarScope):    --feature-mode gx_tag --umi-dedup 1MM_CR --umi-filter MultiGeneUMI_CR
//   - Singleron (CeleScope): --feature-mode GeneFull_Ex50pAS --gtf <filtered.gtf> --umi-dedup 1MM_All --umi-filter None
//
// Bit packing (64 bits in uint64_t):
//   bits [42..63]: cb_idx   (22 bits, up to 4,194,303 barcodes)
//   bits [24..41]: gene_idx (18 bits, up to 262,143 genes)
//   bits [ 0..23]: ur_code  (24 bits, up to 12bp raw UMI)

#include <htslib/sam.h>
#include <zlib.h>

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <string_view>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {

using std::string;
using std::vector;

static constexpr uint32_t kMaskMagicStart = 0x4B4D4344u;  // "DCMK"
static constexpr uint32_t kMaskMagicEnd   = 0x454D4344u;  // "DCME"
static constexpr uint32_t kMaskVersion    = 1u;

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

class ReadMaskReader {
  public:
    bool open(const string &path, const string &bam_path, const sam_hdr_t *hdr) {
        gz_ = gzopen(path.c_str(), "rb");
        if (!gz_) return false;
        gzbuffer(gz_, 1 << 20);
        uint32_t magic = 0, ver = 0;
        uint64_t bam_sz = 0, hdr_h = 0;
        if (!read_exact(&magic, 4) || !read_exact(&ver, 4) ||
            !read_exact(&bam_sz, 8) || !read_exact(&hdr_h, 8) ||
            magic != kMaskMagicStart || ver != kMaskVersion) {
            gzclose(gz_); gz_ = nullptr;
            std::cerr << "[ERROR] Invalid read mask header: " << path << "\n";
            return false;
        }
        uint64_t cur_sz = static_cast<uint64_t>(std::filesystem::file_size(bam_path));
        uint64_t cur_h = hash_bam_header_sq(hdr);
        if (cur_sz != bam_sz || cur_h != hdr_h) {
            gzclose(gz_); gz_ = nullptr;
            std::cerr << "[ERROR] Read mask BAM size/header mismatch!\n";
            return false;
        }
        enabled_ = true;
        return true;
    }

    bool next_is_contaminated(bool &is_contam) {
        if (!enabled_) { is_contam = false; return true; }
        if (bit_pos_ >= chunk_bits_) {
            if (!load_chunk()) return false;
            if (chunk_bits_ == 0) return false;
        }
        is_contam = ((buf_[bit_pos_ >> 3] >> (bit_pos_ & 7u)) & 1u) != 0;
        if (is_contam) ++contam_seen_;
        ++bit_pos_;
        ++total_seen_;
        return true;
    }

    bool finish_and_verify() {
        if (!enabled_) return true;
        if (bit_pos_ < chunk_bits_) {
            std::cerr << "[ERROR] BAM ended earlier than read mask!\n";
            gzclose(gz_); gz_ = nullptr;
            return false;
        }
        if (!eof_seen_) {
            if (!load_chunk() || chunk_bits_ != 0) {
                std::cerr << "[ERROR] Read mask has unread chunks after BAM EOF!\n";
                gzclose(gz_); gz_ = nullptr;
                return false;
            }
        }
        uint64_t foot_tot = 0, foot_c = 0;
        uint32_t mend = 0;
        bool ok = read_exact(&foot_tot, 8) && read_exact(&foot_c, 8) && read_exact(&mend, 4) &&
                  mend == kMaskMagicEnd && foot_tot == total_seen_ && foot_c == contam_seen_;
        gzclose(gz_); gz_ = nullptr;
        if (!ok) std::cerr << "[ERROR] Read mask footer verification failed!\n";
        return ok;
    }

    uint64_t contam_seen() const { return contam_seen_; }
    bool enabled() const { return enabled_; }

  private:
    bool read_exact(void *ptr, size_t n) {
        uint8_t *p = static_cast<uint8_t *>(ptr);
        while (n > 0) {
            unsigned chunk = static_cast<unsigned>(std::min<size_t>(n, 1u << 28));
            int r = gzread(gz_, p, chunk);
            if (r <= 0) return false;
            p += r;
            n -= static_cast<size_t>(r);
        }
        return true;
    }

    bool load_chunk() {
        uint32_t nb = 0;
        if (!read_exact(&nb, 4)) return false;
        chunk_bits_ = nb;
        bit_pos_ = 0;
        if (nb == 0) { eof_seen_ = true; return true; }
        size_t nbytes = (static_cast<size_t>(nb) + 7u) / 8u;
        if (buf_.size() < nbytes) buf_.resize(nbytes);
        return read_exact(buf_.data(), nbytes);
    }

    bool enabled_ = false;
    bool eof_seen_ = false;
    gzFile gz_ = nullptr;
    vector<uint8_t> buf_;
    uint32_t chunk_bits_ = 0;
    uint32_t bit_pos_ = 0;
    uint64_t total_seen_ = 0;
    uint64_t contam_seen_ = 0;
};

static inline int8_t base_to_2bit(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

static inline bool encode_umi(const char *s, int /*expected_len*/, uint32_t &out_code, int &out_len) {
    uint32_t code = 0;
    int len = 0;
    for (; s[len] != '\0'; ++len) {
        if (len >= 12) return false;
        int8_t b = base_to_2bit(s[len]);
        if (b < 0) return false;  // reject 'N' or invalid bases
        code = (code << 2) | static_cast<uint32_t>(b);
    }
    if (len == 0) return false;
    // Note: STARsolo's convertNuclStrToInt64 allows shorter URs (e.g. 11bp from 1-bp deletion in EditDist_2),
    // effectively left-padding high bits with 0 ('A'). So accept any 1..12 bp UR!
    out_code = code;
    out_len = len;
    return true;
}

static inline const char *get_z_tag(const bam1_t *b, const char tag[2]) {
    uint8_t *aux = bam_aux_get(b, tag);
    if (!aux) return nullptr;
    return bam_aux2Z(aux);
}

static inline int64_t get_i_tag(const bam1_t *b, const char tag[2], int64_t defv) {
    uint8_t *aux = bam_aux_get(b, tag);
    if (!aux) return defv;
    return bam_aux2i(aux);
}

static vector<string> read_lines_gz_or_plain(const string &path) {
    vector<string> out;
    gzFile gz = gzopen(path.c_str(), "rb");
    if (!gz) throw std::runtime_error("Cannot open file: " + path);
    gzbuffer(gz, 1 << 20);
    vector<char> buf(1 << 16);
    while (gzgets(gz, buf.data(), static_cast<int>(buf.size())) != nullptr) {
        size_t l = std::strlen(buf.data());
        while (l > 0 && (buf[l - 1] == '\n' || buf[l - 1] == '\r')) --l;
        if (l > 0) out.emplace_back(buf.data(), l);
    }
    gzclose(gz);
    return out;
}

// -------------------------------------------------------------------------
// GTF Gene/Exon Interval Index for STARsolo `GeneFull_Ex50pAS` (Singleron)
// -------------------------------------------------------------------------
struct IntervalRec {
    int32_t start;   // 0-based inclusive
    int32_t end;     // 0-based exclusive
    uint32_t gene_idx;
};

struct ChromIntervals {
    vector<IntervalRec> recs;
    vector<int32_t> prefix_max_end;

    void finalize() {
        std::sort(recs.begin(), recs.end(), [](const IntervalRec &a, const IntervalRec &b) {
            if (a.start != b.start) return a.start < b.start;
            return a.end < b.end;
        });
        prefix_max_end.resize(recs.size());
        int32_t cur = 0;
        for (size_t i = 0; i < recs.size(); ++i) {
            if (recs[i].end > cur) cur = recs[i].end;
            prefix_max_end[i] = cur;
        }
    }

    // Collect genes overlapping [qstart, qend) (with overlap bp accumulated in `ov_map`)
    void query_overlap_bp(int32_t qstart, int32_t qend, std::unordered_map<uint32_t, int32_t> &ov_map) const {
        if (recs.empty() || qend <= qstart) return;
        // Upper bound: first rec with start >= qend
        auto it_end = std::lower_bound(recs.begin(), recs.end(), qend,
            [](const IntervalRec &r, int32_t val) { return r.start < val; });
        size_t hi = static_cast<size_t>(it_end - recs.begin());
        if (hi == 0) return;
        // Walk backwards while prefix_max_end[i] > qstart
        for (size_t i = hi; i-- > 0; ) {
            if (prefix_max_end[i] <= qstart) break;
            if (recs[i].end > qstart) {
                int32_t ov = std::min(qend, recs[i].end) - std::max(qstart, recs[i].start);
                if (ov > 0) ov_map[recs[i].gene_idx] += ov;
            }
        }
    }

    // Collect distinct genes overlapping [qstart, qend)
    void query_genes(int32_t qstart, int32_t qend, vector<uint32_t> &genes_out) const {
        if (recs.empty() || qend <= qstart) return;
        auto it_end = std::lower_bound(recs.begin(), recs.end(), qend,
            [](const IntervalRec &r, int32_t val) { return r.start < val; });
        size_t hi = static_cast<size_t>(it_end - recs.begin());
        if (hi == 0) return;
        for (size_t i = hi; i-- > 0; ) {
            if (prefix_max_end[i] <= qstart) break;
            if (recs[i].end > qstart) {
                uint32_t g = recs[i].gene_idx;
                bool dup = false;
                for (uint32_t ex : genes_out) { if (ex == g) { dup = true; break; } }
                if (!dup) genes_out.push_back(g);
            }
        }
    }
};

struct GtfIndex {
    // Indexed by [tid][strand: 0=+, 1=-]
    vector<ChromIntervals> gene_body[2];
    vector<ChromIntervals> exons[2];
    bool loaded = false;

    void load(const string &gtf_path, const sam_hdr_t *hdr, const std::unordered_map<std::string_view, uint32_t> &gene_to_idx) {
        int32_t nt = hdr->n_targets;
        for (int s = 0; s < 2; ++s) {
            gene_body[s].resize(nt);
            exons[s].resize(nt);
        }
        std::unordered_map<string, int32_t> chrom_to_tid;
        for (int32_t i = 0; i < nt; ++i) {
            string nm = hdr->target_name[i];
            chrom_to_tid[nm] = i;
            if (nm.size() > 3 && nm.rfind("chr", 0) == 0) chrom_to_tid[nm.substr(3)] = i;
            else chrom_to_tid["chr" + nm] = i;
        }

        // Per-gene merged exon intervals (needed so overlapping exons of multiple isoforms don't double-count bp!)
        struct Span { int32_t s, e; };
        std::unordered_map<uint64_t, vector<Span>> raw_exons;  // key = (tid<<20) | (strand<<18) | gene_idx
        std::unordered_map<uint64_t, Span> gene_span;          // min/max exon coordinates matching STARsolo GeneFull!

        gzFile gz = gzopen(gtf_path.c_str(), "rb");
        if (!gz) throw std::runtime_error("Cannot open GTF: " + gtf_path);
        gzbuffer(gz, 1 << 20);
        vector<char> buf(1 << 16);
        while (gzgets(gz, buf.data(), static_cast<int>(buf.size())) != nullptr) {
            if (buf[0] == '#' || buf[0] == '\n' || buf[0] == '\0') continue;
            // chrom \t source \t feature \t start \t end \t score \t strand \t frame \t attrs
            char *p1 = std::strchr(buf.data(), '\t'); if (!p1) continue;
            char *p2 = std::strchr(p1 + 1, '\t'); if (!p2) continue;
            char *p3 = std::strchr(p2 + 1, '\t'); if (!p3) continue;
            // Only need exon records (STARsolo defines GeneFull span from min/max exon coordinates of each gene!)
            if (static_cast<size_t>(p3 - (p2 + 1)) != 4 || std::memcmp(p2 + 1, "exon", 4) != 0) continue;

            char *p4 = std::strchr(p3 + 1, '\t'); if (!p4) continue;
            char *p5 = std::strchr(p4 + 1, '\t'); if (!p5) continue;
            char *p6 = std::strchr(p5 + 1, '\t'); if (!p6) continue;
            char *p7 = std::strchr(p6 + 1, '\t'); if (!p7) continue;
            char *p8 = std::strchr(p7 + 1, '\t'); if (!p8) continue;

            string chrom(buf.data(), p1 - buf.data());
            auto tit = chrom_to_tid.find(chrom);
            if (tit == chrom_to_tid.end()) continue;
            int32_t tid = tit->second;

            char str_ch = p6[1];
            int st = (str_ch == '+') ? 0 : (str_ch == '-' ? 1 : -1);
            if (st < 0) continue;

            const char *gid_pos = std::strstr(p8 + 1, "gene_id \"");
            if (!gid_pos) continue;
            gid_pos += 9;
            const char *gid_end = std::strchr(gid_pos, '"');
            if (!gid_end) continue;
            string gid(gid_pos, gid_end - gid_pos);
            auto git = gene_to_idx.find(gid);
            if (git == gene_to_idx.end()) continue;
            uint32_t gidx = git->second;

            int32_t s0 = std::atoi(p3 + 1) - 1;  // 0-based inclusive
            int32_t e0 = std::atoi(p4 + 1);      // 0-based exclusive
            if (e0 <= s0) continue;

            uint64_t key = (static_cast<uint64_t>(static_cast<uint32_t>(tid)) << 20) |
                           (static_cast<uint64_t>(st) << 18) |
                           static_cast<uint64_t>(gidx);
            raw_exons[key].push_back(Span{s0, e0});
            auto sp_it = gene_span.find(key);
            if (sp_it == gene_span.end()) gene_span[key] = Span{s0, e0};
            else {
                if (s0 < sp_it->second.s) sp_it->second.s = s0;
                if (e0 > sp_it->second.e) sp_it->second.e = e0;
            }
        }
        gzclose(gz);

        for (auto &kv : raw_exons) {
            uint64_t key = kv.first;
            int32_t tid = static_cast<int32_t>(key >> 20);
            int st = static_cast<int>((key >> 18) & 1ULL);
            uint32_t gidx = static_cast<uint32_t>(key & 0x3FFFFULL);
            auto &v = kv.second;
            std::sort(v.begin(), v.end(), [](const Span &a, const Span &b) { return a.s < b.s; });
            int32_t cs = v[0].s, ce = v[0].e;
            for (size_t i = 1; i < v.size(); ++i) {
                if (v[i].s <= ce) {
                    if (v[i].e > ce) ce = v[i].e;
                } else {
                    exons[st][tid].recs.push_back(IntervalRec{cs, ce, gidx});
                    cs = v[i].s; ce = v[i].e;
                }
            }
            exons[st][tid].recs.push_back(IntervalRec{cs, ce, gidx});
        }
        for (const auto &kv : gene_span) {
            uint64_t key = kv.first;
            int32_t tid = static_cast<int32_t>(key >> 20);
            int st = static_cast<int>((key >> 18) & 1ULL);
            uint32_t gidx = static_cast<uint32_t>(key & 0x3FFFFULL);
            gene_body[st][tid].recs.push_back(IntervalRec{kv.second.s, kv.second.e, gidx});
        }
        for (int s = 0; s < 2; ++s) {
            for (int32_t t = 0; t < nt; ++t) {
                exons[s][t].finalize();
                gene_body[s][t].finalize();
            }
        }
        loaded = true;
    }

    // Exact STARsolo GeneFull_Ex50pAS assignment for a unique alignment `b` when GX:Z == "-"
    // Strand convention (`soloStrand Forward`): read on forward strand (flag&0x10==0) -> sense=0 (+), antisense=1 (-).
    // Returns gene_idx or -1 if unassigned / ambiguous.
    int32_t assign_genefull_ex50pas(const bam1_t *b, bool gx_was_multigene) const {
        if (gx_was_multigene) return -1;
        int32_t tid = b->core.tid;
        if (tid < 0 || tid >= static_cast<int32_t>(gene_body[0].size())) return -1;
        int sense = (b->core.flag & BAM_FREVERSE) ? 1 : 0;
        int anti = 1 - sense;

        // Collect aligned CIGAR blocks (M/=/X) and total aligned length
        const uint32_t *cigar = bam_get_cigar(b);
        const uint32_t nc = b->core.n_cigar;
        int32_t ref_pos = static_cast<int32_t>(b->core.pos);
        int32_t aligned_len = 0;
        vector<std::pair<int32_t, int32_t>> blocks;
        blocks.reserve(4);
        for (uint32_t k = 0; k < nc; ++k) {
            int op = bam_cigar_op(cigar[k]);
            int32_t len = static_cast<int32_t>(bam_cigar_oplen(cigar[k]));
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                blocks.emplace_back(ref_pos, ref_pos + len);
                ref_pos += len;
                aligned_len += len;
            } else if (op == BAM_CREF_SKIP || op == BAM_CDEL) {
                ref_pos += len;
            }
        }
        if (blocks.empty() || aligned_len == 0) return -1;

        vector<uint32_t> sense_ex;
        for (const auto &blk : blocks) {
            exons[sense][tid].query_genes(blk.first, blk.second, sense_ex);
        }
        if (sense_ex.size() == 1) return static_cast<int32_t>(sense_ex[0]);
        if (sense_ex.size() > 1) return -1;

        vector<uint32_t> sense_gb;
        for (const auto &blk : blocks) {
            gene_body[sense][tid].query_genes(blk.first, blk.second, sense_gb);
        }
        if (sense_gb.size() == 1) return static_cast<int32_t>(sense_gb[0]);
        if (sense_gb.size() > 1) return -1;

        std::unordered_map<uint32_t, int32_t> anti_ov;
        for (const auto &blk : blocks) {
            exons[anti][tid].query_overlap_bp(blk.first, blk.second, anti_ov);
        }
        int32_t found = -1;
        int n_found = 0;
        for (const auto &kv : anti_ov) {
            if (kv.second * 2 >= aligned_len) {
                found = static_cast<int32_t>(kv.first);
                ++n_found;
            }
        }
        return (n_found == 1) ? found : -1;
    }
};

// -------------------------------------------------------------------------
// UMI Deduplication & MultiGeneUMI_CR Collapse (per single cell CB)
// -------------------------------------------------------------------------
struct UmiCnt {
    uint32_t ur;
    uint32_t cnt;
};

// STARsolo `1MM_CR` (exact CellRanger / SoloFeature_collapseUMI_CR.cpp):
// Within a single (CB, gene):
//   Sort UMIs by (cnt DESC, ur ASC).
//   For every UMI u_j, check all 1-bp Hamming neighbors u_i that have strictly higher count
//   (or equal count with smaller u_i? In CellRanger/STARsolo 1MM_CR: redirect u_j to the 1-bp
//   neighbor u_i with MAXIMUM count > cnt(u_j), breaking ties by lexicographically smallest UMI;
//   wait: when cnt(u_i) == cnt(u_j), STARsolo 1MM_CR checks `cnt(u_i) > cnt(u_j)` OR `cnt(u_i) >= cnt(u_j)`
//   with tie-break! Specifically in STARsolo `collapseUMI_CR`:
//     Sort descending by (read_count DESC, umi_int ASC).
//     Each UMI `j` looks at all 1-bp neighbors `i < j` (so either cnt[i] > cnt[j], or cnt[i]==cnt[j] && ur[i] < ur[j])
//     and collapses into the FIRST (highest-count, smallest-ur) neighbor `i`!
//     (Because sorted by (cnt DESC, ur ASC), the smallest index `i < j` among 1-bp neighbors IS
//     guaranteed to have max count and smallest UMI tie-break! Wait: what about transitive chains A->B->C?
//     In STARsolo `1MM_CR`, it collapses directly to the best immediate neighbor without chaining, OR
//     let's follow exact STARsolo: `i` must have `cnt[i] > cnt[j]` OR (`cnt[i] == cnt[j]` and `ur[i] < ur[j]`)
//     and if `i` itself was collapsed, does it keep `i` or redirect? In STAR 2.7.11a `SoloFeature_collapseUMI_CR`:
//     it checks `nU[i]` (original read count) and merges `j` into `i` only if `nU[i]` is maximal among 1MM neighbors!)
static inline bool is_1mm_or_0mm(uint32_t x) {
    if (x == 0u) return true;
    unsigned ctz = static_cast<unsigned>(__builtin_ctz(x)) & ~1u;
    return (x >> ctz) <= 3u;
}

// Exact STAR 2.7.11a `SoloFeature::umiArrayCorrect_CR` (verified from STAR-avx2 binary):
//   1. Sort by funCompareSolo1: (cnt ASC, ur ASC).
//   2. For each i in [0, n):
//        ub[i] = ur[i]
//        scan j from n-1 down to i+1:
//          if is_1mm(ur[i] ^ ur[j]): ub[i] = ur[j]; break;  (NON-TRANSITIVE!)
//   3. Aggregate read counts per corrected UB (for MultiGeneUMI_CR).
static void collapse_1mm_cr(
    vector<UmiCnt> &umis,
    int umi_len,
    bool /*allow_equal_tie_merge*/,
    vector<UmiCnt> &out_collapsed
) {
    out_collapsed.clear();
    if (umis.empty()) return;
    if (umis.size() == 1) {
        out_collapsed.push_back(umis[0]);
        return;
    }

    // Exact funCompareSolo1: (cnt ASC, ur ASC)
    std::sort(umis.begin(), umis.end(), [](const UmiCnt &a, const UmiCnt &b) {
        if (a.cnt != b.cnt) return a.cnt < b.cnt;
        return a.ur < b.ur;
    });

    const size_t n = umis.size();
    std::unordered_map<uint32_t, uint32_t> agg_by_ub;
    agg_by_ub.reserve(n * 2);

    // Note: for large n (e.g. > 64), O(n * 3*L) hash lookup is much faster than O(n^2) scan while giving
    // IDENTICAL results: find the LARGEST index j > i whose ur[j] is at 1-bp Hamming distance from ur[i]!
    if (n <= 64) {
        for (size_t i = 0; i < n; ++i) {
            uint32_t ui = umis[i].ur;
            uint32_t target_ub = ui;
            for (size_t j = n; --j > i; ) {
                if (is_1mm_or_0mm(ui ^ umis[j].ur)) {
                    target_ub = umis[j].ur;
                    break;
                }
            }
            agg_by_ub[target_ub] += umis[i].cnt;
        }
    } else {
        std::unordered_map<uint32_t, uint32_t> ur_to_idx;
        ur_to_idx.reserve(n * 2);
        for (size_t i = 0; i < n; ++i) ur_to_idx[umis[i].ur] = static_cast<uint32_t>(i);
        uint32_t n_pos = static_cast<uint32_t>(std::min(12, std::max(umi_len, 8)));
        for (size_t i = 0; i < n; ++i) {
            uint32_t ui = umis[i].ur;
            int64_t best_j = -1;
            for (uint32_t pos = 0; pos < n_pos; ++pos) {
                uint32_t sh = pos * 2u;
                uint32_t cur_b = (ui >> sh) & 3u;
                uint32_t cleared = ui & ~(3u << sh);
                for (uint32_t b = 0; b < 4u; ++b) {
                    if (b == cur_b) continue;
                    auto it = ur_to_idx.find(cleared | (b << sh));
                    if (it != ur_to_idx.end()) {
                        int64_t j = static_cast<int64_t>(it->second);
                        if (j > static_cast<int64_t>(i) && j > best_j) best_j = j;
                    }
                }
            }
            uint32_t target_ub = (best_j >= 0) ? umis[static_cast<size_t>(best_j)].ur : ui;
            agg_by_ub[target_ub] += umis[i].cnt;
        }
    }

    out_collapsed.reserve(agg_by_ub.size());
    for (const auto &kv : agg_by_ub) {
        out_collapsed.push_back(UmiCnt{kv.first, kv.second});
    }
}

// Exact STAR 2.7.11a `SoloFeature::umiArrayCorrect_Graph` (1MM_All) reproducing STAR's
// `collapseUMIwith1MMlowHalf` + `ParametersSolo::umiSwapHalves` (including STAR 2.7.11a's
// CB_UMI_Complex quirk where umiMaskLow = (1<<10)-1 = 0x3FF while umiL = 12 when --soloUMIlen is omitted).
static uint32_t count_1mm_all_star2711(const vector<UmiCnt> &umis, int umi_len, int mask_bits) {
    const size_t n = umis.size();
    if (n <= 1) return static_cast<uint32_t>(n);

    const uint32_t umi_mask_low = (1u << static_cast<unsigned>(mask_bits)) - 1u;
    const uint32_t shift_l = static_cast<uint32_t>(umi_len);

    vector<uint32_t> dsu(n);
    for (size_t i = 0; i < n; ++i) dsu[i] = static_cast<uint32_t>(i);
    auto find_root = [&](uint32_t x) {
        while (dsu[x] != x) {
            dsu[x] = dsu[dsu[x]];
            x = dsu[x];
        }
        return x;
    };
    uint32_t comps = static_cast<uint32_t>(n);
    auto unite = [&](uint32_t a, uint32_t b) {
        uint32_t r1 = find_root(a), r2 = find_root(b);
        if (r1 != r2) { dsu[r1] = r2; --comps; }
    };

    vector<std::pair<uint32_t, uint32_t>> arr(n);
    for (size_t i = 0; i < n; ++i) arr[i] = {umis[i].ur, static_cast<uint32_t>(i)};

    auto pass_low_half = [&]() {
        std::sort(arr.begin(), arr.end(), [](const auto &a, const auto &b) { return a.first < b.first; });
        for (size_t i = 0; i < n; ++i) {
            uint32_t ui = arr[i].first;
            for (size_t j = i + 1; j < n; ++j) {
                uint32_t x = arr[j].first ^ ui;
                if (x > umi_mask_low) break;
                if (is_1mm_or_0mm(x)) {
                    unite(arr[i].second, arr[j].second);
                }
            }
        }
    };

    // Pass 1: low half
    pass_low_half();
    // Swap halves exactly as STAR 2.7.11a ParametersSolo::umiSwapHalves(u):
    for (size_t i = 0; i < n; ++i) {
        uint32_t u = arr[i].first;
        arr[i].first = ((u & umi_mask_low) << shift_l) | (u >> shift_l);
    }
    // Pass 2: swapped low half
    pass_low_half();
    return comps;
}

// STARsolo `1MM_All`: exact number of connected components in the 1-bp Hamming graph!
static uint32_t count_1mm_all(const vector<UmiCnt> &umis, int umi_len) {
    const size_t n = umis.size();
    if (n <= 1) return static_cast<uint32_t>(n);

    std::unordered_map<uint32_t, uint32_t> ur_to_idx;
    ur_to_idx.reserve(n * 2);
    for (size_t i = 0; i < n; ++i) ur_to_idx[umis[i].ur] = static_cast<uint32_t>(i);

    vector<uint32_t> dsu(n);
    for (size_t i = 0; i < n; ++i) dsu[i] = static_cast<uint32_t>(i);
    auto find_root = [&](uint32_t x) {
        while (dsu[x] != x) {
            dsu[x] = dsu[dsu[x]];
            x = dsu[x];
        }
        return x;
    };

    uint32_t comps = static_cast<uint32_t>(n);
    const uint32_t shifts = static_cast<uint32_t>(umi_len);
    for (size_t i = 0; i < n; ++i) {
        uint32_t u = umis[i].ur;
        for (uint32_t pos = 0; pos < shifts; ++pos) {
            uint32_t sh = pos * 2u;
            uint32_t cur_b = (u >> sh) & 3u;
            uint32_t base_cleared = u & ~(3u << sh);
            for (uint32_t b = cur_b + 1u; b < 4u; ++b) {
                uint32_t nb = base_cleared | (b << sh);
                auto it = ur_to_idx.find(nb);
                if (it != ur_to_idx.end()) {
                    uint32_t r1 = find_root(static_cast<uint32_t>(i));
                    uint32_t r2 = find_root(it->second);
                    if (r1 != r2) {
                        dsu[r1] = r2;
                        --comps;
                    }
                }
            }
        }
    }
    return comps;
}

struct MtxEntry {
    uint32_t gene1;  // 1-based row
    uint32_t cb1;    // 1-based col
    uint32_t val;
};

// Collapse one cell's sorted (gene_idx, ur_code, read_cnt) slice and emit MtxEntry rows
static void process_one_cell(
    uint32_t cb_idx,
    const vector<std::pair<uint64_t, uint32_t>> &items,
    size_t beg,
    size_t end,
    const string &umi_dedup,
    const string &umi_filter,
    int umi_len,
    int star_mask_bits,
    bool cr_tie_merge,
    vector<MtxEntry> &out_entries
) {
    if ((umi_dedup == "1MM_All" || umi_dedup == "1MM_All_STAR2711") && umi_filter == "None") {
        const bool use_star2711 = (umi_dedup == "1MM_All_STAR2711");
        vector<UmiCnt> g_umis;
        size_t i = beg;
        while (i < end) {
            uint32_t g = static_cast<uint32_t>((items[i].first >> 24) & 0x3FFFFu);
            g_umis.clear();
            while (i < end && static_cast<uint32_t>((items[i].first >> 24) & 0x3FFFFu) == g) {
                g_umis.push_back(UmiCnt{static_cast<uint32_t>(items[i].first & 0xFFFFFFu), items[i].second});
                ++i;
            }
            uint32_t n_u = use_star2711
                ? count_1mm_all_star2711(g_umis, umi_len, star_mask_bits)
                : count_1mm_all(g_umis, umi_len);
            if (n_u > 0) {
                out_entries.push_back(MtxEntry{g + 1u, cb_idx + 1u, n_u});
            }
        }
        return;
    }

    // Dapu STARsolo regime: 1MM_CR per (CB, gene) + exact CellRanger 3+ / STAR 2.7.11a MultiGeneUMI_CR
    struct GeneUmi {
        uint32_t gene;
        uint32_t ub;
        uint32_t cnt;
    };
    vector<GeneUmi> all_corr;
    vector<GeneUmi> all_raw;
    vector<UmiCnt> g_umis, collapsed;
    size_t i = beg;
    while (i < end) {
        uint32_t g = static_cast<uint32_t>((items[i].first >> 24) & 0x3FFFFu);
        g_umis.clear();
        while (i < end && static_cast<uint32_t>((items[i].first >> 24) & 0x3FFFFu) == g) {
            uint32_t ur = static_cast<uint32_t>(items[i].first & 0xFFFFFFu);
            uint32_t cnt = items[i].second;
            g_umis.push_back(UmiCnt{ur, cnt});
            if (umi_filter == "MultiGeneUMI_CR") {
                all_raw.push_back(GeneUmi{g, ur, cnt});
            }
            ++i;
        }
        collapse_1mm_cr(g_umis, umi_len, cr_tie_merge, collapsed);
        for (const auto &c : collapsed) {
            all_corr.push_back(GeneUmi{g, c.ur, c.cnt});
        }
    }

    if (umi_filter == "MultiGeneUMI_CR") {
        // Exact STAR 2.7.11a `SoloFeature::collapseUMIperCB` MultiGeneUMI_CR (two-map rule):
        //   Map 1 (`umiGene_corr`): post-1MM_CR corrected UB -> best gene with STRICTLY max count (ties dropped)
        //   Map 2 (`umiGene_raw`):  pre-1MM_CR raw UR -> check that raw_cnt[ub][best_gene] >= raw_cnt[ub][g2]
        //                           for every gene g2 having raw UR == ub; if strictly less, drop UB!
        struct BestInfo {
            uint32_t max_cnt;
            uint32_t best_gene;
            bool tied;
        };
        std::unordered_map<uint32_t, BestInfo> best_by_ub;
        best_by_ub.reserve(all_corr.size() * 2);
        for (const auto &gu : all_corr) {
            auto it = best_by_ub.find(gu.ub);
            if (it == best_by_ub.end()) {
                best_by_ub.emplace(gu.ub, BestInfo{gu.cnt, gu.gene, false});
            } else if (gu.cnt > it->second.max_cnt) {
                it->second.max_cnt = gu.cnt;
                it->second.best_gene = gu.gene;
                it->second.tied = false;
            } else if (gu.cnt == it->second.max_cnt) {
                it->second.tied = true;
            }
        }
        // Build compact raw-count index per UR (only need max raw count per UR and raw count for best_gene)
        std::unordered_map<uint32_t, uint32_t> raw_max_by_ur;
        raw_max_by_ur.reserve(all_raw.size() * 2);
        std::unordered_map<uint64_t, uint32_t> raw_by_ur_gene;
        raw_by_ur_gene.reserve(all_raw.size() * 2);
        for (const auto &gr : all_raw) {
            uint32_t &rm = raw_max_by_ur[gr.ub];
            if (gr.cnt > rm) rm = gr.cnt;
            uint64_t rk = (static_cast<uint64_t>(gr.ub) << 18) | static_cast<uint64_t>(gr.gene);
            raw_by_ur_gene[rk] = gr.cnt;
        }

        std::unordered_map<uint32_t, uint32_t> gene_counts;
        for (const auto &kv : best_by_ub) {
            if (kv.second.tied) continue;
            uint32_t ub = kv.first;
            uint32_t bg = kv.second.best_gene;
            auto rm_it = raw_max_by_ur.find(ub);
            if (rm_it != raw_max_by_ur.end()) {
                uint64_t rk = (static_cast<uint64_t>(ub) << 18) | static_cast<uint64_t>(bg);
                auto rg_it = raw_by_ur_gene.find(rk);
                uint32_t raw_win = (rg_it != raw_by_ur_gene.end()) ? rg_it->second : 0u;
                if (raw_win < rm_it->second) continue;  // STAR 2.7.11a exact pre-CR veto!
            }
            gene_counts[bg] += 1u;
        }
        vector<std::pair<uint32_t, uint32_t>> sorted_gc(gene_counts.begin(), gene_counts.end());
        std::sort(sorted_gc.begin(), sorted_gc.end());
        for (const auto &kv : sorted_gc) {
            out_entries.push_back(MtxEntry{kv.first + 1u, cb_idx + 1u, kv.second});
        }
    } else {
        std::unordered_map<uint32_t, uint32_t> gene_counts;
        for (const auto &gu : all_corr) gene_counts[gu.gene] += 1u;
        vector<std::pair<uint32_t, uint32_t>> sorted_gc(gene_counts.begin(), gene_counts.end());
        std::sort(sorted_gc.begin(), sorted_gc.end());
        for (const auto &kv : sorted_gc) {
            out_entries.push_back(MtxEntry{kv.first + 1u, cb_idx + 1u, kv.second});
        }
    }
}

// Stream MatrixMarket integer coordinate file (plain or .gz) and sum column 3 in O(1) RAM
static int64_t sum_mtx_total_umis(const std::filesystem::path &mat_dir) {
    namespace fs = std::filesystem;
    fs::path mp = fs::exists(mat_dir / "matrix.mtx.gz") ? (mat_dir / "matrix.mtx.gz") : (mat_dir / "matrix.mtx");
    if (!fs::exists(mp)) return -1;
    gzFile gz = gzopen(mp.string().c_str(), "rb");
    if (!gz) return -1;
    gzbuffer(gz, 1 << 20);
    vector<char> buf(1 << 14);
    bool seen_dim = false;
    int64_t total = 0;
    while (gzgets(gz, buf.data(), static_cast<int>(buf.size())) != nullptr) {
        const char *p = buf.data();
        if (*p == '%' || *p == '\n' || *p == '\r' || *p == '\0') continue;
        if (!seen_dim) { seen_dim = true; continue; }
        char *ep = nullptr;
        (void)std::strtoll(p, &ep, 10);       // row
        if (ep == p) continue;
        (void)std::strtoll(ep, &ep, 10);      // col
        int64_t val = std::strtoll(ep, &ep, 10);
        if (val > 0) total += val;
    }
    gzclose(gz);
    return total;
}

static void write_10x_mtx_dir(
    const std::filesystem::path &out_dir,
    const vector<string> &bcs,
    const vector<string> &feats,
    const vector<MtxEntry> &entries,
    uint64_t &total_umis_out
) {
    std::filesystem::create_directories(out_dir);
    auto write_gz_lines = [](const string &p, const vector<string> &lines) {
        gzFile gz = gzopen(p.c_str(), "wb1");
        if (!gz) throw std::runtime_error("Cannot write: " + p);
        gzbuffer(gz, 1 << 20);
        for (const auto &l : lines) {
            if (!l.empty() && gzwrite(gz, l.data(), static_cast<unsigned>(l.size())) <= 0) {
                gzclose(gz);
                throw std::runtime_error("Write error: " + p);
            }
            if (gzwrite(gz, "\n", 1) <= 0) {
                gzclose(gz);
                throw std::runtime_error("Write error: " + p);
            }
        }
        if (gzclose(gz) != Z_OK) throw std::runtime_error("Write error: " + p);
    };
    write_gz_lines((out_dir / "barcodes.tsv.gz").string(), bcs);
    write_gz_lines((out_dir / "features.tsv.gz").string(), feats);

    string mtx_out = (out_dir / "matrix.mtx.gz").string();
    gzFile mgz = gzopen(mtx_out.c_str(), "wb1");
    if (!mgz) throw std::runtime_error("Cannot write: " + mtx_out);
    gzbuffer(mgz, 1 << 20);
    {
        std::ostringstream oss;
        oss << "%%MatrixMarket matrix coordinate integer general\n%\n"
            << feats.size() << " " << bcs.size() << " " << entries.size() << "\n";
        string hdr_s = oss.str();
        if (gzwrite(mgz, hdr_s.data(), static_cast<unsigned>(hdr_s.size())) <= 0) {
            gzclose(mgz);
            throw std::runtime_error("Write error: " + mtx_out);
        }
    }
    total_umis_out = 0;
    string line_buf;
    line_buf.reserve(1 << 20);
    auto append_u32 = [](string &dst, uint32_t v) {
        char tmp[16];
        char *p = tmp + sizeof(tmp);
        do {
            *--p = static_cast<char>('0' + (v % 10u));
            v /= 10u;
        } while (v != 0u);
        dst.append(p, static_cast<size_t>((tmp + sizeof(tmp)) - p));
    };
    for (const auto &e : entries) {
        total_umis_out += e.val;
        append_u32(line_buf, e.gene1);
        line_buf.push_back(' ');
        append_u32(line_buf, e.cb1);
        line_buf.push_back(' ');
        append_u32(line_buf, e.val);
        line_buf.push_back('\n');
        if (line_buf.size() >= (1u << 19)) {
            if (gzwrite(mgz, line_buf.data(), static_cast<unsigned>(line_buf.size())) <= 0) {
                gzclose(mgz);
                throw std::runtime_error("Write error: " + mtx_out);
            }
            line_buf.clear();
        }
    }
    if (!line_buf.empty() && gzwrite(mgz, line_buf.data(), static_cast<unsigned>(line_buf.size())) <= 0) {
        gzclose(mgz);
        throw std::runtime_error("Write error: " + mtx_out);
    }
    if (gzclose(mgz) != Z_OK) throw std::runtime_error("Write error: " + mtx_out);
}

}  // namespace

int main(int argc, char **argv) {
    string bam_path, mask_path, ref_matrix_dir, out_dir, gtf_path;
    string filt_ref_dir, filt_out_dir, drop_raw_bc_path, drop_filt_bc_path;
    string feature_mode = "gx_tag";          // gx_tag (Dapu GeneFull) | GeneFull_Ex50pAS (Singleron)
    string umi_dedup = "1MM_CR";             // 1MM_CR | 1MM_All | 1MM_All_STAR2711
    string umi_filter = "MultiGeneUMI_CR";   // MultiGeneUMI_CR | None
    int umi_len = 0;                         // 0 = auto-detect (8 or 12)
    int star_mask_bits = 10;                 // STAR 2.7.11a default soloUMIlen=10 -> umiMaskLow=(1<<10)-1
    int threads = 8;
    int min_mapq = 0;
    bool cr_tie_merge = true;
    bool require_nh1 = false;
    bool skip_secondary = false;             // STARsolo writes GX on secondary alignments when HI=1 is intergenic!
    bool require_exact_cb = false;           // STARsolo --soloCBmatchWLtype 1MM (Dapu) drops 1MM-only CBs lacking any exact CR==CB read
    bool probe_platform = false;

    for (int i = 1; i < argc; ++i) {
        string a = argv[i];
        if (a == "--bam" && i + 1 < argc) bam_path = argv[++i];
        else if (a == "--read-index" && i + 1 < argc) mask_path = argv[++i];
        else if (a == "--ref-matrix-dir" && i + 1 < argc) ref_matrix_dir = argv[++i];
        else if (a == "--out-dir" && i + 1 < argc) out_dir = argv[++i];
        else if (a == "--filtered-ref-dir" && i + 1 < argc) filt_ref_dir = argv[++i];
        else if (a == "--filtered-out-dir" && i + 1 < argc) filt_out_dir = argv[++i];
        else if (a == "--drop-raw-barcodes" && i + 1 < argc) drop_raw_bc_path = argv[++i];
        else if (a == "--drop-filtered-barcodes" && i + 1 < argc) drop_filt_bc_path = argv[++i];
        else if (a == "--gtf" && i + 1 < argc) gtf_path = argv[++i];
        else if (a == "--feature-mode" && i + 1 < argc) feature_mode = argv[++i];
        else if (a == "--umi-dedup" && i + 1 < argc) umi_dedup = argv[++i];
        else if (a == "--umi-filter" && i + 1 < argc) umi_filter = argv[++i];
        else if (a == "--umi-len" && i + 1 < argc) umi_len = std::atoi(argv[++i]);
        else if (a == "--star-mask-bits" && i + 1 < argc) star_mask_bits = std::atoi(argv[++i]);
        else if (a == "--threads" && i + 1 < argc) threads = std::max(1, std::atoi(argv[++i]));
        else if (a == "--min-mapq" && i + 1 < argc) min_mapq = std::atoi(argv[++i]);
        else if (a == "--require-nh1") require_nh1 = true;
        else if (a == "--skip-secondary") skip_secondary = true;
        else if (a == "--require-exact-cb") require_exact_cb = true;
        else if (a == "--no-cr-tie-merge") cr_tie_merge = false;
        else if (a == "--probe-platform") probe_platform = true;
        else {
            std::cerr << "Unknown argument: " << a << "\n";
            return 2;
        }
    }

    if (probe_platform) {
        if (bam_path.empty()) {
            std::cerr << "Usage: bam_recount_engine --probe-platform --bam ORIG.bam\n";
            return 2;
        }
        samFile *pin = sam_open(bam_path.c_str(), "rb");
        if (!pin) { std::cerr << "[ERROR] Cannot open BAM: " << bam_path << "\n"; return 5; }
        sam_hdr_t *phdr = sam_hdr_read(pin);
        if (!phdr) { sam_close(pin); return 6; }
        bam1_t *prec = bam_init1();
        vector<int> ur_lens;
        ur_lens.reserve(64);
        bool has_dapu_tag = false;
        size_t scanned = 0;
        while (scanned < 20000 && ur_lens.size() < 50 && sam_read1(pin, phdr, prec) >= 0) {
            ++scanned;
            if (get_z_tag(prec, "sS") != nullptr || get_z_tag(prec, "gx") != nullptr) {
                has_dapu_tag = true;
            }
            const char *ur = get_z_tag(prec, "UR");
            if (ur && ur[0] != '\0' && !(ur[0] == '-' && ur[1] == '\0')) {
                ur_lens.push_back(static_cast<int>(std::strlen(ur)));
            }
        }
        bam_destroy1(prec);
        sam_hdr_destroy(phdr);
        sam_close(pin);
        int med_ur = 0;
        if (!ur_lens.empty()) {
            std::sort(ur_lens.begin(), ur_lens.end());
            med_ur = ur_lens[ur_lens.size() / 2];
        }
        string plat = (!has_dapu_tag && med_ur >= 11) ? "singleron" : "dapu";
        std::cout << "{\"platform\": \"" << plat << "\", \"n_ur_sampled\": " << ur_lens.size()
                  << ", \"median_ur_len\": " << med_ur
                  << ", \"has_dapu_tag\": " << (has_dapu_tag ? "true" : "false") << "}\n";
        return 0;
    }
    if (bam_path.empty() || ref_matrix_dir.empty() || out_dir.empty()) {
        std::cerr << "Usage: bam_recount_engine --bam ORIG.bam [--read-index MASK.bin.gz] "
                  << "--ref-matrix-dir ORIG_RAW_DIR --out-dir OUT_RAW_DIR "
                  << "[--filtered-ref-dir ORIG_FILT_DIR --filtered-out-dir OUT_FILT_DIR] "
                  << "[--drop-raw-barcodes FILE] [--drop-filtered-barcodes FILE] "
                  << "[--feature-mode gx_tag|GeneFull_Ex50pAS] [--gtf FILE] "
                  << "[--umi-dedup 1MM_CR|1MM_All|1MM_All_STAR2711] [--umi-filter MultiGeneUMI_CR|None] [--threads 8]\n";
        return 2;
    }

    namespace fs = std::filesystem;
    fs::create_directories(out_dir);

    // 1. Load barcodes & features from reference raw matrix directory
    string bc_in = fs::exists(fs::path(ref_matrix_dir) / "barcodes.tsv.gz")
        ? (fs::path(ref_matrix_dir) / "barcodes.tsv.gz").string()
        : (fs::path(ref_matrix_dir) / "barcodes.tsv").string();
    string ft_in = fs::exists(fs::path(ref_matrix_dir) / "features.tsv.gz")
        ? (fs::path(ref_matrix_dir) / "features.tsv.gz").string()
        : (fs::path(ref_matrix_dir) / "features.tsv").string();

    vector<string> barcodes = read_lines_gz_or_plain(bc_in);
    vector<string> features = read_lines_gz_or_plain(ft_in);
    if (barcodes.size() >= (1u << 22) || features.size() >= (1u << 18)) {
        std::cerr << "[ERROR] Barcodes (" << barcodes.size() << " >= 4,194,304) or features ("
                  << features.size() << " >= 262,144) exceed 64-bit key capacity!\n";
        return 3;
    }

    auto normalize_cb_into = [](const char *s, string &out) {
        out.clear();
        const char *dash = std::strrchr(s, '-');
        bool strip_suf = false;
        if (dash && dash[1] != '\0') {
            strip_suf = true;
            for (const char *p = dash + 1; *p; ++p) {
                if (*p < '0' || *p > '9') { strip_suf = false; break; }
            }
        }
        const char *end = strip_suf ? dash : (s + std::strlen(s));
        for (const char *p = s; p < end; ++p) {
            if (*p != '_') out.push_back(*p);
        }
    };
    auto normalize_cb = [&](const char *s) -> string {
        string out;
        out.reserve(32);
        normalize_cb_into(s, out);
        return out;
    };

    // Keep backing storage immutable before inserting string_view keys (zero-allocation lookups!)
    vector<string> norm_cb_storage;
    norm_cb_storage.reserve(barcodes.size());
    for (size_t i = 0; i < barcodes.size(); ++i) {
        norm_cb_storage.push_back(normalize_cb(barcodes[i].c_str()));
    }
    std::unordered_map<std::string_view, uint32_t> cb_to_idx;
    cb_to_idx.reserve(barcodes.size() * 2);
    for (uint32_t i = 0; i < barcodes.size(); ++i) {
        cb_to_idx[std::string_view(barcodes[i])] = i;
        if (!norm_cb_storage[i].empty() && norm_cb_storage[i] != barcodes[i]) {
            cb_to_idx.emplace(std::string_view(norm_cb_storage[i]), i);
        }
    }

    constexpr uint32_t kAmbigGene = 0xFFFFFFFFu;
    std::unordered_map<std::string_view, uint32_t> gene_to_idx;
    std::unordered_map<std::string_view, uint32_t> gene_nover_to_idx;
    std::unordered_map<std::string_view, uint32_t> gene_sym_to_idx;
    gene_to_idx.reserve(features.size() * 2);
    gene_nover_to_idx.reserve(features.size() * 2);
    gene_sym_to_idx.reserve(features.size() * 2);
    for (size_t i = 0; i < features.size(); ++i) {
        uint32_t gi = static_cast<uint32_t>(i);
        std::string_view fv(features[i]);
        size_t t1 = fv.find('\t');
        std::string_view gid = (t1 == std::string_view::npos) ? fv : fv.substr(0, t1);
        gene_to_idx[gid] = gi;
        size_t dot = gid.find('.');
        std::string_view nover = (dot == std::string_view::npos) ? gid : gid.substr(0, dot);
        auto nit = gene_nover_to_idx.find(nover);
        if (nit == gene_nover_to_idx.end()) gene_nover_to_idx.emplace(nover, gi);
        else nit->second = kAmbigGene;
        if (t1 != std::string_view::npos) {
            size_t t2 = fv.find('\t', t1 + 1);
            std::string_view sym = (t2 == std::string_view::npos) ? fv.substr(t1 + 1) : fv.substr(t1 + 1, t2 - t1 - 1);
            if (!sym.empty()) {
                auto sit = gene_sym_to_idx.find(sym);
                if (sit == gene_sym_to_idx.end()) gene_sym_to_idx.emplace(sym, gi);
                else sit->second = kAmbigGene;
            }
        }
    }

    samFile *in = sam_open(bam_path.c_str(), "rb");
    if (!in) { std::cerr << "[ERROR] Cannot open BAM: " << bam_path << "\n"; return 5; }
    if (threads > 1) hts_set_threads(in, threads);
    sam_hdr_t *hdr = sam_hdr_read(in);
    if (!hdr) { sam_close(in); return 6; }

    ReadMaskReader mask;
    if (!mask_path.empty()) {
        if (!mask.open(mask_path, bam_path, hdr)) {
            sam_hdr_destroy(hdr); sam_close(in); return 7;
        }
    }

    GtfIndex gtf_idx;
    const bool use_ex50pas = (feature_mode == "GeneFull_Ex50pAS");
    if (use_ex50pas) {
        if (gtf_path.empty()) {
            std::cerr << "[ERROR] --feature-mode GeneFull_Ex50pAS requires --gtf <file>\n";
            return 8;
        }
        std::cerr << "[INFO] Loading GTF intervals for GeneFull_Ex50pAS...\n";
        gtf_idx.load(gtf_path, hdr, gene_to_idx);
        std::cerr << "[INFO] GTF loaded.\n";
    }

    // 2. Single sequential scan over BAM (+ lockstep 1-bit mask), partitioning (cb, gene, raw_UR)
    //    into K contiguous CB-range flat buckets (zero unordered_map heap nodes, parallel sort & UMI collapse!).
    constexpr size_t kNumBuckets = 64;
    constexpr size_t kBucketFlushCap = 1000000;
    const size_t n_bcs_safe = std::max<size_t>(1, barcodes.size());
    auto bucket_of = [&](uint32_t cb_i) -> size_t {
        return (static_cast<size_t>(cb_i) * kNumBuckets) / n_bcs_safe;
    };

    vector<vector<uint64_t>> bucket_raw(kNumBuckets);
    vector<vector<std::pair<uint64_t, uint32_t>>> bucket_agg(kNumBuckets);

    auto compress_bucket = [](vector<uint64_t> &raw, vector<std::pair<uint64_t, uint32_t>> &agg) {
        if (raw.empty()) return;
        std::sort(raw.begin(), raw.end());
        if (agg.empty()) {
            agg.reserve(raw.size() / 2 + 16);
            size_t i = 0, n = raw.size();
            while (i < n) {
                uint64_t k = raw[i];
                size_t j = i + 1;
                while (j < n && raw[j] == k) ++j;
                agg.emplace_back(k, static_cast<uint32_t>(j - i));
                i = j;
            }
        } else {
            vector<std::pair<uint64_t, uint32_t>> merged;
            merged.reserve(agg.size() + raw.size() / 2 + 16);
            size_t ai = 0, an = agg.size();
            size_t ri = 0, rn = raw.size();
            while (ai < an && ri < rn) {
                uint64_t rk = raw[ri];
                size_t rj = ri + 1;
                while (rj < rn && raw[rj] == rk) ++rj;
                uint32_t rcnt = static_cast<uint32_t>(rj - ri);
                while (ai < an && agg[ai].first < rk) {
                    merged.push_back(agg[ai++]);
                }
                if (ai < an && agg[ai].first == rk) {
                    merged.emplace_back(rk, agg[ai].second + rcnt);
                    ++ai;
                } else {
                    merged.emplace_back(rk, rcnt);
                }
                ri = rj;
            }
            while (ai < an) merged.push_back(agg[ai++]);
            while (ri < rn) {
                uint64_t rk = raw[ri];
                size_t rj = ri + 1;
                while (rj < rn && raw[rj] == rk) ++rj;
                merged.emplace_back(rk, static_cast<uint32_t>(rj - ri));
                ri = rj;
            }
            agg.swap(merged);
        }
        raw.clear();
    };

    bam1_t *rec = bam_init1();
    uint64_t total_reads = 0, masked_reads = 0, counted_reads = 0, unmatched_gx_reads = 0;
    bool any_cr_tag_seen = false;
    int detected_umi_len = umi_len;
    const uint16_t skip_flags = skip_secondary
        ? static_cast<uint16_t>(BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY)
        : static_cast<uint16_t>(BAM_FUNMAP | BAM_FSUPPLEMENTARY);

    // Deduplicate NH>1 alignments that hit the SAME gene multiple times (by 64-bit FNV-1a hash of QNAME + gidx)
    std::unordered_set<uint64_t> seen_nh_gt1;
    seen_nh_gt1.reserve(1 << 20);
    vector<uint8_t> has_exact_cb;
    if (require_exact_cb) has_exact_cb.assign(barcodes.size(), 0);
    string norm_cb_buf;
    norm_cb_buf.reserve(32);
    auto hash_qname_gene = [](const char *qname, uint32_t gidx) -> uint64_t {
        uint64_t h = 14695981039346656037ULL ^ (static_cast<uint64_t>(gidx) * 1099511628211ULL);
        for (const unsigned char *p = reinterpret_cast<const unsigned char *>(qname); *p; ++p) {
            h ^= static_cast<uint64_t>(*p);
            h *= 1099511628211ULL;
        }
        return h;
    };

    while (sam_read1(in, hdr, rec) >= 0) {
        ++total_reads;
        bool is_contam = false;
        if (!mask.next_is_contaminated(is_contam)) {
            std::cerr << "[ERROR] Mask read failure at read " << total_reads << "\n";
            return 9;
        }
        if (is_contam) { ++masked_reads; continue; }

        // Track exact-match CB anchor reads BEFORE skipping unmapped / GX=="-" reads (matching STARsolo 1MM noMMtoWLwithoutExact)
        const char *cb_s = get_z_tag(rec, "CB");
        if (!cb_s || cb_s[0] == '-' || cb_s[0] == '\0') continue;
        auto cb_it = cb_to_idx.find(std::string_view(cb_s));
        if (cb_it == cb_to_idx.end()) {
            normalize_cb_into(cb_s, norm_cb_buf);
            cb_it = cb_to_idx.find(std::string_view(norm_cb_buf));
            if (cb_it == cb_to_idx.end()) continue;
        }
        if (require_exact_cb) {
            const char *cr_s = get_z_tag(rec, "CR");
            if (cr_s && cr_s[0] != '\0') {
                any_cr_tag_seen = true;
                if (!has_exact_cb[cb_it->second] && std::strcmp(cr_s, cb_s) == 0) {
                    has_exact_cb[cb_it->second] = 1;
                }
            }
        }

        if (rec->core.flag & skip_flags) continue;
        if (min_mapq > 0 && rec->core.qual < min_mapq) continue;
        int64_t nh = get_i_tag(rec, "NH", 1);
        if (require_nh1 && nh != 1) continue;

        const char *ur_s = get_z_tag(rec, "UR");
        if (!ur_s || ur_s[0] == '-' || ur_s[0] == '\0') continue;
        uint32_t ur_code = 0;
        int cur_ulen = 0;
        if (!encode_umi(ur_s, detected_umi_len, ur_code, cur_ulen)) continue;
        if (umi_len == 0 && cur_ulen > detected_umi_len) detected_umi_len = cur_ulen;

        int32_t gidx = -1;
        const char *gx_s = get_z_tag(rec, "GX");
        bool gx_multi = false;
        if (gx_s && gx_s[0] != '-' && gx_s[0] != '\0') {
            std::string_view gx_sv(gx_s);
            if (gx_sv.find(';') != std::string_view::npos) {
                gx_multi = true;
            } else {
                auto git = gene_to_idx.find(gx_sv);
                if (git != gene_to_idx.end()) {
                    gidx = static_cast<int32_t>(git->second);
                } else {
                    size_t dot = gx_sv.find('.');
                    std::string_view nover = (dot == std::string_view::npos) ? gx_sv : gx_sv.substr(0, dot);
                    auto nit = gene_nover_to_idx.find(nover);
                    if (nit != gene_nover_to_idx.end() && nit->second != kAmbigGene) {
                        gidx = static_cast<int32_t>(nit->second);
                    } else {
                        auto sit = gene_sym_to_idx.find(gx_sv);
                        if (sit != gene_sym_to_idx.end() && sit->second != kAmbigGene) {
                            gidx = static_cast<int32_t>(sit->second);
                        } else {
                            ++unmatched_gx_reads;
                        }
                    }
                }
            }
        }
        if (gidx < 0 && use_ex50pas) {
            gidx = gtf_idx.assign_genefull_ex50pas(rec, gx_multi);
        }
        if (gidx < 0) continue;

        if (nh > 1) {
            uint64_t qh = hash_qname_gene(bam_get_qname(rec), static_cast<uint32_t>(gidx));
            if (!seen_nh_gt1.insert(qh).second) continue;
        }

        uint32_t cb_i = cb_it->second;
        uint64_t key = (static_cast<uint64_t>(cb_i) << 42) |
                       (static_cast<uint64_t>(static_cast<uint32_t>(gidx)) << 24) |
                       static_cast<uint64_t>(ur_code);
        size_t b = bucket_of(cb_i);
        bucket_raw[b].push_back(key);
        ++counted_reads;
        if (bucket_raw[b].size() >= kBucketFlushCap) {
            compress_bucket(bucket_raw[b], bucket_agg[b]);
        }
    }
    seen_nh_gt1.clear();
    seen_nh_gt1.rehash(0);

    bam_destroy1(rec);
    if (!mask.finish_and_verify()) return 10;
    sam_hdr_destroy(hdr);
    sam_close(in);

    bool eff_require_exact_cb = require_exact_cb;
    if (require_exact_cb && !any_cr_tag_seen && counted_reads > 0) {
        std::cerr << "[WARNING] --require-exact-cb requested, but zero CR:Z tags were observed in BAM; "
                  << "disabling exact-CB filter to prevent empty matrix output.\n";
        eff_require_exact_cb = false;
    }

    // 3 & 4. Parallel per-bucket final sort/merge and exact STARsolo UMI collapsing across `threads`
    vector<vector<MtxEntry>> bucket_entries(kNumBuckets);
    vector<size_t> bucket_unique_tuples(kNumBuckets, 0);
    std::atomic<size_t> next_bucket{0};
    size_t n_workers = std::min<size_t>(static_cast<size_t>(std::max(1, threads)), kNumBuckets);
    vector<std::thread> workers;
    workers.reserve(n_workers);
    for (size_t w = 0; w < n_workers; ++w) {
        workers.emplace_back([&]() {
            while (true) {
                size_t b = next_bucket.fetch_add(1);
                if (b >= kNumBuckets) break;
                compress_bucket(bucket_raw[b], bucket_agg[b]);
                vector<uint64_t>().swap(bucket_raw[b]);
                const auto &items_b = bucket_agg[b];
                bucket_unique_tuples[b] = items_b.size();
                auto &ents_b = bucket_entries[b];
                ents_b.reserve(items_b.size() / 2 + 16);
                size_t idx = 0;
                const size_t n_items = items_b.size();
                while (idx < n_items) {
                    uint32_t cb_i = static_cast<uint32_t>(items_b[idx].first >> 42);
                    size_t j = idx + 1;
                    while (j < n_items && static_cast<uint32_t>(items_b[j].first >> 42) == cb_i) ++j;
                    if (!eff_require_exact_cb || has_exact_cb[cb_i]) {
                        process_one_cell(
                            cb_i, items_b, idx, j,
                            umi_dedup, umi_filter, detected_umi_len, star_mask_bits, cr_tie_merge,
                            ents_b
                        );
                    }
                    idx = j;
                }
                vector<std::pair<uint64_t, uint32_t>>().swap(bucket_agg[b]);
            }
        });
    }
    for (auto &th : workers) th.join();

    size_t total_unique_tuples = 0;
    size_t total_out_entries = 0;
    for (size_t b = 0; b < kNumBuckets; ++b) {
        total_unique_tuples += bucket_unique_tuples[b];
        total_out_entries += bucket_entries[b].size();
    }
    vector<MtxEntry> out_entries;
    out_entries.reserve(total_out_entries);
    for (size_t b = 0; b < kNumBuckets; ++b) {
        out_entries.insert(out_entries.end(), bucket_entries[b].begin(), bucket_entries[b].end());
        vector<MtxEntry>().swap(bucket_entries[b]);
    }

    auto load_norm_drop_set = [&](const string &p) -> std::unordered_set<string> {
        std::unordered_set<string> ds;
        if (p.empty()) return ds;
        for (const auto &line : read_lines_gz_or_plain(p)) {
            string n = normalize_cb(line.c_str());
            if (!n.empty()) ds.insert(std::move(n));
        }
        return ds;
    };

    // 5a. Write raw_clean 10x MTX (applying optional --drop-raw-barcodes in C++ without Python mmread)
    uint64_t total_umis_out = 0;
    uint64_t raw_dropped_umis = 0;
    size_t raw_bcs_end = barcodes.size();
    size_t raw_nnz_out = out_entries.size();
    if (!drop_raw_bc_path.empty()) {
        auto drop_raw = load_norm_drop_set(drop_raw_bc_path);
        vector<uint32_t> raw_remap(barcodes.size(), 0);  // 1-based new col, 0 = dropped
        vector<string> kept_raw_bcs;
        kept_raw_bcs.reserve(barcodes.size());
        for (size_t c = 0; c < barcodes.size(); ++c) {
            if (drop_raw.count(normalize_cb(barcodes[c].c_str())) == 0) {
                kept_raw_bcs.push_back(barcodes[c]);
                raw_remap[c] = static_cast<uint32_t>(kept_raw_bcs.size());
            }
        }
        vector<MtxEntry> raw_kept_entries;
        raw_kept_entries.reserve(out_entries.size());
        for (const auto &e : out_entries) {
            uint32_t nc = raw_remap[e.cb1 - 1u];
            if (nc > 0) raw_kept_entries.push_back(MtxEntry{e.gene1, nc, e.val});
            else raw_dropped_umis += e.val;
        }
        write_10x_mtx_dir(fs::path(out_dir), kept_raw_bcs, features, raw_kept_entries, total_umis_out);
        raw_bcs_end = kept_raw_bcs.size();
        raw_nnz_out = raw_kept_entries.size();
    } else {
        write_10x_mtx_dir(fs::path(out_dir), barcodes, features, out_entries, total_umis_out);
    }

    // 5b. Optionally write filtered_clean 10x MTX directly from in-memory out_entries (0 extra RAM!)
    bool wrote_filtered = false;
    uint64_t filt_umis_out = 0;
    uint64_t filt_dropped_umis = 0;
    size_t filt_bcs_start = 0, filt_bcs_end = 0, filt_nnz_out = 0;
    int64_t ref_filt_total_umis = -1;
    if (!filt_ref_dir.empty() && !filt_out_dir.empty()) {
        string fbc_in = fs::exists(fs::path(filt_ref_dir) / "barcodes.tsv.gz")
            ? (fs::path(filt_ref_dir) / "barcodes.tsv.gz").string()
            : (fs::path(filt_ref_dir) / "barcodes.tsv").string();
        vector<string> f_bcs = read_lines_gz_or_plain(fbc_in);
        filt_bcs_start = f_bcs.size();
        auto drop_filt = load_norm_drop_set(drop_filt_bc_path);

        // Map raw cb_idx -> new 1-based filtered col (or -1 if dropped from filtered, 0 if not in filtered)
        vector<int32_t> raw_to_filt(barcodes.size(), 0);
        vector<string> kept_filt_bcs;
        kept_filt_bcs.reserve(f_bcs.size());
        for (const auto &rbc : f_bcs) {
            auto it = cb_to_idx.find(rbc);
            if (it == cb_to_idx.end()) it = cb_to_idx.find(normalize_cb(rbc.c_str()));
            if (it == cb_to_idx.end()) continue;
            string nbc = normalize_cb(rbc.c_str());
            if (drop_filt.count(nbc) > 0) {
                raw_to_filt[it->second] = -1;
            } else {
                kept_filt_bcs.push_back(rbc);
                raw_to_filt[it->second] = static_cast<int32_t>(kept_filt_bcs.size());
            }
        }
        vector<MtxEntry> filt_entries;
        filt_entries.reserve(out_entries.size() / 2);
        for (const auto &e : out_entries) {
            int32_t fc = raw_to_filt[e.cb1 - 1u];
            if (fc > 0) filt_entries.push_back(MtxEntry{e.gene1, static_cast<uint32_t>(fc), e.val});
            else if (fc < 0) filt_dropped_umis += e.val;
        }
        std::sort(filt_entries.begin(), filt_entries.end(), [](const MtxEntry &a, const MtxEntry &b) {
            if (a.cb1 != b.cb1) return a.cb1 < b.cb1;
            return a.gene1 < b.gene1;
        });
        write_10x_mtx_dir(fs::path(filt_out_dir), kept_filt_bcs, features, filt_entries, filt_umis_out);
        filt_bcs_end = kept_filt_bcs.size();
        filt_nnz_out = filt_entries.size();
        ref_filt_total_umis = sum_mtx_total_umis(fs::path(filt_ref_dir));
        wrote_filtered = true;
    }

    int64_t ref_raw_total_umis = sum_mtx_total_umis(fs::path(ref_matrix_dir));

    std::cout << "{"
              << "\"total_reads_in\": " << total_reads
              << ", \"masked_reads\": " << masked_reads
              << ", \"counted_reads\": " << counted_reads
              << ", \"unmatched_gx_reads\": " << unmatched_gx_reads
              << ", \"any_cr_tag_seen\": " << (any_cr_tag_seen ? "true" : "false")
              << ", \"unique_raw_ur_tuples\": " << total_unique_tuples
              << ", \"out_nnz\": " << raw_nnz_out
              << ", \"out_total_umis\": " << total_umis_out
              << ", \"ref_raw_total_umis\": " << ref_raw_total_umis
              << ", \"raw_dropped_barcode_umis\": " << raw_dropped_umis
              << ", \"raw_barcodes_start\": " << barcodes.size()
              << ", \"raw_barcodes_end\": " << raw_bcs_end
              << ", \"wrote_filtered\": " << (wrote_filtered ? "true" : "false")
              << ", \"ref_filtered_total_umis\": " << ref_filt_total_umis
              << ", \"filtered_out_nnz\": " << filt_nnz_out
              << ", \"filtered_out_total_umis\": " << filt_umis_out
              << ", \"filtered_dropped_barcode_umis\": " << filt_dropped_umis
              << ", \"filtered_barcodes_start\": " << filt_bcs_start
              << ", \"filtered_barcodes_end\": " << filt_bcs_end
              << ", \"umi_len\": " << detected_umi_len
              << ", \"feature_mode\": \"" << feature_mode << "\""
              << ", \"umi_dedup\": \"" << umi_dedup << "\""
              << ", \"umi_filter\": \"" << umi_filter << "\""
              << "}\n";
    return 0;
}
