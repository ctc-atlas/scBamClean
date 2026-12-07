// Fast sequential chromosome-parallel T4 SNP pileup engine using htslib.
// Streams each chromosome sequentially (zero random .bai seeks per SNP) with
// UMI-level deduplication matching cellsnp-lite defaults (--minMAPQ 20, --minLEN 30,
// --exclFLAG UNMAP|SECONDARY|QCFAIL, --UMItag UB, --cellTAG CB, --minCOUNT 20).
//
// Outputs a compact binary sparse file directly readable by NumPy/SciPy:
//   Header: uint32 magic (0x54345055), uint32 n_snps_out, uint32 n_cells, uint64 n_nnz
//   SNP table (n_snps_out records): int32 chrom_idx, int32 pos_1based
//   Triplets (n_nnz records): uint32 snp_idx, uint32 cell_idx, uint16 ad, uint16 dp
//   Chrom names file or embedded: chrom_idx corresponds to VCF chrom string table in header.

#include <htslib/sam.h>
#include <zlib.h>

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <fstream>
#include <iostream>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

struct SnpSite {
    int32_t pos0;   // 0-based position
    uint8_t ref_b;  // 0=A,1=C,2=G,3=T
    uint8_t alt_b;  // 0=A,1=C,2=G,3=T
};

struct OutSnp {
    int32_t tid;
    int32_t pos1;
};

struct Triplet {
    uint32_t snp_idx;
    uint32_t cell_idx;
    uint16_t ad;
    uint16_t dp;
};

struct ActiveSnp {
    int32_t pos0;
    uint8_t ref_b;
    uint8_t alt_b;
    // key = (cell_id << 28) | umi_hash28; val = (ref_cnt) | (alt_cnt << 10) | (oth_cnt << 20)
    std::unordered_map<uint64_t, uint32_t> umi_votes;
};

static inline int8_t char_to_base2(char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

static inline int8_t bam_nt16_to_base2(uint8_t code) {
    // htslib 4-bit encoding: =ACMGRSVTWYHKDBN -> 1=A, 2=C, 4=G, 8=T
    switch (code) {
        case 1: return 0;
        case 2: return 1;
        case 4: return 2;
        case 8: return 3;
        default: return -1;
    }
}

static inline uint64_t encode_umi28(const char* s) {
    // Up to 14bp exact 2-bit encoding (covers 8bp Dapu, 12bp Singleron/10x)
    uint64_t h = 0;
    int len = 0;
    for (; s[len] != '\0' && len < 14; ++len) {
        int8_t b = char_to_base2(s[len]);
        h = (h << 2) | (uint64_t)(b >= 0 ? b : 0);
    }
    return h & 0x0FFFFFFFULL;
}

static inline std::string strip_chr(const std::string& c) {
    if (c.size() > 3 && c[0] == 'c' && c[1] == 'h' && c[2] == 'r') return c.substr(3);
    return c;
}

static inline void normalize_cb_into(const char* s, std::string& out) {
    out.clear();
    if (!s || s[0] == '\0') return;
    const char* end = s + std::strlen(s);
    const char* dash = std::strrchr(s, '-');
    if (dash && dash[1] != '\0') {
        bool all_digits = true;
        for (const char* p = dash + 1; *p; ++p) {
            if (*p < '0' || *p > '9') { all_digits = false; break; }
        }
        if (all_digits) end = dash;
    }
    for (const char* p = s; p < end; ++p) {
        if (*p != '_') out.push_back(*p);
    }
}

static inline void resolve_lane_into(const char* qname, const bam1_t* rec, std::string& out) {
    out.clear();
    if (qname && *qname) {
        size_t first_colon = std::string::npos;
        size_t fourth_colon = std::string::npos;
        size_t len = 0;
        int colons = 0;
        for (; qname[len] != '\0'; ++len) {
            if (qname[len] == ':') {
                ++colons;
                if (colons == 1) first_colon = len;
                else if (colons == 4) fourth_colon = len;
            }
        }
        size_t mgi_limit = (first_colon != std::string::npos) ? first_colon : len;
        for (size_t i = 1; i + 3 < mgi_limit; ++i) {
            if (qname[i] != 'L' || !std::isdigit(static_cast<unsigned char>(qname[i + 1]))) continue;
            size_t j = i + 2;
            while (j < mgi_limit && std::isdigit(static_cast<unsigned char>(qname[j]))) ++j;
            if (j + 1 < mgi_limit && qname[j] == 'C' && std::isdigit(static_cast<unsigned char>(qname[j + 1]))) {
                out.assign(qname, j);
                return;
            }
        }
        if (fourth_colon != std::string::npos) {
            out.assign(qname, fourth_colon);
            return;
        }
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
    uint8_t* rg_aux = bam_aux_get(rec, "RG");
    if (rg_aux && *rg_aux == 'Z') {
        const char* rg = bam_aux2Z(rg_aux);
        if (rg && *rg) {
            out.assign("RG:");
            out.append(rg);
            return;
        }
    }
    out.assign("UNRESOLVED");
}

struct ExclMolKey {
    uint64_t cell_umi;
    uint16_t lane_id;
    bool operator==(const ExclMolKey& o) const noexcept {
        return cell_umi == o.cell_umi && lane_id == o.lane_id;
    }
};

struct ExclMolKeyHash {
    size_t operator()(const ExclMolKey& k) const noexcept {
        uint64_t x = k.cell_umi ^ (static_cast<uint64_t>(k.lane_id) * 0x9e3779b97f4a7c15ULL);
        x ^= x >> 30;
        x *= 0xbf58476d1ce4e5b9ULL;
        x ^= x >> 31;
        return static_cast<size_t>(x);
    }
};

struct ExcludedMolecules {
    std::unordered_map<std::string, uint16_t> lane_to_id;
    std::unordered_set<ExclMolKey, ExclMolKeyHash> keys;

    bool empty() const noexcept { return keys.empty(); }

    bool load(const std::string& path, const std::unordered_map<std::string, uint32_t>& bc_map) {
        std::ifstream ifs(path);
        if (!ifs) {
            std::cerr << "[ERROR] Cannot open --exclude-molecules file: " << path << "\n";
            return false;
        }
        std::string line, norm_cb;
        norm_cb.reserve(32);
        bool first = true;
        while (std::getline(ifs, line)) {
            while (!line.empty() && (line.back() == '\r' || line.back() == '\n')) line.pop_back();
            if (line.empty()) continue;
            if (first && line.rfind("lane\tcb\tub", 0) == 0) { first = false; continue; }
            first = false;
            size_t t1 = line.find('\t'); if (t1 == std::string::npos) continue;
            size_t t2 = line.find('\t', t1 + 1); if (t2 == std::string::npos) continue;
            size_t t3 = line.find('\t', t2 + 1);
            std::string lane = line.substr(0, t1);
            std::string cb = line.substr(t1 + 1, t2 - t1 - 1);
            std::string ub = (t3 == std::string::npos) ? line.substr(t2 + 1) : line.substr(t2 + 1, t3 - t2 - 1);
            if (lane.empty() || cb.empty() || ub.empty()) continue;

            auto cbit = bc_map.find(cb);
            if (cbit == bc_map.end()) {
                normalize_cb_into(cb.c_str(), norm_cb);
                cbit = bc_map.find(norm_cb);
                if (cbit == bc_map.end()) continue;
            }
            uint16_t lid = 0;
            auto lit = lane_to_id.find(lane);
            if (lit != lane_to_id.end()) {
                lid = lit->second;
            } else {
                if (lane_to_id.size() >= 65535u) continue;
                lid = static_cast<uint16_t>(lane_to_id.size());
                lane_to_id.emplace(lane, lid);
            }
            uint64_t cu = (static_cast<uint64_t>(cbit->second) << 28) | encode_umi28(ub.c_str());
            keys.insert(ExclMolKey{cu, lid});
        }
        return true;
    }
};

static bool load_vcf_snps(
    const std::string& vcf_path,
    std::unordered_map<std::string, std::vector<SnpSite>>& snps_by_chrom
) {
    gzFile gz = gzopen(vcf_path.c_str(), "rb");
    if (!gz) {
        std::cerr << "[ERROR] Cannot open VCF: " << vcf_path << "\n";
        return false;
    }
    gzbuffer(gz, 1 << 20);
    std::vector<char> buf(1 << 16);
    while (gzgets(gz, buf.data(), (int)buf.size()) != nullptr) {
        if (buf[0] == '#' || buf[0] == '\n' || buf[0] == '\0') continue;
        // chrom \t pos \t id \t ref \t alt ...
        char* p1 = std::strchr(buf.data(), '\t'); if (!p1) continue;
        char* p2 = std::strchr(p1 + 1, '\t'); if (!p2) continue;
        char* p3 = std::strchr(p2 + 1, '\t'); if (!p3) continue;
        char* p4 = std::strchr(p3 + 1, '\t'); if (!p4) continue;
        char* p5 = std::strchr(p4 + 1, '\t'); if (!p5) continue;

        if ((p4 - (p3 + 1)) != 1 || (p5 - (p4 + 1)) != 1) continue;  // biallelic single-base SNP only
        int8_t rb = char_to_base2(p3[1]);
        int8_t ab = char_to_base2(p4[1]);
        if (rb < 0 || ab < 0 || rb == ab) continue;

        std::string chrom(buf.data(), p1 - buf.data());
        int32_t pos1 = std::atoi(p1 + 1);
        if (pos1 <= 0) continue;
        snps_by_chrom[strip_chr(chrom)].push_back(SnpSite{pos1 - 1, (uint8_t)rb, (uint8_t)ab});
    }
    gzclose(gz);

    for (auto& kv : snps_by_chrom) {
        auto& v = kv.second;
        std::sort(v.begin(), v.end(), [](const SnpSite& a, const SnpSite& b) {
            return a.pos0 < b.pos0;
        });
        v.erase(std::unique(v.begin(), v.end(), [](const SnpSite& a, const SnpSite& b) {
            return a.pos0 == b.pos0;
        }), v.end());
    }
    return true;
}

static bool load_barcodes(
    const std::string& bc_path,
    std::unordered_map<std::string, uint32_t>& bc_map,
    uint32_t& n_cells
) {
    std::ifstream ifs(bc_path);
    if (!ifs) {
        std::cerr << "[ERROR] Cannot open barcodes: " << bc_path << "\n";
        return false;
    }
    std::string line;
    std::string norm;
    norm.reserve(32);
    n_cells = 0;
    while (std::getline(ifs, line)) {
        while (!line.empty() && (line.back() == '\r' || line.back() == '\n' || line.back() == ' ')) {
            line.pop_back();
        }
        if (line.empty()) continue;
        // Support exact CB tag as written in barcodes.tsv
        bc_map[line] = n_cells;
        // Also support normalized fallback (strip '_' and trailing '-<digits>') for Dapu / Singleron cross-format matching
        normalize_cb_into(line.c_str(), norm);
        if (!norm.empty() && norm != line && bc_map.find(norm) == bc_map.end()) {
            bc_map[norm] = n_cells;
        }
        n_cells++;
    }
    return n_cells > 0;
}

struct ChromOutput {
    std::vector<OutSnp> snps;
    std::vector<Triplet> triplets;  // snp_idx is local to this chrom
};

static inline void flush_active_snp(
    ActiveSnp& asnp,
    int32_t tid,
    uint32_t min_count,
    uint32_t n_real_cells,
    ChromOutput& out
) {
    if (asnp.umi_votes.size() < min_count) {
        asnp.umi_votes.clear();
        return;
    }
    // Aggregate UMI-collapsed ref/alt counts per cell
    std::unordered_map<uint32_t, uint32_t> cell_counts;  // val = (ad << 16) | dp
    cell_counts.reserve(std::min<size_t>(asnp.umi_votes.size(), 256));
    uint32_t tot_dp = 0;
    for (const auto& kv : asnp.umi_votes) {
        uint32_t cell_id = (uint32_t)(kv.first >> 28);
        uint32_t v = kv.second;
        uint32_t rc = v & 0x3FFU;
        uint32_t ac = (v >> 10) & 0x3FFU;
        uint32_t oc = (v >> 20) & 0x3FFU;
        if (rc > ac && rc >= oc) {
            uint32_t &cc = cell_counts[cell_id];
            if ((cc & 0xFFFFU) < 0xFFFFU) cc += 1U;  // dp += 1
            if (cell_id < n_real_cells) tot_dp++;
        } else if (ac > rc && ac >= oc) {
            uint32_t &cc = cell_counts[cell_id];
            if ((cc & 0xFFFFU) < 0xFFFFU && (cc >> 16) < 0xFFFFU) cc += (1U << 16) | 1U;  // ad += 1, dp += 1
            if (cell_id < n_real_cells) tot_dp++;
        }
    }
    asnp.umi_votes.clear();
    if (tot_dp < min_count) return;

    uint32_t local_snp_idx = (uint32_t)out.snps.size();
    out.snps.push_back(OutSnp{tid, asnp.pos0 + 1});
    for (const auto& kv : cell_counts) {
        uint16_t ad = (uint16_t)(kv.second >> 16);
        uint16_t dp = (uint16_t)(kv.second & 0xFFFFU);
        if (dp > 0) {
            out.triplets.push_back(Triplet{local_snp_idx, kv.first, ad, dp});
        }
    }
}

static void process_chromosome(
    const std::string& bam_path,
    int32_t tid,
    const std::vector<SnpSite>& snps,
    const std::unordered_map<std::string, uint32_t>& bc_map,
    const ExcludedMolecules& excl_mols,
    const std::vector<uint32_t>& cell_to_shadow,
    const ExcludedMolecules& rescue_excl_mols,
    uint32_t n_real_cells,
    int min_mapq,
    int min_bq,
    int min_len,
    uint32_t min_count,
    ChromOutput& out
) {
    if (snps.empty()) return;
    samFile* fp = sam_open(bam_path.c_str(), "r");
    if (!fp) return;
    bam_hdr_t* hdr = sam_hdr_read(fp);
    hts_idx_t* idx = sam_index_load(fp, bam_path.c_str());
    if (!hdr || !idx) {
        if (idx) hts_idx_destroy(idx);
        if (hdr) bam_hdr_destroy(hdr);
        sam_close(fp);
        return;
    }

    // Single sequential iterator spanning [first_snp, last_snp+1) on this chromosome!
    int64_t reg_beg = snps.front().pos0;
    int64_t reg_end = snps.back().pos0 + 1;
    hts_itr_t* itr = sam_itr_queryi(idx, tid, reg_beg, reg_end);
    if (!itr) {
        hts_idx_destroy(idx);
        bam_hdr_destroy(hdr);
        sam_close(fp);
        return;
    }

    bam1_t* b = bam_init1();
    std::deque<ActiveSnp> active;
    size_t next_snp = 0;
    const size_t n_snps = snps.size();
    const uint16_t excl_flag = BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FQCFAIL;
    std::string norm_cb_buf;
    norm_cb_buf.reserve(32);
    std::string lane_buf;
    lane_buf.reserve(64);
    const bool has_excl = !excl_mols.empty();
    const bool has_shadow = !cell_to_shadow.empty();
    const bool has_rescue_excl = !rescue_excl_mols.empty();

    while (sam_itr_next(fp, itr, b) >= 0) {
        const uint16_t flag = b->core.flag;
        if (flag & excl_flag) continue;
        if (b->core.qual < min_mapq) continue;

        int32_t rstart = (int32_t)b->core.pos;
        // Flush any active SNPs strictly behind rstart
        while (!active.empty() && active.front().pos0 < rstart) {
            flush_active_snp(active.front(), tid, min_count, n_real_cells, out);
            active.pop_front();
        }
        // Advance next_snp past rstart
        while (next_snp < n_snps && snps[next_snp].pos0 < rstart) {
            next_snp++;
        }

        // Quick reject if no SNP can overlap this read
        int32_t rend = (int32_t)bam_endpos(b);
        if (active.empty() && (next_snp >= n_snps || snps[next_snp].pos0 >= rend)) {
            continue;
        }

        // Check CB tag early (most reads not in filtered cells or missing CB)
        uint8_t* cb_aux = bam_aux_get(b, "CB");
        if (!cb_aux) continue;
        const char* cb_str = bam_aux2Z(cb_aux);
        if (!cb_str || cb_str[0] == '-' || cb_str[0] == '\0') continue;
        auto cb_it = bc_map.find(cb_str);
        if (cb_it == bc_map.end()) {
            normalize_cb_into(cb_str, norm_cb_buf);
            cb_it = bc_map.find(norm_cb_buf);
            if (cb_it == bc_map.end()) continue;
        }
        uint32_t cell_id = cb_it->second;

        // Check UB tag
        uint8_t* ub_aux = bam_aux_get(b, "UB");
        if (!ub_aux) continue;
        const char* ub_str = bam_aux2Z(ub_aux);
        if (!ub_str || ub_str[0] == '-' || ub_str[0] == '\0') continue;

        // Check mapped aligned length >= min_len (matching cellsnp-lite)
        const uint32_t* cigar = bam_get_cigar(b);
        const uint32_t n_cigar = b->core.n_cigar;
        int aligned_len = 0;
        for (uint32_t k = 0; k < n_cigar; ++k) {
            int op = bam_cigar_op(cigar[k]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                aligned_len += (int)bam_cigar_oplen(cigar[k]);
            }
        }
        if (aligned_len < min_len) continue;

        // Bring all SNPs with pos0 < rend into active deque
        while (next_snp < n_snps && snps[next_snp].pos0 < rend) {
            const auto& s = snps[next_snp];
            active.push_back(ActiveSnp{s.pos0, s.ref_b, s.alt_b, {}});
            next_snp++;
        }
        if (active.empty()) continue;

        uint64_t umi28 = encode_umi28(ub_str);
        uint64_t umi_key = ((uint64_t)cell_id << 28) | umi28;
        bool lane_resolved = false;
        if (has_excl) {
            resolve_lane_into(bam_get_qname(b), b, lane_buf);
            lane_resolved = true;
            auto lit = excl_mols.lane_to_id.find(lane_buf);
            if (lit != excl_mols.lane_to_id.end() &&
                excl_mols.keys.count(ExclMolKey{umi_key, lit->second}) > 0) {
                continue;
            }
        }
        uint32_t shadow_id = (has_shadow && cell_id < cell_to_shadow.size()) ? cell_to_shadow[cell_id] : UINT32_MAX;
        uint64_t shadow_umi_key = 0;
        if (shadow_id != UINT32_MAX) {
            if (has_rescue_excl) {
                if (!lane_resolved) {
                    resolve_lane_into(bam_get_qname(b), b, lane_buf);
                    lane_resolved = true;
                }
                auto rlit = rescue_excl_mols.lane_to_id.find(lane_buf);
                if (rlit != rescue_excl_mols.lane_to_id.end() &&
                    rescue_excl_mols.keys.count(ExclMolKey{umi_key, rlit->second}) > 0) {
                    shadow_id = UINT32_MAX;
                }
            }
            if (shadow_id != UINT32_MAX) {
                shadow_umi_key = ((uint64_t)shadow_id << 28) | umi28;
            }
        }
        const uint8_t* seq = bam_get_seq(b);
        const uint8_t* qual = bam_get_qual(b);

        // Walk CIGAR once and intersect with active SNPs in O(n_cigar + active_overlapping)
        int32_t ref_pos = rstart;
        int32_t q_pos = 0;
        size_t a_idx = 0;
        const size_t a_sz = active.size();

        for (uint32_t k = 0; k < n_cigar && a_idx < a_sz; ++k) {
            int op = bam_cigar_op(cigar[k]);
            int32_t len = (int32_t)bam_cigar_oplen(cigar[k]);
            if (op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF) {
                int32_t seg_end = ref_pos + len;
                while (a_idx < a_sz && active[a_idx].pos0 < ref_pos) a_idx++;
                while (a_idx < a_sz && active[a_idx].pos0 < seg_end) {
                    int32_t offset = active[a_idx].pos0 - ref_pos;
                    int32_t qp = q_pos + offset;
                    if (qp >= 0 && qp < b->core.l_qseq && qual[qp] >= min_bq) {
                        int8_t b2 = bam_nt16_to_base2(bam_seqi(seq, qp));
                        auto add_vote = [&](uint64_t ukey) {
                            uint32_t& vote = active[a_idx].umi_votes[ukey];
                            if (b2 == (int8_t)active[a_idx].ref_b) {
                                if ((vote & 0x3FFU) < 1000U) vote += 1U;
                            } else if (b2 == (int8_t)active[a_idx].alt_b) {
                                if (((vote >> 10) & 0x3FFU) < 1000U) vote += (1U << 10);
                            } else {
                                if (((vote >> 20) & 0x3FFU) < 1000U) vote += (1U << 20);
                            }
                        };
                        add_vote(umi_key);
                        if (shadow_id != UINT32_MAX) add_vote(shadow_umi_key);
                    }
                    a_idx++;
                }
                ref_pos = seg_end;
                q_pos += len;
            } else if (op == BAM_CREF_SKIP || op == BAM_CDEL) {
                ref_pos += len;
                while (a_idx < a_sz && active[a_idx].pos0 < ref_pos) a_idx++;
            } else if (op == BAM_CINS || op == BAM_CSOFT_CLIP) {
                q_pos += len;
            }
        }
    }

    while (!active.empty()) {
        flush_active_snp(active.front(), tid, min_count, n_real_cells, out);
        active.pop_front();
    }

    bam_destroy1(b);
    hts_itr_destroy(itr);
    hts_idx_destroy(idx);
    bam_hdr_destroy(hdr);
    sam_close(fp);
}

int main(int argc, char** argv) {
    std::string bam_path, vcf_path, bc_path, out_bin, excl_mol_path;
    std::string rescue_bc_path, rescue_excl_mol_path;
    int threads = 8;
    int min_mapq = 20;
    int min_bq = 13;
    int min_len = 30;
    uint32_t min_count = 20;

    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--bam" && i + 1 < argc) bam_path = argv[++i];
        else if (a == "--vcf" && i + 1 < argc) vcf_path = argv[++i];
        else if (a == "--barcodes" && i + 1 < argc) bc_path = argv[++i];
        else if (a == "--out" && i + 1 < argc) out_bin = argv[++i];
        else if (a == "--exclude-molecules" && i + 1 < argc) excl_mol_path = argv[++i];
        else if (a == "--rescue-barcodes" && i + 1 < argc) rescue_bc_path = argv[++i];
        else if (a == "--rescue-exclude-molecules" && i + 1 < argc) rescue_excl_mol_path = argv[++i];
        else if (a == "--threads" && i + 1 < argc) threads = std::max(1, std::atoi(argv[++i]));
        else if (a == "--min-mapq" && i + 1 < argc) min_mapq = std::atoi(argv[++i]);
        else if (a == "--min-bq" && i + 1 < argc) min_bq = std::atoi(argv[++i]);
        else if (a == "--min-len" && i + 1 < argc) min_len = std::atoi(argv[++i]);
        else if (a == "--min-count" && i + 1 < argc) min_count = (uint32_t)std::atoi(argv[++i]);
    }
    if (bam_path.empty() || vcf_path.empty() || bc_path.empty() || out_bin.empty()) {
        std::cerr << "Usage: t4_fast_pileup --bam BAM --vcf VCF.GZ --barcodes BC.TSV --out OUT.BIN "
                  << "[--exclude-molecules TSV] [--rescue-barcodes BC.TSV --rescue-exclude-molecules TSV] [--threads 8]\n";
        return 2;
    }

    std::unordered_map<std::string, std::vector<SnpSite>> snps_by_chrom;
    if (!load_vcf_snps(vcf_path, snps_by_chrom)) return 1;

    std::unordered_map<std::string, uint32_t> bc_map;
    uint32_t n_cells = 0;
    if (!load_barcodes(bc_path, bc_map, n_cells)) return 1;

    ExcludedMolecules excl_mols;
    if (!excl_mol_path.empty()) {
        if (!excl_mols.load(excl_mol_path, bc_map)) return 1;
    }

    std::vector<uint32_t> cell_to_shadow;
    uint32_t n_shadow = 0;
    if (!rescue_bc_path.empty()) {
        std::ifstream rfs(rescue_bc_path);
        if (!rfs) {
            std::cerr << "[ERROR] Cannot open --rescue-barcodes: " << rescue_bc_path << "\n";
            return 1;
        }
        cell_to_shadow.assign(n_cells, UINT32_MAX);
        std::string line, norm;
        norm.reserve(32);
        while (std::getline(rfs, line)) {
            while (!line.empty() && (line.back() == '\r' || line.back() == '\n' || line.back() == ' ')) {
                line.pop_back();
            }
            if (line.empty()) continue;
            auto it = bc_map.find(line);
            if (it == bc_map.end()) {
                normalize_cb_into(line.c_str(), norm);
                it = bc_map.find(norm);
            }
            uint32_t sid = n_cells + n_shadow;
            if (it != bc_map.end() && it->second < n_cells) {
                cell_to_shadow[it->second] = sid;
            }
            n_shadow++;
        }
        if (n_shadow == 0) cell_to_shadow.clear();
    }

    ExcludedMolecules rescue_excl_mols;
    if (!rescue_excl_mol_path.empty() && n_shadow > 0) {
        if (!rescue_excl_mols.load(rescue_excl_mol_path, bc_map)) return 1;
    }
    uint32_t n_total_cells = n_cells + n_shadow;

    samFile* fp = sam_open(bam_path.c_str(), "r");
    if (!fp) {
        std::cerr << "[ERROR] Cannot open BAM: " << bam_path << "\n";
        return 1;
    }
    bam_hdr_t* hdr = sam_hdr_read(fp);
    hts_idx_t* idx = sam_index_load(fp, bam_path.c_str());
    if (!hdr || !idx) {
        std::cerr << "[ERROR] Missing BAM header or .bai index for: " << bam_path << "\n";
        return 1;
    }

    struct Task {
        int32_t tid;
        std::string chrom_norm;
        uint64_t mapped;
    };
    std::vector<Task> tasks;
    std::vector<std::string> tid_names(hdr->n_targets);
    for (int32_t tid = 0; tid < hdr->n_targets; ++tid) {
        std::string cname = strip_chr(hdr->target_name[tid]);
        tid_names[tid] = cname;
        auto it = snps_by_chrom.find(cname);
        if (it == snps_by_chrom.end() || it->second.empty()) continue;
        uint64_t mapped = 0, unmapped = 0;
        if (hts_idx_get_stat(idx, tid, &mapped, &unmapped) == 0 && mapped == 0) continue;
        tasks.push_back(Task{tid, cname, mapped});
    }
    hts_idx_destroy(idx);
    bam_hdr_destroy(hdr);
    sam_close(fp);

    // Process largest chromosomes first for best load balance
    std::sort(tasks.begin(), tasks.end(), [](const Task& a, const Task& b) {
        return a.mapped > b.mapped;
    });

    std::vector<ChromOutput> chrom_outs(tasks.size());
    std::atomic<size_t> next_task{0};
    int n_workers = std::min<int>(threads, std::max<int>(1, (int)tasks.size()));
    std::vector<std::thread> pool;
    pool.reserve(n_workers);

    for (int w = 0; w < n_workers; ++w) {
        pool.emplace_back([&]() {
            while (true) {
                size_t i = next_task.fetch_add(1);
                if (i >= tasks.size()) break;
                const auto& t = tasks[i];
                process_chromosome(
                    bam_path,
                    t.tid,
                    snps_by_chrom[t.chrom_norm],
                    bc_map,
                    excl_mols,
                    cell_to_shadow,
                    rescue_excl_mols,
                    n_cells,
                    min_mapq,
                    min_bq,
                    min_len,
                    min_count,
                    chrom_outs[i]
                );
            }
        });
    }
    for (auto& th : pool) th.join();

    // Sort chrom outputs back by tid for deterministic ordering
    std::vector<size_t> order(tasks.size());
    for (size_t i = 0; i < tasks.size(); ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
        return tasks[a].tid < tasks[b].tid;
    });

    uint32_t total_snps = 0;
    uint64_t total_nnz = 0;
    for (size_t idx_o : order) {
        total_snps += (uint32_t)chrom_outs[idx_o].snps.size();
        total_nnz += (uint64_t)chrom_outs[idx_o].triplets.size();
    }

    FILE* ofs = std::fopen(out_bin.c_str(), "wb");
    if (!ofs) {
        std::cerr << "[ERROR] Cannot write output: " << out_bin << "\n";
        return 1;
    }

    uint32_t magic = 0x54345055U;  // "T4PU"
    uint32_t n_chroms = (uint32_t)tid_names.size();
    std::fwrite(&magic, 4, 1, ofs);
    std::fwrite(&total_snps, 4, 1, ofs);
    std::fwrite(&n_total_cells, 4, 1, ofs);
    std::fwrite(&n_chroms, 4, 1, ofs);
    std::fwrite(&total_nnz, 8, 1, ofs);

    // Chrom name table (null-terminated)
    for (const auto& nm : tid_names) {
        uint16_t l = (uint16_t)nm.size();
        std::fwrite(&l, 2, 1, ofs);
        std::fwrite(nm.data(), 1, l, ofs);
    }

    // SNP table (tid, pos1)
    for (size_t idx_o : order) {
        const auto& svec = chrom_outs[idx_o].snps;
        if (!svec.empty()) std::fwrite(svec.data(), sizeof(OutSnp), svec.size(), ofs);
    }

    // Triplets with global snp_idx
    uint32_t snp_offset = 0;
    for (size_t idx_o : order) {
        auto& tvec = chrom_outs[idx_o].triplets;
        if (snp_offset > 0) {
            for (auto& tr : tvec) tr.snp_idx += snp_offset;
        }
        if (!tvec.empty()) std::fwrite(tvec.data(), sizeof(Triplet), tvec.size(), ofs);
        snp_offset += (uint32_t)chrom_outs[idx_o].snps.size();
    }

    if (std::fclose(ofs) != 0) {
        std::cerr << "[ERROR] Failed closing output file\n";
        return 1;
    }
    return 0;
}
