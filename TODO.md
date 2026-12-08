# `scBamClean` 优化路线图与进度 (`TODO.md`)

本文档记录 `scBamClean` 的演进记录与开发进度。  
**2026-12-08 更新（`v0.4.2`）**：合入合作方 P0 修复并补齐熔断闭环——将 `--drop-thirdparty-joint` 修正为严格双信号交集（AND）、新增显式 `--drop-thirdparty-union`（OR）、新增双供体加标样宿主共识翻转自动熔断（`snp_host_inversion_detected` / `snp_drop_aborted_host_inversion`）与可选 `sample_type=spike_in_mixture` 声明，熔断触发时同步停用单供体 SNP 删除、`gmm_snp_host_guard` 与 `--rescue-snp-host`，并同步至 `post_cellbender_filter.py`（全 9/9 回归通过）。  
**2026-12-07 更新（`v0.4.1`）**：在 `v0.4.0` 基础上，新增未溯源低 RPU 细胞的 T4 SNP 强宿主保护机制（默认开启，当 `snp_n_hom_sites ≥ 50`、`snp_disc_rate ≤ 0.02`、`snp_llr ≤ -8.0` 且无四元组溯源时保留并标记 `keep_low_rpu_host_review`，可用 `--no-gmm-snp-host-guard` 关闭）、补齐 `bam_recount_engine` 桶式并行优化（`1.52×` 提速且逐字节一致），并彻底移除所有患者 ID / 外部供体表依赖（全自动基于 BAM 纯合 SNP 一致性判别同源/异源）。  
**2026-12-06 更新（`v0.4.0`）**：在 `v0.2.0`（TODO 1/2/4/5/6/7）基础上，新增了 1-bit 独立污染位图索引（`index_only` / `apply-index` / `merge-index`）、C++ 矩阵重算引擎（`bam_recount_engine`，`--matrix-mode recount`）、基于 `Q90` 与低比例锚点的 RPU 混合模型、顺序流式 `T4` 外显子 SNP 模块（`t4_fast_pileup` + 内置 29.5 万 hg38 常见位点）及自动分泳道清单工具（`build_lane_manifests.py`）；`TODO 3` 按原计划暂缓。

---

## 一、清洗效果与算法准确度优化（方向 1–4）

### [x] TODO 1（高优先级，已完成于 `v0.2.0` / 2026-11-28）：补齐内含子与无单基因 `GX` 标签 Reads 的联动清理，彻底保护下游 `cellsnp-lite` / Numbat
- **实现方案**：
  1. **分子坐标窗口联动（默认开启，可用 `--no-purge-intron-linked` 关闭）**：C++ `extract` 与 `merge-purge` 自动从 BAM 汇总每个基因的实际转录坐标区间，并按 `--intron-flank`（默认 `50,000` bp）向两侧扩展写入 `purge_molecules.tsv`；`filter` 阶段除精确删除单基因四元组 `(lane, CB, UB, GX)` 外，联动清除同一基因窗口内携带相同 `(lane, CB, UB)` 但无单一基因标签（内含子 `GX="-"`、缺失 `GX` 或重叠基因 `GX="A;B"`）的唯一比对 Reads。
  2. **分泳道整细胞 Barcode 清理**：将 `--purge-barcodes` 升级为支持两列 `lane\tcb`（兼容旧版单列 `cb`），仅在受污染物理泳道上清除外来细胞 Barcode（`traceable_foreign_barcode`）名下的全部 Reads（含内含子），完整保护多泳道样本在干净物理泳道上的自身 Reads。提供 `--purge-foreign-barcodes-in-bam` 开关，可在不改表达矩阵列结构的前提下单独清理 BAM。
- **验收结果**：
  - 真实 4 样本五基因座切片上额外清除 `48` 条内含子/非单基因串扰 Reads，`RM261008-8` 干净泳道 `E250222762L1` 仍为 `0` 误删，`.clean.bam` 与 `raw_clean` 矩阵逐 UMI 严格守恒。
  - 可控内含子 SNP 掺入实验并用真实 `cellsnp-lite` 核验：自身真实细胞内掺入的 `3` 个内含子 ALT 等位基因 UMI 与外来细胞 Barcode 名下的 `4` 个无外显子关联内含子 ALT UMI 全部由 `3 / 4` 降至 **`0 / 0`**，干净泳道自身 REF 位点深度（`DP=1`）100% 保留。

---

### [x] TODO 2（高优先级，已完成于 `v0.2.0` / 2026-11-28）：引入单样本内部每个 UMI 平均 Reads 数（RPU）双分量混合模型，覆盖“无本地来源样本”与“浅测来源漏检”场景
- **实现方案**：
  1. 在 `scbamclean.py` 中新增确定性多起点 1D 双分量高斯混合模型（EM，基于 `log2(reads/UMI)`，方差下限 `sigma >= 0.25`），结合 `ΔBIC >= 20`、`Ashman D >= 2.0`、双峰间距 `>= 1.5` 及浅层峰位上限（`mu_low <= log2(6)`）自动判断单样本是否存在低深度串扰峰。
  2. 对测序较浅的历史样本（默认中位 `reads/UMI < 8.0`）自动关闭（`disabled_shallow_sample`），对纯净单峰深测样本自动判定为 `unimodal_clean` 零触发。结果输出至 `audit/rpu_mixture_summary.tsv`，并在 `audit/barcode_audit.tsv` 新增 `rpu_gmm_posterior_low`、`rpu_gmm_flag` 与 `recommended_filter_action` 字段；支持通过 `--drop-untraced-low-rpu-barcodes` 主动过滤第三方文库细胞 Barcode。
- **验收结果**：
  - **盲测**（隐藏全部来源 BAM，仅输入 `RM261012-1` 单样本）：在 4 样本真值中的可溯源外来细胞 Barcode 上召回率 **`95.79%`（`1,139 / 1,189`）**，自身干净细胞误报率 **`0.0000`（`0 / 6,064`）**，低 UMI 自身干净细胞（3–8 UMI）误报率 **`0.0000`**。
  - **阴性对照**：纯净单峰深测泳道（`RM261008-8` 干净泳道 `E250222762L1`）判定为 `unimodal_clean`（`0` 误报）；浅测历史样本对照（中位 RPU 约 `3.5`）判定为 `disabled_shallow_sample`（`0` 误报）。

---

### [ ] TODO 3（中优先级，按指令暂缓）：高表达基因 8bp UMI 生日碰撞动态阈值校正 + 有向 1-bp UMI 测序错误吸附
- **当前状态**：按 2026-11-28 指令暂不实施，保留设计备查。
- **背景与规划**：
  1. 高表达基因动态碰撞先验：结合双方细胞在 `MALAT1`、`B2M` 等超高表达基因上的总 UMI 数动态调整阈值，减少已污染样本对内部极少数巧合重名分子的误删。
  2. 受限单向 1-bp 吸附：仅在已确认串扰的样本对之间，允许源样本超高深度分子（`reads >= 50`）单向清除接收端同 `(lane, CB, GX)` 下相差 1 个碱基且仅有 `1` 条 Reads 的孤立分子（实测收益约 `0.41%`），严禁全局放开容错。

---

### [x] TODO 4（中优先级，已完成于 `v0.2.0` / 2026-11-28）：固化与 CellBender 空液滴建模的协同分阶段策略
- **实现方案**：
  1. `scbamclean.py` 写出 `raw_clean/` 时默认**只扣减污染分子计数、保留全部细胞 Barcode 列**（即使启用 `--drop-foreign-barcodes` 亦保持 `raw_clean/` 完整列结构以保护 CellBender 空液滴背景曲线；仅在显式追加 `--drop-foreign-barcodes-raw-matrix` 时才删列）。
  2. 新增独立桥接过滤脚本 `post_cellbender_filter.py`，同时支持 CellBender 输出的 `.h5`（`--cellbender-h5`）与 10x MTX 目录（`--matrix-dir`），按 `audit/barcode_audit.tsv` 在 CellBender 之后拦截残余外来细胞 Barcode（默认 `traceable_foreign_barcode`，可加 `--drop-rpu-gmm-flagged` 同步拦截第三方文库细胞 Barcode），输出清洗后 10x 桥接矩阵与可选 `.h5`。
- **验收结果**：
  - 开启 `--drop-foreign-barcodes` 时 `RM261012-1` 的 `raw_clean/` 保留 `146,219 / 146,219`（`100%`）Barcode 列，而 `filtered_clean/` 正常剔除 `1,246` 个外来细胞 Barcode。
  - 在真实只读 `RM261012-1_out_filtered.h5` 上运行 `post_cellbender_filter.py`：`13,992 -> 12,746` 个细胞（剔除 `1,246` 个可溯源外来细胞 Barcode；启用 `--drop-rpu-gmm-flagged` 后额外拦截 `1,095` 个第三方文库低深度细胞 Barcode），输出 MTX 与过滤 `.h5` 细胞数和总 UMI 100% 精确一致。

---

## 二、百 GB 级全量生产性能、I/O 与存储优化（方向 5–7）

### [x] TODO 5（高优先级，已完成于 `v0.2.0` / 2026-11-28）：免落盘百 GB 完整 `.clean.bam` 的“轻量化 `--target-bed` 切片 / 标准输出流式直通模式”
- **实现方案**：
  1. 在 `bam_decontam_engine filter` 新增 `--target-bed <file>`（自动识别 `.bed` / `.bed.gz` / `.vcf` / `.vcf.gz`，自动适配 `chr1`/`1` 染色体命名）与 `--snp-pad`，基于有序区间游标和 **CIGAR 精确比对块检查（自动跳过 `N` 剪切内含子跨度）** 仅写出实际覆盖常见人群 SNP 位点的有效 Reads，生成轻量化 `<sample>.clean.snp.bam` + `.bai`。
  2. 支持 `--out-bam -` 将清洗后 BAM 直接流式输出到标准输出管道；`scbamclean.py` 新增 `--out-bam-mode {auto,full,snp_slice,both,none}`。
- **验收结果**：
  - 直接加载项目全量 740 万 SNP 位点的 `genome1K.phase3.SNP_AF5e2.chr1toX.hg38.sorted.vcf.gz` 对真实切片样本运行：
    - `RM261012-1`：`690.4 MB -> 266.4 MB`（**缩小 `61.4%`**），真实 `cellsnp-lite` 91 个 SNP 位点（总 `DP=6,025`、`AD=1,866`）**100.00% 逐位点完全一致**，且 `cellsnp-lite` 运行时间由 `289.65s` 降至 `243.94s`。
    - `RM261008-8`：`637.7 MB -> 198.8 MB`（**缩小 `68.8%`**），真实 `cellsnp-lite` 373 个 SNP 位点（总 `DP=141,884`、`AD=46,748`）**100.00% 逐位点完全一致**，且 `cellsnp-lite` 运行时间由 `197.68s` 降至 `181.62s`。
    - *注：上述测试切片全部位于 `HLA`/`MALAT1`/`IGK` 等超高 SNP 密度基因座；在全转录组百 GB BAM 上非高多态区段占比更高，磁盘压缩率进一步提升。*
  - `--out-bam -` 管道流式输出与落盘 `.clean.snp.bam` 读段数精确一致（`3,728,651 == 3,728,651`）。

---

### [x] TODO 6（高优先级，已完成于 `v0.2.0` / 2026-11-28）：以“128-bit 定长紧凑键值 + C++ 多路外部归并排序”替代文本 TSV 与 Pandas 全内存合并
- **实现方案**：
  1. 在 `bam_decontam_engine.cpp` 定义严格 16 字节（128-bit）`MolKey128`（无损压缩 16-bit 物理泳道编号 + 最多 29bp 细胞 Barcode + 最多 12bp UMI + 20-bit 基因编号）与 32 字节 `MolShardRec`（附带 reads 计数及基因坐标跨度），按字典序单调映射写入二进制分片 `.mols.bin`。
  2. 新增 C++ `merge-pairs` 与 `merge-purge` 子命令，通过 $K$ 路最小堆流式归并完成样本对统计、分子归属裁定（内置精确正则化不完全 Beta 分布 CDF，与 `scipy.stats.beta.cdf` 偏差 `< 1e-5`）、跨泳道矩阵 UMI 守恒扣减及细胞审计汇总，彻底移除 Python 端全量分子表 `pd.concat` / `merge`。
- **验收结果**：
  - 在 4 样本五基因座切片（113 万条唯一分子）的 `dominance` / `ihf_beta` / `hybrid` 三种模式下，与 `v0.1.0` 结果 **100.00% 逐分子完全一致**，跨泳道矩阵 UMI 严格守恒。
  - 4 个样本二进制分片总大小仅 `36.20 MB`；`merge-pairs` 峰值内存 **`11.13 MB`**（耗时 `0.34s`），`merge-purge` 峰值内存 **`13.97 MB`**（耗时 `0.59s`）。

---

### [x] TODO 7（中优先级，已完成于 `v0.2.0` / 2026-11-28）：基于 `.bai` 索引的单样本分染色体/分窗口并行扫描提取
- **实现方案**：
  - 在 `bam_decontam_engine extract` 新增 `--scan-threads`（默认 `4`）与 `--chunk-mb`（默认 `50` Mb）。当输入全量 BAM 具备 `.bai` 索引且 `--scan-threads > 1` 时，自动跳过空染色体，按 reads 权重降序分配 `(tid, start, end)` 扫描任务给独立 `samFile*` / `hts_idx_t*` 工作线程；通过严格按 Reads 起始位置归属窗口（`start <= pos < end`）杜绝边界重复计数，最后无锁归并统一字典输出有序二进制分片。
- **验收结果**：
  - 在 `RM261012-1.slice5.bam` 上对比 `--scan-threads 1`（顺序扫描）、`--scan-threads 4 --chunk-mb 50` 与极端边界压测 `--scan-threads 4 --chunk-mb 1`：三者输出分子表 **SHA256 逐字节 100.00% 相同**，单样本五基因座切片墙钟时间由 `6.02s` 降至 `4.34s`（全染色体百 GB BAM 可同时展开 24+ 条染色体并行提速更显著）。
