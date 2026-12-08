# scBamClean（v0.4.2）— 单细胞定量后 BAM 跨样本去污染工具

[English](README.md) | **中文文档**

`scBamClean` 面向 **达普（StarScope）** 与 **新格元（CeleScope）** 的 STARsolo 定量后数据，用于在已完成比对和定量之后，识别并去除同物理测序泳道（flowcell + lane）上的跨样本串扰（如 index hopping 或拆分残留），同时支持在缺乏同泳道来源 BAM 时，基于单样本特征筛查来自未知第三方文库的污染细胞。

本工具不修改原始 BAM 和原始表达矩阵，也不需要重新导出 FASTQ 或重跑全基因组比对：

- **只读原 BAM，输出轻量级污染读段索引**：推荐使用 `--out-bam-mode index_only`，不生成体积庞大的新 `.clean.bam`，而是输出与原 BAM 逐条对齐的 1-bit 压缩污染掩码（`<sample>.read_mask.bin.gz`，通常仅几 MB 至十余 MB，并校验原 BAM 的文件大小与 Header）。下游需要使用干净 BAM 时，可通过 `apply-index` 按需流式输出或提取 SNP 区域切片。
- **支持两种矩阵清理方式**：
  - `--matrix-mode recount`：通过 `bam_recount_engine` 直接结合只读原 BAM 与 1-bit 掩码，按 STARsolo 的计数与去重规则重新计算清洁后的 `raw_clean/` 和 `filtered_clean/` 矩阵，在实测中与重新写出 `.clean.bam` 后重跑完整 STARsolo 定量的结果一致，且无需临时 BAM 或 FASTQ。
  - `--matrix-mode deduct`（默认）：直接从现有矩阵中扣减跨泳道归属至他人的分子数，耗时仅数秒，适合快速初筛。

---

## 一、核心思路与处理流程

在多样本混样上机时，跨样本串扰主要发生在同一条物理测序泳道内。工具的处理过程分为四个连贯阶段：

1. **分子信息提取**  
   利用 `.bai` 索引按染色体窗口并行扫描各样本的原始 BAM，提取每条有效比对读段所属的物理泳道、细胞条码（`CB`）、分子标签（`UB`）、基因（`GX`）及坐标范围，并压缩写入临时二进制分片，同时统计每个细胞在各物理泳道上的总分子数与读段数。

2. **同物理泳道跨样本分子归属**  
   通过 C++ 多路外部归并排序（低内存流式处理），先统计同一物理泳道上不同样本之间的分子共享情况，筛选出确实存在串扰的样本对。属于同一次单细胞捕获的平行文库或重复加测样本可在清单中标记为同一 `family` 以避免互相误删；若检测到未声明同一 `family` 但锚点条码重叠与深度高度接近的样本对，程序会默认中止并提示核对。对确认为串扰的共享分子，按前两名家族读段主导率（`dominance`：`max1 / (max1 + max2) ≥ 0.80`，避免 1 对多受害者分母稀释误删真宿主；亦支持 `ihf_beta` 或 `hybrid`）判定真实归属，仅将非归属方的对应分子（以及同一基因坐标窗口内的关联内含子读段）标记为污染。

3. **未知第三方污染的单样本识别（可选）**  
   当同泳道上的污染来源样本不在本地清单中时，工具结合两类单样本特征识别可疑外来细胞：
   - **测序深度分布（RPU）模型**：外来串扰细胞在接收样本中往往呈现明显偏低的每分子读段数（reads/UMI）。模型以样本 90 分位深度作为活跃门限（避免重污染导致中位数塌陷而漏检），拟合对数深度双峰分布；对深度较高但污染比例很低（约 0.2%–1%）的样本，进一步用受限锚点模型检出低深度离群群；若整体细胞均处于极低深度（中位 `< 1.5×` 且 90 分位 `< 2.2×`），则记录全外源空库提示。
   - **外显子 SNP 基因型模型（`--enable-t4-snp`）**：通过顺序流式扫描引擎 `t4_fast_pileup` 统计内置 29.5 万个 hg38 常见外显子 SNP 位点在各细胞中的等位基因计数（对非可溯源外源宿主细胞自动跳过 Stage 3 已确认的跨样本污染分子，避免高串扰宿主细胞误触发 SNP 标记，同时保留可溯源外源细胞的交叉印证），经两轮迭代建立宿主一致基因型后，计算每个细胞在宿主纯合位点上的错配率与对数似然比（默认要求位点内非宿主等位基因比例 `VAF ≥ 0.5` 以过滤偶发单读段噪声；宿主杂合位点仅作为支持宿主身份的保护性证据，避免肿瘤样本因杂合性缺失 LOH 产生误判）。
   - **未溯源低 RPU 的 T4 SNP 强宿主保护（`v0.4.1` 默认开启）**：当启用 `--enable-t4-snp` 且某个细胞**无四元组溯源**、仅因 RPU 混合模型触发低深度标记、未触发 SNP 异源标记，但 T4 SNP 压倒性证实其为本人纯宿主基因型（默认 `snp_n_hom_sites ≥ 50`、`snp_disc_rate ≤ 0.02`、`snp_llr ≤ -8.0`，相当于 >2,980:1 宿主后验优势）时，不盲目整条码删除，而是保留并标记为 `keep_low_rpu_host_review`（`gmm_snp_host_guarded = True`）；该保护绝不覆盖已有四元组分子证据的 `traceable_foreign_barcode` 或已触发 `snp_foreign_flag` 的细胞，且在触发宿主共识翻转或声明 `sample_type=spike_in_mixture` 时自动停用（防止翻转共识放行低 RPU 鬼细胞）；亦可手动加 `--no-gmm-snp-host-guard` 关闭。

4. **输出污染索引、洁净矩阵与审计报告**  
   根据上述分子级与细胞级结果，按物理泳道作用域生成 `<sample>.read_mask.bin.gz`（对多泳道合库样本只清理受污染泳道上的读段，不影响干净泳道），随后通过 `recount` 或 `deduct` 生成 `raw_clean/`、`filtered_clean/` 及完整的样本/样本对/细胞级审计表。

---

## 二、安装与自检

### 1. 环境准备
推荐使用 Conda 创建环境（见 `environment.yml`）：

```bash
conda env create -f environment.yml
conda activate scbamclean
```

手动配置需具备：
- **Linux（`x86_64` / `aarch64`）**，`g++`（支持 C++17，GCC ≥ 8），`htslib`（含 `htslib/sam.h` 与 `libhts.so`），`zlib`，`samtools`
- **Python ≥ 3.9**：`numpy`、`scipy`、`pandas`（读取或写出 CellBender `.h5` 时另需 `h5py`）

### 2. 编译与回归测试
```bash
# 编译三个 C++17 组件：bam_decontam_engine、t4_fast_pileup、bam_recount_engine
bash build.sh

# 运行内置 4 样本微缩测试集（含核心守恒与全部 9 项功能回归，约 35 秒）
bash test_demo.sh
```

---

## 三、平台支持与实测表现

### 1. 支持平台
| 平台 | 定量流程 | 关键 BAM 标签 | UMI 长度 | 说明 |
| :--- | :--- | :--- | :---: | :--- |
| **达普（Dapu）** | StarScope / STARsolo | `CB`、`UB`、`UR`、`GX`、`CR` | 8 bp | 支持 MGI 紧凑 QNAME 物理泳道解析；`recount` 对应 `1MM_CR` + `MultiGeneUMI_CR` |
| **新格元（Singleron）** | CeleScope / STARsolo | `CB`、`UB`、`UR`、`GX` | 12 bp | 兼容 `9_9_9` 下划线条码与多泳道合库；`recount` 对应 `GeneFull_Ex50pAS` + `1MM_All` |

### 2. 矩阵重算与重跑 STARsolo 的一致性实测
在 4 个真实污染样本（2 例达普、2 例新格元，共 106.3 GB 原 BAM）上，分别对比 **C++ `recount`**、**直接扣减（`deduct`）** 与 **写出临时 `.clean.bam` 后还原 FASTQ 并以原参数重跑完整 STARsolo** 的结果：

| 样本 | 平台 | 原 BAM / 1-bit 掩码 | 保留自身细胞数 | `recount` vs 重跑 STARsolo（保留细胞 / 全量 `raw`） | `deduct` vs 重跑 STARsolo（保留细胞） | 耗时对比（`recount` vs 重定量） |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `RM260603-5` | 达普 | 30.1 GB / 8.7 MB | 4,850 | 完全一致（0 差异） / 完全一致（0 差异） | 99.54%（L1 误差 0.21%） | 3.2 min vs 15.9 min |
| `RM260604-1_old` | 达普 | 26.2 GB / 9.2 MB | 5,325 | 完全一致（0 差异） / 完全一致（0 差异） | 99.51%（L1 误差 0.21%） | 2.9 min vs 14.2 min |
| `RM260629-3` | 新格元 | 10.9 GB / 4.1 MB | 11,669 | 完全一致（0 差异） / 完全一致（0 差异） | 99.997%（L1 误差 0.0018%） | 1.9 min vs 9.5 min |
| `RM260625-6` | 新格元 | 39.1 GB / 3.7 MB | 16,051 | 完全一致（0 差异） / 完全一致（0 差异） | 99.94%（L1 误差 0.021%） | 8.2 min vs 37.9 min |

*说明：新格元模式下，默认 `--singleron-umi-mode star2711` 会复现线上 CeleScope 所用 STAR 2.7.11a 在 `CB_UMI_Complex` 下未指定 `--soloUMIlen` 时的掩码行为，以保持与原定量结果严格一致；若希望采用标准的完整 12 bp 1-MM 连通分量折叠，可改用 `--singleron-umi-mode exact_1mm_all`。*

### 3. 未知第三方污染盲测表现（61 个有效样本）
在隐藏同泳道来源 BAM 的模拟盲测（354,536 个细胞，启用默认 `LLR ≥ 8` 与 `VAF ≥ 0.5`）中：
- **异源第三方污染细胞**：整体召回率为 **98.8%**（AUROC 0.9992，AUPRC 0.9967），其中浅测样本（`< 4×`）约 82.4%、中等深度（`4–8×`）约 96.8%、深测样本（`≥ 8×`）达 98.6%–99.8%；异源外源细胞内污染分子清除率为 **99.6%**。
- **假阳性与肿瘤保护**：3 个无污染对照样本（26,424 个细胞）中误判 **1 个细胞（0.0038%）**；4 个癌症样本的 2,012 个已确认肿瘤细胞中误判 **0 个**；22 万纯净对照细胞上低比例锚点保持 0 误报。
- **已知边界**：
  - 缺乏同泳道来源 BAM 时，单样本方法只能以整细胞为粒度清除外源细胞，无法逐分子剥离零星混入宿主细胞内部的串扰分子，也无法区分来自同一供体不同组织（如配对血液与胸水）的同基因型串扰；
  - 同供体不同捕获管之间的极少数物理条形码碰撞细胞默认不做 `--rescue-snp-host` 救援（因基因型一致，防止同供体异组织串扰漏网）；
  - **双供体加标对照边界**：当高 RPU 非可溯源细胞 SNP 错配比例 `> 25%`（且 `≥ 30` 细胞）时，自动宿主共识翻转熔断会中止单供体 T4-SNP 删除并停用 `gmm_snp_host_guard`；若加标少数群体占比 `< 25%`（如 5%–20% 细胞系混入健康血），请在 `manifest.tsv` 中显式声明 `sample_type=spike_in_mixture` 或使用严格交集 `--drop-thirdparty-joint`（切勿对未声明的 `< 25%` 加标样使用 `--drop-thirdparty-union` 或 `--drop-snp-flagged`）；
  - 极少数跨供体物理双细胞嵌合体被 `--rescue-snp-host` 豁免后，可能仍残余少量未命中共享四元组的外来分子，建议下游保持常规 CellBender 与 doublet 质控。

---

## 四、输入文件说明与 T4 外显子 SNP 面板

运行本工具**不需要患者 ID、供体对照表或任何临床元数据**，所有输入通过一张制表符分隔的 `manifest.tsv` 指定，且工具只读原始 BAM 与原始矩阵，不会改动任何原始文件。

### 1. 必需输入与推荐输入
| 类别 | 文件 / 列名 | 说明 |
| :--- | :--- | :--- |
| **必需** | `manifest.tsv`（`sample`、`bam`） | 样本名与坐标排序后的定量 BAM 路径（达普 `*.Aligned.sortedByCoord.out.bam` 或新格元 `*_Aligned.sortedByCoord.out.bam`，需含 `CB`、`UB`、`GX` 标签，达普推荐保留 `CR`）。尽量将**同一条物理测序泳道（同一芯片 lane）上的全部样本**纳入同一清单，以最大化跨样本分子溯源率。 |
| **必需** | BAM 索引（`*.bam.bai`） | 与原 BAM 同目录，用于染色体窗口并行提取及 `--enable-t4-snp` 流式扫描（程序开跑前会自动预检，缺失则立即报错退出）。 |
| **推荐** | `raw_matrix_dir`（如 `2.matrix/raw/`） | 含 `barcodes.tsv.gz`、`features.tsv.gz`、`matrix.mtx.gz`；开启 `--matrix-mode recount` 精确重算洁净 `raw_clean/` 矩阵时必需，用于保留完整空液滴背景衔接 CellBender 0.3.2。 |
| **推荐** | `filtered_matrix_dir`（如 `2.matrix/filtered/`） | 用于界定真实细胞集合（锚点细胞、RPU 混合模型、T4 SNP 扫描、整条码过滤与 `filtered_clean/` 直出）。若目录结构为 `<dir>/raw` 与 `<dir>/filtered`，也可只填一列 `matrix_dir` 自动识别。 |
| **推荐** | `family` | 同一次微流控捕获拆分出的平行文库或重测重复**必须填同一 `family`**，避免互相误删；不同独立捕获样本填各自样本名即可。 |
| **可选** | `sample_type` | 默认 `standard`。对已知双供体细胞系加标对照（尤其是 `< 25%` 少数群体加标样）设为 `spike_in_mixture`（亦兼容 `two_donor_mixture`、`multi_donor`、`spike_in`），显式关闭单供体 T4-SNP 删除门控与 `gmm_snp_host_guard`。 |
| **内置（免准备）** | `panels/T4_exon_all.hg38.vcf.gz` | 工具自带的 hg38 29.5 万常见外显子 SNP 面板，开启 `--enable-t4-snp` / `--rescue-snp-host` 时默认自动加载（仅切换参考基因组或自定义物种时需 `--t4-vcf`）。 |
| **下游可选** | CellBender `.h5` / 人群 1000G SNP VCF | 跑完 CellBender 0.3.2 后，用 `<sample>_out_filtered.h5` + `audit/barcode_audit.tsv` 跑 `post_cellbender_filter.py`；衔接 `cellsnp-lite` / Numbat 时，用原只读 BAM + `<sample>.read_mask.bin.gz` + 全基因组常见人群 SNP VCF（如 `genome1K.phase3.SNP_AF5e2.chr1toX.hg38.sorted.vcf.gz`）跑 `prepare_pileup_inputs.py`。 |

推荐的 5 列标准 `manifest.tsv` 示例：

```tsv
sample	family	bam	raw_matrix_dir	filtered_matrix_dir
RM260625-6	RM260625-6	/path/to/RM260625-6_Aligned.sortedByCoord.out.bam	/path/to/RM260625-6/2.matrix/raw	/path/to/RM260625-6/2.matrix/filtered
RM260626-3	RM260626-3	/path/to/RM260626-3_Aligned.sortedByCoord.out.bam	/path/to/RM260626-3/2.matrix/raw	/path/to/RM260626-3/2.matrix/filtered
```

### 2. 为什么需要内置 T4 外显子 SNP 面板（以及与下游 1000G 全基因组 SNP VCF 的区别）
- **为什么必须依赖预定义人群常见 SNP 面板，而不是从 BAM 里从头找突变（de novo calling）**：  
  单细胞 3' 端转录组在单细胞层面的位点覆盖极浅（常见仅 1–3 个 UMI），且存在较高的反转录/PCR 测序错误与 RNA 编辑噪声。直接扫描千人基因组三期（1000 Genomes Phase 3）人群常见双等位胚系 SNP（`AF ≥ 5%`），可把统计限定在**个体间多态性高、错配信号明确**的已知位点上，大幅压低测序噪声，并天然免疫肿瘤体细胞突变带来的假阳性。
- **为什么工具内置 `panels/T4_exon_all.hg38.vcf.gz`（295,493 个外显子 SNP，覆盖 chr1–22 与 chrX）**：  
  完整的 1000G `AF ≥ 5%` 全基因组面板包含约 740 万个位点，但其中 **95% 以上位于基因间区或深内含子区**，在 3' 端 scRNA-seq 中几乎没有覆盖。将面板收缩至 hg38 外显子区的 **295,493 个常见 SNP** 后（压缩后仅约 4 MB、随工具内置免配置）：
  1. 保留了 scRNA-seq 中绝大部分高覆盖、高信息量的基因型位点，足以同时支撑**单细胞未知第三方异源识别**（`LLR ≥ 8`）与**零患者 ID 的样本间基因型一致性判别**（`audit/sample_genotype_concordance.tsv`）；
  2. 候选位点数减少约 **25 倍**，配合顺序流式引擎 `t4_fast_pileup`，单样本 10–30 GB BAM 仅需 **15 秒 – 3 分钟**、`< 1 GB` 内存即可扫完；
  3. 引擎自动兼容 `1` 与 `chr1` 两种染色体命名，因此内置面板对达普（`chr1`）和新格元（`1`）hg38 BAM 均可开箱即用。
- **为什么下游 `cellsnp-lite` / Eagle2 / Numbat 仍需使用 740 万全基因组 1000G SNP VCF**：  
  Numbat 检测等位基因特异性拷贝数偏移（BAF）依赖 Eagle2 沿整条染色体臂进行高密度单倍型定相（phasing），需要尽量利用 `GeneFull` 捕获到的内含子前体 mRNA 读段来提高定相连续性。因此去污染阶段内置轻量 **T4 外显子面板（29.5 万位点）** 追求高信噪比与极速筛查；而在衔接 Numbat 时，`prepare_pileup_inputs.py --snp-vcf` 按 **740 万全基因组 1000G 面板** 切出轻量干净 BAM（实测约占原 BAM 12% 体积），以完整保留下游定相与 CNV 灵敏度。

---

## 五、使用方式（两种运行模式）

两种模式使用同一套主命令，均同时支持 **同泳道四元组分子溯源** 与 **未知第三方客户数据筛查（RPU + T4 外显子 SNP）**，且保持原始 BAM 与原始矩阵只读。

---

### 场景 1：全部样本（批量模式，推荐）
适用于手头有多样本 / 整批芯片数据。系统先按物理泳道自动分组，再在同一泳道内同时执行**四元组跨样本逐分子清洗**与**未知第三方客户数据联合筛查**。

```bash
# 第 1 步：按物理测序泳道自动拆分总表 all_samples.tsv（同一次捕获的平行/复测文库填同一 family）
python3 build_lane_manifests.py \
  --input-tsv all_samples.tsv \
  --out-dir ./lane_manifests_out

# 第 2 步：对每条物理泳道运行主流程（四元组溯源 + 未知第三方 RPU/SNP 联合筛查）
python3 scbamclean.py \
  --manifest ./lane_manifests_out/manifests/ML150035287L1.manifest.tsv \
  --out-dir ./decontam_out/ML150035287L1 \
  --ownership-mode dominance \
  --out-bam-mode index_only \
  --matrix-mode recount \
  --platform auto \
  --drop-foreign-barcodes \
  --purge-foreign-barcodes-in-bam \
  --enable-t4-snp \
  --drop-thirdparty-joint \
  --rescue-snp-host \
  --workers 4 \
  --threads 8 \
  --scan-threads 6
```

- **主要参数说明**：
  - `--out-bam-mode index_only`：仅写出数 MB 的 1-bit 掩码 `<sample>.read_mask.bin.gz`，不重写百 GB BAM（需还原干净 BAM 时用 `bam_decontam_engine apply-index` 流式输出或按 SNP 切片）。
  - `--matrix-mode recount --platform auto`：自动识别达普/新格元，结合原 BAM 与 1-bit 掩码精确重算 `raw_clean/`（保留全部空液滴条码供 CellBender）与 `filtered_clean/`（快速近似扣减可改为 `--matrix-mode deduct`）。
  - `--drop-foreign-barcodes --purge-foreign-barcodes-in-bam`：按物理泳道清除通过细胞过滤的可溯源外源条码（多泳道合库样本不伤干净姊妹泳道）。
  - `--enable-t4-snp --drop-thirdparty-joint`：启用内置 hg38 T4 外显子 SNP 面板与 RPU 混合模型，采用**严格双信号交集（AND：未受保护 RPU-GMM AND T4-SNP）**拦截未入单第三方污染，避免仅凭单供体 SNP 误删双供体加标样的高 RPU 原生细胞（非人参考基因组去掉 `--enable-t4-snp` 即可）。
  - `--drop-thirdparty-union`（可选 OR 模式）：显式等价于 `--drop-untraced-low-rpu-barcodes --drop-snp-flagged`（RPU-GMM 或 T4-SNP 任一命中即删）；仍受宿主共识翻转 / `sample_type=spike_in_mixture` 自动熔断保护（仅显式加 `--allow-snp-drop-on-inversion` 时覆盖）。
  - `--rescue-snp-host`（可选，零患者 ID）：在同一次 BAM 扫描中对可溯源候选细胞计算剔除 Stage 3 污染分子后的残余分子 SNP 得分（`resid_snp_*`），并直接比对各样本 Pass-2 宿主纯合 T4 SNP 基因型（`audit/sample_genotype_concordance.tsv`，实测同源对相反纯合率 `0.000%`、异源对 `3.1%–8.6%`）；仅当全部溯源来源均经基因型确认为异源（共享纯合 `≥ 200` 且相反纯合率 `≥ 3%`）且残余分子强支持宿主（`resid_snp_n_hom_sites ≥ 100`、`resid_snp_disc_rate ≤ 0.02`、`resid_snp_llr ≤ -10.0`、残余 UMI `≥ 300`、未触发 RPU 低值）时豁免整条码删除（分子级污染仍清除）。
- **多污染泳道合库样本补充**：若同一样本跨多条受污染泳道分别跑完去污染，用 `./bam_decontam_engine merge-index --bam <orig.bam> --in-index <maskA> --in-index <maskB> --out-index <merged.bin.gz>` 按位合并掩码后，再运行一次 `bam_recount_engine` 即可生成最终洁净矩阵。

---

### 场景 2：单个样本（单样本模式）
适用于仅有单个样本的 BAM（暂缺同泳道其他样本），或针对单个样本做独立核查。只需将该样本写成 1 行 `single.manifest.tsv`，使用**完全一致的主命令**即可：

```bash
python3 scbamclean.py \
  --manifest ./single.manifest.tsv \
  --out-dir ./decontam_out/single_sample \
  --ownership-mode dominance \
  --out-bam-mode index_only \
  --matrix-mode recount \
  --platform auto \
  --drop-foreign-barcodes \
  --purge-foreign-barcodes-in-bam \
  --enable-t4-snp \
  --drop-thirdparty-joint \
  --workers 1 \
  --threads 8 \
  --scan-threads 8
```

- **运行机制**：
  - 当清单仅含 1 个样本时，四元组跨样本比对自动置空跳过，由 **RPU 深度混合模型 + 内置 T4 外显子 SNP 模型**直接完成单样本第三方客户数据筛查（并写出 `read_mask.bin.gz`、`raw_clean/`、`filtered_clean/` 与完整审计表）；
  - 若后续拿到了同泳道其他样本的 BAM，只需把它们补充进同一个 `manifest.tsv` 并沿用同一命令，即可无缝开启**四元组分子溯源 + 未知第三方联合筛查**（无需更改任何脚本或流程）。

---

### 下游衔接（两种模式通用）：CellBender 0.3.2 与 `cellsnp-lite` / Numbat

1. **衔接 CellBender 0.3.2**：将 `samples/<sample>/matrix/raw_clean/` 送入 CellBender 0.3.2，再用 `post_cellbender_filter.py` 过滤 CellBender 产物中残余外源细胞（默认尊重 `snp_host_rescued` 与 `snp_drop_aborted_host_inversion` 熔断保护，即使不加 `--follow-audit-drop` 也不会误删加标样原生细胞；如需覆盖熔断可加 `--allow-snp-drop-on-inversion`；加 `--follow-audit-drop` 进一步对齐主流程 `matrix_dropped` 与多泳道保护并继续拦截 CellBender 新捞回的非 `filtered` 外源液滴）：

```bash
python3 post_cellbender_filter.py \
  --audit-barcode-tsv ./decontam_out/ML150035287L1/audit/barcode_audit.tsv \
  --sample RM261012-1 \
  --cellbender-h5 /path/to/RM261012-1_out_filtered.h5 \
  --out-dir ./decontam_out/ML150035287L1/samples/RM261012-1/bridge_clean \
  --out-h5 ./decontam_out/ML150035287L1/samples/RM261012-1/RM261012-1_post_cb_clean.h5 \
  --drop-thirdparty-joint \
  --follow-audit-drop
```

*（如对历史已有 CellBender `.h5` 做免 GPU 快速回填，可追加 `--purge-matrix-deltas samples/<sample>/purge_matrix_deltas.tsv`。）*

2. **衔接 `cellsnp-lite` / Eagle2 / Numbat**：已有聚合后的 `cellSNP.tag.AD/DP/OTH.mtx` 不含分子级 UMI 归属，要同步剔除保留宿主细胞内的跨样本污染分子，需基于 1-bit 掩码切出的干净 SNP BAM 重跑 `cellsnp-lite`：

```bash
# 方式 A：一步切片干净 SNP BAM 并直接重跑 cellsnp-lite 输出同步后的 AD/DP/OTH 矩阵（跑完自动删临时 BAM）
python3 prepare_pileup_inputs.py \
  --sample RM261012-1 \
  --bam /readonly/path/RM261012-1.bam \
  --read-index ./decontam_out/ML150035287L1/samples/RM261012-1/bam/RM261012-1.read_mask.bin.gz \
  --snp-vcf /path/to/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.sorted.vcf.gz \
  --bridge-dir ./decontam_out/ML150035287L1/samples/RM261012-1/bridge_clean \
  --out-dir /tmp/RM261012-1_pileup_in \
  --run-cellsnp --cleanup-bam --threads 8

# 方式 B：接入自动化下游流程（暂存清洗后 H5、清理旧 bridge/pileup 缓存，将下游配置 bam_path 指向 clean.snp.bam）
python3 prepare_pileup_inputs.py \
  --sample RM261012-1 \
  --bam /readonly/path/RM261012-1.bam \
  --read-index ./decontam_out/ML150035287L1/samples/RM261012-1/bam/RM261012-1.read_mask.bin.gz \
  --snp-vcf /path/to/genome1K.phase3.SNP_AF5e2.chr1toX.hg38.sorted.vcf.gz \
  --stage-han-dir /path/to/downstream_report_dir \
  --clean-h5 ./decontam_out/ML150035287L1/samples/RM261012-1/RM261012-1_post_cb_clean.h5 \
  --out-dir /tmp/RM261012-1_pileup_in \
  --threads 8
```

*（按需流式还原完整干净 BAM：`./bam_decontam_engine apply-index --bam <orig.bam> --read-index <mask.bin.gz> --out-bam - --threads 4 | samtools flagstat -`。）*

---

## 六、各组件输入/输出与审计表说明

> **执行边界**：主程序 `scbamclean.py` 只负责上游去污染（输出 1-bit 掩码、洁净矩阵与审计表），**不会自动运行 CellBender 或 `cellsnp-lite`（pileup）**；需要生成新的 CellBender 产物或同步更新 `cellsnp-lite` / Numbat 矩阵时，按顺序调用配套的 `post_cellbender_filter.py` 与 `prepare_pileup_inputs.py`。

### 1. 全链路输入与输出速查
| 组件 | 输入 | 主要输出 |
| :--- | :--- | :--- |
| **`scbamclean.py`**（核心去污染） | **必需**：`manifest.tsv`（`sample`、`bam`）、坐标排序 BAM + `.bai`；<br>**推荐**：`family`、`raw_matrix_dir`、`filtered_matrix_dir`；<br>**内置免准备**：`panels/T4_exon_all.hg38.vcf.gz`（零患者 ID / 零供体表） | `samples/<sample>/bam/<sample>.read_mask.bin.gz`（1-bit 掩码）；<br>`samples/<sample>/matrix/raw_clean/`（保空液滴供 CellBender）与 `filtered_clean/`；<br>`recount_stats.json`、`purge_molecules.tsv`、`purge_lane_barcodes.tsv`、`purge_matrix_deltas.tsv`；<br>`audit/` 下全部样本/样本对/细胞/RPU/SNP/基因型一致性审计表 |
| **`post_cellbender_filter.py`**（衔接 CellBender 0.3.2） | `audit/barcode_audit.tsv` + CellBender 0.3.2 跑 `raw_clean/` 得到的 `<sample>_out_filtered.h5`（历史旧 `.h5` 免 GPU 回填可追加 `purge_matrix_deltas.tsv`） | 过滤后的 10x 桥接目录（`barcodes.tsv.gz`、`features.tsv.gz`、`matrix.mtx.gz`、`kept_barcodes.txt`、`dropped_barcodes.tsv`、`post_cellbender_filter_summary.json`）及兼容 `scanpy`/下游流程的 `<sample>_post_cb_clean.h5` |
| **`prepare_pileup_inputs.py`**（衔接 `cellsnp-lite` / Numbat） | 原只读 BAM + `<sample>.read_mask.bin.gz` + 全基因组人群 SNP VCF（如 `genome1K.phase3.SNP_AF5e2.chr1toX.hg38.sorted.vcf.gz`）+ `bridge_clean/`（`--run-cellsnp` 时）或 `_post_cb_clean.h5`（`--stage-han-dir` 时） | 轻量干净 SNP 切片 BAM `<sample>.clean.snp.bam`（+ `.bai`）与 `pileup_inputs_summary.json`；<br>加 `--run-cellsnp` 直接输出同步更新的 `cellSNP.tag.AD/DP/OTH.mtx`、`cellSNP.base.vcf.gz`、`cellSNP.samples.tsv`（`--cleanup-bam` 跑完自动删临时 BAM）；<br>加 `--stage-han-dir` 自动暂存 `_post_cb_clean.h5` 并清理旧 `bridge/` 与 `pileup/` 缓存供下游重跑 `cellsnp-lite` → Eagle2 → Numbat |

### 2. 主程序输出目录与 `barcode_audit.tsv` 字段说明

```text
decontam_out/
├── audit/
│   ├── run_metadata.json                      # 运行参数、版本与汇总信息
│   ├── sample_decontam_summary.tsv            # 逐样本清洗总览
│   ├── pair_linkage.tsv                       # 同泳道样本对串扰统计与同捕获提示
│   ├── barcode_audit.tsv                      # 逐细胞四元组、RPU 与 SNP 判别明细
│   ├── rpu_mixture_summary.tsv                # 样本级 RPU 模型参数与状态
│   ├── rpu_mixture_by_lane.tsv                # 多泳道样本分泳道 RPU 拟合结果
│   ├── snp_thirdparty_summary.tsv             # 样本级 T4 SNP 覆盖与检出统计
│   ├── sample_genotype_concordance.tsv        # 样本两两纯合 T4 SNP 基因型一致性（零患者 ID 自动判别同源/异源）
│   └── purged_molecules_decision_summary.tsv  # 分子归属裁定汇总
└── samples/<sample>/
    ├── bam/<sample>.read_mask.bin.gz          # 1-bit 污染读段掩码
    ├── matrix/raw_clean/                      # 清洗后的 raw 矩阵
    ├── matrix/filtered_clean/                 # 清洗后的 filtered 矩阵
    ├── recount_stats.json                     # recount 模式运行统计（启用时写出）
    ├── purge_molecules.tsv                    # 被标记的污染分子及坐标窗口
    ├── purge_lane_barcodes.tsv                # 分泳道整细胞清除清单 (lane, cb)
    └── purge_matrix_deltas.tsv                # 跨泳道守恒的分子扣减增量表
```

`audit/barcode_audit.tsv` 主要字段：
- `in_starsolo_filtered`：是否位于原 STARsolo `filtered` 细胞列表中（`False` 表示从 `raw` 层纳入审计的低 UMI 污染液滴）。
- `bam_umis` / `bam_reads` / `reads_per_umi`：跨泳道去重后的分子数、读段数及每分子读段数。
- `purged_umis` / `purged_umi_frac` / `top_foreign_source_family`：跨样本四元组识别出的污染分子数、占比及主要来源 `family`。
- `rpu_gmm_posterior_low` / `rpu_gmm_flag`：RPU 模型低深度后验概率及标记结果。
- `snp_n_hom_sites` / `snp_disc_rate` / `snp_llr` / `snp_foreign_flag`：覆盖的宿主纯合 SNP 位点数、错配率（`VAF ≥ 0.5`）、对数似然比及 SNP 标记结果。
- `resid_snp_n_hom_sites` / `resid_snp_disc_rate` / `resid_snp_llr`：启用 `--rescue-snp-host` 时，对跨供体可溯源候选细胞剔除 Stage 3 污染分子后计算的残余分子宿主 SNP 统计。
- `thirdparty_joint_flag`：严格双信号交集（AND）第三方标记（`未受保护 RPU-GMM AND T4-SNP`），对应 `--drop-thirdparty-joint`，防止仅凭单供体 SNP 误删双供体加标样的高 RPU 原生细胞。
- `thirdparty_union_flag`：并集（OR）第三方标记（`未受保护 RPU-GMM OR T4-SNP`），对应 `--drop-thirdparty-union`。
- `snp_drop_aborted_host_inversion`：该样本是否因宿主共识翻转检测或 `sample_type=spike_in_mixture` 熔断中止了单供体 T4-SNP 整条码删除（`post_cellbender_filter.py` 同步遵守）。
- `gmm_snp_host_guarded`：是否触发 `v0.4.1` 未溯源低 RPU 强宿主 SNP 保护（`keep_low_rpu_host_review`；共识翻转或 `spike_in_mixture` 样本上自动停用）。
- `snp_host_rescued` / `matrix_dropped`：是否触发可溯源强宿主 SNP 豁免，以及主流程最终是否将该条码从 `filtered_clean/` 删除。
- `barcode_status` / `recommended_filter_action`：细胞分类结果与建议处理方式（含 `review_snp_inversion_aborted`、`review_low_rpu_snp_aborted`）。

---

## 七、资源开销参考与常见排查

| 步骤 | 典型数据规模 | 建议并发 | 实测耗时 | 峰值内存 | 新增磁盘占用 |
| :--- | :--- | :---: | :---: | :---: | :---: |
| 四元组去污染 + `index_only` | 4 样本 × 30 GB BAM | `--workers 4 --scan-threads 6` | 约 5–10 分钟 | `< 1 GB` | 约 4–15 MB/样本 |
| 四元组去污染 + `index_only` | 10 样本 × 30 GB BAM | `--workers 4 --scan-threads 4` | 约 20 分钟 | `< 2 GB` | 约 8–15 MB/样本 |
| `bam_recount_engine` 矩阵重算 | 11–39 GB BAM | `--threads 16` | 2–8 分钟 | 约 1–3 GB | 仅压缩矩阵，无临时 BAM |
| `t4_fast_pileup` 外显子 SNP 扫描 | 11–30 GB BAM | `--scan-threads 12` | 15 秒 – 3 分钟 | `< 1 GB` | 临时文件用完即删 |

常见排查：
- **提示 `Detected suspected undeclared same-capture/replicate library pair(s)`**：说明两个不同 `family` 的样本共享大量条码且深度相近，疑似同一次捕获的平行文库或重复加测。请在 `manifest.tsv` 中将两者设为同一 `family` 后重跑；如确认为独立文库且需要互相清理，再添加 `--allow-suspect-same-capture`。
- **`rpu_mixture_summary.tsv` 出现 `failed_all_foreign_suspect = True`**：样本整体深度极低（中位 `< 1.5×` 且 90 分位 `< 2.2×`），常见于建库失败后仅剩其他样本串入读段的空库，建议核查原始质控指标。
- **中途中断续跑**：添加 `--keep-work --resume` 可复用 `_work_molecules/` 中已提取的样本分片；任务完成后手动删除该临时目录即可。
- **编译找不到 `htslib`**：先激活包含 `htslib`/`samtools` 的 Conda 环境，或执行 `HTSLIB_PREFIX=/path/to/env bash build.sh`。
