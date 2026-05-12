# 🧬 DNAWorks Suite

> **DNA合成 · mRNA疫苗设计 · 蛋白质分析 · 限制酶位点检测**  
> A Python reimplementation and extension of the classic DNAWorks tool, redesigned for modern mRNA vaccine and gene synthesis workflows.

---

## 📋 目录

- [简介](#简介)
- [功能特性](#功能特性)
- [快速开始](#快速开始)
- [使用说明](#使用说明)
  - [DNA 合成模式](#-dna-合成模式)
  - [mRNA 设计模式](#-mrna-设计模式)
  - [蛋白质分析模式](#-蛋白质分析模式)
  - [限制酶位点检测](#-限制酶位点检测)
- [测试示例](#测试示例)
- [方法与算法](#方法与算法)
- [参考文献](#参考文献)
- [许可证](#许可证)

---

## 简介

DNAWorks Suite 是对经典工具 [DNAWorks](https://github.com/davidhoover/DNAWorks)（Hoover & Lubkowski, 2002）的 Python 重写版，并在原有 DNA PCR 合成设计功能基础上，新增了**治疗性 mRNA / mRNA疫苗序列设计**和**蛋白质理化分析**模块，以 Jupyter Notebook + ipywidgets 实现交互式图形界面，无需命令行操作。

原版 DNAWorks 使用 Fortran 编写，仅支持命令行，缺乏 mRNA 设计功能。本工具：

- ✅ 完全用 Python 重写，跨平台运行
- ✅ 交互式 GUI（ipywidgets），适合非编程背景的生物学研究者
- ✅ 新增 mRNA 疫苗序列设计（UTR + ORF + polyA 完整组装）
- ✅ 集成 75 种常见限制酶位点检测
- ✅ 支持 CodonTransformer AI 模型（可选，需额外安装）

---

## 功能特性

| 模块 | 功能 |
|------|------|
| 🔵 **DNA 合成** | 密码子优化（最高频/GC平衡/随机加权）、PCR寡核苷酸设计、Tm/GC计算、重复序列检测 |
| 🔴 **mRNA 设计** | RNA密码子优化、4种5'UTR模板、3种3'UTR模板、polyA尾设计、Kozak/uAUG检测、完整mRNA组装 |
| 🟢 **蛋白质分析** | 氨基酸组成、理化性质分类（极性/非极性/带电/芳香族）、估算分子量 |
| 🔬 **限制酶检测** | 75种常见限制酶、正反向链检测、位置标注（适用于三种模式） |

---

## 快速开始

### 环境要求

```
Python >= 3.9
JupyterLab >= 4.0
ipywidgets >= 8.0
```

### 安装

```bash
# 克隆仓库
git clone https://github.com/YOUR_USERNAME/dnaworks-suite.git
cd dnaworks-suite

# 安装依赖（仅需标准库 + ipywidgets）
pip install jupyterlab ipywidgets

# 启动 JupyterLab
jupyter lab
```

### 运行

1. 在 JupyterLab 中打开 `DNAWorks_Suite.ipynb`
2. 依次运行 **Cell 1**（核心逻辑）和 **Cell 2**（交互界面）
3. 界面自动加载，选择模式后输入序列即可

> **提示：** 使用 `Shift + Enter` 运行每个 Cell

---

## 使用说明

### 🔵 DNA 合成模式

**输入：** 蛋白质单字母氨基酸序列（标准20种氨基酸，如 `MKTAYIAKQR...`）

**参数设置：**

| 参数 | 默认值 | 说明 |
|------|--------|------|
| 密码子优化策略 | GC平衡优化 | 见[方法说明](#密码子优化策略) |
| Oligo 长度 | 60 nt | 建议范围：50–80 nt |
| 重叠长度 | 20 nt | 建议范围：15–25 nt；对应 Tm ≈ 55–65°C |

**输出：**
- 优化后的 DNA 序列（含位置标注）
- 寡核苷酸列表（序列、方向、Tm、GC%）
- 质量评估（GC含量、CAI、重复序列检测）

---

### 🔴 mRNA 设计模式

**输入：** 蛋白质单字母氨基酸序列（工具自动添加终止密码子 UAA）

**5' UTR 模板：**

| 模板 | 来源 | 说明 |
|------|------|------|
| Human β-globin (BNT162b2类) | 人β-珠蛋白 | 含Kozak，广泛用于mRNA疫苗，包括Pfizer/BioNTech BNT162b2 |
| Kozak 最小序列 | 共识序列 | `GCCACCAUGG`，适合最小化设计 |
| TEV 5'UTR | Tobacco Etch Virus | 无二级结构，翻译效率高 |
| mRNA-1273类 | Moderna专利 | 低结构复杂度，适合疫苗应用 |

**3' UTR 模板：**

| 模板 | 来源 | 说明 |
|------|------|------|
| Human β-globin 3'UTR | 人β-珠蛋白 | 含ARE稳定元件，经典选择 |
| AES+mtRNR1串联 | BNT162b2 | Pfizer/BioNTech使用，显著提升蛋白表达 |
| 最小3'UTR | — | 适合研究用途 |

**polyA 尾：** A70 / A100（标准）/ A120（增强稳定性）

**输出：**
- mRNA 结构示意图（5'Cap · 5'UTR · ORF · UAA · 3'UTR · polyA）
- 优化后 ORF 序列（RNA，U替代T）
- 完整 mRNA 序列
- 质量评估（Kozak检测、上游AUG检测、GC%、CAI）

> ⚠️ **注意：** 5' Cap（m7G）需在体外转录（IVT）时物理添加，不包含在序列输出中。MFE精确分析请使用 [RNAfold](https://www.tbi.univie.ac.at/RNA/) 或 [LinearDesign](https://github.com/LinearDesignAlgorithm/LinearDesign)。

---

### 🟢 蛋白质分析模式

**输入：** 蛋白质单字母氨基酸序列

**输出：**
- 序列长度、估算分子量
- 氨基酸组成表（按频率排序）
- 理化性质分类比例（非极性 / 极性 / 带电 / 芳香族）
- 可视化频率条形图

---

### 🔬 限制酶位点检测

支持 **75 种**常见限制酶，三种模式均可使用。

**常用酶推荐：**
- 克隆用：`EcoRI`, `BamHI`, `HindIII`, `NcoI`, `NdeI`, `XhoI`, `NotI`
- 甲基化检测：`DpnI`, `MboI`
- 平端切割：`SmaI`, `EcoRV`, `HaeIII`

检测范围覆盖正向链和反向互补链，结果标注酶名、识别序列和位置。

---

## 测试示例

使用 SARS-CoV-2 Spike 蛋白受体结合域（**RBD**, 残基 331–524，329 aa）进行测试：

```
NITNLCPFGEVFNATRFASVYAWNRKRISNCVADYSVLYNSASFSTFKCYGVSPTKLNDL
CFTNVYADSFVIRGDEVRQIAPGQTGKIADYNYKLPDDFTGCVIAWNSNNLDSKVGGNYN
YLYRLFRKSNLKPFERDISTEIYQAGSTPCNGVEGFNCYFPLQSYGFQPTNGVGYQPYRV
VVLSFELLHAPATVCGPKKSTNLVKNKCVNFNFNGLTGTGVLTESNKKFLPFQQFGRDIA
DTTDAVRDPQTLEILDITPCSFGGVSVITPGTNTSNQVAVLYQDVNCTEVPVAIHADQLT
PTWRVYSTGSNVFQTRAVAITP
```

**推荐测试步骤：**
1. 模式选择：🔴 mRNA 设计
2. 粘贴上方序列
3. 策略：GC平衡优化
4. 5'UTR：Human β-globin (BNT162b2类)
5. 3'UTR：AES+mtRNR1串联
6. polyA：A100
7. 限制酶：勾选 `EcoRI`、`BamHI`、`HindIII`、`NotI`

**预期结果：** ORF ~987 nt，GC 约52–56%，CAI ≥ 0.75，含Kozak ✅

---

## 方法与算法

### 密码子优化策略

| 策略 | 方法 | 适用场景 |
|------|------|---------|
| **最高频密码子** | 每个氨基酸选 CAI 最大的密码子 | 快速验证，CAI最优 |
| **GC平衡优化** | 在高频密码子候选集中选 GC含量最接近55%的 | **mRNA疫苗推荐**，稳定性与表达均衡 |
| **频率加权随机** | 按密码子频率概率采样 | 序列多样性研究 |

密码子频率数据来源：人类（*Homo sapiens*）基因组密码子使用表（Kazusa Codon Usage Database）。

### 质量指标

- **CAI**（Codon Adaptation Index）：密码子适应指数，≥0.75为优秀，参考 Sharp & Li (1987)
- **GC含量**：DNA优化建议 45–60%；mRNA ORF建议 50–60%（提升稳定性）
- **Tm**（熔解温度）：Wallace公式（短链）或修正公式（≥14 nt）
- **MFE**：最小自由能（工具内为简化估算，精确值需RNAfold）

### mRNA 结构设计原则

基于 Zhang et al. (2025) 综述的四大原则：

1. **UTR优化** — 增强核糖体加载和翻译效率
2. **ORF密码子优化** — 提升翻译效率（CAI / tAI / GC含量）
3. **全局结构稳定性** — 优化MFE，减少降解
4. **局部结构调整** — 5'端避免发夹结构阻碍翻译起始

---

## 参考文献

1. **Hoover, D.M. & Lubkowski, J.** (2002). DNAWorks: an automated method for designing oligonucleotides for PCR-based gene synthesis. *Nucleic Acids Research*, 30(10), e43. https://doi.org/10.1093/nar/30.10.e43

2. **Zhang, Y. et al.** (2025). mRNA vaccine sequence and structure design and optimization: Advances and challenges. *Journal of Biological Chemistry*, 301(1), 108015. https://doi.org/10.1016/j.jbc.2024.108015

3. **Fallahpour, A. et al.** (2024). CodonTransformer: a multispecies codon optimizer using context-aware neural networks. *bioRxiv*. https://doi.org/10.1101/2024.09.13.612903

4. **Sharp, P.M. & Li, W.H.** (1987). The codon adaptation index—a measure of directional synonymous codon usage bias, and its potential applications. *Nucleic Acids Research*, 15(3), 1281–1295. https://doi.org/10.1093/nar/15.3.1281

5. **Gu, X. et al.** (2026). Accelerate the highly efficient development of mRNA vaccines through advanced computational methods. *MedComm*. https://doi.org/10.1002/mco2.70612

6. **Walsh, E.E. et al.** (2020). Safety and immunogenicity of two RNA-based COVID-19 vaccine candidates. *New England Journal of Medicine*, 383, 2439–2450. https://doi.org/10.1056/NEJMoa2027906

7. **Wrapp, D. et al.** (2020). Cryo-EM structure of the 2019-nCoV spike in the prefusion conformation. *Science*, 367(6483), 1260–1263. https://doi.org/10.1126/science.abb2507

8. **Kazusa Codon Usage Database.** https://www.kazusa.or.jp/codon/

---

## 文件结构

```
dnaworks-suite/
├── DNAWorks_Suite.ipynb          # 主工具（Jupyter Notebook，推荐使用）
├── codon_transformer_runner.py   # CodonTransformer CLI脚本（可选）
├── README.md                     # 本文件
└── LICENSE                       # MIT许可证
```

---

## 可选：CodonTransformer 集成

如需使用 AI 模型（BigBird Transformer，164物种，~1M训练基因对）：

```bash
# 需要 Python 3.11（Python 3.13 暂不兼容）
conda create -n dnaworks python=3.11 -y
conda activate dnaworks
pip install CodonTransformer torch transformers jupyterlab ipywidgets

# 命令行使用
python codon_transformer_runner.py \
  --protein "MKTAYIAKQR..." \
  --organism "Homo sapiens"

# 查看支持的物种
python codon_transformer_runner.py --list-organisms
```

> ⚠️ 首次运行会从 HuggingFace 下载约 360MB 模型。Python 3.13 用户请使用 conda 新建 Python 3.11 环境。

---

## 许可证

MIT License © 2025

本工具仅用于研究目的，不构成医疗或临床建议。
