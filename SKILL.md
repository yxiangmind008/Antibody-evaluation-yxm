---
name: antibody-evaluation-yxm
description: 三步抗体评估管线——靶点序列预加工 → AlphaFold3 结构QC过滤 → PRODIGY/PLIP 界面打分。适用于已有 AF3 预测结果的抗体-抗原复合物评估，在本目录下通过 scripts/ 中的脚本独立运行。
---

# Antibody Evaluation yxm
# Author: yxm

## 概述

对抗体-抗原复合物进行从序列到结构的系统评估，三步独立脚本串行：

```
Skill 0: 靶点预加工           Skill 1: 结构QC过滤            Skill 2: 界面打分
(纯Python，无外部依赖)        (AF3输出目录 → 筛选)           (PRODIGY + PLIP)
───────────────────────     ──────────────────────       ──────────────────────
FASTA → 理化性质分析          PDB + confidence → QC          PDB → ΔG/Kd + 互作特征
       ↓                           ↓                            ↓
  target_info.json           valid_structures/*.pdb          temp/scores.csv
                            + qc_report.json
```

---

## 使用场景

| 场景 | 入口 |
|------|------|
| 刚拿到靶点序列，想看糖基化/理化性质 | `python scripts/skill_0_prep.py` |
| AF3 预测了一批抗体-抗原复合物，需要过滤低质量结构 | `python scripts/skill_1_qc.py` |
| 已有一批通过 QC 的 PDB，要比较结合力强弱 | `python scripts/skill_2_interface.py` |
| 端到端评估（从靶点到排名） | 依次运行 0 → 1 → 2 |

---

## Skill 0 — 靶点序列预加工

**脚本**: `scripts/skill_0_prep.py`

```bash
python scripts/skill_0_prep.py <target.fasta> [--output target_info.json]
```

### 输入
- 靶点蛋白 FASTA 文件（抗原序列，标准氨基酸单字母编码）

### 输出 (`target_info.json`)
| 字段 | 说明 |
|------|------|
| `n_glycosylation_sites` | N-糖基化位点 (N-X-S/T, X≠P)，含位置/基序/上下文 |
| `o_glycosylation_sites` | O-糖基化位点 (S/T-P)，含位置/基序 |
| `molecular_weight` | 近似分子量 (Da) |
| `isoelectric_point` | 等电点 (Bjellqvist 方法，pKa 标度) |
| `hydrophobicity` | 平均 Kyte-Doolittle 疏水性 |
| `disulfide_bonds` | 启发式二硫键预测（顺序 Cys 配对） |
| `cysteine_count` | 半胱氨酸数量 |
| `warnings` | 设计注意事项（高糖基化密度 / 序列过短 / 过长） |

---

## Skill 1 — 结构预测 QC 与过滤

**脚本**: `scripts/skill_1_qc.py`

```bash
python scripts/skill_1_qc.py <af3_results_dir> \
    [--chains A,B,C] [--iptm-cutoff 0.55] [--distance-cutoff 5.0] \
    [--output outputs/valid_structures]
```

### 输入
- AF3 预测结果目录（含 `summary_confidences.json` 和 PDB 文件）
- 链指定格式：`抗原链,VH链,VL链`（默认 `A,B,C`）

### QC 检查项
1. **ipTM 阈值** — 复合物置信度 ≥ `--iptm-cutoff`（默认 0.55）
2. **CDR-抗原接触** — CDR 区域与抗原最近原子距离 ≤ `--distance-cutoff`（默认 5.0 Å）
3. **Framework 结合检测** — 标记并排除框架区主导的结合（非 CDR 介导）

### CDR 定义
使用 Kabat 编号近似范围：

| CDR | 残基范围 |
|-----|---------|
| CDR-H1 | 31–35 |
| CDR-H2 | 50–65 |
| CDR-H3 | 95–102 |
| CDR-L1 | 24–34 |
| CDR-L2 | 50–56 |
| CDR-L3 | 89–97 |

> 注意：对纳米抗体 (VHH only) 需调整，当前实现假设标准 VH/VL 配对。

### 输出
- `--output` 目录下的 `*.pdb` — 通过 QC 的结构副本
- `qc_report.json` — 每个结构的详细 QC 结果及 PASS/FAIL 判定

---

## Skill 2 — 界面打分

**脚本**: `scripts/skill_2_interface.py`

```bash
python scripts/skill_2_interface.py <valid_structures_dir> \
    [--chains A,B,C] [--output temp/scores.csv]
```

### 依赖
| 工具 | 用途 | 安装 |
|------|------|------|
| PRODIGY | 结合自由能预测 (ΔG, Kd) | `pip install prodigy-prot` |
| PLIP | 蛋白-蛋白互作分析 | `pip install plip` |
| OpenBabel | PLIP 后端依赖 | `conda install -c conda-forge openbabel` |
| FreeSASA (可选) | 溶剂可及面积 | `pip install freesasa` |

### 输出 CSV 列
| 列 | 来源 | 说明 |
|----|------|------|
| `prodigy_dG` | PRODIGY | 结合自由能 (kcal/mol)，越负越强 |
| `prodigy_Kd` | PRODIGY | 解离常数 (M) |
| `plip_hydrogen_bonds` | PLIP | H 键数量 |
| `plip_salt_bridges` | PLIP | 盐桥数量 |
| `plip_hydrophobic` | PLIP | 疏水互作数量 |
| `plip_pi_stacking` | PLIP | π-π 堆积数量 |
| `plip_pi_cation` | PLIP | π-阳离子互作数量 |
| `plip_halogen_bonds` | PLIP | 卤键数量 |
| `plip_water_bridges` | PLIP | 水桥数量 |
| `plip_metal_complexes` | PLIP | 金属络合物数量 |
| `total_interactions` | 汇总 | 所有互作类型总和 |
| `interface_area` | FreeSASA (可选) | 溶剂可及面积 |
| `interface_residues_ab` | PLIP | 抗体界面残基数 |
| `interface_residues_ag` | PLIP | 抗原界面残基数 |

---

## 依赖关系

```
Skill 0 ──→ target_info.json   (独立，Python 标准库即可)
Skill 1 ──→ valid_structures/ + qc_report.json   (需 AF3 结果目录)
Skill 2 ──→ scores.csv   (需 PRODIGY + PLIP，建议 conda 环境)
```

## 目录结构

```
Antibody-evaluation-yxm/
├── SKILL.md
├── scripts/
│   ├── skill_0_prep.py      # 靶点预加工
│   ├── skill_1_qc.py        # 结构QC过滤
│   └── skill_2_interface.py # 界面打分
├── inputs/                  # 输入文件（FASTA, CSV）
├── outputs/                 # Skill 1 输出
└── temp/                    # Skill 2 输出
```
