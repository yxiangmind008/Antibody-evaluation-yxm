# Antibody Evaluation — 抗体候选物理论评估与排序

**Author**: Vector-yxm

---

## 1. 项目定位

本工具用于对**抗体药物候选物进行理论评估和排序**，为后续实验验证提供计算基础和排除依据。

在抗体药物研发中，通过计算手段（如 AlphaFold3 结构预测 + 理化分析 + 界面打分）先对候选分子做一轮**理论筛选**，可以：
- 提前排除结构不可靠、结合模式异常的低质量候选物
- 对通过筛选的候选物按结合力、界面特征排序
- 减少湿实验（ELISA/SPR/BLI/细胞实验）的试错成本

> **一句话**：计算先行、实验跟进——本工具负责"先行"那一步。

---

## 2. 设计原则

| 原则 | 实践 |
|------|------|
| **轻量部署** | 纯 Python 脚本，无需 GPU，普通笔记本即可运行 |
| **渐进依赖** | Skill 0 零外部依赖；Skill 1 仅需 Python 标准库；Skill 2 按需安装 PRODIGY/PLIP |
| **独立可组合** | 三个脚本各自独立，可单步运行也可串联 |
| **透明可审计** | 输出 JSON/CSV，每步决策有据可查 |

---

## 3. 三步评估管线

```
靶点序列          AF3预测结构            通过QC的结构         候选排序
   │                 │                     │                  │
   ▼                 ▼                     ▼                  ▼
Skill 0           Skill 1              Skill 2            综合排名
────────         ──────────           ──────────         ─────────
FASTA →           PDB + ipTM →         PDB →              ΔG + 互作
理化性质            CDR接触检测          PRODIGY/PLIP       + 理化
糖基化扫描          Framework排除       结合力+界面特征       → 排序表
   │                 │                     │                  │
   ▼                 ▼                     ▼                  ▼
target_info.json  valid_structures/   temp/scores.csv   最终候选
                  qc_report.json
```

### Skill 0 — 靶点序列预加工

分析靶点抗原的一级序列特征：糖基化位点、等电点、疏水性、二硫键——这些直接影响抗原的可及性和抗体设计策略。

```bash
python scripts/skill_0_prep.py inputs/target.fasta --output outputs/target_info.json
```

### Skill 1 — 结构预测 QC 与过滤

对 AlphaFold3 预测的抗体-抗原复合物进行质量控制和过滤：
- **ipTM 阈值**（默认 ≥0.55）：排除复合物建模不可信的结构
- **CDR-抗原距离**（默认 ≤5.0 Å）：确保 CDR 区确实在结合界面上
- **Framework 结合检测**：排除框架区主导的非特异性结合

```bash
python scripts/skill_1_qc.py <af3_results_dir> \
    --iptm-cutoff 0.55 --distance-cutoff 5.0 \
    --output outputs/valid_structures
```

### Skill 2 — 界面打分

对通过 QC 的结构做定量结合力评估：
- **PRODIGY** → 结合自由能 ΔG、解离常数 Kd
- **PLIP** → H 键、盐桥、疏水互作、π 堆积等分子互作特征
- **FreeSASA**（可选）→ 界面溶剂可及面积

```bash
python scripts/skill_2_interface.py outputs/valid_structures \
    --output temp/scores.csv
```

---

## 4. 环境要求

| 组件 | 用途 | 安装方式 |
|------|------|----------|
| Python 3.8+ | 全部脚本 | 系统自带或 `conda create -n abeval python=3.10` |
| PRODIGY (可选) | Skill 2 结合力预测 | `pip install prodigy-prot` |
| PLIP (可选) | Skill 2 互作分析 | `pip install plip` |
| OpenBabel (PLIP 依赖) | PLIP 后端 | `conda install -c conda-forge openbabel` |
| FreeSASA (可选) | SASA 计算 | `pip install freesasa` |

> **笔记本快速上手**：Skill 0 无需任何安装即可运行。Skill 1 同样零外部依赖。Skill 2 在有 conda 的笔记本上两条命令即可配好环境。

---

## 5. 快速开始

```bash
# 1. 分析靶点序列
python scripts/skill_0_prep.py inputs/target.fasta --output outputs/target_info.json

# 2. 过滤 AF3 预测结果（假设结果在 af3_output/ 目录下）
python scripts/skill_1_qc.py af3_output/ --output outputs/valid_structures

# 3. 对通过的结构打分
python scripts/skill_2_interface.py outputs/valid_structures --output temp/scores.csv
```

---

## 6. 输出解读

最终产物 `temp/scores.csv` 包含每个候选物的：

| 指标 | 含义 | 判优方向 |
|------|------|----------|
| `prodigy_dG` | 结合自由能 | 越负越好（结合越强） |
| `prodigy_Kd` | 解离常数 | 越小越好 |
| `total_interactions` | 总互作数 | 越多一般越稳定 |
| `plip_hydrogen_bonds` | H 键数 | 越多特异性越高 |
| `plip_salt_bridges` | 盐桥数 | 提供静电互补 |
| `interface_residues_ab/ag` | 界面残基数 | 衡量结合面大小 |

结合 Skill 0 的 `target_info.json`（糖基化位点是否需要避开）和 Skill 1 的 `qc_report.json`（ipTM 置信度），可以形成**多维排序表**，选出最值得实验验证的 Top-N 候选物。

---

## 7. 目录结构

```
Antibody-evaluation-yxm/
├── README.md                 # 本文档
├── SKILL.md                  # Claude Code 技能定义
├── scripts/
│   ├── skill_0_prep.py       # 靶点序列预加工
│   ├── skill_1_qc.py         # 结构QC过滤
│   └── skill_2_interface.py  # PRODIGY/PLIP 界面打分
├── inputs/                   # 输入文件目录（FASTA, CSV）
├── outputs/                  # Skill 0/1 输出目录
└── temp/                     # Skill 2 输出目录
```

---

## 8. 引用

如需在论文或报告中引用本工具，建议格式：

> Yxm, V. (2026). *Antibody Evaluation Pipeline: Theoretical Assessment and Ranking of Antibody Drug Candidates*. GitHub. https://github.com/yxiangmind008/Antibody-evaluation-yxm

---

## 9. 许可

This project is for academic and research use.
