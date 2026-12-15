---
name: paper-reproduce
description: "复现《黑翅土白蚁共生真菌对水稻秸秆生物降解研究》（DOI: 10.11833/j.issn.2095-0756.20230140）的 D2RS 数据分析流程：校验并生成 9 张标准化数据表，执行 Levene、单因素 ANOVA、Tukey HSD 及 LSD/Duncan 敏感性分析，输出图表和复现报告。仅用于本论文的课程复现项目。"
---

# 培菌白蚁共生真菌秸秆降解文献复现（D2RS）

## 1. 任务目标

调用本 Skill 时，应在当前仓库内端到端完成以下工作，无需再次询问用户是否继续：

1. 以《黑翅土白蚁共生真菌对水稻秸秆生物降解研究》的原文数据为基础，复现核心结果：原文表 2 与图 2。
2. 按 D2RS 规范生成或校验 9 张标准化数据表及配套中文数据字典。
3. 使用模拟重复数据执行 Levene 方差齐性检验、单因素方差分析、Tukey HSD 主分析，以及 LSD、Duncan 敏感性分析。
4. 生成复现结果表、图 2 复现图、表 2 辅助可视化图和 Markdown 复现报告。
5. 执行结果自检；全部通过后，向用户返回关键结果、输出路径和强制模拟数据声明。

### 适用边界

- 本 Skill 仅适用于本论文的 D2RS 课程复现项目，不得把模拟数据表述为作者原始观测值。
- 原文未公开原始重复观测值；不得将 `n_sim = 3` 的模拟重复值冒充原始实验数据。
- 不得构造原文未提供的空白对照数据，不得编造原文重复数或显著性结果。
- 不数字化复现图 4、图 5 的光谱曲线；图 1、图 3、图 6 仅作定性说明和分组依据。
- 若仓库缺少分析脚本、数据表或所需依赖，应明确报告缺失项并停止，不得静默伪造替代数据。
- 若用户后续提供真实原始数据，必须另建真实数据表并与模拟表分开保存，不得混用。

## 2. 参考文献来源

- 题名：黑翅土白蚁共生真菌对水稻秸秆生物降解研究
- 作者：沈毅、漆梦雯、羊桂英、周琪欢、余婷、李吴晗、莫建初
- 期刊：浙江农林大学学报，2023，40(6)：1224-1231
- DOI：`10.11833/j.issn.2095-0756.20230140`
- 文章页面：https://zlxb.zafu.edu.cn/article/id/20ec7266-5dc8-4316-a18b-174eba304c12
- DOI 页面：https://zlxb.zafu.edu.cn/en/article/doi/10.11833/j.issn.2095-0756.20230140
- 原文 PDF：https://zlxb.zafu.edu.cn/fileZJNLDXXB/journal/article/zjnldxxb/2023/6/PDF/2023-0140.pdf

### 原文数据可用性与复现范围

- 原文未公开原始重复观测值、补充数据或数据可用性声明。
- 原文统计描述：使用 SPSS 29 进行方差齐性检验与显著性分析，显著性水平 `P < 0.05`，小写字母表示组间显著差异；未报告重复数 `n`、具体事后检验方法及图 2 误差线类型。
- 核心复现范围：
  - 原文表 2：7 个处理组 x 4 个降解率指标 = 28 条汇总记录。
  - 原文图 2：4 株单菌 x 3 种纤维素酶活性 = 12 条汇总记录。
- 图 4、图 5 仅提取 XRD 结晶度数值和 FTIR/XRD 定性描述，不做曲线数字化。
- 图 1、图 3、图 6 仅作定性说明、菌株筛选依据和对峙分组依据，不构造定量数据。
- 来源标注规则：
  - `table_exact`：表格精确值；`text_exact`：正文精确值；`figure_digitized`：图像数字化估计。
  - 图 2 中仅以下 3 个均值取自正文精确值：黑曲霉内切葡聚糖酶 `4.361`、黑曲霉外切葡聚糖酶 `1.893`、安拉阿巴德篮状菌 β-葡萄糖苷酶 `11.133`；其余图 2 均值和全部图 2 标准差为图像数字化估计。
  - 原文未说明图 2 误差线类型，本项目统一按 SD 处理并在字段和报告中注明。
- 原文内部差异：中文摘要和正文的 XRD 结晶度为 `32.53%`，英文摘要为 `32.52%`；项目采用中文正文的 `32.53%`，并在表征表备注中保留差异说明。

## 3. 输入数据规范

### 3.1 目录与格式

仓库根目录必须包含：

```text
analysis/
  generate_data.py
  statistical_utils.py
  run_reproduction.py
  requirements.txt
data/
  01_strain_metadata.csv ... 09_simulation_manifest.csv
  data_dictionary.csv
  data_dictionary.md
results/
reports/
skills/paper-reproduce/SKILL.md
```

- 所有 CSV 使用 UTF-8 编码、首行为列名、逗号分隔、无合并单元格。
- 所有列名使用英文蛇形命名（snake_case）；中文含义见 `data/data_dictionary.md` 和 `data/data_dictionary.csv`。
- 缺失值或不适用值统一写为字符串 `NA`，不得填 `0`、空字符串、`NaN` 或 `null`。
- `is_synthetic` 只允许小写字符串 `true` 或 `false`。
- 非模拟的原文提取/整理表与模拟重复表必须分开保存，不得混用。

### 3.2 统一处理组

处理组代码只允许以下 7 个，顺序与含义必须保持一致：

| 处理代码 | 组成 | 中文名称 | 试验归属 |
|---|---|---|---|
| `Tal` | FU-1 | 安拉阿巴德篮状菌 *Talaromyces allahabadensis* | 图 2 + 表 2 |
| `Tac` | FU-2 | 刺孢篮状菌 *Talaromyces aculeatus* | 图 2 + 表 2 |
| `Ani` | FU-4 | 黑曲霉 *Aspergillus niger* | 图 2 + 表 2 |
| `Pte` | FU-6 | 灰孔多年卧孔菌 *Perenniporia tephropora* | 图 2 + 表 2 |
| `Tal+Ani` | FU-1+FU-4 | 安拉阿巴德篮状菌 + 黑曲霉 | 表 2（兼容组合 D） |
| `Tal+Pte` | FU-1+FU-6 | 安拉阿巴德篮状菌 + 灰孔多年卧孔菌 | 表 2（兼容组合 E） |
| `Ani+Pte` | FU-4+FU-6 | 黑曲霉 + 灰孔多年卧孔菌 | 表 2（兼容组合 F；原文最强降解组合） |

对峙组合 A-C 为拮抗组合，不进入降解试验；D-F 为兼容组合，对应上述 3 个双菌处理。

### 3.3 指标与单位

| 数据域 | 字段值 | 中文含义 | 单位 |
|---|---|---|---|
| 酶活 | `endo_glucanase` | 内切葡聚糖酶 | `ukat_per_L`（μkat·L^-1） |
| 酶活 | `exo_glucanase` | 外切葡聚糖酶 | `ukat_per_L`（μkat·L^-1） |
| 酶活 | `beta_glucosidase` | β-葡萄糖苷酶 | `ukat_per_L`（μkat·L^-1） |
| 降解率 | `dry_matter` | 干物质降解率 | `percent`（%） |
| 降解率 | `cellulose` | 纤维素降解率 | `percent`（%） |
| 降解率 | `hemicellulose` | 半纤维素降解率 | `percent`（%） |
| 降解率 | `lignin` | 木质素降解率 | `percent`（%） |

### 3.4 九张数据表及字段

所有行数均不含表头。字段顺序必须与下列定义一致。

| 文件 | 行数 | 用途 | 字段 |
|---|---:|---|---|
| `01_strain_metadata.csv` | 4 | 原文表 1 的 4 株真菌鉴定信息；`is_synthetic=false` | `strain_code`, `species_name_zh`, `species_name_latin`, `genbank_accession`, `closest_match_species`, `closest_match_accession`, `similarity_pct`, `is_synthetic`, `source_ref` |
| `02_treatment_metadata.csv` | 7 | 7 个处理组元数据；单菌 `compatible=NA`，双菌为 `true`；`is_synthetic=false` | `treatment_id`, `treatment_code`, `treatment_name_zh`, `treatment_name_latin`, `treatment_type`, `strain_codes`, `inoculation_ratio`, `compatible`, `enzyme_assay_included`, `degradation_assay_included`, `is_synthetic`, `source_ref`, `notes` |
| `03_antagonism_results.csv` | 6 | 图 3 的 A-F 对峙结果；A-C 为 `antagonistic` 且 `mapped_treatment_code=NA`，D-F 为 `compatible` 并映射到双菌处理；`is_synthetic=false` | `combo_id`, `strain_left_code`, `strain_right_code`, `outcome`, `inhibition_zone`, `mapped_treatment_code`, `is_synthetic`, `source_ref`, `notes` |
| `04_enzyme_activity_summary.csv` | 12 | 图 2 原始提取汇总表，4 个单菌 x 3 种酶；`enzyme_record_id=ENZ01-ENZ12`；`n_published=NA`、`n_sim=3`、`is_synthetic=false` | `enzyme_record_id`, `treatment_code`, `strain_code`, `enzyme_type`, `mean_value`, `sd_value`, `unit`, `mean_origin`, `sd_origin`, `n_published`, `n_sim`, `published_sig_group`, `is_synthetic`, `source_ref`, `notes` |
| `05_enzyme_replicates_synthetic.csv` | 36 | 图 2 模拟重复表，12 条记录 x 3 次重复；`enzyme_obs_id=ENZR001-ENZR036`；`is_synthetic=true` | `enzyme_obs_id`, `enzyme_record_id`, `treatment_code`, `enzyme_type`, `replicate_id`, `simulation_z`, `activity_value`, `unit`, `is_synthetic`, `simulation_seed`, `generation_method`, `notes` |
| `06_degradation_summary.csv` | 28 | 表 2 原始提取汇总表，7 个处理 x 4 个指标；`degradation_record_id=DEG01-DEG28`；`n_published=NA`、`n_sim=3`、`is_synthetic=false` | `degradation_record_id`, `treatment_code`, `component`, `mean_value`, `sd_value`, `unit`, `mean_origin`, `sd_origin`, `n_published`, `n_sim`, `published_sig_group`, `is_synthetic`, `source_ref`, `notes` |
| `07_degradation_replicates_synthetic.csv` | 84 | 表 2 模拟重复表，28 条记录 x 3 次重复；`degradation_obs_id=DEGR001-DEGR084`；`is_synthetic=true` | `degradation_obs_id`, `degradation_record_id`, `treatment_code`, `component`, `replicate_id`, `simulation_z`, `degradation_value`, `unit`, `is_synthetic`, `simulation_seed`, `generation_method`, `notes` |
| `08_characterization_summary.csv` | 8 | 图 4/5 的 XRD 结晶度数值与 FTIR 定性描述，不做曲线数字化；`characterization_id=CHR01-CHR08`；`is_synthetic=false` | `characterization_id`, `method`, `sample_state`, `metric`, `value_numeric`, `unit`, `qualitative_finding`, `is_synthetic`, `source_ref`, `notes` |
| `09_simulation_manifest.csv` | 1 | 模拟参数与强制声明清单；`simulation_id=SIM20230140`、`n_sim=3`、`z_pattern=[-1, 0, 1]`、`simulation_seed=20230140`、`formula=value = mean + z * sd`、`scope=Table 2; Fig. 2`、`is_synthetic=true` | `simulation_id`, `n_sim`, `z_pattern`, `simulation_seed`, `formula`, `scope`, `required_disclaimer`, `is_synthetic`, `notes` |

### 3.5 数据字典与字段取值约定

- `data/data_dictionary.md` 为中文可读字典；`data/data_dictionary.csv` 为机器可读字典，列为 `file_name`, `field_name`, `meaning_zh`, `dtype`, `allowed_values`, `required`, `notes`。
- 枚举值：
  - `treatment_type`: `single` / `dual`
  - `inoculation_ratio`: `1` / `0.5+0.5`
  - `outcome`: `antagonistic` / `compatible`
  - `enzyme_type`: `endo_glucanase` / `exo_glucanase` / `beta_glucosidase`
  - `component`: `dry_matter` / `cellulose` / `hemicellulose` / `lignin`
  - `mean_origin`: `table_exact` / `text_exact` / `figure_digitized` / `NA`
  - `sd_origin`: `table_exact` / `figure_digitized` / `NA`
  - `method`: `FTIR` / `XRD`
  - `sample_state`: `before` / `after` / `both`
  - `metric`: `crystallinity_index` / `peak_band`
  - `unit`: `ukat_per_L` / `percent` / `cm^-1` / `NA`
- 布尔字段 `compatible`、`inhibition_zone`、`enzyme_assay_included`、`degradation_assay_included` 只允许 `true`、`false`，不适用时填 `NA`。
- `n_published` 在原文未报告时统一填 `NA`；不得用模拟重复数替代。
- 重复表必须包含 `replicate_id`（1/2/3）、`simulation_z`（-1/0/1）、`simulation_seed`（20230140）和 `generation_method=mean_plus_z_times_sd`。
- 原始提取表与模拟重复表通过 `enzyme_record_id` / `degradation_record_id` 一对一或一对三关联，不得修改主键规则。

## 4. 完整分析流程

### 4.1 自动执行入口

在仓库根目录执行。若当前目录不确定，从本文件位置 `skills/paper-reproduce/SKILL.md` 向上两级定位仓库根目录。

```powershell
Set-Location -LiteralPath "<仓库根目录>"

# 1. 检查 Python 与依赖；已安装则跳过 pip
python --version
python -c "import numpy, pandas, matplotlib, scipy, statsmodels"

# 仅在缺包时执行（如无网络权限，报告具体缺失包并停止）
python -m pip install -r analysis/requirements.txt

# 2. 确定性重建 9 张数据表、数据字典并执行内置校验
python analysis/generate_data.py

# 3. 读取并校验数据，执行统计分析、绘图和报告生成
python analysis/run_reproduction.py
```

依赖清单：`numpy>=2.0`、`pandas>=2.0`、`matplotlib>=3.8`、`scipy>=1.11`、`statsmodels>=0.14`。

### 4.2 数据生成步骤

`analysis/generate_data.py` 是模拟数据和数据字典的唯一生成入口，必须按以下顺序执行：

1. 从脚本内的原文提取常量生成 9 张 CSV，不得手工改写生成后的 CSV 作为“修正”。
2. 按固定规则构造模拟重复值：`n_sim = 3`、`simulation_seed = 20230140`、`z = [-1, 0, 1]`、`value = mean + z * sd`，其中 `replicate_id = 1/2/3` 依次对应 `z = -1/0/1`。
3. 同步生成 `data/data_dictionary.md` 和 `data/data_dictionary.csv`，确保所有字段均有中文定义。
4. 内置校验必须全部通过：
   - 9 张表行数分别为 `4, 7, 6, 12, 36, 28, 84, 8, 1`。
   - 不出现空字符串、真实 `NaN` 值；缺失值仅为字面量 `NA`。
   - `is_synthetic` 仅包含 `true` / `false`。
   - 处理组集合精确等于 7 个标准处理代码。
   - 每张汇总表的 3 个模拟重复值重建均值和样本标准差与 `mean_value` / `sd_value` 一致，最大误差不超过 `1e-9`。
5. 若修改原文提取值、模拟公式或表结构，必须同时修改 `generate_data.py` 与数据字典，然后重新运行脚本，不得只改单个 CSV。

### 4.3 统计分析与绘图步骤

`analysis/run_reproduction.py` 应完成以下流程：

1. 以字符串方式读取 9 张 CSV，保留字面量 `NA`，并再次校验行数、空值、`is_synthetic`、处理组集合、模拟重复重建误差（不超过 `1e-5`）及 `09_simulation_manifest.csv` 中 `n_sim=3`、`simulation_seed=20230140`。
2. 分别对 3 个酶活指标和 4 个降解率指标执行独立分析，共 7 个响应变量：
   - 酶活：4 个单菌处理（`Tal`、`Tac`、`Ani`、`Pte`），每组 n=3。
   - 降解率：7 个处理组（`Tal`、`Tac`、`Ani`、`Pte`、`Tal+Ani`、`Tal+Pte`、`Ani+Pte`），每组 n=3。
3. 对每个响应变量依次执行：
   - Levene 方差齐性检验，`center=mean`，显著性水平 `alpha=0.05`。
   - 单因素方差分析（one-way ANOVA），`alpha=0.05`。
   - Tukey HSD 多重比较（主分析），`alpha=0.05`；使用 `statsmodels.stats.multicomp.pairwise_tukeyhsd` 交叉校验，最大调整后 p 值差异不超过 `1e-6`。
   - LSD 两两比较（敏感性分析，不作多重比较校正）。
   - Duncan 多重极差检验（敏感性分析，按秩跨度调整有效 alpha）。
4. 根据两两比较结果生成紧凑字母分组（CLD）；与原文 `published_sig_group` 比较时，按“两组是否共享至少一个字母”比较分组结构，不要求字母本身相同。
5. 生成描述统计、检验结果、事后比较结果、CLD、原文对照表和表 2 复现汇总表。
6. 生成图 2 复现图（酶活柱状图，显示均值、SD 误差线和 CLD 字母）和表 2 辅助可视化图（4 个降解指标分面，显示均值、SD 和 CLD 字母）；两张图均必须包含模拟数据声明。
7. 生成 `reports/reproduction_report.md`，包含文献信息、数据说明、统计结果、复现对照、图 4/5 定性结果、局限性、复现步骤、输出清单和强制模拟数据声明。

### 4.4 禁止的分析行为

- 不做缺失值填补，不把 `NA` 当 0，不删除异常值，不做未说明的数据变换。
- 不改变 `alpha=0.05`，不挑选性报告显著结果，不以 LSD 或 Duncan 替代 Tukey HSD 主分析。
- 不把模拟重复数据的均值/SD 与原文一致当作“独立验证了原始观测值”；只能表述为验证了重建、统计流程和分组比较流程。
- 不数字化图 4/5 曲线，不构造图 1、图 3、图 6 的定量数据，不补造空白对照。

## 5. D2RS 数据与统计约束规则

以下规则为硬性约束，任何脚本、数据表、图表和报告均不得违反：

1. **缺失值规则**：所有缺失值或不适用值填字面量 `NA`，不得填 `0`、空字符串、`NaN` 或 `null`。
2. **布尔规则**：`is_synthetic` 只允许小写 `true` / `false`；不得使用 `TRUE`、`False`、`1`、`0`。
3. **处理命名规则**：处理代码只允许 `Tal`、`Tac`、`Ani`、`Pte`、`Tal+Ani`、`Tal+Pte`、`Ani+Pte`，不得使用中文名、菌株号或其他别名替代。
4. **原始表与模拟表分离规则**：原文提取汇总表 `04_enzyme_activity_summary.csv`、`06_degradation_summary.csv` 的 `is_synthetic=false`；模拟重复表 `05_enzyme_replicates_synthetic.csv`、`07_degradation_replicates_synthetic.csv` 的 `is_synthetic=true`；两类表不得合并或互相覆盖。
5. **模拟参数规则**：固定 `n_sim = 3`、`simulation_seed = 20230140`、`z_pattern = [-1, 0, 1]`、`generation_method = mean_plus_z_times_sd`、`formula = value = mean + z * sd`；`replicate_id=1/2/3` 分别对应 `z=-1/0/1`。
6. **复现范围规则**：核心复现原文表 2 和图 2；图 4、图 5 仅保留 XRD 结晶度数值和 FTIR/XRD 定性描述，不做曲线数字化；图 1、图 3、图 6 仅作定性说明。
7. **统计方法规则**：每个响应变量均执行 Levene（`center=mean`）+ 单因素 ANOVA + Tukey HSD；LSD 和 Duncan 仅作为敏感性说明；显著性水平固定 `alpha=0.05`。
8. **命名与字典规则**：所有数据列名使用英文蛇形命名；每张表和每个字段必须在中文数据字典中有对应定义。
9. **原文缺失信息规则**：`n_published` 统一填 `NA`；不推测或补造原文重复数；图 2 误差线类型未注明，统一按 SD 处理并注明假设。
10. **声明强制规则**：所有使用模拟数据的图和报告，以及模拟清单 `data/09_simulation_manifest.csv`，必须逐字包含以下声明，不得改写、缩写、翻译或删除：

> 本数据并非作者原始观测值，而是根据原文表 2 与图 2 的均值、标准差重建的模拟数据，仅用于复现流程和统计方法演示；图 2 部分均值和误差线为图像数字化估计，重复数 n 为假设值。

11. **可重复性规则**：固定脚本入口和随机种子；不得引入未声明的随机抽样、额外数据源或外部修改。
12. **证据边界规则**：不得将 `08_characterization_summary.csv` 的定性描述扩展为未提供的定量数据；不得将模拟数据的统计显著性解释为真实生物学效应证据。

## 6. 结果校验标准

执行完成后，必须逐项校验；任一项失败都视为未完成，需修复根因并重新运行，不得手工修改结果文件掩盖错误。

### 6.1 数据表校验

- `data/` 中存在 9 张 CSV 和 2 个数据字典文件。
- 9 张表行数精确为：`01=4`、`02=7`、`03=6`、`04=12`、`05=36`、`06=28`、`07=84`、`08=8`、`09=1`。
- 所有表列名与第 3.4 节完全一致；无空字符串、真实 `NaN`、临时占位符或 `TODO`。
- `is_synthetic` 只出现小写 `true` / `false`；原始提取表和模拟重复表未混用。
- 7 个处理代码齐全且仅出现标准代码；`09_simulation_manifest.csv` 的 `n_sim=3`、`simulation_seed=20230140`、`z_pattern=[-1, 0, 1]`、`formula=value = mean + z * sd` 正确。
- 每条酶活汇总记录（12 条）和降解率汇总记录（28 条）均有且仅有 3 条模拟重复记录；按 `replicate_id` 对应 `z=-1/0/1`，且 `value = mean + z * sd`。
- 40 条汇总记录的模拟重复均值与 `mean_value`、样本标准差与 `sd_value` 一致，最大绝对误差不超过 `1e-9`（统计脚本二次校验可用 `1e-5` 容差）。

### 6.2 统计结果校验

- `results/statistical_tests.csv` 有 14 行：7 项 Levene 检验 + 7 项单因素 ANOVA。
- 当前定稿数据下，7 项 Levene 检验均 `p > 0.05`（方差齐性未拒绝），7 项单因素 ANOVA 均 `p < 0.001`。
- `results/posthoc_tukey_hsd.csv`、`results/posthoc_lsd_sensitivity.csv`、`results/posthoc_duncan_sensitivity.csv` 各 102 行（3 个酶活指标 x 6 对 + 4 个降解指标 x 21 对）。
- `results/cld_reproduction.csv` 有 120 行（7 个响应变量 x 各自处理组数 x 3 种方法）；`results/cld_method_summary.csv` 有 21 行（7 个响应变量 x 3 种方法）。
- Tukey HSD 与 `statsmodels` 交叉校验最大调整后 p 值差异不超过 `1e-6`；当前实现预期为 `0.000e+00`。
- 当前定稿数据下的原文分组结构匹配情况应为：Tukey HSD 4/7 项匹配；LSD 3/7 项匹配；Duncan 3/7 项匹配。若结果不同，应检查数据、随机种子、n_sim、字母分组算法或代码版本，不得直接修改匹配结论。
- 所有 p 值应在 `[0, 1]` 范围内；不得出现 `NaN` 或空字符串。

### 6.3 对照与图件校验

- `results/descriptive_statistics.csv` 有 40 行；`results/reproduction_comparison.csv` 有 40 行；`results/table2_degradation_reproduction.csv` 有 28 行。
- 40 条复现记录的 `reproduced_mean` 与 `paper_mean`、`reproduced_sd` 与 `paper_sd` 绝对差均不超过 `1e-9`；`mean_match`、`sd_match` 均为 `true`。
- 图 2 复现图 `results/fig2_enzyme_activity_reproduced.png` 与表 2 辅助图 `results/table2_degradation_reproduced.png` 存在且非空；图内包含声明文字，报告图注包含逐字声明。
- `reports/reproduction_report.md` 存在，至少逐字包含 1 次强制模拟数据声明（当前实现出现 4 次），并明确注明“模拟重建、非作者原始观测值”及图 4/5 不做数字化复现。
- 报告中不得声称原始数据已公开、不得声称模拟数据是原始观测值、不得声称图 4/5 已数字化，不得补造空白对照。

### 6.4 快速自检命令

在仓库根目录运行以下 PowerShell 检查，任何 `throw` 均表示校验失败：

```powershell
$expectedRows = @{
  "data/01_strain_metadata.csv" = 4
  "data/02_treatment_metadata.csv" = 7
  "data/03_antagonism_results.csv" = 6
  "data/04_enzyme_activity_summary.csv" = 12
  "data/05_enzyme_replicates_synthetic.csv" = 36
  "data/06_degradation_summary.csv" = 28
  "data/07_degradation_replicates_synthetic.csv" = 84
  "data/08_characterization_summary.csv" = 8
  "data/09_simulation_manifest.csv" = 1
  "results/descriptive_statistics.csv" = 40
  "results/statistical_tests.csv" = 14
  "results/posthoc_tukey_hsd.csv" = 102
  "results/posthoc_lsd_sensitivity.csv" = 102
  "results/posthoc_duncan_sensitivity.csv" = 102
  "results/cld_reproduction.csv" = 120
  "results/cld_method_summary.csv" = 21
  "results/reproduction_comparison.csv" = 40
  "results/table2_degradation_reproduction.csv" = 28
}
foreach ($entry in $expectedRows.GetEnumerator()) {
  if (-not (Test-Path -LiteralPath $entry.Key)) { throw "缺少文件: $($entry.Key)" }
  $rows = @(Import-Csv -LiteralPath $entry.Key).Count
  if ($rows -ne $entry.Value) { throw "行数不符: $($entry.Key) 期望=$($entry.Value) 实际=$rows" }
}
foreach ($png in @("results/fig2_enzyme_activity_reproduced.png", "results/table2_degradation_reproduced.png")) {
  if (-not (Test-Path -LiteralPath $png) -or (Get-Item -LiteralPath $png).Length -le 0) { throw "缺少或空图: $png" }
}
$disclaimer = "本数据并非作者原始观测值，而是根据原文表 2 与图 2 的均值、标准差重建的模拟数据，仅用于复现流程和统计方法演示；图 2 部分均值和误差线为图像数字化估计，重复数 n 为假设值。"
$reportText = Get-Content -Raw -LiteralPath "reports/reproduction_report.md"
if (-not $reportText.Contains($disclaimer)) { throw "报告缺少强制模拟数据声明" }
Write-Output "D2RS reproduction validation passed."
```

## 7. 输出文件清单

### 7.1 Skill 与分析代码

- `skills/paper-reproduce/SKILL.md`：本 Skill 规范。
- `analysis/generate_data.py`：生成 9 张数据表、数据字典并校验模拟重建一致性。
- `analysis/statistical_utils.py`：Levene、单因素 ANOVA、Tukey HSD、LSD、Duncan、CLD 与分组比较工具。
- `analysis/run_reproduction.py`：读取校验数据、运行统计、生成结果表、图表和报告。
- `analysis/requirements.txt`：Python 依赖清单。

### 7.2 数据表与数据字典

- `data/01_strain_metadata.csv`（4 行）
- `data/02_treatment_metadata.csv`（7 行）
- `data/03_antagonism_results.csv`（6 行）
- `data/04_enzyme_activity_summary.csv`（12 行）
- `data/05_enzyme_replicates_synthetic.csv`（36 行）
- `data/06_degradation_summary.csv`（28 行）
- `data/07_degradation_replicates_synthetic.csv`（84 行）
- `data/08_characterization_summary.csv`（8 行）
- `data/09_simulation_manifest.csv`（1 行）
- `data/data_dictionary.md`：中文数据字典。
- `data/data_dictionary.csv`：机器可读数据字典（当前 103 条字段定义）。

### 7.3 统计结果与图表

- `results/descriptive_statistics.csv`（40 行）
- `results/statistical_tests.csv`（14 行）
- `results/posthoc_tukey_hsd.csv`（102 行）
- `results/posthoc_lsd_sensitivity.csv`（102 行）
- `results/posthoc_duncan_sensitivity.csv`（102 行）
- `results/cld_reproduction.csv`（120 行）
- `results/cld_method_summary.csv`（21 行）
- `results/reproduction_comparison.csv`（40 行）
- `results/table2_degradation_reproduction.csv`（28 行）
- `results/fig2_enzyme_activity_reproduced.png`：图 2 复现图。
- `results/table2_degradation_reproduced.png`：表 2 辅助可视化图。

### 7.4 报告

- `reports/reproduction_report.md`：完整复现对比报告，必须包含强制模拟数据声明、复现范围、统计结果、图 4/5 定性结果与局限性说明。

## 8. 调用完成后的交付格式

当脚本和自检全部成功后，回复用户时应包含：

1. 执行状态：数据生成、统计分析、图表生成、报告生成是否全部成功。
2. 实际执行的命令与依赖处理情况（是否安装了缺失依赖）。
3. 关键校验摘要：9 张表行数、40 条模拟重建匹配、14 项检验、Tukey HSD 交叉校验最大 p 差、Tukey/LSD/Duncan 与原文分组匹配数。
4. 输出文件路径：数据表、数据字典、结果 CSV、两张图、复现报告（使用仓库相对路径或可点击的绝对路径）。
5. 强制模拟数据声明原文；不得省略或改写。
6. 若存在任何失败、跳过或与预期的差异，明确列出失败项和已采取的修复措施；未解决时不得宣称复现完成。