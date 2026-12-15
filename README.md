# D2RS + AI4S 课程作业项目说明

**项目类型**：文献结果复现  
**项目主题**：培菌白蚁共生真菌对作物秸秆降解的数据分析复现  
**参考文献**：沈毅，漆梦雯，羊桂英，周琪欢，余婷，李吴晗，莫建初. 黑翅土白蚁共生真菌对水稻秸秆生物降解研究[J]. 浙江农林大学学报，2023，40(6)：1224–1231.  
**DOI**：`10.11833/j.issn.2095-0756.20230140`  
**在线展示页**：`index.html`（纯静态 HTML，适配 GitHub Pages）

## 一、课题背景

培菌白蚁与共生真菌形成的互利共生体系，是自然界中高效降解木质纤维素的重要生物系统。白蚁共生真菌能够分泌纤维素酶、半纤维素酶和木质素降解相关酶系，在秸秆等农业废弃物的资源化利用研究中具有重要参考价值。原文献以黑翅土白蚁共生真菌为研究对象，筛选出 4 株具有纤维素降解能力的真菌，分析其纤维素酶活性、菌株间的拮抗与兼容关系，并测定单菌及兼容双菌组合对水稻秸秆干物质、纤维素、半纤维素和木质素的降解效果。

原文献的定量结果主要集中在表 2（7 个处理组 × 4 个降解率指标）和图 2（4 种真菌 × 3 种纤维素酶活性）。由于原文未公开原始重复观测值、补充数据文件或数据可用性声明，本课程项目以原文表 2 和图 2 的均值、标准差及显著性字母为依据，重建一套可追溯、可重复的模拟重复数据集，并完成统计检验、图表绘制和方法对比。该项目的重点不是替代作者原始实验数据，而是复现文献结果分析的技术流程，训练数据规范化、统计建模、可视化、可重复研究以及 AI Skill 封装能力。

## 二、复现目标与范围

### 1. 核心复现内容

- **原文表 2**：7 个处理组 × 4 个降解率指标，共 28 条汇总记录。
  - 处理组：`Tal`、`Tac`、`Ani`、`Pte`、`Tal+Ani`、`Tal+Pte`、`Ani+Pte`。
  - 指标：`dry_matter`（干物质）、`cellulose`（纤维素）、`hemicellulose`（半纤维素）、`lignin`（木质素）。
- **原文图 2**：4 种单菌 × 3 种纤维素酶活性，共 12 条汇总记录。
  - 酶类：`endo_glucanase`（内切葡聚糖酶）、`exo_glucanase`（外切葡聚糖酶）、`beta_glucosidase`（β-葡萄糖苷酶）。
  - 单位：`ukat_per_L`（μkat·L⁻¹）。

### 2. 扩展与定性复现内容

- **图 4、图 5**：仅保留 XRD 结晶度数值和 FTIR/XRD 定性描述，不做光谱曲线数字化。中文正文和中文摘要的 XRD 结晶度为 `22.44% → 32.53%`；英文摘要写作 `32.52%`，本项目采用中文正文的 `32.53%` 并保留差异说明。
- **图 1、图 3、图 6**：仅作菌株筛选、对峙分组和秸秆形貌变化的定性说明，不构造定量数据。

### 3. 数据使用边界

原文未公开原始重复观测值，图 2 中仅 3 个均值取自正文精确值（黑曲霉内切葡聚糖酶 `4.361`、黑曲霉外切葡聚糖酶 `1.893`、安拉阿巴德篮状菌 β-葡萄糖苷酶 `11.133`），其余 9 个图 2 均值及全部 12 个标准差为图像数字化估计。原文未说明图 2 误差线类型，本项目统一按 SD 处理。

> 本数据并非作者原始观测值，而是根据原文表 2 与图 2 的均值、标准差重建的模拟数据，仅用于复现流程和统计方法演示；图 2 部分均值和误差线为图像数字化估计，重复数 n 为假设值。

## 三、复现思路

### 1. 文献解析与指标抽取

首先对原文的方法、结果、表 2 和图 2 进行结构化解析，明确：

- 4 株菌株：FU-1（安拉阿巴德篮状菌 *Talaromyces allahabadensis*）、FU-2（刺孢篮状菌 *Talaromyces aculeatus*）、FU-4（黑曲霉 *Aspergillus niger*）、FU-6（灰孔多年卧孔菌 *Perenniporia tephropora*）。
- 7 个处理代码及对应关系：`Tal`、`Tac`、`Ani`、`Pte`、`Tal+Ani`、`Tal+Pte`、`Ani+Pte`。
- 3 个酶活指标与 4 个降解率指标；图 2 只包含 4 个单菌处理，表 2 包含全部 7 个处理。
- 对峙组合 A–C 为拮抗组合，不进入降解试验；D–F 为兼容组合，对应三个双菌处理。
- 每条汇总记录的均值、SD、原文显著性字母、来源类型（`table_exact`、`text_exact`、`figure_digitized`）和原文出处。

### 2. 数据表规范化

项目建立 9 张英文蛇形命名 CSV 数据表和配套中文数据字典，遵循 D2RS 数据约束：

| 文件名 | 行数 | 内容 |
|---|---:|---|
| `01_strain_metadata.csv` | 4 | 4 株真菌鉴定信息 |
| `02_treatment_metadata.csv` | 7 | 7 个处理组元数据 |
| `03_antagonism_results.csv` | 6 | 图 3 对峙组合 A–F 结果 |
| `04_enzyme_activity_summary.csv` | 12 | 图 2 原始提取汇总 |
| `05_enzyme_replicates_synthetic.csv` | 36 | 图 2 模拟重复观测 |
| `06_degradation_summary.csv` | 28 | 表 2 原始提取汇总 |
| `07_degradation_replicates_synthetic.csv` | 84 | 表 2 模拟重复观测 |
| `08_characterization_summary.csv` | 8 | XRD 数值与 FTIR 定性描述 |
| `09_simulation_manifest.csv` | 1 | 模拟参数与强制声明 |

数据规范要点：

- 缺失值或不适用值统一填写 `NA`，不得填 `0`、空字符串或 `null`。
- `is_synthetic` 只允许小写 `true` / `false`。
- 原文提取汇总表与模拟重复表严格分开，不得混用。
- 所有表列名采用英文蛇形命名，字段中文含义见 `data/data_dictionary.md` 和 `data/data_dictionary.csv`。

### 3. 模拟重复数据重建

对每条汇总记录构造 `n_sim = 3` 条模拟重复观测：

- 固定随机种子：`simulation_seed = 20230140`。
- 标准化残差：`z = [-1, 0, 1]`，`replicate_id = 1/2/3` 分别对应 `z = -1/0/1`。
- 构造公式：`value = mean + z × sd`。
- 生成方法标记：`generation_method = mean_plus_z_times_sd`。

该构造方式保证每组的模拟均值和样本标准差精确还原原文汇总均值与 SD，用于演示统计检验、事后比较和图表流程。

### 4. 统计分析与可视化

对 3 个酶活指标和 4 个降解率指标分别执行：

1. **Levene 方差齐性检验**：`center=mean`，`alpha=0.05`。
2. **单因素方差分析（one-way ANOVA）**：`alpha=0.05`。
3. **Tukey HSD 主事后检验**：`alpha=0.05`，与 `statsmodels` 交叉校验。
4. **LSD 和 Duncan 敏感性分析**：用于说明原文未报告具体事后检验方法时的结果差异。
5. **紧凑字母分组（CLD）**：与原文小写字母比较时，按“两组是否共享至少一个字母”比较分组结构，不要求字母顺序相同。

分析脚本生成描述统计、检验结果、三套事后比较、CLD、原文对照表、表 2 复现表、图 2 复现柱状图、表 2 辅助可视化图和 Markdown 复现报告。

## 四、Skill 设计

课程要求的自定义 Skill 位于 `skills/paper-reproduce/SKILL.md`，名称为 `paper-reproduce`。该 Skill 将本项目从文献解析到结果交付的完整流程固化为可复用指令，包含以下内容：

1. **任务目标与适用边界**：明确核心复现对象、禁止伪造原始数据、禁止数字化图 4/5、禁止补造空白对照等约束。
2. **参考文献来源**：记录题名、作者、期刊、DOI、原文链接及原文数据可得性说明。
3. **输入数据规范**：定义 9 张表的字段、行数、主键、枚举值、单位、来源标记及数据字典要求。
4. **完整分析流程**：规定数据生成、校验、统计检验、CLD 比较、绘图和报告生成的执行顺序。
5. **D2RS 全部数据与统计约束**：包括 `NA` 规则、`is_synthetic` 规则、处理代码、模拟参数、统计方法、固定声明和证据边界。
6. **结果校验标准**：给出数据表行数、模拟重建误差、统计输出行数、Tukey 交叉校验阈值、原文匹配数量和声明检查标准。
7. **输出文件清单与交付格式**：列出所有数据、代码、结果、图表和报告路径，并规定调用完成后的汇报格式。

调用该 Skill 时，可按以下顺序自动完成全套流程：

```powershell
python analysis/generate_data.py
python analysis/run_reproduction.py
```

随后执行数据表行数、空值、`is_synthetic`、模拟均值/SD 重建、统计结果和强制声明检查，并返回关键结果与输出路径。Skill 设计强调“可执行、可校验、可追溯”：任何校验失败都必须修复根因并重新运行，不得手工修改结果文件掩盖错误。
## 五、复现结果说明

### 1. 数据与模拟重建结果

- 9 张数据表均通过结构、行数、空值和 `is_synthetic` 校验。
- 图 2 的 12 条酶活汇总记录生成 36 条模拟观测；表 2 的 28 条降解率汇总记录生成 84 条模拟观测，共 120 条模拟重复记录。
- 40/40 条汇总记录的模拟均值与原文均值匹配，40/40 条模拟标准差与原文标准差匹配。
- 模拟重建最大误差：均值最大绝对差 `7.105e-15`，标准差最大绝对差 `4.330e-15`，均远低于 `1e-9` 校验阈值。
- `09_simulation_manifest.csv` 中固定记录 `n_sim = 3`、`simulation_seed = 20230140`、`z_pattern = [-1, 0, 1]`、`formula = value = mean + z * sd`。

### 2. 统计检验结果

| 数据集 | 指标 | Levene W | Levene p | 方差齐性 | ANOVA F | ANOVA p | 结论 |
|---|---|---:|---:|---|---:|---:|---|
| 酶活 | 内切葡聚糖酶 | 1.138 | 0.3907 | 齐性 | 276.451 | 2.042e-08 | 显著 |
| 酶活 | 外切葡聚糖酶 | 0.251 | 0.8586 | 齐性 | 85.570 | 2.028e-06 | 显著 |
| 酶活 | β-葡萄糖苷酶 | 0.775 | 0.5401 | 齐性 | 1395.153 | 3.257e-11 | 显著 |
| 降解率 | 干物质 | 0.974 | 0.4777 | 齐性 | 44.778 | 2.409e-08 | 显著 |
| 降解率 | 纤维素 | 1.460 | 0.2614 | 齐性 | 110.033 | 5.778e-11 | 显著 |
| 降解率 | 半纤维素 | 0.337 | 0.9061 | 齐性 | 190.305 | 1.348e-12 | 显著 |
| 降解率 | 木质素 | 0.643 | 0.6948 | 齐性 | 34.024 | 1.438e-07 | 显著 |

- 7/7 项 Levene 检验均 `p > 0.05`，未拒绝方差齐性假设。
- 7/7 项单因素 ANOVA 均 `p < 0.001`，处理组间差异显著。
- Tukey HSD 与 `statsmodels` 交叉校验的最大调整后 p 值差异为 `0.000e+00`。
- 小写字母分组结构与原文一致性：Tukey HSD `4/7` 项匹配，LSD `3/7` 项匹配，Duncan `3/7` 项匹配。3 个酶活指标和半纤维素降解率的 Tukey HSD 分组与原文一致；差异主要集中在部分降解率指标的两两比较。由于原文未报告具体事后检验方法和重复数，LSD、Duncan 仅作为敏感性说明，不替代 Tukey HSD 主分析。

### 3. 主要生物学结果

- **酶活**：黑曲霉内切葡聚糖酶 `4.361 μkat·L⁻¹`、外切葡聚糖酶 `1.893 μkat·L⁻¹`，均为单菌最高值；安拉阿巴德篮状菌 β-葡萄糖苷酶 `11.133 μkat·L⁻¹`，为单菌最高值。
- **干物质与纤维素降解**：`Ani+Pte`（黑曲霉 + 灰孔多年卧孔菌）最高，分别为 `38.27%` 和 `62.59%`。
- **半纤维素与木质素降解**：`Pte`（灰孔多年卧孔菌）最高，分别为 `59.77%` 和 `29.66%`。
- **XRD**：秸秆结晶度由 `22.44%` 升至 `32.53%`；非结晶区（2θ = 18.0°）衍射峰下降，结晶区（2θ = 22.5°）衍射峰无明显变化。
- **FTIR**：3400、1460、1370、1315、1235、1160 cm⁻¹ 等特征吸收峰下降，对应氢键破坏、半纤维素结构破坏、纤维素分解及半纤维素-木质素复合结构瓦解等定性变化。

### 4. 局限性与说明

- 模拟均值与 SD 与原文一致是由构造公式保证的，不能视为对作者原始重复观测值的独立验证；本复现用于验证数据重建、统计流程、绘图流程和分组比较流程。
- 图 2 有 9 个均值和全部 12 个 SD 来自图像数字化估计，存在读数误差；误差线按 SD 处理是复现假设。
- 原文未报告重复数，`n_sim = 3` 为假设值；重复数改变可能影响方差齐性、ANOVA 和事后检验结果。
- 原文未明确具体 ANOVA 形式和事后检验方法，因此 Tukey HSD 为主分析，LSD 和 Duncan 仅作为敏感性分析。
- 表 2 未列出未接种空白对照，本项目不补造空白对照数据。
- 中文正文和摘要的 XRD 结晶度为 32.53%，英文摘要为 32.52%；本项目采用 32.53% 并保留差异说明。

## 六、项目结构与输出文件

```text
.
├── index.html                         # GitHub Pages 在线展示页
├── README.md                          # 课程提交项目说明
├── analysis/
│   ├── generate_data.py               # 生成 9 张数据表与数据字典
│   ├── statistical_utils.py           # 统计检验与 CLD 工具
│   ├── run_reproduction.py            # 统计分析、绘图与报告生成
│   ├── build_site.py                  # 生成 index.html
│   └── requirements.txt               # Python 依赖
├── data/
│   ├── 01_strain_metadata.csv
│   ├── 02_treatment_metadata.csv
│   ├── 03_antagonism_results.csv
│   ├── 04_enzyme_activity_summary.csv
│   ├── 05_enzyme_replicates_synthetic.csv
│   ├── 06_degradation_summary.csv
│   ├── 07_degradation_replicates_synthetic.csv
│   ├── 08_characterization_summary.csv
│   ├── 09_simulation_manifest.csv
│   ├── data_dictionary.csv
│   └── data_dictionary.md
├── results/
│   ├── descriptive_statistics.csv
│   ├── statistical_tests.csv
│   ├── posthoc_tukey_hsd.csv
│   ├── posthoc_lsd_sensitivity.csv
│   ├── posthoc_duncan_sensitivity.csv
│   ├── cld_reproduction.csv
│   ├── cld_method_summary.csv
│   ├── reproduction_comparison.csv
│   ├── table2_degradation_reproduction.csv
│   ├── fig2_enzyme_activity_reproduced.png
│   └── table2_degradation_reproduced.png
├── reports/
│   └── reproduction_report.md         # 完整复现对比报告
└── skills/
    └── paper-reproduce/
        └── SKILL.md                   # 可调用论文复现 Skill
```

## 七、运行方式与 GitHub Pages 部署

### 1. 本地复现

在项目根目录依次执行：

```powershell
python -m pip install -r analysis/requirements.txt
python analysis/generate_data.py
python analysis/run_reproduction.py
python analysis/build_site.py
```

其中：

- `generate_data.py` 重建 9 张数据表和两个数据字典，并校验模拟重建一致性。
- `run_reproduction.py` 执行 Levene、ANOVA、Tukey HSD、LSD、Duncan，并生成结果表、图表和复现报告。
- `build_site.py` 从结果表自动读取数据，重建 `index.html`。

### 2. GitHub Pages 部署

1. 将整个项目目录推送到 GitHub 仓库。
2. 进入仓库 **Settings → Pages**。
3. 在 **Build and deployment** 中选择 **Deploy from a branch**。
4. 选择 `main` 分支和 `/ (root)` 目录并保存。
5. 等待 GitHub Pages 构建完成，访问仓库对应的 Pages 地址；入口文件为根目录下的 `index.html`。

`index.html` 采用纯静态 HTML/CSS，不依赖外部 CDN、后端服务或构建工具；图表、CSV、Markdown 报告和 Skill 文件均使用相对路径引用，可适配 `https://<用户名>.github.io/<仓库名>/` 形式的项目子路径部署。

## 八、课程提交声明

本项目为 D2RS + AI4S 课程文献结果复现作业，所有模拟重复数据仅用于复现流程、统计方法和可视化演示。项目保留原始文献信息、数据表、数据字典、分析代码、统计结果、复现图表、复现报告和自定义 Skill 文件，便于检查和复现。

> 本数据并非作者原始观测值，而是根据原文表 2 与图 2 的均值、标准差重建的模拟数据，仅用于复现流程和统计方法演示；图 2 部分均值和误差线为图像数字化估计，重复数 n 为假设值。