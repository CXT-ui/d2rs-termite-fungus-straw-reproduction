# D2RS 复现项目中文数据字典

对应文献：沈毅等，黑翅土白蚁共生真菌对水稻秸秆生物降解研究，浙江农林大学学报，2023，40(6)：1224–1231。DOI：`10.11833/j.issn.2095-0756.20230140`。

## 通用规则

- 所有数据表均为 UTF-8 编码 CSV，首行为列名，不使用合并单元格。
- 缺失值或不适用的字段统一填写 `NA`，不得填写 `0`、空字符串或 `null`。
- `is_synthetic` 只允许小写 `true` 或 `false`。
- 原始提取表与模拟重复表分开保存，不得混用。
- 处理组统一使用 7 个标准代码：`Tal`、`Tac`、`Ani`、`Pte`、`Tal+Ani`、`Tal+Pte`、`Ani+Pte`。
- 图 4、图 5 不做曲线数字化；`08_characterization_summary.csv` 仅保存结晶度数值和定性描述。

## 数据文件清单

| 文件名 | 行数（不含表头） | 说明 |
|---|---:|---|
| `01_strain_metadata.csv` | 4 | 4 株真菌鉴定信息，对应 Table 1 |
| `02_treatment_metadata.csv` | 7 | 7 个处理组元数据，统一处理代码 |
| `03_antagonism_results.csv` | 6 | 6 个对峙组合结果，对应 Fig. 3 |
| `04_enzyme_activity_summary.csv` | 12 | 图 2 的 12 条均值、SD 和原文显著性字母（原始提取） |
| `05_enzyme_replicates_synthetic.csv` | 36 | 图 2 模拟重复观测值，12 × 3 = 36 行 |
| `06_degradation_summary.csv` | 28 | 表 2 的 28 条均值、SD 和原文显著性字母（原始提取） |
| `07_degradation_replicates_synthetic.csv` | 84 | 表 2 模拟重复观测值，28 × 3 = 84 行 |
| `08_characterization_summary.csv` | 8 | XRD 结晶度数值与 FTIR 定性描述，不做光谱数字化 |
| `09_simulation_manifest.csv` | 1 | 模拟参数与强制声明 |

## 字段定义

| 字段名 | 中文含义 | 类型 | 允许值/单位 | 说明 |
|---|---|---|---|---|
| `strain_code` | 菌株编号 | string | FU-1 \| FU-2 \| FU-4 \| FU-6 | 与 Table 1 一致 |
| `species_name_zh` | 菌种中文名 | string | 文本 | NA |
| `species_name_latin` | 菌种拉丁名 | string | 文本 | NA |
| `genbank_accession` | GenBank 登录号 | string | 文本 | 原文测序结果 |
| `closest_match_species` | BLAST 最近似菌种 | string | 文本 | NA |
| `closest_match_accession` | 最近似菌种 GenBank 登录号 | string | 文本 | NA |
| `similarity_pct` | 序列相似度 | float | 0-100 | 单位：% |
| `is_synthetic` | 是否为模拟数据 | boolean_string | true \| false | 仅允许小写 true / false |
| `source_ref` | 原文出处 | string | Table 1 \| Table 2 \| Fig. 2 \| Fig. 3A-F \| Section 2.2 \| Section 2.5.1 \| Section 2.5.2 | NA |
| `treatment_id` | 处理组编号 | string | T01-T07 | NA |
| `treatment_code` | 处理组标准代码 | string | Tal \| Tac \| Ani \| Pte \| Tal+Ani \| Tal+Pte \| Ani+Pte | 全项目统一命名 |
| `treatment_name_zh` | 处理组中文名 | string | 文本 | NA |
| `treatment_name_latin` | 处理组拉丁名 | string | 文本 | 双菌用 + 连接 |
| `treatment_type` | 处理类型 | enum | single \| dual | NA |
| `strain_codes` | 组成菌株编号 | string | 单菌为 FU-x；双菌用 + 连接 | NA |
| `inoculation_ratio` | 接种比例 | string | 1 \| 0.5+0.5 | 双菌各占 1/2 |
| `compatible` | 双菌是否兼容 | boolean_string | true \| false \| NA | 单菌填 NA |
| `enzyme_assay_included` | 是否进入酶活试验 | boolean_string | true \| false | NA |
| `degradation_assay_included` | 是否进入降解试验 | boolean_string | true \| false | NA |
| `notes` | 备注 | string | 文本或 NA | 无内容统一写 NA |
| `combo_id` | 对峙组合编号 | string | A-F | 对应 Fig. 3A-F |
| `strain_left_code` | 对峙左侧菌株代码 | string | Tal \| Tac \| Ani \| Pte | NA |
| `strain_right_code` | 对峙右侧菌株代码 | string | Tal \| Tac \| Ani \| Pte | NA |
| `outcome` | 对峙结果 | enum | antagonistic \| compatible | NA |
| `inhibition_zone` | 是否产生抑菌圈 | boolean_string | true \| false | NA |
| `mapped_treatment_code` | 对应的降解处理组 | string | Tal+Ani \| Tal+Pte \| Ani+Pte \| NA | 无对应时填 NA |
| `enzyme_record_id` | 酶活汇总记录编号 | string | ENZ01-ENZ12 | NA |
| `enzyme_type` | 纤维素酶类型 | enum | endo_glucanase \| exo_glucanase \| beta_glucosidase | NA |
| `mean_value` | 均值 | float | 数值 | 单位见 unit 列 |
| `sd_value` | 标准差 | float | 数值 | 单位见 unit 列 |
| `unit` | 单位 | enum | ukat_per_L \| percent \| cm^-1 \| NA | ukat_per_L 即 μkat·L^-1 |
| `mean_origin` | 均值来源 | enum | table_exact \| text_exact \| figure_digitized \| NA | NA |
| `sd_origin` | 标准差来源 | enum | table_exact \| figure_digitized \| NA | NA |
| `n_published` | 原文重复数 | string | NA | 原文未报告，统一写 NA |
| `n_sim` | 模拟重复数 | integer | 3 | 固定 n_sim = 3 |
| `published_sig_group` | 原文小写字母分组 | string | 如 a、bc、e，或 NA | 仅作复现对照 |
| `enzyme_obs_id` | 酶活模拟观测编号 | string | ENZR001-ENZR036 | NA |
| `replicate_id` | 模拟重复编号 | integer | 1 \| 2 \| 3 | 对应 z = -1 \| 0 \| 1 |
| `simulation_z` | 模拟标准化残差 | integer | -1 \| 0 \| 1 | NA |
| `activity_value` | 模拟酶活性观测值 | float | 数值 | 单位 kukat_per_L |
| `simulation_seed` | 随机种子 | integer | 20230140 | 固定值 |
| `generation_method` | 模拟生成方法 | string | mean_plus_z_times_sd | value = mean + z * sd |
| `degradation_record_id` | 降解率汇总记录编号 | string | DEG01-DEG28 | NA |
| `component` | 降解指标 | enum | dry_matter \| cellulose \| hemicellulose \| lignin | NA |
| `degradation_obs_id` | 降解率模拟观测编号 | string | DEGR001-DEGR084 | NA |
| `degradation_value` | 模拟降解率观测值 | float | 数值 | 单位 percent |
| `characterization_id` | 理化表征记录编号 | string | CHR01-CHR08 | NA |
| `method` | 理化表征方法 | enum | FTIR \| XRD | NA |
| `sample_state` | 样品状态 | enum | before \| after \| both | NA |
| `metric` | 表征指标 | enum | crystallinity_index \| peak_band | NA |
| `value_numeric` | 表征数值 | float | 数值或 NA | 结晶度单位为 percent；峰位单位为 cm^-1 |
| `qualitative_finding` | 定性描述 | string | 中文文本或 NA | Fig. 4/5 仅做定性描述，不做曲线数字化 |
| `simulation_id` | 模拟批次编号 | string | SIM20230140 | NA |
| `z_pattern` | 标准化残差模式 | string | [-1, 0, 1] | n = 3 时固定使用 |
| `formula` | 模拟数据公式 | string | value = mean + z * sd | NA |
| `scope` | 模拟数据适用复现范围 | string | Table 2; Fig. 2 | NA |
| `required_disclaimer` | 强制声明原文 | string | 完整中文声明 | 所有使用模拟数据的图和报告必须逐字保留 |

## 各文件字段顺序

### `01_strain_metadata.csv`

`strain_code`, `species_name_zh`, `species_name_latin`, `genbank_accession`, `closest_match_species`, `closest_match_accession`, `similarity_pct`, `is_synthetic`, `source_ref`

### `02_treatment_metadata.csv`

`treatment_id`, `treatment_code`, `treatment_name_zh`, `treatment_name_latin`, `treatment_type`, `strain_codes`, `inoculation_ratio`, `compatible`, `enzyme_assay_included`, `degradation_assay_included`, `is_synthetic`, `source_ref`, `notes`

### `03_antagonism_results.csv`

`combo_id`, `strain_left_code`, `strain_right_code`, `outcome`, `inhibition_zone`, `mapped_treatment_code`, `is_synthetic`, `source_ref`, `notes`

### `04_enzyme_activity_summary.csv`

`enzyme_record_id`, `treatment_code`, `strain_code`, `enzyme_type`, `mean_value`, `sd_value`, `unit`, `mean_origin`, `sd_origin`, `n_published`, `n_sim`, `published_sig_group`, `is_synthetic`, `source_ref`, `notes`

### `05_enzyme_replicates_synthetic.csv`

`enzyme_obs_id`, `enzyme_record_id`, `treatment_code`, `enzyme_type`, `replicate_id`, `simulation_z`, `activity_value`, `unit`, `is_synthetic`, `simulation_seed`, `generation_method`, `notes`

### `06_degradation_summary.csv`

`degradation_record_id`, `treatment_code`, `component`, `mean_value`, `sd_value`, `unit`, `mean_origin`, `sd_origin`, `n_published`, `n_sim`, `published_sig_group`, `is_synthetic`, `source_ref`, `notes`

### `07_degradation_replicates_synthetic.csv`

`degradation_obs_id`, `degradation_record_id`, `treatment_code`, `component`, `replicate_id`, `simulation_z`, `degradation_value`, `unit`, `is_synthetic`, `simulation_seed`, `generation_method`, `notes`

### `08_characterization_summary.csv`

`characterization_id`, `method`, `sample_state`, `metric`, `value_numeric`, `unit`, `qualitative_finding`, `is_synthetic`, `source_ref`, `notes`

### `09_simulation_manifest.csv`

`simulation_id`, `n_sim`, `z_pattern`, `simulation_seed`, `formula`, `scope`, `required_disclaimer`, `is_synthetic`, `notes`

## 模拟数据声明

所有使用模拟数据的图、表和报告必须逐字保留以下声明：

> 本数据并非作者原始观测值，而是根据原文表 2 与图 2 的均值、标准差重建的模拟数据，仅用于复现流程和统计方法演示；图 2 部分均值和误差线为图像数字化估计，重复数 n 为假设值。
