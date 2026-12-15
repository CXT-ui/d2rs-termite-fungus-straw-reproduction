#!/usr/bin/env python3
"""Generate D2RS data tables and Chinese data dictionary."""
from __future__ import annotations
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

NA = "NA"
N_SIM = 3
SIMULATION_SEED = 20230140
Z_VALUES = [-1, 0, 1]
SIMULATION_ID = "SIM20230140"
REQUIRED_DISCLAIMER = (
    "本数据并非作者原始观测值，而是根据原文表 2 与图 2 的均值、标准差重建的模拟数据，"
    "仅用于复现流程和统计方法演示；图 2 部分均值和误差线为图像数字化估计，重复数 n 为假设值。"
)
TREATMENT_ORDER = ["Tal", "Tac", "Ani", "Pte", "Tal+Ani", "Tal+Pte", "Ani+Pte"]
STRAIN_COLUMNS = [
    "strain_code", "species_name_zh", "species_name_latin", "genbank_accession",
    "closest_match_species", "closest_match_accession", "similarity_pct",
    "is_synthetic", "source_ref",
]
STRAIN_ROWS = [
    ["FU-1", "安拉阿巴德篮状菌", "Talaromyces allahabadensis", "OQ804643", "Talaromyces allahabadensis", "MH727608", 100.00, "false", "Table 1"],
    ["FU-2", "刺孢篮状菌", "Talaromyces aculeatus", "OQ804660", "Talaromyces aculeatus", "HQ392496", 100.00, "false", "Table 1"],
    ["FU-4", "黑曲霉", "Aspergillus niger", "OQ804669", "Aspergillus niger", "MG228418", 100.00, "false", "Table 1"],
    ["FU-6", "灰孔多年卧孔菌", "Perenniporia tephropora", "OQ804677", "Perenniporia tephropora", "MW077095", 99.84, "false", "Table 1"],
]

TREATMENT_COLUMNS = [
    "treatment_id", "treatment_code", "treatment_name_zh", "treatment_name_latin",
    "treatment_type", "strain_codes", "inoculation_ratio", "compatible",
    "enzyme_assay_included", "degradation_assay_included", "is_synthetic",
    "source_ref", "notes",
]
TREATMENT_DATA = [
    ["T01", "Tal", "安拉阿巴德篮状菌", "Talaromyces allahabadensis", "single", "FU-1", "1", NA, "true", "true", "Table 1; Table 2; Fig. 2", "单菌处理；compatible 不适用"],
    ["T02", "Tac", "刺孢篮状菌", "Talaromyces aculeatus", "single", "FU-2", "1", NA, "true", "true", "Table 1; Table 2; Fig. 2", "单菌处理；compatible 不适用"],
    ["T03", "Ani", "黑曲霉", "Aspergillus niger", "single", "FU-4", "1", NA, "true", "true", "Table 1; Table 2; Fig. 2", "单菌处理；compatible 不适用"],
    ["T04", "Pte", "灰孔多年卧孔菌", "Perenniporia tephropora", "single", "FU-6", "1", NA, "true", "true", "Table 1; Table 2; Fig. 2", "单菌处理；compatible 不适用"],
    ["T05", "Tal+Ani", "安拉阿巴德篮状菌 + 黑曲霉", "Talaromyces allahabadensis + Aspergillus niger", "dual", "FU-1+FU-4", "0.5+0.5", "true", "false", "true", "Table 2; Fig. 3D", "兼容双菌组合，进入降解试验"],
    ["T06", "Tal+Pte", "安拉阿巴德篮状菌 + 灰孔多年卧孔菌", "Talaromyces allahabadensis + Perenniporia tephropora", "dual", "FU-1+FU-6", "0.5+0.5", "true", "false", "true", "Table 2; Fig. 3E", "兼容双菌组合，进入降解试验"],
    ["T07", "Ani+Pte", "黑曲霉 + 灰孔多年卧孔菌", "Aspergillus niger + Perenniporia tephropora", "dual", "FU-4+FU-6", "0.5+0.5", "true", "false", "true", "Table 2; Fig. 3F", "兼容双菌组合，进入降解试验；原文最强降解组合"],
]

ANTAGONISM_COLUMNS = [
    "combo_id", "strain_left_code", "strain_right_code", "outcome", "inhibition_zone",
    "mapped_treatment_code", "is_synthetic", "source_ref", "notes",
]
ANTAGONISM_ROWS = [
    ["A", "Tal", "Tac", "antagonistic", "true", NA, "false", "Fig. 3A", "有抑菌圈，表现相互拮抗"],
    ["B", "Tac", "Ani", "antagonistic", "true", NA, "false", "Fig. 3B", "有抑菌圈，表现相互拮抗"],
    ["C", "Tac", "Pte", "antagonistic", "true", NA, "false", "Fig. 3C", "有抑菌圈，表现相互拮抗"],
    ["D", "Tal", "Ani", "compatible", "false", "Tal+Ani", "false", "Fig. 3D", "菌落可接触生长，具备组合降解潜能"],
    ["E", "Tal", "Pte", "compatible", "false", "Tal+Pte", "false", "Fig. 3E", "菌落可接触生长，具备组合降解潜能"],
    ["F", "Ani", "Pte", "compatible", "false", "Ani+Pte", "false", "Fig. 3F", "菌落可接触生长，具备组合降解潜能"],
]

ENZYME_COLUMNS = [
    "enzyme_record_id", "treatment_code", "strain_code", "enzyme_type", "mean_value",
    "sd_value", "unit", "mean_origin", "sd_origin", "n_published", "n_sim",
    "published_sig_group", "is_synthetic", "source_ref", "notes",
]
ENZYME_REP_COLUMNS = [
    "enzyme_obs_id", "enzyme_record_id", "treatment_code", "enzyme_type",
    "replicate_id", "simulation_z", "activity_value", "unit", "is_synthetic",
    "simulation_seed", "generation_method", "notes",
]
ENZYME_DATA = [
    ["ENZ01", "Tal", "FU-1", "endo_glucanase", 3.96, 0.20, "figure_digitized", "b", "均值与 SD 均由 Fig. 2 图像数字化估计；误差线按 SD 处理"],
    ["ENZ02", "Tal", "FU-1", "exo_glucanase", 1.06, 0.08, "figure_digitized", "b", "均值与 SD 均由 Fig. 2 图像数字化估计；误差线按 SD 处理"],
    ["ENZ03", "Tal", "FU-1", "beta_glucosidase", 11.133, 0.10, "text_exact", "a", "均值取自正文 2.2；SD 由 Fig. 2 误差线估计并假定为 SD"],
    ["ENZ04", "Tac", "FU-2", "endo_glucanase", 1.41, 0.17, "figure_digitized", "c", "均值与 SD 均由 Fig. 2 图像数字化估计；误差线按 SD 处理"],
    ["ENZ05", "Tac", "FU-2", "exo_glucanase", 0.73, 0.08, "figure_digitized", "c", "均值与 SD 均由 Fig. 2 图像数字化估计；误差线按 SD 处理"],
    ["ENZ06", "Tac", "FU-2", "beta_glucosidase", 1.06, 0.17, "figure_digitized", "c", "均值与 SD 均由 Fig. 2 图像数字化估计；误差线按 SD 处理"],
    ["ENZ07", "Ani", "FU-4", "endo_glucanase", 4.361, 0.07, "text_exact", "a", "均值取自正文 2.2；SD 由 Fig. 2 误差线估计并假定为 SD"],
    ["ENZ08", "Ani", "FU-4", "exo_glucanase", 1.893, 0.13, "text_exact", "a", "均值取自正文 2.2；SD 由 Fig. 2 误差线估计并假定为 SD"],
    ["ENZ09", "Ani", "FU-4", "beta_glucosidase", 5.08, 0.33, "figure_digitized", "b", "均值与 SD 均由 Fig. 2 图像数字化估计；误差线按 SD 处理"],
    ["ENZ10", "Pte", "FU-6", "endo_glucanase", 3.69, 0.05, "figure_digitized", "b", "均值与 SD 均由 Fig. 2 图像数字化估计；误差线按 SD 处理"],
    ["ENZ11", "Pte", "FU-6", "exo_glucanase", 0.68, 0.12, "figure_digitized", "c", "均值与 SD 均由 Fig. 2 图像数字化估计；误差线按 SD 处理"],
    ["ENZ12", "Pte", "FU-6", "beta_glucosidase", 1.21, 0.21, "figure_digitized", "c", "均值与 SD 均由 Fig. 2 图像数字化估计；误差线按 SD 处理"],
]

DEGRADATION_COLUMNS = [
    "degradation_record_id", "treatment_code", "component", "mean_value", "sd_value",
    "unit", "mean_origin", "sd_origin", "n_published", "n_sim",
    "published_sig_group", "is_synthetic", "source_ref", "notes",
]
DEGRADATION_REP_COLUMNS = [
    "degradation_obs_id", "degradation_record_id", "treatment_code", "component",
    "replicate_id", "simulation_z", "degradation_value", "unit", "is_synthetic",
    "simulation_seed", "generation_method", "notes",
]
DEGRADATION_DATA = [
    ["DEG01", "Tal", "dry_matter", 26.38, 0.33, "e"],
    ["DEG02", "Tal", "cellulose", 27.86, 0.49, "e"],
    ["DEG03", "Tal", "hemicellulose", 19.44, 2.05, "d"],
    ["DEG04", "Tal", "lignin", 13.06, 2.56, "c"],
    ["DEG05", "Tac", "dry_matter", 33.79, 1.16, "bc"],
    ["DEG06", "Tac", "cellulose", 38.49, 0.93, "c"],
    ["DEG07", "Tac", "hemicellulose", 21.75, 2.20, "d"],
    ["DEG08", "Tac", "lignin", 28.96, 2.79, "a"],
    ["DEG09", "Ani", "dry_matter", 32.18, 0.13, "cd"],
    ["DEG10", "Ani", "cellulose", 40.72, 1.71, "bc"],
    ["DEG11", "Ani", "hemicellulose", 30.45, 1.40, "c"],
    ["DEG12", "Ani", "lignin", 26.87, 2.13, "a"],
    ["DEG13", "Pte", "dry_matter", 36.61, 1.02, "ab"],
    ["DEG14", "Pte", "cellulose", 33.96, 0.67, "d"],
    ["DEG15", "Pte", "hemicellulose", 59.77, 0.90, "a"],
    ["DEG16", "Pte", "lignin", 29.66, 1.91, "a"],
    ["DEG17", "Tal+Ani", "dry_matter", 33.66, 1.07, "bc"],
    ["DEG18", "Tal+Ani", "cellulose", 39.91, 2.99, "bc"],
    ["DEG19", "Tal+Ani", "hemicellulose", 33.68, 2.34, "c"],
    ["DEG20", "Tal+Ani", "lignin", 24.38, 1.36, "ab"],
    ["DEG21", "Tal+Pte", "dry_matter", 29.21, 1.57, "de"],
    ["DEG22", "Tal+Pte", "cellulose", 45.60, 2.98, "b"],
    ["DEG23", "Tal+Pte", "hemicellulose", 50.41, 1.94, "b"],
    ["DEG24", "Tal+Pte", "lignin", 14.69, 2.33, "c"],
    ["DEG25", "Ani+Pte", "dry_matter", 38.27, 1.32, "a"],
    ["DEG26", "Ani+Pte", "cellulose", 62.59, 0.70, "a"],
    ["DEG27", "Ani+Pte", "hemicellulose", 51.75, 2.56, "b"],
    ["DEG28", "Ani+Pte", "lignin", 17.39, 0.36, "bc"],
]

CHARACTERIZATION_COLUMNS = [
    "characterization_id", "method", "sample_state", "metric", "value_numeric",
    "unit", "qualitative_finding", "is_synthetic", "source_ref", "notes",
]
CHARACTERIZATION_ROWS = [
    ["CHR01", "XRD", "before", "crystallinity_index", 22.44, "percent", NA, "false", "Section 2.5.2; Fig. 5", "中文正文与中文摘要一致"],
    ["CHR02", "XRD", "after", "crystallinity_index", 32.53, "percent", "非结晶区（2θ = 18.0°）衍射峰下降，结晶区（2θ = 22.5°）衍射峰无明显变化；结晶度由 22.44% 升至 32.53%", "false", "Section 2.5.2; Fig. 5", "英文摘要写作 32.52%；此处采用中文正文与中文摘要的 32.53%"],
    ["CHR03", "FTIR", "both", "peak_band", 3400, "cm^-1", "—OH 伸缩振动吸收峰下降，部分氢键被破坏，分子间作用力减弱", "false", "Section 2.5.1; Fig. 4", "定性描述；未做光谱数字化复现"],
    ["CHR04", "FTIR", "both", "peak_band", 1460, "cm^-1", "半纤维素亚甲基（CH2）弯曲振动吸收峰下降，半纤维素结构被破坏", "false", "Section 2.5.1; Fig. 4", "定性描述；未做光谱数字化复现"],
    ["CHR05", "FTIR", "both", "peak_band", 1370, "cm^-1", "纤维素 CH2 摇摆振动相关吸收峰下降", "false", "Section 2.5.1; Fig. 4", "定性描述；未做光谱数字化复现"],
    ["CHR06", "FTIR", "both", "peak_band", 1315, "cm^-1", "C—H 弯曲振动相关吸收峰下降，表明真菌组合对纤维素具有分解能力", "false", "Section 2.5.1; Fig. 4", "定性描述；未做光谱数字化复现"],
    ["CHR07", "FTIR", "both", "peak_band", 1235, "cm^-1", "半纤维素-木质素复合物 O=C—C 伸缩振动相关吸收峰下降，部分复合结构被瓦解", "false", "Section 2.5.1; Fig. 4", "定性描述；未做光谱数字化复现"],
    ["CHR08", "FTIR", "both", "peak_band", 1160, "cm^-1", "碳链中 C—O—C 伸缩振动相关吸收峰下降，部分碳链结构被破坏，聚合度下降", "false", "Section 2.5.1; Fig. 4", "定性描述；未做光谱数字化复现"],
]

MANIFEST_COLUMNS = [
    "simulation_id", "n_sim", "z_pattern", "simulation_seed", "formula",
    "scope", "required_disclaimer", "is_synthetic", "notes",
]

def build_enzyme_summary() -> pd.DataFrame:
    rows = []
    for rec, trt, strain, enz, mean_v, sd_v, mean_origin, sig, note in ENZYME_DATA:
        rows.append([
            rec, trt, strain, enz, mean_v, sd_v, "ukat_per_L", mean_origin,
            "figure_digitized", NA, N_SIM, sig, "false", "Fig. 2; Section 2.2", note,
        ])
    return pd.DataFrame(rows, columns=ENZYME_COLUMNS)


def build_degradation_summary() -> pd.DataFrame:
    rows = []
    for rec, trt, comp, mean_v, sd_v, sig in DEGRADATION_DATA:
        rows.append([
            rec, trt, comp, mean_v, sd_v, "percent", "table_exact", "table_exact",
            NA, N_SIM, sig, "false", "Table 2", NA,
        ])
    return pd.DataFrame(rows, columns=DEGRADATION_COLUMNS)


def build_enzyme_replicates(summary: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, s in summary.iterrows():
        mean_v = float(s["mean_value"])
        sd_v = float(s["sd_value"])
        for rep_id, z in enumerate(Z_VALUES, start=1):
            rows.append([
                f"ENZR{len(rows) + 1:03d}", s["enzyme_record_id"], s["treatment_code"],
                s["enzyme_type"], rep_id, z, round(mean_v + z * sd_v, 6), s["unit"], "true",
                SIMULATION_SEED, "mean_plus_z_times_sd", NA,
            ])
    return pd.DataFrame(rows, columns=ENZYME_REP_COLUMNS)


def build_degradation_replicates(summary: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, s in summary.iterrows():
        mean_v = float(s["mean_value"])
        sd_v = float(s["sd_value"])
        for rep_id, z in enumerate(Z_VALUES, start=1):
            rows.append([
                f"DEGR{len(rows) + 1:03d}", s["degradation_record_id"],
                s["treatment_code"], s["component"], rep_id, z,
                round(mean_v + z * sd_v, 6), s["unit"], "true", SIMULATION_SEED,
                "mean_plus_z_times_sd", NA,
            ])
    return pd.DataFrame(rows, columns=DEGRADATION_REP_COLUMNS)


def build_tables() -> dict[str, pd.DataFrame]:
    treatment = pd.DataFrame([row[:10] + ["false"] + row[10:] for row in TREATMENT_DATA], columns=TREATMENT_COLUMNS)
    enzyme_summary = build_enzyme_summary()
    degradation_summary = build_degradation_summary()
    manifest = pd.DataFrame([[
        SIMULATION_ID, N_SIM, "[-1, 0, 1]", SIMULATION_SEED, "value = mean + z * sd",
        "Table 2; Fig. 2", REQUIRED_DISCLAIMER, "true",
        "replicate_id 1/2/3 分别对应 z = -1/0/1；等重复数设计",
    ]], columns=MANIFEST_COLUMNS)
    return {
        "01_strain_metadata.csv": pd.DataFrame(STRAIN_ROWS, columns=STRAIN_COLUMNS),
        "02_treatment_metadata.csv": treatment,
        "03_antagonism_results.csv": pd.DataFrame(ANTAGONISM_ROWS, columns=ANTAGONISM_COLUMNS),
        "04_enzyme_activity_summary.csv": enzyme_summary,
        "05_enzyme_replicates_synthetic.csv": build_enzyme_replicates(enzyme_summary),
        "06_degradation_summary.csv": degradation_summary,
        "07_degradation_replicates_synthetic.csv": build_degradation_replicates(degradation_summary),
        "08_characterization_summary.csv": pd.DataFrame(CHARACTERIZATION_ROWS, columns=CHARACTERIZATION_COLUMNS),
        "09_simulation_manifest.csv": manifest,
    }

def validate_reconstruction(summary: pd.DataFrame, replicates: pd.DataFrame, id_col: str, value_col: str) -> None:
    rep = replicates.copy()
    rep[value_col] = rep[value_col].astype(float)
    grouped = rep.groupby(id_col)[value_col].agg(["mean", "std"]).reset_index()
    expected = summary[[id_col, "mean_value", "sd_value"]].copy()
    expected["mean_value"] = expected["mean_value"].astype(float)
    expected["sd_value"] = expected["sd_value"].astype(float)
    check = expected.merge(grouped, on=id_col, how="left")
    if check["mean"].isna().any() or check["std"].isna().any():
        raise ValueError(f"Missing synthetic replicates for {id_col}")
    mean_diff = (check["mean"] - check["mean_value"]).abs().max()
    sd_diff = (check["std"] - check["sd_value"]).abs().max()
    if mean_diff > 1e-9 or sd_diff > 1e-9:
        raise ValueError(f"Reconstruction mismatch for {id_col}: mean_diff={mean_diff}, sd_diff={sd_diff}")


def validate_tables(tables: dict[str, pd.DataFrame]) -> None:
    expected_counts = {
        "01_strain_metadata.csv": 4, "02_treatment_metadata.csv": 7,
        "03_antagonism_results.csv": 6, "04_enzyme_activity_summary.csv": 12,
        "05_enzyme_replicates_synthetic.csv": 36, "06_degradation_summary.csv": 28,
        "07_degradation_replicates_synthetic.csv": 84,
        "08_characterization_summary.csv": 8, "09_simulation_manifest.csv": 1,
    }
    for filename, expected_n in expected_counts.items():
        if filename not in tables:
            raise ValueError(f"Missing table: {filename}")
        if len(tables[filename]) != expected_n:
            raise ValueError(f"{filename}: expected {expected_n} rows, got {len(tables[filename])}")
        df = tables[filename]
        if df.isna().any().any():
            raise ValueError(f"{filename}: found NaN values; use literal NA")
        for col in df.columns:
            if df[col].astype(str).str.strip().eq("").any():
                raise ValueError(f"{filename}: found empty value in {col}")
        if "is_synthetic" in df.columns:
            values = set(df["is_synthetic"].astype(str))
            if not values.issubset({"true", "false"}):
                raise ValueError(f"{filename}: invalid is_synthetic values {values}")

    validate_reconstruction(
        tables["04_enzyme_activity_summary.csv"],
        tables["05_enzyme_replicates_synthetic.csv"],
        "enzyme_record_id", "activity_value",
    )
    validate_reconstruction(
        tables["06_degradation_summary.csv"],
        tables["07_degradation_replicates_synthetic.csv"],
        "degradation_record_id", "degradation_value",
    )
    if set(tables["02_treatment_metadata.csv"]["treatment_code"]) != set(TREATMENT_ORDER):
        raise ValueError("Treatment codes do not match the confirmed 7-group list")

FIELD_SPECS: dict[str, tuple[str, str, str, str]] = {}


def add_field_specs(text: str) -> None:
    for line in text.strip().splitlines():
        parts = line.split("\t")
        if len(parts) != 5:
            raise ValueError(f"Invalid field spec line: {line}")
        FIELD_SPECS[parts[0]] = tuple(parts[1:])


add_field_specs("""
strain_code	菌株编号	string	FU-1 | FU-2 | FU-4 | FU-6	与 Table 1 一致
species_name_zh	菌种中文名	string	文本	
species_name_latin	菌种拉丁名	string	文本	
genbank_accession	GenBank 登录号	string	文本	原文测序结果
closest_match_species	BLAST 最近似菌种	string	文本	
closest_match_accession	最近似菌种 GenBank 登录号	string	文本	
similarity_pct	序列相似度	float	0-100	单位：%
is_synthetic	是否为模拟数据	boolean_string	true | false	仅允许小写 true / false
source_ref	原文出处	string	Table 1 | Table 2 | Fig. 2 | Fig. 3A-F | Section 2.2 | Section 2.5.1 | Section 2.5.2	
treatment_id	处理组编号	string	T01-T07	
treatment_code	处理组标准代码	string	Tal | Tac | Ani | Pte | Tal+Ani | Tal+Pte | Ani+Pte	全项目统一命名
treatment_name_zh	处理组中文名	string	文本	
treatment_name_latin	处理组拉丁名	string	文本	双菌用 + 连接
treatment_type	处理类型	enum	single | dual	
strain_codes	组成菌株编号	string	单菌为 FU-x；双菌用 + 连接	
inoculation_ratio	接种比例	string	1 | 0.5+0.5	双菌各占 1/2
compatible	双菌是否兼容	boolean_string	true | false | NA	单菌填 NA
enzyme_assay_included	是否进入酶活试验	boolean_string	true | false	
degradation_assay_included	是否进入降解试验	boolean_string	true | false	
notes	备注	string	文本或 NA	无内容统一写 NA
combo_id	对峙组合编号	string	A-F	对应 Fig. 3A-F
strain_left_code	对峙左侧菌株代码	string	Tal | Tac | Ani | Pte	
strain_right_code	对峙右侧菌株代码	string	Tal | Tac | Ani | Pte	
outcome	对峙结果	enum	antagonistic | compatible	
inhibition_zone	是否产生抑菌圈	boolean_string	true | false	
mapped_treatment_code	对应的降解处理组	string	Tal+Ani | Tal+Pte | Ani+Pte | NA	无对应时填 NA
enzyme_record_id	酶活汇总记录编号	string	ENZ01-ENZ12	
enzyme_type	纤维素酶类型	enum	endo_glucanase | exo_glucanase | beta_glucosidase	
mean_value	均值	float	数值	单位见 unit 列
sd_value	标准差	float	数值	单位见 unit 列
unit	单位	enum	ukat_per_L | percent | cm^-1 | NA	ukat_per_L 即 μkat·L^-1
mean_origin	均值来源	enum	table_exact | text_exact | figure_digitized | NA	
sd_origin	标准差来源	enum	table_exact | figure_digitized | NA	
n_published	原文重复数	string	NA	原文未报告，统一写 NA
n_sim	模拟重复数	integer	3	固定 n_sim = 3
published_sig_group	原文小写字母分组	string	如 a、bc、e，或 NA	仅作复现对照
""")

add_field_specs("""
enzyme_obs_id	酶活模拟观测编号	string	ENZR001-ENZR036	
replicate_id	模拟重复编号	integer	1 | 2 | 3	对应 z = -1 | 0 | 1
simulation_z	模拟标准化残差	integer	-1 | 0 | 1	
activity_value	模拟酶活性观测值	float	数值	单位 kukat_per_L
simulation_seed	随机种子	integer	20230140	固定值
generation_method	模拟生成方法	string	mean_plus_z_times_sd	value = mean + z * sd
degradation_record_id	降解率汇总记录编号	string	DEG01-DEG28	
component	降解指标	enum	dry_matter | cellulose | hemicellulose | lignin	
degradation_obs_id	降解率模拟观测编号	string	DEGR001-DEGR084	
degradation_value	模拟降解率观测值	float	数值	单位 percent
characterization_id	理化表征记录编号	string	CHR01-CHR08	
method	理化表征方法	enum	FTIR | XRD	
sample_state	样品状态	enum	before | after | both	
metric	表征指标	enum	crystallinity_index | peak_band	
value_numeric	表征数值	float	数值或 NA	结晶度单位为 percent；峰位单位为 cm^-1
qualitative_finding	定性描述	string	中文文本或 NA	Fig. 4/5 仅做定性描述，不做曲线数字化
simulation_id	模拟批次编号	string	SIM20230140	
z_pattern	标准化残差模式	string	[-1, 0, 1]	n = 3 时固定使用
formula	模拟数据公式	string	value = mean + z * sd	
scope	模拟数据适用复现范围	string	Table 2; Fig. 2	
required_disclaimer	强制声明原文	string	完整中文声明	所有使用模拟数据的图和报告必须逐字保留
""")


def build_data_dictionary(tables: dict[str, pd.DataFrame]) -> pd.DataFrame:
    rows = []
    for filename, df in tables.items():
        for column in df.columns:
            if column not in FIELD_SPECS:
                raise KeyError(f"Missing data dictionary definition for {column}")
            meaning_zh, dtype, allowed_values, notes = FIELD_SPECS[column]
            rows.append([filename, column, meaning_zh, dtype, allowed_values, "true", notes or NA])
    return pd.DataFrame(rows, columns=[
        "file_name", "field_name", "meaning_zh", "dtype",
        "allowed_values", "required", "notes",
    ])

def build_dictionary_markdown(tables: dict[str, pd.DataFrame], dictionary: pd.DataFrame) -> str:
    lines = [
        "# D2RS 复现项目中文数据字典",
        "",
        "对应文献：沈毅等，黑翅土白蚁共生真菌对水稻秸秆生物降解研究，浙江农林大学学报，2023，40(6)：1224–1231。DOI：`10.11833/j.issn.2095-0756.20230140`。",
        "",
        "## 通用规则",
        "",
        "- 所有数据表均为 UTF-8 编码 CSV，首行为列名，不使用合并单元格。",
        "- 缺失值或不适用的字段统一填写 `NA`，不得填写 `0`、空字符串或 `null`。",
        "- `is_synthetic` 只允许小写 `true` 或 `false`。",
        "- 原始提取表与模拟重复表分开保存，不得混用。",
        "- 处理组统一使用 7 个标准代码：`Tal`、`Tac`、`Ani`、`Pte`、`Tal+Ani`、`Tal+Pte`、`Ani+Pte`。",
        "- 图 4、图 5 不做曲线数字化；`08_characterization_summary.csv` 仅保存结晶度数值和定性描述。",
        "",
        "## 数据文件清单",
        "",
        "| 文件名 | 行数（不含表头） | 说明 |",
        "|---|---:|---|",
    ]
    file_notes = {
        "01_strain_metadata.csv": "4 株真菌鉴定信息，对应 Table 1",
        "02_treatment_metadata.csv": "7 个处理组元数据，统一处理代码",
        "03_antagonism_results.csv": "6 个对峙组合结果，对应 Fig. 3",
        "04_enzyme_activity_summary.csv": "图 2 的 12 条均值、SD 和原文显著性字母（原始提取）",
        "05_enzyme_replicates_synthetic.csv": "图 2 模拟重复观测值，12 × 3 = 36 行",
        "06_degradation_summary.csv": "表 2 的 28 条均值、SD 和原文显著性字母（原始提取）",
        "07_degradation_replicates_synthetic.csv": "表 2 模拟重复观测值，28 × 3 = 84 行",
        "08_characterization_summary.csv": "XRD 结晶度数值与 FTIR 定性描述，不做光谱数字化",
        "09_simulation_manifest.csv": "模拟参数与强制声明",
    }
    for filename, df in tables.items():
        lines.append(f"| `{filename}` | {len(df)} | {file_notes.get(filename, '')} |")
    lines.extend(["", "## 字段定义", "", "| 字段名 | 中文含义 | 类型 | 允许值/单位 | 说明 |", "|---|---|---|---|---|"])
    seen = set()
    for _, row in dictionary.iterrows():
        field = row["field_name"]
        if field in seen:
            continue
        seen.add(field)
        cells = [str(row[k]).replace('|', '\\|') for k in ['meaning_zh', 'dtype', 'allowed_values', 'notes']]
        lines.append(f"| `{field}` | {cells[0]} | {cells[1]} | {cells[2]} | {cells[3]} |")
    lines.extend(["", "## 各文件字段顺序", ""])
    for filename, df in tables.items():
        lines.append(f"### `{filename}`")
        lines.append("")
        lines.append(", ".join(f"`{c}`" for c in df.columns))
        lines.append("")
    lines.extend([
        "## 模拟数据声明",
        "",
        "所有使用模拟数据的图、表和报告必须逐字保留以下声明：",
        "",
        f"> {REQUIRED_DISCLAIMER}",
        "",
    ])
    return "\n".join(lines)


def main() -> None:
    tables = build_tables()
    validate_tables(tables)
    for filename, df in tables.items():
        df.to_csv(DATA_DIR / filename, index=False, encoding="utf-8", na_rep=NA, lineterminator="\n")
    dictionary = build_data_dictionary(tables)
    dictionary.to_csv(DATA_DIR / "data_dictionary.csv", index=False, encoding="utf-8", na_rep=NA, lineterminator="\n")
    (DATA_DIR / "data_dictionary.md").write_text(build_dictionary_markdown(tables, dictionary), encoding="utf-8")
    print("Generated 9 data tables and Chinese data dictionary in:", DATA_DIR)
    for filename, df in tables.items():
        print(f"  {filename}: {len(df)} rows, {len(df.columns)} columns")


if __name__ == "__main__":
    main()
