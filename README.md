# ubynet

**ubynet** 是一个用于 **分子数据分析与转化网络构建** 的 R 包。  
它提供了从分子数据合并、质量差反应匹配，到构建基于成对质量差 (PMD) 的分子转化网络的潜在使用方法（<ins><b>经提醒，该方法只是数学上的匹配，可能会存在大量不可能发生的反应</b></ins>），慎重使用。  

## 1. 潜在参考文献

1. Liu 等（2023）结合 FT-ICR MS 与反应组学（reactomics）分析，研究了过硫酸盐预处理污泥厌氧发酵过程中溶解性有机质（DOM）的反应活性。[论文 · Water Research](https://doi.org/10.1016/j.watres.2022.119488)
2. Yu 和 Petrick（2020）提出了基于配对质量差（PMD）的反应组学方法。该方法利用高分辨率质谱中成对特征的 *m/z* 差值，在无需预先鉴定化合物结构的情况下推断潜在反应关系。作者在 R 包 `pmd` 中实现了这一方法。[论文 · Communications Chemistry](https://doi.org/10.1038/s42004-020-00403-z) · [pmd 的 GitHub 仓库](https://github.com/yufree/pmd)
3. Danczak 等（2020）在环境代谢组研究中，将 FT-ICR MS 检测到的分子质量差与已知生化转化的质量差匹配，并利用推断的转化关系构建代谢物关系树。[论文 · Nature Communications](https://doi.org/10.1038/s41467-020-19989-y)

**请务必引用相关论文，以及相关作者发表的系列成果。**

**感谢作者们如此精彩又深入的研究，为后续研究提供了新的思路和想法。也感谢作者们在这一领域的持续探索，让更多研究者能够在此基础上继续前行。**

---

## 2. 如何引用 ubynet（自愿引用）

> In order to facilitate the integration of FT-ICR MS data across multiple samples, our team has developed **ubynet**, a specialized R-based software suite that is available for download on GitHub ([https://github.com/uby76/ubynet](https://github.com/uby76/ubynet)).

如果要放在 **参考文献** 部分（软件引用），常见写法是：

**Software citation example (APA style):**

> uby (2025). *ubynet: An R package for molecular data analysis and transformation network construction*. GitHub repository. [https://github.com/uby76/ubynet](https://github.com/uby76/ubynet)

---

## 3. 安装

请先确保安装 remotes 包（ubynet的安装需要依赖的R包较多，请耐心安装）：

```r
install.packages("remotes")
```

从 GitHub 安装 ubynet：

```r
remotes::install_github("uby76/ubynet")
```

构建分子信息树（示例 7.2）还需要 `phangorn` 和 `ggtree`，其中 `ggtree` 来自 Bioconductor：

```r
install.packages(c("phangorn", "BiocManager"))
BiocManager::install("ggtree")
```

---
## 4. 使用示例

![Figure 1](images/figure1.png)
### [两个示例数据](https://github.com/uby76/ubynet/tree/main/testdata)（inflow.csv和outflow.csv）

> 所有函数使用的数据格式均以此为模版，注意列名保持一致即可。

---

## 5. Agent 使用

也可以借助 AI Agent（如 Codex、Claude Code 等）来完成分析。可以参考以下表达：

```text
请从 GitHub 安装 ubynet（remotes::install_github("uby76/ubynet")）。
我的质谱数据在 E:/data/test 文件夹下，请先参照 ubynet 的示例数据（testdata）
把数据整理成相同的格式，再合并各样本的 mass-intensity 数据，
比较 inflow 和 outflow 的分子变化，结果保存到 E:/data/test/results。
```

```text
请基于 E:/data/test 中的数据构建 PMD 反应网络，并导出可在 Gephi 中打开的节点和边文件。
```

---

---

---

## 6. 函数示例

### 1. 合并质量-强度数据（根据mass合并数据）

```r
library(ubynet)
# Merge by mass
# Put all csv files in the folder E:/data/test
res <- merge_mass_intensity(
  dir_path = "E:/data/test",
  output_mass_intensity = "E:/data/test/mass_int.csv",
  output_mass_elements = "E:/data/test/mass_el.csv"
)
```
![Figure 2](images/figure2.png)

### 2. 合并分子式-强度数据（根据Molform合并数据）

```r
library(ubynet)
# Merge by MolForm
# Put all csv files in the folder E:/data/test
dir_path <- "E:/data/test"
# Output file for merged intensity
output_molform_intensity <- "E:/data/test/merged_molform_intensity.csv"
# Output file for merged molecular information
output_molform_elements <- "E:/data/test/merged_molform_elements.csv"
# Output folder for filtered samples (csv)
output_filtered_samples_dir <- "E:/data/test/filtered_samples"

peakObj <- merge_molform_intensity(
    dir_path = dir_path,
    output_molform_intensity = output_molform_intensity,
    output_molform_elements = output_molform_elements,
    output_filtered_samples_dir = output_filtered_samples_dir
)
```
![Figure 3](images/figure3.png)

### 3. 前后样本的差异（disappearance，product，resistant）（慎重使用，只是数学上的匹配，并非真实反应的发生）

<sub>一点点可能的思考，或许disappearance是否是深度不够没有检出呢，稀释曲线或许会有帮助......</sub>

```r
library(ubynet)
# Classify by MolForm, ignoring intensity changes
classify_MolForm("inflow.csv", "outflow.csv", "classified_results_formul.csv")
# Classify by Mass, ignoring intensity changes
classify_Mass("inflow.csv", "outflow.csv", "classified_results_Mass.csv")

# Classify by MolForm, considering intensity changes
classify_MolForm_intensity("inflow.csv", "outflow.csv", "classified_results_formul_intensity.csv")
# Classify by Mass, considering intensity changes
classify_Mass_intensity("inflow.csv", "outflow.csv", "classified_results_Mass_intensity.csv")
```
![Figure 4](images/figure4.png)

### 4. 基于分子式变化的反应匹配（慎重使用，只是数学上的匹配，并非真实反应的发生）
首先根据强度变化识别前体（显著降低）和产物（显著增加或新出现）。
分子式层级：对每个前体分子，加上预定义的元素变化量（数据库中的 reaction delta）生成理论产物分子式，然后与观测到的产物进行匹配。
Mass 层级：使用质量差匹配前体和产物峰。对每个前体，计算预期产物质量 = 前体质量 + 反应 Δmass，然后在指定容差范围内搜索匹配。

匹配规则说明：

1. 重新解析分子式；若分子式与元素列不一致，会导出不匹配的行；
2. 元素列（C, H, O, N, S, Cl, Br, P, I）统一标准化，缺失元素自动补 0；
3. 基于严格的元素守恒进行匹配：所有元素都必须满足反应变化量。例如 -O2 只在其他元素不变、仅 O 减少 2 时才计入；
4. 因此可减少因元素缺失或不一致导致的模糊匹配。

```r
library(ubynet)
match_res <- match_reactions_by_intensity(
  file1 = "inflow.csv",
  file2 = "outflow.csv",
  reaction_delta_file = "reaction_delta.csv",
  out_dir = "results"
)
```

### 5. 基于质量差的反应匹配（慎重使用，只是数学上的匹配，并非真实反应的发生）

```r
library(ubynet)
match_res2 <- match_reactions_by_mass_difference(
  file1 = "inflow.csv",
  file2 = "outflow.csv",
  reaction_delta_file = "reaction_delta.csv",
  out_dir = "results",
  mass_tolerance = 0.005 # Mass tolerance
)
```
![Figure 5](images/figure5.png)

### 6. 基于已知的分子式和MASS计算的PMD反应网络（单样本）

> 方法来源：Yu 和 Petrick（2020）、Danczak 等（2020），详见「1. 潜在参考文献」。

```r
library(ubynet)
edges <- build_mass_pmd_network(
  mol_file = "inflow.csv",
  trans_file = "Transformation_Database_07-2020.csv",
  error_term = 0.00001,
  output_dir = "MS_MolInfor1"
)

```

### 7. 构建树（有三种构建方法）

> 方法来源：Danczak 等（2020），详见「1. 潜在参考文献」。

### 7.1 基于的分子间转化关系构建系统发育树

```r
library(ubynet)
# 1. Use the output of "1. Merge mass-intensity data", since mass differences are computed from mass
data <- read.csv("mass_int.csv", row.names = 1, check.names = FALSE)
mol  <- read.csv("mass_el.csv", row.names = 1, check.names = FALSE)
trans_db <- read.csv("Transformation_Database_07-2020.csv")

# 2. Convert row names to numeric and keep them consistent
rownames(data) <- as.numeric(rownames(data))
rownames(mol)  <- as.numeric(rownames(mol))
common_peaks <- intersect(rownames(data), rownames(mol))
data <- data[common_peaks, , drop = FALSE]
mol  <- mol[common_peaks, , drop = FALSE]

# 3. Convert to binary (1 = present)
data[data > 0] <- 1

# 4. Run the full analysis (transformation detection and tree building)
result <- complete_transformation_analysis(
  data = data,
  mol = mol,
  trans_db = trans_db,
  sample_name = "data1",  # Prefix for output files
  clustering_method = "average",
  build_tree = TRUE
)

```

### 7.2 基于的分子信息构建系统发育树

```r
library(ubynet)
# Calculate these indices for every sample where possible; column names must match
# Indices: "C", "H", "O", "N", "S", "P", "DBE", "AI_Mod", "kdefect"
# Ratios: "OtoC_ratio", "HtoC_ratio", "NtoC_ratio", "PtoC_ratio", "NtoP_ratio"
# These can be calculated with calculate_chemical_indices() (see section 8);
# rename its output columns to match, e.g. O_C -> OtoC_ratio, Kendrick_Defect -> kdefect

res <- build_molecular_dendrogram(
  mol_file = "mass_el.csv",
  sample_name = "data1",
  clustering_method = "average"
)

```
### 7.3 基于的分子信息和分子间转化关系构建系统发育树

```r
library(ubynet)
result <- build_weighted_dendrogram(
    mol_file = "mass_el.csv",
    peak2peak_file = "data1_peak.csv", 
    numtrans_file = "data1_trans.csv",
    sample_name = "data1"
)

```

---

### 8. 其他测试函数

```r
# Calculate chemical indices (AI, AI_Mod, DBE, GFE, NOSC, Kendrick defect, elemental ratios)
indices <- calculate_chemical_indices(
  input_file = "merged_molform_elements.csv",
  output_file = "chemical_indices_results.csv"
)
```

```r
result <- calculate_car_matrix(
    csv_file = "merged_molform_elements.csv",
    db_path = "FTICR_CAR_smart.db",
    car_min = 0.45,
    car_max = 1.0,
    track_direction = FALSE,  # Disable direction tracking; use absolute values
    small_molecules = c("C", "O", "CH2", "H2O", "CO", "O2", "CO2", "NH3", "NH"),
    export_top = TRUE,
    top_n = 50,
    top_output_file = "Top50_formula.csv",
    export_all_summary = TRUE,
    all_summary_file = "Complete_All_Formulas.csv",
    verbose = TRUE
)

# View statistics
print(result$stats)

```

```r
# Run the analysis
result <- batch_car_analysis(
  sample_folder = "path/to/samples",
  db_output_folder = "path/to/databases",
  edge_output_folder = "path/to/edges",
  top50_file = "Top50_formula.csv",
  car_min = 0.45,
  car_max = 1.0
)
```

---

## 7. 📖 部分函数说明

### `merge_mass_intensity()`

* **功能**：合并质量与强度数据，生成统一的质量-强度表。
* **输入**：CSV 文件目录
* **输出**：合并后的 mass-intensity 数据表 + 元数据

---

### `merge_molform_intensity()`

* **功能**：合并分子式与强度数据。
* **输入**：CSV 文件目录
* **输出**：合并后的 molform-intensity 数据表 + 元数据

---

### `match_reactions_by_intensity()`

* **功能**：基于两个样本的强度变化 + 分子式变化，匹配潜在反应。
* **输入**：两个 CSV 文件 + 反应定义表
* **输出**：反应网络边表、反应统计摘要

---

### `match_reactions_by_mass_difference()`

* **功能**：基于质量差匹配反应考虑+两个样本的强度变化。
* **输入**：两个 CSV 文件 + 反应定义表
* **输出**：反应网络边表、反应统计摘要

---

### `build_mass_pmd_network()`
* **功能**：基于分子信息文件和反应数据库，构建成对质量差 (PMD) 分子转化网络。  
* **输入**：  
  - `mol_file`：分子信息文件 (CSV)，需包含分子式和质量信息  
  - `trans_file`：反应数据库文件 (CSV)，需包含 `Name` 和 `Mass` 列（格式同 `Transformation_Database_07-2020.csv`）  
  - `error_term`：质量差匹配容差 (默认 1e-5 Da)  
  - `output_dir`：结果输出目录  
* **输出**：  
  - `edges.csv`：可导入 Gephi 的网络边表
  - `nodes.csv`：可导入 Gephi 的节点表，包含 m/z、分子式及节点度数
  - 在 `output_dir` 中生成网络统计及相关汇总文件
  - 返回构建好的网络边表  
 
---

### `complete_transformation_analysis()`
* **功能**：完整的生化转化分析流程。基于输入的峰值矩阵、分子信息和转化数据库，检测可能的分子间转化关系，并可选择性地构建系统发育树。
* **输入**：

  * `data`：数据矩阵 (CSV)，行为峰值，列为样本；值可为强度或二进制 (存在=1)
  * `mol`：分子信息矩阵 (CSV)，行名需与 `data` 保持一致，通常包含质量或分子式信息
  * `trans_db`：转化数据库文件 (CSV)，需包含 `Name` 和 `Mass` 两列
  * `error_term`：质量差匹配容差 (默认 1e-5 Da)
  * `output_dir`：结果输出目录 (默认当前工作目录)
  * `sample_name`：输出文件名前缀 (默认 `"Dataset"`)
  * `clustering_method`：层次聚类方法，用于系统树构建 (默认 `"average"`)
  * `build_tree`：是否基于转化结果构建系统发育树 (默认 `TRUE`)
* **输出**：

  * 在 `output_dir` 中生成：

    * `{sample_name}_peak.csv`：检测到的峰对及对应的转化关系
    * `{sample_name}_trans.csv`：每个峰涉及的转化次数
    * `{sample_name}_TD_UPGMA.tre`：若 `build_tree=TRUE`，输出系统发育树 (可在 FigTree/iTOL 打开)
  * 返回一个包含以下内容的列表：

    * `transformations`：转化检测结果 (峰对与峰统计信息)
    * `tree_analysis`：系统发育树与网络信息 (若 `build_tree=TRUE`)
    * `sample_name`：数据集名称
    * `parameters`：运行参数 (误差、聚类方法等)

---

### `calculate_chemical_indices()`
* **功能**：根据分子式元素计算化学指数，包括 AI、AI_Mod、DBE、DBE_O、GFE、Kendrick 质量与质量亏损、NOSC 及元素比（O/C、H/C、P/C、N/C、N/P）。
* **输入**：含元素列的 CSV 文件（默认 `merged_molform_elements.csv`）；`kendrick_base` 可选 `"CH2"`（默认）、`"O"`、`"H2"`、`"COO"`、`"H2O"`
* **输出**：在原数据基础上添加指数列的数据表，并保存为 CSV

---

## 8. 许可证

ubynet 采用 [MIT 许可证](LICENSE.md)。
