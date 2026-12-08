# batchaudit

**Batch and Biological Condition Confounding Assessment**  
Version 3.2.1 (P0 frozen)

轻量、统计严谨的批次混杂审计工具。在进行任何批次校正（ComBat、Harmony、removeBatchEffect 等）之前，先回答：

> **当前设计中，批次效应与生物学效应能否被分开估计？**

- **关联强度**（Cramér's V）与 **设计可识别性**（设计矩阵秩 + 二部图连通性）**独立**评估。
- 只有 **秩亏** 或 **二部图不连通** 才会判定为 `CRITICAL`。
- 局部缺组 → `PARTIALLY_IDENTIFIABLE`，不会错误熔断。

零重型依赖（仅 `stats` / `utils`）。Seurat / SingleCellExperiment 封装仅在运行时使用对应包。

---

## 安装

```r
# 本地源码安装
devtools::install("path/to/batchaudit")

# 或直接从压缩包
# install.packages("batchaudit_3.2.1.tar.gz", repos = NULL, type = "source")
```

---

## 快速开始

```r
library(batchaudit)

# 1. 均衡设计
b <- rep(c("B1", "B2"), each = 30)
c <- rep(c("Ctrl", "Treat"), times = 30)
res <- assess_batch_confounding(b, c)
res$decision$risk_level          # "NEGLIGIBLE"
res$identifiability$status       # "IDENTIFIABLE"

# 2. 完全混杂
b2 <- c(rep("B1", 20), rep("B2", 20))
c2 <- c(rep("Ctrl", 20), rep("Treat", 20))
res2 <- assess_batch_confounding(b2, c2)
res2$decision$risk_level         # "CRITICAL"
res2$decision$prohibited_actions # c("ComBat", "ComBat-seq", ...)

# 3. 局部缺组（B3 只有 Ctrl）
b3 <- rep(c("B1", "B2", "B3"), each = 20)
c3 <- c(rep(c("Ctrl", "Treat"), each = 10),
        rep(c("Ctrl", "Treat"), each = 10),
        rep("Ctrl", 20))
res3 <- assess_batch_confounding(b3, c3)
res3$identifiability$status      # "PARTIALLY_IDENTIFIABLE"
res3$decision$risk_level         # "HIGH"（不是 CRITICAL）
```

---

## 单细胞 / Seurat 接入

```r
# 强制按 donor 级别评估，避免细胞数虚高
res <- audit_seurat_batch(
  seurat_obj   = seu,
  batch_col    = "batch",
  condition_col = "disease",
  donor_col    = "donor_id"
)
```

## SingleCellExperiment 接入

```r
res <- audit_sce_batch(
  sce_obj       = sce,
  batch_col     = "batch",
  condition_col = "group",
  donor_col     = "patient"
)
```

## 配对 / 纵向设计预处理

```r
# 同一患者有 Tumor + Normal
  meta          = clinical,
  batch_col     = "cohort",
  condition_col = "tissue",
  subject_col   = "patient_id",
  mode          = "profile"   # 或 "split"
)
res <- assess_batch_confounding(
  prof$batch_profile,
  prof$condition_profile,
  subject_id = prof$subject_id,
  experimental_unit = "subject"
)
```

---

## 决策逻辑（冻结）

| Identifiability              | Risk Level | 含义 |
|------------------------------|------------|------|
| `NON_IDENTIFIABLE`           | CRITICAL   | 秩亏或二部图不连通，禁止先去批次再比较 condition |
| `PARTIALLY_IDENTIFIABLE`     | HIGH       | 部分批次完全缺组，仅完整批次可估计 |
| `IDENTIFIABLE_WITH_LIMITATIONS` | LOW / MODERATE | 局部稀疏或小样本 |
| `IDENTIFIABLE`               | NEGLIGIBLE / LOW / MODERATE | 由关联强度微调 |

---

## 运行测试

```r
devtools::test("batchaudit")
```

包含 11 项确定性回归测试（T01–T09、T11）+ 配对预处理测试。

---

## 明确不做的事（本版本）

- Jaccard 相似度矩阵
- 多协变量设计矩阵 / contrast estimability
- 批次校正方法自动推荐
- 表达矩阵层面 PERMANOVA / PCA
- HTML / Shiny 报告

这些属于后续独立模块，不稀释当前审计工具的判据清晰度。
