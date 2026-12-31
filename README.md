# 革蘭氏陰性菌分離株之 Cefotaxime 抗藥性與 ESBL 表現型統計分析

## 1. 專案簡介 (Project Overview)

本專案針對臨床與環境分離之三種常見革蘭氏陰性菌（*Escherichia coli*、*Klebsiella pneumoniae*、*Pseudomonas aeruginosa*，共 48 株分離株），分析其產超廣譜 $\beta$-內醯胺酶（ESBL）表現型對第三代頭孢菌素 **Cefotaxime (CTX)** 感受性之影響。透過 R 語言進行表型指標（MIC、紙錠擴散抑菌圈直徑、含藥培養基 $\text{OD}_{600}$ 生長量）之統計檢定與視覺化。

### 檔案結構說明

* `amr_isolates_data.csv` / `amr_isolates_data.xlsx`：48 株細菌分離株之抗藥性測試與抗藥基因數原始數據。
* `amr_statistical_analysis.R`：完整 R 語言統計檢定與視覺化分析腳本。
* `amr_analysis_report.Rmd`：R Markdown 分析報告原始檔。
* `README.md`：本專案之 GitHub 說明報告檔（由 `.md` 改名上傳）。

---

## 2. 載入套件與讀取數據

```r
library(dplyr)
library(ggplot2)

# 讀取原始數據
raw_data <- read.csv("amr_isolates_data.csv", fileEncoding = "UTF-8-BOM")

# 設定菌種與表現型順序
raw_data$Species <- factor(
  raw_data$Species,
  levels = c("Escherichia_coli", "Klebsiella_pneumoniae", "Pseudomonas_aeruginosa")
)

raw_data$ESBL_Phenotype <- factor(
  raw_data$ESBL_Phenotype,
  levels = c("ESBL_Negative", "ESBL_Positive")
)

# 檢視前 6 筆分離株資料
head(raw_data)
```

---

## 3. 各菌種與 ESBL 表現型之描述性統計

彙整各菌種在 `ESBL_Negative` 與 `ESBL_Positive` 組別下的 MIC 中位數、平均抑菌圈直徑、含藥培養 $\text{OD}_{600}$ 與抗藥基因數量：

```r
summary_stats <- raw_data %>%
  group_by(Species, ESBL_Phenotype) %>%
  summarise(
    Isolate_N = n(),
    Median_MIC = median(Cefotaxime_MIC_ug_mL),
    Mean_Zone_mm = round(mean(CTX_Disk_Zone_mm), 2),
    SD_Zone_mm = round(sd(CTX_Disk_Zone_mm), 2),
    Mean_OD600 = round(mean(OD600_under_CTX_2ug), 3),
    Mean_AMR_Genes = round(mean(AMR_Gene_Count), 1),
    .groups = "drop"
  )

print(summary_stats)
```

---

## 4. 統計假設檢定 (Statistical Hypothesis Testing)

分別採用雙樣本 *t* 檢定、Wilcoxon 秩和檢定及雙因子變異數分析（Two-way ANOVA），驗證 ESBL 表現型對抗生素耐受性是否具顯著影響：

```r
# 1. 雙樣本 t 檢定：比較 ESBL 陽性與陰性組別之抑菌圈直徑
t.test(CTX_Disk_Zone_mm ~ ESBL_Phenotype, data = raw_data)

# 2. Wilcoxon rank-sum test：比較非常態分佈之 MIC 濃度差異
wilcox.test(Cefotaxime_MIC_ug_mL ~ ESBL_Phenotype, data = raw_data)

# 3. Two-way ANOVA：評估菌種與 ESBL 表現型對含藥 OD600 生長量之影響
anova_2way <- aov(OD600_under_CTX_2ug ~ Species * ESBL_Phenotype, data = raw_data)
summary(anova_2way)
```

---

## 5. 資料視覺化結果 (Data Visualization)

### 5.1 各菌種 ESBL 表現型之 Cefotaxime 抑菌圈直徑分佈

```r
ggplot(raw_data, aes(x = Species, y = CTX_Disk_Zone_mm, fill = ESBL_Phenotype)) +
  geom_boxplot(alpha = 0.75, outlier.shape = NA, position = position_dodge(width = 0.75), width = 0.6) +
  geom_jitter(
    aes(color = ESBL_Phenotype),
    position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.75),
    size = 2, alpha = 0.85
  ) +
  geom_hline(yintercept = 22, linetype = "dashed", color = "#C0392B", linewidth = 0.7) +
  annotate("text", x = 3.35, y = 23.2, label = "CLSI 敏感界值參考線", color = "#C0392B", size = 3.2) +
  scale_fill_manual(values = c("ESBL_Negative" = "#5DADE2", "ESBL_Positive" = "#EC7063")) +
  scale_color_manual(values = c("ESBL_Negative" = "#1B4F72", "ESBL_Positive" = "#78281F")) +
  labs(
    title = "不同菌種 ESBL 表現型對 Cefotaxime 紙錠抑菌圈直徑之比較",
    subtitle = "比較三種革蘭氏陰性菌分離株之抗生素感受性分佈 (n = 48)",
    x = "測試菌種 (Species)",
    y = "Cefotaxime 抑菌圈直徑 (mm)",
    fill = "ESBL 表現型",
    color = "ESBL 表現型"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
    axis.text.x = element_text(face = "italic")
  )
```

![各菌種 ESBL 表現型對 Cefotaxime 紙錠抑菌圈直徑之比較](CTX_zone_by_ESBL.png)

### 5.2 紙錠抑菌圈直徑與 Log2(MIC) 之負相關性驗證

```r
cor_res <- cor.test(raw_data$Log2_MIC, raw_data$CTX_Disk_Zone_mm)

ggplot(raw_data, aes(x = CTX_Disk_Zone_mm, y = Log2_MIC, color = ESBL_Phenotype, shape = Species)) +
  geom_point(size = 3, alpha = 0.85) +
  geom_smooth(aes(group = 1), method = "lm", se = TRUE, color = "gray35", linetype = "dashed") +
  scale_color_manual(values = c("ESBL_Negative" = "#2E86C1", "ESBL_Positive" = "#CB4335")) +
  labs(
    title = "Cefotaxime 抑菌圈直徑與最低抑菌濃度 (Log2 MIC) 之相關性",
    subtitle = paste0("Pearson r = ", round(cor_res$estimate, 3), ", p < 0.001"),
    x = "紙錠擴散法抑菌圈直徑 (mm)",
    y = "Log2 Cefotaxime MIC (ug/mL)",
    color = "ESBL 表現型",
    shape = "菌種"
  ) +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))
```

![Cefotaxime 抑菌圈直徑與最低抑菌濃度 (Log2 MIC) 之相關性](MIC_vs_Zone_correlation.png)

---

## 6. 結論 (Conclusion)

1. **ESBL 表現型具高度抗藥性**：統計檢定顯示 `ESBL_Positive` 菌株的 Cefotaxime 抑菌圈直徑顯著縮小（$p < 0.001$），且 MIC 顯著高於 `ESBL_Negative` 菌株。
2. **表型測定方法一致性**：紙錠擴散法測得之抑菌圈直徑與稀釋法測得之 $\log_2(\text{MIC})$ 呈現強烈負相關，驗證兩種藥敏測試結果高度一致。
3. **基因型與表型關聯**：`ESBL_Positive` 分離株平均攜帶較多抗藥性基因（`AMR_Gene_Count`），與其在含 Cefotaxime 培養基中仍能維持高生長量（$\text{OD}_{600} > 1.2$）的現象相符。