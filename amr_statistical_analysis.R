# ==============================================================================
# 細菌抗藥性表現型與 Cefotaxime 感受性統計分析腳本
# 適用資料檔：amr_isolates_data.csv (或轉存後之 amr_isolates_data.xlsx)
# ==============================================================================

# 1. 載入必要套件 (若尚未安裝請執行 install.packages(c("dplyr", "ggplot2", "readxl")))
library(dplyr)
library(ggplot2)
# library(readxl) # 若讀取 Excel 檔請取消註解

# 2. 讀取實驗原始數據 (請確保資料檔與此 .R 檔位於同一工作目錄)
raw_data <- read.csv("amr_isolates_data.csv", fileEncoding = "UTF-8-BOM")
# raw_data <- read_excel("amr_isolates_data.xlsx")

# 設定菌種與表現型因子順序
raw_data$Species <- factor(
  raw_data$Species,
  levels = c("Escherichia_coli", "Klebsiella_pneumoniae", "Pseudomonas_aeruginosa")
)

raw_data$ESBL_Phenotype <- factor(
  raw_data$ESBL_Phenotype,
  levels = c("ESBL_Negative", "ESBL_Positive")
)

# 檢視資料結構與前六筆數據
str(raw_data)
head(raw_data)

# 3. 各菌種與 ESBL 表現型之描述性統計
summary_stats <- raw_data %>%
  group_by(Species, ESBL_Phenotype) %>%
  summarise(
    Isolate_N = n(),
    Median_MIC = median(Cefotaxime_MIC_ug_mL),
    Mean_Zone_mm = round(mean(CTX_Disk_Zone_mm), 2),
    SD_Zone_mm = round(sd(CTX_Disk_Zone_mm), 2),
    Mean_OD600 = round(mean(OD600_under_CTX_2ug), 3),
    SD_OD600 = round(sd(OD600_under_CTX_2ug), 3),
    Mean_AMR_Genes = round(mean(AMR_Gene_Count), 1),
    .groups = "drop"
  )

print(summary_stats)

# 4. 假設檢定：比較 ESBL Positive 與 Negative 菌株在抑菌圈與 MIC 上之差異
# 4.1 雙樣本 t 檢定 (檢定抑菌圈直徑差異)
t_res <- t.test(CTX_Disk_Zone_mm ~ ESBL_Phenotype, data = raw_data)
print(t_res)

# 4.2 非參數檢定 Wilcoxon rank-sum test (檢定 MIC 濃度倍數差異)
wilcox_res <- wilcox.test(Cefotaxime_MIC_ug_mL ~ ESBL_Phenotype, data = raw_data)
print(wilcox_res)

# 4.3 雙因子變異數分析 (Two-way ANOVA：檢定菌種與 ESBL 表現型對 OD600 的交互作用)
anova_2way <- aov(OD600_under_CTX_2ug ~ Species * ESBL_Phenotype, data = raw_data)
summary(anova_2way)

# 5. 繪製圖表 1：各菌種 ESBL 陽性與陰性菌株之 Cefotaxime 抑菌圈直徑分佈 (盒鬚圖)
p1 <- ggplot(raw_data, aes(x = Species, y = CTX_Disk_Zone_mm, fill = ESBL_Phenotype)) +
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

print(p1)
ggsave("CTX_zone_by_ESBL.png", plot = p1, width = 8.5, height = 5, dpi = 300)

# 6. 繪製圖表 2：Log2(MIC) 與抑菌圈直徑之相關性迴歸散佈圖
cor_res <- cor.test(raw_data$Log2_MIC, raw_data$CTX_Disk_Zone_mm)
cat("\nLog2(MIC) 與抑菌圈直徑之 Pearson 相關係數 r =", round(cor_res$estimate, 3),
    ", p-value =", format.pval(cor_res$p.value, digits = 3), "\n")

p2 <- ggplot(raw_data, aes(x = CTX_Disk_Zone_mm, y = Log2_MIC, color = ESBL_Phenotype, shape = Species)) +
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

print(p2)
ggsave("MIC_vs_Zone_correlation.png", plot = p2, width = 8, height = 5, dpi = 300)
