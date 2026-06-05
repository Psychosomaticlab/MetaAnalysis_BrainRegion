install.packages(c("metafor"))
library(metafor)

setwd("pathway")
aanat_1 <- read.csv("matched_AANAT_Caudate.csv", encoding = "UTF-8")
aanat_2 <- read.csv("matched_AANAT_Putamen.csv", encoding = "UTF-8")
combined <- rbind(aanat_1, aanat_2)



rs_counts <- table(combined$SNP.Id)
unique_rs <- names(rs_counts[rs_counts == 1])
sole <- combined[combined$SNP.Id %in% unique_rs, ]
duplicated_rs <- names(rs_counts[rs_counts >1])
dupl <- combined[combined$SNP.Id %in% duplicated_rs, ]

library(dplyr)

merged_results <- dupl %>%
  group_by(SNP.Id, gene_id, variant_id) %>%
  summarise(
    # slope（fixed-effect）
    slope_combined = weighted.mean(
      x = slope,
      w = 1 / (slope_se^2)
    ),
    # slope_se
    slope_se_combined = sqrt(1 / sum(1 / (slope_se^2))),
    #  ma_samples
    ma_samples_combined = sum(ma_samples, na.rm = TRUE),
    #  pval_beta（Fisher's method）
    pval_beta_combined = {
      pvals <- pval_beta
      chi_sq <- -2 * sum(log(pvals))
      df <- 2 * length(pvals)
      pchisq(chi_sq, df = df, lower.tail = FALSE)
    },
    #  Tissue
    Tissue_combined = paste(unique(Tissue), collapse = ", "),
    
  ) %>%
  ungroup()


merged_results <- merged_results %>%
  rename(
    gene_id = gene_id,
    variant_id = variant_id,
    slope = slope_combined,
    slope_se = slope_se_combined,
    ma_samples = ma_samples_combined,
    pval_beta = pval_beta_combined,
    Tissue = Tissue_combined,
    SNP.Id = SNP.Id
  )


sole_cols <- colnames(sole)


for (col in sole_cols) {
  if (!(col %in% colnames(merged_results))) {
    merged_results[[col]] <- ""  # 或 NA
  }
}
merged_results <- merged_results[, sole_cols]

merged_results$tss_distance <- as.integer(merged_results$tss_distance)
merged_results$af <- as.numeric(merged_results$af)
merged_results$ma_count <- as.integer(merged_results$ma_count)
merged_results$pval_nominal <- as.numeric(merged_results$pval_nominal)
merged_results$pval_nominal_threshold <- as.numeric(merged_results$pval_nominal_threshold)
merged_results$min_pval_nominal <- as.numeric(merged_results$min_pval_nominal)

final_merged <- bind_rows(sole, merged_results)

final_merged <- final_merged[final_merged$ma_samples >= 50, ]

write.csv(
  final_merged,
  file = "cat_brain.csv",
  row.names = FALSE,  
  na = ""             
)
