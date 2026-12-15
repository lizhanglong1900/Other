setwd('/media/lizhanglong/Luojimap/eCAVIAR/')
library(data.table)
library(dplyr)
data_eqtl <- fread(file = '/media/lizhanglong/Luojimap/GTEx/处理后的/Whole_Blood.v8.signif_variant_gene_pairs.sumstats')
data_dis <- fread(file = './Dry_eye_meta.sumstats')

gene_list <- unique(data_eqtl$GENE)
data_dis$Z_gwas <- data_dis$BETA / data_dis$SE
bim <- fread("./1000g/EUR.bim", header = FALSE)
head(bim)
# 1. 读取单个基因的 GTEx v8 eQTL 数据 
data_gene <- subset(data_eqtl, data_eqtl$GENE == gene_list[20])
data_gene$Z_qtl <- data_gene$BETA / data_gene$SE
data_gene <- na.omit(data_gene)

# 1.1 寻找 lead
lead_idx <- which.max(abs(data_gene$Z))
lead_pos <- data_gene$POS[lead_idx]
lead_id  <- data_gene$SNP[lead_idx]
# 1.2 窗口
window_size <- 500000 
locus_df <- data_gene %>%
  filter(POS >= (lead_pos - window_size) & POS <= (lead_pos + window_size))
# 1.3 限制SNP数量
max_snps <- 1000
if (nrow(locus_df) > max_snps) {
  locus_df <- locus_df %>%
    mutate(dist = abs(POS - lead_pos)) %>%
    arrange(dist) %>%
    slice(1:max_snps) %>%
    select(-dist)
}

Common_SNP <- intersect(locus_df$SNP, data_dis$SNP)
Common_SNP <- intersect(Common_SNP, bim$V2)

Select_eqtl <- subset(locus_df, locus_df$SNP %in% Common_SNP)
Select_gwas <- subset(data_dis, data_dis$SNP %in% Common_SNP)

merged <- merge(Select_eqtl, Select_gwas, by = 'SNP')
cat("GWAS 与该基因 eQTL 取交集后的总 SNP 数:", nrow(merged), "\n")

cleaned_df <- merged %>%
  mutate(
    REF.x = toupper(REF.x),
    ALT.x = toupper(ALT.x),
    REF.y = toupper(REF.y),
    ALT.y = toupper(ALT.y)
  ) %>%
  mutate(
    allele_status = case_when(
      REF.x == REF.y & ALT.x == ALT.y ~ "same",     # 完全一致：Z值不变
      REF.x == ALT.y & ALT.x == REF.y ~ "flipped",  # 方向相反：Z值取反
      TRUE ~ "mismatch"                             # 既不相同也不相反：对应有误
    )
  ) %>%
  filter(allele_status != "mismatch", !is.na(Z_qtl), !is.na(Z_gwas)) %>%
  mutate(
    Z_gwas = ifelse(allele_status == "flipped", -Z_gwas, Z_gwas)
  )

fwrite(cleaned_df[, .(SNP)], "locus_snps.txt", col.names = FALSE)
fwrite(cleaned_df, "locus_merged_temp.txt", sep = "\t")


plink_bin <- "/home/lizhanglong/Plink/plink/plink"                  # 如果报错找不到命令，改成具体路径如 "/home/user/bin/plink"
bfile_ref <- "./1000g/EUR"      # 不带 .bed/.bim/.fam 后缀
ecaviar_bin <- "/media/lizhanglong/Luojimap/eCAVIAR/caviar-master/CAVIAR-C++/eCAVIAR"
out_prefix  <- "./res/gene_1" # 输出文件前缀

cmd1 <- sprintf("%s --bfile %s --extract locus_snps.txt --make-bed --out ./locus_gene/tmp_sub", plink_bin, bfile_ref)
cmd2 <- sprintf("%s --bfile ./locus_gene/tmp_sub --r square --out ./locus_gene/tmp_ld", plink_bin)

system(cmd1)
system(cmd2)


sub_bim <- fread("./locus_gene/tmp_sub.bim", header = FALSE)
ld_mat  <- as.matrix(fread("./locus_gene/tmp_ld.ld", header = FALSE))

# 过滤单态位点导致的 NaN
valid_idx  <- which(rowSums(is.na(ld_mat)) == 0)
ld_clean   <- ld_mat[valid_idx, valid_idx]
valid_snps <- sub_bim$V2[valid_idx]

final_df <- merged[match(valid_snps, merged$SNP), ]


# 导出 eCAVIAR 所需的最终文件（无表头）
fwrite(as.data.table(ld_clean), "./data/final.ld", col.names = FALSE, sep = "\t")
fwrite(final_df[, .(SNP, Z_gwas)], "./data/gwas.z", col.names = FALSE, sep = "\t")
fwrite(final_df[, .(SNP, Z_qtl)],  "./data/eqtl.z", col.names = FALSE, sep = "\t")

cmd_ecaviar <- sprintf("%s -l ./data/final.ld -l ./data/final.ld -z ./data/gwas.z -z ./data/eqtl.z -c 2 -r 0.95 -o %s", 
                       ecaviar_bin, out_prefix)
system(cmd_ecaviar)
