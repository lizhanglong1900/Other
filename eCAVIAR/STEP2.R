setwd('/media/lizhanglong/Luojimap/eCAVIAR/')
library(data.table)
library(dplyr)

# ==============================================================================
# 0. 创建必要的输出目录与路径设置
# ==============================================================================
dir.create("./locus_gene", showWarnings = FALSE)
dir.create("./data", showWarnings = FALSE)
dir.create("./res", showWarnings = FALSE)

plink_bin   <- "/home/lizhanglong/Plink/plink/plink"
bfile_ref   <- "./1000g/EUR"
ecaviar_bin <- "/media/lizhanglong/Luojimap/eCAVIAR/caviar-master/CAVIAR-C++/eCAVIAR"

# ==============================================================================
# 1. 读取全局基础数据（只读一次，放在循环外面加快速度）
# ==============================================================================
data_eqtl <- fread('/media/lizhanglong/Luojimap/GTEx/处理后的/Colon_Transverse.v8.signif_variant_gene_pairs.sumstats')
data_dis  <- fread('./Dry_eye_meta.sumstats')
bim       <- fread("./1000g/EUR.bim", header = FALSE)


# 提前算好全量 Z 值并过滤缺失值
data_eqtl <- data_eqtl %>%
  mutate(Z_qtl = BETA / SE) %>%
  filter(!is.na(Z_qtl) & is.finite(Z_qtl))

data_dis <- data_dis %>%
  mutate(Z_gwas = BETA / SE) %>%
  filter(!is.na(Z_gwas) & is.finite(Z_gwas))

# 提前把 eQTL 和参考面板取交集，大幅减小后续循环体量
data_eqtl <- data_eqtl %>% filter(SNP %in% bim$V2)
gene_list <- unique(data_eqtl$GENE)

cat("共有待分析基因数:", length(gene_list), "\n")

# 用于存放所有基因汇总结果的列表
summary_list <- list()


# ==============================================================================
# 2. 开始循环遍历每个基因
# ==============================================================================
for (i in seq_along(gene_list)) {
  curr_gene <- gene_list[i]
  # 清理基因名中可能存在的特殊字符（如版本号后的点），防止文件名报错
  cat(sprintf("[%d / %d] 开始分析基因: %s ...\n", i, length(gene_list), curr_gene))
  safe_gene <- gsub("[^[:alnum:]_.-]", "_", curr_gene)
  
  # 2.1 提取当前基因数据
  data_gene <- data_eqtl[GENE == curr_gene]
  if (nrow(data_gene) < 2) next
  
  # 2.2 先与疾病 GWAS 取交集并对齐等位基因方向
  merged <- inner_join(data_gene, data_dis, by = "SNP")
  if (nrow(merged) < 2) next
  
  cleaned_df <- merged %>%
    mutate(
      REF.x = toupper(REF.x),
      ALT.x = toupper(ALT.x),
      REF.y = toupper(REF.y),
      ALT.y = toupper(ALT.y),
      allele_status = case_when(
        REF.x == REF.y & ALT.x == ALT.y ~ "same",
        REF.x == ALT.y & ALT.x == REF.y ~ "flipped",
        TRUE ~ "mismatch"
      )
    ) %>%
    filter(allele_status != "mismatch") %>%
    mutate(Z_gwas = ifelse(allele_status == "flipped", -Z_gwas, Z_gwas)) %>%
    distinct(SNP, .keep_all = TRUE)
  
  if (nrow(cleaned_df) < 2) next
  
  # 2.3 在有效交集内寻找 Lead SNP 并截取 ±500kb 窗口
  lead_idx <- which.max(abs(cleaned_df$Z_qtl))
  lead_pos <- cleaned_df$POS.x[lead_idx]
  
  locus_df <- cleaned_df %>%
    filter(POS.x >= (lead_pos - 500000) & POS.x <= (lead_pos + 500000))
  
  if (nrow(locus_df) > 1000) {
    locus_df <- locus_df %>%
      mutate(dist = abs(POS.x - lead_pos)) %>%
      arrange(dist) %>%
      slice(1:1000) %>%
      select(-dist)
  }
  
  if (nrow(locus_df) < 2) next
  
  # 2.4 写出 SNP 列表并调用 PLINK 计算 LD
  fwrite(locus_df[, .(SNP)], "./locus_gene/locus_snps.txt", col.names = FALSE)
  
  cmd1 <- sprintf("%s --bfile %s --extract ./locus_gene/locus_snps.txt --make-bed --out ./locus_gene/tmp_sub --silent", plink_bin, bfile_ref)
  cmd2 <- sprintf("%s --bfile ./locus_gene/tmp_sub --r square --out ./locus_gene/tmp_ld --silent", plink_bin)
  system(cmd1)
  system(cmd2)
  
  if (!file.exists("./locus_gene/tmp_ld.ld")) next
  
  # 2.5 剔除 NaN 并严格锁死顺序（注意这里修复为从 locus_df 匹配！）
  sub_bim <- fread("./locus_gene/tmp_sub.bim", header = FALSE)
  ld_mat  <- as.matrix(fread("./locus_gene/tmp_ld.ld", header = FALSE))
  
  valid_idx <- which(rowSums(is.na(ld_mat)) == 0)
  if (length(valid_idx) < 2) next
  
  ld_clean   <- ld_mat[valid_idx, valid_idx]
  valid_snps <- sub_bim$V2[valid_idx]
  
  final_df <- locus_df[match(valid_snps, locus_df$SNP), ]
  
  # 2.6 导出 eCAVIAR 输入文件并运行
  fwrite(as.data.table(ld_clean), "./data/final.ld", col.names = FALSE, sep = "\t")
  fwrite(final_df[, .(SNP, Z_gwas)], "./data/gwas.z", col.names = FALSE, sep = "\t")
  fwrite(final_df[, .(SNP, Z_qtl)],  "./data/eqtl.z", col.names = FALSE, sep = "\t")
  
  out_prefix <- paste0("./res/", safe_gene)
  cmd_ecaviar <- sprintf("%s -l ./data/final.ld -l ./data/final.ld -z ./data/gwas.z -z ./data/eqtl.z -c 2 -r 0.95 -o %s > /dev/null", 
                         ecaviar_bin, out_prefix)
  system(cmd_ecaviar)
  
  # 2.7 提取当前基因的最大 CLPP 存入汇总列表
  col_file <- paste0(out_prefix, "_col")
  if (file.exists(col_file)) {
    col_res <- fread(col_file) %>% arrange(desc(CLPP))
    max_clpp <- col_res$CLPP[1]
    summary_list[[curr_gene]] <- data.table(
      GENE        = curr_gene,
      n_SNPs      = nrow(final_df),
      Top_SNP     = col_res$SNP_ID[1],
      Max_CLPP    = col_res$CLPP[1],
      Sum_CLPP    = sum(col_res$CLPP),
      Significant = ifelse(col_res$CLPP[1] > 0.01, "Yes", "No")
    )
  
    # 输出分析成功提示及最高 CLPP 值
    cat(sprintf("  --> 基因 %s 分析成功！(保留 SNP数: %d, Max CLPP = %.4f)\n", 
                curr_gene, nrow(final_df), max_clpp))
  } else {
    cat(sprintf("  --> 基因 %s 分析失败（未生成结果文件）\n", curr_gene))
  }
  flush.console() # 强制实时刷新控制台输出
  
  # 清理本轮 PLINK 临时文件，防止上一轮残留干扰下一轮
  file.remove(list.files("./locus_gene", full.names = TRUE))
  
  if (i %% 50 == 0) cat(sprintf("已完成进度: %d / %d\n", i, length(gene_list)))
}


# ==============================================================================
# 3. 合并所有基因结果并保存总表
# ==============================================================================
final_summary <- rbindlist(summary_list) %>% arrange(desc(Max_CLPP))
fwrite(final_summary, "./Colon_Transverse_All_Genes_eCAVIAR_Summary.txt", sep = "\t")

sig_genes <- final_summary %>% filter(Max_CLPP > 0.05)
cat("分析完成！共发现显著共定位基因 (CLPP > 0.05) 数量:", nrow(sig_genes), "\n")
print(sig_genes)