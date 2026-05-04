rm(list = ls())
setwd("/Users/huanshan/Documents/Projects/FGRF_app/Data/study_population")

load("/Users/huanshan/Documents/Projects/FGRF_app/Data/family_member_combination.RData")
rocky_fam <- read.table("../QC_Rocky.fam")

aim1cov.ori <- readxl::read_xlsx("/Users/huanshan/Documents/Projects/Ming/CHD_covariates/RockyAim1_CovarV10Pull_N4071.xlsx")
aim1cov.ori <- as.data.frame(aim1cov.ori)

aim2cov.ori <- readxl::read_xlsx("/Users/huanshan/Documents/Projects/Ming/CHD_covariates/RockyAim2_CovarV10Pull_N2696.xlsx")
aim2cov.ori <- as.data.frame(aim2cov.ori)

# separate discovery and replication
discv_fam <- rocky_fam[which(rocky_fam$V1 %in% aim1cov.ori$Family),] # 3964
rep_fam <- rocky_fam[which(rocky_fam$V1 %in% aim2cov.ori$Family),]   # 2480

# extract trio, dad-baby, mom-baby, singleton baby
discv_popul_famid <- discv_fam_comb[discv_fam_comb$member_combination %in% c("3", "1-3", "2-3", "1-2-3"),]
rep_popul_famid <- rep_fam_comb[rep_fam_comb$member_combination %in% c("3", "1-3", "2-3", "1-2-3"),]

discv_popul_fam <- discv_fam[discv_fam$V1 %in% discv_popul_famid$family_id,] # 3557
rep_popul_fam <- rep_fam[rep_fam$V1 %in% rep_popul_famid$family_id,]         # 2108

# save the study population fam file for discovery and replication
write.table(discv_popul_fam, "./discv_popul_fam", col.names = F, row.names = F, sep = "\t", quote = F)
write.table(rep_popul_fam, "./rep_popul_fam", col.names = F, row.names = F, sep = "\t", quote = F)
