rm(list = ls())
setwd("/Users/huanshan/Documents/Projects/FGRF_app/Data/study_population/pre_YfamX/pre_X/")

load("../pre_Y_fam/Y_family.RData")
load("all_family_cov_imputed.RData")

discv_cov <- imcovt1[, c("Id", "C_mage_d", "C_bmi", "race_2", "race_3",
                         paste("hhincome", 2:6, sep = "_"),
                         paste("c_meduc", 2:5, sep = "_"),
                         "FAdichot")]
rep_cov <- imcovt2[, c("Id", "C_mage_d", "C_bmi", "race_2", "race_3",
                       paste("hhincome", 2:6, sep = "_"),
                       paste("c_meduc", 2:5, sep = "_"),
                       "FAdichot")]

# combine with family matrix
all(family_discv$V1 %in% discv_cov$Id)  # check TRUE
all(family_rep$V1 %in% rep_cov$Id)      # check TRUE

family_discv$order_id <- 1:nrow(family_discv)
discv_family_cov <- merge(family_discv, discv_cov, by.x = "V1", by.y = "Id", all.x = T)
discv_family_cov <- discv_family_cov[order(discv_family_cov$order_id),]

family_rep$order_id <- 1:nrow(family_rep)
rep_family_cov <- merge(family_rep, rep_cov, by.x = "V1", by.y = "Id", all.x = T)
rep_family_cov <- rep_family_cov[order(rep_family_cov$order_id),]

# combine with pca
load("/Users/huanshan/Documents/Projects/FGRF_app/Data/study_population/pre_YfamX/PCA/discv/discv_pca.RData")
load("/Users/huanshan/Documents/Projects/FGRF_app/Data/study_population/pre_YfamX/PCA/rep/rep_pca.RData")

colnames(discv_pca) <- paste("PC", 1:32, sep = "")
colnames(rep_pca) <- paste("PC", 1:32, sep = "")

discv_pca <- data.frame(discv_pca[, 1:10])
rep_pca <- data.frame(rep_pca[, 1:10])

discv_pca$id <- rownames(discv_pca)
rep_pca$id <- gsub("-", "_", rownames(rep_pca))

discv_cov_pca <- merge(discv_family_cov, discv_pca, by.x = "V2", by.y = "id", all.x = T)
discv_cov_pca <- discv_cov_pca[order(discv_cov_pca$order_id),]
all(discv_cov_pca$order_id == 1:nrow(discv_cov_pca))

rep_cov_pca <- merge(rep_family_cov, rep_pca, by.x = "V2", by.y = "id", all.x = T)
rep_cov_pca <- rep_cov_pca[order(rep_cov_pca$order_id),]
all(rep_cov_pca$order_id == 1:nrow(rep_cov_pca))

# extract necessary variables
discv_cov_pca <- discv_cov_pca[, c("V2", "C_mage_d", "C_bmi", "race_2", "race_3",
                                   paste("hhincome", 2:6, sep = "_"),
                                   paste("c_meduc", 2:5, sep = "_"),
                                   "FAdichot", paste("PC", 1:10, sep = ""))]

rep_cov_pca <- rep_cov_pca[, c("V2", "C_mage_d", "C_bmi", "race_2", "race_3",
                               paste("hhincome", 2:6, sep = "_"),
                               paste("c_meduc", 2:5, sep = "_"),
                               "FAdichot", paste("PC", 1:10, sep = ""))]

save(discv_cov_pca, rep_cov_pca,
     file = "/Users/huanshan/Documents/Projects/FGRF_app/Data/study_population/pre_YfamX/pre_X/COV_PCA.RData")
