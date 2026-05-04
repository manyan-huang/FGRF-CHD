rm(list = ls())
setwd("/Users/huanshan/Documents/Projects/FGRF_app/Data/study_population/pre_YfamX/pre_X/")

a <- read.csv("/Users/huanshan/Documents/Projects/Ming/CHD_covariates/Dataset_CSV.csv")  # 3202 181

aim1cov.ori <- readxl::read_xlsx("/Users/huanshan/Documents/Projects/Ming/CHD_covariates/RockyAim1_CovarV10Pull_N4071.xlsx")
aim1cov.ori <- as.data.frame(aim1cov.ori)  # 4071 15

aim2cov.ori <- readxl::read_xlsx("/Users/huanshan/Documents/Projects/Ming/CHD_covariates/RockyAim2_CovarV10Pull_N2696.xlsx")
aim2cov.ori <- as.data.frame(aim2cov.ori)  # 2692 12

d <- read.csv("/Users/huanshan/Documents/Projects/Ming/CHD_covariates/Updated Data 11.23/Dataset_CSV.csv")  # 3202 183, two FA variables added

# combine income category: 10k to 50k, less than 10k, and more than 50k
a$hhincome <- a$HHIncSpec
lessten_index <- a$Id[a$HHIncGen == 1]
morefifty_index <- a$Id[a$HHIncGen == 2]
a$hhincome[a$Id %in% lessten_index] <- 5   # less than 10k assign 5
a$hhincome[a$Id %in% morefifty_index] <- 6  # more than 50k assign 6

dfa <- d[, c("Id", "FAconf", "FAdichot")]
covariate <- merge(a, dfa, by.x = "Id", by.y = "Id", all.x = TRUE)

aim1id_common <- which(covariate$Id %in% aim1cov.ori$Family)
aim2id_common <- which(covariate$Id %in% aim2cov.ori$Family)

cov.part1 <- covariate[aim1id_common,]
cov.part2 <- covariate[aim2id_common,]

merged.cov.part1 <- merge(cov.part1, aim1cov.ori, by.x = "Id", by.y = "Family", all.x = TRUE)
merged.cov.part2 <- merge(cov.part2, aim2cov.ori, by.x = "Id", by.y = "Family", all.x = TRUE)

merged.cov1 <- merged.cov.part1[, c("Id", "fam_mem_id", "C_mage_d", "C_bmi", "race_eth_mom",
                                     "hhincome", "c_meduc", "C_smoke", "c_alcohol", "FAdichot")]
merged.cov2 <- merged.cov.part2[, c("Id", "fam_mem_id", "C_mage_d", "C_bmi", "race_eth_mom",
                                     "hhincome", "c_meduc", "C_smoke", "c_alcohol", "FAdichot")]

# extract the covariates of each unique family id  *check part A
famids1 <- unique(merged.cov1$Id)
covt1 <- c()
for (i in 1:length(famids1)) {
  part1 <- merged.cov1[merged.cov1$Id == famids1[i],]
  if (3 %in% part1$fam_mem_id) {
    fpart1 <- part1[part1$fam_mem_id == 3,]
  } else {
    fpart1 <- part1[1,]
  }
  covt1 <- rbind(covt1, fpart1)
}
dim(covt1)  # 1938 10

famids2 <- unique(merged.cov2$Id)
covt2 <- c()
for (i in 1:length(famids2)) {
  part2 <- merged.cov2[merged.cov2$Id == famids2[i],]
  if (3 %in% part2$fam_mem_id) {
    fpart2 <- part2[part2$fam_mem_id == 3,]
  } else {
    fpart2 <- part2[1,]
  }
  covt2 <- rbind(covt2, fpart2)
}
dim(covt2)  # 1264 10

#### recode variable
# note: race_eth_mom  1=White NH; 2=Black NH; 3=Hispanic; 4=Asian; 5=Native Amer/Alaska; 6=Other/2+ Races

covt1$C_bmi[covt1$C_bmi == 888 | covt1$C_bmi == 999] <- NA
covt1$racemom <- covt1$race_eth_mom
covt1$racemom[covt1$racemom == 3] <- 9
index_momrace1 <- which(covt1$racemom == 1 | covt1$racemom == 9)
covt1$racemom[-index_momrace1] <- 3
covt1$racemom[covt1$racemom == 9] <- 2
covt1$hhincome[covt1$hhincome == 97 | covt1$hhincome == 98] <- NA
covt1$c_meduc[covt1$c_meduc == 999] <- NA
covt1$C_smoke[covt1$C_smoke == 999] <- NA
covt1$c_alcohol[covt1$c_alcohol == 999] <- NA
covt1$FAdichot <- as.factor(covt1$FAdichot)
levels(covt1$FAdichot) <- c(1, 0)

covt2$C_bmi[covt2$C_bmi == 888 | covt2$C_bmi == 999] <- NA
covt2$racemom <- covt2$race_eth_mom
covt2$racemom[covt2$racemom == 3] <- 9
index_momrace2 <- which(covt2$racemom == 1 | covt2$racemom == 9)
covt2$racemom[-index_momrace2] <- 3
covt2$racemom[covt2$racemom == 9] <- 2
table(covt2$racemom, useNA = "ifany")
covt2$hhincome[covt2$hhincome == 97 | covt2$hhincome == 98] <- NA
covt2$c_alcohol[covt2$c_alcohol == 999] <- NA
covt2$FAdichot <- as.factor(covt2$FAdichot)
levels(covt2$FAdichot) <- c(1, 0)

covt1$C_smoke[covt1$C_smoke == 2] <- 0; covt1$C_smoke <- as.factor(covt1$C_smoke)
covt1$c_alcohol[covt1$c_alcohol == 2] <- 0; covt1$c_alcohol <- as.factor(covt1$c_alcohol)
covt1$hhincome <- as.factor(covt1$hhincome)
covt1$c_meduc <- as.factor(covt1$c_meduc)
covt1$racemom <- as.factor(covt1$racemom)
covt1$fam_mem_id <- as.factor(covt1$fam_mem_id)

covt2$C_smoke[covt2$C_smoke == 2] <- 0; covt2$C_smoke <- as.factor(covt2$C_smoke)
covt2$c_alcohol[covt2$c_alcohol == 2] <- 0; covt2$c_alcohol <- as.factor(covt2$c_alcohol)
covt2$hhincome <- as.factor(covt2$hhincome)
covt2$c_meduc <- as.factor(covt2$c_meduc)
covt2$racemom <- as.factor(covt2$racemom)
covt2$fam_mem_id <- as.factor(covt2$fam_mem_id)

covt1$race_2 <- ifelse(covt1$racemom == 2, 1, 0)
covt1$race_3 <- ifelse(covt1$racemom == 3, 1, 0)
covt1$hhincome_2 <- ifelse(covt1$hhincome == 2, 1, 0)
covt1$hhincome_3 <- ifelse(covt1$hhincome == 3, 1, 0)
covt1$hhincome_4 <- ifelse(covt1$hhincome == 4, 1, 0)
covt1$hhincome_5 <- ifelse(covt1$hhincome == 5, 1, 0)
covt1$hhincome_6 <- ifelse(covt1$hhincome == 6, 1, 0)
covt1$c_meduc_2 <- ifelse(covt1$c_meduc == 2, 1, 0)
covt1$c_meduc_3 <- ifelse(covt1$c_meduc == 3, 1, 0)
covt1$c_meduc_4 <- ifelse(covt1$c_meduc == 4, 1, 0)
covt1$c_meduc_5 <- ifelse(covt1$c_meduc == 5, 1, 0)

covt2$race_2 <- ifelse(covt2$racemom == 2, 1, 0)
covt2$race_3 <- ifelse(covt2$racemom == 3, 1, 0)
covt2$hhincome_2 <- ifelse(covt2$hhincome == 2, 1, 0)
covt2$hhincome_3 <- ifelse(covt2$hhincome == 3, 1, 0)
covt2$hhincome_4 <- ifelse(covt2$hhincome == 4, 1, 0)
covt2$hhincome_5 <- ifelse(covt2$hhincome == 5, 1, 0)
covt2$hhincome_6 <- ifelse(covt2$hhincome == 6, 1, 0)
covt2$c_meduc_2 <- ifelse(covt2$c_meduc == 2, 1, 0)
covt2$c_meduc_3 <- ifelse(covt2$c_meduc == 3, 1, 0)
covt2$c_meduc_4 <- ifelse(covt2$c_meduc == 4, 1, 0)
covt2$c_meduc_5 <- ifelse(covt2$c_meduc == 5, 1, 0)

# remove families with sex discrepancies, repeated pair, without covariates
sex_rmlist <- c(130220895, 150720108, 130510698, 180920108, 130510701, 130712268,
                150720057, 131011122, 130317334, 190810642, 130916662, 130320003)
related_pairs_rmlist <- c(190910440, 191120589, 180710139, 130317753, 150720108, 191020377)
no_covariates_rmlist <- c(100210400, 100410016, 100410117, 100810411, 100910021)
rmlist <- c(sex_rmlist, related_pairs_rmlist, no_covariates_rmlist)

covt1 <- covt1[!(covt1$Id %in% rmlist),]  # 1938 22
covt2 <- covt2[!(covt2$Id %in% rmlist),]  # 1247 22

#######################################################################################################
# discovery imputation
library(Matrix)
library(stats4)
library(mi)

imcovt1 <- covt1[, c("C_mage_d", "C_bmi", "race_2", "race_3",
                     paste("hhincome", 2:6, sep = "_"),
                     paste("c_meduc", 2:5, sep = "_"),
                     "C_smoke", "c_alcohol", "FAdichot")]
imcovt2 <- covt2[, c("C_mage_d", "C_bmi", "race_2", "race_3",
                     paste("hhincome", 2:6, sep = "_"),
                     paste("c_meduc", 2:5, sep = "_"),
                     "C_smoke", "c_alcohol", "FAdichot")]

imcovt1_mdf <- missing_data.frame(imcovt1)
show(imcovt1_mdf)

#set.seed(202107091)
imputations_discv <- mi(imcovt1_mdf, n.iter = 80, n.chain = 4, max.minutes = 20)
show(imputations_discv)
round(mipply(imputations_discv, mean, to.matrix = TRUE), 3)
Rhats(imputations_discv)

imputations_discv2 <- mi(imputations_discv, n.iter = 10)
show(imputations_discv2)
round(mipply(imputations_discv2, mean, to.matrix = TRUE), 3)
Rhats(imputations_discv2)

imputations_discv <- imputations_discv2
show(imputations_discv)

## bmi
bmi1_discv <- complete(imputations_discv)[[1]]$C_bmi
bmi2_discv <- complete(imputations_discv)[[2]]$C_bmi
bmi3_discv <- complete(imputations_discv)[[3]]$C_bmi
bmi4_discv <- complete(imputations_discv)[[4]]$C_bmi
bmi_df_discv <- cbind(bmi1_discv, bmi2_discv, bmi3_discv, bmi4_discv)
bmi_average_discv <- apply(bmi_df_discv, 1, mean)
imcovt1$C_bmi[is.na(imcovt1$C_bmi)] <- bmi_average_discv[is.na(imcovt1$C_bmi)]

## income
for (inc in 2:6) {
  var_name <- paste0("hhincome_", inc)
  dat <- NULL
  for (iter in 1:4) {
    each <- complete(imputations_discv)[[iter]][[var_name]]
    dat <- cbind(dat, each)
  }
  dat_mean <- apply(dat, 1, mean)
  imcovt1[[var_name]][is.na(imcovt1[[var_name]])] <- dat_mean[is.na(imcovt1[[var_name]])]
}

## educ
for (edu in 2:5) {
  var_name <- paste0("c_meduc_", edu)
  dat <- NULL
  for (iter in 1:4) {
    each <- complete(imputations_discv)[[iter]][[var_name]]
    dat <- cbind(dat, each)
  }
  dat_mean <- apply(dat, 1, mean)
  imcovt1[[var_name]][is.na(imcovt1[[var_name]])] <- dat_mean[is.na(imcovt1[[var_name]])]
}

## alcohol
alcohol1_discv <- complete(imputations_discv)[[1]]$c_alcohol
alcohol2_discv <- complete(imputations_discv)[[2]]$c_alcohol
alcohol3_discv <- complete(imputations_discv)[[3]]$c_alcohol
alcohol4_discv <- complete(imputations_discv)[[4]]$c_alcohol
alcohol_df_discv <- cbind(alcohol1_discv, alcohol2_discv, alcohol3_discv, alcohol4_discv)
alcohol_average_discv <- apply(alcohol_df_discv, 1, mean)
imcovt1$c_alcohol <- as.numeric(imcovt1$c_alcohol)
imcovt1$c_alcohol[is.na(imcovt1$c_alcohol)] <- alcohol_average_discv[is.na(imcovt1$c_alcohol)]

## smoke
smoke1_discv <- complete(imputations_discv)[[1]]$C_smoke
smoke2_discv <- complete(imputations_discv)[[2]]$C_smoke
smoke3_discv <- complete(imputations_discv)[[3]]$C_smoke
smoke4_discv <- complete(imputations_discv)[[4]]$C_smoke
smoke_df_discv <- cbind(smoke1_discv, smoke2_discv, smoke3_discv, smoke4_discv)
smoke_average_discv <- apply(smoke_df_discv, 1, mean)
imcovt1$C_smoke <- as.numeric(imcovt1$C_smoke)
imcovt1$C_smoke[is.na(imcovt1$C_smoke)] <- smoke_average_discv[is.na(imcovt1$C_smoke)]

#######################################################################################################
# replication imputation
imcovt2_mdf <- missing_data.frame(imcovt2)
show(imcovt2_mdf)

#set.seed(2021070902)
imputations_rep <- mi(imcovt2_mdf, n.iter = 80, n.chain = 4, max.minutes = 20)
show(imputations_rep)
round(mipply(imputations_rep, mean, to.matrix = TRUE), 3)
Rhats(imputations_rep)

## bmi
bmi1_rep <- complete(imputations_rep)[[1]]$C_bmi
bmi2_rep <- complete(imputations_rep)[[2]]$C_bmi
bmi3_rep <- complete(imputations_rep)[[3]]$C_bmi
bmi4_rep <- complete(imputations_rep)[[4]]$C_bmi
bmi_df_rep <- cbind(bmi1_rep, bmi2_rep, bmi3_rep, bmi4_rep)
bmi_average_rep <- apply(bmi_df_rep, 1, mean)
imcovt2$C_bmi[is.na(imcovt2$C_bmi)] <- bmi_average_rep[is.na(imcovt2$C_bmi)]

## income
for (inc in 2:6) {
  var_name <- paste0("hhincome_", inc)
  dat_rep <- NULL
  for (iter in 1:4) {
    each_rep <- complete(imputations_rep)[[iter]][[var_name]]
    dat_rep <- cbind(dat_rep, each_rep)
  }
  dat_mean_rep <- apply(dat_rep, 1, mean)
  imcovt2[[var_name]][is.na(imcovt2[[var_name]])] <- dat_mean_rep[is.na(imcovt2[[var_name]])]
}

## alcohol
alcohol1_rep <- complete(imputations_rep)[[1]]$c_alcohol
alcohol2_rep <- complete(imputations_rep)[[2]]$c_alcohol
alcohol3_rep <- complete(imputations_rep)[[3]]$c_alcohol
alcohol4_rep <- complete(imputations_rep)[[4]]$c_alcohol
alcohol_df_rep <- cbind(alcohol1_rep, alcohol2_rep, alcohol3_rep, alcohol4_rep)
alcohol_average_rep <- apply(alcohol_df_rep, 1, mean)
imcovt2$c_alcohol <- as.numeric(imcovt2$c_alcohol)
imcovt2$c_alcohol[is.na(imcovt2$c_alcohol)] <- alcohol_average_rep[is.na(imcovt2$c_alcohol)]

imcovt1 <- cbind(covt1[, c("Id", "fam_mem_id")], imcovt1)
imcovt2 <- cbind(covt2[, c("Id", "fam_mem_id")], imcovt2)

save(imcovt1, imcovt2, imputations_discv, imputations_rep,
     file = "./all_family_cov_imputed.RData")

#######################################################################################################
##### check
# A: if among family the covariates values are the same
test_rowsame <- function(x1) {
  x <- x1[, -c(1, 2)]
  if (nrow(x) == 1) {
    return(TRUE)
  } else if (nrow(x) == 2) {
    r1 <- all(x[1,] == x[2,], na.rm = T)
    return(r1)
  } else {
    r2 <- all(x[1,] == x[2,], na.rm = T)
    r3 <- all(x[2,] == x[3,], na.rm = T)
    r4 <- all(x[1,] == x[3,], na.rm = T)
    r5 <- r2 & r3 & r4
    return(r5)
  }
}

f <- by(merged.cov.part1.nec, merged.cov.part1.nec$Id, test_rowsame)
f <- by(merged.cov.part2.nec, merged.cov.part2.nec$Id, test_rowsame)
head(f)
all(f)
