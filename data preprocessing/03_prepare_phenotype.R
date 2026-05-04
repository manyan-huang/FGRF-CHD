rm(list = ls())
setwd("/Users/huanshan/Documents/Projects/FGRF_app/Data/study_population/pre_YfamX/pre_Y_fam/")

# read in data
discv_fam <- read.table("/Users/huanshan/Documents/Projects/FGRF_app/Data/study_population/discv_popul_fam",
                        stringsAsFactors = F)
rep_fam <- read.table("/Users/huanshan/Documents/Projects/FGRF_app/Data/study_population/rep_popul_fam",
                      stringsAsFactors = F)

aim1cov.ori <- readxl::read_xlsx("/Users/huanshan/Documents/Projects/Ming/CHD_covariates/RockyAim1_CovarV10Pull_N4071.xlsx")
aim1cov.ori <- as.data.frame(aim1cov.ori)

aim2cov.ori <- readxl::read_xlsx("/Users/huanshan/Documents/Projects/Ming/CHD_covariates/RockyAim2_CovarV10Pull_N2696.xlsx")
aim2cov.ori <- as.data.frame(aim2cov.ori)

mdphe_c <- readxl::read_xlsx("/Users/huanshan/Documents/Projects/FGRF_app/Data/parental_CHD/extracted_data3.xlsx")
mdphe_c <- as.data.frame(mdphe_c)
mdphe <- mdphe_c[, c("Id", "C_cc", "M_CHD", "F_CHD")]

## discovery phase fam arrangement, just V6 phe
# plink Phenotype value ('1' = control, '2' = case, '-9'/'0'/nonnumeric = missing data if case/control)
table(discv_fam$V6, useNA = "ifany")
discv_fam$V6 <- discv_fam$V6 - 1
discv_fam$V6[discv_fam$V6 == -10] <- 0

discv_fam <- merge(discv_fam, mdphe, by.x = "V1", by.y = "Id", all.x = T)
discv_fam$fam_memid <- sapply(discv_fam$V2, function(x) strsplit(as.character(x), split = "-")[[1]][3])

# check phenotype of all dad and mom are 0, see check B
# check all baby with V6=1 is "Case" in C_cc, see check C
discv_fam$V3 <- ifelse(discv_fam$V3 %in% discv_fam$V2, discv_fam$V3, 0)
discv_fam$V4 <- ifelse(discv_fam$V4 %in% discv_fam$V2, discv_fam$V4, 0)

discv_fam$V6[discv_fam$fam_memid == 1 & discv_fam$M_CHD == 1] <- 1
discv_fam$V6[discv_fam$fam_memid == 2 & discv_fam$F_CHD == 1] <- 1

family_discv <- discv_fam[, 1:4]
Y_discv <- discv_fam$V6

## rep phase fam arrangement
# V6 phenotype
rep_fam$V6[rep_fam$V2 == 1 | rep_fam$V2 == 2] <- 1  # mom dad code as control first
rep_fam$V6 <- rep_fam$V6 - 1
table(rep_fam$V6, useNA = "ifany")
# 1264 unique families

rep_fam <- merge(rep_fam, mdphe, by.x = "V1", by.y = "Id", all.x = T)  # check all baby with "1" are cases in "C_cc", see check C'
rep_fam$V6[rep_fam$V2 == 1 & rep_fam$M_CHD == 1] <- 1
rep_fam$V6[rep_fam$V2 == 2 & rep_fam$F_CHD == 1] <- 1

# id
rep_fam$V2 <- paste(rep_fam$V1, "_", rep_fam$V2, sep = "")  # rep_fam$V2 is either 1/2/3, no NA
rep_fam$V3[rep_fam$V3 != 0] <- paste(rep_fam$V1[rep_fam$V3 != 0], "_", rep_fam$V3[rep_fam$V3 != 0], sep = "")
rep_fam$V4[rep_fam$V4 != 0] <- paste(rep_fam$V1[rep_fam$V4 != 0], "_", rep_fam$V4[rep_fam$V4 != 0], sep = "")

rep_fam$V3 <- ifelse(rep_fam$V3 %in% rep_fam$V2, rep_fam$V3, 0)
rep_fam$V4 <- ifelse(rep_fam$V4 %in% rep_fam$V2, rep_fam$V4, 0)

family_rep <- rep_fam[, 1:4]
Y_rep <- rep_fam$V6

family_discv$V1 <- as.character(family_discv$V1)
family_rep$V1 <- as.character(family_rep$V1)

save(family_discv, Y_discv, family_rep, Y_rep, file = "./Y_family.RData")

## check
# A
with_phe_or_not <- function(x) {
  t <- ifelse(sum(x$V6 %in% c(1, 2)) == 0, FALSE, TRUE)
  return(t)
}
d <- by(discv_fam, discv_fam$V1, with_phe_or_not)
dd <- d[d == F]
h <- discv_fam[discv_fam$V1 %in% names(dd),]
hh <- sapply(h$V2, function(x) strsplit(as.character(x), split = "-")[[1]][3])
sum(hh == 3)  # no any baby info in these families

# B
pre_mdphe <- discv_fam$V6[(discv_fam$fam_memid == 1 | discv_fam$fam_memid == 2)]
sum(pre_mdphe)  # all dad and mom has phenotype of 0

# C
f <- discv_fam$C_cc[discv_fam$V6 == 1]
all(f == "Case", na.rm = T)

# C'
z <- rep_fam$C_cc[rep_fam$V6 == 1]
all(z == "Case", na.rm = T)
