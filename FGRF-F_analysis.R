rm(list = ls())
set.seed(01202024)
setwd("/N/project/Joint_gene_gene_effect/FGRF_app/FGRF_F")

library(BEDMatrix)
library(Matrix)
library(SPAtest)
library(quadprog)
source("FGRF_Apr8-2-fisher.R")
source("functions_fisher.R")
load("Y_family.RData")

#remove families with singleton baby
load("singleton_baby_family.RData")
discv_sglbaby_index <- which(family_discv$V1 %in% discv_single_baby$family_id)
rep_sglbaby_index <- which(family_rep$V1 %in% rep_single_baby$family_id)

family_discv <- family_discv[-discv_sglbaby_index,]; Y_discv <- Y_discv[-discv_sglbaby_index]
family_rep <- family_rep[-rep_sglbaby_index,]; Y_rep <- Y_rep[-rep_sglbaby_index]


refGene <- read.table("/N/project/Joint_gene_gene_effect/FGRF_app/Data/phase_geno/extract_region/refGene.merged.rm.bed")

null_discv <- null.FGRF(Y_discv, family_discv, out_type = "D")
null_rep <- null.FGRF(Y_rep, family_rep, out_type = "D")

discv_fam_id_member <- paste(family_discv$V1,"_",family_discv$V2,sep = "")
rep_fam_id_member <- family_rep$V2

for (i in 1:nrow(refGene)){
  print(i)
  chr <- substr(refGene$V1[i], 4,5)
  start <- refGene$V2[i]
  end <- refGene$V3[i]
  
  path1 <- paste("/N/project/Joint_gene_gene_effect/FGRF_app/Data/phase_geno/extract_region/discv_phase_region/", chr, "_", start, ".bed", sep = "")
  path2 <- paste("/N/project/Joint_gene_gene_effect/FGRF_app/Data/phase_geno/extract_region/rep_phase_region/", chr, "_", start, ".bed", sep = "")
  
  if(file.exists(path1) != file.exists(path2)){
    message("Only one region file exists!")
    next
  }
  
  if(file.exists(path1)){
    tryCatch({
      
      FGRF_app(chr, start, end, null_discv, null_rep, discv_fam_id_member, rep_fam_id_member)
      
    }, error = function(e) print(e))
  } else {
    next
  }
  gc()
  
}