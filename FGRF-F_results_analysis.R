rm(list = ls())
setwd("/Users/huanshan/Documents/Projects/FGRF_app/FGRF_F/results_analysis")

######## functions ############
library(survcomp) # combine.test
library(devtools) # qq plots
source_url("https://github.com/cran/GenABEL/blob/master/R/estlambda.R?raw=TRUE")
library(qqman) # manhattan plots

rm_na_combine_test <- function(x){
  if (sum(is.na(x)) == 2){
    return(NA)
  } else if(sum(is.na(x)) == 1){
    return(sum(x, na.rm = T))
  }else{
    ctr <- combine.test(x, method = "fisher")
    return(ctr)
  }
}

put.fig.letter <- function(label, location="topleft", x=NULL, y=NULL, 
                           offset=c(0, 0), ...) {
  if(length(label) > 1) {
    warning("length(label) > 1, using label[1]")
  }
  if(is.null(x) | is.null(y)) {
    coords <- switch(location,
                     topleft = c(0.015,0.98),
                     topcenter = c(0.5525,0.98),
                     topright = c(0.985, 0.98),
                     bottomleft = c(0.015, 0.02), 
                     bottomcenter = c(0.5525, 0.02), 
                     bottomright = c(0.985, 0.02),
                     c(0.015, 0.98) )
  } else {
    coords <- c(x,y)
  }
  this.x <- grconvertX(coords[1] + offset[1], from="nfc", to="user")
  this.y <- grconvertY(coords[2] + offset[2], from="nfc", to="user")
  text(labels=label[1], x=this.x, y=this.y, xpd=T, ...)
}


######## Data ##############
FGRF_result <- read.table("/Users/huanshan/Documents/Projects/FGRF_app/FGRF_F/FGRF_F_app_results")
FGRF_result <- FGRF_result[,-1]
colnames(FGRF_result) <- c("region", "chr", "start", "end", 
                           "discv_mixed_bet",    "discv_mixed_with",    "discv_mixed_fishero", 
                           "discv_common_bet",   "discv_common_with",   "discv_common_fishero", 
                           "discv_rare_bet",     "discv_rare_with",     "discv_rare_fishero",
                           "rep_mixed_bet",      "rep_mixed_with",      "rep_mixed_fishero",
                           "rep_common_bet",     "rep_common_with",     "rep_common_fishero",
                           "rep_rare_bet",       "rep_rare_with",       "rep_rare_fishero", 
                           "mixed_num","common_num", "rare_num")



FGRF_result <- FGRF_result[!is.na(FGRF_result$mixed_num),] # remove regions with less than 2 SNPs (i.e. 1 SNP)
all(FGRF_result$mixed_num == FGRF_result$rare_num + FGRF_result$common_num, na.rm = T)
summary(FGRF_result)

FGRF_result$mixed_fisher_fishero <- apply(FGRF_result[, c("discv_mixed_fishero", "rep_mixed_fishero")], 1, rm_na_combine_test)
FGRF_result$common_fisher_fishero <- apply(FGRF_result[, c("discv_common_fishero", "rep_common_fishero")], 1, rm_na_combine_test)
FGRF_result$rare_fisher_fishero <- apply(FGRF_result[, c("discv_rare_fishero", "rep_rare_fishero")], 1, rm_na_combine_test)

FGRF_result$mixed_fisher_with <- apply(FGRF_result[, c("discv_mixed_with", "rep_mixed_with")], 1, rm_na_combine_test)
FGRF_result$common_fisher_with <- apply(FGRF_result[, c("discv_common_with", "rep_common_with")], 1, rm_na_combine_test)
FGRF_result$rare_fisher_with <- apply(FGRF_result[, c("discv_rare_with", "rep_rare_with")], 1, rm_na_combine_test)

######################################################################
########## estimate lambda and qq plots for FGRF-F fisher #############
######################################################################      

tiff(filename = "FGRF_F_qqplots.tiff", width = 180, height = 150, units = "mm",
     compression = "lzw", res = 300)
par(mfrow=c(3,3), mai = c(0.55, 0.7, 0.2, 0.3))

estlambda(FGRF_result$discv_mixed_fishero, plot = T); text(4,44, expression(lambda == "1.036")); put.fig.letter("A")
estlambda(FGRF_result$rep_mixed_fishero, plot = T); text(4,14, expression(lambda == "1.017")); put.fig.letter("B")
estlambda(FGRF_result$mixed_fisher_fishero, plot = T); text(4,53, expression(lambda == "1.065")); put.fig.letter("C")

estlambda(FGRF_result$discv_common_fishero, plot = T); text(4,14, expression(lambda == "0.994")); put.fig.letter("D")
estlambda(FGRF_result$rep_common_fishero, plot = T); text(4,15, expression(lambda == "1.068")); put.fig.letter("E")
estlambda(FGRF_result$common_fisher_fishero, plot = T); text(4,15, expression(lambda == "1.055")); put.fig.letter("F")

estlambda(FGRF_result$discv_rare_fishero, plot = T); text(4,24, expression(lambda == "1.022")); put.fig.letter("G")
estlambda(FGRF_result$rep_rare_fishero, plot = T); text(4,14, expression(lambda == "0.985")); put.fig.letter("H")
estlambda(FGRF_result$rare_fisher_fishero, plot = T); text(4,25, expression(lambda == "1.025")); put.fig.letter("I")

dev.off()


######################################################################
####### Manhattan plots for FGRF-F fisher ###############
######################################################################      

0.05/sum(!is.na(FGRF_result$discv_mixed_fishero))
0.05/sum(!is.na(FGRF_result$rep_mixed_fishero))
0.05/sum(!is.na(FGRF_result$mixed_fisher_fishero))

0.05/sum(!is.na(FGRF_result$discv_common_fishero))
0.05/sum(!is.na(FGRF_result$rep_common_fishero))
0.05/sum(!is.na(FGRF_result$common_fisher_fishero))

0.05/sum(!is.na(FGRF_result$rep_rare_fishero))
0.05/sum(!is.na(FGRF_result$discv_rare_fishero))
0.05/sum(!is.na(FGRF_result$rare_fisher_fishero))

mixed_siglevel <- 0.05/sum(!is.na(FGRF_result$mixed_fisher_fishero))
common_siglevel <- 0.05/sum(!is.na(FGRF_result$common_fisher_fishero))
rare_siglevel <- 0.05/sum(!is.na(FGRF_result$rare_fisher_fishero))

# apply(FGRF_result[5:10], 2, function(x) min(x, na.rm = TRUE)) --> determine y axis range

tiff(filename = "FGRF_F_manhattan.tiff", width = 180, height = 150, units = "mm",
     compression = "lzw", res = 300)
par(mfrow=c(3,3), mai = c(0.55, 0.7, 0.2, 0.3))

manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "discv_mixed_fishero", ylim=c(0,16), suggestiveline = F, genomewideline = -log10(mixed_siglevel), yaxt="n"); put.fig.letter("A")
axis(2, at=seq(0, 16, by=4))
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "rep_mixed_fishero", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(mixed_siglevel)); put.fig.letter("B")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "mixed_fisher_fishero", ylim=c(0,16), suggestiveline = F, genomewideline = -log10(mixed_siglevel), yaxt="n"); put.fig.letter("C")
axis(2, at=seq(0, 16, by=4))

manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "discv_common_fishero", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(common_siglevel)); put.fig.letter("D")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "rep_common_fishero", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(common_siglevel)); put.fig.letter("E")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "common_fisher_fishero", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(common_siglevel)); put.fig.letter("F")

manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "discv_rare_fishero", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(rare_siglevel)); put.fig.letter("G")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "rep_rare_fishero", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(rare_siglevel)); put.fig.letter("H")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "rare_fisher_fishero", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(rare_siglevel)); put.fig.letter("I")
dev.off()

      ## set ylim code 
      summary(-log10(FGRF_result$discv_mixed_fishero)) #14
      summary(-log10(FGRF_result$rep_mixed_fishero))#5
      summary(-log10(FGRF_result$mixed_fisher_fishero)) #16

      summary(-log10(FGRF_result$discv_common_fishero)) #5
      summary(-log10(FGRF_result$rep_common_fishero)) #6
      summary(-log10(FGRF_result$common_fisher_fishero)) #6

      summary(-log10(FGRF_result$discv_rare_fishero)) #8
      summary(-log10(FGRF_result$rep_rare_fishero)) #5
      summary(-log10(FGRF_result$rare_fisher_fishero)) #8


######################################################################
########## estimate lambda and qq plots for FGRF-F within-family p-values #############
######################################################################      

tiff(filename = "FGRF_F_within_qqplots.tiff", width = 180, height = 150, units = "mm",
     compression = "lzw", res = 300)
par(mfrow=c(3,3), mai = c(0.55, 0.7, 0.2, 0.3))

estlambda(FGRF_result$discv_mixed_with, plot = T); text(3.9,7.3, expression(lambda == "0.929")); put.fig.letter("A")
estlambda(FGRF_result$rep_mixed_with, plot = T); text(4,13.3, expression(lambda == "0.974")); put.fig.letter("B")
estlambda(FGRF_result$mixed_fisher_with, plot = T); text(4,11.7, expression(lambda == "0.970")); put.fig.letter("C")

estlambda(FGRF_result$discv_common_with, plot = T); text(4,13, expression(lambda == "0.925")); put.fig.letter("D")
estlambda(FGRF_result$rep_common_with, plot = T); text(4,12, expression(lambda == "1.109")); put.fig.letter("E")
estlambda(FGRF_result$common_fisher_with, plot = T); text(4,12, expression(lambda == "1.036")); put.fig.letter("F")

estlambda(FGRF_result$discv_rare_with, plot = T); text(4,10.2, expression(lambda == "0.937")); put.fig.letter("G")
estlambda(FGRF_result$rep_rare_with, plot = T); text(4,12, expression(lambda == "0.922")); put.fig.letter("H")
estlambda(FGRF_result$rare_fisher_with, plot = T); text(4,9.5, expression(lambda == "0.936")); put.fig.letter("I")

dev.off()
    

######################################################################
####### Manhattan plots for FGRF-F within-family p-values ###############
######################################################################      

0.05/sum(!is.na(FGRF_result$discv_mixed_with))
0.05/sum(!is.na(FGRF_result$rep_mixed_with))
0.05/sum(!is.na(FGRF_result$mixed_fisher_with))

0.05/sum(!is.na(FGRF_result$discv_common_with))
0.05/sum(!is.na(FGRF_result$rep_common_with))
0.05/sum(!is.na(FGRF_result$common_fisher_with))

0.05/sum(!is.na(FGRF_result$discv_rare_with))
0.05/sum(!is.na(FGRF_result$rep_rare_with))
0.05/sum(!is.na(FGRF_result$rare_fisher_with))


mixed_siglevel <- 0.05/sum(!is.na(FGRF_result$mixed_fisher_with))
common_siglevel <- 0.05/sum(!is.na(FGRF_result$common_fisher_with))
rare_siglevel <- 0.05/sum(!is.na(FGRF_result$rare_fisher_with))

# apply(FGRF_result[5:10], 2, function(x) min(x, na.rm = TRUE)) --> determine y axis range

tiff(filename = "FGRF_F_within_manhattan.tiff", width = 180, height = 150, units = "mm",
     compression = "lzw", res = 300)
par(mfrow=c(3,3), mai = c(0.55, 0.7, 0.2, 0.3))

manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "discv_mixed_with", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(mixed_siglevel)); put.fig.letter("A")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "rep_mixed_with", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(mixed_siglevel)); put.fig.letter("B")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "mixed_fisher_with", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(mixed_siglevel)); put.fig.letter("C")

manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "discv_common_with", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(common_siglevel)); put.fig.letter("D")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "rep_common_with", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(common_siglevel)); put.fig.letter("E")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "common_fisher_with", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(common_siglevel)); put.fig.letter("F")

manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "discv_rare_with", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(rare_siglevel)); put.fig.letter("G")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "rep_rare_with", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(rare_siglevel)); put.fig.letter("H")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "rare_fisher_with", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(rare_siglevel)); put.fig.letter("I")
dev.off()

    ## set ylim code
      summary(-log10(FGRF_result$discv_mixed_with)) #3
      summary(-log10(FGRF_result$rep_mixed_with))#5
      summary(-log10(FGRF_result$mixed_fisher_with)) #4

      summary(-log10(FGRF_result$discv_common_with)) #5
      summary(-log10(FGRF_result$rep_common_with)) #4
      summary(-log10(FGRF_result$common_fisher_with)) #4

      summary(-log10(FGRF_result$discv_rare_with)) #4
      summary(-log10(FGRF_result$rep_rare_with)) #4
      summary(-log10(FGRF_result$rare_fisher_with)) #4
      

      
######################################################################      
######### rearrange gene names in refGene ############################
######################################################################      

# get gene names
refGene <- read.table("/Users/huanshan/Documents/Projects/FGRF_app/Data/study_population/phase_geno/extract_region/refGene.merged.rm.bed")

#refGene[(duplicated(refGene$V2) | duplicated(refGene$V2, fromLast = T)),]
#FGRF_result[duplicated(FGRF_result$start) | duplicated(FGRF_result$start, fromLast = T),]

get_gene_name <- function(x){
  chr <- as.character(paste("chr", x[1], sep = ""))
  gene_rowindex <- which(as.character(refGene$V1) == chr & refGene$V2 == as.numeric(x[2]) & refGene$V3 == as.numeric(x[3]))
  gene_info <- refGene[gene_rowindex, ]
  return(gene_info)
}

geneList=do.call(rbind,(apply(FGRF_result[,2:4], 1, get_gene_name)))
#geneList[(duplicated(geneList$V2) | duplicated(geneList$V2, fromLast = T)),]; which(geneList$V2 == 213790980); which(geneList$V2 == 32772592)
geneList <- geneList[-c(13957, 13958, 20935, 20936), ]

#all(FGRF_result$start == geneList$V2)
#all(FGRF_result$end == geneList$V3)
#all(paste("chr",FGRF_result$chr, sep = "") == geneList$V1)

#rearrange gene names layout
geneList1 <- lapply(lapply(strsplit(geneList$V5, split = ","), function(x) strsplit(x,split = "&")), function(y) lapply(y, function(z) z[2]))
geneList2 <- lapply(geneList1, unlist)
geneList3 <- lapply(geneList2, function(x) names(sort(table(x), decreasing = T)[1]))
geneList4 <- unlist(geneList3)

############## ATTENTATION!! ################################################################
############## extrat gene info for regions with p<0.05###############################
# run right after step: geneList2 <- lapply(geneList1, unlist)
geneList3 <- lapply(geneList2, function(x) unlist(names(sort(table(x), decreasing = T))))
genes_mixed_fisher_05 <- unlist(geneList3[which(FGRF_result$mixed_fisher_fishero < 0.05)]) #1319 regions -> 1435 genes
genes_common_fisher_05 <- unlist(geneList3[which(FGRF_result$common_fisher_fishero < 0.05)]) #1269 regions -> 1417 genes
genes_rare_fisher_05 <- unlist(geneList3[which(FGRF_result$rare_fisher_fishero < 0.05)]) #1207 regions -> 1324 genes

#genes_mixed_fisher_05 <- c("gene_symbol",genes_mixed_fisher_05)
#genes_common_fisher_05 <- c("gene_symbol",genes_common_fisher_05)
#genes_rare_fisher_05 <- c("gene_symbol",genes_rare_fisher_05)

write.table(genes_mixed_fisher_05, "./results_prioritize/genes_mixed_fisher_05", col.names = F,  row.names = F, quote = F)
write.table(genes_common_fisher_05, "./results_prioritize/genes_common_fisher_05", col.names = F, row.names = F, quote = F)
write.table(genes_rare_fisher_05, "./results_prioritize/genes_rare_fisher_05", col.names = F, row.names = F, quote = F)
##################################################################################################

#combine FGRF results and corresponding gene together
FGRF_result_gene <- cbind(FGRF_result, gene = geneList4)

# mixed fisher data for gsea
gsea_dat_mixedfisher <- FGRF_result_gene[, c("gene", "mixed_fisher_fishero")]
gsea_dat_mixedfisher <- gsea_dat_mixedfisher[!is.na(gsea_dat_mixedfisher$mixed_fisher_fishero),]
gsea_dat_mixedfisher$mixed_fisher_fishero <- -log(gsea_dat_mixedfisher$mixed_fisher_fishero, base = 10)
write.table(gsea_dat_mixedfisher, "/Users/huanshan/Documents/Projects/FGRF_app/FGRF_F/results_analysis/results_prioritize/gsea_mixed_fisher.rnk", 
            sep = "\t", row.names = F, col.names = F, quote = F)

# common fisher data for gsea
gsea_dat_commonfisher <- FGRF_result_gene[, c("gene", "common_fisher_fishero")]
gsea_dat_commonfisher <- gsea_dat_commonfisher[!is.na(gsea_dat_commonfisher$common_fisher_fishero),]
gsea_dat_commonfisher$common_fisher_fishero <- -log(gsea_dat_commonfisher$common_fisher_fishero, base = 10)
write.table(gsea_dat_commonfisher, "/Users/huanshan/Documents/Projects/FGRF_app/FGRF_F/results_analysis/results_prioritize/gsea_common_fisher.rnk", 
            sep = "\t", row.names = F, col.names = F, quote = F)

# rare fisher data for gsea
gsea_dat_rarefisher <- FGRF_result_gene[, c("gene", "rare_fisher_fishero")]
gsea_dat_rarefisher <- gsea_dat_rarefisher[!is.na(gsea_dat_rarefisher$rare_fisher_fishero),]
gsea_dat_rarefisher$rare_fisher_fishero <- -log(gsea_dat_rarefisher$rare_fisher_fishero, base = 10)
write.table(gsea_dat_rarefisher, "/Users/huanshan/Documents/Projects/FGRF_app/FGRF_F/results_analysis/results_prioritize/gsea_rare_fisher.rnk", 
            sep = "\t", row.names = F, col.names = F, quote = F)



######################################################################
###### extract top regions with small p-values of FGRF-F fisher#######
######################################################################
get_all_genes_inregion <- function(name, df=FGRF_result_gene){
  pvec <- get(name, df)
  subdat <- df[which(pvec <  0.05/sum(!is.na(pvec))), ]
  gene_rowindex <- which(as.character(refGene$V1) == paste("chr",subdat$chr, sep = "") & refGene$V2 == as.numeric(subdat$start))
  subrefgene <- refGene[gene_rowindex,]
  return(subrefgene)
}


get_all_genes_inregion_10_5 <- function(name, df=FGRF_result_gene){
  pvec <- get(name, df)
  subdat <- df[which(pvec <  1e-05), ]
  gene_rowindex <- which(as.character(refGene$V1) == paste("chr",subdat$chr, sep = "") & refGene$V2 == as.numeric(subdat$start))
  subrefgene <- refGene[gene_rowindex,]
  return(subrefgene)
}


sum(FGRF_result_gene$discv_mixed_fishero <  0.05/sum(!is.na(FGRF_result_gene$discv_mixed_fishero)), na.rm = T) #1
sum(FGRF_result_gene$discv_common_fishero <  0.05/sum(!is.na(FGRF_result_gene$discv_common_fishero)), na.rm = T) #0
sum(FGRF_result_gene$discv_rare_fishero <  0.05/sum(!is.na(FGRF_result_gene$discv_rare_fishero)), na.rm = T) #1

sum(FGRF_result_gene$rep_mixed_fishero <  0.05/sum(!is.na(FGRF_result_gene$rep_mixed_fishero)), na.rm = T) #0
sum(FGRF_result_gene$rep_common_fishero <  0.05/sum(!is.na(FGRF_result_gene$rep_common_fishero)), na.rm = T) #0
sum(FGRF_result_gene$rep_rare_fishero <  0.05/sum(!is.na(FGRF_result_gene$rep_rare_fishero)), na.rm = T) #0

sum(FGRF_result_gene$mixed_fisher_fishero <  0.05/sum(!is.na(FGRF_result_gene$mixed_fisher_fishero)), na.rm = T) #1
sum(FGRF_result_gene$common_fisher_fishero <  0.05/sum(!is.na(FGRF_result_gene$common_fisher_fishero)), na.rm = T) #0
sum(FGRF_result_gene$rare_fisher_fishero <  0.05/sum(!is.na(FGRF_result_gene$rare_fisher_fishero)), na.rm = T) #1

get_all_genes_inregion("discv_mixed_fishero")
get_all_genes_inregion("discv_rare_fishero")
get_all_genes_inregion("mixed_fisher_fishero")
get_all_genes_inregion("rare_fisher_fishero")


sum(FGRF_result_gene$discv_mixed_fishero <  1e-05, na.rm = T) #2
sum(FGRF_result_gene$discv_common_fishero <  1e-05, na.rm = T) #0
sum(FGRF_result_gene$discv_rare_fishero <  1e-05, na.rm = T) #1

sum(FGRF_result_gene$rep_mixed_fishero <  1e-05, na.rm = T) #0
sum(FGRF_result_gene$rep_common_fishero <  1e-05, na.rm = T) #1
sum(FGRF_result_gene$rep_rare_fishero <  1e-05, na.rm = T) #0

sum(FGRF_result_gene$mixed_fisher_fishero <  1e-05, na.rm = T) #1
sum(FGRF_result_gene$common_fisher_fishero <  1e-05, na.rm = T) #1
sum(FGRF_result_gene$rare_fisher_fishero <  1e-05, na.rm = T) #1


get_all_genes_inregion_10_5("discv_mixed_fishero")
get_all_genes_inregion_10_5("discv_rare_fishero")
get_all_genes_inregion_10_5("rep_common_fishero")
get_all_genes_inregion_10_5("mixed_fisher_fishero")
get_all_genes_inregion_10_5("common_fisher_fishero")
get_all_genes_inregion_10_5("rare_fisher_fishero")

#### table creation

f1 <- FGRF_result[which(FGRF_result$discv_mixed_fishero <  0.05/sum(!is.na(FGRF_result$discv_mixed_fishero))),]
f2 <- FGRF_result[which(FGRF_result$discv_common_fishero <  0.05/sum(!is.na(FGRF_result$discv_common_fishero))),]
f3 <- FGRF_result[which(FGRF_result$discv_rare_fishero <  0.05/sum(!is.na(FGRF_result$discv_rare_fishero))),]
f4 <- FGRF_result[which(FGRF_result$rep_mixed_fishero <  0.05/sum(!is.na(FGRF_result$rep_mixed_fishero))),]
f5 <- FGRF_result[which(FGRF_result$rep_common_fishero <  0.05/sum(!is.na(FGRF_result$rep_common_fishero))),]
f6 <- FGRF_result[which(FGRF_result$rep_rare_fishero <  0.05/sum(!is.na(FGRF_result$rep_rare_fishero))),]
f7 <- FGRF_result[which(FGRF_result$mixed_fisher_fishero <  0.05/sum(!is.na(FGRF_result$mixed_fisher_fishero))),]
f8 <- FGRF_result[which(FGRF_result$common_fisher_fishero <  0.05/sum(!is.na(FGRF_result$common_fisher_fishero))),]
f9 <- FGRF_result[which(FGRF_result$rare_fisher_fishero <  0.05/sum(!is.na(FGRF_result$rare_fisher_fishero))),]

ff1 <- FGRF_result[which(FGRF_result$discv_mixed_fishero <  1e-05),]
ff2 <- FGRF_result[which(FGRF_result$discv_common_fishero <  1e-05),]
ff3 <- FGRF_result[which(FGRF_result$discv_rare_fishero <  1e-05),]
ff4 <- FGRF_result[which(FGRF_result$rep_mixed_fishero <  1e-05),]
ff5 <- FGRF_result[which(FGRF_result$rep_common_fishero <  1e-05),]
ff6 <- FGRF_result[which(FGRF_result$rep_rare_fishero <  1e-05),]
ff7 <- FGRF_result[which(FGRF_result$mixed_fisher_fishero <  1e-05),]
ff8 <- FGRF_result[which(FGRF_result$common_fisher_fishero <  1e-05),]
ff9 <- FGRF_result[which(FGRF_result$rare_fisher_fishero <  1e-05),]

sig_gene <- do.call(rbind, list(f1, f2, f3, f4, f5, f6, f7, f8, f9))
nom_gene <- do.call(rbind, list(ff1, ff2, ff3, ff4, ff5, ff6, ff7, ff8, ff9))

write.csv(sig_gene, file="significant_gene_fisher_p.csv")
write.csv(nom_gene, file="nominal_significant_gene_fisher_p.csv")

######################################################################
###### extract top regions with small p-values of FGRF-F within#######
######################################################################
get_all_genes_inregion <- function(name, df=FGRF_result_gene){
  pvec <- get(name, df)
  subdat <- df[which(pvec <  0.05/sum(!is.na(pvec))), ]
  gene_rowindex <- which(as.character(refGene$V1) == paste("chr",subdat$chr, sep = "") & refGene$V2 == as.numeric(subdat$start))
  subrefgene <- refGene[gene_rowindex,]
  return(subrefgene)
}


get_all_genes_inregion_10_5 <- function(name, df=FGRF_result_gene){
  pvec <- get(name, df)
  subdat <- df[which(pvec <  1e-05), ]
  gene_rowindex <- which(as.character(refGene$V1) == paste("chr",subdat$chr, sep = "") & refGene$V2 == as.numeric(subdat$start))
  subrefgene <- refGene[gene_rowindex,]
  return(subrefgene)
}


sum(FGRF_result_gene$discv_mixed_with <  0.05/sum(!is.na(FGRF_result_gene$discv_mixed_with)), na.rm = T) #0
sum(FGRF_result_gene$discv_common_with <  0.05/sum(!is.na(FGRF_result_gene$discv_common_with)), na.rm = T) #0
sum(FGRF_result_gene$discv_rare_with <  0.05/sum(!is.na(FGRF_result_gene$discv_rare_with)), na.rm = T) #0

sum(FGRF_result_gene$rep_mixed_with <  0.05/sum(!is.na(FGRF_result_gene$rep_mixed_with)), na.rm = T) #0
sum(FGRF_result_gene$rep_common_with <  0.05/sum(!is.na(FGRF_result_gene$rep_common_with)), na.rm = T) #0
sum(FGRF_result_gene$rep_rare_with <  0.05/sum(!is.na(FGRF_result_gene$rep_rare_with)), na.rm = T) #0

sum(FGRF_result_gene$mixed_fisher_with <  0.05/sum(!is.na(FGRF_result_gene$mixed_fisher_with)), na.rm = T) #0
sum(FGRF_result_gene$common_fisher_with <  0.05/sum(!is.na(FGRF_result_gene$common_fisher_with)), na.rm = T) #0
sum(FGRF_result_gene$rare_fisher_with <  0.05/sum(!is.na(FGRF_result_gene$rare_fisher_with)), na.rm = T) #0




sum(FGRF_result_gene$discv_mixed_with <  1e-05, na.rm = T) #0
sum(FGRF_result_gene$discv_common_with <  1e-05, na.rm = T) #0
sum(FGRF_result_gene$discv_rare_with <  1e-05, na.rm = T) #0

sum(FGRF_result_gene$rep_mixed_with <  1e-05, na.rm = T) #0
sum(FGRF_result_gene$rep_common_with <  1e-05, na.rm = T) #0
sum(FGRF_result_gene$rep_rare_with <  1e-05, na.rm = T) #0

sum(FGRF_result_gene$mixed_fisher_with <  1e-05, na.rm = T) #0
sum(FGRF_result_gene$common_fisher_with <  1e-05, na.rm = T) #0
sum(FGRF_result_gene$rare_fisher_with <  1e-05, na.rm = T) #0











