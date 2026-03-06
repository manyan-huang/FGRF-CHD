
rm(list = ls())
setwd("/Users/huanshan/Documents/Projects/FGRF_app/FGRF_O/results_analysis")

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
FGRF_result <- read.table("/Users/huanshan/Documents/Projects/FGRF_app/FGRF_O/FGRF_O_app_results")
FGRF_result <- FGRF_result[,-1]
colnames(FGRF_result) <- c("region", "chr", "start", "end", "discv_mixed", "discv_common", "discv_rare", "rep_mixed", "rep_common", "rep_rare", "mixed_num"," common_num", "rare_num")
summary(FGRF_result)

FGRF_result <- FGRF_result[!is.na(FGRF_result$mixed_num),] # remove regions with less than 2 SNPs (i.e. 1 SNP)
all(FGRF_result$mixed_num == FGRF_result$rare_num + FGRF_result$common_num, na.rm = T)
summary(FGRF_result)

FGRF_result$mixed_fisher <- apply(FGRF_result[, c("discv_mixed", "rep_mixed")], 1, rm_na_combine_test)
FGRF_result$common_fisher <- apply(FGRF_result[, c("discv_common", "rep_common")], 1, rm_na_combine_test)
FGRF_result$rare_fisher <- apply(FGRF_result[, c("discv_rare", "rep_rare")], 1, rm_na_combine_test)

########## estimate lambda and qq plots #############
tiff(filename = "FGRF_O_qqplots.tiff", width = 180, height = 150, units = "mm",
     compression = "lzw", res = 300)
par(mfrow=c(3,3), mai = c(0.55, 0.7, 0.2, 0.3))

estlambda(FGRF_result$discv_mixed, plot = T); text(4,18, expression(lambda == "0.925")); put.fig.letter("A")
estlambda(FGRF_result$rep_mixed, plot = T); text(4,23, expression(lambda == "0.939")); put.fig.letter("B")
estlambda(FGRF_result$mixed_fisher, plot = T); text(4,20, expression(lambda == "0.903")); put.fig.letter("C")

estlambda(FGRF_result$discv_common, plot = T); text(4,21.5, expression(lambda == "0.981")); put.fig.letter("D")
estlambda(FGRF_result$rep_common, plot = T); text(4,16.5, expression(lambda == "1.038")); put.fig.letter("E")
estlambda(FGRF_result$common_fisher, plot = T); text(4,18, expression(lambda == "0.963")); put.fig.letter("F")

estlambda(FGRF_result$discv_rare, plot = T); text(4,17.5, expression(lambda == "0.951")); put.fig.letter("G")
estlambda(FGRF_result$rep_rare, plot = T); text(4,26.5, expression(lambda == "0.971")); put.fig.letter("H")
estlambda(FGRF_result$rare_fisher, plot = T); text(4,23, expression(lambda == "0.928")); put.fig.letter("I")

dev.off()

## Manhattan plots

0.05/sum(!is.na(FGRF_result$discv_mixed))
0.05/sum(!is.na(FGRF_result$discv_common))
0.05/sum(!is.na(FGRF_result$discv_rare))
0.05/sum(!is.na(FGRF_result$rep_mixed))
0.05/sum(!is.na(FGRF_result$rep_common))
0.05/sum(!is.na(FGRF_result$rep_rare))

mixed_siglevel <- 0.05/sum(!is.na(FGRF_result$mixed_fisher))
common_siglevel <- 0.05/sum(!is.na(FGRF_result$common_fisher))
rare_siglevel <- 0.05/sum(!is.na(FGRF_result$rare_fisher))

# apply(FGRF_result[5:10], 2, function(x) min(x, na.rm = TRUE)) --> determine y axis range

tiff(filename = "FGRF_O_manhattan.tiff", width = 180, height = 150, units = "mm",
     compression = "lzw", res = 300)
par(mfrow=c(3,3), mai = c(0.55, 0.7, 0.2, 0.3))

manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "discv_mixed", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(mixed_siglevel)); put.fig.letter("A")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "rep_mixed", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(mixed_siglevel)); put.fig.letter("B")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "mixed_fisher", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(mixed_siglevel)); put.fig.letter("C")

manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "discv_common", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(common_siglevel)); put.fig.letter("D")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "rep_common", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(common_siglevel)); put.fig.letter("E")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "common_fisher", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(common_siglevel)); put.fig.letter("F")

manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "discv_rare", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(rare_siglevel)); put.fig.letter("G")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "rep_rare", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(rare_siglevel)); put.fig.letter("H")
manhattan(FGRF_result, snp="region", chr = "chr", bp = "start", p = "rare_fisher", ylim=c(0,8), suggestiveline = F, genomewideline = -log10(rare_siglevel)); put.fig.letter("I")
dev.off()


######### Prepare for GSEA ##############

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
genes_mixed_fisher_05 <- unlist(geneList3[which(FGRF_result$mixed_fisher < 0.05)]) #950 regions -> 1050 genes
genes_common_fisher_05 <- unlist(geneList3[which(FGRF_result$common_fisher < 0.05)]) #977 regions -> 1073 genes
genes_rare_fisher_05 <- unlist(geneList3[which(FGRF_result$rare_fisher < 0.05)]) #964 regions -> 1058 genes
write.table(genes_mixed_fisher_05, "./results_prioritize/genes_mixed_fisher_05", col.names = F, row.names = F, quote = F)
write.table(genes_common_fisher_05, "./results_prioritize/genes_common_fisher_05", col.names = F, row.names = F, quote = F)
write.table(genes_rare_fisher_05, "./results_prioritize/genes_rare_fisher_05", col.names = F, row.names = F, quote = F)
##################################################################################################

    #combine FGRF results and corresponding gene together
FGRF_result_gene <- cbind(FGRF_result, gene = geneList4)

    # mixed fisher data for gsea
gsea_dat_mixedfisher <- FGRF_result_gene[, c("gene", log_mixed_fisher = "mixed_fisher")]
gsea_dat_mixedfisher <- gsea_dat_mixedfisher[!is.na(gsea_dat_mixedfisher$mixed_fisher),]
gsea_dat_mixedfisher$mixed_fisher <- -log(gsea_dat_mixedfisher$mixed_fisher, base = 10)
write.table(gsea_dat_mixedfisher, "/Users/huanshan/Documents/Projects/FGRF_app/FGRF_O/results_analysis/results_prioritize/gsea_mixed_fisher.rnk", 
            sep = "\t", row.names = F, col.names = F, quote = F)

    # common fisher data for gsea
gsea_dat_commonfisher <- FGRF_result_gene[, c("gene", log_common_fisher = "common_fisher")]
gsea_dat_commonfisher <- gsea_dat_commonfisher[!is.na(gsea_dat_commonfisher$common_fisher),]
gsea_dat_commonfisher$common_fisher <- -log(gsea_dat_commonfisher$common_fisher, base = 10)
write.table(gsea_dat_commonfisher, "/Users/huanshan/Documents/Projects/FGRF_app/FGRF_O/results_analysis/results_prioritize/gsea_common_fisher.rnk", 
            sep = "\t", row.names = F, col.names = F, quote = F)

    # rare fisher data for gsea
gsea_dat_rarefisher <- FGRF_result_gene[, c("gene", log_rare_fisher = "rare_fisher")]
gsea_dat_rarefisher <- gsea_dat_rarefisher[!is.na(gsea_dat_rarefisher$rare_fisher),]
gsea_dat_rarefisher$rare_fisher <- -log(gsea_dat_rarefisher$rare_fisher, base = 10)
write.table(gsea_dat_rarefisher, "/Users/huanshan/Documents/Projects/FGRF_app/FGRF_O/results_analysis/results_prioritize/gsea_rare_fisher.rnk", 
            sep = "\t", row.names = F, col.names = F, quote = F)


###### extract top regions with small p-values #######
FGRF_result[which.min(FGRF_result$discv_mixed),]
FGRF_result[which.min(FGRF_result$discv_rare),]
FGRF_result[order(FGRF_result$mixed_fisher)[1:5],]
FGRF_result[order(FGRF_result$rep_common)[1:5],]

get_all_genes_inregion <- function(name, df=FGRF_result_gene){
  pvec <- get(name, df)
  subdat <- df[which(pvec <  0.05/sum(!is.na(pvec))), ]
  gene_rowindex <- which(as.character(refGene$V1) == paste("chr",subdat$chr, sep = "") & refGene$V2 == as.numeric(subdat$start))
  subrefgene <- refGene[gene_rowindex,]
  return(subrefgene)
}


sum(FGRF_result_gene$discv_mixed <  0.05/sum(!is.na(FGRF_result_gene$discv_mixed)), na.rm = T) #0
sum(FGRF_result_gene$discv_common <  0.05/sum(!is.na(FGRF_result_gene$discv_common)), na.rm = T) #1
sum(FGRF_result_gene$discv_rare <  0.05/sum(!is.na(FGRF_result_gene$discv_rare)), na.rm = T) #0

sum(FGRF_result_gene$rep_mixed <  0.05/sum(!is.na(FGRF_result_gene$rep_mixed)), na.rm = T) #1
sum(FGRF_result_gene$rep_common <  0.05/sum(!is.na(FGRF_result_gene$rep_common)), na.rm = T) #0
sum(FGRF_result_gene$rep_rare <  0.05/sum(!is.na(FGRF_result_gene$rep_rare)), na.rm = T) #1

sum(FGRF_result_gene$mixed_fisher <  0.05/sum(!is.na(FGRF_result_gene$mixed_fisher)), na.rm = T) #1
sum(FGRF_result_gene$common_fisher <  0.05/sum(!is.na(FGRF_result_gene$common_fisher)), na.rm = T) #0
sum(FGRF_result_gene$rare_fisher <  0.05/sum(!is.na(FGRF_result_gene$rare_fisher)), na.rm = T) #1

get_all_genes_inregion("discv_common")
get_all_genes_inregion("rep_mixed")
get_all_genes_inregion("rep_rare")
get_all_genes_inregion("mixed_fisher")
get_all_genes_inregion("rare_fisher")



sum(FGRF_result_gene$discv_mixed <  1e-05, na.rm = T) #1
sum(FGRF_result_gene$discv_common <  1e-05, na.rm = T) #2
sum(FGRF_result_gene$discv_rare <  1e-05, na.rm = T) #1

sum(FGRF_result_gene$rep_mixed <  1e-05, na.rm = T) #1
sum(FGRF_result_gene$rep_common <  1e-05, na.rm = T) #0
sum(FGRF_result_gene$rep_rare <  1e-05, na.rm = T) #1

sum(FGRF_result_gene$mixed_fisher <  1e-05, na.rm = T) #1
sum(FGRF_result_gene$common_fisher <  1e-05, na.rm = T) #1
sum(FGRF_result_gene$rare_fisher <  1e-05, na.rm = T) #1



get_all_genes_inregion_10_5 <- function(name, df=FGRF_result_gene){
  pvec <- get(name, df)
  subdat <- df[which(pvec <  1e-05), ]
  gene_rowindex <- which(as.character(refGene$V1) == paste("chr",subdat$chr, sep = "") & refGene$V2 == as.numeric(subdat$start))
  subrefgene <- refGene[gene_rowindex,]
  return(subrefgene)
}

get_all_genes_inregion_10_5("discv_mixed")
get_all_genes_inregion_10_5("discv_common")
get_all_genes_inregion_10_5("discv_rare")
get_all_genes_inregion_10_5("rep_mixed")
get_all_genes_inregion_10_5("rep_rare")
get_all_genes_inregion_10_5("mixed_fisher")
get_all_genes_inregion_10_5("common_fisher")
get_all_genes_inregion_10_5("rare_fisher")


#### table creation

FGRF_result[which(FGRF_result$discv_mixed <  0.05/sum(!is.na(FGRF_result$discv_mixed))),]
FGRF_result[which(FGRF_result$discv_common <  0.05/sum(!is.na(FGRF_result$discv_common))),]
FGRF_result[which(FGRF_result$discv_rare <  0.05/sum(!is.na(FGRF_result$discv_rare))),]
FGRF_result[which(FGRF_result$rep_mixed <  0.05/sum(!is.na(FGRF_result$rep_mixed))),]
FGRF_result[which(FGRF_result$rep_common <  0.05/sum(!is.na(FGRF_result$rep_common))),]
FGRF_result[which(FGRF_result$rep_rare <  0.05/sum(!is.na(FGRF_result$rep_rare))),]
FGRF_result[which(FGRF_result$mixed_fisher <  0.05/sum(!is.na(FGRF_result$mixed_fisher))),]
FGRF_result[which(FGRF_result$common_fisher <  0.05/sum(!is.na(FGRF_result$common_fisher))),]
FGRF_result[which(FGRF_result$rare_fisher <  0.05/sum(!is.na(FGRF_result$rare_fisher))),]

FGRF_result[which(FGRF_result$discv_mixed <  1e-05),]
FGRF_result[which(FGRF_result$discv_common <  1e-05),]
FGRF_result[which(FGRF_result$discv_rare <  1e-05),]
FGRF_result[which(FGRF_result$rep_mixed <  1e-05),]
FGRF_result[which(FGRF_result$rep_common <  1e-05),]
FGRF_result[which(FGRF_result$rep_rare <  1e-05),]
FGRF_result[which(FGRF_result$mixed_fisher <  1e-05),]
FGRF_result[which(FGRF_result$common_fisher <  1e-05),]
FGRF_result[which(FGRF_result$rare_fisher <  1e-05),]




