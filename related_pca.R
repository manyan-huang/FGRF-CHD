library(GENESIS)
KINGmat <- kingToMatrix(c("king.kin", "king.kin0"), estimator="Kinship")

library(GWASTools)
geno <- GdsGenotypeReader(filename = "discv_geno.gds")
genoData <- GenotypeData(geno)  #GenotypeData class object
close(geno)

library(SNPRelate)
gds <- snpgdsOpen("discv_geno.gds")
snpset <- snpgdsLDpruning(gds, method="corr", slide.max.bp=10e6, 
                          ld.threshold=sqrt(0.1), verbose=FALSE)
pruned <- unlist(snpset, use.names=FALSE)
snpgdsClose(gds)

mypcair <- pcair(genoData, kinobj=KINGmat, divobj=KINGmat, snp.include = pruned)
discv_pca<- mypcair$vectors
save(discv_pca,"./discv_pca_pruned.RData")