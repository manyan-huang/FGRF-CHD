library(GENESIS)
library(SNPRelate)
library(GWASTools)

run_pca <- function(geno_prefix, king_kin, king_kin0, out_file, workdir) {
  setwd(workdir)

  KINGmat <- kingToMatrix(c(king_kin, king_kin0), estimator = "Kinship")

  snpgdsBED2GDS(
    bed.fn = paste0(geno_prefix, ".bed"),
    bim.fn = paste0(geno_prefix, ".bim"),
    fam.fn = paste0(geno_prefix, ".fam"),
    out.gdsfn = paste0(geno_prefix, ".gds")
  )

  gds <- snpgdsOpen(paste0(geno_prefix, ".gds"))
  snpset <- snpgdsLDpruning(gds, method = "corr", slide.max.bp = 10e6,
                            ld.threshold = sqrt(0.1), verbose = FALSE)
  pruned <- unlist(snpset, use.names = FALSE)
  snpgdsClose(gds)

  geno <- GdsGenotypeReader(filename = paste0(geno_prefix, ".gds"))
  genoData <- GenotypeData(geno)

  mypcair <- pcair(genoData, kinobj = KINGmat, divobj = KINGmat, snp.include = pruned)
  pca_result <- mypcair$vectors
  save(pca_result, file = out_file)
}

# Discovery
run_pca(
  geno_prefix = "discv_geno",
  king_kin    = "king.kin",
  king_kin0   = "king.kin0",
  out_file    = "discv_pca.RData",
  workdir     = "/N/project/Joint_gene_gene_effect/FGRF_app/Data/PCA/discv"
)

# Replication
# Note: rep king files use reformatted IDs (see king ID reformatting step)
run_pca(
  geno_prefix = "rep_geno",
  king_kin    = "king2.kin",
  king_kin0   = "king2.kin0",
  out_file    = "rep_pca.RData",
  workdir     = "/N/project/Joint_gene_gene_effect/FGRF_app/Data/PCA/rep"
)
