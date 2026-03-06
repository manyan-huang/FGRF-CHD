
FGRF_app <- function(chr, start, end, null_discv, null_rep, discv_fam_id_member, rep_fam_id_member){
  
  discv_p <- list(between=NA, within=NA,fishero=NA)
  discv_p_common <- list(between=NA, within=NA,fishero=NA)
  discv_p_rare <- list(between=NA, within=NA,fishero=NA)
  
  rep_p <- list(between=NA, within=NA,fishero=NA)
  rep_p_common <- list(between=NA, within=NA,fishero=NA)
  rep_p_rare <- list(between=NA, within=NA,fishero=NA)
  
  mixed_num <- NA
  common_num <- NA
  rare_num <- NA
  
  path1 <- paste("/N/project/Joint_gene_gene_effect/FGRF_app/Data/phase_geno/extract_region/discv_phase_region/", chr, "_", start, ".bed", sep = "")
  path2 <- paste("/N/project/Joint_gene_gene_effect/FGRF_app/Data/phase_geno/extract_region/rep_phase_region/", chr, "_", start, ".bed", sep = "")
  
  
  Z_discv <- BEDMatrix(path1)
  Z_discv <- as.matrix(Z_discv)
  Z_discv <- Z_discv[match(discv_fam_id_member, rownames(Z_discv)), , drop = FALSE]

  
  Z_rep <- BEDMatrix(path2)
  Z_rep <- as.matrix(Z_rep)
  Z_rep <- Z_rep[match(rep_fam_id_member, rownames(Z_rep)), , drop = FALSE]
  
  if (min(ncol(Z_discv), ncol(Z_rep)) == 1){
    p_list <- list(paste(chr, "_", start, sep = ""), chr, start, end, 
                   discv_p, discv_p_common, discv_p_rare, 
                   rep_p, rep_p_common, rep_p_rare,
                   mixed_num, common_num, rare_num)
    
    write.table(p_list, "/N/project/Joint_gene_gene_effect/FGRF_app/FGRF_F/FGRF_F_app_results", quote = F, sep = "\t", col.names = F, append = T)
    
    rm(list = ls())
    return(NULL)
  }
  
  Z_discv_mean <- apply(Z_discv, 2, function(x) mean(x, na.rm=T))
  Z_rep_mean <- apply(Z_rep, 2, function(x) mean(x, na.rm=T))
  
  
  # replace missing genotype with mean
  for (j in 1:nrow(Z_discv)){
    na_index_discv <- is.na(Z_discv[j,])
    Z_discv[j, na_index_discv] <- Z_discv_mean[na_index_discv]
  }
  
  for (k in 1:nrow(Z_rep)){
    na_index_rep <- is.na(Z_rep[k,])
    Z_rep[k, na_index_rep] <- Z_rep_mean[na_index_rep]
  }
  
  
  # keep overlapped snps
  Z_discv_ovlp <- Z_discv[, colnames(Z_discv) %in% colnames(Z_rep), drop = FALSE]
  Z_rep_ovlp <- Z_rep[, colnames(Z_rep) %in% colnames(Z_discv), drop = FALSE]
  
  # keep polymorphic snps
  Z_discv_ovlp_mean <- apply(Z_discv_ovlp, 2, mean)
  Z_rep_ovlp_mean <- apply(Z_rep_ovlp, 2, mean)
  
  poly_discv <- colnames(Z_discv_ovlp)[Z_discv_ovlp_mean != 0]
  poly_rep <- colnames(Z_rep_ovlp)[Z_rep_ovlp_mean != 0]
  poly <- intersect(poly_discv, poly_rep)
  
  Z_discv_ovlp_poly <- Z_discv_ovlp[, colnames(Z_discv_ovlp) %in% poly, drop = FALSE]
  Z_rep_ovlp_poly <- Z_rep_ovlp[, colnames(Z_rep_ovlp) %in% poly, drop = FALSE]
  
  # separate common/rare
  discv_maf <- apply(Z_discv_ovlp_poly, 2, function(x) mean(x)/2)
  rep_maf <- apply(Z_rep_ovlp_poly, 2, function(x) mean(x)/2)
  
  common_snp_name <- colnames(Z_discv_ovlp_poly)[discv_maf >= 0.05 & discv_maf <= 0.95]
  rare_snp_name <- colnames(Z_discv_ovlp_poly)[discv_maf < 0.05 | discv_maf > 0.95]
  
  Z_discv_common <- Z_discv_ovlp_poly[, colnames(Z_discv_ovlp_poly) %in% common_snp_name, drop = FALSE] 
  Z_discv_rare <- Z_discv_ovlp_poly[, colnames(Z_discv_ovlp_poly) %in% rare_snp_name, drop = FALSE]
  Z_rep_common <- Z_rep_ovlp_poly[, colnames(Z_rep_ovlp_poly) %in% common_snp_name, drop = FALSE]
  Z_rep_rare <- Z_rep_ovlp_poly[, colnames(Z_rep_ovlp_poly) %in% rare_snp_name, drop = FALSE]
  
  
  # count # of snps in mixed, common, rare variants classified regions
  stopifnot(ncol(Z_discv_ovlp_poly) == ncol(Z_rep_ovlp_poly))
  stopifnot(ncol(Z_discv_common) == ncol(Z_rep_common))
  stopifnot(ncol(Z_discv_rare) == ncol(Z_rep_rare))
  
  mixed_num <- ncol(Z_discv_ovlp_poly)
  common_num <- ncol(Z_discv_common)
  rare_num <- ncol(Z_discv_rare)
  stopifnot((common_num+rare_num) == mixed_num)
  
  
  
  if(mixed_num >= 2){
    discv_weights <- dbeta(discv_maf, 1, 25)
    discv_p <- FGRF(Z=Z_discv_ovlp_poly, result.null=null_discv, weight=discv_weights, method = "F", resample=10000)
    
    rep_weights <- dbeta(rep_maf, 1, 25)
    rep_p <- FGRF(Z=Z_rep_ovlp_poly, result.null=null_rep,  weight=rep_weights, method = "F", resample=10000)
  }
  
  if(common_num >= 2){
    discv_p_common <- FGRF(Z=Z_discv_common, result.null=null_discv, method = "F", resample=10000)
    rep_p_common <- FGRF(Z=Z_rep_common, result.null = null_rep, method = "F", resample=10000)
  }
  
  if(rare_num >= 2){
    discv_p_rare <- FGRF(Z=Z_discv_rare, result.null = null_discv, method = "F", resample=10000)
    rep_p_rare <- FGRF(Z=Z_rep_rare, result.null = null_rep, method = "F", resample=10000)
  }
  
  
  p_list <- list(paste(chr, "_", start, sep = ""), chr, start, end, 
                 discv_p$between,        discv_p$within,        discv_p$fishero,
                 discv_p_common$between, discv_p_common$within, discv_p_common$fishero,
                 discv_p_rare$between,   discv_p_rare$within,   discv_p_rare$fishero, 
                 rep_p$between,          rep_p$within,          rep_p$fishero,
                 rep_p_common$between,   rep_p_common$within,   rep_p_common$fishero,
                 rep_p_rare$between,     rep_p_rare$within,     rep_p_rare$fishero,
                 mixed_num,              common_num,            rare_num)
  
  write.table(p_list, "/N/project/Joint_gene_gene_effect/FGRF_app/FGRF_F/FGRF_F_app_results", quote = F, sep = "\t", col.names = F, append = T)
  
  rm(list = ls())
  gc()
}










