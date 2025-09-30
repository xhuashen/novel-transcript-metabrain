## ROSMAP make the phenotype and covariates to peer input
## different cohort have different way to process the covariates file
library(data.table)
library(peer)
library(tools)
# ---- input ----
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("请提供表达矩阵文件名，例如: Rscript script.R Gencode_GX_bed_updatename.csv")
}
expr_filename <- args[1]

# fixd folder
expr_dir <- "/qitinglab/shenlongxin/metabrain/ROSMAP/phenotype/Before_peer"
expr_file <- file.path(expr_dir, expr_filename)

cat("读取输入文件:", expr_file, "\n")


# 生成输出文件夹路径
base_dirt <- file.path(
  '/qitinglab/shenlongxin/metabrain/ROSMAP/phenotype/After_peer',
  file_path_sans_ext(expr_filename)
)

# 创建文件夹，如果不存在
if (!dir.exists(base_dirt)) {
  dir.create(base_dirt, recursive = TRUE)
  cat("已创建文件夹:", base_dirt, "\n")
} else {
  cat("文件夹已存在:", base_dirt, "\n")
}



RINT <- function(x) {
  # Rank-based Inverse Normal Transformation
  qnorm( (rank(x, na.last = "keep", ties.method="random") - 0.5) / sum(!is.na(x)) )
}

expr=fread(expr_file,head=T,stringsAsFactors=F,data.table=F)
expr = expr[,-c(1:3)] ### delete the meta data columns ## get the matrix of geneid x samples
expr_data=as.data.frame(t(expr[,-1]))
expr_data3 = apply(expr_data,2,RINT)
covaviates='/qitinglab/shenlongxin/metabrain/ROSMAP/ROSMAP_cov.txt'
cov_data=read.table(covaviates,head=T,stringsAsFactors=F,sep="\t")

index=match(cov_data$individualID,colnames(expr)[-1],nomatch=0)
covs=cov_data[which(index!=0),]
expr_data4 = expr_data3[index,]
colnames(expr_data4)=expr[,1]

index=which(covs$age_death=="90+")
covs$age_death[index]=90
covs$age_death=as.numeric(covs$age_death)
index=which(is.na(covs$RIN))

covs$RIN[index]=mean(covs$RIN[-index])

index=which(is.na(covs$pmi))
covs$pmi[index]=mean(covs$pmi[-index])
sequencingBatch <- model.matrix(~as.factor(covs$sequencingBatch))[,-1]
libraryPrep <- model.matrix(~as.factor(covs$libraryPrep))[,-1]
msex <- model.matrix(~as.factor(covs$msex))[,-1]
ceradsc <- model.matrix(~as.factor(covs$ceradsc))[,-1]
braaksc <- model.matrix(~as.factor(covs$braaksc))[,-1]
cogdx <- model.matrix(~as.factor(covs$cogdx))[,-1]
dcfdx_lv <- model.matrix(~as.factor(covs$dcfdx_lv))[,-1]
cov_data2=data.frame(covs[,c("RIN","educ","age_death","pmi","cts_mmse30_lv")],sequencingBatch,libraryPrep,msex,ceradsc,braaksc,cogdx,dcfdx_lv)

# 1. 保存 covariates
saveRDS(cov_data2, file = paste0(base_dirt, "/ROSMAP_covariates_PEERinput.rds"))
write.table(cov_data2, file = paste0(base_dirt, "/ROSMAP_covariates_PEERinput.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

# 2. 保存输入表达矩阵 (PEER 前的 residual-ready 矩阵)
saveRDS(expr_data4, file = paste0(base_dirt, "/ROSMAP_exprData4_PEERinput.rds"))
write.table(expr_data4, file = paste0(base_dirt, "/ROSMAP_exprData4_PEERinput.txt"),
            sep = "\t", quote = FALSE, row.names = TRUE, col.names = TRUE)


## peer process

model = PEER()
PEER_setCovariates(model, as.matrix(cov_data2))
PEER_setPhenoMean(model,as.matrix(expr_data4))
PEER_setAdd_mean(model, TRUE)
PEER_setNk(model,60)
PEER_getNk(model)
PEER_update(model)
PEER_getResidualVars(model)


ID=covs$individualID
pheno=PEER_getResiduals(model)
expr_data5=apply(pheno,2,RINT) ## RINT again

# 3. 保存 PEER factors
peer_factors <- PEER_getX(model)  # 每个样本对应的 PEER 因子矩阵
saveRDS(peer_factors, file = paste0(base_dirt, "/ROSMAP_PEERfactors_60.rds"))
write.table(peer_factors, file = paste0(base_dirt, "/ROSMAP_PEERfactors_60.txt"),
            sep = "\t", quote = FALSE, row.names = TRUE, col.names = TRUE)


## save the residuals expression matrix
final_output_matrix <- t(expr_data5) 
final_output_df <- as.data.frame(final_output_matrix)


# 4. 保存最终 residuals 表达矩阵
saveRDS(final_output_df, file = paste0(base_dirt, "/ROSMAP_60PEER.residuals.RINT.rds"))
write.table(final_output_df, file = paste0(base_dirt, "/ROSMAP_60PEER.residuals.RINT.txt"),
            sep = "\t", quote = FALSE, row.names = TRUE, col.names = TRUE)