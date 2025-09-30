# --- 0. 加载依赖包 ---
if (!require("peer", character.only = TRUE)) {
  if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
  remotes::install_github("PMBio/peer")
  library(peer)
}
library(data.table)

# --- 1. 获取命令行参数 ---
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) {
  stop("Usage: Rscript run_peer_simple.R <expression_file> <num_peer_factors> <output_prefix>", call. = FALSE)
}

expr_file   <- args[1]
num_peer    <- as.integer(args[2])
output_pref <- args[3]

cat("--- Input Parameters ---\n")
cat("Expression file:", expr_file, "\n")
cat("Number of PEER factors:", num_peer, "\n")
cat("Output prefix:", output_pref, "\n\n")

# --- 2. 读取表达矩阵 ---
cat("--> Reading expression data...\n")
expr_data <- fread(expr_file, header = TRUE, data.table = FALSE)
rownames(expr_data) <- expr_data[, 1]
expr_data <- expr_data[, -1]

# --- 3. 运行 PEER ---
cat("--> Running PEER...\n")
model <- PEER()
PEER_setPhenoMean(model, as.matrix(expr_data))
PEER_setNk(model, num_peer)
PEER_update(model)

# --- 4. 提取因子并保存 ---
cat("--> Extracting and saving PEER factors...\n")
peer_factors <- PEER_getX(model)
rownames(peer_factors) <- rownames(expr_data)
colnames(peer_factors) <- paste0("PEER", 1:ncol(peer_factors))

out_file <- paste0(output_pref, "_PEERfactors.txt")
write.table(peer_factors,
            file = out_file,
            quote = FALSE, sep = "\t",
            row.names = TRUE, col.names = NA)

cat(paste0("PEER factors saved to: ", out_file, "\n"))

