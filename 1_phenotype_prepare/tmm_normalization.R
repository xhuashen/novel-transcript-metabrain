# tmm_script.R

# 检查并安装edgeR包（如果需要）
if (!requireNamespace("edgeR", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
  BiocManager::install("edgeR")
}

library(edgeR)

# --- 1. 读取命令行参数 ---
# 我们将从Python脚本传递输入和输出文件名
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2) {
  stop("需要提供两个参数: <input_counts_file> <output_logcpm_file>", call.=FALSE)
}

inputFile <- args[1]
outputFile <- args[2]

cat("输入文件:", inputFile, "\n")
cat("输出文件:", outputFile, "\n")


# --- 2. 读取Python准备的计数矩阵 ---
# header=TRUE 表示第一行是列名
# row.names=1 表示第一列是行名（我们的transcript_id）
counts_data <- read.table(inputFile, header=TRUE, sep='\t', row.names=1, check.names=FALSE)

# --- 3. 执行TMM标准化流程 ---
# a. 创建DGEList对象
# edgeR需要一个整数矩阵，但它也可以处理浮点数，会给出一个警告
# 如果输入是浮点数，它会先取整
dge <- DGEList(counts=counts_data)

# b. 计算TMM标准化因子
dge_norm <- calcNormFactors(dge, method="TMM")

# c. 计算标准化后的log-CPM值
# prior.count=2 是一个常用的平滑值
log_cpm_matrix <- cpm(dge_norm, log=TRUE, prior_count=2)


# --- 4. 保存结果 ---
# 将矩阵转换为data.frame以便写入
log_cpm_df <- as.data.frame(log_cpm_matrix)

# quote=FALSE 避免在字符串周围添加引号
# sep='\t' 使用制表符分隔
# col.names=NA 会在列名行前添加一个空的单元格，保持矩阵格式
# row.names=TRUE 保存行名（transcript_id）
write.table(log_cpm_df, file=outputFile, quote=FALSE, sep='\t', col.names=NA, row.names=TRUE)

cat("TMM nomalizaiton compelete,result have saved to", outputFile, "\n")