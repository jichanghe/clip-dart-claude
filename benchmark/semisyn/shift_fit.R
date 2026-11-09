# edgeR QL: part x condition interaction with per-library effects. usage: shift_fit.R DIR LEVEL
suppressMessages(library(edgeR)); a <- commandArgs(TRUE); d <- a[1]; lv <- a[2]
Y <- as.matrix(read.delim(file.path(d, paste0(lv, ".tsv.gz")), row.names = 1, check.names = FALSE))
L <- read.delim(file.path(d, "libs.tsv")); lib <- sub("\\|.*", "", colnames(Y)); part <- sub(".*\\|", "", colnames(Y))
arm <- L$arm[match(lib, L$lib)]
X <- model.matrix(~ 0 + factor(lib)); X <- cbind(X, A = as.numeric(part == "a"), Atrt = as.numeric(part == "a" & arm == "trt"))
y <- DGEList(Y); y$samples$norm.factors <- 1
y <- estimateDisp(y, X); f <- glmQLFit(y, X); r <- glmQLFTest(f, coef = "Atrt")
tt <- topTags(r, n = Inf, sort.by = "none")$table
write.table(data.frame(id = rownames(tt), logFC = tt$logFC, F = tt$F, df = r$df.total, PValue = tt$PValue, FDR = tt$FDR),
            file.path(d, paste0(lv, "_fit.tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
cat(d, lv, nrow(tt), "FDR<0.1:", sum(tt$FDR < 0.1), "\n")
