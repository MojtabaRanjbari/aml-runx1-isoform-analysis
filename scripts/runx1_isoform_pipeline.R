# ---- Project paths ----
# data_dir: folder with the input files; results_dir: folder for the output figures
data_dir <- "data"
results_dir <- "results"

# ---- 1. Read RUNX1 exon-bin counts ----
add <- file.path(data_dir, "RUNX1_exoncount")
files <- list.files(path = add, pattern = "\\.txt")
# one table for all samples
table <- as.data.frame(matrix(nrow = 32*length(files), ncol = 3))
colnames(table) <- c("isoform", "count", "sample")
# read each sample file into the table
for (i in 1:length(files)) {
  r_data <- read.delim(file.path(add, files[i]), header = F)
  colnames(r_data) <- c("isoform", "count")
  r_data$sample <- files[i]
  table[(i*32-31):(i*32), ] <- as.data.frame(r_data)
}
# clean sample names
table$sample <- gsub(".dex_counts_RUNX1.txt","", table$sample)
# remove chr21 and chr8 rows and convert counts to numeric
table <- subset(table, isoform!="chr21"&isoform!="chr8")
table$count <- as.numeric(table$count)
library(reshape2)
temp <- dcast(table, isoform ~ sample, value.var = "count")
# ---- 2. Coverage normalization ----
add_coverage <- file.path(data_dir, "dex_counts")
files_coverage <- list.files(path = add_coverage, pattern = "\\.dex_counts")
table_coverage <- as.data.frame(matrix(nrow = 226070*length(files_coverage), ncol = 3))
colnames(table_coverage) <- c("isoform", "coverage", "sample")
for (i in 1:length(files_coverage)) {
  rc_data <- read.delim(file.path(add_coverage, files_coverage[i]), header = F)
  colnames(rc_data) <- c("isoform", "count")
  rc_data$sample <- files_coverage[i]
  table_coverage[(i*226070-226069):(i*226070), ] <- as.data.frame(rc_data)
}
table_coverage$sample <- gsub(".dex_counts","", table_coverage$sample)
table_coverage <- aggregate(coverage ~ sample, table_coverage, sum)
table_coverage$coverage <- table_coverage$coverage/min(table_coverage$coverage)
# normalize counts by sample coverage
table <- merge(table, table_coverage, by= "sample")
table$norm <- table$count/table$coverage
table_RUNX1 <- reshape2::dcast(table, isoform ~ sample, value.var = "norm")
table_RUNX1 <- table_RUNX1[1:11, ]
# ---- 3. length normalization (RPK) ----
# exon coordinates (hg19) and lengths
runx1_exon <- read.delim(file.path(data_dir, "hg19_RUNX1_coordinates_2023-05-22.txt"),
                         header = F)
runx1_exon <- runx1_exon[2:12, c(1,4,5,9)]
runx1_exon$exon_number <- table_RUNX1$isoform
runx1_exon$V9 <- NULL
colnames(runx1_exon)[1:3] <- c("chr", "start", "end" )
runx1_exon$length_bp <- runx1_exon$end - runx1_exon$start
table_RUNX1_rpk <- as.data.frame(matrix(nrow = nrow(table_RUNX1), ncol = ncol(table_RUNX1)))
colnames(table_RUNX1_rpk) <- colnames(table_RUNX1)
table_RUNX1_rpk[ ,1] <- table_RUNX1[ ,1]
stopifnot(nrow(table_RUNX1) == length(runx1_exon$length_bp))
# RPK = count / bin length * 1000
table_RUNX1_rpk[,2:ncol(table_RUNX1)] <- apply(table_RUNX1[,2:ncol(table_RUNX1)], 2,
                                                function(x)
                                                {(x/runx1_exon$length_bp)*1000})
# ---- 4. Relative exon-bin usage ----
table_RUNX1_ratio <- as.data.frame(matrix(nrow = nrow(table_RUNX1_rpk), ncol = ncol(table_RUNX1_rpk)))
colnames(table_RUNX1_ratio) <- colnames(table_RUNX1_rpk)
table_RUNX1_ratio[,1] <- table_RUNX1_rpk[,1]
table_RUNX1_ratio[,2:ncol(table_RUNX1_ratio)] <- apply(table_RUNX1_rpk[,2:ncol(table_RUNX1_rpk)], 2, function(x){x/sum(x)})
RUNX1_ratio <- table_RUNX1_ratio
row.names(RUNX1_ratio) <- RUNX1_ratio$isoform
RUNX1_ratio$isoform <- NULL
RUNX1_ratio <- as.data.frame(t(RUNX1_ratio))
row.names(RUNX1_ratio) <- sub("\\_.*", "", row.names(RUNX1_ratio)[1:nrow(RUNX1_ratio)])
# ---- 5. Correlation between exons ----
RUNX1_pearson <- cor(RUNX1_ratio, method = "pearson")
RUNX1_spearman <- cor(RUNX1_ratio, method = "spearman")
options(bitmapType='cairo')
library(ggplot2)
heatmap(RUNX1_pearson)
heatmap(RUNX1_spearman)
# colour scale for correlation heatmaps
library(gplots)
colheatmap <- colorRampPalette(c("blue", "gray95", "red"))
colors <- seq(-1, 1, length.out=201)
hm_col <- colheatmap(201)
heatmap(as.matrix(RUNX1_pearson), col= hm_col, cexRow = 1,cexCol = 1)
# Pearson and Spearman heatmaps, without and with clustering
pdf(file.path(results_dir, "RUNX1_11exon_correlation.pdf"))
heatmap.2(as.matrix(RUNX1_pearson), trace = "none", margins = c(8,8), Rowv = FALSE, Colv = FALSE, dendrogram = "none",
          col = colheatmap, breaks = colors, hclust= function(x) hclust(x, method = "average"),
          distfun= function(x) as.dist((1- cor(t(x))/2)),
          ColSideColors = c("black", "blue", "cornflowerblue", "cyan", "aquamarine3", "yellow", "gold", "chocolate1", "darkorchid1", "lightpink1", "red"),
          RowSideColors = c("black", "blue", "cornflowerblue", "cyan", "aquamarine3", "yellow", "gold", "chocolate1", "darkorchid1", "lightpink1", "red"),
          cellnote = round(RUNX1_pearson, digits = 2), notecol = "black")
heatmap.2(as.matrix(RUNX1_pearson), trace = "none", margins = c(8,8), Rowv = TRUE, Colv = TRUE, dendrogram = "both",
          col = colheatmap, breaks = colors, hclust = function(x) hclust(x, method = "average"),
          distfun = function(x) as.dist((1-cor(t(x))/2)),
          ColSideColors = c("black", "blue", "cornflowerblue", "cyan", "aquamarine3", "yellow", "gold", "chocolate1", "darkorchid1", "lightpink1", "red"),
          RowSideColors = c("black", "blue", "cornflowerblue", "cyan", "aquamarine3", "yellow", "gold", "chocolate1", "darkorchid1", "lightpink1", "red"),
          cellnote = round(RUNX1_pearson, digits = 2), notecol = "black")
heatmap.2(as.matrix(RUNX1_spearman), trace = "none", margins = c(8,8), Rowv = FALSE, Colv = FALSE, dendrogram = "none",
          col = colheatmap, breaks = colors, hclust = function(x) hclust(x, method = "average"),
          distfun = function(x) as.dist((1-cor(t(x))/2)),
          ColSideColors = c("black", "blue", "cornflowerblue", "cyan", "aquamarine3", "yellow", "gold", "chocolate1", "darkorchid1", "lightpink1", "red"),
          RowSideColors = c("black", "blue", "cornflowerblue", "cyan", "aquamarine3", "yellow", "gold", "chocolate1", "darkorchid1", "lightpink1", "red"),
          cellnote = round(RUNX1_spearman, digits = 2), notecol = "black")
heatmap.2(as.matrix(RUNX1_spearman), trace = "none", margins = c(8,8), Rowv = TRUE, Colv = TRUE, dendrogram = "both",
          col = colheatmap, breaks = colors, hclust = function(x) hclust(x, method = "average"),
          distfun = function(x) as.dist((1-cor(t(x))/2)),
          ColSideColors = c("black", "blue", "cornflowerblue", "cyan", "aquamarine3", "yellow", "gold", "chocolate1", "darkorchid1", "lightpink1", "red"),
          RowSideColors = c("black", "blue", "cornflowerblue", "cyan", "aquamarine3", "yellow", "gold", "chocolate1", "darkorchid1", "lightpink1", "red"),
          cellnote = round(RUNX1_spearman, digits = 2), notecol = "black")
# ---- 6. Mutation data and RUNX1:008 vs RUNX1:009 ----
# merge exon fractions with mutation status by patient ID
mutation <- read.delim(file.path(data_dir, "mut_data_20230523.txt"), header = T)
merge_RM <- merge(RUNX1_ratio, mutation, by.x = "row.names", by.y = "patient")
merge_RM <- merge_RM[order(merge_RM$`RUNX1:010`),]
colnames(merge_RM)[1] <- "patient"
# scatter plots of RUNX1:008 vs RUNX1:009
ggplot(RUNX1_ratio, aes(`RUNX1:008`, `RUNX1:009`)) + geom_point()
ggplot(merge_RM, aes(`RUNX1:008`, `RUNX1:009`)) + geom_point()
# plot theme and scatter plot with linear fit
theme_dot <- theme(panel.border = element_blank(), axis.line = element_line(),
                   legend.title = element_blank(),
                   legend.text = element_text(colour="black", size=12),
                   legend.position = "none",
                   axis.text=element_text(colour="black", face="bold"),
                   axis.line.x = element_line(size=1),
                   axis.line.y = element_line(size=1),
                   axis.ticks=element_line(colour="black"),
                   axis.ticks.x=element_line(size=1),
                   axis.ticks.y=element_line(size=1),
                   axis.ticks.length=unit(.5, "cm"),
                   strip.background = element_blank(),
                   strip.text.x = element_text(colour="black", size=12, face="bold"),
                   strip.text.y = element_text(colour="black", size=12, face="bold"),
                   axis.title.x=element_text(colour="black", size=12, face="bold"),
                   axis.title.y=element_text(colour="black", size=12, face="bold"),
                   axis.text.x = element_text(size=12),
                   axis.text.y = element_text(size=12))
ggplot(merge_RM, aes(`RUNX1:008`, `RUNX1:009`)) + geom_point() +
  geom_smooth(method='lm', formula= y~x) +
  xlab("Fraction of read (exon 4, RUNX1A/B)") + ylab("Fraction of read (exon 3, RUNX1C)") +
  theme_bw() + theme_dot
# coordinates of exons 008 and 009
runx1_exon[runx1_exon$exon_number %in% c("RUNX1:008","RUNX1:009"), ]
# ---- 7. Mutation association (Fisher's exact test) ----
fisher_writer <- function(x){
  fisher_table <- as.data.frame(matrix(nrow = 4*45, ncol = 5))
  colnames(fisher_table) <- c("expression", "status", "isoform", "mutation", "count")
  fisher_table$expression <- rep(rep(c("low", "high"), each = 2), 45)
  fisher_table$status <- rep(rep(c("wt", "mut"), 2), 45)
  fisher_table$isoform <- x
  for (i in 1:45) {
    median <- apply(merge_RM[x], 2, median)[1]
    fisher_table[(i-1)*4+1, 4] <- colnames(merge_RM[12+i])
    fisher_table[(i-1)*4+2, 4] <- colnames(merge_RM[12+i])
    fisher_table[(i-1)*4+3, 4] <- colnames(merge_RM[12+i])
    fisher_table[(i-1)*4+4, 4] <- colnames(merge_RM[12+i])
    fisher_table[(i-1)*4+1, 5] <- table(subset(merge_RM, merge_RM[x]<median)[12+i])[1]
    fisher_table[(i-1)*4+2, 5] <- table(subset(merge_RM, merge_RM[x]<median)[12+i])[2]
    fisher_table[(i-1)*4+3, 5] <- table(subset(merge_RM, merge_RM[x]>median)[12+i])[1]
    fisher_table[(i-1)*4+4, 5] <- table(subset(merge_RM, merge_RM[x]>median)[12+i])[2]
  }
  fisher_table["count"][is.na(fisher_table["count"])] <- 0
  return(fisher_table)
}
# count tables for all 11 exon bins
RUNX1.001 <- fisher_writer("RUNX1:001")
RUNX1.002 <- fisher_writer("RUNX1:002")
RUNX1.003 <- fisher_writer("RUNX1:003")
RUNX1.004 <- fisher_writer("RUNX1:004")
RUNX1.005 <- fisher_writer("RUNX1:005")
RUNX1.006 <- fisher_writer("RUNX1:006")
RUNX1.007 <- fisher_writer("RUNX1:007")
RUNX1.008 <- fisher_writer("RUNX1:008")
RUNX1.009 <- fisher_writer("RUNX1:009")
RUNX1.010 <- fisher_writer("RUNX1:010")
RUNX1.011 <- fisher_writer("RUNX1:011")
RUNX1_all <- list(RUNX1.001, RUNX1.002, RUNX1.003, RUNX1.004, RUNX1.005, RUNX1.006, RUNX1.007, RUNX1.008, RUNX1.009,
                  RUNX1.010, RUNX1.011)
names(RUNX1_all) <- list("RUNX1.001", "RUNX1.002", "RUNX1.003", "RUNX1.004", "RUNX1.005", "RUNX1.006", "RUNX1.007",
                         "RUNX1.008", "RUNX1.009", "RUNX1.010",
                         "RUNX1.011")
mutation_list <- RUNX1.001[!duplicated(RUNX1.001$mutation), 4]
# two-sided Fisher's exact test for one exon bin and one mutation
fisher_calculator <- function(df, gene){
  df_sub <- subset(df, mutation == gene)
  mat <- as.data.frame(matrix(nrow = 2, ncol = 2))
  colnames(mat) <- c("low", "high")
  row.names(mat) <- c("wt", "mut")
  mat[, 1] <- df_sub[1:2, 5]
  mat[, 2] <- df_sub[3:4, 5]
  p.value <- fisher.test(mat, alternative = "two.sided")$p.value
}
# p-values: 11 exon bins x 45 mutations
exon_mutation <- as.data.frame(matrix(nrow = 11, ncol = 45))
colnames(exon_mutation) <- mutation_list
row.names(exon_mutation) <- colnames(merge_RM)[2:12]
for (i in 1:11){
  for (j in 1:45){
    exon_mutation[i, j] <- fisher_calculator(RUNX1_all[[i]], mutation_list[j])
  }
}
# Benjamini-Hochberg FDR
exon_mutation_long <- exon_mutation
exon_mutation_long$isoform <- row.names(exon_mutation_long)
exon_mutation_long <- exon_mutation_long[, c(46,1:45)]
exon_mutation_long <- reshape2::melt(exon_mutation_long)
colnames(exon_mutation_long) <- c("isoform", "mutation", "p.value")
exon_mutation_long$fdr <- p.adjust(exon_mutation_long$p.value, method = "BH", n = nrow(exon_mutation_long))
# ---- 8. Significance heatmaps ----
exon_mutation_long$p_summary <- ""
exon_mutation_long$fdr_summary <- ""
# significance labels: * < 0.05, ** < 0.01, *** < 0.001
p_split <- function(df, n, newcol){
  library(dplyr)
  df0 <- subset(df, df[,n]>=0.05)
  df1 <- subset(df, df[,n]>=0.01&df[,n]<0.05)
  df2 <- subset(df, df[,n]>=0.001&df[,n]<0.01)
  df3 <- subset(df, df[,n]<0.001)
  df0[newcol] <- ""
  df1[newcol] <- "*"
  df2[newcol] <- "**"
  df3[newcol] <- "***"
  result <- rbind(df0, df1, df2, df3)
  return(result)
}
exon_mutation_long <- p_split(exon_mutation_long, 3, "p_summary")
exon_mutation_long <- p_split(exon_mutation_long, 4, "fdr_summary")
exon_pv <- reshape2::dcast(exon_mutation_long, mutation~isoform, value.var="p.value")
exon_ps <- reshape2::dcast(exon_mutation_long, mutation~isoform, value.var="p_summary")
exon_fv <- reshape2::dcast(exon_mutation_long, mutation~isoform, value.var="fdr")
exon_fs <- reshape2::dcast(exon_mutation_long, mutation~isoform, value.var="fdr_summary")
# heatmaps
colheatmap.p <- colorRampPalette(c("gray95", "black"))
colors.p <- seq(0, 15, length.out=201)
colheatmap.f <- colorRampPalette(c("gray95", "black"))
colors.f <- seq(0, 12, length.out=201)
heatmap.2(as.matrix(-log10(exon_pv[, 2:12])), trace = "none", margins = c(8,8), Rowv = TRUE, Colv = FALSE,
          dendrogram = "row", breaks = colors.p, col = colheatmap.p,
          ColSideColors = c("black", "blue", "cornflowerblue", "cyan", "aquamarine3", "yellow", "gold", "chocolate1", "darkorchid1", "lightpink1", "red"),
          cellnote = exon_ps[, 2:12], notecol = "cornflowerblue", notecex=2, labRow = as.character(exon_pv$mutation))
heatmap.2(as.matrix(-log10(exon_fv[, 2:12])), trace = "none", margins = c(8,8), Rowv = TRUE, Colv = FALSE,
          dendrogram = "row", breaks = colors.f, col = colheatmap.f,
          ColSideColors = c("black", "blue", "cornflowerblue", "cyan", "aquamarine3", "yellow", "gold", "chocolate1", "darkorchid1", "lightpink1", "red"),
          cellnote = exon_fs[, 2:12], notecol = "cornflowerblue", notecex=2, labRow = as.character(exon_fv$mutation))
# ---- 9. Mutation counts in low and high groups (bar plots) ----
# selected exons and mutations
example_exon.001 <- subset(RUNX1.001, mutation%in%c("RAS_all", "FLT3_all", "FLT3_ITD", "NPM1", "CEBPA_DM","GATA2", "DNMT3A"))
example_exon.003 <- subset(RUNX1.003, mutation%in%c("RAS_all", "FLT3_all", "FLT3_ITD", "NPM1", "CEBPA_DM","GATA2", "DNMT3A"))
example_exon.004 <- subset(RUNX1.004, mutation%in%c("RAS_all", "FLT3_all", "FLT3_ITD", "NPM1", "CEBPA_DM","GATA2", "DNMT3A"))
example_exon.008 <- subset(RUNX1.008, mutation%in%c("RAS_all", "FLT3_all", "FLT3_ITD", "NPM1", "CEBPA_DM","GATA2", "DNMT3A"))
example_exon.009 <- subset(RUNX1.009, mutation%in%c("RAS_all", "FLT3_all", "FLT3_ITD", "NPM1", "CEBPA_DM","GATA2", "DNMT3A"))
example_exon.010 <- subset(RUNX1.010, mutation%in%c("RAS_all", "FLT3_all", "FLT3_ITD", "NPM1", "CEBPA_DM","GATA2", "DNMT3A"))
example_all <- rbind(cbind(example_exon.001, exon="exon.001"),
                     cbind(example_exon.003, exon="exon.003"),
                     cbind(example_exon.004, exon="exon.004"),
                     cbind(example_exon.008, exon="exon.008"),
                     cbind(example_exon.009, exon="exon.009"),
                     cbind(example_exon.010, exon="exon.010"))
example_all$mutation <- gsub("RAS_all", "RAS_all", example_all$mutation)
example_all$mutation <- gsub("CEBPA_DM", "CEBPA_DM", example_all$mutation)
example_all$mutation <- gsub("FLT3_all", "FLT3_all", example_all$mutation)
example_all$mutation <- gsub("NPM1", "NPM1", example_all$mutation)
example_all$mutation <- gsub("FLT3_ITD", "FLT3_ITD", example_all$mutation)
example_all$mutation <- gsub("GATA2", "GATA2", example_all$mutation)
example_all$mutation <- gsub("DNMT3A", "DNMT3A", example_all$mutation)
# plot theme and bar plots
library(ggplot2)
pdf(file.path(results_dir, "RUNX1_example_ExonMutation.pdf"))
theme_ggplot <- theme(panel.border = element_blank(), axis.line = element_line(),
                      #panel.background=element_rect(colour="black", size=rel(2)),
                      legend.title = element_blank(),
                      legend.text = element_text(colour="black", size=12),
                      legend.position = "none",
                      axis.text=element_text(colour="black", face="bold"),
                      axis.line.x = element_line(size=1),
                      axis.line.y = element_line(size=1),
                      axis.ticks=element_line(colour="black"),
                      axis.ticks.x=element_line(size=1),
                      axis.ticks.y=element_line(size=1),
                      axis.ticks.length=unit(.5, "cm"),
                      strip.background = element_blank(),
                      strip.text.x = element_text(colour="black", size=12, face="bold"),
                      strip.text.y = element_text(colour="black", size=12, face="bold"),
                      axis.title.x=element_blank(),
                      axis.title.y=element_text(colour="black", size=12, face="bold"),
                      axis.text.x = element_text(size=12),
                      axis.text.y = element_text(size=12))
pdf(file.path(results_dir, "RUNX1_Exon_8,9,10_Mutation.pdf"), width = 8, height = 8)
ggplot(subset(example_all,exon%in%c("exon.008", "exon.009", "exon.010")), aes(expression, count, fill = status)) +
  facet_grid(rows = vars(exon), cols = vars(mutation)) +
  geom_col() + geom_text(aes(label = count), position = position_stack(vjust = 0.5)) +
  ylab("number of patients") +
  scale_fill_manual(values = c("wt"="cornflowerblue", "mut"="firebrick3")) +
  theme_bw() +
  theme_ggplot
dev.off()
pdf(file.path(results_dir, "RUNX1_Exon_1,3,4_Mutation.pdf"), width = 8, height = 8)
ggplot(subset(example_all,exon%in%c("exon.001", "exon.003", "exon.004")), aes(expression, count, fill = status)) +
  facet_grid(rows = vars(exon), cols = vars(mutation)) +
  geom_col() + geom_text(aes(label = count), position = position_stack(vjust = 0.5)) +
  ylab("number of patients") +
  scale_fill_manual(values = c("wt"="cornflowerblue", "mut"="firebrick3")) +
  theme_bw() +
  theme_ggplot
dev.off()
# exons 008 and 009 with FLT3_ITD, CEBPA_DM and GATA2
example_exon.008 <- subset(RUNX1.008, mutation %in% c("FLT3_ITD","CEBPA_DM", "GATA2"))
example_exon.009 <- subset(RUNX1.009, mutation %in% c("FLT3_ITD","CEBPA_DM", "GATA2"))
example_all <- rbind(
  cbind(example_exon.008, exon = "exon.008"),
  cbind(example_exon.009, exon = "exon.009")
)
example_all$mutation <- gsub("FLT3_ITD", "1.FLT3_ITD", example_all$mutation)
example_all$mutation <- gsub("CEBPA_DM", "2.CEBPA_DM", example_all$mutation)
example_all$mutation <- gsub("GATA2", "3.GATA2", example_all$mutation)
pdf(file.path(results_dir, "RUNX1_Exon_8,9_sig_Mutation.pdf"))
ggplot(subset(example_all, exon %in% c("exon.008", "exon.009")), aes(expression, count, fill = status)) +
  facet_grid(rows = vars(exon), cols = vars(mutation)) +
  geom_col() +
  geom_text(aes(label = count), position = position_stack(vjust = 0.5)) +
  ylab("number of patients") +
  scale_fill_manual(values = c("wt" = "cornflowerblue", "mut" = "firebrick3")) +
  theme_bw() +
  theme_ggplot
dev.off()
# ---- 10. Mutation status of patients ordered by exon fractions ----
# RUNX1:008, RUNX1:009 and FLT3_ITD, DNMT3A, CEBPA_DM, GATA2 status
rex_89 <- merge_RM[,c(9:10,14,16:17,32)]
# patients ordered by RUNX1:008 (P2), low to high
rex_89 <- rex_89[order(rex_89$`RUNX1:008`),]
colheatmap.exon <- colorRampPalette(c("blue", "gray95", "orange"))
colheatmap.mut <- c("black", "red")
colors.exon <- seq(-4, 4, length.out=201)
pdf(file.path(results_dir, "RUNX1_Exons8_mut_DNMT3A_CEBPA_DM.pdf"), width = 8, height = 8)
heatmap.2(as.matrix(rex_89[,4:5]), trace = "none", margins = c(18,14), Rowv = FALSE, Colv = FALSE,
          dendrogram = "none", col = colheatmap.mut, scale = "column", cexCol = 1)
dev.off()
pdf(file.path(results_dir, "RUNX1_Exons8_mut_DNMT3A_FLT3_ITD.pdf"), width = 8, height = 8)
heatmap.2(as.matrix(rex_89[,3:4]), trace = "none", margins = c(18,14), Rowv = FALSE, Colv = FALSE,
          dendrogram = "none", col = colheatmap.mut, scale = "column", cexCol = 1)
dev.off()
pdf(file.path(results_dir, "RUNX1_Exons8_mut_FLT3_ITD_DNMT3A_CEBPA_DM_GATA2.pdf"), width = 11, height = 8)
heatmap.2(as.matrix(rex_89[,3:6]), trace = "none", margins = c(12,14), Rowv = FALSE, Colv = FALSE,
          dendrogram = "none", col = colheatmap.mut, scale = "column", cexCol = 1,
          main = "Mutation distribution RUNX1:008/P2usage \n top = low , bottom = high")
dev.off()
# patients ordered by RUNX1:009 (P1), low to high
rex_89 <- rex_89[order(rex_89$`RUNX1:009`),]
pdf(file.path(results_dir, "RUNX1_Exons9_mut_DNMT3A_CEBPA_DM.pdf"), width = 11, height = 8)
heatmap.2(as.matrix(rex_89[,3:6]), trace = "none", margins = c(12,14), Rowv = FALSE, Colv = FALSE,
          dendrogram = "none", col = colheatmap.mut, scale = "column", cexCol = 1,
          "Mutation distribution RUNX1:009/P1 usage \n top = low , bottom = high")
dev.off()
# CEBPA_DM status vs RUNX1:008 fraction
ggplot(rex_89, aes(factor(CEBPA_DM), `RUNX1:008`)) + geom_boxplot()
# all exons with DNMT3A, CEBPA_DM, KIT and TET2 status
rex_all <- merge_RM[,c(1:12,16:17, 21, 24)]
pdf(file.path(results_dir, "RUNX1_Exons_mut_DNMT3A_CEBPA_DM.pdf"), width = 8, height = 8)
heatmap.2(as.matrix(rex_all[,13:14]), trace = "none", margins = c(18,14), Rowv = FALSE, Colv = FALSE,
          dendrogram = "none", col = colheatmap.exon, breaks = colors.exon, scale = "column", cexCol = 1)
dev.off()
pdf(file.path(results_dir, "RUNX1_Exons_mut_KIT_TET2_DM.pdf"), width = 8, height = 8)
heatmap.2(as.matrix(rex_all[,15:16]), trace = "none", margins = c(15,12), Rowv = FALSE, Colv = FALSE,
          dendrogram = "none", col = colheatmap.mut, scale = "column")
dev.off()
# binary colour scale (grey = wt, red = mut)
heatmap.2(as.matrix(rex_89[,3:4]),trace="none", margins = c(18,15), Rowv=FALSE, Colv=FALSE,
          dendrogram="none", scale="none",col=c("grey90","red"),breaks=c(-0.5,0.5,1.5))
# ---- 11. Clinical data ----
clinical <- read.delim(file.path(data_dir, "ClinicalFollowup_2023-06-28.txt"), header = T)
merge_RM_clinical <- merge(clinical, merge_RM, by.x = "label", by.y = "patient")
merge_RM_clinical$label2 <- NULL
colnames(merge_RM_clinical)[1] <- "patient"
pdf(file.path(results_dir, "RUNX1_Clinical_analysis.pdf"), width = 8, height = 8)
ggplot(merge_RM_clinical, aes(ELN, `RUNX1:008`)) + geom_boxplot()
dev.off()
# ---- 12. RUNX1 gene model (ggplot2) ----
library(ggplot2)
library(scales) # Mb axis labels
# exon coordinates (hg19, chr21)
runx1_exon <- data.frame(
  exon_number = c("RUNX1:001", "RUNX1:002", "RUNX1:003", "RUNX1:004", "RUNX1:005", "RUNX1:006", "RUNX1:007",
                  "RUNX1:008", "RUNX1:009", "RUNX1:010", "RUNX1:011"),
  start = c(36160098, 36171598, 36193574, 36206707, 36231771, 36252854, 36259140, 36259394, 36265222, 36421139, 36421465),
  end = c(36164907, 36171759, 36193993, 36206898, 36231875, 36253010, 36259393, 36260987, 36265260, 36421255, 36421595))
runx1_exon$Y_base <- 10
runx1_exon$Bin_Type <- factor(ifelse(runx1_exon$exon_number %in% c("RUNX1:011", "RUNX1:010", "RUNX1:009"), "Distal P1 Unique (RUNX1c 5')",
                                     ifelse(runx1_exon$exon_number == "RUNX1:008", "Proximal P2 Starter (RUNX1a/b 5')",
                                            ifelse(runx1_exon$exon_number == "RUNX1:001", "3' Full-Length Ext (RUNX1b/c)", "Common Coding Exons"))),
                              levels = c("Distal P1 Unique (RUNX1c 5')", "Proximal P2 Starter (RUNX1a/b 5')", "Common Coding Exons", "3' Full-Length Ext (RUNX1b/c)"))
# colours for the exon classes
type_colors <- c("#D55E00", "#009E73", "#0072B2", "#56B4E9")
pdf(file.path(results_dir, "RUNX1_Gene_Model.pdf"), width = 14, height = 8)
# exon track, transcript models and promoter positions
ggplot(runx1_exon) +
  geom_rect(aes(xmin=start, xmax=end, ymin=Y_base-0.5, ymax=Y_base+0.5, fill=Bin_Type), size=0.2, color="black") +
  geom_rect(aes(xmin=start, xmax=end, ymin=6.7, ymax=7.3), data=subset(runx1_exon, exon_number != "RUNX1:008"), fill="black", color="black", size=0.1) +
  # RUNX1b (P2): bins 008-001
  geom_rect(aes(xmin=start, xmax=end, ymin=4.7, ymax=5.3), data=subset(runx1_exon, !exon_number %in% c("RUNX1:011", "RUNX1:010", "RUNX1:009")), fill="black", color="black", size=0.1) +
  # RUNX1a (P2): bins 008-003
  geom_rect(aes(xmin=start, xmax=end, ymin=2.7, ymax=3.3), data=subset(runx1_exon, !exon_number %in% c("RUNX1:011", "RUNX1:010", "RUNX1:009", "RUNX1:001", "RUNX1:002")), fill="black", color="black", size=0.1) +
  # exon names
  geom_text(aes(x=(start+end)/2, y=10.8, label=exon_number), size=3.5, color="red", fontface="bold", angle=45, hjust=0) +
  # P1 and P2 promoter positions
  annotate("segment", x=36421595, xend=36421595, y=10.6, yend=11.1, size=1.5, color="#D55E00") +
  annotate("text", x=36421595, y=11.4, label="Distal P1 Promoter", size=4, fontface="bold", color="#D55E00") +
  annotate("segment", x=36260987, xend=36260987, y=10.6, yend=11.1, size=1.5, color="#009E73") +
  annotate("text", x=36260987, y=11.4, label="Proximal P2 Promoter", size=4, fontface="bold", color="#009E73") +
  annotate("text", x=36450000, y=7, label="RUNX1c ", size=3.5, fontface="bold.italic", hjust=0) +
  annotate("text", x=36450000, y=5, label="RUNX1b ", size=3.5, fontface="bold.italic", hjust=0) +
  annotate("text", x=36450000, y=3, label="RUNX1a ", size=3.5, fontface="bold.italic", hjust=0) +
  # gene direction (minus strand)
  annotate("text", x=36160000, y=12.1, label="<--- RUNX1 gene (Minus Strand) <---", size=3.5, fontface="italic", hjust=0) +
  # reversed for the minus strand direction
  scale_x_reverse(labels = scales::label_number(scale = 1e-6, suffix = " Mb"),
                  limits = c(36450000, 36150000),
                  breaks = seq(36150000, 36450000, 50000)) +
  # labels and theme
  labs(x = "Chromosome 21 Position (GRCh37/hg19)", y = "", title = "Custom RUNX1 Gene Model from DEXSeq Exon Bins") +
  scale_fill_manual(values = type_colors, name="DEXSeq Bin Biological Classification") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(),
        axis.text.y = element_blank(), # hide y-axis
        axis.ticks.y = element_blank(),
        plot.title = element_text(hjust = 0.5, face="bold", size=16),
        legend.position = "bottom")
dev.off()
# ---- 13. RUNX1 transcript model (Gviz) ----
library(Gviz)
bins <- data.frame(
  bin = paste0("RUNX1:0", sprintf("%02d", 1:11)),
  start = c(36160098, 36171598, 36193574, 36206707, 36231771, 36252854, 36259140, 36259394, 36265222, 36421139, 36421465),
  end = c(36164907, 36171759, 36193993, 36206898, 36231875, 36253010, 36259393, 36260987, 36265260, 36421255, 36421595))
isoform_list <- list(
  "1_All_DEXSeq_Bins" = 1:11, # all exon bins
  "2_RUNX1c_(Distal_P1_Full)" = c(11, 10, 9, 7, 6, 5, 4, 3, 2, 1), # P1, without 008
  "3_RUNX1b_(Proximal_P2_Full)" = c(8, 7, 6, 5, 4, 3, 2, 1), # P2, without 009-011
  "4_RUNX1a_(Proximal_P2_Trunc)" = c(8, 7, 6, 5, 4, 3) # P2, bins 008-003
)
model_data <- data.frame()
for (iso_name in names(isoform_list)) {
  idx <- isoform_list[[iso_name]]
  temp_df <- data.frame(
    chromosome = "chr21",
    start = bins$start[idx],
    end = bins$end[idx],
    width = bins$end[idx] - bins$start[idx] + 1,
    strand = "-",
    feature = "exon",
    gene = "RUNX1",
    exon = bins$bin[idx],
    transcript = iso_name,
    symbol = "RUNX1")
  model_data <- rbind(model_data, temp_df)}
axisTrack <- GenomeAxisTrack(add53 = TRUE, add35 = TRUE, labelPos = "above")
geneTrack <- GeneRegionTrack( model_data, genome = "hg19", chromosome = "chr21", name = "RUNX1 Isoforms",
                              transcriptAnnotation = "transcript", # transcript names
                              background.title = "darkblue", # track title background
                              fill = "#0072B2", # exon colour
                              col = "black", # exon border
                              col.line = "darkgrey", # intron colour
                              lwd = 1.5, # intron line width
                              shape = "box", # exon shape
                              collapseTranscripts = FALSE # one row per transcript
)
# save to PDF
pdf(file.path(results_dir, "RUNX1_Gviz_Transcript_Model.pdf"), width = 14, height = 6)
plotTracks(
  list(axisTrack, geneTrack),
  from = 36150000,
  to = 36450000,
  reverseStrand = TRUE, # 5' on the left
  main = "RUNX1 Gene Model from DEXSeq Bins",
  cex.main = 1.5)
dev.off()
# ---- 14. Exon-bin expression of samples 1299 and 1316 (Gviz) ----
library(Gviz)
library(GenomicRanges)
# RPK values of the two samples
patient_data <- data.frame(
  start = bins$start,
  end = bins$end,
  Patient_A = table_RUNX1_rpk$`1299_180403_A00383_0007_AH7TCCDMXX`,
  Patient_B = table_RUNX1_rpk$`1316_180403_A00383_0007_AH7TCCDMXX`
)
# genomic ranges with RPK values
expr_ranges <- GRanges(
  seqnames = "chr21",
  ranges = IRanges(start = patient_data$start, end = patient_data$end),
  Patient_A = patient_data$Patient_A,
  Patient_B = patient_data$Patient_B
)
dTrack <- DataTrack(
  expr_ranges,
  name = "Normalized Expression (RPK)",
  type = c("a", "p"), # lines and points
  col = c("blue", "red"), # sample 1299 blue, sample 1316 red
  legend = TRUE,
  lwd = 2,
  groups = c("Patient 1299", "Patient 1316")
)
pdf(file.path(results_dir, "RUNX1_Expression_and_Model_Fixed.pdf"), width = 14, height = 8)
plotTracks(
  list(axisTrack, dTrack, geneTrack),
  from = 36150000,
  to = 36450000,
  reverseStrand = TRUE,
  main = "RUNX1 Differential Exon expression: Patient 1299 vs 1316",
  cex.main = 1.5,
  sizes = c(1, 4, 3) # relative track heights
)
dev.off()
# ---- 15. Compressed RUNX1 exon-bin model (ggplot2) ----
library(dplyr)
library(ggplot2)
runx1_exon <- data.frame(
  exon_number = c("RUNX1:001","RUNX1:002","RUNX1:003","RUNX1:004","RUNX1:005","RUNX1:006","RUNX1:007","RUNX1:008","RUNX1:009","RUNX1:010","RUNX1:011"),
  start = c(36160098,36171598,36193574,36206707,36231771,36252854,36259140,36259394,36265222,36421139,36421465),
  end = c(36164907,36171759,36193993,36206898,36231875,36253010,36259393,36260987,36265260,36421255,36421595))
runx1_exon <- runx1_exon %>%
  mutate(length_bp = end - start + 1) %>% # use end - start for BED (0-based) coordinates
  mutate( bin_type = case_when(
    exon_number %in% c("RUNX1:011","RUNX1:010","RUNX1:009") ~ "P1-specific exons",
    exon_number == "RUNX1:008" ~ "P2-start exons",
    exon_number == "RUNX1:001" ~ "3' extension",
    TRUE ~ "Common coding"
  )
  ) %>%
  arrange(desc(start)) # minus strand: 5' to 3' from left to right
compress_minus_strand <- function(df, min_exon_width = 1.2, min_gap = 0.5, gap_scale = 0.22) {
  df <- df %>% arrange(desc(start))
  xmin <- xmax <- numeric(nrow(df))
  cursor <- 0
  for (i in seq_len(nrow(df))) {
    exon_w <- max(min_exon_width, log10(df$length_bp[i] + 1))
    xmin[i] <- cursor
    xmax[i] <- cursor + exon_w
    if (i < nrow(df)) {
      genomic_gap <- df$start[i] - df$end[i + 1]
      gap_w <- max(min_gap, log10(genomic_gap + 1) * gap_scale)
      cursor <- xmax[i] + gap_w
    }
  }
  df$xmin <- xmin
  df$xmax <- xmax
  df$xmid <- (xmin + xmax) / 2
  df
}
plot_bins <- compress_minus_strand(runx1_exon)
tx_map <- bind_rows(
  data.frame(transcript = "RUNX1c", exon_number = c("RUNX1:011","RUNX1:010","RUNX1:009","RUNX1:007","RUNX1:006","RUNX1:005", "RUNX1:004","RUNX1:003","RUNX1:002","RUNX1:001")),
  data.frame(transcript = "RUNX1b", exon_number = c("RUNX1:008","RUNX1:007","RUNX1:006","RUNX1:005","RUNX1:004","RUNX1:003","RUNX1:002","RUNX1:001")),
  data.frame(transcript = "RUNX1a", exon_number = c("RUNX1:008","RUNX1:007","RUNX1:006","RUNX1:005","RUNX1:004","RUNX1:003")))
tx_df <- tx_map %>%
  left_join(plot_bins, by = "exon_number") %>%
  mutate(transcript = factor(transcript, levels = c("RUNX1c","RUNX1b","RUNX1a")),
         y = c(RUNX1c = 3, RUNX1b = 2, RUNX1a = 1)[as.character(transcript)])
tx_connectors <- tx_df %>%
  arrange(transcript, desc(start)) %>%
  group_by(transcript) %>%
  mutate(next_xmin = lead(xmin),
         next_y = lead(y)) %>%
  filter(!is.na(next_xmin))
bin_track <- plot_bins %>% mutate(y = 4)
tss_df <- plot_bins %>%
  filter(exon_number %in% c("RUNX1:011","RUNX1:008")) %>%
  mutate(label = c("P1- Distal", "P2- Proximal"))
# plot
pal <- c( "P1-specific exons" = "#D55E00", "P2-start exons" = "#009E73", "Common coding" = "#0072B2", "3' extension" = "#56B4E9")
p <- ggplot() +
  # transcript connector lines
  geom_segment(data = tx_connectors, aes(x = xmax, xend = next_xmin, y = y, yend = y), linewidth = 0.5, colour = "grey35") +
  geom_rect(data = tx_df,
            aes(xmin = xmin, xmax = xmax, ymin = y - 0.18, ymax = y + 0.18, fill = bin_type),
            colour = "black", linewidth = 0.25) +
  geom_rect(data = bin_track,
            aes(xmin = xmin, xmax = xmax, ymin = y - 0.25, ymax = y + 0.25, fill = bin_type),
            colour = "black", linewidth = 0.3) +
  geom_text(data = bin_track, aes(x = xmid, y = 4.38, label = sub("RUNX1:0", "", exon_number)), size = 3, fontface = "bold") +
  geom_segment(data = tss_df, aes(x = xmid, xend = xmid, y = 4.35, yend = 4.85), linetype = "dashed", linewidth = 0.5) +
  geom_text(data = tss_df, aes(x = xmid, y = 5.0, label = label), size = 3.2, fontface = "bold", vjust = 0) +
  annotate("text", x = -1.5, y = 4, label = "DEXSeq bins", hjust = 1, fontface = "bold") +
  annotate("text", x = -1.5, y = 3, label = "RUNX1c", hjust = 1, fontface = "bold.italic") +
  annotate("text", x = -1.5, y = 2, label = "RUNX1b", hjust = 1, fontface = "bold.italic") +
  annotate("text", x = -1.5, y = 1, label = "RUNX1a", hjust = 1, fontface = "bold.italic") +
  scale_fill_manual(values = pal, name = "Bin class") +
  coord_cartesian(clip = "off") + labs( title = "RUNX1 Exon bin model", x = NULL, y = NULL) + theme_minimal(base_size = 12) +
  theme( panel.grid = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), legend.position = "bottom", plot.margin = margin(12, 30, 12, 80))
ggsave(file.path(results_dir, "RUNX1_gene_model_compressed.pdf"), p, width = 11, height = 5.5)
p
# ---- 16. Mean exon-bin expression across patients (Gviz) ----
# bar chart
library(Gviz)
library(GenomicRanges)
# mean RPK of each exon bin across all samples (column 1 is the bin ID)
average_expression <- rowMeans(table_RUNX1_rpk[, -1], na.rm = TRUE)
patient_data <- data.frame(
  start = bins$start,
  end = bins$end,
  Average_RPK = average_expression)
expr_ranges <- GRanges(
  seqnames = "chr21",
  ranges = IRanges(start = patient_data$start, end = patient_data$end),
  Average = patient_data$Average_RPK)
dTrack <- DataTrack( expr_ranges,
                     name = "Mean Expression (RPK)",
                     type = "histogram",
                     fill.histogram = "grey", # bar colour
                     col.histogram = "darkgrey", # bar border
                     lwd = 10, # border width
                     ylim = c(0, max(patient_data$Average_RPK) * 1.1) # y-axis limit
)
pdf(file.path(results_dir, "RUNX1_Average_Expression_BarChart.pdf"), width = 14, height = 8)
plotTracks(
  list(axisTrack, dTrack, geneTrack),
  from = 36150000,
  to = 36450000,
  reverseStrand = TRUE,
  main = "RUNX1 Average Exon Expression Across All Patients",
  cex.main = 1.5,
  sizes = c(1, 4, 3) # relative track heights
)
dev.off()
# histogram
library(Gviz)
library(GenomicRanges)
average_expression <- rowMeans(table_RUNX1_rpk[, -1], na.rm = TRUE)
expr_ranges <- GRanges(
  seqnames = "chr21",
  ranges = IRanges(start = bins$start, end = bins$end))
mcols(expr_ranges) <- average_expression
geneTrack <- GeneRegionTrack( model_data, genome = "hg19", chromosome = "chr21", name = "RUNX1 Isoforms",
                              transcriptAnnotation = "transcript", # transcript names
                              background.title = "darkblue", # track title background
                              fill = "#0072B2", # exon colour
                              col = "black", # exon border
                              col.line = "darkgrey", # intron colour
                              lwd = 1, # intron line width
                              shape = "box", # exon shape
                              collapseTranscripts = FALSE # one row per transcript
)
dTrack <- DataTrack(
  expr_ranges,
  name = "Average Expression (RPK)",
  type = "histogram",
  fill.histogram = "grey", # bar colour
  col.histogram = "darkgrey", # bar border
  lwd = 3, # border width
  ylim = c(0, max(average_expression) * 1.1) # y-axis limit
)
pdf(file.path(results_dir, "RUNX1_Average_Expression_histogram.pdf"), width = 14, height = 8)
plotTracks(
  list(axisTrack, dTrack, geneTrack),
  from = 36150000,
  to = 36450000,
  reverseStrand = TRUE,
  main = "RUNX1 Average Exon Expression Across All Patients",
  cex.main = 3,
  sizes = c(1, 4, 3) # relative track heights
)
dev.off()
