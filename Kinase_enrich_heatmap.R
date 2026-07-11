data_q <- read.csv('../data/Phosphosite_Mfuzz_KS/KS_Cluster_pvalue.csv')
library(Mfuzz)
library(dplyr)
library(ggsci)
library(scales)
library(ggvenn)
library(ggpubr)
library(scales)
library(DescTools)
library(ComplexHeatmap)
library(dendextend)
library(RColorBrewer)
library(circlize)
library(openxlsx)
library(stringr)
data_q <- read.csv('../data/Phosphosite_Mfuzz_KS/KS_Cluster_pvalue.csv',
                   check.names = F, stringsAsFactors = F)
rownames(data_q) <- data_q$Kinase


data_e <- read.csv('../data/Phosphosite_Mfuzz_KS/KS_Cluster_Enrichment.csv',
                   check.names = F, stringsAsFactors = F)
rownames(data_e) <- data_e$Kinase


ks <- read.xlsx('../data/Phosphosite_Mfuzz_KS/KS_Cluster_pvalue_select.xlsx', sheet = 2)$Kinase


df_e <- data_e[which(data_e$Kinase %in% ks), c(2:7)]
df_q <- data_q[which(data_q$Kinase %in% ks), c(2:7)]
df_e <- log2(df_e)


df_q[df_q <= 0.001] <- '***'
df_q[df_q <= 0.01 & df_q > 0.001] <- '**'
df_q[df_q < 0.05 & df_q > 0.01] <- '*'
df_q[df_q >= 0.05] <- ''
df_q[is.na(df_q)] <- ''


rownames(df_e) <- sapply(strsplit(rownames(df_e), "/"), function(x) tail(x, 1))


library(ComplexHeatmap)
hmcol<- rev(colorRampPalette(brewer.pal(9,"RdBu"))(100))


pdf(file = '../data/Phosphosite_Mfuzz_KS/KS_Cluster_Enrichment_Heatmap.pdf',
    width = 10, height =18)
Heatmap(df_e, 
        name = 'Enrichment',
        cluster_columns = F, 
        show_row_dend = F,
        colorRamp2(seq(-2,2,length.out=100), hmcol),
        # colorRamp2(seq(-1.5,1.5,length.out=100), hmcol),
        cell_fun = function(j, i, x, y, w, h, col) { # add text to each grid
          grid.text(df_q[i, j], x, y)
        })
dev.off()

