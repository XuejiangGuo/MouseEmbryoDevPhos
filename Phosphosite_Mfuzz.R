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
library(CONSTANd)
library(stringr)



npg <- pal_npg()(10)
colmap <- c(npg[1],npg[2],"#808080")


set.seed(1234)

rawdata <- read.csv('../data/Phosphosite_data/Phosphosite_Diffanalysis(p.adjust0.05_fc2).csv',
                    check.names = F, stringsAsFactors = F)
rownames(rawdata) <- rawdata$PhosphositeID

an_col <- read.csv('../data/Rawdata/an_col.csv')
an_col$Type = factor(an_col$Type, levels = unique((an_col$Type)))
an_col = an_col[order(an_col$Type), ]

unique(an_col$Type)



data <- rawdata[which(rawdata$Diff == 'YES'),
                paste0(unique(an_col$Type), '_mean')]



for (cluster_num in 4:10){
  mfuzz_class <- new('ExpressionSet',exprs = as.matrix(data))
  
  mfuzz_class <- standardise(mfuzz_class)
  
  mfuzz_cluster <- mfuzz(mfuzz_class,
                         c = cluster_num, 
                         m = mestimate(mfuzz_class))
  
  mfuzz.plot(mfuzz_class,mfuzz_cluster,mfrow=c(2,5),
             new.window=FALSE,min.mem=0.35,
             time.labels = unique(an_col$Type))
  
  pdf(sprintf('../data/Phosphosite_Mfuzz/Phosphosite_Mfuzz%d.pdf', 
              cluster_num), 
      height = 8, width = 12)
  mfuzz.plot(mfuzz_class,mfuzz_cluster,mfrow=c(2,5),
             new.window=FALSE,min.mem=0.35,
             time.labels = unique(an_col$Type))
  dev.off()
  
}

cluster_num <- 6

mfuzz_class <- new('ExpressionSet',exprs = as.matrix(data))

mfuzz_class <- standardise(mfuzz_class)

mfuzz_cluster <- mfuzz(mfuzz_class,
                       c = cluster_num, 
                       m = mestimate(mfuzz_class))

mfuzz.plot(mfuzz_class,mfuzz_cluster,mfrow=c(2,3),
           new.window=FALSE,min.mem=0.35,
           time.labels = unique(an_col$Type))


saveRDS(mfuzz_cluster, file = "../data/Phosphosite_Mfuzz/Phosphosite_mfuzz_cluster.rds")
mfuzz_cluster <- readRDS("../data/Phosphosite_Mfuzz/Phosphosite_mfuzz_cluster.rds")



pdf('../data/Phosphosite_Mfuzz/Phosphosite_Mfuzz.pdf', 
    height = 8, width = 12)
mfuzz.plot(mfuzz_class,mfuzz_cluster,mfrow=c(2,3),
           new.window=FALSE,min.mem=0.35,
           time.labels = unique(an_col$Type))
dev.off()


pdf('../data/Phosphosite_Mfuzz/Phosphosite_Mfuzz_WithLine.pdf', 
    height = 8, width = 12)
expr_matrix <- exprs(mfuzz_class)
clusters <- mfuzz_cluster$cluster

par(mfrow=c(2, 3))  # 设置 2x3 网格布局

# 绘制每个聚类图，并叠加均值曲线
for (i in 1:max(clusters)) {
  # 获取属于当前聚类的样本
  cluster_data <- expr_matrix[clusters == i, ]
  
  # 计算该聚类的均值曲线
  mean_curve <- colMeans(cluster_data)
  
  # 绘制聚类的样本曲线
  matplot(t(cluster_data), type="l", lty=1, col=rainbow(nrow(cluster_data)),
          xlab="Time", ylab="Expression", main=paste("Cluster", i))
  
  # 在当前的图形中添加黑色粗线表示均值曲线
  lines(mean_curve, col="black", lwd=2)  # lwd=2 表示线的粗细
}

dev.off()



MC <- data.frame(Mfuzz_cluster = mfuzz_cluster[["cluster"]])
MC$PhosphositeID <- rownames(MC)

rawdata$Mfuzz_cluster = 'NO'
for (i in sort(unique(MC$Mfuzz_cluster))) {
  rawdata[which(rawdata$Diff == 'YES'& 
    rawdata$PhosphositeID %in% 
      MC[which(MC$Mfuzz_cluster == i), 'PhosphositeID']), 'Mfuzz_cluster'] = paste0('Cluster', i)
}

table(rawdata$Mfuzz_cluster)

write.csv(rawdata,file = '../data/Phosphosite_data/Phosphosite_Diffanalysis(p.adjust0.05_fc2).csv',
          row.names = F)




######################heatmap##################################
rawdata <- read.csv('../data/Phosphosite_data/Phosphosite_Diffanalysis(p.adjust0.05_fc1.5).csv',
                    check.names = F, stringsAsFactors = F)
rownames(rawdata) <- rawdata$PhosphositeID



table(rawdata$Mfuzz_cluster)


df <- rawdata[which(rawdata$Diff == 'YES'),]


df$Cluster <- df$Mfuzz_cluster
df = df[order(df$Cluster),]
dfexprs <- df[,an_col$Sample_id]
dfscal = t(scale(t(dfexprs)))


col_p<- pal_npg("nrc")(length(unique(an_col$Type)))
names(col_p) <- unique(an_col$Type)

ha_col = HeatmapAnnotation(df = data.frame(Type=an_col$Type), 
                           col = list(Type = col_p))


row_p <- pal_nejm()(length(unique(df$Cluster)))

names(row_p) <- unique(df$Cluster)

# cluster <- data.frame(Cluster =an_row$Cluster)
# cluster$Cluster <- factor(cluster$Cluster, levels = unique(cluster$Cluster))

an_row <- df[,c('PhosphositeID', 'Cluster')]
ha_row <- rowAnnotation(df = data.frame(Cluster =an_row$Cluster), 
                        col = list(Cluster = row_p))

hmcol<- rev(colorRampPalette(brewer.pal(11,"RdBu"))(100))


hp1 <- Heatmap(as.matrix(dfscal),
               name = "Z-score",
               # column_title ='Heatmap',
               # column_title_gp = gpar(fontsize = 18, fontface = "bold"),
               border = TRUE,
               clustering_distance_rows= "euclidean",
               clustering_method_rows = "complete",
               colorRamp2(seq(-2,2,length.out=100), hmcol),
               # col = circlize::colorRamp2(c(-2, 0, 2), c("#4DBBD5B2","white", "#DC0000B2")),
               # row_split = 6,
               # row_title = "C%s",
               cluster_row_slices = F, 
               cluster_rows = T,
               show_column_dend = F,
               show_column_names = F,
               show_row_names = F,
               show_row_dend = F,
               column_order = colnames(dfscal),
               row_split = df$Cluster,
               column_split = an_col$Type,
               row_dend_gp = gpar(col = "black"),
               row_names_gp = gpar(fontsize=6, col = "black"),
               top_annotation = ha_col,
               left_annotation = ha_row
               # right_annotation = ha_row
)
ht1 <- draw(hp1)


pdf(file = '../data/Phosphosite_Mfuzz/Phosphosite_Mfuzz_heatmap.pdf',
    width = 8, height = 10)
ht1 <- draw(hp1)
dev.off()


# write.csv(rawdata,file = '../data/Phosphosite_data/Phosphosite_Diffanalysis(p.adjust0.05_fc1.5).csv',
#           row.names = F)



