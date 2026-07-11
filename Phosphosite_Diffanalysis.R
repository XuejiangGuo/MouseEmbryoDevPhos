library(dplyr)
library(openxlsx)
library(ggplot2)
library(ggsci)
library(stringr)
library(ggridges)
library(corrplot)
library(hrbrthemes)
library(DescTools)
library(ComplexHeatmap)
library(dendextend)
library(RColorBrewer)
library(circlize)

#############phos########################
rawdata <- read.csv('../data/Rawdata/Phospho (STY)Sitesannotation.txt', sep='\t',
                    check.names = F,stringsAsFactors = F)

an_col <- read.csv('../data/Rawdata/an_col.csv')
Types <- unique(an_col$Type)
an_col$Type <- factor(an_col$Type, levels = Types)



IMF_id <- c("Protein.ISOID", "ENSEMBL", 
            "ENTREZID", "SYMBOL", "GENENAME",
            'Proteins',	'Positions within proteins',
            'Localization prob', 'Score diff',
            'PEP','Score', 'Delta score',
            'Number of Phospho (STY)',
            'Sequence window', 'Amino acid', 'Position',
            'Positions','id')


class_p <- function(rawdata, an_col, i){
  RIC_id <- sprintf('%s___%d', an_col$Channle_id, i)
  
  data <- rawdata[which(rawdata$`Potential contaminant` != '+' &
                          rawdata$Reverse != '+' & 
                          rawdata$`Localization prob` >= 0.75 &
                          apply(rawdata[,RIC_id], 1, sum) != 0), ]
  
  exprs <- data[, RIC_id]
  colnames(exprs) <- an_col$Sample_id
  an_col$Type = factor(an_col$Type, levels = unique((an_col$Type)))
  an_col = an_col[order(an_col$Type), ]
  exprs = exprs[, an_col$Sample_id]
  imf <- data[, IMF_id]
  imf$Class_P <- i
  output<- cbind(imf, exprs)
}


d1 <- class_p(rawdata, an_col, 1)
d2 <- class_p(rawdata, an_col, 2) 
d3 <- class_p(rawdata, an_col, 3) 

output <- rbind(d1, d2, d3)
names(output)[names(output) == 'Protein.ISOID'] <- 'ProteinID'

write.csv(output, '../data/Rawdata/Phosphosites.csv', row.names = F)



###########################Diff################################
rawdata <- read.csv('../data/Rawdata/Phosphosites_map.csv',
                    stringsAsFactors = F,check.names = F)

an_col <- read.csv('../data/Rawdata/an_col.csv')
Types <- unique(an_col$Type)
an_col$Type <- factor(an_col$Type, levels = Types)

exprs <- rawdata[ ,an_col$Sample_id]


###########################Diff################################


getmean <- function(name)(rowMeans(exprs[, an_col[which(an_col$Type==name), 'Sample_id']]))

result <- NULL
for (i in levels(an_col$Type)){
  result[paste0(i, '_mean')] <- list(getmean(i))
}
result <-data.frame(result, check.names = F)

levels(an_col$Type)



#####################p.adjust_test###########################

diffanalysis_ttest <- function(result, exprs, an_col,
                               typeA, typeB,
                               sigval=0.05, fc=1.5, sig='qvalue'){
  
  
  typeA_idx <- which(an_col$Sample_id == an_col[which(an_col$Type == typeA), 'Sample_id'])
  typeB_idx <- which(an_col$Sample_id == an_col[which(an_col$Type == typeB), 'Sample_id'])
  
  
  foldchange <- function(x, y)(sign(log2(x/y))* (2 ^ abs(log2(x /y))))
  getpvalue <- function(x)(t.test(x[typeA_idx], x[typeB_idx],
                                  var.equal = T, paired = F)[["p.value"]])
  
  FC = sprintf('FoldChange(%s/%s)', typeA, typeB)
  p = sprintf('pvalue(%s/%s)', typeA, typeB)
  q = sprintf('p.adjust(%s/%s)', typeA, typeB)
  d = sprintf('Diff(%s/%s)', typeA, typeB)
  r = sprintf('Regulation(%s/%s)', typeA, typeB)
  
  result[, FC] = foldchange(result[, paste0(typeA, '_mean')],
                            result[, paste0(typeB, '_mean')])
  result[, p] = apply(exprs,1,getpvalue)
  
  if (sig == 'pvalue'){
    
    result[,d] = 'NO'
    result[which(result[,p] < sigval & abs(result[,FC]) > fc), d] = 'YES'
    print(table(result[,d]))
    result[,r] = 'No significance'
    result[which(result[,p] < sigval & result[,FC] > fc), r] = 'Up-regulated'
    result[which(result[,p] < sigval & result[,FC] < -fc), r] = 'Down-regulated'
    print(table(result[,r]))
    return(result)
  }
  
  if (sig == 'qvalue'){
    q = sprintf('p.adjust(%s/%s)', typeA, typeB)
    result[, q] = p.adjust(result[, p], method = 'BH')
    result[,d] = 'NO'
    # result[which(result[,q] < qval, d] = 'YES'
    result[which(result[,q] < sigval & abs(result[,FC]) > fc), d] = 'YES'
    print(table(result[,d]))
    result[,r] = 'No significance'
    result[which(result[,q] < sigval & result[,FC] > fc), r] = 'Up-regulated'
    result[which(result[,q] < sigval & result[,FC] < -fc), r] = 'Down-regulated'
    print(table(result[,r]))
    return(result)
  }
}


sigval = 0.05
fc=1.5
levels(an_col$Type)


typeA <- levels(an_col$Type)[2]
typeB <- levels(an_col$Type)[1]

result <- diffanalysis_ttest(result, exprs, an_col,
                             typeA, typeB,
                             sigval = sigval, fc=fc,
                             sig = 'qvalue')


typeA <- levels(an_col$Type)[3]
typeB <- levels(an_col$Type)[2]

result <- diffanalysis_ttest(result, exprs, an_col,
                             typeA, typeB,
                             sigval = sigval, fc=fc,
                             sig = 'qvalue')

typeA <- levels(an_col$Type)[4]
typeB <- levels(an_col$Type)[3]

result <- diffanalysis_ttest(result, exprs, an_col,
                             typeA, typeB,
                             sigval = sigval, fc=fc,
                             sig = 'qvalue')

typeA <- levels(an_col$Type)[5]
typeB <- levels(an_col$Type)[4]

result <- diffanalysis_ttest(result, exprs, an_col,
                             typeA, typeB,
                             sigval = sigval, fc=fc,
                             sig = 'qvalue')

typeA <- levels(an_col$Type)[6]
typeB <- levels(an_col$Type)[5]

result <- diffanalysis_ttest(result, exprs, an_col,
                             typeA, typeB,
                             sigval = sigval, fc=fc,
                             sig = 'qvalue')


result$`Diff(test)` <- 'NO'
result[which(result$`Diff(1cell/MII)`== 'YES' |
               result$`Diff(2cell/1cell)` == 'YES' |
               result$`Diff(4cell/2cell)` == 'YES' |
               result$`Diff(Morula/4cell)` == 'YES'|
               result$`Diff(B/Morula)` == 'YES'),   'Diff(test)'] <- 'YES'

table(result$`Diff(test)`)

result$`>>PhosphositeANOVAResult` <- '>>PhosphositeANOVAResult'


######anova##########

anova <- function(x){
  df <- data.frame(value = x, group=an_col$Type)
  fit <- aov(value~group,data=df)
  out <- PostHocTest(fit, method="hsd")[["group"]][, 'pval']
  names(out) <- as.character(lapply(names(out), function(x)(sprintf('PostHoc(%s)', x))))
  out['ANOVA_pvalue'] <- summary(fit)[[1]][["Pr(>F)"]][1]
  return(out)
}


result <- cbind(result, data.frame(t(apply(exprs, 1, anova)), check.names = F))
result$`ANOVA_p.adjust` = p.adjust(result$ANOVA_pvalue, method = 'BH')

df_mean <- result[, paste0(unique(an_col$Type), '_mean')]
result$`FoldChange(Max/Min)` <- apply(df_mean, 1, max) / apply(df_mean, 1, min)


qval <- 0.05
fc <- 2
result$Diff <- 'NO'
result[which(result$`FoldChange(Max/Min)` > fc &
               result$ANOVA_p.adjust < qval), 'Diff'] <- 'YES'
table(result$Diff)




# result$Stage_Enrich <- 'NO'
# maxid <- apply(result[,c(1:length(levels(an_col$Type)))], 1, which.max)
# 
# for (i in unique(maxid)){
#   result[which(result$ANOVA_p.adjust < 0.05 & maxid == i),
#          'Stage_Enrich'] = sprintf('Enriched(%s)', levels(an_col$Type)[i])
# }
# table(result$Stage_Enrich)

rawdata$`>>PhosphositeTestResult` <- '>>PhosphositeTestResult'
output<- cbind(rawdata, result)
output$`>>Annotaion` <- '>>Annotaion'

getiGPS <- function(str_origin){
  str_list <- strsplit(str_origin, ';')[[1]][1]
  str_list <- paste(substr(str_list, 1, 15),
                    substr(str_list, 16, 30), sep = 'p')
}

output$iGPS_input <- unlist(lapply(output$`Sequence window`, getiGPS))
output$iGPS_input <- str_remove_all(output$iGPS_input, '_')

# output <- read.csv('../output/Phosphosites_result.csv', check.names = F,
#                    stringsAsFactors = F)

getGPS_id <- function(x) {
  paste('>', x[1], gregexpr('p', x[2])[[1]][1], sep='_')
}

output$GPS_id <- apply(output[,c('PhosphositeID', 'iGPS_input')], 1, getGPS_id)

output$GPS_input <- paste(output$GPS_id, output$iGPS_input, sep='\n')
output$GPS_input <- str_remove_all(output$GPS_input, 'p')
output <- dplyr::select(output, -iGPS_input)

write.csv(output, '../data/Phosphosite_data/Phosphosite_Diffanalysis(p.adjust0.05_fc2).csv',
          na = '',row.names = F)



###########################plotPCA################################

rawdata <- read.csv('../data/Phosphosite_data/Phosphosite_Diffanalysis(p.adjust0.05_fc2).csv',
                    check.names = F, stringsAsFactors = F)

length(unique(rawdata$ProteinID))



exprs <- rawdata[ , an_col$Sample_id]

an_cols <- an_col
plotPCA <- function(data, an_cols, sc=FALSE){
  an_col <- an_cols[which(an_cols$Sample_id %in% colnames(data)),]
  an_col$Type <- factor(an_col$Type)
  exprs<- data[an_col$Sample_id]
  pca <-prcomp(t(exprs), scale. = sc)
  PC = round(pca$sdev **2 / sum(pca$sdev ** 2) *100, 2)
  df <- data.frame(Type = an_col$Type, 
                   PC1 = pca$x[, 1], 
                   PC2 = pca$x[, 2],
                   PC3 = pca$x[, 3], 
                   PC4 = pca$x[, 4])
  
  gpca = ggplot(df,aes(x=PC1, y=PC2)) +
    geom_smooth( method = "loess",
                 linewidth=0.5,
                 color = "black", 
                 fill = "white") +
    geom_point(aes(color=Type), size=2) + 
    scale_color_npg() +
    theme_bw()+ theme(panel.grid=element_blank()) +
    theme(plot.title=element_text(hjust=0.5))+ 
    theme(plot.title = element_text(color="black", size=11),
          axis.title.x = element_text(color="black", size=11),
          axis.title.y = element_text(color="black", size=11))+
    theme(axis.text.x = element_text(color="black",size=9),
          axis.text.y = element_text( color="black",size=9))+
    # theme(legend.position=c(0.8, 0.2)) + 
    labs(# title = 'PCA', 
      x = paste0('PC1 (', PC[1], '%)'),
      y = paste0('PC2 (', PC[2], '%)')) +
    theme(aspect.ratio = 1)
  
  return(gpca)
}
gpca <- plotPCA(exprs, an_col,sc=T)
gpca

ggsave(gpca, filename = '../data/Phosphosite_data/Phosphosite_PCA.pdf',
       width = 5, height = 5)

######################Intensity###################################
an_col$Raw_Sample_id <- paste0('Raw_', an_col$Sample_id)
rawexprs <- dplyr::select(rawdata, an_col$Raw_Sample_id)

logexprs <- log10(rawexprs)
lexprs <- NULL
for (i in 1:ncol(logexprs)){
  lexprs <- c(lexprs, logexprs[,i])
}

lexprs1 <- data.frame(Value = lexprs)



gi <- ggplot(lexprs1, aes(x=Value)) +
  geom_histogram( binwidth=0.1, fill="#69b3a2", color="#e9ecef", alpha=0.9) +
  theme_bw()+ theme(panel.grid=element_blank()) +
  theme(plot.title = element_text(color="black", size=11),
        axis.title.x = element_text(color="black", size=11),
        axis.title.y = element_text(color="black", size=11))+
  theme(axis.text.x = element_text(color="black",size=9),
        axis.text.y = element_text( color="black",size=9),
        legend.position = "none")+
  labs(x = 'Log10(Intensity)', y = 'Number of phosphosites') +
  theme(aspect.ratio = 0.9)
gi

ggsave(gi, file = '../data/Phosphosite_data/Phosphosite_Intensity.pdf',
       height = 5, width = 6)


# pdf('../data/Phosphosite_data/Phosphosite_Intensity.pdf', 
#     height = 5, width = 7)
# hist(lexprs,breaks = 51, col=rgb(1, 0,0,0.6) ,
#      border='white', freq = F, 
#      main='',xlab="Log10(Intensity)")
# # lines(density(lexprs), col = "red")
# dev.off()


###############CV################
exprs <- dplyr::select(rawdata, an_col$Sample_id)

calc_cv <- function(df)(apply(df, 1, sd, na.rm = TRUE) / rowMeans(df, na.rm = TRUE) * 100)

df_CV <- NULL
for (i in unique(an_col$Type)) {
  df_CV <- rbind(df_CV, data.frame(Type = i,
                                   CV = calc_cv(exprs[,an_col[which(an_col$Type == i),
                                                              'Sample_id']])))
}

df_CV$Type <- factor(df_CV$Type, levels = levels(an_col$Type))
gcv <- ggplot(df_CV, aes(x = Type, y=CV, fill=Type)) + 
  geom_boxplot(alpha = 0.7, outlier.size=0.5) + 
  scale_fill_npg() +scale_y_continuous(limits=c(0,50)) +
  theme_bw()+ theme(panel.grid=element_blank()) +
  theme(plot.title = element_text(color="black", size=11),
        axis.title.x = element_text(color="black", size=11),
        axis.title.y = element_text(color="black", size=11))+
  theme(axis.text.x = element_text(color="black",size=9),
        axis.text.y = element_text( color="black",size=9),
        legend.position = "none")+
  labs(y = 'Coefficient of variation (%)', x = 'Type') +
  theme(aspect.ratio = 1.2)

gcv

ggsave(gcv, filename = '../data/Phosphosite_data/Phosphosite_CV.pdf',
       width = 5, height = 5)


##################Corr#########################
# exprs_mean <- rawdata[,paste0(unique(an_col$Type), '_mean')]

exprs <- rawdata[which(rawdata$Diff == "YES"),an_col$Sample_id]
corr <- cor(t(scale(t(exprs))))

pdf(file="../data/Phosphosite_data/Phosphosite_Corr.pdf",
    height =9, width = 10)

hmcol<- rev(colorRampPalette(brewer.pal(9,"RdBu"))(100))

corrplot(corr, tl.col='black',is.corr = FALSE,
         addCoef.col=1,
         rect.col=0,
         method = "color",
         # order = 'hclust', 
         # hclust.method = 'ward.D2', addrect = 4,
         # hclust.method = "complete",
         col= hmcol,
         tl.pos="lt", number.cex = .8,
         col.lim=c(min(corr),max(corr)))

dev.off()





#####################pro2phos_count##############################

pros <- data.frame(table(table(rawdata$ProteinID)))

pros1 <- pros[which(pros$Var1 %in% c(1:6)), ]
pros1$Var1 <- as.character(pros1$Var1)
pros1 <-rbind(pros1,
              c('>6', sum(pros[-which(pros$Var1 %in% c(1:6)), 'Freq'])))
pros1$Freq <- as.numeric(pros1$Freq)

pros1$Var1 <- paste0(pros1$Var1, ' (', pros1$Freq, ')')

pros1$Var1 <- factor(pros1$Var1, levels = pros1$Var1)

png = pal_npg()(10)
png = pal_npg()(10)[-8]
png[1] <- png[2]
png[2] <- '#EB6F5D'
pdf('../data/Phosphosite_data/Pro2Phoscount_pie.pdf',
    height = 5, width = 5)
pie(pros1$Freq, labels = pros1$Var1,
    col = png, border = "#e9ecef")
dev.off()

##############################
# plot_pie <- function(data) {
#   png = pal_npg()(10)
#   png = pal_npg()(10)[-8]
#   png[1] <- png[2]
#   png[2] <- '#EB6F5D'
#   colnames(data) <- c('category', 'count')
#   # data <- data[order(data$count, decreasing = T),]
#   # data$category <- factor(data$category, unique(data$category))
#   g_pie <- ggplot(data, aes(x="", y= count, fill= category))+
#     geom_bar(stat="identity",width=1)+
#     coord_polar(theta="y")+
#     theme(axis.ticks = element_blank(),
#           axis.text.x = element_blank())+
#     scale_fill_manual(values = png) + 
#     labs(x="", y="") +
#     theme(legend.title = element_blank(),
#           panel.background = element_rect(fill = "transparent",colour = NA), 
#           panel.grid.minor = element_blank(), 
#           panel.grid.major = element_blank(),
#           axis.line= element_blank(),
#           plot.background = element_rect(fill = "transparent",colour = NA))
#   return(g_pie)
#   }
# 
# gp<- plot_pie(pros1)
# gp 
# ggsave(gp, filename ='../data/Phosphosite_data/Pro2Phoscount_pie.pdf',
#        height = 3, width = 4)





######################Stage_heatmap######################
"""
rawdata <- read.csv('../data/Phosphosite_data/Phosphosite_Diffanalysis(p.adjust0.05_fc1.5).csv',
                    check.names = F, stringsAsFactors = F)


df <- rawdata[which(rawdata$Stage_Enrich != 'NO'),]
an_col <- read.xlsx('../data/Rawdata/an_col.xlsx', 1)
an_col$Type = factor(an_col$Type, levels = unique((an_col$Type)))
an_col = an_col[order(an_col$Type), ]
unique(df$Stage_Enrich)
df$Cluster <- factor(df$Stage_Enrich, 
                     levels=c("Enriched(MII)", "Enriched(1cell)","Enriched(2cell)",
                              "Enriched(4cell)","Enriched(Morula)", "Enriched(B)"))

df = df[order(df$Cluster),]
table(df$Cluster)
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
colorRamp2(seq(-2,2,length.out=100), hmcol)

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
               cluster_rows = F,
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



pdf(file = '../data/Phosphosite_Stage_Enrich/Phosphosite_StageEnrich_heatmap.pdf',
    width = 10, height = 10)
ht1 <- draw(hp1)
dev.off()

"""
