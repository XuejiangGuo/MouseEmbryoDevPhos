library(ggplot2)
library(dplyr)
library(ggsci)
library(scales)
npg<- pal_npg(palette = "nrc")(10)
pal_nejm()

show_col(npg)
show_col(pal_nejm("default")(8))


rawdata <- read.csv('../data/Protein_data/Protein_Diffanalysis(p.adjust0.05_fc2).csv',
                    check.names = F,stringsAsFactors = F)

diffpro <- rawdata[which(rawdata$Diff == 'YES'), 'ProteinID']

foldchange <- function(x, y)(sign(log2(x/y))* (2 ^ abs(log2(x /y))))
data1 <- data.frame(ProteinID = rawdata$ProteinID, 
                   Group = '1cell vs. MII',
                   Pvalue = rawdata$`PostHoc(1cell-MII)`, 
                   FoldChange = foldchange(rawdata$`1cell_mean` ,rawdata$MII_mean),
                   Regulation = 'NoDiff')

data2 <- data.frame(ProteinID = rawdata$ProteinID, 
                   Group = '2cell vs. 1cell',
                   Pvalue = rawdata$`PostHoc(2cell-1cell)`, 
                   FoldChange = foldchange(rawdata$`2cell_mean` ,rawdata$`1cell_mean`),
                   Regulation = 'NoDiff')

data3 <- data.frame(ProteinID = rawdata$ProteinID, 
                   Group = '4cell vs. 2cell',
                   Pvalue = rawdata$`PostHoc(4cell-2cell)`, 
                   FoldChange = foldchange(rawdata$`4cell_mean` ,rawdata$`2cell_mean`),
                   Regulation = 'NoDiff')

data4 <- data.frame(ProteinID = rawdata$ProteinID, 
                   Group = 'Morula vs. 4cell',
                   Pvalue = rawdata$`PostHoc(Morula-4cell)`, 
                   FoldChange = foldchange(rawdata$Morula_mean ,rawdata$`4cell_mean`),
                   Regulation = 'NoDiff')

data5 <- data.frame(ProteinID = rawdata$ProteinID, 
                   Group = 'B vs. Morula',
                   Pvalue = rawdata$`PostHoc(B-Morula)`, 
                   FoldChange = foldchange(rawdata$B_mean ,rawdata$Morula_mean),
                   Regulation = 'NoDiff')
data <- rbind(data1, data2, data3, data4, data5)
data$Group <- factor(data$Group, levels = c('1cell vs. MII', '2cell vs. 1cell', '4cell vs. 2cell',
                                            'Morula vs. 4cell', 'B vs. Morula'))

data[is.na(data$Pvalue), 'Pvalue'] <- 1

# data <- data %>%
#   mutate(Pvalue.PostHoc = case_when(
#     Pvalue > 0.05 ~ "P>0.05",
#     Pvalue <= 0.05 & Pvalue > 0.01 ~ "*P<0.05",
#     Pvalue <= 0.01 & Pvalue > 0.001 ~ "**P<0.01",
#     Pvalue <= 0.001 ~ "***P<0.001"
#   ))
# 
# data$Pvalue.PostHoc <- factor(data$Pvalue.PostHoc, levels = c("P>0.05","*P<0.05","**P<0.01","***P<0.001"))
data$`-Log10Pvalue.PostHoc` <- -log10(data$Pvalue)


data[which(data$FoldChange > 20), 'FoldChange'] <- 20
data[which(data$FoldChange < -20), 'FoldChange'] <- -20

data[which(data$Pvalue < 0.05 & data$FoldChange > 0 
           & data$ProteinID %in% diffpro), 'Regulation'] <- 'Up-regulated'
data[which(data$Pvalue < 0.05 & data$FoldChange < 0 
           & data$ProteinID %in% diffpro), 'Regulation'] <- 'Down-regulated'
data$Regulation <- factor(data$Regulation, levels = c('Up-regulated', 'Down-regulated', 'NoDiff'))


dbbar <- data %>%
  group_by(Group) %>%
  dplyr::summarize(max_FoldChange = max(FoldChange, na.rm = TRUE),
            min_FoldChange = min(FoldChange, na.rm = TRUE))


g <- ggplot()+ 
  geom_jitter(data, mapping=aes(x=Group, y=FoldChange, 
                                color=Regulation, 
                                # alpha=Pvalue.PostHoc,
                                size= `-Log10Pvalue.PostHoc`
                                ),
              stat = "identity",
              position = "jitter")+ 
  scale_color_manual(values = c("Up-regulated" = "#E64B35", 
                                "Down-regulated" = "#4DBBD5", 
                                "NoDiff" = 'gray')) +
  theme_classic() + 

    # Add rectangles and labels for each group
    geom_rect(data = data.frame(Group = unique(data$Group),
                                ymin =-1,
                                ymax = 1,
                                xmin = 1:5 - 0.45,
                                xmax = 1:5 + 0.45),
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,fill = Group)) + 
  scale_fill_nejm()+
    geom_text(data = data.frame(Group = unique(data$Group),
                                y = -1, 
                                label = unique(data$Group)),
              aes(x = Group, y = y, label = label),
              vjust = -1, size=10)  +
  geom_rect(data = data.frame(Group = unique(data$Group),
                              ymin =1,
                              ymax = dbbar$max_FoldChange,
                              xmin = 1:5 - 0.45,
                              xmax = 1:5 + 0.45),
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = 'gray', alpha=0.1) +
  geom_rect(data = data.frame(Group = unique(data$Group),
                              ymin =dbbar$min_FoldChange,
                              ymax = -1,
                              xmin = 1:5 - 0.45,
                              xmax = 1:5 + 0.45),
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = 'gray', alpha=0.1) +
  theme(axis.title.y = element_text(color="black", size=30),
        axis.text.y = element_text( color="black",size=30))+
  theme(axis.title.x = element_text(color="black", size=30),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), 
        axis.line.x = element_blank()) + 
  theme(legend.text = element_text(size = 25), # 调整图例文本的字体大小  
    legend.title = element_text(size = 25), # 调整图例标题的字体大小  
    legend.key.size = unit(1.2, "cm"))
  
g

ggsave(g, file='../data/Protein_DiffPlot/Protein_DiffPlot.pdf', height = 18, width = 21) 





rawdata <- read.csv('../data/Phosphosite_data/Phosphosite_Diffanalysis(p.adjust0.05_fc2).csv',
                    check.names = F,stringsAsFactors = F)

diffpro <- rawdata[which(rawdata$Diff == 'YES'), 'ProteinID']

foldchange <- function(x, y)(sign(log2(x/y))* (2 ^ abs(log2(x /y))))
data1 <- data.frame(ProteinID = rawdata$ProteinID, 
                    Group = '1cell vs. MII',
                    Pvalue = rawdata$`PostHoc(1cell-MII)`, 
                    FoldChange = foldchange(rawdata$`1cell_mean` ,rawdata$MII_mean),
                    Regulation = 'NoDiff')

data2 <- data.frame(ProteinID = rawdata$ProteinID, 
                    Group = '2cell vs. 1cell',
                    Pvalue = rawdata$`PostHoc(2cell-1cell)`, 
                    FoldChange = foldchange(rawdata$`2cell_mean` ,rawdata$`1cell_mean`),
                    Regulation = 'NoDiff')

data3 <- data.frame(ProteinID = rawdata$ProteinID, 
                    Group = '4cell vs. 2cell',
                    Pvalue = rawdata$`PostHoc(4cell-2cell)`, 
                    FoldChange = foldchange(rawdata$`4cell_mean` ,rawdata$`2cell_mean`),
                    Regulation = 'NoDiff')

data4 <- data.frame(ProteinID = rawdata$ProteinID, 
                    Group = 'Morula vs. 4cell',
                    Pvalue = rawdata$`PostHoc(Morula-4cell)`, 
                    FoldChange = foldchange(rawdata$Morula_mean ,rawdata$`4cell_mean`),
                    Regulation = 'NoDiff')

data5 <- data.frame(ProteinID = rawdata$ProteinID, 
                    Group = 'B vs. Morula',
                    Pvalue = rawdata$`PostHoc(B-Morula)`, 
                    FoldChange = foldchange(rawdata$B_mean ,rawdata$Morula_mean),
                    Regulation = 'NoDiff')
data <- rbind(data1, data2, data3, data4, data5)
data$Group <- factor(data$Group, levels = c('1cell vs. MII', '2cell vs. 1cell', '4cell vs. 2cell',
                                            'Morula vs. 4cell', 'B vs. Morula'))

data[is.na(data$Pvalue), 'Pvalue'] <- 1
# 
# data <- data %>%
#   mutate(Pvalue.PostHoc = case_when(
#     Pvalue > 0.05 ~ "P>0.05",
#     Pvalue <= 0.05 & Pvalue > 0.01 ~ "*P<0.05",
#     Pvalue <= 0.01 & Pvalue > 0.001 ~ "**P<0.01",
#     Pvalue <= 0.001 ~ "***P<0.001"
#   ))
# 
# data$Pvalue.PostHoc <- factor(data$Pvalue.PostHoc, levels = c("P>0.05","*P<0.05","**P<0.01","***P<0.001"))



data$`-Log10Pvalue.PostHoc` <- -log10(data$Pvalue)


data[which(data$FoldChange > 20), 'FoldChange'] <- 20
data[which(data$FoldChange < -20), 'FoldChange'] <- -20

data[which(data$Pvalue < 0.05 & data$FoldChange > 0 
           & data$ProteinID %in% diffpro), 'Regulation'] <- 'Up-regulated'
data[which(data$Pvalue < 0.05 & data$FoldChange < 0 
           & data$ProteinID %in% diffpro), 'Regulation'] <- 'Down-regulated'
data$Regulation <- factor(data$Regulation, levels = c('Up-regulated', 'Down-regulated', 'NoDiff'))


dbbar <- data %>%
  group_by(Group) %>%
  dplyr::summarize(max_FoldChange = max(FoldChange, na.rm = TRUE),
                   min_FoldChange = min(FoldChange, na.rm = TRUE))


g <- ggplot()+ 
  geom_jitter(data, mapping=aes(x=Group, y=FoldChange, 
                                color=Regulation, 
                                # alpha=Pvalue.PostHoc,
                                size= `-Log10Pvalue.PostHoc`
  ),
  stat = "identity",
  position = "jitter")+ 
  scale_color_manual(values = c("Up-regulated" = "#E64B35", 
                                "Down-regulated" = "#4DBBD5", 
                                "NoDiff" = 'gray')) +
  theme_classic() + 
  
  # Add rectangles and labels for each group
  geom_rect(data = data.frame(Group = unique(data$Group),
                              ymin =-1,
                              ymax = 1,
                              xmin = 1:5 - 0.45,
                              xmax = 1:5 + 0.45),
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,fill = Group)) + 
  scale_fill_nejm()+
  geom_text(data = data.frame(Group = unique(data$Group),
                              y = -1, 
                              label = unique(data$Group)),
            aes(x = Group, y = y, label = label),
            vjust = -1, size=10)  +
  geom_rect(data = data.frame(Group = unique(data$Group),
                              ymin =1,
                              ymax = dbbar$max_FoldChange,
                              xmin = 1:5 - 0.45,
                              xmax = 1:5 + 0.45),
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = 'gray', alpha=0.1) +
  geom_rect(data = data.frame(Group = unique(data$Group),
                              ymin =dbbar$min_FoldChange,
                              ymax = -1,
                              xmin = 1:5 - 0.45,
                              xmax = 1:5 + 0.45),
            aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = 'gray', alpha=0.1) +
  theme(axis.title.y = element_text(color="black", size=30),
        axis.text.y = element_text( color="black",size=30))+
  theme(axis.title.x = element_text(color="black", size=30),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(), 
        axis.line.x = element_blank()) + 
  theme(legend.text = element_text(size = 25), # 调整图例文本的字体大小  
        legend.title = element_text(size = 25), # 调整图例标题的字体大小  
        legend.key.size = unit(1.2, "cm"))

g

ggsave(g, file='../data/Phosphosite_DiffPlot/Phosphosite_DiffPlot.pdf', height = 18, width = 21)








