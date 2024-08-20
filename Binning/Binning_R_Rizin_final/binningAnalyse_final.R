##
# Binninganalyzer 
# 26.08.2024 
# Daniel Stern
# Robert Koch Institute
##

# Clean environment
rm(list = ls(all.names = TRUE))

# Load packages
library("tidyverse")
library("ggthemes")
library("ggraph")
library("igraph")
library("extrafont")
library("gplots")
library("dbscan")
library("splitstackshape")


# Import data
source("binningImporter_final.R")

colorBlind7  <- c("#E69F00", "#56B4E9", "#009E73", 
                  "#F0E442", "#0072B2", "#D55E00", "#CC79A7")

# Add column to identify run with identical capture and enhancement mAbs
binning <- binning %>% 
  rowwise() %>% 
  mutate(selfFactor = if_else(cap == enh, 1, 2))

# Check visually, if binding levels correlate with capture levels for each mAb
sampleCorcapSam <-
  binning %>%
  ggplot(mapping = aes(x = capLevel, y = samLevel, color = as.factor(cap)))+
  geom_point()+ 
  theme_classic()+
  labs(color ="Capture Antibody")+
  scale_x_continuous(name = "Capture Antibody Level (RU)", limits = c(0,1000)) +
  scale_y_continuous(name = "Sample Level (RU)", limits = c(0,1000)) +
  ggtitle("Ricin specific antibodies")

ggsave(paste("./output/", "sampleCorcapSam",".png", sep = ""),
       plot = sampleCorcapSam,
       scale = 1,
       width = 17,
       height = 12,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE) 

# Optional step: exclude mAbs with deviation between expected and observed
# binding level
binningSub <-
  binning



# Plot raw data to visualize binding and mutual blockage
# https://stackoverflow.com/questions/14061524/conditional-formatting-of-panel-background-in-ggplot2
binningSubSelf <- 
  binningSub %>%
  filter(selfFactor==1) %>%
  expandRows(count = length(unique(binningSub$enh)), count.is.col = FALSE)

for(i in 1:nrow(binningSubSelf)){
  binningSubSelf[i,]$enh=rep(unique(binningSub$enh),length(unique(binningSubSelf$enh)))[i]
}

rawDataPlotDataSub <- binningSub %>%
  rbind(binningSub, binningSubSelf) %>%
  rbind(binningSub %>% 
          filter(selfFactor==1) %>% 
          mutate(selfFactor=2))

rawDataPlotDataSub <- rawDataPlotDataSub[with(rawDataPlotDataSub, order(cap, enh)),]

# First plotting: generates variable "fit" that is subsequently used for
# conditional formatting of the tiles
rawDataPlotDataSub %>%
  ggplot(mapping = aes(x = selfFactor, y = enhLevel))+
  geom_point(mapping = aes(color = if_else(enhLevel > 0, "binding", "blocked")))+
  facet_grid(cap ~ enh)+
  scale_color_manual(values = c('binding' = 'deepskyblue', 'blocked' = 'firebrick'))+
  labs(x = "Self (1) vs Different (2) mAb",
       y = "Enhancement Level (RU)",
       color ="Capture Antibody")+
  ggtitle("Ricin specific antibodies")+
  stat_smooth(aes(outfit=fit<<-..y..), method="lm",se=FALSE)

# Adjust color using slopes of fit
slopes <- fit[seq(2, 80*length(unique(rawDataPlotDataSub$cap))*length(unique(rawDataPlotDataSub$enh)), by = 80)] - fit[seq(1, 80*length(unique(rawDataPlotDataSub$cap))*length(unique(rawDataPlotDataSub$enh)), by = 80)]
tp <- unique(rawDataPlotDataSub[, c('cap', 'enh')])
tp <- transform(tp, slopes=slopes, selfFactor=1, enhLevel=1)
tp$pos_neg_max <- ifelse(slopes < 0.5, 0,
                         ifelse(slopes < max(slopes)-0.1*max(slopes), 1, 2))
tp$pos_neg <- factor(tp$pos_neg)
tpNames <- mutate(tp, cap = sub('\\/.*', '', tp$cap))
tpNames <- mutate(tpNames, enh = sub('\\/.*', '', tp$enh))

rawDataPlotSub <- 
  rawDataPlotDataSub %>%
  mutate(cap = sub('\\/.*', '', cap)) %>%
  mutate(enh = sub('\\/.*', '', enh)) %>%
  # mutate(cap=sapply(strsplit(rawDataPlotDataCPE$cap, split='/', fixed=TRUE),function(x) (x[2]))) %>%
  ggplot(aes(x = selfFactor, y = enhLevel))+
  geom_rect(data = tpNames, aes(fill = pos_neg), xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, alpha = 0.5)+
  geom_point(mapping = aes(color = if_else(enhLevel > 0, "binding", "blocked")))+
  guides(color="none")+
  facet_grid(cap ~ enh)+
  scale_color_manual(values = c('binding' = 'deepskyblue', 'blocked' = 'firebrick'))+
  scale_fill_discrete(name="Binning \nResults",
                      labels=c("Blocked", "Binding", "Top 10%"))+
  labs(x = "Self (1) vs Different (2) mAb",
       y = "Enhancement Level (RU)",
       color ="Capture Antibody")+
  ggtitle("Ricin specific antibodies")+
  stat_smooth(method="lm",se=FALSE) +
  scale_x_continuous(breaks = c(1,2))+
  theme(axis.text.x=element_text(angle=90,hjust=1, vjust = 0.5))

ggsave(paste("./output/", "rawDataPlotSub",".png", sep = ""),
       plot = rawDataPlotSub,
       scale = 1,
       width = 30,
       height = 30,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)


# Normalize values
# Normalize sample values
binningSub <- dplyr::mutate(binningSub, normSampleLevel = samLevel / capLevel)

# Calculate enhancement minus nc
binningNkSub <- dplyr::filter(binningSub, cap == enh)
binningNkSub <- select(binningNkSub, enh, enhNkLevel = enhLevel)
binningNkSub <- rename(binningNkSub, cap = enh) 
binningLjSub <- binningSub %>% 
  left_join(binningNkSub, by = "cap") %>% 
  mutate(enhDiffNkLevel = enhLevel - enhNkLevel) %>% 
  mutate(enhDiffNkNormLevel = enhDiffNkLevel / normSampleLevel)

# Save maximum values for normalized enhancement
maxValues <- binningLjSub %>% 
  select(enh, enhDiffNkNormLevel) %>% 
  group_by(enh) %>% 
  summarise(maxVal = max(enhDiffNkNormLevel))
binningLjSub <- left_join(binningLjSub, maxValues, by = "enh")
binningLjSub <- mutate(binningLjSub,
                       enhDiffNkMaxNormLevel = enhDiffNkNormLevel / maxVal)

# Sort normalized enhancement values
binningLjSortSub <- binningLjSub %>% 
  select(cap, enh, bind = enhDiffNkMaxNormLevel) %>% 
  group_by(as.factor(cap)) %>% 
  arrange(cap, enh)

# Transfrom into matrix and calculate correlation
nameMabsSub <- unique(binningLjSortSub$cap)
dimNamesSub <- list(nameMabsSub, nameMabsSub)
binMatrixSub <- matrix(binningLjSortSub$bind, nrow = sqrt(nrow(binningLjSortSub)),
                       dimnames = dimNamesSub)
corBinMatrixSub <- cor(binMatrixSub)
hmcols<-colorRampPalette(c("red","white","blue"))(256)

pdf(file = "./output/heatmap2.pdf")
heatmap.2(corBinMatrixSub, col = hmcols, trace = "none")
dev.off()

# Clusteranalysis using dbscan package
# https://cran.r-project.org/web/packages/dbscan/README.html

hdb_clusterSub <- hdbscan(binMatrixSub, minPts = 2)
hdb_clusterSub$cluster

clusterDataFrame <- tibble(from = colnames(binMatrixSub),
                           group = as.factor(hdb_clusterSub$cluster))
clusterDataFrame <- mutate(clusterDataFrame, from = sub('\\/.*', '',
                                                        clusterDataFrame$from))

edgesSub <- tpNames %>%
  filter(pos_neg == 0) %>%
  select(from = cap, to = enh)

# Analyse clustered by capture antibody
edgesSub <- right_join(edgesSub, clusterDataFrame, by = "from")
g <- graph_from_data_frame(edgesSub, directed = F)
clusterLouvain <- cluster_louvain(g)


# Generate plot
set.seed(123)
graphAdjaceny <- graph_from_adjacency_matrix(ifelse(binMatrixSub>0.1, 0, 1), mode = "max")
graphAdjacenySimple <- igraph::simplify(graphAdjaceny, remove.loops = TRUE, remove.multiple = FALSE)
cfgAdjacency <- cluster_fast_greedy(as.undirected(graphAdjaceny))
pdf("output/Matrix_bin.pdf", 8, 8)
plot(cfgAdjacency, graphAdjacenySimple,
     layout =  layout.fruchterman.reingold,
     # vertex.size = V(graph_directed)$vertex_degree,
     vertex.size = 25,
    # vertex.frame.color = colorBlind7,
     vertex.shape="none",
     # edge.color= rainbow(n = 12)[clusterLouvaincfg$membership],
     edge.size=3,
     edge.color="black",
     edge.lty=c("dotted"),
     mark.col = colorBlind7,
     mark.border = colorBlind7,
     vertex.label.color = "black",
     vertex.label.family = windowsFont("sans"),
     vertex.label.font = 1,
     vertex.label.ces = 4)
dev.off()


