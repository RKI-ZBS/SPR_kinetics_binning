##
# Binninganalyzer 
# 26.08.2024 
# Daniel Stern
# Robert Koch Institute
##

# 01: Vorbereitung des Workspace und laden der Pakete---------------------------
rm(list = ls(all.names = TRUE)) # Liest alle Variablen aus ein und löscht sie

packageList <- c("RColorBrewer",
                 "ggraph",
                 "igraph",
                 "extrafont",
                 "gplots",
                 "dbscan",
                 "splitstackshape",
                 "tidyverse")

ipak <- function(pkg){
  new.pkg <- pkg[!(pkg %in% installed.packages()[, "Package"])]
  if (length(new.pkg)) 
    install.packages(new.pkg, dependencies = TRUE)
  sapply(pkg, require, character.only = TRUE)
}

ipak(packageList)
rm(packageList, ipak)

# 02: Einlesen der Dateien------------------------------------------------------
source("binningImporter.R")

colorBlind7  <- c("#E69F00", "#56B4E9", "#009E73", 
                  "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
# 02a: Einfügen einer Zuordnungspalte, wo Selbstblockade durchgeführt wurde
selfFactor <- if_else(binning$cap == binning$enh, 1, 2)
selfFactor <- as.data.frame(selfFactor, col.names = c("selfFactor"))
binning <- bind_cols(binning, selfFactor)

# 03: Kontrolle, ob die Bindungslevels den Erwartungen entsprechen-----
# An dieser Stelle: Graphische Auswertung
# Besser wäre es, hier eine Berechnung einzufügen, die dieses Kriterium
# automatisch bewertet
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
# Alle Antikörper entsprechen den Erwartungen 
# Die VHH-Antikörper zeigen wie erwartet ein etwas höheres Sample Level
# Bezogen auf das Capture-Level

#03a:Auskommentieren Suboptimalen mAbs
binningSub <-
  binning



# 04: Plotting der Rohdaten, um Pärchen zu identifizieren-----------------------
# Quelle:
# https://stackoverflow.com/questions/14061524/conditional-formatting-of-panel-background-in-ggplot2
# Durchführung
# Duplizieren der Reihe und Mutieren mit rBind und lapply
# Duplizieren der Reihen, bei denen die Selstbindung gemessen wurde
binningSubSelf <- 
  binningSub %>%
  filter(selfFactor==1) %>%
  expandRows(count = length(unique(binningSub$enh)), count.is.col = FALSE)

# Umbenennen von enh mit den Namen der anderen Antikörper
for(i in 1:nrow(binningSubSelf)){
  binningSubSelf[i,]$enh=rep(unique(binningSub$enh),length(unique(binningSubSelf$enh)))[i]
}

# Zusammenfügen und mutieren, damit die Steigung berechnet werden kann
rawDataPlotDataSub <- binningSub %>%
  rbind(binningSub, binningSubSelf) %>%
  rbind(binningSub %>% 
          filter(selfFactor==1) %>% 
          mutate(selfFactor=2))

# Sortieren des dataframes
rawDataPlotDataSub <- rawDataPlotDataSub[with(rawDataPlotDataSub, order(cap, enh)),]

# Erstes Plotting: Wichtig, damit die Variable "fit" erzeugt wird, 
# die im Anschluss daran für die konditionale Formatierung verwendet wird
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

# Festlegung der Farben über die Steigung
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
  mutate(cap = sub('\\/.*', '', rawDataPlotDataSub$cap)) %>%
  mutate(enh = sub('\\/.*', '', rawDataPlotDataSub$enh)) %>%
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


# 05a: Berechnung der Normalisierten Werte---------------------------------------
# Normalisiertes Sample Level
binningSub <- dplyr::mutate(binningSub, normSampleLevel = samLevel / capLevel)

# Berechnung Enhancement - NK
binningNkSub <- dplyr::filter(binningSub, cap == enh) # Auswahl der NK-Reihen
binningNkSub <- select(binningNkSub, enh, enhNkLevel = enhLevel) # Auswahl der Säulen

# Umbenennung damit left_join funktioniert
binningNkSub <- rename(binningNkSub, cap = enh) 

# 06a: Left-join und anschließende Berechnung des normalisierten Enhancements----
binningLjSub <- binningSub %>% 
  left_join(binningNkSub, by = "cap") %>% 
  mutate(enhDiffNkLevel = enhLevel - enhNkLevel) %>% 
  mutate(enhDiffNkNormLevel = enhDiffNkLevel / normSampleLevel)

# 07a: Maximalwerte für normalisiertes Enhancement-------------------------------
maxValues <- binningLjSub %>% 
  select(enh, enhDiffNkNormLevel) %>% 
  group_by(enh) %>% 
  summarise(maxVal = max(enhDiffNkNormLevel))

# 08a: Left-join und Berechnung der normalisierten Enhancement-Werten------------
binningLjSub <- left_join(binningLjSub, maxValues, by = "enh")

# Berechnung der auf den Maximalwert normalisierten Enhancement-Werte
binningLjSub <- mutate(binningLjSub,
                       enhDiffNkMaxNormLevel = enhDiffNkNormLevel / maxVal)

# Check: Maximal darf 1 sein
max(binningLjSub$enhDiffNkMaxNormLevel, na.rm = T)
min(binningLjSub$enhDiffNkMaxNormLevel, na.rm = T)

# 09a: Sortieren der normalisierten Enhancement-Werte-----------------------------
binningLjSortSub <- binningLjSub %>% 
  select(cap, enh, bind = enhDiffNkMaxNormLevel) %>% 
  group_by(as.factor(cap)) %>% 
  arrange(cap, enh)

binningLjSortSub[
  with(binningLjSortSub, order(cap, enh)),
]

# 10a: Umschreiben in Matrix und Berechnung der Korrelationen---------------------
nameMabsSub <- unique(binningLjSortSub$cap)
#nameMabsCPE <- gsub( "/.*$", "",nameMabsCPE)

dimNamesSub <- list(nameMabsSub, nameMabsSub)
binMatrixSub <- matrix(binningLjSortSub$bind, nrow = sqrt(nrow(binningLjSortSub)),
                       dimnames = dimNamesSub)

# 11a: Berechnung der Korrelationen-----------------------------------------------
corBinMatrixSub <- cor(binMatrixSub)

# 12a Darstellung der Ergebnisse als Heatmaps----
hmcols<-colorRampPalette(c("red","white","blue"))(256)

pdf(file = "./output/heatmap2.pdf")
heatmap.2(corBinMatrixSub, col = hmcols, trace = "none") # package gplots
dev.off()

# 13a Clusteranalyse mit dbscan für colors mit den Rohdaten----
#https://cran.r-project.org/web/packages/dbscan/README.html

hdb_clusterSub <- hdbscan(binMatrixSub, minPts = 2)
hdb_clusterSub$cluster

clusterDataFrame <- tibble(from = colnames(binMatrixSub),
                           group = as.factor(hdb_clusterSub$cluster))
clusterDataFrame <- mutate(clusterDataFrame, from = sub('\\/.*', '',
                                                        clusterDataFrame$from))

edgesSub <- tpNames %>%
  # filter(cap != enh)%>%
  filter(pos_neg == 0) %>%
  select(from = cap, to = enh)

####
# Analysieren nach Capture Antikörper
edgesSub <- right_join(edgesSub, clusterDataFrame, by = "from")
g <- graph_from_data_frame(edgesSub, directed = F)
clusterLouvain <- cluster_louvain(g)

set.seed(123)
ggraphout <- 
  ggraph(g, layout = "fr") +
  geom_edge_link(aes(color = group), alpha = 1, edge_width = 2) +     # different edge color per group
  geom_node_point(size = 18, shape = 21, stroke = 2,
                  fill = colorBlind7[clusterLouvain$membership], color = colorBlind7[clusterLouvain$membership]) +
  geom_node_text(aes(label = name)) +                   # "name" is automatically generated from the node IDs in the edges
  theme_void() +
  theme(legend.position = "none")

ggsave(paste("./output/", "ggraphout",".png", sep = ""),
       plot = ggraphout,
       scale = 1,
       width = 25,
       height = 17,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)

#### 
# New Plot
edgesSubLoopfree <-
  edgesSub %>%
  filter(from != to)

graph_directed <- graph_from_data_frame(edgesSub, directed = T)
graph_directed <- simplify(graph_directed, remove.multiple = FALSE)
V(graph_directed)$vertex_degree <- degree(graph_directed)
cfg <- cluster_fast_greedy(as.undirected(graph_directed))
clusterLouvaincfg <- cluster_louvain(as.undirected(graph_directed))

set.seed(123)

png("output/simpleplot.png", 600, 600)
plot(cfg, as.undirected(graph_directed),
     layout =  layout.fruchterman.reingold,
     #vertex.size = V(graph_directed)$vertex_degree,
     vertex.size = 25,
     vertex.frame.color = "grey",
     vertex.shape="circle",
     #edge.color= rainbow(n = 6)[clusterLouvaincfg$membership],
     edge.size=2,
     edge.color="black",
     edge.lty=c("dotted"),
     mark.col = colorBlind7,
     mark.border = colorBlind7,
     vertex.label.color = "black",
     vertex.label.family = windowsFont("sans"),
     vertex.label.font = 1,
     vertex.label.ces = 4)
dev.off()

######
# Versuch: Neuen Graph aus Adjacency matrix zu erzeugen mit binMatrixSub


graphAdjaceny <- graph_from_adjacency_matrix(ifelse(binMatrixSub>0.1, 0, 1), mode = "max")
cfgAdjacency <- cluster_fast_greedy(as.undirected(graphAdjaceny))
set.seed(123)
pdf("output/Matrix_bin.pdf", 6, 6)
plot(cfgAdjacency, graphAdjaceny,
     layout =  layout.fruchterman.reingold,
     # vertex.size = V(graph_directed)$vertex_degree,
     vertex.size = 25,
    # vertex.frame.color = colorBlind7,
     vertex.shape="none",
     # edge.color= rainbow(n = 12)[clusterLouvaincfg$membership],
     edge.size=2,
     edge.color="black",
     edge.lty=c("dotted"),
     mark.col = colorBlind7,
     mark.border = colorBlind7,
     vertex.label.color = "black",
     vertex.label.family = windowsFont("sans"),
     vertex.label.font = 1,
     vertex.label.ces = 4)
dev.off()

graphAdjacenySimple <- igraph::simplify(graphAdjaceny, remove.loops = TRUE, remove.multiple = FALSE)
cfgsimple <- cluster_fast_greedy(as.undirected(graphAdjacenySimple))
plot(cfgsimple, graphAdjacenySimple,
     layout =  layout.fruchterman.reingold,
    # vertex.size = V(graph_directed)$vertex_degree,
     vertex.size = 25,
     vertex.frame.color = "grey",
     vertex.shape="circle",
    # edge.color= rainbow(n = 12)[clusterLouvaincfg$membership],
     edge.size=2,
     edge.color="black",
     edge.lty=c("dotted"),
     mark.col = colorBlind7,
     mark.border = colorBlind7,
     vertex.label.color = "black",
     vertex.label.family = windowsFont("sans"),
     vertex.label.font = 1,
     vertex.label.ces = 4)

