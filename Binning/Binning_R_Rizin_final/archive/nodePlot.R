## Versuch, den Zusammenhang zwischen den Ergebnissen als iNode mit edges anzuzeigen
# Vorlage: https://www.r-bloggers.com/visualizing-graphs-with-overlapping-node-groups/

library(dplyr)
library(purrr)
library(igraph)
library(ggplot2)
library(ggraph)
library(RColorBrewer)

source("binningAnalyse.R")

group_a <- 1:5            # nodes 1 to 5 in group a
group_b <- 1:10           # nodes 1 to 10 in group b
group_c <- c(1:3, 7:18)   # nodes 1 to 3 and 7 to 18 in c
group_d <- c(1:4, 15:25)  # nodes 1 to 4 and 15 to 25 in d


# Hier könnte man dann noch einen Clusteralgorithmus drüber laufen lassen
members <- data_frame(id = c(group_a, group_b, group_c, group_d, 26:40),
                      group = c(rep('a', length(group_a)),
                                rep('b', length(group_b)),
                                rep('c', length(group_c)),
                                rep('d', length(group_d)),
                                rep(NA, 15)))   # nodes 26 to 40 do not
# belong to any group
edges <- data_frame(from = 1, to = 2:max(members$id), group = NA)
within_group_edges <- members %>%
  split(.$group) %>%
  map_dfr(function (grp) {
    id2id <- combn(grp$id, 2)
    data_frame(from = id2id[1,],
               to = id2id[2,],
               group = unique(grp$group))
  })

edges <- bind_rows(edges, within_group_edges)

g <- graph_from_data_frame(edges, directed = FALSE)
ggraph(g) +
  geom_edge_link(aes(color = group), alpha = 0.5) +     # different edge color per group
  geom_node_point(size = 7, shape = 21, stroke = 1,
                  fill = 'white', color = 'black') +
  geom_node_text(aes(label = name)) +                   # "name" is automatically generated from the node IDs in the edges
  theme_void()

# give weight 10 to non-group edges
edges <- data_frame(from = 1, to = 2:40,
                    weight = 10, group = NA)

within_group_edges <- members %>%
  split(.$group) %>%
  map_dfr(function (grp) {
    id2id <- combn(grp$id, 2)
    # weight 1 for within-group edges
    data_frame(from = id2id[1,],
               to = id2id[2,],
               weight = 1,
               group = unique(grp$group))
  })

edges <- bind_rows(edges, within_group_edges)

g <- graph_from_data_frame(edgesCPE, directed = FALSE)
ggraph(g) +
  geom_edge_link(aes(color = group), alpha = 0.5) +     # different edge color per group
  geom_node_point(size = 7, shape = 21, stroke = 1,
                  fill = 'white', color = 'black') +
  geom_node_text(aes(label = name)) +                   # "name" is automatically generated from the node IDs in the edges
  theme_void()


## Umwandlung in der Verbindungen in Dataframe

edgesCPE <- tp %>%
# filter(cap != enh)%>%
filter(pos_neg == 0) %>%
  select(from = cap, to = enh, group = pos_neg)

# Versuch mit Gewichteten Verbindungen


