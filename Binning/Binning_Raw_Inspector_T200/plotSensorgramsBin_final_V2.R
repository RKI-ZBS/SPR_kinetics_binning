####
# Import SPR sensorgram curves and plot overview of binning curves
# Daniel  Stern
# Robert Koch Institute
# 11.10.2024
# Version 2.0
#   -> Names changes
#   -> Color scheme corrected
####



# Clean environment
rm(list = ls(all.names = TRUE))

# Load libraries
#library("XLConnect")
library("tidyverse")
library("reshape2")
library("data.table")
library("stringi")
library("readxl")
library("tidyr")
library("wesanderson")



####
# Data import

# 1 Read raw data file curves from run with mouse capture chip
inputDFmuCap <- read.table("input/2022-05-10_Kurven_Binning_muCapRaw.txt", header = TRUE, sep = "\t")
inputDFGathered <- gather(inputDFmuCap, key, value)
inputDFSeparated <- separate(inputDFGathered, key, c( "name", "axis" ), sep = "_(?=[XY])")
inputDFSeparated <- separate(inputDFSeparated, name, c( "name", "flowcell" ), sep = "_")
inputDFSeparated <- separate(inputDFSeparated, name, c( "cylce", "cycleNumber" ), sep = "\\.")
inputDFSeparated$value <- as.numeric(sub(",", ".", inputDFSeparated$value, fixed = TRUE))
inputDFX <- filter(inputDFSeparated, axis == "X")
inputDFY <- filter(inputDFSeparated, axis == "Y")
inputDFSeparatedbin <- bind_cols(inputDFX, inputDFY)
inputDFSeparatedbin <- select(inputDFSeparatedbin, c("cycleNumber...2", "flowcell...3", "value...5", "value...10"))
names(inputDFSeparatedbin) <- c("cycle","flowcell", "time", "RU")
output <- inputDFSeparatedbin %>%
  mutate(flowcell = if_else(flowcell == "Fc.2.1", "2-1",
                            if_else(flowcell == "Fc.3.1", "3-1",
                                    if_else(flowcell == "Fc.4.1", "4-1", "NA"))))
# Change variable types
output$cycle <- as.numeric(output$cycle)
output$time <- as.numeric(output$time)
output$RU <- as.numeric(sub(",", ".", output$RU, fixed = TRUE))

rm(list = ls()[grepl("input", ls())])

# Import Report Point table
rawDataBin <- read_excel("input/2022-05-05_Binning_Plant_VHH_MausCap.xls",
                         sheet = "Report Point Table",
                         skip = 2)
##
# Select only relevant columns and rows
# Different between X100 and T200
# The following lines are specific for the T200
rawDataBinSmall <-
  rawDataBin %>%
  filter(!Cycle %in% c(1,2,3)) %>%
  filter(Fc != c("1")) %>%
  filter(Fc != c("2")) %>%
  filter(Fc != c("3")) %>%
  filter(Fc != c("4")) %>%
  select(c("Cycle", "Fc", "Time [s]", "RelResp [RU]", "AbsResp [RU]",
           "Report Point", "Capture_1_Solution",
           "Capture_2_Solution",
           "Capture_3_Solution",
           "Capture_5_Solution"))


rawDataBinSmallxNorm <-
  rawDataBinSmall %>%
  filter(`Report Point` == c("baseline")) %>%
  dplyr::rename(cycle = Cycle) %>%
  dplyr::rename(RelResp = `RelResp [RU]`) %>%
  dplyr::rename(AbsResp = `AbsResp [RU]`) %>%
  dplyr::rename(Time = `Time [s]`) %>% 
  mutate(RelResp = as.numeric(RelResp),
         AbsResp = as.numeric(AbsResp))


# Join and mutate to normalize curves to output
outputNorm <-
  left_join(output, rawDataBinSmallxNorm, by = c("cycle" = "cycle",
                                                 "flowcell" = "Fc")) %>% 
  rowwise() %>% 
  mutate(RUYnorm = RU - AbsResp,
         time = time - Time)

##
# Recode Flowcells
##
# T200 only
outputNorm$Capture_Solution <- ifelse(outputNorm$flowcell == "2-1", outputNorm$Capture_1_Solution,
                                      ifelse(outputNorm$flowcell == "3-1", outputNorm$Capture_2_Solution,
                                             ifelse(outputNorm$flowcell == "4-1", outputNorm$Capture_3_Solution, NA)))




####
# 2 Read raw data file curves Human Capture Chip
inputDFhuCap <- read.table("input/2022-05-10_Kurven_Binning_huCapRaw.txt", header = TRUE, sep = "\t")
inputDFGathered <- gather(inputDFhuCap, key, value)
inputDFSeparated <- separate(inputDFGathered, key, c( "name", "axis" ), sep = "_(?=[XY])")
inputDFSeparated <- separate(inputDFSeparated, name, c( "name", "flowcell" ), sep = "_")
inputDFSeparated <- separate(inputDFSeparated, name, c( "cylce", "cycleNumber" ), sep = "\\.")
inputDFSeparated$value <- as.numeric(sub(",", ".", inputDFSeparated$value, fixed = TRUE))
inputDFX <- filter(inputDFSeparated, axis == "X")
inputDFY <- filter(inputDFSeparated, axis == "Y")
inputDFSeparatedbin <- bind_cols(inputDFX, inputDFY)
inputDFSeparatedbin <- select(inputDFSeparatedbin, c("cycleNumber...2", "flowcell...3", "value...5", "value...10"))
names(inputDFSeparatedbin) <- c("cycle","flowcell", "time", "RU")

outputHu <- inputDFSeparatedbin %>%
  mutate(flowcell = "4-3")

####
# Change variable types
outputHu$cycle <- as.numeric(outputHu$cycle)
outputHu$time <- as.numeric(outputHu$time)
outputHu$RU <- as.numeric(sub(",", ".", outputHu$RU, fixed = TRUE))
rm(list = ls()[grepl("input", ls())])

####
# Import Report Point table
rawDataBinHu <- read_excel("input/2022-04-08_Binning_VHH_huCap.xls",
                           sheet = "Report Point Table",
                           skip = 2)
##
# Select only relevant columns and rows
# Different between X100 and T200
##

## Die folgende Zeilen sind T200-spezifisch!
rawDataBinSmallHu <-
  rawDataBinHu %>%
  #  filter(!Cycle %in% c(1,2,3)) %>%
  filter(Fc != c("1")) %>%
  filter(Fc != c("2")) %>%
  filter(Fc != c("3")) %>%
  filter(Fc != c("4")) %>%
  select(c("Cycle", "Fc", "Time [s]", "RelResp [RU]", "AbsResp [RU]",
           "Report Point", "Capture_1_Solution",
           "Capture_5_Solution"))


rawDataBinSmallxNormHu <-
  rawDataBinSmallHu %>%
  filter(`Report Point` == c("baseline")) %>%
  dplyr::rename(cycle = Cycle) %>%
  dplyr::rename(RelResp = `RelResp [RU]`) %>%
  dplyr::rename(AbsResp = `AbsResp [RU]`) %>%
  dplyr::rename(Time = `Time [s]`)

rawDataBinSmallxNormHu$RelResp <- as.numeric(rawDataBinSmallxNormHu$RelResp)
rawDataBinSmallxNormHu$AbsResp <- as.numeric(rawDataBinSmallxNormHu$AbsResp)

####
# Joint and mutate to normalize curves to output
outputYNormHu <-
  left_join(outputHu, rawDataBinSmallxNormHu, by = c("cycle" = "cycle",
                                                     "flowcell" = "Fc"))
outputYNormHu <-
  outputYNormHu %>%
  mutate(RUYnorm = RU - AbsResp)

outputNormHu <-
  outputYNormHu %>%
  mutate(time = time - Time) %>%
  mutate(RUYnorm = RUYnorm/2)

##
# Recode Flowcells
##
# T200 only
outputNormHu$Capture_Solution <-outputNormHu$Capture_1_Solution

outputNorm <- 
  outputNorm %>%
  select(-Capture_2_Solution, -Capture_3_Solution) %>%
  rbind(outputNormHu)




##
# Add data from binning
outputNormPlotJoin <-
  outputNorm %>%
  select( Capture_5_Solution,Capture_Solution ) %>% 
  unique() %>% 
  mutate(bin_enhance = case_when(Capture_5_Solution %in% c("ARIC11", "R21", "1RK1", "E5") ~ "A1",
                                 Capture_5_Solution %in% c("V2G10", "V2A11", "43RCA", "ARIC13") ~ "A2",
                                 Capture_5_Solution %in% c("RCH1", "R18", "RicE5") ~ "A3",
                                 Capture_5_Solution %in% c("RicE4", "RicE8", "BRIC10") ~ "B1",
                                 Capture_5_Solution %in% c("RicE7", "BRIC20", "R109") ~ "B2")) %>%
  mutate(bin_capture = case_when(Capture_Solution %in% c("ARIC11", "R21", "1RK1", "E5") ~ "A1",
                                 Capture_Solution %in% c("V2G10", "V2A11", "43RCA", "ARIC13") ~ "A2",
                                 Capture_Solution %in% c("RCH1", "R18", "RicE5") ~ "A3",
                                 Capture_Solution %in% c("RicE4", "RicE8", "BRIC10") ~ "B1",
                                 Capture_Solution %in% c("RicE7", "BRIC20", "R109") ~ "B2")) %>%
  mutate(bin_combined = case_when(bin_enhance %in% c("A1") & bin_capture %in% c("A1") ~ "A1",
                                  bin_enhance %in% c("A2") & bin_capture %in% c("A2") ~ "A2",
                                  bin_enhance %in% c("A3") & bin_capture %in% c("A3") ~ "A3",
                                  bin_enhance %in% c("B1") & bin_capture %in% c("B1") ~ "B1",
                                  bin_enhance %in% c("B2") & bin_capture %in% c("B2") ~ "B2",
                                  bin_enhance %in% c("A1", "A2") & bin_capture %in% c("A1", "A2") ~ "A1 + A2",
                                  bin_enhance %in% c("A1", "A3") & bin_capture %in% c("A1", "A3") ~ "A1 + A3",
                                  bin_enhance %in% c("A2", "A3") & bin_capture %in% c("A2", "A3") ~ "A2 + A3",
                                  bin_enhance %in% c("A1", "B1") & bin_capture %in% c("A1", "B1") ~ "A1 + B1",
                                  bin_enhance %in% c("A1", "B2") & bin_capture %in% c("A1", "B2") ~ "A1 + B2",
                                  bin_enhance %in% c("A2", "B1") & bin_capture %in% c("A2", "B1") ~ "A2 + B1",
                                  bin_enhance %in% c("A2", "B2") & bin_capture %in% c("A2", "B2") ~ "A2 + B2",
                                  bin_enhance %in% c("A3", "B1") & bin_capture %in% c("A3", "B1") ~ "A3 + B1",
                                  bin_enhance %in% c("A3", "B2") & bin_capture %in% c("A3", "B2") ~ "A3 + B2",
                                  bin_enhance %in% c("B1", "B2") & bin_capture %in% c("B1", "B2") ~ "B1 + B2"))


unique(outputNormPlotJoin$Capture_5_Solution)
unique(outputNormPlotJoin$Capture_Solution) %in% unique(outputNormPlotJoin$Capture_5_Solution)

unique(outputNorm$Capture_Solution)
outputNormPlot <-
  outputNorm %>% 
  left_join(outputNormPlotJoin, by = c("Capture_Solution", "Capture_5_Solution")) %>% 
  mutate(Capture_5_Solution = factor(Capture_5_Solution,
                                     levels = c("ARIC11", "R21", "1RK1", "E5",
                                                "ARIC13", "V2G10", "V2A11", "43RCA",
                                                "RCH1", "R18", "RicE5",
                                                "RicE4", "RicE8", "BRIC10",
                                                "RicE7", "BRIC20", "R109"), 
                                     labels = c("RA35", "R21", "1RK1", "E5",
                                                "RA36", "V2G10", "V2A11", "43RCA-G1",
                                                "RCH1", "R18", "RicE5",
                                                "RicE4", "RicE8", "RB34",
                                                "RicE7", "RB37", "R109"),
                                     ordered = TRUE),
         Capture_Solution = factor(Capture_Solution,
                                     levels = c("ARIC11", "R21", "1RK1", "E5",
                                                "ARIC13", "V2G10", "V2A11", "43RCA",
                                                "RCH1", "R18", "RicE5",
                                                "RicE4", "RicE8", "BRIC10",
                                                "RicE7", "BRIC20", "R109"), 
                                   labels = c("RA35", "R21", "1RK1", "E5",
                                              "RA36", "V2G10", "V2A11", "43RCA-G1",
                                              "RCH1", "R18", "RicE5",
                                              "RicE4", "RicE8", "RB34",
                                              "RicE7", "RB37", "R109"),
                                   ordered = TRUE))

##
# Plot data
##

colorBlindBlack8  <- c("#000000", "#E69F00", "#56B4E9", "#009E73", 
                       "#F0E442", "#0072B2", "#D55E00", "#CC79A7")

group.colors <- c("A1" = "grey", 
                  "A2" = "grey",
                  "A3" = "grey",
                  "B1" = "grey",
                  "B2" = "grey",
                  "A1 + A2" = "#000000",
                  "A1 + A3" = "#E69F00",
                  "A2 + A3" = "#56B4E9",
                  "A1 + B1" = "#009E73",
                  "A1 + B2" = "#F0E442",
                  "A2 + B1" = "#0072B2",
                  "A2 + B2" = "#D55E00",
                  "A3 + B1" = "#CC79A7",
                  "A3 + B2" = wes_palette("FantasticFox1")[3],
                  "B1 + B2" = wes_palette("FantasticFox1")[5])


## Folgende Zeile ist auch T200 spezifisch
plotAll <- 
  outputNormPlot %>%
  filter(!is.na(Capture_Solution)) %>%
  filter(!is.na(Capture_5_Solution)) %>%
  filter(Capture_Solution != "MausIgG") %>%
  filter(Capture_5_Solution != "MausIgG") %>%
  ggplot(mapping = aes(x = as.numeric(time), y = RUYnorm, color = as.factor(bin_combined))) +
  #  geom_point() +
  geom_line(size = 2) +
  xlim(-100, 400) + 
  ylim(-100, 1200) +
  # guides(color="none")+
  scale_color_manual(values = group.colors) +
  labs(color = "Epitope bins")+
  ylab("Response (RU)") + 
  xlab("Time (s)")+
  facet_grid(Capture_Solution~Capture_5_Solution)+
  theme_bw() +
  theme(strip.background = element_blank()) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))

ggsave(paste("./output/", "plotall",".pdf", sep = ""),
       plot = plotAll,
       scale = 1,
       width = 35,
       height = 30,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)

ggsave(paste("./output/", "SFig_SPR_bin",".png", sep = ""),
       plot = plotAll,
       scale = 1,
       width = 35,
       height = 30,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)


ggsave(paste("./output/", "SFig_SPR_bin_V1",".png", sep = ""),
       plot = plotAll,
       scale = 1,
       width = 17.5,
       height = 15,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)
