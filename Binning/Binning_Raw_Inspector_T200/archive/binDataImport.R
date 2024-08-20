##
# Clean workspace
##

rm(list = ls(all.names = TRUE))


##
# Install packages
##

packageList <- c("XLConnect",
                 "tidyverse",
                 "reshape2",
                 "ggplot2",
                 "data.table",
                 "stringi", 
                 "plotly",
                 "readxl",
                 "tidyr", 
                 "wesanderson")

ipak <- function(pkg){
  new.pkg <- pkg[!(pkg %in% installed.packages()[, "Package"])]
  if (length(new.pkg)) 
    install.packages(new.pkg, dependencies = TRUE)
  sapply(pkg, require, character.only = TRUE)
}

ipak(packageList)



####
# Data import

####
# 1 Read raw data file curves Maus Capture Chip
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

####
# Change variable types
output$cycle <- as.numeric(output$cycle)
output$time <- as.numeric(output$time)
output$RU <- as.numeric(sub(",", ".", output$RU, fixed = TRUE))
rm(list = ls()[grepl("input", ls())])

####
# Import Report Point table
rawDataBin <- read_excel("input/2022-05-05_Binning_Plant_VHH_MausCap.xls",
                         sheet = "Report Point Table",
                         skip = 2)
##
# Select only relevant columns and rows
# Different between X100 and T200
##

## Die folgende Zeilen sind T200-spezifisch!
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
  dplyr::rename(Time = `Time [s]`)

rawDataBinSmallxNorm$RelResp <- as.numeric(rawDataBinSmallxNorm$RelResp)
rawDataBinSmallxNorm$AbsResp <- as.numeric(rawDataBinSmallxNorm$AbsResp)

####
# Joint and mutate to normalize curves to output

outputYNorm <-
  left_join(output, rawDataBinSmallxNorm, by = c("cycle" = "cycle",
                                                 "flowcell" = "Fc"))

outputYNorm <-
  outputYNorm %>%
  mutate(RUYnorm = RU - AbsResp)

outputNorm <-
  outputYNorm %>%
  mutate(time = time - Time)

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
outputNorm <-
  outputNorm %>%
  mutate(bin_enhance = case_when(Capture_5_Solution %in% c("ARIC11", "ARIC13", "R21", "1RK1", "E5") ~ "A1",
                                 Capture_5_Solution %in% c("V2G10", "V2A11", "43RCA") ~ "A2",
                                 Capture_5_Solution %in% c("RCH1", "R18", "RicE5") ~ "A3",
                                 Capture_5_Solution %in% c("RicE4", "RicE8", "BRIC10") ~ "B1",
                                 Capture_5_Solution %in% c("RicE7", "BRIC20", "R109") ~ "B2")) %>%
  mutate(bin_capture = case_when(Capture_Solution %in% c("ARIC11", "ARIC13", "R21", "1RK1", "E5") ~ "A1",
                                 Capture_Solution %in% c("V2G10", "V2A11", "43RCA") ~ "A2",
                                 Capture_Solution %in% c("RCH1", "R18", "RicE5") ~ "A3",
                                 Capture_Solution %in% c("RicE4", "RicE8", "BRIC10") ~ "B1",
                                 Capture_Solution %in% c("RicE7", "BRIC20", "R109") ~ "B2")) %>%
  mutate(Capture_5_Solution = factor(Capture_5_Solution,
                                     levels = c("ARIC11", "ARIC13", "R21", "1RK1", "E5",
                                                "V2G10", "V2A11", "43RCA",
                                                "RCH1", "R18", "RicE5",
                                                "RicE4", "RicE8", "BRIC10",
                                                "RicE7", "BRIC20", "R109"), ordered = TRUE),
         Capture_Solution = factor(Capture_Solution,
                                   levels = c("ARIC11", "ARIC13", "R21", "1RK1", "E5",
                                              "V2G10", "V2A11", "43RCA",
                                              "RCH1", "R18", "RicE5",
                                              "RicE4", "RicE8", "BRIC10",
                                              "RicE7", "BRIC20", "R109"), ordered = TRUE)) %>%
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
  outputNorm %>%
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
  labs(color = "Enhancement antibody")+
  xlab("RU") + 
  ylab("time (s)")+
  facet_grid(Capture_Solution~Capture_5_Solution)+
  theme_bw() +
  theme(strip.background = element_blank()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(paste("./output/", "plotall",".png", sep = ""),
       plot = plotAll,
       scale = 1,
       width = 35,
       height = 30,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)

#ggplotly(plotOutput)

plotDifferentBin <-
  outputNorm %>%
  filter(!is.na(Capture_Solution)) %>%
  filter(!is.na(Capture_5_Solution)) %>%
  filter(Capture_Solution != "MausIgG") %>%
  filter(Capture_5_Solution != "MausIgG") %>%
  filter(bin_capture != bin_enhance) %>%
  ggplot(mapping = aes(x = as.numeric(time), y = RUYnorm, color = (Capture_5_Solution))) +
  #  geom_point() +
  geom_line() +
  xlim(-100, 400) + 
  ylim(-100, 1200) +
  #guides(color=FALSE)+
  labs(color = "Enhancement antibody")+
  theme(legend.position = "bottom")+
  ylab("RU") + 
  xlab("time (s)")+
  facet_wrap("Capture_Solution")+
  theme_bw() +
  theme(strip.background = element_blank()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(paste("./output/", "plotDifferentBin",".png", sep = ""),
       plot = plotDifferentBin,
       scale = 1,
       width = 20,
       height = 16,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)

plotSameBin <-
  outputNorm %>%
  filter(!is.na(Capture_Solution)) %>%
  filter(!is.na(Capture_5_Solution)) %>%
  filter(Capture_Solution != "MausIgG") %>%
  filter(Capture_5_Solution != "MausIgG") %>%
  filter(bin_capture == bin_enhance) %>%
  ggplot(mapping = aes(x = as.numeric(time), y = RUYnorm, color = (Capture_5_Solution))) +
  #  geom_point() +
  geom_line() +
  xlim(-100, 400) + 
  ylim(-100, 1200) +
  #guides(color=FALSE)+
  labs(color = "Enhancement antibody")+
  theme(legend.position = "bottom")+
  ylab("RU") + 
  xlab("time (s)")+
  facet_wrap("Capture_Solution")+
  theme_bw() +
  theme(strip.background = element_blank()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(paste("./output/", "plotSameBin",".png", sep = ""),
       plot = plotSameBin,
       scale = 1,
       width = 20,
       height = 16,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)
#####
# Plot single bins


# "A1 + A2" = "#000000"

plotBinA1A2 <-
  outputNorm %>%
  filter(!is.na(Capture_Solution)) %>%
  filter(!is.na(Capture_5_Solution)) %>%
  filter(Capture_Solution != "MausIgG") %>%
  filter(Capture_5_Solution != "MausIgG") %>%
  filter(bin_combined %in% c("A1", "A2", "A1 + A2")) %>%
  # filter(bin_capture == bin_enhance) %>%
  ggplot(mapping = aes(x = as.numeric(time), y = RUYnorm, color = as.factor(Capture_5_Solution))) +
  #  geom_point() +
  geom_line() +
  xlim(-100, 400) + 
  ylim(-100, 1200) +
  #guides(color=FALSE)+
  labs(color = "Enhancement antibody")+
  scale_color_manual(values = colorBlindBlack8) +
  theme(legend.position = "bottom")+
  ylab("RU") + 
  xlab("time (s)")+
  facet_wrap("Capture_Solution")+
  theme_bw() +
  theme(strip.background = element_blank()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(paste("./output/", "plotBinA1A2",".png", sep = ""),
       plot = plotBinA1A2,
       scale = 1,
       width = 20,
       height = 16,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)



# "A1 + A3" = "#E69F00",


plotBinA1A3 <-
  outputNorm %>%
  filter(!is.na(Capture_Solution)) %>%
  filter(!is.na(Capture_5_Solution)) %>%
  filter(Capture_Solution != "MausIgG") %>%
  filter(Capture_5_Solution != "MausIgG") %>%
  filter(bin_combined %in% c("A1", "A3", "A1 + A3")) %>%
  # filter(bin_capture == bin_enhance) %>%
  ggplot(mapping = aes(x = as.numeric(time), y = RUYnorm, color = as.factor(Capture_5_Solution))) +
  #  geom_point() +
  geom_line() +
  xlim(-100, 400) + 
  ylim(-100, 1200) +
  #guides(color=FALSE)+
  labs(color = "Enhancement antibody")+
  scale_color_manual(values = colorBlindBlack8) +
  theme(legend.position = "bottom")+
  ylab("RU") + 
  xlab("time (s)")+
  facet_wrap("Capture_Solution")+
  theme_bw() +
  theme(strip.background = element_blank()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(paste("./output/", "plotBinA1A3",".png", sep = ""),
       plot = plotBinA1A3,
       scale = 1,
       width = 20,
       height = 16,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)


# "A2 + A3" = "#56B4E9",

plotBinA2A3 <-
  outputNorm %>%
  filter(!is.na(Capture_Solution)) %>%
  filter(!is.na(Capture_5_Solution)) %>%
  filter(Capture_Solution != "MausIgG") %>%
  filter(Capture_5_Solution != "MausIgG") %>%
  filter(bin_combined %in% c("A2", "A3", "A2 + A3")) %>%
  # filter(bin_capture == bin_enhance) %>%
  ggplot(mapping = aes(x = as.numeric(time), y = RUYnorm, color = as.factor(Capture_5_Solution))) +
  #  geom_point() +
  geom_line() +
  xlim(-100, 400) + 
  ylim(-100, 1200) +
  #guides(color=FALSE)+
  labs(color = "Enhancement antibody")+
  scale_color_manual(values = colorBlindBlack8) +
  theme(legend.position = "bottom")+
  ylab("RU") + 
  xlab("time (s)")+
  facet_wrap("Capture_Solution")+
  theme_bw() +
  theme(strip.background = element_blank()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(paste("./output/", "plotBinA2A3",".png", sep = ""),
       plot = plotBinA2A3,
       scale = 1,
       width = 20,
       height = 16,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)

# "A1 + B1" = "#009E73",

plotBinA1B1 <-
  outputNorm %>%
  filter(!is.na(Capture_Solution)) %>%
  filter(!is.na(Capture_5_Solution)) %>%
  filter(Capture_Solution != "MausIgG") %>%
  filter(Capture_5_Solution != "MausIgG") %>%
  filter(bin_combined %in% c("A1", "B1", "A1 + B1")) %>%
  # filter(bin_capture == bin_enhance) %>%
  ggplot(mapping = aes(x = as.numeric(time), y = RUYnorm, color = as.factor(Capture_5_Solution))) +
  #  geom_point() +
  geom_line() +
  xlim(-100, 400) + 
  ylim(-100, 1200) +
  #guides(color=FALSE)+
  labs(color = "Enhancement antibody")+
  scale_color_manual(values = colorBlindBlack8) +
  theme(legend.position = "bottom")+
  ylab("RU") + 
  xlab("time (s)")+
  facet_wrap("Capture_Solution")+
  theme_bw() +
  theme(strip.background = element_blank()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(paste("./output/", "plotBinA1B1",".png", sep = ""),
       plot = plotBinA1B1,
       scale = 1,
       width = 20,
       height = 16,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)


# "A1 + B2" = "#F0E442",

plotBinA1B2 <-
  outputNorm %>%
  filter(!is.na(Capture_Solution)) %>%
  filter(!is.na(Capture_5_Solution)) %>%
  filter(Capture_Solution != "MausIgG") %>%
  filter(Capture_5_Solution != "MausIgG") %>%
  filter(bin_combined %in% c("A1", "B2", "A1 + B2")) %>%
  # filter(bin_capture == bin_enhance) %>%
  ggplot(mapping = aes(x = as.numeric(time), y = RUYnorm, color = as.factor(Capture_5_Solution))) +
  #  geom_point() +
  geom_line() +
  xlim(-100, 400) + 
  ylim(-100, 1200) +
  #guides(color=FALSE)+
  labs(color = "Enhancement antibody")+
  scale_color_manual(values = colorBlindBlack8) +
  theme(legend.position = "bottom")+
  ylab("RU") + 
  xlab("time (s)")+
  facet_wrap("Capture_Solution")+
  theme_bw() +
  theme(strip.background = element_blank()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(paste("./output/", "plotBinA1B2",".png", sep = ""),
       plot = plotBinA1B2,
       scale = 1,
       width = 20,
       height = 16,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)


# "A2 + B1" = "#0072B2",

plotBinA2B1 <-
  outputNorm %>%
  filter(!is.na(Capture_Solution)) %>%
  filter(!is.na(Capture_5_Solution)) %>%
  filter(Capture_Solution != "MausIgG") %>%
  filter(Capture_5_Solution != "MausIgG") %>%
  filter(bin_combined %in% c("A2", "B1", "A2 + B1")) %>%
  # filter(bin_capture == bin_enhance) %>%
  ggplot(mapping = aes(x = as.numeric(time), y = RUYnorm, color = as.factor(Capture_5_Solution))) +
  #  geom_point() +
  geom_line() +
  xlim(-100, 400) + 
  ylim(-100, 1200) +
  #guides(color=FALSE)+
  labs(color = "Enhancement antibody")+
  scale_color_manual(values = colorBlindBlack8) +
  theme(legend.position = "bottom")+
  ylab("RU") + 
  xlab("time (s)")+
  facet_wrap("Capture_Solution")+
  theme_bw() +
  theme(strip.background = element_blank()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(paste("./output/", "plotBinA2B1",".png", sep = ""),
       plot = plotBinA2B1,
       scale = 1,
       width = 20,
       height = 16,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)


# "A2 + B2" = "#D55E00",

plotBinA2B2 <-
  outputNorm %>%
  filter(!is.na(Capture_Solution)) %>%
  filter(!is.na(Capture_5_Solution)) %>%
  filter(Capture_Solution != "MausIgG") %>%
  filter(Capture_5_Solution != "MausIgG") %>%
  filter(bin_combined %in% c("A2", "B2", "A2 + B2")) %>%
  # filter(bin_capture == bin_enhance) %>%
  ggplot(mapping = aes(x = as.numeric(time), y = RUYnorm, color = as.factor(Capture_5_Solution))) +
  #  geom_point() +
  geom_line() +
  xlim(-100, 400) + 
  ylim(-100, 1200) +
  #guides(color=FALSE)+
  labs(color = "Enhancement antibody")+
  scale_color_manual(values = colorBlindBlack8) +
  theme(legend.position = "bottom")+
  ylab("RU") + 
  xlab("time (s)")+
  facet_wrap("Capture_Solution")+
  theme_bw() +
  theme(strip.background = element_blank()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(paste("./output/", "plotBinA2B2",".png", sep = ""),
       plot = plotBinA2B2,
       scale = 1,
       width = 20,
       height = 16,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)

# "A3 + B1" = "#CC79A7",

plotBinA3B1 <-
  outputNorm %>%
  filter(!is.na(Capture_Solution)) %>%
  filter(!is.na(Capture_5_Solution)) %>%
  filter(Capture_Solution != "MausIgG") %>%
  filter(Capture_5_Solution != "MausIgG") %>%
  filter(bin_combined %in% c("A3", "B1", "A3 + B1")) %>%
  # filter(bin_capture == bin_enhance) %>%
  ggplot(mapping = aes(x = as.numeric(time), y = RUYnorm, color = as.factor(Capture_5_Solution))) +
  #  geom_point() +
  geom_line() +
  xlim(-100, 400) + 
  ylim(-100, 1200) +
  #guides(color=FALSE)+
  labs(color = "Enhancement antibody")+
  scale_color_manual(values = colorBlindBlack8) +
  theme(legend.position = "bottom")+
  ylab("RU") + 
  xlab("time (s)")+
  facet_wrap("Capture_Solution")+
  theme_bw() +
  theme(strip.background = element_blank()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(paste("./output/", "plotBinA3B1",".png", sep = ""),
       plot = plotBinA3B1,
       scale = 1,
       width = 20,
       height = 16,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)


# "A3 + B2" = wes_palette("FantasticFox1")[3],
# "B1 + B2" = wes_palette("FantasticFox1")[5])

plotBinA3B2 <-
  outputNorm %>%
  filter(!is.na(Capture_Solution)) %>%
  filter(!is.na(Capture_5_Solution)) %>%
  filter(Capture_Solution != "MausIgG") %>%
  filter(Capture_5_Solution != "MausIgG") %>%
  filter(bin_combined %in% c("A3", "B2", "A3 + B2")) %>%
  # filter(bin_capture == bin_enhance) %>%
  ggplot(mapping = aes(x = as.numeric(time), y = RUYnorm, color = as.factor(Capture_5_Solution))) +
  #  geom_point() +
  geom_line() +
  xlim(-100, 400) + 
  ylim(-100, 1200) +
  #guides(color=FALSE)+
  labs(color = "Enhancement antibody")+
  scale_color_manual(values = colorBlindBlack8) +
  theme(legend.position = "bottom")+
  ylab("RU") + 
  xlab("time (s)")+
  facet_wrap("Capture_Solution")+
  theme_bw() +
  theme(strip.background = element_blank()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(paste("./output/", "plotBinA3B2",".png", sep = ""),
       plot = plotBinA3B2,
       scale = 1,
       width = 20,
       height = 16,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)


# "B1 + B2" = wes_palette("FantasticFox1")[5])

plotBinB1B2 <-
  outputNorm %>%
  filter(!is.na(Capture_Solution)) %>%
  filter(!is.na(Capture_5_Solution)) %>%
  filter(Capture_Solution != "MausIgG") %>%
  filter(Capture_5_Solution != "MausIgG") %>%
  filter(bin_combined %in% c("B1", "B2", "B1 + B2")) %>%
  # filter(bin_capture == bin_enhance) %>%
  ggplot(mapping = aes(x = as.numeric(time), y = RUYnorm, color = as.factor(Capture_5_Solution))) +
  #  geom_point() +
  geom_line() +
  xlim(-100, 400) + 
  ylim(-100, 1200) +
  #guides(color=FALSE)+
  labs(color = "Enhancement antibody")+
  scale_color_manual(values = colorBlindBlack8) +
  theme(legend.position = "bottom")+
  ylab("RU") + 
  xlab("time (s)")+
  facet_wrap("Capture_Solution")+
  theme_bw() +
  theme(strip.background = element_blank()) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(paste("./output/", "plotBinB1B2",".png", sep = ""),
       plot = plotBinB1B2,
       scale = 1,
       width = 20,
       height = 16,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE)
