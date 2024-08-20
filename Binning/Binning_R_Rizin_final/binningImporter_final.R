##
# binningImporter.R v 1.0
# Import Biacore SPR runs, which have been exported to Excel
# Performs data wrangling and manipulation to bring files
# to a final formate to be used in binningAnalyse.R script
# Daniel Stern
# Robert Koch Institute
# 16.08.2024 
# Import of two Excel files
# 1) Binning run using mouse capture chip
# 2) Binning run using human capture chip for humanized mAbs 
#    (43RCA-G1, E5, V2G10, V2A11)
# 3) Merge runs and correct runs with errors
##

# Load necessary libraries
library(tidyverse)  
library(readxl)     
library(reshape2)

# Import report point table from mouse capture binning run
rawDataBin <- read_excel("input/2022-05-05_Binning_Plant_VHH_MausCap.xls",
                         sheet = "Report Point Table",
                         skip = 2)
colnames(rawDataBin)[grepl("Rep", colnames(rawDataBin))] <- c("Report_Point")
colnames(rawDataBin)[grepl("RelResp", colnames(rawDataBin))] <- c("Response")

# Filter and select only needed vaciables and assays steps
rawDataBinSelection <- rawDataBin %>%
  filter(!Fc %in% c("1", "2", "3", "4")) %>%
  filter(AssayStep %in% c("Binning")) %>%       
  filter(Report_Point %in% c("capture_level",
                             "capture_level_2",
                             "capture_level_3",
                             "binding",
                             "capture_level_5")) %>%
  select(-one_of(c("Time [s]", "Window [s]", "AbsResp [RU]",
                   "SD", "Slope [RU/s]", "LRSD", "Baseline",
                   "AssayStep", "Assay Step Purpose", 
                   "Cycle Type", "Temp", "Buffer", "Sample_1_Ligand")))

# Reshape dataframe from tall to wide format. 
binningMuCap <- rawDataBinSelection %>%
  pivot_wider(names_from = Report_Point, values_from = Response) %>%
  mutate(capLevel = case_when(Fc == "2-1" ~ capture_level,
                              Fc == "3-1" ~ capture_level_2,
                              Fc == "4-1" ~ capture_level_3),
         cap = case_when(Fc == "2-1" ~ Capture_1_Solution,
                         Fc == "3-1" ~ Capture_2_Solution,
                         Fc == "4-1" ~ Capture_3_Solution)) %>%
  select(-one_of(c("Capture_2_Solution", "Capture_3_Solution", "capture_level",
                   "capture_level_2", "capture_level_3", "Capture_1_Solution", "Capture_4_Solution"))) %>%
  dplyr::rename(enh = Capture_5_Solution, samLevel = binding, 
                enhLevel = capture_level_5)


# Import report point table from human capture binning run
rawDataBin2 <- read_excel("input/2022-04-08_Binning_VHH_huCap.xls",
                          sheet = "Report Point Table",
                          skip = 2)
colnames(rawDataBin2)[grepl("Rep", colnames(rawDataBin2))] <- c("Report_Point")
colnames(rawDataBin2)[grepl("RelResp", colnames(rawDataBin2))] <- c("Response")

rawDataBinSelection2 <- rawDataBin2 %>%
  filter(!Fc %in% c("1", "2", "3", "4")) %>%
  filter(AssayStep %in% c("Binning")) %>%     
  filter(Report_Point %in% c("capture_level",
                             "capture_level_2",
                             "capture_level_3",
                             "binding",
                             "capture_level_5")) %>%
  select(-one_of(c("Time [s]", "Window [s]", "AbsResp [RU]",
                   "SD", "Slope [RU/s]", "LRSD", "Baseline",
                   "AssayStep", "Assay Step Purpose", 
                   "Cycle Type", "Temp", "Buffer", "Sample_1_Ligand")))

# Reshape dataframe from tall to wide format. 
binningHuCap <- rawDataBinSelection2 %>%
  pivot_wider(names_from = Report_Point, values_from = Response) %>%
  mutate(capLevel = case_when(Fc == "4-3" ~ capture_level),
         cap = case_when(Fc == "4-3" ~ Capture_1_Solution)) %>%
  select(-one_of(c("capture_level", "Capture_1_Solution", "Capture_2_Solution",
                   "capture_level_2"))) %>%
  dplyr::rename(enh = Capture_5_Solution, samLevel = binding, 
                enhLevel = capture_level_5) %>%
  mutate(capLevel = capLevel/2,
         samLevel = samLevel/2,
         enhLevel = enhLevel/2)

# Merge both dataframes to final dataframe
binning <-
  binningHuCap %>%
  rbind(binningMuCap) %>%
  filter(cap != "MausIgG")


# Delete all non-needed variable from environment
rm(list = ls(all.names = TRUE)[grep("raw", ls(all.names = TRUE))],
   binningHuCap, binningMuCap)

