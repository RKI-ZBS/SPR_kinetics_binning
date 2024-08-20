##
# binningImporter.R v 1.0
# Diese Skript importiert als Excel-Files exportierte Biacore-Läufe
# und bringt diese in ein Format, um mit dem binningAnaylse.R-Skriptes
# weiter bearbeitet zu werden
# 10.05.2022 DS
# Angepasstes Skript:Import von zwei Exceltabellen
# 1) Großer Lauf mit Maus-Capture Chip
# 2) Lauf mit Human-Capture mit Antikörpern mit humanem Fc-Teil 
#    (43RCA-G1, E5, V2G10, V2A11)
# 3) Zusammenführen der Daten und Korrektur der fehlerhaften Läufe
##

# 01: Vorbereitung des Workspace und Laden der benötigten Pakete----------------
rm(list = ls(all.names = TRUE)) # Liest alle Variablenein und löscht sie
library(tidyverse)  # Einlesen von dplyr für diese Session
library(readxl)     # Einlesen der Excel-Datei
library(reshape2)   # Umformung der Excel-Datei


# Import der Daten des Hauptversuchs
rawDataBin <- read_excel("input/2022-05-05_Binning_Plant_VHH_MausCap.xls",
                         sheet = "Report Point Table",
                         skip = 2)
colnames(rawDataBin)[grepl("Rep", colnames(rawDataBin))] <- c("Report_Point")
colnames(rawDataBin)[grepl("RelResp", colnames(rawDataBin))] <- c("Response")

# Auswahl nur der für die weitere Bearbeitung benötigten Säulen und Reihen
rawDataBinSelection <- rawDataBin %>%
  filter(!Fc %in% c("1", "2", "3", "4")) %>%  # Auswahl der Differenzen Fcs
  filter(AssayStep %in% c("Binning")) %>%        # Weglassen von Startup-Zyklus
  filter(Report_Point %in% c("capture_level",
                             "capture_level_2",
                             "capture_level_3",
                             "binding",
                             "capture_level_5")) %>%
  select(-one_of(c("Time [s]", "Window [s]", "AbsResp [RU]",
                   "SD", "Slope [RU/s]", "LRSD", "Baseline",
                   "AssayStep", "Assay Step Purpose", 
                   "Cycle Type", "Temp", "Buffer", "Sample_1_Ligand")))


# 03: Umwandeln des Dataframes -------------------------------------------------
# Umwandeln von tall zu wide Format. key: Report_Point, value: Response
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


# Import des Binnings mti dem Human-Capture-Chip
rawDataBin2 <- read_excel("input/2022-04-08_Binning_VHH_huCap.xls",
                          sheet = "Report Point Table",
                          skip = 2)
colnames(rawDataBin2)[grepl("Rep", colnames(rawDataBin2))] <- c("Report_Point")
colnames(rawDataBin2)[grepl("RelResp", colnames(rawDataBin2))] <- c("Response")

rawDataBinSelection2 <- rawDataBin2 %>%
  filter(!Fc %in% c("1", "2", "3", "4")) %>%  # Auswahl der Differenzen Fcs
  filter(AssayStep %in% c("Binning")) %>%        # Weglassen von Startup-Zyklus
  filter(Report_Point %in% c("capture_level",
                             "capture_level_2",
                             "capture_level_3",
                             "binding",
                             "capture_level_5")) %>%
  select(-one_of(c("Time [s]", "Window [s]", "AbsResp [RU]",
                   "SD", "Slope [RU/s]", "LRSD", "Baseline",
                   "AssayStep", "Assay Step Purpose", 
                   "Cycle Type", "Temp", "Buffer", "Sample_1_Ligand")))

# 03: Umwandeln des Dataframes -------------------------------------------------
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

# 04: Zusammenfügen des finalen Dataframes aus beiden Experimenten
binning <-
  binningHuCap %>%
  rbind(binningMuCap) %>%
  filter(cap != "MausIgG")


# 05: Löschen der nicht mehr benötigten daten
rm(list = ls(all.names = TRUE)[grep("raw", ls(all.names = TRUE))],
   binningHuCap, binningMuCap)

