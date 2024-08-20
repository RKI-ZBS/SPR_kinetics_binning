##### 
# Auswertung der SPR-Kinetik in Zusammenspiel mit den Neutralisationsdaten
# Stand der Auswertung: 16.07.2024
# Finale Auswertung:
# - Kontrolle des Datenimports, da in der Tabelle ein paar Doppelwerte fehlen,
#   obwohl die Kinetiken gemessen wurden. Soezifische Antikörperkinetiken, die fehlen
#     - 43RBA - Ricin D
#     - BRIC20 - Agglutinin
#     - V2G10 - Agglutinin
# - Beim Import der Agglutinin Interaktionen darauf achten, dass beiden 
#   Kinetiken bei der heterogenen Interaktion importiert werden.
#   Ausschluss von reinen Artefakten (carry-over Interaktionen)
# Bearbeiter: Daniel Stern RKI
####


# Load packages
packageList <- c("rio",
                 "tidyverse",
                 "rlist",
                 "viridis",
                 "rcartocolor",
                 "ggpubr",
                 "broom",
                 "scales",
                 "ggpubr", 
                 "ggthemes")

ipak <- function(pkg){
  new.pkg <- pkg[!(pkg %in% installed.packages()[, "Package"])]
  if (length(new.pkg)) 
    install.packages(new.pkg, dependencies = TRUE)
  sapply(pkg, require, character.only = TRUE)
}

ipak(packageList)

# install.packages("devtools")
# devtools::install_github("deepankardatta/blandr")
library(blandr)

rm(list = ls(all.names = TRUE))




#####
# Import der ausgewerteten kinetischen Bindungsdaten der beiden Läufe
# Messung im Rahmen der Charakterisierung der Eurobiotox-Antikörper aus Ausgewerteten Daten
# Pfad zu den Ergebnissen: S:\Wissdaten\ZBS3_Daten\Daniel Stern\Eurobiotox\SPR_mAbs_CEA_RKI\Ergebnisse
# Versuchsparameter: "S:\Wissdaten\ZBS3_Daten\Daniel Stern\Eurobiotox\SPR_mAbs_CEA_RKI\Planung\SPR\20181018 SPR-Messungen.docx"
kineticsOld <- import("input/excel/20181022_Auswertung_Ricin_mAbs_Tabelle_Zusammen.xlsx") %>%
  rename(ka = 'ka (M-1s-1)',
         kd = 'kd (s-1)',
         KD = 'KD (M)') %>%
  select(Run, mAb, Antigene, ka, kd, KD, Rmax)

# Messung im Rahmen des PLANT-Projektes aus den Rohdaten
# Pfad zu den Ergebnissen: "S:\Projekte\ZBS3_ZBS7_PLANT\WP5\Experimente\2021_06_07_SPR_Binning_Kinetik_Ricin_mAbs\Ergebnisse\20210920_Kinetics_mAbs_Ricin_all_mAbs.xls"
# Versuchsparameter: "S:\Projekte\ZBS3_ZBS7_PLANT\WP5\Experimente\2021_06_07_SPR_Binning_Kinetik_Ricin_mAbs\Planung\20210915_SPR_Kinetik_Ricin_CEA_RKI.docx"
path <- c("input/excel/20210920_Kinetics_mAbs_Ricin_all_mAbs.xls")

# Einlesen aller Sheets aus der Excel-Datei, die mit der Auswertungssoftware erzeugt wurde,mit dem purrr Paket
rawDataInputList <-
  path %>%
  readxl::excel_sheets() %>%
  purrr::set_names() %>%
  purrr:::map(readxl::read_excel, path = path)

# Einlesen der Sheets, die Kinetik-Auswertungen enthält
outListMabs <- list()
for(i in c(10:length(rawDataInputList))){
  mAb <- as.character(rawDataInputList[[i]][3,2])
  Analyte <- as.character(rawDataInputList[[i]][4,2])
  model <- as.character(rawDataInputList[[i]][8,2])
  names <- as.character(rawDataInputList[[i]][12,2:12])
  data <- rawDataInputList[[i]][13,2:12]
  names(data) <- names
  data <-
    data %>%
    mutate(mAb = mAb,
           Analyte = Analyte,
           model = model)
  outListMabs[[i-9]] <- as_tibble(data)
}

# Trennung der Ergebnisse, die mittels 1:1 und mittels heterogenem Ligandem gemessen wurden
outListMabsLangmuir <- list()
outListMabsHetLig <- list()
for(i in c(1:length(outListMabs))){
  if_else(outListMabs[[i]]$model == "1:1 Binding", outListMabsLangmuir[[i]] <- outListMabs[i],
          outListMabsHetLig[[i]] <- outListMabs[i])
}
outListMabsLangmuir <- 
  rlist:::subset.list(outListMabs, model == "1:1 Binding")
outListMabsHetLig <- 
  rlist:::subset.list(outListMabs, model != "1:1 Binding")

# Zusammenfassung der Listen in Dataframes
kineticsLangmuir <-
  do.call(rbind, outListMabsLangmuir)
kineticsHetLig <-
  do.call(rbind, outListMabsHetLig)

# Umbennenen/Anpassung der Daten an Format der alten Daten
kineticsNew <-
  kineticsLangmuir %>%
  mutate(Run = 2,
         mAb = mAb,
         Antigene = Analyte,
         ka = as.numeric(`ka (1/Ms)`),
         kd = as.numeric(`kd (1/s)`),
         KD = as.numeric(`KD (M)`),
         Rmax = as.numeric(`Rmax (RU)`)) %>%
  select(Run, mAb, Antigene:Rmax) %>%
  group_by(mAb, Antigene) %>% 
  mutate(grouped_id = row_number()) %>%
  mutate(Run = Run + grouped_id) %>%
  select(-grouped_id)



##### Auswertung der Kinetik der Hu-Fc-Antikörper
pathHuFc <- c("input/excel/2022-04-06_Kinetics_VHH_huCap_2.xls")

# Einlesen aller Sheets aus der Excel-Datei, die mit der Auswertungssoftware erzeugt wurde,mit dem purrr Paket
rawDataInputListHuFc <-
  pathHuFc %>%
  readxl::excel_sheets() %>%
  purrr::set_names() %>%
  purrr:::map(readxl::read_excel, path = pathHuFc)

# Einlesen der Sheets, die Kinetik-Auswertungen enthält
outListMabsHuFc <- list()
for(i in c(8:length(rawDataInputListHuFc))){
  mAb <- as.character(rawDataInputListHuFc[[i]][3,2])
  Analyte <- as.character(rawDataInputListHuFc[[i]][4,2])
  model <- as.character(rawDataInputListHuFc[[i]][8,2])
  names <- as.character(rawDataInputListHuFc[[i]][12,2:12])
  data <- rawDataInputListHuFc[[i]][13,2:12]
  names(data) <- names
  data <-
    data %>%
    mutate(mAb = mAb,
           Analyte = Analyte,
           model = model)
  outListMabsHuFc[[i-7]] <- as_tibble(data)
}

# Trennung der Ergebnisse, die mittels 1:1 und mittels heterogenem Ligandem gemessen wurden
outListMabsLangmuirHuFc <- list()
outListMabsHetLigHuFc <- list()
for(i in c(1:length(outListMabsHuFc))){
  if_else(outListMabsHuFc[[i]]$model == "1:1 Binding", outListMabsLangmuirHuFc[[i]] <- outListMabsHuFc[i],
          outListMabsHetLigHuFc[[i]] <- outListMabsHuFc[i])
}
outListMabsLangmuirHuFc <- 
  rlist:::subset.list(outListMabsHuFc, model == "1:1 Binding")
outListMabsHetLigHuFc <- 
  rlist:::subset.list(outListMabsHuFc, model != "1:1 Binding")

# Zusammenfassung der Listen in Dataframes
kineticsLangmuirHuFc <-
  do.call(rbind, outListMabsLangmuirHuFc)
kineticsHetLigHuFc <-
  do.call(rbind, outListMabsHetLigHuFc)

# Umbennenen/Anpassung der Daten an Format der alten Daten
kineticsNewHuFc <-
  kineticsLangmuirHuFc %>%
  mutate(Run = 4,
         mAb = mAb,
         Antigene = Analyte,
         ka = as.numeric(`ka (1/Ms)`),
         kd = as.numeric(`kd (1/s)`),
         KD = as.numeric(`KD (M)`),
         Rmax = as.numeric(`Rmax (RU)`)) %>%
  select(Run, mAb, Antigene:Rmax) %>%
  group_by(mAb, Antigene) %>% 
  mutate(grouped_id = row_number()) %>%
  mutate(Run = Run + grouped_id) %>%
  select(-grouped_id)
#####



# Zusammenfassung der Kinetik-Daten
# Zusammen der 1:1 fits
kineticsCombined <-
  kineticsOld %>%
  rbind(kineticsNew) %>%
  rbind(kineticsNewHuFc)

# Zusammenfassung der Het Lig Fits
kineticsCombinedHetLig <-
  rbind(kineticsHetLig) %>% 
  rbind(kineticsHetLigHuFc)

# Filtern der Daten, die nur 1:1 Kinetiken enthalten (auch bei alten Daten)
kineticsCombinedClean <-
  kineticsCombined %>%
  mutate(mAb = case_when(mAb == "RB34" ~ "BRIC10",
                         mAb == "RB37" ~ "BRIC20",
                         mAb == "43RCA-G1" ~ "43RCA",
                         TRUE ~ mAb)) %>% 
  mutate(fit = "1:1 Langmuir",
         interaction = case_when(mAb %in% c("1RK1", "ARIC11", "ARIC13", "BRIC10", "BRIC20", "BRIC22", "R21", "RCH1", "RicE4", "RicE8") &
                                   Antigene == "Agglutinin" ~ "No binding",
                                 mAb %in% c("ARK4") &
                                   Antigene %in% c("Ricin", "Ricin D") ~ "No binding",
                                 mAb %in% c("BRIC20", "BRIC22") &
                                   Antigene %in% c("Ricin E") ~ "No binding",
                                 mAb %in% c("R109", "R18", "RicE5") &
                                   Antigene == "Agglutinin" ~ "Heterogeneous",
                                 mAb %in% c("R109", "BRIC10") &
                                   Antigene == "Ricin E" ~ "Heterogeneous",
                                 mAb %in% c("RicE7") &
                                   Antigene == "Ricin D" ~ "Heterogeneous",
                                 TRUE ~ "1:1 Langmuir"))

####



#####
# Import der Bindungskurven, um durch Fitting der off-rates die Kinetiken
# zu verbessern

####
# Hintergrund:
# Da die Fits vor allem der sehr hoch-affinen Antikörper nicht besonders gut 
# waren vor allem was die off-rates anbelangt, soll mit einer manuellen Auswertung
# und dem Fitting der off-rates alleine in R versucht werden, ob zuverlässigere 
# Daten aus den Bindungskurven extrakiert werden können
# CAVE: Die schlechten Fits wurde mit den falschen Verdünnungsreihen erziehlt!
# Eventuell muss nochmal geschaut werden, ob die ursprünglichen Fits schon besser
# werden, wenn man diesen Fehler korrigiert hat.
# Nachtrag: Im Protokoll wurde der Fehler korrigiert, die Verdünnungen waren 
# doch richtig pipettiert worden
####


#####
# Dev: Import-Funktion für die verschiedenen Kurven aus den Rohdaten
importCurves <- function(inputFileList){
  inputDF <- read.table(inputFileList, header = TRUE, sep = "\t")
  
  # Umbenennung der Namen, da hier das Problem liegt
  namesInputDF <- names(inputDF)
  i <- 1
  for (i in 1:length(namesInputDF)){
    if (grepl("fit_X|fit_Y", namesInputDF[i])){
      namesInputDF[i] <- "Fitted"
      namesInputDF[i] <- paste(namesInputDF[i], namesInputDF[i-2], sep = ".")
    }
  }
  names(inputDF) <- namesInputDF
  inputDFGathered <- gather(inputDF, key, value)
  inputDFSeparated <- separate(inputDFGathered, key, c( "name", "data" ), sep = "_")
  inputDFX <- filter(inputDFSeparated, data == "X")
  inputDFY <- filter(inputDFSeparated, data == "Y")
  inputDFSeparatedbin <- bind_cols(inputDFX, inputDFY)
  inputDFSeparatedbin <- select(inputDFSeparatedbin, c("name...1", "value...3", "value...6"))
  names(inputDFSeparatedbin) <- c("name", "time", "RU")
  inputDFSeparated2 <- separate(inputDFSeparatedbin, name, c( "type", "name2" ), sep = 6)
  inputDFSeparated2$type <- gsub("[.]","",inputDFSeparated2$type)
  inputDFSeparated2$name2 <- gsub("^.","",inputDFSeparated2$name2)
  inputDFSeparated2$name2 <- gsub("Cycle..","",inputDFSeparated2$name2)
  inputDFSeparated3 <- separate(inputDFSeparated2, name2, c( "cycle", "name3" ), sep = "\\.", extra = "merge")
  inputDFSeparated3$name3 <- gsub("^.","",inputDFSeparated3$name3)
  inputDFSeparated4 <- separate(inputDFSeparated3, name3, c( "antigene", "concentration" ), sep = "\\.", extra = "merge")
  inputDFSeparated4$concentration <- gsub("^.","",inputDFSeparated4$concentration)
  output <- inputDFSeparated4
  output$time <- as.numeric(sub(",", ".", output$time, fixed = TRUE))
  output$RU <- as.numeric(sub(",", ".", output$RU, fixed = TRUE))
  return(output)
}


#####
# Import aller Kurven, die in dem entsprechenden Unterordner liegen
# Einlesen der Dateinamen
inputRun1 <- paste("./input/binding_curves/Run1/", 
                   list.files(path = "./input/binding_curves/Run1"), sep = "")

# Umbennen und aussortieren der nicht 1:1 gefitteten Daten
inputRun1 <-
  inputRun1 %>%
  str_replace_all("RB34", "BRIC10") %>%
  str_replace_all("RB37", "BRIC20") 
inputRun1clean <-
  inputRun1


# Einlesen und Speichern in einer Liste mit Hilfe der zuvor definierten Funktion
out_listRun1 <- list()
for(i in 1:length(inputRun1clean)){
  output <- importCurves(inputRun1clean[i])
  outname <- sub("./input/binding_curves/Run1/", "", inputRun1clean[i])
  outname <- sub(".txt", "", outname)
  output$name <- outname
  out_listRun1[[i]] <- output
  names(out_listRun1)[i] <- outname
  i = i + 1
}

outputDataframeRun1 <- do.call(rbind.data.frame, out_listRun1) %>%
  separate(name, c("mAb", "Antigene"), sep = "_") %>%
  mutate(run = 1)

#####
inputRun2 <- paste("./input/binding_curves/Run2/", 
                   list.files(path = "./input/binding_curves/Run2"), sep = "")

# Umbennen und aussortieren der nicht 1:1 gefitteten Daten
inputRun2 <-
  inputRun2 %>%
  str_replace_all("RB34", "BRIC10") %>%
  str_replace_all("RB37", "BRIC20") 

# 2022-05-19: Auskommentieren der Kurven mit heterogenem Fit: Einfügen von Spalte
# um die Fits dann in anderer Farb darstellen zu können
inputRun2clean <-
  inputRun2


out_listRun2 <- list()

for(i in 1:length(inputRun2clean)){
  output <- importCurves(inputRun2clean[i])
  outname <- sub("./input/binding_curves/Run2/", "", inputRun2clean[i])
  outname <- sub(".txt", "", outname)
  output$name <- outname
  out_listRun2[[i]] <- output
  names(out_listRun2)[i] <- outname
  i = i + 1
}

outputDataframeRun2 <- do.call(rbind.data.frame, out_listRun2) %>%
  separate(name, c("Antigene", "mAb"), sep = "_") %>%
  mutate(run = 2)



#####
inputRun3 <- paste("./input/binding_curves/Run3/", 
                   list.files(path = "./input/binding_curves/Run3"), sep = "")

# Umbennen und aussortieren der nicht 1:1 gefitteten Daten
inputRun3 <-
  inputRun3 %>%
  str_replace_all("RB34", "BRIC10") %>%
  str_replace_all("RB37", "BRIC20") 

inputRun3clean <-
  inputRun3


out_listRun3 <- list()

for(i in 1:length(inputRun3clean)){
  output <- importCurves(inputRun3clean[i])
  outname <- sub("./input/binding_curves/Run3/", "", inputRun3clean[i])
  outname <- sub(".txt", "", outname)
  output$name <- outname
  out_listRun3[[i]] <- output
  names(out_listRun3)[i] <- outname
  i = i + 1
}

outputDataframeRun3 <- do.call(rbind.data.frame, out_listRun3) %>%
  separate(name, c("mAb", "Antigene"), sep = "_") %>%
  mutate(run = 3)


#####
inputRun4 <- paste("./input/binding_curves/Run4/", 
                   list.files(path = "./input/binding_curves/Run4"), sep = "")

# Umbennen und aussortieren der nicht 1:1 gefitteten Daten
inputRun4 <-
  inputRun4 %>%
  str_replace_all("RB34", "BRIC10") %>%
  str_replace_all("RB37", "BRIC20") 

inputRun4clean <-
  inputRun4


out_listRun4 <- list()

for(i in 1:length(inputRun4clean)){
  output <- importCurves(inputRun4clean[i])
  outname <- sub("./input/binding_curves/Run4/", "", inputRun4clean[i])
  outname <- sub(".txt", "", outname)
  output$name <- outname
  out_listRun4[[i]] <- output
  names(out_listRun4)[i] <- outname
  i = i + 1
}

outputDataframeRun4 <- do.call(rbind.data.frame, out_listRun4) %>%
  separate(name, c("mAb", "Antigene"), sep = "_") %>%
  mutate(run = 4)


#####
inputRun5 <- paste("./input/binding_curves/Run5/", 
                   list.files(path = "./input/binding_curves/Run5"), sep = "")

inputRun5clean <-
  inputRun5


out_listRun5 <- list()

for(i in 1:length(inputRun5clean)){
  output <- importCurves(inputRun5clean[i])
  outname <- sub("./input/binding_curves/Run5/", "", inputRun5clean[i])
  outname <- sub(".txt", "", outname)
  output$name <- outname
  out_listRun5[[i]] <- output
  names(out_listRun5)[i] <- outname
  i = i + 1
}

outputDataframeRun5 <- do.call(rbind.data.frame, out_listRun5) %>%
  separate(name, c("mAb", "Antigene"), sep = "_") %>%
  mutate(run = 5)

#####
inputRun6 <- paste("./input/binding_curves/Run6/", 
                   list.files(path = "./input/binding_curves/Run6"), sep = "")

inputRun6clean <-
  inputRun6


out_listRun6 <- list()

for(i in 1:length(inputRun6clean)){
  output <- importCurves(inputRun6clean[i])
  outname <- sub("./input/binding_curves/Run6/", "", inputRun6clean[i])
  outname <- sub(".txt", "", outname)
  output$name <- outname
  out_listRun6[[i]] <- output
  names(out_listRun6)[i] <- outname
  i = i + 1
}

outputDataframeRun6 <- do.call(rbind.data.frame, out_listRun6) %>%
  separate(name, c("mAb", "Antigene"), sep = "_") %>%
  mutate(run = 6)





outputDataframe <-
  outputDataframeRun1 %>%
  rbind(outputDataframeRun2) %>%
  rbind(outputDataframeRun3) %>%
  rbind(outputDataframeRun4) %>%
  rbind(outputDataframeRun5) %>%
  rbind(outputDataframeRun6) %>%
  select(type, run, time, RU, mAb, Antigene) %>%
  # mutate(Model = case_when(Antigene == "Agglutinin" & !(mAb == "RicE7" |  mAb == "ARK4" | mAb == "V2A11" |
  #                                                         mAb == "V2G10" ) ~ "HetLig",
  #                          Antigene == "RicinE" & mAb == "BRIC10" ~ "HetLig",
  #                          Antigene == "RicinE" & mAb == "R109" ~ "HetLig",
  #                          Antigene == "RicinD" & mAb == "RicE7" ~ "HetLig",
  #                          mAb == "BRIC20" ~ "HetLig",
  #                          mAb == "BRIC22" ~ "HetLig",
  #                          TRUE ~ "1:1")) %>% 
  mutate(Model = case_when(mAb %in% c("1RK1", "ARIC11", "ARIC13", "BRIC10", "BRIC20", "BRIC22", "R21", "RCH1", "RicE4", "RicE8") &
                             Antigene == "Agglutinin" ~ "No binding",
                           mAb %in% c("ARK4") &
                             Antigene %in% c("Ricin", "Ricin D") ~ "No binding",
                           mAb %in% c("BRIC20", "BRIC22") &
                             Antigene %in% c("Ricin E") ~ "No binding",
                           mAb %in% c("R109", "R18", "RicE5") &
                             Antigene == "Agglutinin" ~ "Heterogeneous",
                           mAb %in% c("R109", "BRIC10") &
                             Antigene == "Ricin E" ~ "Heterogeneous",
                           mAb %in% c("RicE7") &
                             Antigene == "Ricin D" ~ "Heterogeneous",
                           TRUE ~ "1:1 Langmuir"))

## To Do: Hier noch bessere Differenzierung nach "No Binding" und den beiden Modellen
# Antikörper, die keine Bindung an Agglutinin zeigen
# c("1RK1", "ARIC11", "ARIC13", "BRIC10", "BRIC20", "BRIC22", "R21", "RCH1", "RicE4", "RicE8")
# Antikörper, die keine Bindung an Ricin oder Ricin D zeigen
# c("ARK4")
# 

# Aufräumen aller nicht mehr benötigter Daten
rm(list = ls(all.names = TRUE)[!(ls(all.names = TRUE) %in% c("kineticsCombinedClean", 
                                                             "kineticsCombinedHetLig", 
                                                             "outputDataframe"))])


#####
# Laden der Ergebnisse aus dem Epitopbinning
binningData <- import("input/binning/2022-06-21_Binning_Epitopes.xlsx")


#####
# Definieren der Farbpaletten
colorBlindBlack9  <- c(rgb(0, 110, 199, maxColorValue = 255), "#000000", "#E69F00", "#56B4E9", "#009E73", 
                       "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
colorBlindBlack8  <- c("#000000", "#E69F00", "#56B4E9", "#009E73", 
                       "#F0E442", "#0072B2", "#D55E00", "#CC79A7")
colorBlindBlack6  <- c("#000000", "#E69F00", "#56B4E9", "#009E73", 
                       "#F0E442", "#0072B2")
colorBlindBlack6Rev <-  c("#0072B2", "#F0E442", "#009E73", "#56B4E9", "#E69F00", "#000000")


#####
# Neues Fitting der offrate, um die hochaffinen Affinitäten aufzulösen
outputOffrate <- 
  outputDataframe %>%
  filter(time > 1000) %>%
  group_by(type, run, mAb, Antigene) %>%
  mutate(normRU = log(RU/max(RU)),
         time = time - 1000)

outplotList <- list()
for(i in 1:length(unique(outputOffrate$mAb))){
  outplot <-
    outputOffrate %>%
    filter(mAb == unique(outputOffrate$mAb)[i]) %>%
    ggplot(mapping =aes(x = time, y = normRU, color = type)) +
    geom_line() + 
    theme_bw() +
    ggtitle(unique(outputOffrate$mAb)[i]) +
    facet_grid(run ~ Antigene) +
    scale_y_continuous(name = "Response (RU normalized)") +
    scale_x_continuous(name = "Time (s)") +
    scale_color_manual(name = "Data", values = colorBlindBlack6, labels = c("Measured", "Fit")) +
    theme_bw()+
    theme(strip.background = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
  outplotList[[i]] <- outplot
  names(outplotList)[i] <- unique(outputOffrate$mAb)[i]
}


linearFit <-
  outputOffrate %>%
  filter(type == "Cycle") %>%
  group_by(mAb, Antigene, run) %>%
  do(model = tidy(lm(normRU ~ time, data = .))) %>%
  unnest(model) %>%
  mutate(Antigene = case_when(Antigene == "RicinD" ~ "Ricin D",
                              Antigene == "RicinE" ~ "Ricin E",
                              TRUE ~ Antigene))

kineticsCombinedCleanOffnew <-
  kineticsCombinedClean %>%
  dplyr::filter(!is.na(ka)) %>% 
  filter(interaction != "No binding") %>% 
  mutate(Run = if_else(mAb == "V2G10" & Antigene == "Agglutinin", 6, Run)) %>%
  left_join(linearFit, by = c("mAb", "Antigene", "Run" = "run")) 


plotComparison <- function(cycle){
  f <- function(x) kineticsCombinedCleanOffnew$estimate[cycle] + x*kineticsCombinedCleanOffnew$estimate[cycle+1]
  outplot <-
    outputOffrate %>%
    mutate(Antigene = case_when(Antigene == "RicinD" ~ "Ricin D",
                                Antigene == "RicinE" ~ "Ricin E",
                                TRUE ~ Antigene)) %>%
    filter(run == kineticsCombinedCleanOffnew$Run[cycle] &
             mAb == kineticsCombinedCleanOffnew$mAb[cycle] &
             Antigene == kineticsCombinedCleanOffnew$Antigene[cycle]) %>%
    ggplot(mapping =aes(x = time, y = normRU, color = type)) +
    geom_line() + 
    theme_bw() +
    ggtitle(paste(kineticsCombinedCleanOffnew$mAb[cycle],
                  kineticsCombinedCleanOffnew$Antigene[cycle],
                  kineticsCombinedCleanOffnew$Run[cycle], sep = " ")) +
    # facet_grid(run ~ Antigene) +
    scale_y_continuous(name = "RU norm") +
    scale_x_continuous(name = "Time (s)") +
    theme_bw()+
    theme(strip.background = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank()) +
    geom_function(fun = f, color = "red") +
    scale_color_manual(name = "Data", values = colorBlindBlack6, labels = c("Measured", "Fit", "New"))
  return(outplot)
}

outplotListCombined <- list()
for(i in seq(1,nrow(kineticsCombinedCleanOffnew),2)){
  outplotListCombined[[i]] <- plotComparison(i)
  names(outplotListCombined)[i] <- paste(kineticsCombinedCleanOffnew$mAb[i],
                                         kineticsCombinedCleanOffnew$Antigene[i],
                                         kineticsCombinedCleanOffnew$Run[i], sep = " ")
}


for(i in c(1:length(outplotListCombined[names(outplotListCombined) != ""]))){
  ggsave(paste("output/figures/", names(outplotListCombined[names(outplotListCombined) != ""])[i], ".png", sep = ""), 
         outplotListCombined[names(outplotListCombined) != ""][[i]], width = 6, height = 5, dpi = 300)
}


####
# Plot on-off-Plot

# Berechnung der Isobaren
kdLines <- seq(-2, -10, -1)
kaLines <- seq(4, 7, 1)
`kd (s-1)`<- rep(kdLines, length(kaLines))
`ka (M-1s-1)` <- rep(kaLines, each = length(kdLines))
isobars <- as.data.frame(cbind(`kd (s-1)`, `ka (M-1s-1)`))
isobars <- mutate(isobars, KD = `kd (s-1)`-`ka (M-1s-1)`)
isobarsFiltered <- 
  isobars %>%
  filter(KD >=-11 & KD < -7)

base_breaks <- function(n = 10){
  function(x) {
    axisTicks(log10(range(x, na.rm = TRUE)), log = TRUE, n = n)
  }
}

# Plotting für Ricin
plotRicinPlotnew <- 
  kineticsCombinedCleanOffnew %>%
  filter(term == "time") %>%
  filter(Antigene %in% c("Ricin D", "Ricin E", "Agglutinin")) %>%
  filter(interaction == "1:1 Langmuir") %>% 
  filter(mAb != "ARK4") %>% 
  group_by(mAb, Antigene) %>%
  summarize(meanka = mean(ka),
            meankd = mean(estimate*-1),
            sdka = sd(ka),
            sdkd = sd(estimate*-1)) %>%
  ggplot(mapping = aes(x = log10(meanka), y = log10(meankd), color = mAb))+
  geom_pointrange(aes(ymin = log10(meankd - sdkd), ymax = log10(meankd + sdkd))) +
  geom_pointrange(aes(xmin = log10(meanka - sdka), xmax = log10(meanka + sdka))) +
  labs(x = "ka (M-1s-1)",
       y = "kd (s-1)",
       color ="Antibody",
       shape = "Antigene",
       linetype = expression(italic(K)[italic(d)]*' isobars'))+
  # ggtitle("On-/Off Plot New Fit")+
  geom_line(data = isobarsFiltered, mapping = aes(x = `ka (M-1s-1)`, y = `kd (s-1)`,
                                                  linetype = as.factor(KD)), color = "grey")+
  scale_x_continuous(name = expression(italic(k)[italic(a)]*"("*M^"-1"*"s"^"-1"*")"),
                     breaks = seq(4,6), labels = (math_format(10^.x)), expand = c(0, 0)) +
  scale_y_continuous(name = expression(italic(k)[italic(d)]*"("*"s"^"-1"*")"),
                     breaks = seq(-2,-8), labels = (math_format(10^.x)), expand = c(0, 0)) +
  theme_bw()+
  coord_cartesian(ylim = c(-6, -3), xlim = c(4.5, 6)) +
  facet_grid(. ~ Antigene) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "top") +
  annotation_logticks()


ggsave("output/plotRicinPlotnew.png", plotRicinPlotnew, width = 16, height = 6)


####
# Export summary new fits
kineticsnewexport <-
  kineticsCombinedCleanOffnew %>%
  filter(term == "time") %>%
  filter(Antigene %in% c("Ricin D", "Ricin E", "Agglutinin")) %>%
  filter(interaction == "1:1 Langmuir") %>% 
  filter(mAb != "ARK4") %>% 
  mutate(kd_fit = estimate*-1,
         KD_fit = kd_fit/ka) %>%
  filter(kd_fit > 1e-6) %>% 
  group_by(mAb, Antigene) %>%
  summarize(meanka = format(mean(ka, na.rm = TRUE), scientific = TRUE, digits = 2),
            sdka = format(sd(ka, na.rm = TRUE), scientific = TRUE, digits = 2),
            meankd = format(mean(kd, na.rm = TRUE), scientific = TRUE, digits = 2),
            sdkd = format(sd(kd, na.rm = TRUE), scientific = TRUE, digits = 2),
            meanKD = format(mean(KD, na.rm = TRUE), scientific = TRUE, digits = 2),
            sdKD = format(sd(KD, na.rm = TRUE), scientific = TRUE, digits = 2),
            meankdfit = format(mean(kd_fit, na.rm = TRUE), scientific = TRUE, digits = 2),
            sdkdfit = format(sd(kd_fit, na.rm = TRUE), scientific = TRUE, digits = 2),
            meanKDfit = format(mean(KD_fit, na.rm = TRUE), scientific = TRUE, digits = 2), 
            sdKDfit = format(sd(KD_fit, na.rm = TRUE), scientific = TRUE, digits = 2),
            n = length(KD)) %>% 
  as.data.frame()

save(kineticsnewexport, file = "output/kineticsnewexport.Rdata")

##
# Erzeugen von zwei Inset Plots
# https://stackoverflow.com/questions/37867758/insetting-on-facet-grided-and-grid-arrangeed-plot

annotation_custom2 <- function (grob, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, data) 
{
  layer(data = data, stat = StatIdentity, position = PositionIdentity, 
        geom = ggplot2:::GeomCustomAnn,
        inherit.aes = FALSE, params = list(grob = grob, 
                                           xmin = xmin, xmax = xmax, 
                                           ymin = ymin, ymax = ymax))
}
outplotListCombined$`R109 Ricin D 1`


plotComparisonFits <-
  kineticsCombinedCleanOffnew %>%
  filter(term == "time") %>%
  filter(Antigene %in% c("Ricin D", "Ricin E", "Agglutinin")) %>%
  filter(interaction == "1:1 Langmuir") %>% 
  filter(mAb != "ARK4") %>% 
  # filter(Antigene != "Agglutinin") %>%
  mutate(kd_fit = estimate*-1,
         KD_fit = kd_fit/ka) %>%
  filter(kd_fit > 1e-6) %>% 
  ggplot(mapping = aes(x = log10(kd), y = log10(kd_fit), color = Antigene)) +
  # facet_wrap("Antigene", scales = "free") +
  geom_point() +
  geom_abline(slope = 1, intercept = 0) +
  scale_x_continuous(name =   expression(italic(k)[italic(d)]*' initial fit'), breaks = c(seq(from = -9, to = 0, by = 1)),
                     labels = (math_format(10^.x)), expand = c(0, 0)) +
  scale_y_continuous(name =   expression(italic(k)[italic(d)]*' refitted'), breaks = c(seq(from = -6, to = -2, by = 1)),
                     labels = (math_format(10^.x)), expand = c(0, 0)) +
  scale_color_manual(values = colorblind_pal()(8)) +
  theme_bw() +
  annotation_logticks() +
  theme(strip.background = element_blank(),
        legend.position = "top")

outplotList$`1RK1`

plotComaprisonInset <- 
  plotComparisonFits +
  annotation_custom2(ggplot2::ggplotGrob(ggarrange(outplotListCombined$`R109 Ricin D 1`,
                                                   outplotListCombined$`RicE5 Ricin E 4`,
                                                   align = "hv", 
                                                   common.legend = TRUE)), data=data.frame(mAb=as.factor("R109"), 
                                                                                           Antigene = as.factor("Ricin D"), time=300, RU=150),
                     xmin=-8, xmax=-5, ymin=-4.5, ymax=-3)




plotComparisonFitsKD <-
  kineticsCombinedCleanOffnew %>%
  filter(term == "time") %>%
  filter(Antigene %in% c("Ricin D", "Ricin E", "Agglutinin")) %>%
  filter(interaction == "1:1 Langmuir") %>% 
  filter(mAb != "ARK4") %>% 
  # filter(Antigene != "Agglutinin") %>%
  mutate(kd_fit = estimate*-1,
         KD_fit = kd_fit/ka) %>%
  filter(kd_fit > 1e-6) %>% 
  ggplot(mapping = aes(x = log10(KD), y = log10(KD_fit), color = Antigene)) +
  # facet_wrap("Antigene", scales = "free") +
  geom_point() +
  geom_abline(slope = 1, intercept = 0) +
  scale_x_continuous(name =   expression(italic(K)[italic(D)]*' initial fit'), breaks = c(seq(from = -14, to = -8, by = 1)),
                     labels = (math_format(10^.x)), expand = c(0, 0)) +
  scale_y_continuous(name =   expression(italic(K)[italic(D)]*' refitted'), breaks = c(seq(from = -12, to = -8, by = 1)),
                     labels = (math_format(10^.x)), expand = c(0, 0)) +
  scale_color_manual(values = colorblind_pal()(8)) +
  theme_bw() +
  annotation_logticks() +
  theme(strip.background = element_blank(),
        legend.position = "top")




blandInput <- 
  kineticsCombinedCleanOffnew %>%
  filter(term == "time") %>%
  filter(Antigene %in% c("Ricin D", "Ricin E")) %>%
  filter(interaction == "1:1 Langmuir") %>% 
  # filter(Antigene != "Agglutinin") %>%
  mutate(kd_fit = estimate*-1,
         KD_fit = kd_fit/ka,
         log_kd = log10(kd),
         log_kd_fit = log10(kd_fit)) %>% 
  filter(kd_fit > 1e-6)

blandAltmanPlot <-
  blandr.draw(blandInput$log_kd, blandInput$log_kd_fit) +
  scale_x_continuous(name = "Means", breaks = c(seq(from = -9, to = 0, by = 1))) +
  scale_y_continuous(name = "Differences", breaks = c(seq(from = -6, to = 2, by = 1))) +
  theme_bw() +
  ggtitle(label = element_blank()) 


plotKineticsComparison <- 
  ggarrange(plotComparisonFits, blandAltmanPlot, align = "hv",
            labels = "auto")



kineticsnewexportfinal <-
  kineticsnewexport %>%
  ungroup() %>% 
  mutate(ka = paste(meanka, "\u00B1", sdka) ,
         kd = paste(meankd, "\u00B1", sdkd) ,
         kdfit =  paste(meankdfit, "\u00B1", sdkdfit) ,
         KD = paste(meanKD, "\u00B1", sdKD) ,
         KDfit =  paste(meanKDfit, "\u00B1", sdKDfit))

save(kineticsnewexportfinal, file = "output/kineticsnewexport.Rdata")
export(kineticsnewexport, "output/2022-05-19_Kinetics_Ricin_mAbs.xlsx")

plotSortData <-
  kineticsnewexport %>%
  mutate(Antigene = str_replace(Antigene, " ", "_")) %>%
  select(mAb, Antigene, meanKDfit) %>%
  pivot_wider(names_from = "Antigene", values_from = "meanKDfit") %>%
  right_join(binningData, by = c("mAb"))

# Auswahl nur der Agglutinin daten, um von diesen Daten den direkten Fit zu erfassen
plotHeatMapAgglutininData <-
  kineticsnewexport %>%
  filter(Antigene == "Agglutinin") %>%
  select(mAb, Antigene, meanKD)



plotSortData$mAbSort = with(plotSortData, reorder(mAb, as.numeric(Ricin_D), mean))


plotCurvesRicinD <-
  outputDataframe %>%
  filter(!(mAb %in% c("ARK4", "BRIC22"))) %>%
  filter(Antigene == "RicinD") %>%
  left_join(plotSortData, by = c("mAb")) %>%
  filter(run %in% c(1,3,6)) %>%
  filter(!((run == 1 & mAb == "ARIC11") |
             (run == 1 & mAb == "BRIC10") |
             (run == 1 & mAb == "R109") |
             (run == 1 & mAb == "R18")
  )) %>%
  mutate(Antigene = factor(Antigene, levels = c("Ricin", "RicinD", "RicinE", "Agglutinin"), 
                           labels = c("Ricin", "Ricin D", "Ricin E", "Agglutinin"), ordered = TRUE)) %>%
  ggplot()+
  geom_path(mapping = aes(x=time, y=RU, color = type), size = 1,
            lineend = "round", linejoin = "bevel",
            linemitre = 1) +
  scale_color_manual(values=c("red", "black"))+
  theme_bw() +
  guides(color = "none")+
  theme(strip.background = element_blank()) +
  scale_fill_manual(values = c(colorBlindBlack9[8], colorBlindBlack9[6], colorBlindBlack9[5],
                               colorBlindBlack9[7], colorBlindBlack9[4], colorBlindBlack9[3])) +
  #labs(x = "Time (s)", y = "Response (RU)")+
  scale_x_continuous(name = "Time (s)", limits = c(0,1400)) +
  scale_y_continuous(name = "Response (RU)", expand = c(0.1,2)) +
  facet_wrap("mAbSort")

plotCurvesRicinE <-
  outputDataframe %>%
  filter(!(mAb %in% c("ARK4", "BRIC22"))) %>%
  filter(Antigene == "RicinE") %>%
  left_join(plotSortData, by = c("mAb")) %>%
  filter(run %in% c(1,3,6)) %>%
  filter(!((run == 1 & mAb == "ARIC11") |
             (run == 1 & mAb == "BRIC10") |
             (run == 1 & mAb == "R109") |
             (run == 1 & mAb == "R18")
  )) %>%
  mutate(Antigene = factor(Antigene, levels = c("Ricin", "RicinD", "RicinE", "Agglutinin"), 
                           labels = c("Ricin", "Ricin D", "Ricin E", "Agglutinin"), ordered = TRUE)) %>%
  ggplot()+
  geom_path(mapping = aes(x=time, y=RU, color = type), size = 1,
            lineend = "round", linejoin = "bevel",
            linemitre = 1) +
  scale_color_manual(values=c("red", "black"))+
  theme_bw() +
  guides(color = "none")+
  theme(strip.background = element_blank()) +
  scale_fill_manual(values = c(colorBlindBlack9[8], colorBlindBlack9[6], colorBlindBlack9[5],
                               colorBlindBlack9[7], colorBlindBlack9[4], colorBlindBlack9[3])) +
  #labs(x = "Time (s)", y = "Response (RU)")+
  scale_x_continuous(name = "Time (s)", limits = c(0,1400)) +
  scale_y_continuous(name = "Response (RU)", expand = c(0.1,2)) +
  facet_wrap("mAbSort")


plotCurvesAgglutinin <-
  outputDataframe %>%
  filter(!(mAb %in% c("ARK4", "BRIC22"))) %>%
  filter(Antigene == "Agglutinin") %>%
  left_join(plotSortData, by = c("mAb")) %>%
  filter(run %in% c(1,3,6)) %>%
  filter(!((run == 1 & mAb == "ARIC11") |
             (run == 1 & mAb == "BRIC10") |
             (run == 1 & mAb == "R109") |
             (run == 1 & mAb == "R18")
  )) %>%
  mutate(Antigene = factor(Antigene, levels = c("Ricin", "RicinD", "RicinE", "Agglutinin"), 
                           labels = c("Ricin", "Ricin D", "Ricin E", "Agglutinin"), ordered = TRUE)) %>%
  ggplot()+
  geom_path(mapping = aes(x=time, y=RU, color = type), size = 1,
            lineend = "round", linejoin = "bevel",
            linemitre = 1) +
  scale_color_manual(values=c("red", "black"))+
  theme_bw() +
  guides(color = "none")+
  theme(strip.background = element_blank()) +
  scale_fill_manual(values = c(colorBlindBlack9[8], colorBlindBlack9[6], colorBlindBlack9[5],
                               colorBlindBlack9[7], colorBlindBlack9[4], colorBlindBlack9[3])) +
  #labs(x = "Time (s)", y = "Response (RU)")+
  scale_x_continuous(name = "Time (s)", limits = c(0,1400)) +
  scale_y_continuous(name = "Response (RU)", expand = c(0.1,2)) +
  facet_wrap("mAbSort")

plotCurvesCombined <-
  ggarrange(plotCurvesRicinD, plotCurvesRicinE, plotCurvesAgglutinin,
            ncol = 3, align = "hv", labels = "auto")



# Plot Heatmap Reaktivität gegenüber Ricin, Ricin D und Ricin E
plotHeatMap <-
  plotSortData %>%
  # filter(mAb != "BRIC20") %>%
  left_join(plotHeatMapAgglutininData, by = c("mAb")) %>%
  mutate(Agglutinin = meanKD) %>%
  pivot_longer(cols = c("Ricin_D", "Ricin_E", "Agglutinin"), names_to = "Antigen",
               values_to = "Affinity") %>%
  mutate(Antigen = factor(Antigen, levels = c("Ricin_D", "Ricin_E", "Agglutinin"), 
                          labels = c("Ricin D", "Ricin E", "Agglutinin"), ordered = TRUE)) %>%
  ggplot(mapping = aes(x = mAbSort, y = Antigen, fill = log10(as.numeric(Affinity)))) +
  scale_x_discrete(name = "Antibody", expand = c(0,0), limits = rev) +
  scale_y_discrete(expand = c(0,0)) +
  scale_fill_viridis(name = "Affinity (log10)", na.value = 'white', guide = guide_legend(reverse = FALSE),
                     breaks = c(-11, -10, -9, -8),
                     limits = c(-11, -8)) +
  theme_bw() +
  coord_flip() +
  geom_tile() +
  theme(legend.position = "top")

ggsave("output/plotHeatMap.png", plotHeatMap, width = 5, height = 6)

plotKDcomparison <- 
  plotSortData %>% 
  ggplot(mapping = aes(x = log10(as.numeric(Ricin_D)), y = log10(as.numeric(Ricin_E)))) +
  geom_point() +
  geom_abline(slope = 1, intercept = 0) +
  geom_smooth(method = "lm")+
  scale_x_continuous(name =   expression(italic(K)[italic(D)]*' Ricin D'), breaks = c(seq(from = -14, to = -8, by = 1)),
                     labels = (math_format(10^.x)), expand = c(0, 0)) +
  scale_y_continuous(name =   expression(italic(K)[italic(D)]*' Ricin E'), breaks = c(seq(from = -12, to = -8, by = 1)),
                     labels = (math_format(10^.x)), expand = c(0, 0)) +
  annotation_logticks() +
  theme_bw()

plotFitsCombined <-
  ggarrange(plotComaprisonInset, plotHeatMap,
            ncol = 2, align = "hv", labels = c("d", "e"), widths = c(2.5,1))

plotFigureKinetics <- 
ggarrange(plotCurvesCombined, plotFitsCombined,
          nrow = 2, align = "hv")


ggsave("output/plotFigureKinetics.png", plotFigureKinetics, width = 14, height = 10,
       dpi = 600)

