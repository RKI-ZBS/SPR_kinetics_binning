##### 
# Auswertung der SPR-Kinetik in Zusammenspiel mit den Neutralisationsdaten
# Stand der Auswertung: 28.04.2022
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
                 "scales")

ipak <- function(pkg){
  new.pkg <- pkg[!(pkg %in% installed.packages()[, "Package"])]
  if (length(new.pkg)) 
    install.packages(new.pkg, dependencies = TRUE)
  sapply(pkg, require, character.only = TRUE)
}

ipak(packageList)

rm(list = ls(all.names = TRUE))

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
# Achtung: Bei diesen Daten lag ein Verdünnungsfehler vor! Die Auswertung mit den richtigen Verdünnungen steht noch aus
# und muss gemacht werden, wenn Zeit ist (Stand 28.04.2022 DS)
path <- c("input/excel/20210920_Kinetics_mAbs_Ricin_all_mAbs.xls")

# Einlesen aller Sheets aus der Excel-Datei, die mit der Auswertungssoftware erzeugt wurde,mit dem purrr Paket
rawDataInputList <-
  path %>%
  readxl::excel_sheets() %>%
  purrr::set_names() %>%
  purrr:::map(readxl::read_excel, path = path)

# Einlesen der Sheets, die Kinetik-Auswertungen enthält
outListMabs <- list()
for(i in c(11:length(rawDataInputList))){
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
  outListMabs[[i-10]] <- as_tibble(data)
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
for(i in c(11:length(rawDataInputListHuFc))){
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
  outListMabsHuFc[[i-10]] <- as_tibble(data)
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
kineticsCombined <-
  kineticsOld %>%
  rbind(kineticsNew) %>%
  rbind(kineticsNewHuFc)

# Filtern der Daten, die nur 1:1 Kinetiken enthalten (auch bei alten Daten)
kineticsCombinedClean <-
  kineticsCombined %>%
  mutate(mAb = case_when(mAb == "RB34" ~ "BRIC10",
                         mAb == "RB37" ~ "BRIC20",
                         mAb == "43RCA-G1" ~ "43RCA",
                         TRUE ~ mAb)) %>%
  filter(!(Antigene == "Agglutinin" & mAb != "RicE7")) %>%
  filter(!(Antigene == "Ricin E" & (mAb %in% c("BRIC10", "R109")))) %>%
  filter(!(Antigene == "Ricin D" & (mAb %in% c("RicE7")))) %>%
  filter(!(mAb %in% c("ARK4", "BRIC20", "BRIC22")))
######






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
  # inputRun1[!(grepl("Agglutinin", inputRun1) & !grepl("RicE7", inputRun1)) &
  #             !(grepl("RicinE", inputRun1) & grepl("BRIC10", inputRun1)) &
  #             !(grepl("RicinE", inputRun1) & grepl("R109", inputRun1)) &
  #             !(grepl("RicinD", inputRun1) & grepl("RicE7", inputRun1)) &
  #             !(grepl("ARK4", inputRun1)) &
  #             !(grepl("BRIC20", inputRun1)) &
  #             !(grepl("BRIC22", inputRun1))]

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
  # inputRun2[!(grepl("Agglutinin", inputRun2) & !grepl("RicE7", inputRun2)) &
  #             !(grepl("RicinE", inputRun2) & grepl("BRIC10", inputRun2)) &
  #             !(grepl("RicinE", inputRun2) & grepl("R109", inputRun2)) &
  #             !(grepl("RicinD", inputRun2) & grepl("RicE7", inputRun2)) &
  #             !(grepl("ARK4", inputRun2)) &
  #             !(grepl("BRIC20", inputRun2)) &
  #             !(grepl("BRIC22", inputRun2))]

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
  # inputRun3[!(grepl("Agglutinin", inputRun3) & !grepl("RicE7", inputRun3)) &
  #             !(grepl("RicinE", inputRun3) & grepl("BRIC10", inputRun3)) &
  #             !(grepl("RicinE", inputRun3) & grepl("R109", inputRun3)) &
  #             !(grepl("RicinD", inputRun3) & grepl("RicE7", inputRun3)) &
  #             !(grepl("ARK4", inputRun3)) &
  #             !(grepl("BRIC20", inputRun3)) &
  #             !(grepl("BRIC22", inputRun3))]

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
  # inputRun4[!(grepl("Agglutinin", inputRun4) & !grepl("RicE7", inputRun4)) &
  #             !(grepl("RicinE", inputRun4) & grepl("BRIC10", inputRun4)) &
  #             !(grepl("RicinE", inputRun4) & grepl("R109", inputRun4)) &
  #             !(grepl("RicinD", inputRun4) & grepl("RicE7", inputRun4)) &
  #             !(grepl("ARK4", inputRun4)) &
  #             !(grepl("BRIC20", inputRun4)) &
  #             !(grepl("BRIC22", inputRun4))]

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
# inputRun4[!(grepl("Agglutinin", inputRun4) & !grepl("RicE7", inputRun4)) &
#             !(grepl("RicinE", inputRun4) & grepl("BRIC10", inputRun4)) &
#             !(grepl("RicinE", inputRun4) & grepl("R109", inputRun4)) &
#             !(grepl("RicinD", inputRun4) & grepl("RicE7", inputRun4)) &
#             !(grepl("ARK4", inputRun4)) &
#             !(grepl("BRIC20", inputRun4)) &
#             !(grepl("BRIC22", inputRun4))]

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
# inputRun4[!(grepl("Agglutinin", inputRun4) & !grepl("RicE7", inputRun4)) &
#             !(grepl("RicinE", inputRun4) & grepl("BRIC10", inputRun4)) &
#             !(grepl("RicinE", inputRun4) & grepl("R109", inputRun4)) &
#             !(grepl("RicinD", inputRun4) & grepl("RicE7", inputRun4)) &
#             !(grepl("ARK4", inputRun4)) &
#             !(grepl("BRIC20", inputRun4)) &
#             !(grepl("BRIC22", inputRun4))]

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
  mutate(Model = case_when(Antigene == "Agglutinin" & !(mAb == "RicE7" |  mAb == "ARK4") ~ "HetLig",
                           Antigene == "RicinE" & mAb == "BRIC10" ~ "HetLig",
                           Antigene == "RicinE" & mAb == "R109" ~ "HetLig",
                           Antigene == "RicinD" & mAb == "RicE7" ~ "HetLig",
                           mAb == "BRIC20" ~ "HetLig",
                           mAb == "BRIC22" ~ "HetLig",
                           TRUE ~ "1:1"))
  

# inputRun3[!(grepl("Agglutinin", inputRun3) & !grepl("RicE7", inputRun3)) &
#             !(grepl("RicinE", inputRun3) & grepl("BRIC10", inputRun3)) &
#             !(grepl("RicinE", inputRun3) & grepl("R109", inputRun3)) &
#             !(grepl("RicinD", inputRun3) & grepl("RicE7", inputRun3)) &
#             !(grepl("ARK4", inputRun3)) &
#             !(grepl("BRIC20", inputRun3)) &
#             !(grepl("BRIC22", inputRun3))]

#####
# Plotting der Single-Cycle Kinetiken
outputPlotRun1 <-
  outputDataframe %>%
  filter(run == 1) %>%
  ggplot()+
  geom_path(mapping = aes(x=time, y=RU, color = type, linetype = Model), size = 1,
            lineend = "round", linejoin = "bevel",
            linemitre = 1) +
  scale_color_manual(values=c("red", "black"))+
  theme_bw() +
  xlim(0,1400)+
  ylim (0, 200) +
  guides(color = "none")+
  theme(strip.background = element_blank()) +
  labs(x = "Time (s)", y = "Response (RU)")+
  facet_grid(Antigene ~ mAb)

outputPlotRun2 <-
  outputDataframe %>%
  filter(run == 2) %>%
  ggplot()+
  geom_path(mapping = aes(x=time, y=RU, color = type, linetype = Model), size = 1,
            lineend = "round", linejoin = "bevel",
            linemitre = 1) +
  scale_color_manual(values=c("red", "black"))+
  theme_bw() +
  xlim(0,1400)+
  ylim (0, 200) +
  guides(color = "none")+
  theme(strip.background = element_blank()) +
  labs(x = "Time (s)", y = "Response (RU)")+
  facet_grid(Antigene ~ mAb)

outputPlotRun3 <-
  outputDataframe %>%
  filter(run == 3) %>%
  ggplot()+
  geom_path(mapping = aes(x=time, y=RU, color = type, linetype = Model), size = 1,
            lineend = "round", linejoin = "bevel",
            linemitre = 1) +
  scale_color_manual(values=c("red", "black"))+
  theme_bw() +
  xlim(0,1400)+
  ylim (0, 200) +
  guides(color = "none")+
  theme(strip.background = element_blank()) +
  labs(x = "Time (s)", y = "Response (RU)")+
  facet_grid(Antigene ~ mAb)

outputPlotRun4 <-
  outputDataframe %>%
  filter(run == 4) %>%
  ggplot()+
  geom_path(mapping = aes(x=time, y=RU, color = type, linetype = Model), size = 1,
            lineend = "round", linejoin = "bevel",
            linemitre = 1) +
  scale_color_manual(values=c("red", "black"))+
  theme_bw() +
  xlim(0,1400)+
  ylim (0, 200) +
  guides(color = "none")+
  theme(strip.background = element_blank()) +
  labs(x = "Time (s)", y = "Response (RU)")+
  facet_grid(Antigene ~ mAb)

outputPlotRun5 <-
  outputDataframe %>%
  filter(run == 5) %>%
  ggplot()+
  geom_path(mapping = aes(x=time, y=RU, color = type, linetype = Model), size = 1,
            lineend = "round", linejoin = "bevel",
            linemitre = 1) +
  scale_color_manual(values=c("red", "black"))+
  theme_bw() +
  xlim(0,2600)+
  ylim (0, 100) +
  guides(color = "none")+
  theme(strip.background = element_blank()) +
  labs(x = "Time (s)", y = "Response (RU)")+
  facet_grid(Antigene ~ mAb)

outputPlotRun6 <-
  outputDataframe %>%
  filter(run == 6) %>%
  ggplot()+
  geom_path(mapping = aes(x=time, y=RU, color = type, linetype = Model), size = 1,
            lineend = "round", linejoin = "bevel",
            linemitre = 1) +
  scale_color_manual(values=c("red", "black"))+
  theme_bw() +
  xlim(0,2600)+
  ylim (0, 100) +
  guides(color = "none")+
  theme(strip.background = element_blank()) +
  labs(x = "Time (s)", y = "Response (RU)")+
  facet_grid(Antigene ~ mAb)

plotCurvesCombined <-
  ggarrange(outputPlotRun1, outputPlotRun2, outputPlotRun3, outputPlotRun4, nrow = 2, ncol = 2,
            align = "hv", common.legend = TRUE)

plotCurvesCombinedHuFc <-
  ggarrange(outputPlotRun5, outputPlotRun6, ncol = 2,
            align = "hv", common.legend = TRUE)

ggsave("output/plotCurvesCombined.png",plotCurvesCombined, width = 14, height = 8, dpi = 300)

ggsave("output/plotCurvesCombinedHuFc.png",plotCurvesCombinedHuFc, width = 10, height = 5, dpi = 300)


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

names(outplotList)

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
  left_join(linearFit, by = c("mAb", "Antigene", "Run" = "run"))

kineticsCombinedCleanOffnew  %>%
  filter(term == "time") %>%
  ggplot(mapping = aes(x = (kd), y = (estimate*-1), color = mAb)) +
  geom_point() +
  scale_x_log10() +
  scale_y_log10() +
  facet_grid(. ~ Antigene)

plotold <-
  kineticsCombinedClean %>%
  filter(Antigene != "Agglutinin") %>%
  group_by(mAb, Antigene) %>%
  summarize(meanka = mean(ka),
            meankd = mean(kd),
            sdka = sd(ka),
            sdkd = sd(kd)) %>%
  ggplot(mapping = aes(x = log10(meanka), y = log10(meankd), color = mAb))+
  geom_pointrange(aes(ymin = log10(meankd - sdkd), ymax = log10(meankd + sdkd))) +
  geom_pointrange(aes(xmin = log10(meanka - sdka), xmax = log10(meanka + sdka))) +
  facet_wrap("Antigene")


plotnew <- 
  kineticsCombinedCleanOffnew %>%
  filter(term == "time") %>%
  filter(Antigene != "Agglutinin") %>%
  group_by(mAb, Antigene) %>%
  summarize(meanka = mean(ka),
            meankd = mean(estimate*-1),
            sdka = sd(ka),
            sdkd = sd(estimate*-1)) %>%
  ggplot(mapping = aes(x = log10(meanka), y = log10(meankd), color = mAb))+
  geom_pointrange(aes(ymin = log10(meankd - sdkd), ymax = log10(meankd + sdkd))) +
  geom_pointrange(aes(xmin = log10(meanka - sdka), xmax = log10(meanka + sdka))) +
  facet_wrap("Antigene")


ggarrange(plotold, plotnew, ncol = 2, align = "hv", common.legend = TRUE)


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
    scale_y_continuous(name = "Response (RU normalized)") +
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
  filter(Antigene != "Agglutinin") %>%
  group_by(mAb, Antigene) %>%
  summarize(meanka = mean(ka),
            meankd = mean(estimate*-1),
            sdka = sd(ka),
            sdkd = sd(estimate*-1)) %>%
  ggplot(mapping = aes(x = log10(meanka), y = log10(meankd), color = mAb))+
  geom_pointrange(aes(ymin = log10(meankd - sdkd), ymax = log10(meankd + sdkd), shape = Antigene)) +
  geom_pointrange(aes(xmin = log10(meanka - sdka), xmax = log10(meanka + sdka), shape = Antigene)) +
  labs(x = "ka (M-1s-1)",
       y = "kd (s-1)",
       color ="Antibody",
       shape = "Antigene",
       linetype = "KD Isobars")+
  # ggtitle("On-/Off Plot New Fit")+
  geom_line(data = isobarsFiltered, mapping = aes(x = `ka (M-1s-1)`, y = `kd (s-1)`,
                                                  linetype = as.factor(KD)), color = "grey")+
  scale_x_continuous(breaks = seq(4,6), labels = (math_format(10^.x)), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(-2,-8), labels = (math_format(10^.x)), expand = c(0, 0)) +
  theme_bw()+
  coord_cartesian(ylim = c(-6, -3), xlim = c(4.5, 6)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  annotation_logticks()

plotRicinPlotold <-
  kineticsCombinedCleanOffnew %>%
  filter(term == "time") %>%
  filter(Antigene != "Agglutinin") %>%
  group_by(mAb, Antigene) %>%
  summarize(meanka = mean(ka),
            meankd = mean(kd),
            sdka = sd(ka),
            sdkd = sd(kd)) %>%
  ggplot(mapping = aes(x = log10(meanka), y = log10(meankd), color = mAb))+
  geom_pointrange(aes(ymin = log10(meankd - sdkd), ymax = log10(meankd + sdkd), shape = Antigene)) +
  geom_pointrange(aes(xmin = log10(meanka - sdka), xmax = log10(meanka + sdka), shape = Antigene)) +
  labs(x = "ka (M-1s-1)",
       y = "kd (s-1)",
       color ="Antibody",
       shape = "Antigene",
       linetype = "KD Isobars")+
  ggtitle("On-/Off Plot Old Fit")+
  geom_line(data = isobarsFiltered, mapping = aes(x = `ka (M-1s-1)`, y = `kd (s-1)`,
                                                  linetype = as.factor(KD)))+
  scale_x_continuous(breaks = seq(4,6), labels = (math_format(10^.x)), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(-2,-8), labels = (math_format(10^.x)), expand = c(0, 0)) +
  theme_bw()+
  coord_cartesian(ylim = c(-6, -3), xlim = c(4.5, 6)) +
  annotation_logticks()


plotRicinPlotoldall <-
  kineticsCombinedCleanOffnew %>%
  filter(term == "time") %>%
  filter(Antigene != "Agglutinin") %>%
  group_by(mAb, Antigene) %>%
  summarize(meanka = mean(ka),
            meankd = mean(kd),
            sdka = sd(ka),
            sdkd = sd(kd)) %>%
  ggplot(mapping = aes(x = log10(meanka), y = log10(meankd), color = mAb))+
  geom_pointrange(aes(ymin = log10(meankd - sdkd), ymax = log10(meankd + sdkd), shape = Antigene)) +
  geom_pointrange(aes(xmin = log10(meanka - sdka), xmax = log10(meanka + sdka), shape = Antigene)) +
  labs(x = "ka (M-1s-1)",
       y = "kd (s-1)",
       color ="Antibody",
       shape = "Antigene",
       linetype = "KD Isobars")+
  ggtitle("On-/Off Plot Old Fit")+
  geom_line(data = isobarsFiltered, mapping = aes(x = `ka (M-1s-1)`, y = `kd (s-1)`,
                                                  linetype = as.factor(KD)))+
  scale_x_continuous(breaks = seq(4,6), labels = (math_format(10^.x)), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(-2,-8), labels = (math_format(10^.x)), expand = c(0, 0)) +
  theme_bw()+
  coord_cartesian(ylim = c(-10, -3), xlim = c(4.5, 6)) +
  annotation_logticks()

plotCombined <-
  ggarrange(plotRicinPlotoldall, plotRicinPlotold, plotRicinPlotnew, ncol = 3, align = "hv", common.legend = TRUE)


ggsave("output/plotCombined.png", plotCombined, width = 18, height = 6)


####
# Export summary new fits
kineticsnewexport <-
  kineticsCombinedCleanOffnew %>%
  filter(term == "time") %>%
  filter(Antigene != "Agglutinin") %>%
  mutate(kd = estimate*-1,
         KD = kd/ka) %>%
  group_by(mAb, Antigene) %>%
  summarize(meanka = mean(ka),
            sdka = sd(ka),
            meankd = mean(kd),
            sdkd = sd(kd),
            meanKD = mean(KD),
            sdKD = sd(KD),
            n = length(KD))

export(kineticsnewexport, "output/2022-05-19_Kinetics_Ricin_mAbs.xlsx")

# plotRun2 <-
#   outputDataframeRun2 %>%
#   filter(time > 1000) %>%
#   filter(type == "Cycle") %>%
#   group_by(mAb, Antigene) %>%
#   mutate(normRU = log(RU/max(RU))) %>%
#   ggplot(mapping =aes(x = time, y = normRU, color = type)) +
#   geom_line() + 
#   stat_smooth(method = "lm", se = TRUE, linetype = 2) +
#   facet_grid(mAb ~ Antigene)
# 
# 
# 
# outputDataframeRun2 %>%
#   filter(time > 1000) %>%
#   # filter(type == "Cycle") %>%
#   group_by(mAb, Antigene) %>%
#   mutate(normRU = log(RU/max(RU))) %>%
#   ggplot(mapping =aes(x = time, y = normRU, color = mAb, linetype = type)) +
#   geom_line() + 
#   
#   facet_grid(. ~ Antigene)
# 
# 
# outputDataframeRun2 %>%
#   filter(time >770 & time < 820) %>%
#   filter(type == "Cycle") %>%
#   group_by(mAb, Antigene) %>%
#   mutate(normRU = (RU/min(RU))) %>%
#   ggplot(mapping =aes(x = time, y = normRU, color = mAb)) +
#   geom_line() + 
#   stat_smooth(formula = y ~ 1 + (1-exp(-x)), method = "gamma") +
#   facet_grid(. ~ Antigene)
# 
# test <-
#   outputDataframeRun2 %>%
#   filter(time > 1000) %>%
#   filter(type == "Cycle") %>%
#   group_by(mAb, Antigene) %>%
#   mutate(normRU = log(RU/max(RU))) %>%
#   filter(mAb == "1RK1" & Antigene == "Ricin")
# lm(normRU ~ time, test)


# Analyse xCelligence Data
# Analyse Data for two mAbs
# Link zu den experimentellen Daten einfügen
# Import XCelligence Data
dataXcelligenceTwoMabs <- import("input/xcelligence/2022-02-22_XCelligence_PLANT_WP5.xlsx")

dataXcellLong <-
  dataXcelligenceTwoMabs %>%
  pivot_longer(cols = -c("time", "control"),
               names_to = c("mAbs", "Ricin") , names_sep = "_", values_to = "CI") %>%
  separate(mAbs, c("mAb1", "mAb2"), sep = "\\.") 


dataXcellLongRev <-
  dataXcelligenceTwoMabs %>%
  pivot_longer(cols = -c("time", "control"),
               names_to = c("mAbs", "Ricin") , names_sep = "_", values_to = "CI") %>%
  separate(mAbs, c("mAb1", "mAb2"), sep = "\\.") %>%
  mutate(mAb1rev = mAb2,
         mAb2rev = mAb1) %>%
  select(-mAb1, -mAb2) %>%
  rename(mAb1 = mAb1rev,
         mAb2 = mAb2rev)



dataXcellboth <-
  dataXcellLong %>%
  rbind(dataXcellLongRev) %>%
  mutate(mAb1fac = factor(mAb1,
                          levels=c("R21","1RK1","ARIC13", "RicE5", "RCH1",
                                   "R18", "RicE8", "RicE4", "BRIC10", "R109"),
                          labels=c("R21","1RK1","ARIC13", "RicE5", "RCH1",
                                   "R18", "RicE8", "RicE4", "BRIC10", "R109"),  ordered = TRUE),
         mAb2fac = factor(mAb2,
                          levels=c("R21","1RK1","ARIC13", "RicE5", "RCH1",
                                   "R18", "RicE8", "RicE4", "BRIC10", "R109"),
                          labels=c("R21","1RK1","ARIC13", "RicE5", "RCH1",
                                   "R18", "RicE8", "RicE4", "BRIC10", "R109"),  ordered = TRUE)) 
# Generate dataframe with Epitope families
mAb <- unique(dataXcellboth$mAb1)
epitope <- c("A2", "A2", "A2", "B1", "B1", "B1", "A1", "A1", "A1", "B2")

epitopeDataframe <- tibble(mAb, epitope)
dataXcellboth <-
  dataXcellboth %>%
  left_join(epitopeDataframe, by = c("mAb1" = "mAb")) %>%
  left_join(epitopeDataframe, by = c("mAb2" = "mAb"))



# Select data at timepoint 60 h and normalize to control
normDataXcell <-
  dataXcellboth %>%
  filter(time > 59 & time < 61) %>%
  mutate(normalized = (CI/control*100)) %>%
  group_by(mAb1fac, mAb2fac) %>%
  mutate(meanNorm = mean(normalized),
         epitopeComb = paste(epitope.x, epitope.y, sep = "+"),
         epitopeComb = case_when(epitopeComb == "A2+A1" ~ "A1+A2",
                                 epitopeComb == "B1+A1" ~ "A1+B1",
                                 epitopeComb == "A2+B1" ~ "B1+A2",
                                 epitopeComb == "B2+A2" ~ "A2+B2",
                                 epitopeComb == "B2+A1" ~ "A1+B2",
                                 epitopeComb == "B2+B1" ~ "B1+B2",
                                 TRUE ~ epitopeComb)) %>%
  select(mAb1fac, mAb2fac, meanNorm, epitopeComb) %>%
  unique()

dataXcellbothNorm <-
  dataXcellboth %>%
  left_join(normDataXcell, by = c("mAb1fac", "mAb2fac"))

plotControlViridis <-
  normDataXcell %>%
  select(mAb1fac, mAb2fac, meanNorm, epitopeComb) %>%
  unique() %>%
  ggplot(mapping = aes(x = mAb1fac, y = mAb2fac, fill = meanNorm)) +
  geom_tile(color = "white",
            lwd = 1.5,
            linetype = 1) +
  scale_x_discrete(name = "") +
  scale_y_discrete(name = "", limits = rev) +
  scale_fill_viridis_b() +
  theme_classic()+
  theme(strip.background = element_blank())



plotControlAlpha <-
  normDataXcell %>%
  select(mAb1fac, mAb2fac, meanNorm, epitopeComb) %>%
  unique() %>%
  ggplot(mapping = aes(x = mAb1fac, y = mAb2fac, alpha = meanNorm)) +
  geom_tile(color = "white",
            lwd = 1.5,
            linetype = 1,
            fill = rgb(0, 110, 199, maxColorValue = 255)) +
  scale_x_discrete(name = "") +
  scale_y_discrete(name = "", limits = rev) +
  scale_fill_manual(values = colorBlindBlack6) +
  theme_classic()+
  theme(legend.position="none") +
  theme(text = element_text(size = 25)) +
  theme(strip.background = element_blank())

plotCurves <-
  dataXcellbothNorm %>%
  ggplot(mapping = aes(x = time, y = CI, color = epitopeComb)) +
  geom_line(lwd = 1) +
  scale_color_manual(values = colorBlindBlack6) +
  facet_grid(mAb1fac ~ mAb2fac) +
  theme_bw()+
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

plotComarison <-
  ggarrange(plotControlViridis, plotControlAlpha,ncol = 2, align = "hv")

ggsave("output/Heatmaps_2_combination.png", plotComarison, width = 18, heigh = 8, dpi = 600)
ggsave("output/XCelligence_2_combination.png", plotCurves, width = 9, height = 8, dpi = 600)
ggsave("output/XCelligence_Alpha.png", plotControlAlpha, width = 12, height = 10, dpi = 600)





# Analyse Data for three mAbs
# Link zu den experimentellen Daten einfügen
# Import XCelligence Data
dataXcelligenceThreeMabs <- import("input/xcelligence/2022-04-27_XCelligence_PLANT_WP5_Titration.xlsx")

dataXcellLongTitration <-
  dataXcelligenceThreeMabs %>%
  pivot_longer(cols = -c("time", "control", "ricin"),
               names_to = c("mAbs", "Ricin") , names_sep = "_", values_to = "CI") %>%
  separate(mAbs, c("mAb1", "mAb2", "mAb3"), sep = "\\.") %>%
  mutate(Ricin_factor = case_when(Ricin == 20 ~ "High",
                                  Ricin == 5 ~ "Medium",
                                  Ricin == 1 ~ "Low")) %>%
  mutate(Ricin_factor = factor(Ricin_factor, levels= c("High","Medium", "Low"), ordered = TRUE))


dataXcellLongControls <-
  dataXcelligenceThreeMabs %>%
  pivot_longer(cols = -c("time"),
               names_to = c("mAbs", "Ricin") , names_sep = "_", values_to = "CI") %>%
  separate(mAbs, c("mAb1", "mAb2", "mAb3"), sep = "\\.") %>%
  filter(mAb1 %in% c("control", "ricin"))

dataXcellLongTitration %>% 
  mutate(number = if_else(is.na(mAb3), 2, 3)) %>%
  filter(number == 2) %>%
  mutate(name = paste(mAb1, mAb2, mAb3, sep = " ")) %>%
  ggplot(mapping = aes(x = time, y = (CI), color = name)) +
  geom_line(lwd = 1) +
  # scale_color_manual(values = colorBlindBlack6) +
  facet_grid(. ~ Ricin_factor) +
  theme_bw()+
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

plotCurvesTripleHigh <-
  dataXcellLongTitration %>% 
  mutate(number = if_else(is.na(mAb3), 2, 3)) %>%
  filter(number == 3) %>%
  filter(Ricin_factor == "High") %>%
  mutate(name = paste(mAb1, mAb2, mAb3, sep = " ")) %>%
  filter(!grepl("43RCA", name)) %>%
  ggplot(mapping = aes(x = time, y = (CI), color = name)) +
  scale_y_continuous(name = "CI", limits = c(-0.15,13))+
  geom_line(lwd = 1) +
  scale_color_manual(name = "mAb combinations", values = colorBlindBlack9) +
  # facet_grid(. ~ Ricin_factor) +
  theme_bw()+
  theme(text = element_text(size = 25)) +
  # geom_vline(xintercept = 50, color =  rgb(0, 110, 199, maxColorValue = 255)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none")


plotCurvesTripleMedium <-
  dataXcellLongTitration %>% 
  mutate(number = if_else(is.na(mAb3), 2, 3)) %>%
  filter(number == 3) %>%
  filter(Ricin_factor == "Medium") %>%
  mutate(name = paste(mAb1, mAb2, mAb3, sep = " ")) %>%
  filter(!grepl("43RCA", name)) %>%
  ggplot(mapping = aes(x = time, y = (CI), color = name)) +
  scale_y_continuous(name = "CI", limits = c(-0.15,13))+
  geom_line(lwd = 1) +
  scale_color_manual(name = "mAb combinations", values = colorBlindBlack9) +
  # facet_grid(. ~ Ricin_factor) +
  theme_bw()+
  theme(text = element_text(size = 25)) +
  geom_vline(xintercept = 50, color =  rgb(0, 110, 199, maxColorValue = 255)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none")

plotCurvesTripleLow <-
  dataXcellLongTitration %>% 
  mutate(number = if_else(is.na(mAb3), 2, 3)) %>%
  filter(number == 3) %>%
  filter(Ricin_factor == "Low") %>%
  mutate(name = paste(mAb1, mAb2, mAb3, sep = " ")) %>%
  filter(!grepl("43RCA", name)) %>%
  ggplot(mapping = aes(x = time, y = (CI), color = name)) +
  scale_y_continuous(name = "CI", limits = c(-0.15,13))+
  geom_line(lwd = 1) +
  scale_color_manual(name = "mAb combinations", values = colorBlindBlack9) +
  # facet_grid(. ~ Ricin_factor) +
  theme_bw()+
  theme(text = element_text(size = 25)) +
  geom_vline(xintercept = 50, color =  rgb(0, 110, 199, maxColorValue = 255)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none")

plotCurvesDoubleHigh <-
  dataXcellLongTitration %>% 
  mutate(number = if_else(is.na(mAb3), 2, 3)) %>%
  filter(number == 2) %>%
  filter(Ricin_factor == "High") %>%
  mutate(name = paste(mAb1, mAb2, sep = " ")) %>%
  filter(!grepl("43RCA", name)) %>%
  ggplot(mapping = aes(x = time, y = (CI), color = name)) +
  scale_y_continuous(name = "CI", limits = c(-0.15,13))+
  geom_line(lwd = 1) +
  scale_color_manual(name = "mAb combinations", values = colorBlindBlack6) +
  # facet_grid(. ~ Ricin_factor) +
  theme_bw()+
  theme(text = element_text(size = 25)) +
  #  geom_vline(xintercept = 50, color =  rgb(0, 110, 199, maxColorValue = 255)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none")

plotCurvesDoubleMedium <-
  dataXcellLongTitration %>% 
  mutate(number = if_else(is.na(mAb3), 2, 3)) %>%
  filter(number == 2) %>%
  filter(Ricin_factor == "Medium") %>%
  mutate(name = paste(mAb1, mAb2, sep = " ")) %>%
  filter(!grepl("43RCA", name)) %>%
  ggplot(mapping = aes(x = time, y = (CI), color = name)) +
  # scale_y_continuous(name = "CI")+
  scale_y_continuous(name = "CI", limits = c(-0.15,13))+
  geom_line(lwd = 1) +
  scale_color_manual(name = "mAb combinations", values = colorBlindBlack6) +
  # facet_grid(. ~ Ricin_factor) +
  theme_bw()+
  theme(text = element_text(size = 25)) +
  geom_vline(xintercept = 50, color =  rgb(0, 110, 199, maxColorValue = 255)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none")

plotCurvesDoubleLow <-
  dataXcellLongTitration %>% 
  mutate(number = if_else(is.na(mAb3), 2, 3)) %>%
  filter(number == 2) %>%
  filter(Ricin_factor == "Low") %>%
  mutate(name = paste(mAb1, mAb2, sep = " ")) %>%
  filter(!grepl("43RCA", name)) %>%
  ggplot(mapping = aes(x = time, y = (CI), color = name)) +
  # scale_y_continuous(name = "CI")+
  scale_y_continuous(name = "CI", limits = c(-0.15,13))+
  geom_line(lwd = 1) +
  scale_color_manual(name = "mAb combinations", values = colorBlindBlack6) +
  # facet_grid(. ~ Ricin_factor) +
  theme_bw()+
  theme(text = element_text(size = 25)) +
  geom_vline(xintercept = 50, color =  rgb(0, 110, 199, maxColorValue = 255)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none")


plotControls <-
  dataXcellLongControls %>%
  mutate(name = mAb1) %>%
  ggplot(mapping = aes(x = time, y = CI, color = name)) +
  scale_y_continuous(name = "CI", limits = c(-0.15,13))+
  geom_line(lwd = 1) +
  scale_color_manual(name = "mAb combinations", values = c(rgb(0, 110, 199, maxColorValue = 255), "#000000")) +
  # facet_grid(. ~ Ricin_factor) +
  theme_bw()+
  geom_vline(xintercept = 50, color =  rgb(0, 110, 199, maxColorValue = 255)) +
  theme(text = element_text(size = 25)) +
  geom_vline(xintercept = 50, color =  rgb(0, 110, 199, maxColorValue = 255)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none")

# Select data at timepoint 60 h and normalize to control
normDataXcellTitration <-
  dataXcellLongTitration %>%
  filter(time > 48 & time < 52) %>%
  mutate(normalized = (CI/control*100)) %>%
  group_by(mAb1, mAb2, mAb3, Ricin_factor) %>%
  mutate(meanNorm = mean(normalized),
         sdNorm = sd(normalized)) %>%
  select(Ricin_factor, mAb1, mAb2, mAb3, meanNorm, sdNorm) %>%
  unique() %>% 
  mutate(name = paste(mAb1, mAb2, mAb3, sep = " ")) %>%
  filter(!grepl("43RCA", name))


plotTripleHigh <-
  normDataXcellTitration %>%
  filter(!is.na(mAb3) & Ricin_factor == "High")%>% 
  mutate(name = paste(mAb1, mAb2, mAb3, sep = " ")) %>%
  ggplot(mapping = aes(x = reorder(name, meanNorm), y = meanNorm, fill = name)) + 
  geom_bar(stat = "identity") +
  scale_fill_manual(name = "mAb combinations", values = colorBlindBlack9) +
  coord_flip()+
  geom_errorbar(aes(ymin=meanNorm-sdNorm, ymax=meanNorm+sdNorm), width=0.4, alpha=0.9, size=0.5) +
  scale_x_discrete(name = "") +
  scale_y_continuous(name = "CI (% cell control)", limits = c(0,120)) +
  theme_bw() +
  theme(text = element_text(size = 25)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position="none")

plotTripleMedium <-
  normDataXcellTitration %>%
  filter(!is.na(mAb3) & Ricin_factor == "Medium")%>% 
  mutate(name = paste(mAb1, mAb2, mAb3, sep = " ")) %>%
  ggplot(mapping = aes(x = reorder(name, meanNorm), y = meanNorm, fill = name)) + 
  geom_bar(stat = "identity") +
  scale_fill_manual(name = "mAb combinations", values = colorBlindBlack9) +
  coord_flip()+
  geom_errorbar(aes(ymin=meanNorm-sdNorm, ymax=meanNorm+sdNorm), width=0.4, alpha=0.9, size=0.5) +
  scale_x_discrete(name = "") +
  scale_y_continuous(name = "CI (% cell control)", limits = c(0,120)) +
  theme_bw() +
  theme(text = element_text(size = 25)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position="none")

plotTripleLow <-
  normDataXcellTitration %>%
  filter(!is.na(mAb3) & Ricin_factor == "Low")%>% 
  mutate(name = paste(mAb1, mAb2, mAb3, sep = " ")) %>%
  ggplot(mapping = aes(x = reorder(name, meanNorm), y = meanNorm, fill = name)) + 
  geom_bar(stat = "identity") +
  scale_fill_manual(name = "mAb combinations", values = colorBlindBlack9) +
  coord_flip()+
  geom_errorbar(aes(ymin=meanNorm-sdNorm, ymax=meanNorm+sdNorm), width=0.4, alpha=0.9, size=0.5) +
  scale_x_discrete(name = "") +
  scale_y_continuous(name = "CI (% cell control)", limits = c(0,120)) +
  theme_bw() +
  theme(text = element_text(size = 25)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position="none")



plotDoubleHigh <-
  normDataXcellTitration %>%
  filter(is.na(mAb3) & Ricin_factor == "High")%>% 
  mutate(name = paste(mAb1, mAb2, sep = " ")) %>%
  ggplot(mapping = aes(x = reorder(name, meanNorm), y = meanNorm, fill = name)) + 
  geom_bar(stat = "identity") +
  scale_fill_manual(name = "mAb combinations", values = colorBlindBlack6) +
  coord_flip()+
  geom_errorbar(aes(ymin=meanNorm-sdNorm, ymax=meanNorm+sdNorm), width=0.4, alpha=0.9, size=0.5) +
  scale_x_discrete(name = "") +
  scale_y_continuous(name = "CI (% cell control)", limits = c(0,120)) +
  theme_bw() +
  theme(text = element_text(size = 25)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position="none")

plotDoubleMedium <-
  normDataXcellTitration %>%
  filter(is.na(mAb3) & Ricin_factor == "Medium")%>% 
  mutate(name = paste(mAb1, mAb2, sep = " ")) %>%
  ggplot(mapping = aes(x = reorder(name, meanNorm), y = meanNorm, fill = name)) + 
  geom_bar(stat = "identity") +
  scale_fill_manual(name = "mAb combinations", values = colorBlindBlack6) +
  coord_flip()+
  geom_errorbar(aes(ymin=meanNorm-sdNorm, ymax=meanNorm+sdNorm), width=0.4, alpha=0.9, size=0.5) +
  scale_x_discrete(name = "") +
  scale_y_continuous(name = "CI (% cell control)", limits = c(0,120)) +
  theme_bw() +
  theme(text = element_text(size = 25)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position="none")

plotDoubleLow <-
  normDataXcellTitration %>%
  filter(is.na(mAb3) & Ricin_factor == "Low")%>% 
  mutate(name = paste(mAb1, mAb2, sep = " ")) %>%
  ggplot(mapping = aes(x = reorder(name, meanNorm), y = meanNorm, fill = name)) + 
  geom_bar(stat = "identity") +
  scale_fill_manual(name = "mAb combinations", values = colorBlindBlack9) +
  coord_flip()+
  geom_errorbar(aes(ymin=meanNorm-sdNorm, ymax=meanNorm+sdNorm), width=0.4, alpha=0.9, size=0.5) +
  scale_x_discrete(name = "") +
  scale_y_continuous(name = "CI (% cell control)", limits = c(0,120)) +
  theme_bw() +
  theme(text = element_text(size = 25)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position="none")


plotCurves <-
  ggarrange(plotCurvesDoubleHigh, 
            plotCurvesTripleHigh, plotCurvesDoubleMedium, plotCurvesTripleMedium,
            ncol = 2, nrow = 2, align = "hv")


plotBar <-
  ggarrange(plotDoubleMedium,
            plotTripleMedium, 
            ncol = 2, nrow = 1, align = "hv")

plotTriple <-
  ggarrange(plotCurves, plotBar, nrow = 2, heights = c(2,1))

ggsave("output/plotTriple.png", plotTriple, width = 16, height = 14, dpi = 600)
ggsave("output/plotControls.png", plotControls, width = 6, height = 4, dpi = 600)


####
# Analyse single mAbs
# To Do: Link zu experimentellen Parametern
dataXcelligenceOneMab <- import("input/xcelligence/2022-04-27_XCelligence_PLANT_WP5_Single_mAbs.xlsx")

dataXcellLongSingleMab <-
  dataXcelligenceOneMab  %>%
  pivot_longer(cols = -c("time", "control"),
               names_to = c("mAbs", "Concentration") , names_sep = "_", values_to = "CI") %>%
  mutate(Concentration = if_else(is.na(Concentration), 0, as.double(Concentration)))


dataXcellLongSingleMabControl <-
  dataXcellLongSingleMab %>%
  filter(mAbs %in% c("ricin", "control"))


dataXcellLongSingleMabControl %>%
  ggplot(mapping = aes(x = time, y = CI, color = as.factor(Concentration))) +
  scale_y_continuous(name = "CI", limits = c(-0.15,13))+
  geom_line(lwd = 1) +
  scale_color_manual(name = "Ricin (ng/mL)", values = colorBlindBlack9) +
  # facet_grid(. ~ Ricin_factor) +
  theme_bw()+
  geom_vline(xintercept = 50, color =  rgb(0, 110, 199, maxColorValue = 255)) +
  theme(text = element_text(size = 25)) +
  geom_vline(xintercept = 50, color =  rgb(0, 110, 199, maxColorValue = 255)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

dataXcellLongSingleMabMab <-
  dataXcellLongSingleMab %>%
  filter(!(mAbs %in% c("ricin", "control")))



plotCurvesHigh <-
  dataXcellLongSingleMabMab %>% 
  filter(Concentration == 40) %>%
  ggplot(mapping = aes(x = time, y = (CI), color = mAbs)) +
  scale_y_continuous(name = "CI", limits = c(-0.15,13))+
  geom_line(lwd = 1) +
  # scale_color_manual(name = "mAb combinations", values = colorBlindBlack6) +
  # facet_grid(. ~ Ricin_factor) +
  theme_bw()+
  theme(text = element_text(size = 25)) +
  geom_vline(xintercept = 50, color =  rgb(0, 110, 199, maxColorValue = 255)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())#,
        #legend.position = "none")


plotCurvesLow <-
  dataXcellLongSingleMabMab %>% 
  filter(Concentration == 8) %>%
  ggplot(mapping = aes(x = time, y = (CI), color = mAbs)) +
  scale_y_continuous(name = "CI", limits = c(-0.15,13))+
  geom_line(lwd = 1) +
  # scale_color_manual(name = "mAb combinations", values = colorBlindBlack6) +
  # facet_grid(. ~ Ricin_factor) +
  theme_bw()+
  theme(text = element_text(size = 25)) +
  geom_vline(xintercept = 50, color =  rgb(0, 110, 199, maxColorValue = 255)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())#,
#legend.position = "none")


normDataXcellSingleMab <-
  dataXcellLongSingleMabMab %>%
  filter(time > 48 & time < 52) %>%
  mutate(normalized = (CI/control*100)) %>%
  group_by(mAbs, Concentration) %>%
  mutate(meanNorm = mean(normalized),
         sdNorm = sd(normalized)) %>%
  select(Concentration, mAbs, meanNorm, sdNorm) %>%
  unique() %>% 
  mutate(name = mAbs)

kineticsRicin <-
  kineticsnewexport %>%
  filter(Antigene == "Ricin")

xCellSPRCombi <-
  normDataXcellSingleMab %>%
  mutate(mAbs = case_when(mAbs == "Aric11" ~ "ARIC11",
                          mAbs == "Aric13" ~ "ARIC13",
                          mAbs == "Bric10" ~ "BRIC10",
                          mAbs == "Bric20" ~ "BRIC20",
                          TRUE ~ mAbs)) %>%
  left_join(kineticsRicin, by = c("mAbs" = "mAb")) %>%
  mutate(Chain = if_else(mAbs %in% c("1RK1", "ARIC11", "ARIC13", "R18", "R21",
                                     "RCH1", "RicE5"), "A", "B"))
plotAChain <-
  xCellSPRCombi %>%
  filter(Concentration == 8) %>%
  filter(Chain == "A") %>%
  filter(!(mAbs %in% c("HR22", "BRIC20"))) %>%
  ggplot(mapping = aes(x = log10(meanNorm+1), y = log10(meanKD))) +
  # geom_point(aes(color = mAbs), size = 3) +
  geom_pointrange(aes(color = mAbs, ymin = log10(meanKD-sdKD), ymax = log10(meanKD+sdKD)), size = 1) +
  geom_smooth(method = "lm", se= FALSE, color = rgb(0, 110, 199, maxColorValue = 255),
              fullrange = TRUE) +
  theme_bw() +
  scale_x_continuous(name = "log10 Inhibition (%)", limits = c(0.1,1.5),breaks = c(0,1,2), labels = c("1", "10", "100")) +
  scale_y_continuous(name = "log10 KD (M)", limits = c(-10.8,-9), breaks = c(-10,-9,-8)) +
  annotation_logticks()+
  scale_color_manual(name = "mAbs A-chain", values = colorBlindBlack8) +
  theme(text = element_text(size = 12)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

plotBChain <-
  xCellSPRCombi %>%
  filter(Concentration == 8) %>%
  filter(Chain == "B") %>%
  filter(!(mAbs %in% c("HR22", "BRIC20"))) %>%
  ggplot(mapping = aes(x = log10(meanNorm+1), y = log10(meanKD))) +
  geom_pointrange(aes(color = mAbs, ymin = log10(meanKD-sdKD), ymax = log10(meanKD+sdKD)), size = 1) +
  geom_smooth(method = "lm", se= FALSE, color = rgb(0, 110, 199, maxColorValue = 255),
              fullrange = TRUE) +
  theme_bw() +
  scale_x_continuous(name = "log10 Inhibition (%)", limits = c(-1,2.2),breaks = c(-1,0,1,2), labels = c("0.1", "1", "10", "100")) +
  scale_y_continuous(name = "log10 KD (M)", limits = c(-10.6,-8), breaks = c(-10,-9,-8)) +
  annotation_logticks()+
  scale_color_manual(name = "mAbs B-chain", values = colorBlindBlack8) +
  theme(text = element_text(size = 12)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
plotCorr <-
  ggarrange(plotAChain, plotBChain, ncol = 2, align = "hv", legend = "bottom")


ggsave("output/CorrelationInhibition.png", plotCorr, width = 12, height = 7, dpi = 600)



plotCorrAllmAbs <-
  xCellSPRCombi %>%
  filter(Concentration == 8) %>%
  # filter(Chain == "B") %>%
  filter(!(mAbs %in% c("HR22", "BRIC20"))) %>%
  ggplot(mapping = aes(x = log10(meanNorm+1), y = log10(meanKD))) +
  geom_pointrange(aes(color = mAbs, ymin = log10(meanKD-sdKD), ymax = log10(meanKD+sdKD))) +
  geom_smooth(method = "lm", se= TRUE, color = rgb(0, 110, 199, maxColorValue = 255),
              fullrange = TRUE) +
  theme_bw() +
  scale_x_continuous(name = "log10 Inhibition (%)", limits = c(-1,2.2),breaks = c(-1,0,1,2), labels = c("0.1", "1", "10", "100")) +
  scale_y_continuous(name = "log10 KD (M)", limits = c(-11,-8), breaks = c(-10,-9,-8)) +
  annotation_logticks()+
  #  scale_color_manual(name = "mAbs B-chain", values = colorBlindBlack8) +
  # theme(text = element_text(size = 12)) +
  theme(strip.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())


ggsave("output/plotCorrAllmAbs.png", plotCorrAllmAbs, width = 8, height = 6, dpi = 600)


#####
# Plot für Bericht: Zusammenfassung aller Daten

ggarrange(plotRicinPlotnew, plotCorrAllmAbs, legend = "top", align = "hv", common.legend = T)

outPlotSPRcombined <-
  ggarrange(plotCurvesCombined, ggarrange(plotRicinPlotnew, plotCorrAllmAbs, legend = "top", align = "hv", common.legend = T), 
            nrow = 2, heights = c(3,2), labels = "AUTO")

ggsave("output/outPlotSPRcombined.png", outPlotSPRcombined, width = 16, height = 14, dpi = 600)

plotXCelligenceBericht <- 
  ggarrange(plotControlAlpha, plotTriple, nrow = 2, labels = "AUTO")

ggsave("output/plotXCelligenceBericht.png", plotXCelligenceBericht, width = 12, height = 16, dpi = 600)
