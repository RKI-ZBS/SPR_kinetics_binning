####
# Analyse SPR binding kinetics
# Daniel Stern
# Robert Koch Institute
# 15.08.2024
####

# install.packages("devtools")
# devtools::install_github("deepankardatta/blandr")

# Load packages
library("rio")
library("tidyverse")
library("rlist")
library("ggpubr")
library("broom")
library("scales")
library("ggpubr")
library("ggthemes")
library("blandr")
library("viridis")

# Clean environment
rm(list = ls(all.names = TRUE))


####
# START data import
# Import results from first measurements from 2018 -> Files already analysed
kineticsOld <- import("input/excel/20181022_Auswertung_Ricin_mAbs_Tabelle_Zusammen.xlsx") %>%
  rename(ka = 'ka (M-1s-1)',
         kd = 'kd (s-1)',
         KD = 'KD (M)') %>%
  select(Run, mAb, Antigene, ka, kd, KD, Rmax)

# Import results from measurements from 2021 with additional mAbs tested
# Read path
path <- c("input/excel/20210920_Kinetics_mAbs_Ricin_all_mAbs.xls")

# Read all sheet within the excel file with the purrr package
rawDataInputList <-
  path %>%
  readxl::excel_sheets() %>%
  purrr::set_names() %>%
  purrr:::map(readxl::read_excel, path = path)

# Read data from sheet containing kinetic data (starting from sheet 10)
# and save in list outListMabs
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

# Separate resuls with 1:1 fits from results with heterogenous ligand modell
# by writing them to two differen list:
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

# Write lists into data frames
kineticsLangmuir <-
  do.call(rbind, outListMabsLangmuir)
kineticsHetLig <-
  do.call(rbind, outListMabsHetLig)

# Reformat columns to match data in data frame for older data (kineticsOld)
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

# Import results for humanized antibodies
pathHuFc <- c("input/excel/2022-04-06_Kinetics_VHH_huCap_2.xls")


# Read all sheet within the excel file with the purrr package
rawDataInputListHuFc <-
  pathHuFc %>%
  readxl::excel_sheets() %>%
  purrr::set_names() %>%
  purrr:::map(readxl::read_excel, path = pathHuFc)

# Read data from sheet containing kinetic data (starting from sheet 10)
# and save in list outListMabs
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

# Separate resuls with 1:1 fits from results with heterogenous ligand modell
# by writing them to two differen list:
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

# Write lists into data frames
kineticsLangmuirHuFc <-
  do.call(rbind, outListMabsLangmuirHuFc)
kineticsHetLigHuFc <-
  do.call(rbind, outListMabsHetLigHuFc)

# Reformat columns to match data in data frame for older data (kineticsOld)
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
# END data import
####



####
# START summarize all data in one data frame
# Combine 1:1 langmuir fits
kineticsCombined <-
  kineticsOld %>%
  rbind(kineticsNew) %>%
  rbind(kineticsNewHuFc)

# Combine hetergeneous ligand fits
kineticsCombinedHetLig <-
  rbind(kineticsHetLig) %>% 
  rbind(kineticsHetLigHuFc)

# Remove kinetics data from heterogenous fits (from old data) as well as 
# fits to sensorgrams with too low responses (artefacts)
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
# END summarize all data in one data frame
####


####
# START import curves to improve fitting of off-rates

# Define import function to import sensorgrams from text files
importCurves <- function(inputFileList){
  inputDF <- read.table(inputFileList, header = TRUE, sep = "\t")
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

# Import sensorgrams form run 1
# Read and save filenames in variable inputRun1
inputRun1 <- paste("./input/binding_curves/Run1/", 
                   list.files(path = "./input/binding_curves/Run1"), sep = "")
# Unify mAb names
inputRun1 <-
  inputRun1 %>%
  str_replace_all("RB34", "BRIC10") %>%
  str_replace_all("RB37", "BRIC20") 
inputRun1clean <-
  inputRun1
# Read and save sensorgrams in list 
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
# Save list in data frame
outputDataframeRun1 <- do.call(rbind.data.frame, out_listRun1) %>%
  separate(name, c("mAb", "Antigene"), sep = "_") %>%
  mutate(run = 1)


# Import sensorgrams from run 2
inputRun2 <- paste("./input/binding_curves/Run2/", 
                   list.files(path = "./input/binding_curves/Run2"), sep = "")
inputRun2 <-
  inputRun2 %>%
  str_replace_all("RB34", "BRIC10") %>%
  str_replace_all("RB37", "BRIC20") 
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


# Import sensorgrams from run 3
inputRun3 <- paste("./input/binding_curves/Run3/", 
                   list.files(path = "./input/binding_curves/Run3"), sep = "")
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


# Import sensorgrams from run 4
inputRun4 <- paste("./input/binding_curves/Run4/", 
                   list.files(path = "./input/binding_curves/Run4"), sep = "")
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


# Import sensorgrams from run 5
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

# Import sensorgrams from run 6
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


# Combine all curves in one dataframe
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
# END import binding curves
####


# Clean environment
rm(list = ls(all.names = TRUE)[!(ls(all.names = TRUE) %in% c("kineticsCombinedClean", 
                                                             "kineticsCombinedHetLig", 
                                                             "outputDataframe"))])




#### 
# START refit off-rates to improve dissociation rate constant estimations
# Filter data to keep only dissociation rates and normalized dissociation rates
outputOffrate <- 
  outputDataframe %>%
  filter(time > 1000) %>%
  group_by(type, run, mAb, Antigene) %>%
  mutate(normRU = log(RU/max(RU)),
         time = time - 1000)

# Save sensorgrams for each mAb in a list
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
    scale_color_manual(name = "Data", values = colorblind_pal()(8), labels = c("Measured", "Fit")) +
    theme_bw()+
    theme(strip.background = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank())
  outplotList[[i]] <- outplot
  names(outplotList)[i] <- unique(outputOffrate$mAb)[i]
}

# Perform linear fits on log normalized dissociation rated
linearFit <-
  outputOffrate %>%
  filter(type == "Cycle") %>%
  group_by(mAb, Antigene, run) %>%
  do(model = tidy(lm(normRU ~ time, data = .))) %>%
  unnest(model) %>%
  mutate(Antigene = case_when(Antigene == "RicinD" ~ "Ricin D",
                              Antigene == "RicinE" ~ "Ricin E",
                              TRUE ~ Antigene))

# Paste result of new fits to results of kinetics fitted by software
kineticsCombinedCleanOffnew <-
  kineticsCombinedClean %>%
  dplyr::filter(!is.na(ka)) %>% 
  filter(interaction != "No binding") %>% 
  mutate(Run = if_else(mAb == "V2G10" & Antigene == "Agglutinin", 6, Run)) %>% # Run 5 could not be analyse due to a jump in the sensorgram
  left_join(linearFit, by = c("mAb", "Antigene", "Run" = "run")) 

# Define function to plot comparisons between fitted and refitted data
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
    scale_color_manual(name = "Data", values = colorblind_pal()(8), labels = c("Measured", "Fit", "New"))
  return(outplot)
}

# Save plots in list
outplotListCombined <- list()
for(i in seq(1,nrow(kineticsCombinedCleanOffnew),2)){
  outplotListCombined[[i]] <- plotComparison(i)
  names(outplotListCombined)[i] <- paste(kineticsCombinedCleanOffnew$mAb[i],
                                         kineticsCombinedCleanOffnew$Antigene[i],
                                         kineticsCombinedCleanOffnew$Run[i], sep = " ")
}

# Save plots in folder
for(i in c(1:length(outplotListCombined[names(outplotListCombined) != ""]))){
  ggsave(paste("output/figures/", names(outplotListCombined[names(outplotListCombined) != ""])[i], ".png", sep = ""), 
         outplotListCombined[names(outplotListCombined) != ""][[i]], width = 6, height = 5, dpi = 300)
}
# END refit of dissociation rate constants
####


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
export(kineticsnewexport, "output/2022-05-19_Kinetics_Ricin_mAbs.xlsx")

##
# Generate inset plots as described here:
# https://stackoverflow.com/questions/37867758/insetting-on-facet-grided-and-grid-arrangeed-plot
annotation_custom2 <- function (grob, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf, data) 
{
  layer(data = data, stat = StatIdentity, position = PositionIdentity, 
        geom = ggplot2:::GeomCustomAnn,
        inherit.aes = FALSE, params = list(grob = grob, 
                                           xmin = xmin, xmax = xmax, 
                                           ymin = ymin, ymax = ymax))
}

# Generate plot of comparison of fit and refitted data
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

# Generate plot with combined insets
plotComaprisonInset <- 
  plotComparisonFits +
  annotation_custom2(ggplot2::ggplotGrob(ggarrange(outplotListCombined$`R109 Ricin D 1` +
                                                     ggtitle("R109 Ricin D"),
                                                   outplotListCombined$`RicE5 Ricin E 4` +
                                                     ggtitle("RicE5 Ricin E"),
                                                   align = "hv", 
                                                   common.legend = TRUE)), data=data.frame(mAb=as.factor("R109"), 
                                                                                           Antigene = as.factor("Ricin D"), time=300, RU=150),
                     xmin=-8, xmax=-5, ymin=-4.5, ymax=-3)

# Plot comparison of KD values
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



plotSortData <-
  kineticsnewexport %>%
  mutate(Antigene = str_replace(Antigene, " ", "_")) %>%
  select(mAb, Antigene, meanKDfit) %>%
  pivot_wider(names_from = "Antigene", values_from = "meanKDfit")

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
  scale_fill_manual(values = c(colorblind_pal()(8)[8], colorblind_pal()(8)[6], colorblind_pal()(8)[5],
                               colorblind_pal()(8)[7], colorblind_pal()(8)[4], colorblind_pal()(8)[3])) +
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
  scale_fill_manual(values = c(colorblind_pal()(8)[8], colorblind_pal()(8)[6], colorblind_pal()(8)[5],
                               colorblind_pal()(8)[7], colorblind_pal()(8)[4], colorblind_pal()(8)[3])) +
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
  scale_fill_manual(values = c(colorblind_pal()(8)[8], colorblind_pal()(8)[6], colorblind_pal()(8)[5],
                               colorblind_pal()(8)[7], colorblind_pal()(8)[4], colorblind_pal()(8)[3])) +
  #labs(x = "Time (s)", y = "Response (RU)")+
  scale_x_continuous(name = "Time (s)", limits = c(0,1400)) +
  scale_y_continuous(name = "Response (RU)", expand = c(0.1,2)) +
  facet_wrap("mAbSort")

plotCurvesCombined <-
  ggarrange(plotCurvesRicinD, plotCurvesRicinE, plotCurvesAgglutinin,
            ncol = 3, align = "hv", labels = "auto")

# Plot heatmap of affinity data
plotHeatMap <-
  plotSortData %>%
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

# Plot comparison between KD for ricin D and ricin E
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

