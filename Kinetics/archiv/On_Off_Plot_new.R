library(readxl)
library(tidyverse)
library(xlsx)
library(scales)
# import der Exceltabelle
onOffData <- read_excel("./20181022_Auswertung_Ricin_mAbs_Tabelle_Zusammen.xlsx")

# Berechnung der Zusammenfassung
# http://www.cookbook-r.com/Graphs/Plotting_means_and_error_bars_(ggplot2)/

## Gives count, mean, standard deviation, standard error of the mean, and confidence interval (default 95%).
##   data: a data frame.
##   measurevar: the name of a column that contains the variable to be summariezed
##   groupvars: a vector containing names of columns that contain grouping variables
##   na.rm: a boolean that indicates whether to ignore NA's
##   conf.interval: the percent range of the confidence interval (default is 95%)
summarySE <- function(data=NULL, measurevar, groupvars=NULL, na.rm=FALSE,
                      conf.interval=.95, .drop=TRUE) {
  library(plyr)
  
  # New version of length which can handle NA's: if na.rm==T, don't count them
  length2 <- function (x, na.rm=FALSE) {
    if (na.rm) sum(!is.na(x))
    else       length(x)
  }
  
  # This does the summary. For each group's data frame, return a vector with
  # N, mean, and sd
  datac <- ddply(data, groupvars, .drop=.drop,
                 .fun = function(xx, col) {
                   c(N    = length2(xx[[col]], na.rm=na.rm),
                     mean = mean   (xx[[col]], na.rm=na.rm),
                     sd   = sd     (xx[[col]], na.rm=na.rm)
                   )
                 },
                 measurevar
  )
  
  # Rename the "mean" column    
  datac <- rename(datac, c("mean" = measurevar))
  
  datac$se <- datac$sd / sqrt(datac$N)  # Calculate standard error of the mean
  
  # Confidence interval multiplier for standard error
  # Calculate t-statistic for confidence interval: 
  # e.g., if conf.interval is .95, use .975 (above/below), and use df=N-1
  ciMult <- qt(conf.interval/2 + .5, datac$N-1)
  datac$ci <- datac$se * ciMult
  
  return(datac)
}


# Berechnung der Zusammenfassungen für das Plotting der Standarabweichungen
onOffDataKa <- summarySE(onOffData, measurevar= "ka (M-1s-1)",
                         groupvars=c("mAb", "Antigene"))
onOffDataKd<- summarySE(onOffData, measurevar= "kd (s-1)",
                        groupvars=c("mAb", "Antigene"))
onOffDataKD<- summarySE(onOffData, measurevar= "KD (M)",
                        groupvars=c("mAb", "Antigene"))
onOffDataSummary <- bind_cols(onOffDataKa, onOffDataKd, onOffDataKD)
onOffDataSummary <- onOffDataSummary[complete.cases(onOffDataSummary),] 

write.xlsx(onOffDataSummary, "Ricin_kinetics.xlsx")

onOffDataSummaryRicin <- 
  onOffDataSummary %>%
  filter(!grepl("Aggl", mAb)) %>%
  filter(!grepl("Aggl", Antigene))


# Berechnung der Isobaren
kdLines <- seq(-2, -10, -1)
kaLines <- seq(4, 7, 1)
`kd (s-1)`<- rep(kdLines, length(kaLines))
`ka (M-1s-1)` <- rep(kaLines, each = length(kdLines))
isobars <- as.data.frame(cbind(`kd (s-1)`, `ka (M-1s-1)`))
isobars <- mutate(isobars, KD = `kd (s-1)`-`ka (M-1s-1)`)
isobarsFiltered <- 
  isobars %>%
  filter(KD >=-12 & KD < -6)

base_breaks <- function(n = 10){
  function(x) {
    axisTicks(log10(range(x, na.rm = TRUE)), log = TRUE, n = n)
  }
}

# Plotting für Ricin
RicinPlot <- 
  onOffDataSummaryRicin %>%
  filter(Antigene %in% c("Ricin")) %>%
  filter(!mAb %in% c("RB34", "RB37"))%>%
  ggplot()+
  scale_shape_manual(values=1:nlevels(as.factor(onOffDataSummaryRicin$mAb))) +
  labs(x = "ka (M-1s-1)",
       y = "kd (s-1)",
       color ="Antibody",
       shape = "Antibody",
       linetype = "KD Isobars")+
  ggtitle("On-/Off Plot")+
  geom_linerange(mapping = aes(x = log10(`ka (M-1s-1)`), y = log10(`kd (s-1)`),
                               color = as.factor(mAb),
                               shape = as.factor(mAb),
                               ymin=log10(`kd (s-1)`-se1),
                               ymax=log10(`kd (s-1)`+se1)))+
  geom_errorbarh(mapping =aes(x = log10(`ka (M-1s-1)`), y = log10(`kd (s-1)`),
                              color = as.factor(mAb),
                              shape = as.factor(mAb),
                              xmin=log10(`ka (M-1s-1)`-se),
                              xmax=log10(`ka (M-1s-1)`+se)))+
  geom_point(mapping = aes(x = log10(`ka (M-1s-1)`), y = log10(`kd (s-1)`),
                           color = as.factor(mAb), 
                           shape = as.factor(mAb)),
             size = 3)+
  geom_line(data = isobarsFiltered, mapping = aes(x = `ka (M-1s-1)`, y = `kd (s-1)`,
                                                  linetype = as.factor(KD)))+
  coord_cartesian(xlim = c(4, 6), ylim = c(-2,-6))+
  scale_x_continuous(breaks = seq(4,6), labels = (math_format(10^.x)), expand = c(0, 0)) +
  scale_y_continuous(breaks = seq(-2,-6), labels = (math_format(10^.x)), expand = c(0, 0)) +
  theme_bw()+
  annotation_logticks()



ggsave(paste("RicinPlot",".png", sep = ""),
       plot = RicinPlot,
       scale = 1,
       width = 19,
       height = 17,
       units = c("cm"),
       dpi = 300,
       limitsize = TRUE) 

