require(dplyr)
require(treeio)
require(ape)
require(qiime2R)
require(tibble)
require(phyloseq)
require(vegan)
require(dunn.test)
require(ggplot2)
require(ggpubr)
require(pairwiseAdonis)
require(stats)
require(fmsb)
require(plotfunctions)
require(tidyr)
require(ANCOMBC)
require(lme4)
require(lmerTest)
require(car)
require(DT)
require(microbiome)
require(ComplexHeatmap)
require(ggh4x)
require(forcats)
require(diptest)
require(plotrix)
require(lmPerm)
require(scales)
require(emmeans)
require(colorspace)
require(cowplot)
require(ggeffects)
require(AICcmodavg)
require(purrr) 
require(RColorBrewer)
require(Hmisc)
require(corrplot)
require(factoextra)
require(patchwork)
require(stringr)
require(ggrepel)
require(UpSetR)
require(gridExtra)
require(magick)
require(ggeffects)
require(maaslin3)
require(funrar)
require(FEAST)
require(lmerTest) 
require(readr)
require(file2meco)

setwd("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis")

##Field data 
Field_metadata<-read.csv("Field_metadata.csv",header=T)
Field_ASV<-read.csv("Field_ASV_table.csv",header=T)


#Lab data
Lab_ASV<-read.csv("Lab_ASV_table.csv",header=T)  #109 
Lab_ASV$sample_type<-as.factor(Lab_ASV$sample_type)
summary(Lab_ASV$sample_type) #82 gut samples, 27 water samples
#Lab_metadata_original<-read.csv("Lab_metadata_all_samples_original.csv",header=T)
#Waiting for margot to send me the lab water pfas data

Lab_metadata_guts<-read.csv("Lab_metadata_guts.csv",header=T)  #82 gut samples, 
merge<-merge(Lab_metadata_guts,Lab_ASV, by = "sampleid_single")
Lab_ASV<-merge[,c(1, 14:534)]
all(Lab_metadata_guts$sampleid_single  == Lab_ASV$sampleid_single) #TRUE

Lab_metadata_guts$sampleid_single<-as.character(Lab_metadata_guts$sampleid_single)

#water<-anti_join(Lab_ASV,Lab_metadata_guts, by ="sampleid_single")

##############################################################################################
############  Supplementary Figure 1. Alpha rarefaction curve   ##############################
##############################################################################################
alpha_field<-read.csv("alpha_rarefaction_curve_shannon_field.csv", header  = TRUE)
alpha_lab<-read.csv("alpha_rarefaction_curve_shannon_lab.csv", header  = TRUE)


long_field <- alpha_field %>%
  pivot_longer(
    cols = matches("^depth\\.\\d+_iter\\.\\d+$"),
    names_to = "key",
    values_to = "shannon"
  ) %>%
  extract(
    key,
    into = c("depth", "iter"),
    regex = "depth\\.(\\d+)_iter\\.(\\d+)",
    convert = TRUE)

long_lab <- alpha_lab %>%
  pivot_longer(
    cols = matches("^depth\\.\\d+_iter\\.\\d+$"),
    names_to = "key",
    values_to = "shannon"
  ) %>%
  extract(
    key,
    into = c("depth", "iter"),
    regex = "depth\\.(\\d+)_iter\\.(\\d+)",
    convert = TRUE)


alpha_curve_field <- ggplot(
  long_field,
  aes(x = depth, y = shannon, group = sample.id, color = sample.id)) +
  stat_summary(fun = mean, geom = "line", linewidth = 0.6) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0) +
  theme_classic() +
  labs(x = "Sequencing Depth", y = "Shannon Diversity") +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    axis.line = element_blank(),
    panel.grid = element_blank(),
    legend.position = "none")


alpha_curve_lab <- ggplot(
  long_lab,
  aes(x = depth, y = shannon, group = sample.id, color = sample.id)) +
  stat_summary(fun = mean, geom = "line", linewidth = 0.6) +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0) +
  theme_classic() +
  labs(x = "Sequencing Depth", y = "Shannon Diversity") +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    axis.line = element_blank(),
    panel.grid = element_blank(),
    legend.position = "none")


png("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/Figures/Sup_Fig1_Alpha_Rarefaction.png",res=300, height=5, width=10, units="in")

combined <- ggdraw() +
  draw_plot(alpha_curve_field,
            x = 0, y = 0.06, width = 0.48, height = 0.9) +
  draw_plot(alpha_curve_lab,
            x = 0.5, y = 0.06, width = 0.48, height = 0.9) +
  draw_label("A", x = 0.01, y = 0.97,
             hjust = 0, vjust = 1,
             fontface = "bold", size = 18) +
  draw_label("B", x = 0.51, y = 0.97,
             hjust = 0, vjust = 1,
             fontface = "bold", size = 18)

print(combined)
dev.off()


#############################################################################################################################
############  Table 1. Host characteristics, water physicochemical parameters, and PFAS concentrations of field samples  ####
#############################################################################################################################

Field_metadata <-Field_metadata %>%
  mutate(across(c(Site, SampleType, Sex,PFTA_TF,PFOA_TF,PFTrDA_TF,PFHxA_TF), as.factor)) %>%
  mutate(across(c(
    Perfluorobutanoic.acid.PFBA, Perfluoropentanoic.acid.PFPeA,
    Perfluorobutanesulfonic.acid.PFBS, Perfluorohexanoic.acid.PFHxA,
    X1H.1H.2H.2H.perfluorohexanesulfonic.acid.4.2FTS, 
    Perfluoropentane.sulfonic.acid.PFPeS, HFPO.DA.GenX,
    ADONA, Perfluoroheptanoic.acid.PFHpA, Perfluorohexanesulfonic.acid.PFHxS,
    Perfluorooctanoic.acid.PFOA, Perfluoroheptane.sulfonic.acid.PFHpS,
    X1H.1H.2H.2H.perfluorooctanesulfonic.acid.6.2FTS, X9Cl.PF3ONS,
    Perfluorononanoic.acid.PFNA, perfluorooctane.sulfonic.acid.PFOS, 
    Perfluorononane.sulfonic.acid.PFNS, X1H.1H.2H.2H.perfluorodecanesulfonic.acid.8.2FTS, 
    Perfluorodecanoic.acid.PFDA, NMeFOSAA, Perfluorooctane.sulfonamide.PFOSA, 
    Perfluorodecane.sulfonic.acid.PFDS, NEtFOSAA, X11CL.PF3OUdS,
    Perfluoroundecanoic.acid.PFUnA, Perfluorododecanoic.acid.PFDoA, 
    Perfluorotridecanoic.acid.PFTrDA, Perfluorotetradecanoic.acid.PFTA,
    perfluorooctane.sulfonic.acid.PFOS.LOD,Perfluorotetradecanoic.acid.PFTA.LOD,
    Perfluorooctanoic.acid.PFOA.LOD, Perfluorotridecanoic.acid.PFTrDA.LOD, 
    Perfluorotridecanoic.acid.PFTrDA.LOD, Perfluorohexanoic.acid.PFHxA.LOD,
    Perfluorododecanoic.acid.PFDoA.LOD,Perfluorohexanesulfonic.acid.PFHxS.LOD,
    Perfluorobutanesulfonic.acid.PFBS.LOD.w, Perfluoropentanoic.acid.PFPeA.LOD.w,
    Perfluoroheptanoic.acid.PFHpA.LOD.w), as.numeric))

#################################
###### Gut sample metadata ######

#Sex
Field_metadata  %>%
  filter(SampleType == "Gut") %>%
  group_by(Site) %>%
  mutate(Total = n()) %>%
  group_by(Site, Sex) %>%
  summarise(Count = n(),
            Proportion = round(Count / first(Total) * 100, 2), 
            .groups = 'drop')


tab_sex <- table(Field_metadata$Site, Field_metadata$Sex)
chisq.test(tab_sex)



#Mass
#Median and IQR for each lake
mass_stats <- Field_metadata %>%
  group_by(Site) %>%
  summarise(
    Median_Mass = median(mass_g, na.rm = TRUE),
    IQR_Mass = IQR(mass_g, na.rm = TRUE))

print(mass_stats)

anova_mass<-aov(mass_g ~ Site, data = Field_metadata)  
summary(anova_mass) #p=1.14e-05
TukeyHSD(anova_mass)


#Length
#Median and IQR for each lake
length_stats <- Field_metadata %>%
  group_by(Site) %>%
  summarise(
    Median_length = median(length_mm, na.rm = TRUE),
    IQR_length = IQR(length_mm, na.rm = TRUE))

print(length_stats)

anova_length<-aov(length_mm ~ Site, data = Field_metadata)  
summary(anova_length) #p=1.14e-05
TukeyHSD(anova_length)






#All PFAS

#Median and IQR for each lake

#sum PFAS
pfas_selected <- pfas %>%
  filter(SampleType=="Gut")%>%
  select(
    Site,
    perfluorooctane.sulfonic.acid.PFOS,
    Perfluorohexanoic.acid.PFHxA,
    Perfluorohexanesulfonic.acid.PFHxS,
    Perfluorooctanoic.acid.PFOA,
    Perfluorotridecanoic.acid.PFTrDA,
    Perfluorotetradecanoic.acid.PFTA,
    Perfluorododecanoic.acid.PFDoA)

pfas_selected$SumPFAS <- rowSums(pfas_selected[,-1], na.rm = TRUE)

pfas_selected %>%
  group_by(Site) %>%
  summarise(
    median_SumPFAS = median(SumPFAS, na.rm = TRUE),
    IQR_SumPFAS = IQR(SumPFAS, na.rm = TRUE),
    .groups = "drop")

anova_SumPFAS<-aov(SumPFAS ~ Site, data = pfas_selected)  
summary(anova_SumPFAS) #p=0.265
 



#PFOS
pfas_selected %>%
  group_by(Site) %>%
  summarise(
    sample_size = n(),
    detected_n = sum(perfluorooctane.sulfonic.acid.PFOS > 0, na.rm = TRUE),
    detected_percent = detected_n / sample_size * 100,
    median_PFOS = median(perfluorooctane.sulfonic.acid.PFOS, na.rm = TRUE),
    IQR_PFOS = IQR(perfluorooctane.sulfonic.acid.PFOS, na.rm = TRUE),
    .groups = "drop")

anova_PFOS<-aov(perfluorooctane.sulfonic.acid.PFOS ~ Site, data = pfas_selected)  
summary(anova_PFOS) #p= 0.195


#PFOA
pfas_selected %>%
  group_by(Site) %>%
  summarise(
    sample_size = n(),
    detected_n = sum(Perfluorooctanoic.acid.PFOA > 0, na.rm = TRUE),
    detected_percent = detected_n / sample_size * 100,
    median_PFOA = median(Perfluorooctanoic.acid.PFOA, na.rm = TRUE),
    IQR_PFOA = IQR(Perfluorooctanoic.acid.PFOA, na.rm = TRUE),
    .groups = "drop")


#PFTA
pfas_selected %>%
  group_by(Site) %>%
  summarise(
    sample_size = n(),
    detected_n = sum(Perfluorotetradecanoic.acid.PFTA > 0, na.rm = TRUE),
    detected_percent = detected_n / sample_size * 100,
    median_PFTA = median(Perfluorotetradecanoic.acid.PFTA, na.rm = TRUE),
    IQR_PFTA = IQR(Perfluorotetradecanoic.acid.PFTA, na.rm = TRUE),
    .groups = "drop")



#PFTrDA
pfas_selected %>%
  group_by(Site) %>%
  summarise(
    sample_size = n(),
    detected_n = sum(Perfluorotridecanoic.acid.PFTrDA > 0, na.rm = TRUE),
    detected_percent = detected_n / sample_size * 100,
    median_PFTrDA = median(Perfluorotridecanoic.acid.PFTrDA, na.rm = TRUE),
    IQR_PFTrDA = IQR(Perfluorotridecanoic.acid.PFTrDA, na.rm = TRUE),
    .groups = "drop")


#PFHxS
pfas_selected %>%
  group_by(Site) %>%
  summarise(
    sample_size = n(),
    detected_n = sum(Perfluorohexanesulfonic.acid.PFHxS > 0, na.rm = TRUE),
    detected_percent = detected_n / sample_size * 100,
    median_PFHxS = median(Perfluorohexanesulfonic.acid.PFHxS, na.rm = TRUE),
    IQR_PFHxS = IQR(Perfluorohexanesulfonic.acid.PFHxS, na.rm = TRUE),
    .groups = "drop")


#PFDoA
pfas_selected %>%
  group_by(Site) %>%
  summarise(
    sample_size = n(),
    detected_n = sum(Perfluorododecanoic.acid.PFDoA > 0, na.rm = TRUE),
    detected_percent = detected_n / sample_size * 100,
    median_PFDoA = median(Perfluorododecanoic.acid.PFDoA, na.rm = TRUE),
    IQR_PFDoA = IQR(Perfluorododecanoic.acid.PFDoA, na.rm = TRUE),
    .groups = "drop")

#PFHxA
pfas_selected %>%
  group_by(Site) %>%
  summarise(
    sample_size = n(),
    detected_n = sum(Perfluorohexanoic.acid.PFHxA > 0, na.rm = TRUE),
    detected_percent = detected_n / sample_size * 100,
    median_PFHxA= median(Perfluorohexanoic.acid.PFHxA, na.rm = TRUE),
    IQR_PFHxA = IQR(Perfluorohexanoic.acid.PFHxA, na.rm = TRUE),
    .groups = "drop")


###################################
###### Water sample metadata ######

Water<- Field_metadata  %>%
  filter(SampleType == "Water") %>%
  group_by(Site) %>%
  mutate(Total = n())  
 

#sum PFAS
pfas_selected <- Water %>%
  select(
    Site,
    perfluorooctane.sulfonic.acid.PFOS,
    Perfluoropentanoic.acid.PFPeA,
    Perfluorobutanesulfonic.acid.PFBS,
    Perfluorooctanoic.acid.PFOA,
    Perfluorohexanoic.acid.PFHxA,
    Perfluoroheptanoic.acid.PFHpA)

pfas_selected$SumPFAS <- rowSums(pfas_selected[,-1], na.rm = TRUE)

pfas_selected %>%
  group_by(Site) %>%
  summarise(
    median_SumPFAS = median(SumPFAS, na.rm = TRUE),
    IQR_SumPFAS = IQR(SumPFAS, na.rm = TRUE),
    .groups = "drop")

anova_SumPFAS<-aov(SumPFAS ~ Site, data = pfas_selected)  
summary(anova_SumPFAS) #p=0.271


#PFOS
pfas_selected %>%
  group_by(Site) %>%
  summarise(
    sample_size = n(),
    detected_n = sum(perfluorooctane.sulfonic.acid.PFOS > 0, na.rm = TRUE),
    detected_percent = detected_n / sample_size * 100,
    median_PFOS = median(perfluorooctane.sulfonic.acid.PFOS, na.rm = TRUE),
    IQR_PFOS = IQR(perfluorooctane.sulfonic.acid.PFOS, na.rm = TRUE),
    .groups = "drop")


#PFOA
pfas_selected %>%
  group_by(Site) %>%
  summarise(
    sample_size = n(),
    detected_n = sum(Perfluorooctanoic.acid.PFOA > 0, na.rm = TRUE),
    detected_percent = detected_n / sample_size * 100,
    median_PFOA = median(Perfluorooctanoic.acid.PFOA, na.rm = TRUE),
    IQR_PFOA = IQR(Perfluorooctanoic.acid.PFOA, na.rm = TRUE),
    .groups = "drop")


#PFPeA
pfas_selected %>%
  group_by(Site) %>%
  summarise(
    sample_size = n(),
    detected_n = sum(Perfluoropentanoic.acid.PFPeA > 0, na.rm = TRUE),
    detected_percent = detected_n / sample_size * 100,
    median_PFPeA = median(Perfluoropentanoic.acid.PFPeA, na.rm = TRUE),
    IQR_PFPeA = IQR(Perfluoropentanoic.acid.PFPeA, na.rm = TRUE),
    .groups = "drop")


#PFBS
pfas_selected %>%
  group_by(Site) %>%
  summarise(
    sample_size = n(),
    detected_n = sum(Perfluorobutanesulfonic.acid.PFBS > 0, na.rm = TRUE),
    detected_percent = detected_n / sample_size * 100,
    median_PFBS = median(Perfluorobutanesulfonic.acid.PFBS, na.rm = TRUE),
    IQR_PFBS = IQR(Perfluorobutanesulfonic.acid.PFBS, na.rm = TRUE),
    .groups = "drop")

 
#PFHxA
pfas_selected %>%
  group_by(Site) %>%
  summarise(
    sample_size = n(),
    detected_n = sum(Perfluorohexanoic.acid.PFHxA > 0, na.rm = TRUE),
    detected_percent = detected_n / sample_size * 100,
    median_PFHxA = median(Perfluorohexanoic.acid.PFHxA, na.rm = TRUE),
    IQR_PFHxA = IQR(Perfluorohexanoic.acid.PFHxA, na.rm = TRUE),
    .groups = "drop")

pfas_selected$Perfluoroheptanoic.acid.PFHpA


#PFHpA
pfas_selected %>%
  group_by(Site) %>%
  summarise(
    sample_size = n(),
    detected_n = sum(Perfluoroheptanoic.acid.PFHpA > 0, na.rm = TRUE),
    detected_percent = detected_n / sample_size * 100,
    median_PFHxA = median(Perfluoroheptanoic.acid.PFHpA, na.rm = TRUE),
    IQR_PFHxA = IQR(Perfluoroheptanoic.acid.PFHpA, na.rm = TRUE),
    .groups = "drop")


#############################################################################################################################
######################################  Table 2. Host characteristics of lab samples  ####################################### 
#############################################################################################################################


#Sex
Lab_metadata_guts %>%
  count(Temperature, Treatment, Sex, name = "Count") %>%
  group_by(Temperature, Treatment) %>%
  mutate(
    Total = sum(Count),
    Proportion = round(Count / Total * 100, 2)
  ) %>%
  ungroup()


#Mass
mass_stats <- Lab_metadata_guts %>%
  group_by(Temperature,Treatment) %>%
  summarise(
    Median_Mass = median(Mass, na.rm = TRUE),
    IQR_Mass = IQR(Mass, na.rm = TRUE))

print(mass_stats)

 
#length
length_stats <- Lab_metadata_guts %>%
  group_by(Temperature,Treatment) %>%
  summarise(
    Median_length = median(Length, na.rm = TRUE),
    IQR_length = IQR(Length, na.rm = TRUE))

print(length_stats)


#PFOS
Lab_metadata_guts %>%
  group_by(Temperature,Treatment) %>%
  summarise(
    sample_size = n(),
    detected_n = sum(PFOS. > 0, na.rm = TRUE),
    detected_percent = detected_n / sample_size * 100,
    median_PFOS = median(PFOS., na.rm = TRUE),
    IQR_PFOS = IQR(PFOS., na.rm = TRUE),
    .groups = "drop")



#PFOA
Lab_metadata_guts %>%
  group_by(Temperature,Treatment) %>%
  summarise(
    sample_size = n(),
    detected_n = sum(PFOA > 0, na.rm = TRUE),
    detected_percent = detected_n / sample_size * 100,
    median_PFOS = median(PFOA, na.rm = TRUE),
    IQR_PFOS = IQR(PFOA, na.rm = TRUE),
    .groups = "drop")

#sumpfas
Lab_metadata_guts %>%
  group_by(Temperature,Treatment) %>%
  summarise(
    sample_size = n(),
    detected_n = sum(TOTAL.. > 0, na.rm = TRUE),
    detected_percent = detected_n / sample_size * 100,
    median_PFOS = median(TOTAL.., na.rm = TRUE),
    IQR_PFOS = IQR(TOTAL.., na.rm = TRUE),
    .groups = "drop")



##Statistical analysis

Lab_metadata_guts <- Lab_metadata_guts %>%
  mutate(Group = interaction(Temperature, Treatment, sep = "_"))

summary(Lab_metadata_guts)

cor.test(Lab_metadata_guts$Mass, Lab_metadata_guts$Length)  #p-value < 2.2e-16

tab_sex <- table(Lab_metadata_guts$Group, Lab_metadata_guts$Sex)
chisq.test(tab_sex)  #p=0.88

anova_mass<-aov(Mass ~ Group, data = Lab_metadata_guts)  
summary(anova_mass)   #p=0.407
 
anova_length<-aov(Length ~ Group, data = Lab_metadata_guts)  
summary(anova_length)   #p=0.444


#############################################################################################################################
######################################  Table 3. PFAS concentration of lab samples  ####################################### 
#############################################################################################################################

# Clean vs. PFAS, tested separately WITHIN each temperature
temps <- c("24", "26", "28.5")
 
Lab_metadata_guts$Treatment<-as.factor(Lab_metadata_guts$Treatment)
Lab_metadata_guts$Temperature<-as.factor(Lab_metadata_guts$Temperature)

for (t in temps) {
  sub <- Lab_metadata_guts %>% filter(Temperature == t)
  cat("\n--- Temperature:", t, "C ---\n")
  cat("PFOS:  ");    print(t.test(PFOS.    ~ Treatment, data = sub))
  cat("PFOA:  ");    print(t.test(PFOA    ~ Treatment, data = sub))
  cat("SumPFAS: ");  print(t.test(TOTAL.. ~ Treatment, data = sub))
}



#PFAS bioaccumulation across the 3 temperatures, WITHIN the PFAS-exposed group only

pfas_only <- Lab_metadata_guts %>% filter(Treatment == "PFAS")

aov_pfos    <- aov(PFOS.    ~ Temperature, data = pfas_only)
summary(aov_pfos) #not sig
 

aov_pfoa    <- aov(PFOA    ~ Temperature, data = pfas_only)
summary(aov_pfoa)
TukeyHSD(aov_pfoa)

aov_sumpfas <- aov(TOTAL..~ Temperature, data = pfas_only)
summary(aov_sumpfas) #not sig
 
 






#############################################################################################################################
############  Supplementary Figure 3. Principal component analysis (PCA) of environmental variables across sampling sites.   
#############################################################################################################################

Field_metadata_env <- Field_metadata %>%
  distinct(Site, .keep_all = TRUE) %>%
  column_to_rownames(var = "Site") 


Field_metadata_env$Conductivity_clean <- as.numeric(
  gsub(",", ".", gsub(" ", "", Field_metadata_env$Conductivity..us.cm.)))

summary(Field_metadata_env)

env_pca<-Field_metadata_env[, c("Air.Temp...F.","Conductivity_clean","pH","DO..mg.L.","Salinity..ppt.","Water.temp...degC.")]
summary(env_pca)


env_pca <- env_pca %>%
  rename(
    `Air temperature (°F)` = Air.Temp...F.,
    `Conductivity (μS/cm)` = Conductivity_clean,
    `DO (mg/L)` = DO..mg.L.,
    `Salinity (ppt)` = Salinity..ppt.,
    `Water temperature (°C)` = Water.temp...degC.)

PCA <-prcomp(env_pca,scale.=TRUE)

#PC1 explained the largest proportion of variance (62.1%) among measured variables, 
#driven driven mainly by Salinity (0.509), pH (0.507), Conductivity (0.500), and DO (0.412)
loadings_pc1 <- PCA$rotation[, "PC1"]

#Plots
p1 <- fviz_pca_biplot(PCA,repel = TRUE,col.var = "#2E9FDF", col.ind = "black",
                      labelsize = 4, varsize = 4) +
  labs(x = "PC1 (62.1%)",y = "PC2 (33.7%)", title = "A") +
  theme(
    plot.title = element_text(size = 20, face = "bold", hjust = 0),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    axis.title = element_text(color = 'black', family = "Arial", size = 14),
    axis.text = element_text(colour = 'black', size = 13, margin = unit(0.6, "lines")),
    axis.ticks = element_line(color = 'black'), 
    axis.ticks.length = unit(0.4, "lines")) 


p2<- fviz_eig(PCA)+
  labs(title = "B") +
  theme(
    plot.title = element_text(size = 20, face = "bold", hjust = 0),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    axis.title = element_text(color = 'black', family = "Arial", size = 14),
    axis.text = element_text(colour = 'black', size = 13, margin = unit(0.6, "lines")),
    axis.ticks = element_line(color = 'black'), 
    axis.ticks.length = unit(0.4, "lines"))


combined_plot <- p1 + plot_spacer() + p2 +
  plot_layout(widths = c(1, 0.05, 1))

ggsave("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/Figures/Sup_Fig2_env_PCA.svg",
       combined_plot,
       width = 12,
       height = 6)






##################################################################################################################################################### 
############  Supplementary Figure 7. Lake-level alpha and beta diversity analysis on site for just visualization - gut and water samples  ##########  
##################################################################################################################################################### 

############
##Field gut data 
############
Field_metadata<-read.csv("Field_metadata.csv",header=T)
Field_ASV<-read.csv("Field_ASV_table.csv",header=T)

merge<-merge(Field_metadata,Field_ASV, by = "newID")
Field_metadata<-merge[,c(1:73)]
Field_ASV<-merge[,-c(2:73)]

all(Field_metadata$newID  == Field_ASV$newID) #TRUE


## Alpha diversity
## Observed Richness and Shannon
Field_metadata<-column_to_rownames(Field_metadata, var="newID")
Field_ASV_alpha<-column_to_rownames(Field_ASV, var="newID")
t_Field_ASV_alpha<-t(Field_ASV_alpha)
Field_ASV_alpha<-otu_table(t_Field_ASV_alpha, taxa_are_rows=TRUE)


Field_phyloseq_alpha<-phyloseq(otu_table(Field_ASV_alpha),sample_data(Field_metadata))
Field_alpha_index<-estimate_richness(Field_phyloseq_alpha, measures=c("Observed","Shannon"))

Field_alpha_index<-rownames_to_column(Field_alpha_index, var="newID")

Field_metadata<-rownames_to_column(Field_metadata, var="newID")
Field_metadata_alpha<-merge(Field_metadata, Field_alpha_index, by="newID")

Field_metadata_alpha$Sex <-as.factor(Field_metadata_alpha$Sex)
Field_metadata_alpha$Site <-as.factor(Field_metadata_alpha$Site)
summary(Field_metadata_alpha)



#extract pc1 
Field_metadata_env$Env_PC1 <- PCA$x[,1]

#How much that variable contributes to PC1
loadings <- PCA[["rotation"]]
 
#Filter out gut samples, n=75
Field_metadata_alpha<-filter(Field_metadata_alpha, SampleType == "Gut")


####################
##Alpha diversity###

#mean and sd of Observed richness and Shannon 
site_means <-Field_metadata_alpha %>%
  group_by(Site) %>%
  summarise(
    obs_mean = mean(Observed, na.rm = TRUE),
    obs_sd   = sd(Observed, na.rm = TRUE),
    shan_mean = mean(Shannon, na.rm = TRUE),
    shan_sd   = sd(Shannon, na.rm = TRUE))

#Field_metadata_env<-rownames_to_column(Field_metadata_env, var="Site")
site_means_alpha<-merge(site_means, Field_metadata_env, by = "Site") # n=4

p_obs_pc1 <- ggplot(site_means_alpha, aes(x = Env_PC1, y = obs_mean, label = Site)) +
  geom_point(size = 5, color = "black") +
  geom_text(vjust = -1.3, size = 4.5) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +  # extra 15% headroom on top
  labs(x = "Environmental PC1", y = "Mean observed richness of gut samples", title = "A") +
  theme(
    plot.title = element_text(size = 20, face = "bold", hjust = 0),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    axis.text = element_text(size = 13, colour = "black"),
    axis.title = element_text(size = 14))

p_obs_pc1



p_shan_pc1 <- ggplot(site_means_alpha, aes(x = Env_PC1, y = shan_mean, label = Site)) +
  geom_point(size = 5, color = "black") +
  geom_text(vjust = -1.3, size = 4.5) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +  # extra 15% headroom on top
  labs(x = "Environmental PC1", y = "Mean Shannon diversity of gut samples", title = "B") +
  theme(
    plot.title = element_text(size = 20, face = "bold", hjust = 0),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    axis.text = element_text(size = 13, colour = "black"),
    axis.title = element_text(size = 14))

p_shan_pc1



############################
#Beta diversity
Field_metadata_alpha_clean <- Field_metadata_alpha %>%
  drop_na(Sex)
Field_ASV<-read.csv("Field_ASV_table.csv",header=T)

merge<-merge(Field_metadata_alpha_clean,Field_ASV, by = "newID")
Field_metadata_alpha_clean<-merge[,c(1:75)]
Field_ASV_clean<-merge[,-c(2:75)]

#make sure this is gut samples on
Field_ASV<-Field_ASV_clean
#lake level calculations
 
#1)per-fish relative abundance
Field_ASV <- as.matrix(Field_ASV[,-1])
Field_ASV_rel <- Field_ASV  / rowSums(Field_ASV)

#2) aggregate to lake mean composition 
lake <- Field_metadata_alpha$Site  #make sure the lake and ID match
asv_lake_rel_sum <- rowsum(Field_ASV_rel, group = lake)  #sum of the rel abun in each lake
n_per <- as.vector(table(lake))  # how many fish in each lake
asv_lake_lake <- sweep(asv_lake_rel_sum, 1, n_per, "/")  # divide by n → mean composition

# 3) update metadata and calculate Sor and Bray
asv_lake_lake<-as.data.frame(asv_lake_lake)
asv_lake_lake<-rownames_to_column(asv_lake_lake, var="Site")
 
# 4) Distance matrices from lake-level mean composition
Lake_Dist_Sor<-vegdist(asv_lake_lake[,-1],method="bray", binary=TRUE) #distance
Lake_Dist_BC<-vegdist(asv_lake_lake[,-1],method="bray", binary=FALSE) #distance

# 5) PCoA on the 4x4 distance matrices
lake_pcoa_sor <- cmdscale(Lake_Dist_Sor, k = 2, eig = FALSE)
lake_pcoa_bc  <- cmdscale(Lake_Dist_BC,  k = 2, eig = FALSE)
 
pcoa_sor_df <- as.data.frame(lake_pcoa_sor) %>%
  rename(PCoA1_Sor = V1, PCoA2_Sor = V2)  

rownames(pcoa_sor_df) <- c("BP", "BR", "ST", "WH")
pcoa_sor_df<-rownames_to_column(pcoa_sor_df, var ="Site")


pcoa_bc_df <- as.data.frame(lake_pcoa_bc) %>%
  rename(PCoA1_BC = V1, PCoA2_BC = V2)

rownames(pcoa_bc_df) <- c("BP", "BR", "ST", "WH")
pcoa_bc_df<-rownames_to_column(pcoa_bc_df, var ="Site")


# 6) Merge with environmental PC1
Field_metadata_env <- Field_metadata_env %>%
  left_join(pcoa_bc_df, by = "Site") %>%
  left_join(pcoa_sor_df, by = "Site")
 

p_sor_pc1 <- ggplot(Field_metadata_env , aes(x = Env_PC1, y = PCoA1_Sor, label = Site)) +
  geom_point(size = 5, color = "black") +
  geom_text(vjust = -1.3, size = 4.5) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.15))) +
  labs(x = "Environmental PC1", y = "Sorensen PCoA1 of gut samples", title = "C") +
  theme(
    plot.title = element_text(size = 20, face = "bold", hjust = 0),
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    axis.text = element_text(size = 13, colour = "black"),
    axis.title = element_text(size = 14))



p_BC_pc1 <- ggplot(Field_metadata_env , aes(x = Env_PC1, y = PCoA1_BC, label = Site)) +
  geom_point(size = 5, color = "black") +
  geom_text(vjust = -1.3, size = 4.5) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.15))) +
  labs(x = "Environmental PC1", y = "Bray-Curtis PCoA1 of gut samples",, title = "D") +
  theme(
    plot.title = element_text(size = 20, face = "bold", hjust = 0),
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    axis.text = element_text(size = 13, colour = "black"),
    axis.title = element_text(size = 14))



########################
### Water samples ######
########################
Field_ASV<-read.csv("Field_ASV_table.csv",header=T)
Field_metadata_water<-filter(Field_metadata, SampleType =="Water")
merge<-merge(Field_metadata_water, Field_ASV, by = "newID")
Field_ASV_water<-merge[,-c(2:73)]
Field_metadata_water<-merge[,c(1:73)]


## Alpha diversity
## Observed Richness and Shannon
Field_metadata_water<-column_to_rownames(Field_metadata_water, var="newID")
Field_ASV_alpha_water<-column_to_rownames(Field_ASV_water, var="newID")
t_Field_ASV_alpha_water<-t(Field_ASV_alpha_water)
Field_ASV_alpha_water<-otu_table(t_Field_ASV_alpha_water, taxa_are_rows=TRUE)


Field_phyloseq_alpha_water<-phyloseq(otu_table(Field_ASV_alpha_water),sample_data(Field_metadata_water))
Field_alpha_index_water<-estimate_richness(Field_phyloseq_alpha_water, measures=c("Observed","Shannon"))

Field_alpha_index_water<-rownames_to_column(Field_alpha_index_water, var="newID")

Field_metadata_water<-rownames_to_column(Field_metadata_water, var="newID")
Field_metadata_alpha_water<-merge(Field_metadata_water, Field_alpha_index_water, by="newID")


#extract pc1 
Field_metadata_env$Env_PC1 <- PCA$x[,1]

#How much that variable contributes to PC1
loadings <- PCA[["rotation"]]





####################
##Alpha diversity###

#mean and sd of Observed richness and Shannon 
site_means_water <-Field_metadata_alpha_water %>%
  group_by(Site) %>%
  summarise(
    obs_mean = mean(Observed, na.rm = TRUE),
    obs_sd   = sd(Observed, na.rm = TRUE),
    shan_mean = mean(Shannon, na.rm = TRUE),
    shan_sd   = sd(Shannon, na.rm = TRUE))

#Field_metadata_env<-rownames_to_column(Field_metadata_env, var="Site")
site_means_alpha_water<-merge(site_means_water, Field_metadata_env, by = "Site") # n=4

p_obs_pc1_water <- ggplot(site_means_alpha_water, aes(x = Env_PC1, y = obs_mean, label = Site)) +
  geom_point(size = 5, color = "black") +
  geom_text(vjust = -1.3, size = 4.5) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +  # extra 15% headroom on top
  labs(x = "Environmental PC1", y = "Mean observed richness of water samples", title = "E") +
  theme(
    plot.title = element_text(size = 20, face = "bold", hjust = 0),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    axis.text = element_text(size = 13, colour = "black"),
    axis.title = element_text(size = 14))

p_obs_pc1_water



p_shan_pc1_water <- ggplot(site_means_alpha_water, aes(x = Env_PC1, y = shan_mean, label = Site)) +
  geom_point(size = 5, color = "black") +
  geom_text(vjust = -1.3, size = 4.5) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +  # extra 15% headroom on top
  labs(x = "Environmental PC1", y = "Mean Shannon diversity of water samples", title = "F") +
  theme(
    plot.title = element_text(size = 20, face = "bold", hjust = 0),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    axis.text = element_text(size = 13, colour = "black"),
    axis.title = element_text(size = 14))

p_shan_pc1_water


############################
#Beta diversity
 
 
#1)per-fish relative abundance
Field_ASV_water <- as.matrix(Field_ASV_water[,-1])
Field_ASV_rel_water <- Field_ASV_water  / rowSums(Field_ASV_water)

#2) aggregate to lake mean composition 
lake_water <- Field_metadata_alpha_water$Site  #make sure the lake and ID match
asv_lake_rel_sum_water <- rowsum(Field_ASV_rel_water, group = lake_water)  #sum of the rel abun in each lake
n_per_water <- as.vector(table(lake_water))  # how many fish in each lake
asv_lake_lake_water <- sweep(asv_lake_rel_sum_water, 1, n_per_water, "/")  # divide by n → mean composition

# 3) update metadata and calculate Sor and Bray
asv_lake_lake_water<-as.data.frame(asv_lake_lake_water)
asv_lake_lake_water<-rownames_to_column(asv_lake_lake_water, var="Site")

# 4) Distance matrices from lake-level mean composition
Lake_Dist_Sor_water<-vegdist(asv_lake_lake_water[,-1],method="bray", binary=TRUE) #distance
Lake_Dist_BC_water<-vegdist(asv_lake_lake_water[,-1],method="bray", binary=FALSE) #distance

# 5) PCoA on the 4x4 distance matrices
lake_pcoa_sor_water <- cmdscale(Lake_Dist_Sor_water, k = 2, eig = FALSE)
lake_pcoa_bc_water  <- cmdscale(Lake_Dist_BC_water,  k = 2, eig = FALSE)

pcoa_sor_df_water <- as.data.frame(lake_pcoa_sor_water) %>%
  rename(PCoA1_Sor_water = V1, PCoA2_Sor_water = V2)  

rownames(pcoa_sor_df_water) <- c("BP", "BR", "ST", "WH")
pcoa_sor_df_water<-rownames_to_column(pcoa_sor_df_water, var ="Site")


pcoa_bc_df_water <- as.data.frame(lake_pcoa_bc_water) %>%
  rename(PCoA1_BC_water= V1, PCoA2_BC_water = V2)

rownames(pcoa_bc_df_water) <- c("BP", "BR", "ST", "WH")
pcoa_bc_df_water<-rownames_to_column(pcoa_bc_df_water, var ="Site")


# 6) Merge with environmental PC1
Field_metadata_env_water <- Field_metadata_env %>%
  left_join(pcoa_bc_df_water, by = "Site") %>%
  left_join(pcoa_sor_df_water, by = "Site")


p_sor_pc1_water <- ggplot(Field_metadata_env_water , aes(x = Env_PC1, y = PCoA1_Sor_water, label = Site)) +
  geom_point(size = 5, color = "black") +
  geom_text(vjust = -1.3, size = 4.5) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.15))) +
  labs(x = "Environmental PC1", y = "Sorensen PCoA1 of water samples", title = "G") +
  theme(
    plot.title = element_text(size = 20, face = "bold", hjust = 0),
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    axis.text = element_text(size = 13, colour = "black"),
    axis.title = element_text(size = 14))



p_BC_pc1_water <- ggplot(Field_metadata_env_water , aes(x = Env_PC1, y = PCoA1_BC_water, label = Site)) +
  geom_point(size = 5, color = "black") +
  geom_text(vjust = -1.3, size = 4.5) +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.15))) +
  labs(x = "Environmental PC1", y = "Bray-Curtis PCoA1 of water samples",, title = "H") +
  theme(
    plot.title = element_text(size = 20, face = "bold", hjust = 0),
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    axis.text = element_text(size = 13, colour = "black"),
    axis.title = element_text(size = 14))





combined_lake_plot <- wrap_plots(
  p_obs_pc1, p_shan_pc1,
  p_sor_pc1, p_BC_pc1,
  p_obs_pc1_water, p_shan_pc1_water,
  p_sor_pc1_water, p_BC_pc1_water,
  ncol = 4,
  nrow=2,
  byrow = TRUE)


ggsave(
  "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/Figures/Sup_Fig3_lake_level_gut_water.png",
  combined_lake_plot,
  width = 19,
  height = 9,
  units = "in",
  dpi = 600)




############################################################################################################################################################################# 
############  Supplementary Table 2&3: influence of host characteristics (sex and mass) and environmental (sampling site) on field gut microbiota diversity    ############### 
############################################################################################################################################################################# 
cor.test(Field_metadata$mass_g, Field_metadata$length_mm)  #p-value < 2.2e-16
cor.test(Lab_metadata_guts$Mass, Lab_metadata_guts$Length)  #p-value < 2.2e-16

#################################### 
############## Field data ########## 
####################################
Field_metadata<-read.csv("Field_metadata.csv",header=T)
Field_ASV<-read.csv("Field_ASV_table.csv",header=T)

merge<-merge(Field_metadata,Field_ASV, by = "newID")
Field_metadata<-merge[,c(1:73)]
Field_ASV<-merge[,-c(2:73)]

all(Field_metadata$newID  == Field_ASV$newID) #TRUE


## Alpha diversity
## Observed Richness and Shannon
Field_metadata<-column_to_rownames(Field_metadata, var="newID")
Field_ASV_alpha<-column_to_rownames(Field_ASV, var="newID")
t_Field_ASV_alpha<-t(Field_ASV_alpha)
Field_ASV_alpha<-otu_table(t_Field_ASV_alpha, taxa_are_rows=TRUE)


Field_phyloseq_alpha<-phyloseq(otu_table(Field_ASV_alpha),sample_data(Field_metadata))
Field_alpha_index<-estimate_richness(Field_phyloseq_alpha, measures=c("Observed","Shannon"))

Field_alpha_index<-rownames_to_column(Field_alpha_index, var="newID")

Field_metadata<-rownames_to_column(Field_metadata, var="newID")
Field_metadata_alpha<-merge(Field_metadata, Field_alpha_index, by="newID")

Field_metadata_alpha$Sex <-as.factor(Field_metadata_alpha$Sex)
Field_metadata_alpha$Site <-as.factor(Field_metadata_alpha$Site)
summary(Field_metadata_alpha)


# Beta diversity

Sor.bray.pcoa<-function(OTUS,Dim=2,Color=1,binary,pch=16,Title="PCoA"){
  Data.df<-vegdist(OTUS,method="bray", binary)
  Data.df.PCoA<-cmdscale(Data.df, k = Dim, eig = FALSE)
  Data.df.PCoA.eig<-cmdscale(Data.df, k = Dim, eig = TRUE)
  eig.Data.df.PCoA<-Data.df.PCoA.eig$eig
  eig.Data.df.PCoA.sum<-sum(eig.Data.df.PCoA)
  a<-(eig.Data.df.PCoA/eig.Data.df.PCoA.sum)*100
  xlab<-paste("PC1","(",round(a[1],2),"%",")",sep="")
  ylab<-paste("PC2","(",round(a[2],2),"%",")",sep="")
  if(binary==TRUE){
    main<-"Sorensen PCoA"
  }else(main<-"Bray-Curtis PCoA")
  plot(Data.df.PCoA, col=Color,
       main=Title,xlab=xlab,ylab=ylab,pch=c(pch))
  return(Data.df.PCoA)
}

PERMANOVA<-function(OTUS,Group,binary,iters=9999){
  Data.Dist<-vegdist(OTUS,method="bray", binary=binary)
  adonis2(Data.Dist~Group,permutations=iters)
}

PERMANOVA_pairwise<-function(OTUS,Group,binary,iters=9999){
  Data.Dist<-vegdist(OTUS,method="bray", binary=binary)
  pairwise.adonis(Data.Dist,Group)
}



############################################
## Field Alpha and beta diversity statistics  
############################################

### Alpha diversity
field_sex_mass_obs <- lm(Observed ~  Site*Sex + Site*mass_g +mass_g*Sex , data = Field_metadata_alpha)
summary(field_sex_mass_obs)
car::Anova(field_sex_mass_obs,type = 2)
 

field_sex_mass_shan <- lm(Shannon ~ Site*Sex + Site*mass_g +mass_g*Sex, data = Field_metadata_alpha)
summary(field_sex_mass_shan)
car::Anova(field_sex_mass_shan,type = 2)

#remove sex=NA water samples, n=11 
sum(is.na(Field_metadata_alpha$Sex))
#drop those 11 water samples, n=86-11=75 gut samples
Field_metadata_alpha_clean <- Field_metadata_alpha %>%
  drop_na(Sex)


#Beta diversity
Field_metadata_alpha_clean <- Field_metadata_alpha %>%
  drop_na(Sex)
Field_ASV<-read.csv("Field_ASV_table.csv",header=T)

merge<-merge(Field_metadata_alpha_clean,Field_ASV, by = "newID")
Field_metadata_alpha_clean<-merge[,c(1:75)]
Field_ASV_clean<-merge[,-c(2:75)]


###Sorensen
Data.Dist_Sor<-vegdist(Field_ASV_clean[,-1],method="bray", binary=TRUE)

#Model 1
adonis2(Data.Dist_Sor~ Site+Sex + mass_g, data=Field_metadata_alpha_clean,permutations=9999,by = "margin")

##Model 2
adonis2(Data.Dist_Sor~ Site:Sex + mass_g:Site + mass_g:Sex, data=Field_metadata_alpha_clean,permutations=9999,by = "margin")

 

###Bray-Curtis
Data.Dist_BC<-vegdist(Field_ASV_clean[,-1],method="bray", binary=FALSE)
 
#Model 1
adonis2(Data.Dist_BC~ Site+Sex + mass_g, data=Field_metadata_alpha_clean,permutations=9999,by = "margin")

##Model 2
adonis2(Data.Dist_BC~Site:Sex ++ mass_g:Site + mass_g:Sex, data=Field_metadata_alpha_clean,permutations=9999,by = "margin")



##################################################################################################################################################################################  
############ Supplementary Table 4. Pairwise comparisons of gut microbiota alpha and beta diversity among field sites after adjustment for sex and body mass.  #################### 
##################################################################################################################################################################################

### Alpha diversity pairwise comparisons
lm_obs <- lm(Observed ~  Sex + mass_g +Site , data = Field_metadata_alpha)
pairs(emmeans(lm_obs, ~ Site), adjust = "BH")


lm_shan <- lm(Shannon ~  Sex + mass_g +Site , data = Field_metadata_alpha)
pairs(emmeans(lm_shan, ~ Site), adjust = "BH")


#remove sex=NA water samples, n=11 
sum(is.na(Field_metadata_alpha$Sex))
#drop those 11 water samples, n=86-11=75 gut samples
Field_metadata_alpha_clean <- Field_metadata_alpha %>%
  drop_na(Sex)


#Beta diversity
Field_metadata_alpha_clean <- Field_metadata_alpha %>%
  drop_na(Sex)
Field_ASV<-read.csv("Field_ASV_table.csv",header=T)

merge<-merge(Field_metadata_alpha_clean,Field_ASV, by = "newID")
Field_metadata_alpha_clean<-merge[,c(1:75)]
Field_ASV_clean<-merge[,-c(2:75)]


###Sorensen
Data.Dist_Sor<-vegdist(Field_ASV_clean[,-1],method="bray", binary=TRUE)

set.seed(123)
sites <- levels(Field_metadata_alpha_clean$Site)
site_pairs <- combn(sites, 2, simplify = FALSE)

results_sor <- lapply(site_pairs, function(pair) {
  # subset metadata
  dat_pair <- Field_metadata_alpha_clean %>%
    filter(Site %in% pair)
  # subset distance matrix to the same samples
  sor_pair <- as.dist(
    as.matrix(Data.Dist_Sor)[rownames(dat_pair), rownames(dat_pair)])
  # pairwise PERMANOVA
  mod <- adonis2(
    sor_pair ~ Site + Sex + mass_g,
    data = dat_pair,
    permutations = 9999,
    by = "margin")
  data.frame(
    Comparison = paste(pair, collapse = " - "),
    R2 = mod["Site", "R2"],
    F = mod["Site", "F"],
    p = mod["Site", "Pr(>F)"]
  )
})

results_sor <- bind_rows(results_sor)

results_sor$p_adj <- p.adjust(results_sor$p, method = "BH")

results_sor

##Double check the code
set.seed(123)
pair_sites <- c("BP", "BR")

dat_pair <- Field_metadata_alpha_clean %>%
  filter(Site %in% pair_sites)

Data.Dist_Sor<-vegdist(Field_ASV_clean[,-1],method="bray", binary=TRUE)

dist_pair <- as.dist(
  as.matrix(Data.Dist_Sor)[rownames(dat_pair), rownames(dat_pair)])

adonis2(
  dist_pair ~ Site + Sex + mass_g,
  data = dat_pair,
  permutations = 9999,
  by = "margin")




###Bray-Curtis
Data.Dist_BC<-vegdist(Field_ASV_clean[,-1],method="bray", binary=FALSE)


set.seed(123)
sites <- levels(Field_metadata_alpha_clean$Site)
site_pairs <- combn(sites, 2, simplify = FALSE)

results_bc <- lapply(site_pairs, function(pair) {
  # subset metadata
  dat_pair <- Field_metadata_alpha_clean %>%
    filter(Site %in% pair)
  # subset distance matrix to the same samples
  sor_pair <- as.dist(
    as.matrix(Data.Dist_BC)[rownames(dat_pair), rownames(dat_pair)])
  # pairwise PERMANOVA
  mod <- adonis2(
    sor_pair ~ Site + Sex + mass_g,
    data = dat_pair,
    permutations = 9999,
    by = "margin")
  data.frame(
    Comparison = paste(pair, collapse = " - "),
    R2 = mod["Site", "R2"],
    F = mod["Site", "F"],
    p = mod["Site", "Pr(>F)"]
  )
})

results_bc<- bind_rows(results_bc)

results_bc$p_adj <- p.adjust(results_bc$p, method = "BH")

results_bc



##Double check the code
set.seed(123)
pair_sites <- c("BP", "BR")

dat_pair <- Field_metadata_alpha_clean %>%
  filter(Site %in% pair_sites)

Data.Dist_BC<-vegdist(Field_ASV_clean[,-1],method="bray", binary=FALSE)

dist_pair <- as.dist(
  as.matrix(Data.Dist_BC)[rownames(dat_pair), rownames(dat_pair)])

adonis2(
  dist_pair ~ Site + Sex + mass_g,
  data = dat_pair,
  permutations = 9999,
  by = "margin")





########################################################################################################## 
############ Supp figure 2. Fish gut and water microbiota alpha and beta diversity by sites (Field data)   
########################################################################################################## 

#run line 800-893

means_se_Site_Observed <- Field_metadata_alpha_clean%>%
  group_by(Site) %>%
  summarise(mean_val = mean(Observed, na.rm = TRUE),
            se_val = std.error(Observed))

means_se_Site_shan <- Field_metadata_alpha_clean%>%
  group_by(Site) %>%
  summarise(mean_val = mean(Shannon, na.rm = TRUE),
            se_val = std.error(Shannon))

#Visualization
#Observed richness
set.seed(123)
stripchart(Field_metadata_alpha_clean$Observed~Field_metadata_alpha_clean$Site, , data = Field_metadata_alpha_clean,
           method = "jitter", pch = 16, col = rgb(0.6, 0.6, 0.6, 0.6) ,
           vertical = TRUE, jitter = 0.15,cex.lab=2,cex = 2,cex.axis=1.6,
           xlim = c(0.6, 4.4), ylim = c(0, 300),
           xaxt = "n", ylab = "Observed richness")

axis(1, at = 1:4, labels =levels(Field_metadata_alpha_clean$Site), cex.axis = 1.6)
title(main = "A", cex.main=2,line=0.6,adj = 0)
points(1:4, means_se_Site_Observed$mean_val, pch = 16, col = "black", cex = 1.8)
arrows(1:4, means_se_Site_Observed$mean_val - means_se_Site_Observed$se_val,
       1:4, means_se_Site_Observed$mean_val + means_se_Site_Observed$se_val,
       angle = 90, code = 2, length = 0, col = "black", lwd = 1.5) 


#Shannon
set.seed(123)
stripchart(Field_metadata_alpha_clean$Shannon~Field_metadata_alpha_clean$Site, data = Field_metadata_alpha_clean,
           method = "jitter", pch = 16, col = rgb(0.6, 0.6, 0.6, 0.6) ,
           vertical = TRUE, jitter = 0.15,cex.lab=2,cex = 2,cex.axis=1.6,
           xlim = c(0.6, 4.4), ylim = c(0, 5),
           xaxt = "n", ylab = "Shannon index")

axis(1, at = 1:4, labels =levels(Field_metadata_alpha_clean$Site), cex.axis = 1.6)
title(main = "B", cex.main=2,line=0.6,adj = 0)
points(1:4, means_se_Site_shan$mean_val, pch = 16, col = "black", cex = 1.8)
arrows(1:4, means_se_Site_shan$mean_val - means_se_Site_shan$se_val,
       1:4, means_se_Site_shan$mean_val + means_se_Site_shan$se_val,
       angle = 90, code = 2, length = 0, col = "black", lwd = 1.5) 





##beta diversity
#sorensen 
Sor<-Sor.bray.pcoa(Field_ASV_clean[,-1],Dim=2,Color=Field_metadata_alpha_clean$Site,binary=TRUE)

Color.field<-ifelse(grepl("BP", Field_metadata_alpha_clean$Site),"#8CD0C3", 
                    ifelse(grepl("BR",Field_metadata_alpha_clean$Site),"#b3d468",
                           ifelse(grepl("ST", Field_metadata_alpha_clean$Site),"#F18072","#0072B2")))

plot(Sor,col=1, pch=21,xlim=c(-.5,.4),ylim=c(-.27,.3),xlab="PC1 (28.17%)",ylab="PC2 (5.49%)",bg=Color.field, cex=2, cex.lab =2,cex.axis=1.3)
ordiellipse(Sor,Field_metadata_alpha_clean$Site,col=c("#8CD0C3","#b3d468","#F18072", "#0072B2"),lwd=3)
legend(-0.52,0.3,c("BP","BR","ST","WH"), pch=21,col=1,pt.bg=c("#8CD0C3","#b3d468","#F18072", "#0072B2"),cex=0.8)
title(main = "C", cex.main=1.6,line=0.6)


#BC
Bray<-Sor.bray.pcoa(Field_ASV_clean[,-1],Dim=2,Color=Field_metadata_alpha_clean$Site,binary=FALSE)

Color.field<-ifelse(grepl("BP", Field_metadata_alpha_clean$Site),"#8CD0C3", 
                    ifelse(grepl("BR",Field_metadata_alpha_clean$Site),"#b3d468",
                           ifelse(grepl("ST", Field_metadata_alpha_clean$Site),"#F18072","#0072B2")))

plot(Bray,col=1, pch=21,xlim=c(-.5,.45),ylim=c(-.45,.5),xlab="PC1 (25.67%)",ylab="PC2 (15.48)",bg=Color.field, cex=2, cex.lab =2,cex.axis=1.3)
ordiellipse(Sor,Field_metadata_alpha_clean$Site,col=c("#8CD0C3","#b3d468","#F18072", "#0072B2"),lwd=3)
legend(-0.52,0.5,c("BP","BR","ST","WH"), pch=21,col=1,pt.bg=c("#8CD0C3","#b3d468","#F18072", "#0072B2"),cex=0.8)
title(main = "D", cex.main=1.6,line=0.6)





########################################################################################################################### 
############ Water microbiota alpha and beta diversity analysis  ################################## 
########################################################################################################################### 

########################
### Water samples ######
########################
Field_ASV<-read.csv("Field_ASV_table.csv",header=T)
Field_metadata_water<-filter(Field_metadata, SampleType =="Water")
merge<-merge(Field_metadata_water, Field_ASV, by = "newID")
Field_ASV_water<-merge[,-c(2:73)]
Field_metadata_water<-merge[,c(1:73)]


## Alpha diversity
## Observed Richness and Shannon
Field_metadata_water<-column_to_rownames(Field_metadata_water, var="newID")
Field_ASV_alpha_water<-column_to_rownames(Field_ASV_water, var="newID")
t_Field_ASV_alpha_water<-t(Field_ASV_alpha_water)
Field_ASV_alpha_water<-otu_table(t_Field_ASV_alpha_water, taxa_are_rows=TRUE)


Field_phyloseq_alpha_water<-phyloseq(otu_table(Field_ASV_alpha_water),sample_data(Field_metadata_water))
Field_alpha_index_water<-estimate_richness(Field_phyloseq_alpha_water, measures=c("Observed","Shannon"))

Field_alpha_index_water<-rownames_to_column(Field_alpha_index_water, var="newID")

Field_metadata_water<-rownames_to_column(Field_metadata_water, var="newID")
Field_metadata_alpha_water<-merge(Field_metadata_water, Field_alpha_index_water, by="newID")

##Alpha Diversity
means_se_Site_Observed_water <- Field_metadata_alpha_water%>%
  group_by(Site) %>%
  summarise(mean_val = mean(Observed, na.rm = TRUE),
            se_val = std.error(Observed))

means_se_Site_shan_water <- Field_metadata_alpha_water%>%
  group_by(Site) %>%
  summarise(mean_val = mean(Shannon, na.rm = TRUE),
            se_val = std.error(Shannon))

#Visualization
#Observed richness
set.seed(123)
Field_metadata_alpha_water$Site<-as.factor(Field_metadata_alpha_water$Site
)
stripchart(Field_metadata_alpha_water$Observed~Field_metadata_alpha_water$Site, , data = Field_metadata_alpha_water,
           method = "jitter", pch = 16, col = rgb(0.6, 0.6, 0.6, 0.6) ,
           vertical = TRUE, jitter = 0.15,cex.lab=2,cex = 2,cex.axis=1.6,
           xlim = c(0.6, 4.4), ylim = c(0, 250),
           xaxt = "n", ylab = "Observed richness")

axis(1, at = 1:4, labels =levels(Field_metadata_alpha_water$Site), cex.axis = 1.6)
title(main = "A", cex.main=2,line=0.6,adj = 0)
points(1:4, means_se_Site_Observed_water$mean_val, pch = 16, col = "black", cex = 1.8)
arrows(1:4, means_se_Site_Observed_water$mean_val - means_se_Site_Observed_water$se_val,
       1:4, means_se_Site_Observed_water$mean_val + means_se_Site_Observed_water$se_val,
       angle = 90, code = 2, length = 0, col = "black", lwd = 1.5) 


#Shannon
set.seed(123)
stripchart(Field_metadata_alpha_water$Shannon~Field_metadata_alpha_water$Site, data = Field_metadata_alpha_water,
           method = "jitter", pch = 16, col = rgb(0.6, 0.6, 0.6, 0.6) ,
           vertical = TRUE, jitter = 0.15,cex.lab=2,cex = 2,cex.axis=1.6,
           xlim = c(0.6, 4.4), ylim = c(2.5, 4.5),
           xaxt = "n", ylab = "Shannon index")

axis(1, at = 1:4, labels =levels(Field_metadata_alpha_water$Site), cex.axis = 1.6)
title(main = "B", cex.main=2,line=0.6,adj = 0)
points(1:4, means_se_Site_shan_water$mean_val, pch = 16, col = "black", cex = 1.8)
arrows(1:4, means_se_Site_shan_water$mean_val - means_se_Site_shan_water$se_val,
       1:4, means_se_Site_shan_water$mean_val + means_se_Site_shan_water$se_val,
       angle = 90, code = 2, length = 0, col = "black", lwd = 1.5) 





##beta diversity
#sorensen 
Sor_water<-Sor.bray.pcoa(Field_ASV_water[,-1],Dim=2,Color=Field_metadata_alpha_water$Site,binary=TRUE)

Color.water<-ifelse(grepl("BP", Field_metadata_alpha_water$Site),"#8CD0C3", 
                    ifelse(grepl("BR",Field_metadata_alpha_water$Site),"#b3d468",
                           ifelse(grepl("ST", Field_metadata_alpha_water$Site),"#F18072","#0072B2")))

plot(Sor_water,col=1, pch=21,xlim=c(-.5,.5),ylim=c(-.3,.3),xlab="PC1 (47.72%)",ylab="PC2 (12.71%)",bg=Color.water, cex=2, cex.lab =2,cex.axis=1.3)
ordiellipse(Sor_water,Field_metadata_alpha_water$Site,col=c("#8CD0C3","#b3d468","#F18072", "#0072B2"),lwd=3)
legend(-0.49,0.3,c("BP","BR","ST","WH"), pch=21,col=1,pt.bg=c("#8CD0C3","#b3d468","#F18072", "#0072B2"),cex=0.8)
title(main = "C", cex.main=1.6,line=0.6)


#BC
Bray_water<-Sor.bray.pcoa(Field_ASV_water[,-1],Dim=2,Color=Field_metadata_alpha_water$Site,binary=FALSE)

Color.water<-ifelse(grepl("BP", Field_metadata_alpha_water$Site),"#8CD0C3", 
                    ifelse(grepl("BR",Field_metadata_alpha_water$Site),"#b3d468",
                           ifelse(grepl("ST", Field_metadata_alpha_water$Site),"#F18072","#0072B2")))

plot(Bray_water,col=1, pch=21,xlim=c(-.55,.5),ylim=c(-.45,.5),xlab="PC1 (68.06%)",ylab="PC2 (13.14)",bg=Color.water, cex=2, cex.lab =2,cex.axis=1.3)
ordiellipse(Bray_water,Field_metadata_alpha_water$Site,col=c("#8CD0C3","#b3d468","#F18072", "#0072B2"),lwd=3)
legend(-0.54,0.5,c("BP","BR","ST","WH"), pch=21,col=1,pt.bg=c("#8CD0C3","#b3d468","#F18072", "#0072B2"),cex=0.8)
title(main = "D", cex.main=1.6,line=0.6)



####### Statistics for water samples across sites

Field_ASV<-read.csv("Field_ASV_table.csv",header=T)
Field_metadata_water<-filter(Field_metadata, SampleType =="Water")
merge<-merge(Field_metadata_water, Field_ASV, by = "newID")
Field_ASV_water<-merge[,-c(2:73)]
Field_metadata_water<-merge[,c(1:73)]


## Alpha diversity
## Observed Richness and Shannon
Field_metadata_water<-column_to_rownames(Field_metadata_water, var="newID")
Field_ASV_alpha_water<-column_to_rownames(Field_ASV_water, var="newID")
t_Field_ASV_alpha_water<-t(Field_ASV_alpha_water)
Field_ASV_alpha_water<-otu_table(t_Field_ASV_alpha_water, taxa_are_rows=TRUE)


Field_phyloseq_alpha_water<-phyloseq(otu_table(Field_ASV_alpha_water),sample_data(Field_metadata_water))
Field_alpha_index_water<-estimate_richness(Field_phyloseq_alpha_water, measures=c("Observed","Shannon"))

Field_alpha_index_water<-rownames_to_column(Field_alpha_index_water, var="newID")

Field_metadata_water<-rownames_to_column(Field_metadata_water, var="newID")
Field_metadata_alpha_water<-merge(Field_metadata_water, Field_alpha_index_water, by="newID")

##Alpha Diversity
field_water_obs <- lm(Observed ~  Site, data = Field_metadata_alpha_water)
summary(field_water_obs)
car::Anova(field_water_obs,type = 2)

field_water_shan <- lm(Shannon ~ Site, data = Field_metadata_alpha_water)
summary(field_water_shan)
car::Anova(field_water_shan,type = 2)


##Beta diversity
###Sorensen
Data.Dist_Sor_water<-vegdist(Field_ASV_water[,-1],method="bray", binary=TRUE)
adonis2(Data.Dist_Sor_water~ Site, data=Field_metadata_alpha_water,permutations=9999,by = "margin")

###BC
Data.Dist_BC_water<-vegdist(Field_ASV_water[,-1],method="bray", binary=FALSE)
adonis2(Data.Dist_BC_water~ Site, data=Field_metadata_alpha_water,permutations=9999,by = "margin")






##Combine gut and water microbiote by sites 


png( "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/Figures/Site_gut_water_microbiota.png",,res=300, height=10, width=19, units="in")
par(mfrow = c(2,4),oma = c(2.6,1.5,0.5,0.5) + 0.1,mar = c(4.3,4.4,2,1) + 0.1,lwd = 1)

set.seed(123)
stripchart(Field_metadata_alpha_clean$Observed~Field_metadata_alpha_clean$Site, , data = Field_metadata_alpha_clean,
           method = "jitter", pch = 16, col = rgb(0.6, 0.6, 0.6, 0.6) ,
           vertical = TRUE, jitter = 0.15,cex.lab=2,cex = 4,cex.axis=2,
           xlim = c(0.6, 4.4), ylim = c(0, 250),
           xaxt = "n", ylab = "Observed richness")

axis(1, at = 1:4, labels =levels(Field_metadata_alpha_clean$Site), cex.axis = 1.6)
title(main = "A", cex.main=2.5,line=0.6,adj = 0)
points(1:4, means_se_Site_Observed$mean_val, pch = 16, col = "black", cex = 4)
arrows(1:4, means_se_Site_Observed$mean_val - means_se_Site_Observed$se_val,
       1:4, means_se_Site_Observed$mean_val + means_se_Site_Observed$se_val,
       angle = 90, code = 2, length = 0, col = "black", lwd = 1.5) 

stripchart(Field_metadata_alpha_clean$Shannon~Field_metadata_alpha_clean$Site, data = Field_metadata_alpha_clean,
           method = "jitter", pch = 16, col = rgb(0.6, 0.6, 0.6, 0.6) ,
           vertical = TRUE, jitter = 0.15,cex.lab=2,cex = 4,cex.axis=2,
           xlim = c(0.6, 4.4), ylim = c(0, 5),
           xaxt = "n", ylab = "Shannon index")

axis(1, at = 1:4, labels =levels(Field_metadata_alpha_clean$Site), cex.axis = 1.6)
title(main = "B", cex.main=2.5,line=0.6,adj = 0)
points(1:4, means_se_Site_shan$mean_val, pch = 16, col = "black", cex = 4)
arrows(1:4, means_se_Site_shan$mean_val - means_se_Site_shan$se_val,
       1:4, means_se_Site_shan$mean_val + means_se_Site_shan$se_val,
       angle = 90, code = 2, length = 0, col = "black", lwd = 1.5) 


plot(Sor,col=1, pch=21,xlim=c(-.5,.4),ylim=c(-.27,.3),xlab="PC1 (28.17%)",ylab="PC2 (5.49%)",bg=Color.field, cex.lab=2,cex = 4,cex.axis=2)
ordiellipse(Sor,Field_metadata_alpha_clean$Site,col=c("#8CD0C3","#b3d468","#F18072", "#0072B2"),lwd=3)
legend(-0.49,0.3,c("BP","BR","ST","WH"), pch=21,col=1,pt.bg=c("#8CD0C3","#b3d468","#F18072", "#0072B2"),cex=1.2)
title(main = "C", cex.main=2.5,line=0.6,adj = 0)
#text(Sor,label=Field_metadata_alpha_clean$Site)

plot(Bray,col=1, pch=21,xlim=c(-.5,.45),ylim=c(-.45,.5),xlab="PC1 (25.67%)",ylab="PC2 (15.48)",bg=Color.field, cex.lab=2,cex = 4,cex.axis=2)
ordiellipse(Bray,Field_metadata_alpha_clean$Site,col=c("#8CD0C3","#b3d468","#F18072", "#0072B2"),lwd=3)
legend(-0.49,0.5,c("BP","BR","ST","WH"), pch=21,col=1,pt.bg=c("#8CD0C3","#b3d468","#F18072", "#0072B2"),cex=1.2)
title(main = "D", cex.main=2.5,line=0.6,adj = 0)
#text(Bray,label=Field_metadata_alpha_clean$Site)


Field_metadata_alpha_water$Site<-as.factor(Field_metadata_alpha_water$Site)
stripchart(Field_metadata_alpha_water$Observed~Field_metadata_alpha_water$Site, , data = Field_metadata_alpha_water,
           method = "jitter", pch = 16, col = rgb(0.6, 0.6, 0.6, 0.6) ,
           vertical = TRUE, jitter = 0.15,cex.lab=2,cex = 4,cex.axis=2,
           xlim = c(0.6, 4.4), ylim = c(0, 250),
           xaxt = "n", ylab = "Observed richness")

axis(1, at = 1:4, labels =levels(Field_metadata_alpha_water$Site), cex.axis = 1.6)
title(main = "E", cex.main=2.5,line=0.6,adj = 0)
points(1:4, means_se_Site_Observed_water$mean_val, pch = 16, col = "black", cex = 4)
arrows(1:4, means_se_Site_Observed_water$mean_val - means_se_Site_Observed_water$se_val,
       1:4, means_se_Site_Observed_water$mean_val + means_se_Site_Observed_water$se_val,
       angle = 90, code = 2, length = 0, col = "black", lwd = 1.5) 


#Shannon
set.seed(123)
stripchart(Field_metadata_alpha_water$Shannon~Field_metadata_alpha_water$Site, data = Field_metadata_alpha_water,
           method = "jitter", pch = 16, col = rgb(0.6, 0.6, 0.6, 0.6) ,
           vertical = TRUE, jitter = 0.15,cex.lab=2,cex = 4,cex.axis=2,
           xlim = c(0.6, 4.4), ylim = c(2.5, 4.5),
           xaxt = "n", ylab = "Shannon index")

axis(1, at = 1:4, labels =levels(Field_metadata_alpha_water$Site), cex.axis = 1.6)
title(main = "F", cex.main=2.5,line=0.6,adj = 0)
points(1:4, means_se_Site_shan_water$mean_val, pch = 16, col = "black", cex = 4)
arrows(1:4, means_se_Site_shan_water$mean_val - means_se_Site_shan_water$se_val,
       1:4, means_se_Site_shan_water$mean_val + means_se_Site_shan_water$se_val,
       angle = 90, code = 2, length = 0, col = "black", lwd = 1.5) 

plot(Sor_water,col=1, pch=21,xlim=c(-.5,.55),ylim=c(-.3,.3),xlab="PC1 (47.72%)",ylab="PC2 (12.71%)",bg=Color.water, cex.lab=2,cex = 4,cex.axis=2)
ordiellipse(Sor_water,Field_metadata_alpha_water$Site,col=c("#8CD0C3","#b3d468","#F18072", "#0072B2"),lwd=3)
legend(-0.49,0.3,c("BP","BR","ST","WH"), pch=21,col=1,pt.bg=c("#8CD0C3","#b3d468","#F18072", "#0072B2"),cex=1.2)
title(main = "G", cex.main=2.5,line=0.6,adj = 0)

plot(Bray_water,col=1, pch=21,xlim=c(-.55,.5),ylim=c(-.45,.5),xlab="PC1 (68.06%)",ylab="PC2 (13.14)",bg=Color.water, cex.lab=2,cex = 4,cex.axis=2)
ordiellipse(Bray_water,Field_metadata_alpha_water$Site,col=c("#8CD0C3","#b3d468","#F18072", "#0072B2"),lwd=3)
legend(-0.54,0.5,c("BP","BR","ST","WH"), pch=21,col=1,pt.bg=c("#8CD0C3","#b3d468","#F18072", "#0072B2"),cex=1.2)
title(main = "H", cex.main=2.5,line=0.6,adj = 0)



dev.off()




#############################################################################################################################
############  Supplementary Figure 3. Sex and Mass effects on gut microbiota for both field and lab samples   ############### 
#############################################################################################################################

###################################################################################### 
#################### sex/mass and gut microbiota in Field samples ####################

############################### 
## Sex plots - Field samples ##

means_se_sex_Observed <- Field_metadata_alpha_clean%>%
  group_by(Sex) %>%
  summarise(mean_val = mean(Observed, na.rm = TRUE),
            se_val = std.error(Observed))

means_se_sex_shan <- Field_metadata_alpha_clean%>%
  group_by(Sex) %>%
  summarise(mean_val = mean(Shannon, na.rm = TRUE),
            se_val = std.error(Shannon))

#Observed
sex_obs<-ggplot(Field_metadata_alpha_clean,aes(x = Sex, y = Observed)) +
  geom_jitter(width = 0.15,size = 5,alpha = 0.6,color = "grey") +
  geom_point(data = means_se_sex_Observed,aes(x = Sex, y = mean_val),inherit.aes = FALSE,size = 7,color = "black") +
  geom_errorbar(data = means_se_sex_Observed,aes(x = Sex,ymin = mean_val - se_val,ymax = mean_val + se_val),
    inherit.aes = FALSE,width = 0,linewidth = 1) +
  labs(x = NULL,y = "Observed richness",title = "A") +
  scale_x_discrete(labels = c("F" = "Female", "M" = "Male"))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",fill = NA,linewidth = 1),
    plot.title = element_text(hjust = 0,size = 20,face = "bold"),
    axis.text = element_text(size = 18, colour = "black"),
    axis.title = element_text(size = 18))

sex_obs



#shan
sex_shan<-ggplot(Field_metadata_alpha_clean,aes(x = Sex, y = Shannon)) +
  geom_jitter(width = 0.15,size = 5,alpha = 0.6,color = "grey") +
  geom_point(data = means_se_sex_shan,aes(x = Sex, y = mean_val),inherit.aes = FALSE,size = 7,color = "black") +
  geom_errorbar(data = means_se_sex_shan,aes(x = Sex,ymin = mean_val - se_val,ymax = mean_val + se_val),
                inherit.aes = FALSE,width = 0,linewidth = 1) +
  labs(x = NULL,y = "Shannon diversity",title = "B") +
  scale_x_discrete(labels = c("F" = "Female", "M" = "Male"))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",fill = NA,linewidth = 1),
    plot.title = element_text(hjust = 0,size = 20,face = "bold"),
    axis.text = element_text(size = 18, colour = "black"),
    axis.title = element_text(size = 18))

sex_shan




###Beta diversity

#Sorensen 
Sor_sex<-Sor.bray.pcoa(Field_ASV_clean[,-1],Dim=2,Color=Field_metadata_alpha_clean$Sex,binary=TRUE)

Data.df<-vegdist(Field_ASV_clean[,-1],method="bray", binary=TRUE)
Data.df.PCoA<-cmdscale(Data.df, k = 2, eig = FALSE)
PCoA_Sor<-as.data.frame(Data.df.PCoA)
PCoA_Sor<-cbind(Field_metadata_alpha_clean[,c(13,15)],PCoA_Sor)


PCoA_Sor$Sex <- factor(PCoA_Sor$Sex)   # shapes/colors by lake

base_cols <- c("#80b1d2","#f9b063")
base_cols <- darken(base_cols, amount = 0.15)
names(base_cols) <- levels(PCoA_Sor$Sex)

sex_sor <- ggplot(PCoA_Sor, aes(V1, V2)) +
  geom_point(aes(fill = Sex),shape = 21,size = 5,color = "black",alpha = 0.9) +
  stat_ellipse(aes(color = Sex),type = "norm", linewidth = 1.5,level = 0.95,show.legend = FALSE)+
  labs(x = "PC1 (28.17%)", y = "PC2 (5.49%)", title = "C")+ 
  scale_fill_manual(values = base_cols,labels = c("F" = "Female", "M" = "Male"),name = "") +
  scale_color_manual(values = base_cols) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",fill = NA,linewidth = 1),
    plot.title = element_text(hjust = 0,size = 20,face = "bold"),
    axis.text = element_text(size = 18, colour = "black"),
    axis.title = element_text(size = 18),
    legend.position = c(0.1, 0.94),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 12, colour = "black")) 
 
sex_sor



#BC
BC_sex<-Sor.bray.pcoa(Field_ASV_clean[,-1],Dim=2,Color=Field_metadata_alpha_clean$Sex,binary=FALSE)
  
Data.df<-vegdist(Field_ASV_clean[,-1],method="bray", binary=FALSE)
Data.df.PCoA<-cmdscale(Data.df, k = 2, eig = FALSE)
PCoA_BC<-as.data.frame(Data.df.PCoA)
PCoA_BC<-cbind(Field_metadata_alpha_clean[,c(13,15)],PCoA_BC)


PCoA_BC$Sex <- factor(PCoA_BC$Sex)   # shapes/colors by lake

base_cols <- c("#80b1d2","#f9b063")
base_cols <- darken(base_cols, amount = 0.15)
names(base_cols) <- levels(PCoA_BC$Sex)

 
sex_BC <- ggplot(PCoA_BC, aes(V1, V2)) +
  geom_point(aes(fill = Sex),shape = 21,size = 5,color = "black",alpha = 0.9) +
  stat_ellipse(aes(color = Sex),type = "norm", linewidth = 1.5,level = 0.95,show.legend = FALSE)+
  labs(x = "PC1 (25.67%)", y = "PC2 (15.48%)", title = "D")+ 
  scale_fill_manual(values = base_cols,labels = c("F" = "Female", "M" = "Male"),name = "") +
  scale_color_manual(values = base_cols) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",fill = NA,linewidth = 1),
    plot.title = element_text(hjust = 0,size = 20,face = "bold"),
    axis.text = element_text(size = 18, colour = "black"),
    axis.title = element_text(size = 18),
    legend.position = c(0.1, 0.94),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 12, colour = "black")) 

sex_BC



############################### 
## Mass plots - Field samples #

mass_obs<- ggplot(Field_metadata_alpha_clean,aes(x = mass_g, y = Observed)) +
  geom_point(size = 5,alpha = 0.6,color = "grey") +
  geom_smooth( method = "lm",se = FALSE,color = "black",linewidth = 1.5) +
  labs(x = "Body mass (g)",y = "Observed richness",title = "E") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",fill = NA, linewidth = 1),
    plot.title = element_text(hjust = 0,size = 20,face = "bold"),
    axis.text = element_text(size = 18,colour = "black"),
    axis.title = element_text(size = 18))

mass_obs



mass_shan<- ggplot(Field_metadata_alpha_clean,aes(x = mass_g, y = Shannon)) +
  geom_point(size = 5,alpha = 0.6,color = "grey") +
  geom_smooth( method = "lm",se = FALSE,color = "black",linewidth = 1.5) +
  labs(x = "Body mass (g)",y = "Shannon diversity",title = "F") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",fill = NA, linewidth = 1),
    plot.title = element_text(hjust = 0,size = 20,face = "bold"),
    axis.text = element_text(size = 18,colour = "black"),
    axis.title = element_text(size = 18))

mass_shan


 
#beta diversity

sor_mass <- ggplot(PCoA_Sor, aes(V1, V2)) +
  geom_point(aes(fill = mass_g),shape = 21,size = 5,color = "black",alpha = 0.9) +
  scale_fill_gradientn(
    name = "Body mass (g)",
    colours = c("white", "lightblue", "blue", "darkblue", "black")) +
  labs(x = "PC1 (28.17%)",y = "PC2 (5.49%)",title = "G") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",fill = NA,linewidth = 1),
    plot.title = element_text(hjust = 0,size = 20,face = "bold"),
    axis.text = element_text(size = 18,colour = "black"),
    axis.title = element_text(size = 18),
    legend.position = c(0.1, 0.2),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.title = element_text(size = 9,colour = "black"),
    legend.text = element_text(size = 9,colour = "black"))

sor_mass


 
BC_mass <- ggplot(PCoA_BC, aes(V1, V2)) +
  geom_point(aes(fill = mass_g),shape = 21,size = 5,color = "black",alpha = 0.9) +
  scale_fill_gradientn(
    name = "Body mass (g)",
    colours = c("white", "lightblue", "blue", "darkblue", "black")) +
  labs(x = "PC1 (25.67%)", y = "PC2 (15.48%)", title = "H")+ 
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",fill = NA,linewidth = 1),
    plot.title = element_text(hjust = 0,size = 20,face = "bold"),
    axis.text = element_text(size = 18,colour = "black"),
    axis.title = element_text(size = 18),
    legend.position = c(0.1, 0.2),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.title = element_text(size = 9,colour = "black"),
    legend.text = element_text(size = 9,colour = "black"))

BC_mass





###################################################################################### 
#################### sex/mass and gut microbiota in Lab samples ######################

############
#Lab data
############

Lab_ASV<-read.csv("Lab_ASV_table.csv",header=T)  #109 
Lab_ASV$sample_type<-as.factor(Lab_ASV$sample_type)
summary(Lab_ASV$sample_type) #82 gut samples, 27 water samples
#Lab_metadata_original<-read.csv("Lab_metadata_all_samples_original.csv",header=T)
#Waiting for margot to send me the lab water pfas data

Lab_metadata_guts<-read.csv("Lab_metadata_guts.csv",header=T)  #82 gut samples, 
merge<-merge(Lab_metadata_guts,Lab_ASV, by = "sampleid_single")
Lab_ASV<-merge[,c(1, 15:534)]
Lab_metadata_guts<-merge[,-c(15:534)]

all(Lab_metadata_guts$sampleid_single  == Lab_ASV$sampleid_single) #TRUE


# Alpha diversity
#Observed Richness and Shannon
Lab_metadata_guts_alpha<-column_to_rownames(Lab_metadata_guts, var="sampleid_single")

Lab_ASV_alpha<-column_to_rownames(Lab_ASV, var="sampleid_single")
t_Lab_ASV_alpha<-t(Lab_ASV_alpha)
Lab_ASV_alpha<<-otu_table(t_Lab_ASV_alpha, taxa_are_rows=TRUE)

Lab_phyloseq_alpha<-phyloseq(otu_table(Lab_ASV_alpha),sample_data(Lab_metadata_guts_alpha))
Lab_alpha_index<-estimate_richness(Lab_phyloseq_alpha, measures=c("Observed","Shannon"))

Lab_alpha_index<-rownames_to_column(Lab_alpha_index, var="sampleid_single")
Lab_alpha_index$sampleid_single <- gsub("X", "", Lab_alpha_index$sampleid_single)

Lab_metadata_guts_alpha<-merge(Lab_metadata_guts, Lab_alpha_index, by="sampleid_single")



############################### 
## Sex plots - Lab samples ##

means_se_sex_Observed_Lab <- Lab_metadata_guts_alpha%>%
  group_by(Sex) %>%
  summarise(mean_val = mean(Observed, na.rm = TRUE),
            se_val = std.error(Observed))

means_se_sex_shan_Lab <- Lab_metadata_guts_alpha%>%
  group_by(Sex) %>%
  summarise(mean_val = mean(Shannon, na.rm = TRUE),
            se_val = std.error(Shannon))

#Observed
sex_obs_lab<-ggplot(Lab_metadata_guts_alpha,aes(x = Sex, y = Observed)) +
  geom_jitter(width = 0.15,size = 5,alpha = 0.6,color = "grey") +
  geom_point(data = means_se_sex_Observed_Lab,aes(x = Sex, y = mean_val),inherit.aes = FALSE,size = 7,color = "black") +
  geom_errorbar(data = means_se_sex_Observed_Lab,aes(x = Sex,ymin = mean_val - se_val,ymax = mean_val + se_val),
                inherit.aes = FALSE,width = 0,linewidth = 1) +
  labs(x = NULL,y = "Observed richness",title = "I") +
  scale_x_discrete(labels = c("F" = "Female", "M" = "Male"))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",fill = NA,linewidth = 1),
    plot.title = element_text(hjust = 0,size = 20,face = "bold"),
    axis.text = element_text(size = 18, colour = "black"),
    axis.title = element_text(size = 18))

sex_obs_lab



#shan
sex_shan_lab<-ggplot(Lab_metadata_guts_alpha,aes(x = Sex, y = Shannon)) +
  geom_jitter(width = 0.15,size = 5,alpha = 0.6,color = "grey") +
  geom_point(data = means_se_sex_shan_Lab,aes(x = Sex, y = mean_val),inherit.aes = FALSE,size = 7,color = "black") +
  geom_errorbar(data = means_se_sex_shan_Lab,aes(x = Sex,ymin = mean_val - se_val,ymax = mean_val + se_val),
                inherit.aes = FALSE,width = 0,linewidth = 1) +
  labs(x = NULL,y = "Shannon diversity",title = "J") +
  scale_x_discrete(labels = c("F" = "Female", "M" = "Male"))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",fill = NA,linewidth = 1),
    plot.title = element_text(hjust = 0,size = 20,face = "bold"),
    axis.text = element_text(size = 18, colour = "black"),
    axis.title = element_text(size = 18))

sex_shan_lab




###Beta diversity
Lab_metadata_guts_alpha$Sex<-as.factor(Lab_metadata_guts_alpha$Sex)
#Sorensen 
Sor_sex<-Sor.bray.pcoa(Lab_ASV[,-1],Dim=2,Color=Lab_metadata_guts_alpha$Sex,binary=TRUE)

Data.df<-vegdist(Lab_ASV[,-1],method="bray", binary=TRUE)
Data.df.PCoA<-cmdscale(Data.df, k = 2, eig = FALSE)
PCoA_Sor_lab<-as.data.frame(Data.df.PCoA)
PCoA_Sor_lab<-cbind(Lab_metadata_guts_alpha[,c(6,7,8,9)],PCoA_Sor_lab)


PCoA_Sor_lab$Sex <- factor(PCoA_Sor_lab$Sex)   # shapes/colors by lake

base_cols <- c("#80b1d2","#f9b063")
base_cols <- darken(base_cols, amount = 0.15)
names(base_cols) <- levels(PCoA_Sor_lab$Sex)

 
sex_sor_lab <- ggplot(PCoA_Sor_lab, aes(V1, V2)) +
  geom_point(aes(fill = Sex),shape = 21,size = 5,color = "black",alpha = 0.9) +
  stat_ellipse(aes(color = Sex),type = "norm", linewidth = 1.5,level = 0.95,show.legend = FALSE)+
  labs(x = "PC1 (20.58%)", y = "PC2 (16.89%)", title = "K")+ 
  scale_fill_manual(values = base_cols,labels = c("F" = "Female", "M" = "Male"),name = "") +
  scale_color_manual(values = base_cols) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",fill = NA,linewidth = 1),
    plot.title = element_text(hjust = 0,size = 20,face = "bold"),
    axis.text = element_text(size = 18, colour = "black"),
    axis.title = element_text(size = 18),
    legend.position = c(0.1, 0.94),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 12, colour = "black"))

sex_sor_lab



#BC
BC_sex_lab<-Sor.bray.pcoa(Lab_ASV[,-1],Dim=2,Color=Lab_metadata_guts_alpha$Sex,binary=FALSE)

Data.df<-vegdist(Lab_ASV[,-1],method="bray", binary=FALSE)
Data.df.PCoA<-cmdscale(Data.df, k = 2, eig = FALSE)
PCoA_BC_lab<-as.data.frame(Data.df.PCoA)
PCoA_BC_lab<-cbind(Lab_metadata_guts_alpha[,c(6,7,8,9)],PCoA_BC_lab)


PCoA_BC_lab$Sex <- factor(PCoA_BC_lab$Sex)   # shapes/colors by lake

base_cols <- c("#80b1d2","#f9b063")
base_cols <- darken(base_cols, amount = 0.15)
names(base_cols) <- levels(PCoA_BC_lab$Sex)


sex_BC_lab <- ggplot(PCoA_BC_lab, aes(V1, V2)) +
  geom_point(aes(fill = Sex),shape = 21,size = 5,color = "black",alpha = 0.9) +
  stat_ellipse(aes(color = Sex),type = "norm", linewidth = 1.5,level = 0.95,show.legend = FALSE)+
  labs(x = "PC1 (47.07%)", y = "PC2 (15.38%)", title = "L")+ 
  scale_fill_manual(values = base_cols,labels = c("F" = "Female", "M" = "Male"),name = "") +
  scale_color_manual(values = base_cols) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",fill = NA,linewidth = 1),
    plot.title = element_text(hjust = 0,size = 20,face = "bold"),
    axis.text = element_text(size = 18, colour = "black"),
    axis.title = element_text(size = 18),
    legend.position = c(0.1, 0.94),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.text = element_text(size = 12, colour = "black"))
 

sex_BC_lab 
 
############################### 
## Mass plots - lab samples #

mass_obs_lab<- ggplot(Lab_metadata_guts_alpha,aes(x = Mass, y = Observed)) +
  geom_point(size = 5,alpha = 0.6,color = "grey") +
  geom_smooth( method = "lm",se = FALSE,color = "black",linewidth = 1.5) +
  labs(x = "Body mass (g)",y = "Observed richness",title = "M") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",fill = NA, linewidth = 1),
    plot.title = element_text(hjust = 0,size = 20,face = "bold"),
    axis.text = element_text(size = 18,colour = "black"),
    axis.title = element_text(size = 18))

mass_obs_lab

 
mass_shan_lab<-ggplot(Lab_metadata_guts_alpha,aes(x = Mass, y = Shannon)) +
  geom_point(size = 5,alpha = 0.6,color = "grey") +
  geom_smooth( method = "lm",se = FALSE,color = "black",linewidth = 1.5) +
  labs(x = "Body mass (g)",y = "Shannon diversity",title = "N") +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",fill = NA, linewidth = 1),
    plot.title = element_text(hjust = 0,size = 20,face = "bold"),
    axis.text = element_text(size = 18,colour = "black"),
    axis.title = element_text(size = 18))

mass_shan_lab



#beta diversity
sor_mass_lab <- ggplot(PCoA_Sor_lab, aes(V1, V2)) +
  geom_point(aes(fill =Mass),shape = 21,size = 5,color = "black",alpha = 0.9) +
  scale_fill_gradientn(
    name = "Body mass (g)",
    colours = c("white", "lightblue", "blue", "darkblue", "black")) +
  labs(x = "PC1 (20.58%)", y = "PC2 (16.89%)", title = "O")+ 
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",fill = NA,linewidth = 1),
    plot.title = element_text(hjust = 0,size = 20,face = "bold"),
    axis.text = element_text(size = 18,colour = "black"),
    axis.title = element_text(size = 18),
    legend.position = c(0.12, 0.80),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.title = element_text(size = 10,colour = "black"),
    legend.text = element_text(size = 10,colour = "black"))

sor_mass_lab



BC_mass_lab <- ggplot(PCoA_BC_lab, aes(V1, V2)) +
  geom_point(aes(fill = Mass),shape = 21,size = 5,color = "black",alpha = 0.9) +
  scale_fill_gradientn(
    name = "Body mass (g)",
    colours = c("white", "lightblue", "blue", "darkblue", "black")) +
  labs(x = "PC1 (47.07%)", y = "PC2 (15.38%)", title = "P")+ 
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black",fill = NA,linewidth = 1),
    plot.title = element_text(hjust = 0,size = 20,face = "bold"),
    axis.text = element_text(size = 18,colour = "black"),
    axis.title = element_text(size = 18),
    legend.position = c(0.12, 0.2),
    legend.background = element_blank(),
    legend.key = element_blank(),
    legend.title = element_text(size = 10,colour = "black"),
    legend.text = element_text(size = 10,colour = "black"))

BC_mass_lab


combined_plot <- wrap_plots(
  sex_obs,      mass_obs,      sex_obs_lab,      mass_obs_lab,
  sex_shan,     mass_shan,     sex_shan_lab,     mass_shan_lab,
  sex_sor,      sor_mass,      sex_sor_lab,      sor_mass_lab,
  sex_BC,       BC_mass,       sex_BC_lab,       BC_mass_lab,
  ncol = 4,
  byrow = TRUE
) &
  theme(
    axis.title.y = element_text(
      size = 18,
      margin = margin(r = 5)))
  

ggsave(
  "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/Figures/Sup_Fig2_sex_mass_field_lab_samples.svg",
  combined_plot,
  width = 28,
  height = 20,
  units = "in",
  device = svglite::svglite)


 

########################################################################################################################### 
############ Supplementary Figure 3 Stacked bar charts on gut and water samples   ######################################## 
########################################################################################################################### 

ASV_name<-t(Field_ASV_clean[,-1])
ASV_name <- as.data.frame(ASV_name)
ASV_name <- data.frame(Taxa=rownames(ASV_name))

 
grab_rank <- function(x, r) {
  pat <- paste0("(?<=", r, "__).*?(?=(?:\\.(?:d|p|c|o|f|g)__|$))")
  str_extract(x, pat)
}

ASV_name_new <- ASV_name %>%
  mutate(
    Domain    = grab_rank(Taxa, "d"),
    Phylum    = grab_rank(Taxa, "p"),
    Class     = grab_rank(Taxa, "c"),
    Order     = grab_rank(Taxa, "o"),
    Family    = grab_rank(Taxa, "f"),
    Genus_raw = grab_rank(Taxa, "g")
  ) %>%
  mutate(across(
    c(Domain, Phylum, Class, Order, Family, Genus_raw),
    ~ ifelse(
      str_detect(.x,
                 "(?i)^(uncultured|unclassified|unassigned|unknown.*|-|__)$|
         ^[dpcfg]__?uncultured$"
      ),
      NA, str_trim(.x)
    )
  )) %>%
  mutate(
    Genus = case_when(
      !is.na(Genus_raw) ~ Genus_raw,
      !is.na(Family)    ~ paste0("uncultured_f_", Family),
      !is.na(Order)     ~ paste0("uncultured_o_", Order),
      !is.na(Class)     ~ paste0("uncultured_c_", Class),
      !is.na(Phylum)    ~ paste0("uncultured_p_", Phylum),
      TRUE              ~ "uncultured_unassigned"
    )
  ) %>%
  select(-Genus_raw) %>%
  mutate(across(
    c(Domain, Phylum, Class, Order, Family, Genus),
    ~ .x %>%
      str_replace_all("\\.+_+\\.+_+", "_") %>%   
      str_replace_all("_{2,}", "_") %>%          
      str_remove_all("(^\\.|\\.$|^_|_$)") %>%     
      str_replace_all("\\.$", "") %>%            
      str_replace_all("_$", "")                   
  ))             


StackedBarPlot<-function(OTU,Group="Samples",TaxName,N=19){
  colnames(OTU)<-TaxName
  Rowsum<-as.matrix(rowSums(OTU))
  abun<-matrix(0,nrow=nrow(OTU),ncol=ncol(OTU))
  for (i in 1:nrow(OTU)){
    for (j in 1:ncol(OTU)){
      abun[i,j]=(OTU[i,j])/(Rowsum[i])*100
    }
  }
  colnames(abun)<-colnames(OTU)
  abun<-abun[,order(-colSums(abun))]
  taxa_list<-colnames(abun)[1:N]      
  N<-length(taxa_list)
  new_x<-data.frame(abun[,colnames(abun) %in% taxa_list],Others=rowSums(abun[,!colnames(abun) %in% taxa_list]))
  if (ncol(new_x)>(N+1)){
    Other<-rowSums(new_x[,c((N+1):ncol(new_x))])
    new_x<-new_x[,c(1:N)]
    new_x$Other<-Other
  }
  abun_groups<-cbind(Group,new_x)
  new_x <- abun_groups
  grouping_info<-new_x$Group
  new_x2<-new_x[,-1]
  tempname<-c(taxa_list,"Other")
  colnames(new_x2)<-tempname
  df<-NULL
  for (i in 1:dim(new_x2)[2]){
    tmp<-data.frame(row.names=NULL,Sample=rownames(new_x2),Taxa=rep(colnames(new_x2)[i],dim(new_x2)[1]),Value=new_x2[,i],Type=grouping_info)
    if(i==1){df<-tmp} else {df<-rbind(df,tmp)}
  }
  colours <- c("#F0A3FF", "#0075DC", "#993F00","#4C005C","#2BCE48","#FFCC99","#808080","#94FFB5","#8F7C00","#9DCC00","#C20088","#003380","#FFA405","#FFA8BB","#426600","#FF0010","#5EF1F2","#00998F","#740AFF","#990000","#FFFF00");
  p<-ggplot(df,aes(Sample,Value,fill=fct_reorder(Taxa,Value)))+geom_bar(stat="identity")+facet_grid(. ~ Type, drop=TRUE,scale="free",space="free_x")
  p<-p+scale_fill_manual(values=colours[1:(N+1)],name = "Taxa")
  p<-p+theme_bw(base_size = 28)+ylab("Relative Abundance %")+xlab("Sample ID")
  p<-p+ scale_y_continuous(expand = c(0,0))+theme(strip.background = element_rect(fill="gray85"))+theme(panel.spacing = unit(0, "lines"))
  p<-p+theme(axis.text.x=element_text(angle=90,hjust=1,vjust=0.5))+theme(axis.title.x=element_blank(),
                                                                         legend.title = element_text(size = 20),
                                                                         legend.text = element_text(size = 18),
                                                                         legend.spacing.y = unit(0.5, "cm"),
                                                                         legend.key.height = unit(0.8, "cm"),
                                                                         axis.text.x=element_blank(),axis.ticks.x=element_blank())
  return(p)
}


### Gut samples stacked bar chart
a<- StackedBarPlot(OTU=Field_ASV_clean[,-1],TaxName=ASV_name_new$Genus,Group = Field_metadata_alpha_clean$Site)

#rank the bacteria

OTU<-Field_ASV_clean[,-1]
TaxName=ASV_name_new$Genus

colnames(OTU)<-TaxName
Rowsum<-as.matrix(rowSums(OTU))
abun<-matrix(0,nrow=nrow(OTU),ncol=ncol(OTU))
for (i in 1:nrow(OTU)){
  for (j in 1:ncol(OTU)){
    abun[i,j]=(OTU[i,j])/(Rowsum[i])*100
  }
}
colnames(abun)<-colnames(OTU)
abun<-abun[,order(-colSums(abun))]
taxa_list<-colnames(abun)[1:15]      
N<-length(taxa_list)





### Water samples stacked bar chart
Field_metadata_water<-filter(Field_metadata, SampleType =="Water")
merge<-merge(Field_metadata_water, Field_ASV, by = "newID")
Field_ASV_water<-merge[,-c(2:73)]
Field_metadata_water<-merge[,c(1:73)]

#rank the bacteria

OTU<-Field_ASV_water[,-1]
TaxName=ASV_name_new$Genus

colnames(OTU)<-TaxName
Rowsum<-as.matrix(rowSums(OTU))
abun<-matrix(0,nrow=nrow(OTU),ncol=ncol(OTU))
for (i in 1:nrow(OTU)){
  for (j in 1:ncol(OTU)){
    abun[i,j]=(OTU[i,j])/(Rowsum[i])*100
  }
}
colnames(abun)<-colnames(OTU)
abun<-abun[,order(-colSums(abun))]
taxa_list<-colnames(abun)[1:15]      
N<-length(taxa_list)


b<- StackedBarPlot(OTU=Field_ASV_water[,-1],TaxName=ASV_name_new$Genus,Group = Field_metadata_water$Site)



a<- StackedBarPlot(OTU=Field_ASV_clean[,-1],TaxName=ASV_name_new$Genus,Group = Field_metadata_alpha_clean$Site)
b<- StackedBarPlot(OTU=Field_ASV_water[,-1],TaxName=ASV_name_new$Genus,Group = Field_metadata_water$Site)
p <- (a / b) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(
      size = 35,
      face = "bold"),
    plot.tag.position = c(0.01, 0.99))


ggsave(
  "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/Sup_Fig7_Stackedbarchart_field_gut_water.png",
  plot = p,
  width = 20,
  height = 15,
  dpi = 500)




########################################################################################################################### 
############ Supplementary Figure 7. Upset plots on gut and water samples   ######################################## 
########################################################################################################################### 


##########################
##Gut microbiota analysis##
########################
#Remove taxa absent from all selected samples
allzero <- colSums(Field_ASV_clean[,-1] != 0) == 0   #see if the taxa are absent (count=0) in all samples, label them as TRUE vs FALSE
sum(allzero)        #306,  how many rows flagged as all-zero
ASV_guts <- Field_ASV_clean[,!allzero]  #remove the absent taxa

ASV_guts<-column_to_rownames(ASV_guts, var="newID")

#Check sample name matching
all(Field_metadata_alpha_clean$newID == rownames(ASV_guts))   #TRUE

ASV_guts<-t(ASV_guts)
all(Field_metadata_alpha_clean$newID == colnames(ASV_guts))   #TRUE

#Replace sample column names with group names
colnames(ASV_guts) <- Field_metadata_alpha_clean$Site

#Average abundance per site
ASV_guts1 <- as.data.frame(t(apply(ASV_guts, 1, function(x) tapply(x, colnames(ASV_guts), mean))))

#Add taxa names as a column
ASV_guts1<-rownames_to_column(ASV_guts1, var = "taxa")

#Convert to presence/absence (1 vs NA)
ASV_guts1[,-1] <- lapply(ASV_guts1[,-1], function(x) ifelse(x > 0, 1, NA))


#Convert to a list of taxa per group, taxa present in each site
setlist_guts <- lapply(ASV_guts1[-1], function(i) unique(ASV_guts1$taxa[!is.na(i)]))


#Upset Plot
upset(fromList(setlist_guts),
      sets = c("WH", "ST", "BR", "BP"),
      keep.order = TRUE,
      sets.bar.color = c("#7fb2d3", "#8dd3c9", "#ffb55f","#fc7f71"),
      main.bar.color = "grey30",
      queries = list(
        list(query = intersects, params = list("BP"), color = "#fc7f71", active = TRUE),
        list(query = intersects, params = list("BR"), color = "#ffb55f", active = TRUE),
        list(query = intersects, params = list("ST"), color = "#8dd3c9", active = TRUE),
        list(query = intersects, params = list("WH"), color = "#7fb2d3", active = TRUE)),
      text.scale = 1.8)

grid.lines(
  x = unit(c(0.512, 0.512), "npc"),   # move left/right
  y = unit(c(0.02, 0.95), "npc"),     # ONLY bar area (adjust these)
  gp = gpar(lty = 2, lwd = 2, col = "grey40")
)

grid.text("Unique",
          x = unit(0.42, "npc"),
          y = unit(0.04, "npc"),   # move DOWN
          gp = gpar(fontsize = 14, fontface = "bold"))

grid.text("Shared",
          x = unit(0.75, "npc"),
          y = unit(0.04, "npc"),   # move DOWN
          gp = gpar(fontsize = 14, fontface = "bold"))


grid.text(
  "A. Gut microbiota",
  x = unit(0.02, "npc"),
  y = unit(0.98, "npc"),
  just = c("left", "top"),
  gp = gpar(fontsize = 18, fontface = "bold")
)




##########################
##Water microbiota analysis##
########################
#Remove taxa absent from all selected samples
allzero <- colSums(Field_ASV_water[,-1] != 0) == 0   #see if the taxa are absent (count=0) in all samples, label them as TRUE vs FALSE
sum(allzero)        #461,  how many rows flagged as all-zero
ASV_water1 <- Field_ASV_water[,!allzero]  #remove the absent taxa

ASV_water1<-column_to_rownames(ASV_water1, var="newID")


#Check sample name matching
all(Field_metadata_alpha_water$newID == rownames(ASV_water1))  #TRUE

ASV_water1<-t(ASV_water1)
all(Field_metadata_alpha_water$newID == colnames(ASV_water1))   #TRUE


#Replace sample column names with group names
colnames(ASV_water1) <- Field_metadata_alpha_water$Site

#Average abundance per site
ASV_water2 <- as.data.frame(t(apply(ASV_water1, 1, function(x) tapply(x, colnames(ASV_water1), mean))))

#Add taxa names as a column
ASV_water2<-rownames_to_column(ASV_water2, var = "taxa")

#Convert to presence/absence (1 vs NA)
ASV_water2[,-1] <- lapply(ASV_water2[,-1], function(x) ifelse(x > 0, 1, NA))


#Convert to a list of taxa per group, taxa present in each site
setlist_water <- lapply(ASV_water2[-1], function(i) unique(ASV_water2$taxa[!is.na(i)]))

#Upset Plot
upset(fromList(setlist_water),
      sets = c("WH", "ST", "BR", "BP"),
      keep.order = TRUE,
      sets.bar.color = c("#7fb2d3", "#8dd3c9", "#ffb55f","#fc7f71"),
      main.bar.color = "grey30",
      queries = list(
        list(query = intersects, params = list("BP"), color = "#fc7f71", active = TRUE),
        list(query = intersects, params = list("BR"), color = "#ffb55f", active = TRUE),
        list(query = intersects, params = list("ST"), color = "#8dd3c9", active = TRUE),
        list(query = intersects, params = list("WH"), color = "#7fb2d3", active = TRUE)),
      text.scale = 1.8)

grid.lines(
  x = unit(c(0.412, 0.412), "npc"),   # move left/right
  y = unit(c(0.02, 0.95), "npc"),     # ONLY bar area (adjust these)
  gp = gpar(lty = 2, lwd = 2, col = "grey40")
)

grid.text("Unique",
          x = unit(0.42, "npc"),
          y = unit(0.04, "npc"),   # move DOWN
          gp = gpar(fontsize = 14, fontface = "bold"))

grid.text("Shared",
          x = unit(0.75, "npc"),
          y = unit(0.04, "npc"),   # move DOWN
          gp = gpar(fontsize = 14, fontface = "bold"))


grid.text(
  "B. Water microbiota",
  x = unit(0.02, "npc"),
  y = unit(0.98, "npc"),
  just = c("left", "top"),
  gp = gpar(fontsize = 18, fontface = "bold")
)



png(
  "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/Sup_Fig7_UpsetPlot_field_gut_A.png",
  res = 600,
  height = 6,
  width = 10,
  units = "in")

upset(fromList(setlist_guts),
      sets = c("WH", "ST", "BR", "BP"),
      keep.order = TRUE,
      sets.bar.color = c("#7fb2d3", "#8dd3c9", "#ffb55f","#fc7f71"),
      main.bar.color = "grey30",
      queries = list(
        list(query = intersects, params = list("BP"), color = "#fc7f71", active = TRUE),
        list(query = intersects, params = list("BR"), color = "#ffb55f", active = TRUE),
        list(query = intersects, params = list("ST"), color = "#8dd3c9", active = TRUE),
        list(query = intersects, params = list("WH"), color = "#7fb2d3", active = TRUE)),
      text.scale = 1.8)

grid.lines(
  x = unit(c(0.483, 0.483), "npc"),   # move left/right
  y = unit(c(0.02, 0.95), "npc"),     # ONLY bar area (adjust these)
  gp = gpar(lty = 2, lwd = 2, col = "grey40")
)

grid.text("Unique",
          x = unit(0.42, "npc"),
          y = unit(0.04, "npc"),   # move DOWN
          gp = gpar(fontsize = 14, fontface = "bold"))

grid.text("Shared",
          x = unit(0.75, "npc"),
          y = unit(0.04, "npc"),   # move DOWN
          gp = gpar(fontsize = 14, fontface = "bold"))


grid.text(
  "A. Gut microbiota",
  x = unit(0.02, "npc"),
  y = unit(0.98, "npc"),
  just = c("left", "top"),
  gp = gpar(fontsize = 18, fontface = "bold")
)


 
dev.off()





png(
  "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/Sup_Fig7_UpsetPlot_field_water_B.png",
  res = 600,
  height = 6,
  width = 10,
  units = "in")

#Upset Plot
upset(fromList(setlist_water),
      sets = c("WH", "ST", "BR", "BP"),
      keep.order = TRUE,
      sets.bar.color = c("#7fb2d3", "#8dd3c9", "#ffb55f","#fc7f71"),
      main.bar.color = "grey30",
      queries = list(
        list(query = intersects, params = list("BP"), color = "#fc7f71", active = TRUE),
        list(query = intersects, params = list("BR"), color = "#ffb55f", active = TRUE),
        list(query = intersects, params = list("ST"), color = "#8dd3c9", active = TRUE),
        list(query = intersects, params = list("WH"), color = "#7fb2d3", active = TRUE)),
      text.scale = 1.8)

grid.lines(
  x = unit(c(0.483, 0.483), "npc"),   # move left/right
  y = unit(c(0.02, 0.95), "npc"),     # ONLY bar area (adjust these)
  gp = gpar(lty = 2, lwd = 2, col = "grey40")
)

grid.text("Unique",
          x = unit(0.42, "npc"),
          y = unit(0.04, "npc"),   # move DOWN
          gp = gpar(fontsize = 14, fontface = "bold"))

grid.text("Shared",
          x = unit(0.75, "npc"),
          y = unit(0.04, "npc"),   # move DOWN
          gp = gpar(fontsize = 14, fontface = "bold"))


grid.text(
  "B. Water microbiota",
  x = unit(0.02, "npc"),
  y = unit(0.98, "npc"),
  just = c("left", "top"),
  gp = gpar(fontsize = 18, fontface = "bold")
)


dev.off()


img1 <- image_read("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/Sup_Fig7_UpsetPlot_field_gut_A.png")
img2 <- image_read("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/Sup_Fig7_UpsetPlot_field_water_B.png")

info1 <- image_info(img1)

img1_gap <- image_extent(
  img1,
  geometry = paste0(info1$width, "x", info1$height + 150),
  gravity = "north",
  color = "white"
)

# Stack A above B
combined <- image_append(
  c(img1_gap, img2),
  stack = TRUE
)


image_write(
  combined,
  path = "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/Sup_Fig7_UpsetPlot_field_gut_water_AB.png"
)




############################################################################################################ 
############ Figure 1. PFOS and PFTA on gut fish samples    ################################################ 
############################################################################################################ 

#####  Sup table 5.



#run ling 972-, 1058-

###replace the temp with two decimal places
 
Field_metadata_alpha_clean <- Field_metadata_alpha_clean %>%
  mutate(
    Water.temp...degC. = case_when(
      Site == "BR" ~ 24.57,
      Site == "BP" ~ 24.63,
      Site == "ST" ~ 22.57,
      Site == "WH" ~ 24.07,
      TRUE ~ Water.temp...degC.))

summary(Field_metadata_alpha_clean)



################################################################## 
####  PFOS analysis in detected only samples,  n = 63 for PFOS
################################################################### 
PFOS_detected_field <- Field_metadata_alpha_clean %>%
  filter(!is.na(perfluorooctane.sulfonic.acid.PFOS))   

PFOS_detected_field$Log10_PFOS <- log10(PFOS_detected_field$perfluorooctane.sulfonic.acid.PFOS)  # no constant needed — all values > 0

summary(PFOS_detected_field)


##Observed richness
PFOS_obs_field <- lm(Observed ~ Sex + Log10_PFOS+mass_g+Water.temp...degC.+Log10_PFOS * Water.temp...degC. , data = PFOS_detected_field)
car::Anova(PFOS_obs_field , type = 2)    #Log10_PFOS:Water.temp...degC.,p=0.00887

emtrends(PFOS_obs_field , ~ Water.temp...degC., var = "Log10_PFOS",
         at = list(Water.temp...degC. = c(22.57, 24.07, 24.57, 24.63)))

#PFOS_obs_field_Site <- lm(Observed ~ Sex + Log10_PFOS+mass_g+Site+Log10_PFOS *Site , data = PFOS_detected_field)
#car::Anova(PFOS_obs_field_Site , type = 2)    #Log10_PFOS:Water.temp...degC.,p=0.00887


#emtrends(PFOS_obs_field, pairwise ~ Water.temp...degC., var = "Log10_PFOS",
#         at = list(Water.temp...degC. = c(22.57, 24.07, 24.57, 24.63)))


#exploratory analysis, statification on sex - female vs male
#PFOS_obs_field <- lm(Observed ~  Log10_PFOS+mass_g+Water.temp...degC.+Sex*Log10_PFOS * Water.temp...degC. , data = PFOS_detected_field)
#car::Anova(PFOS_obs_field , type = 2)    #Log10_PFOS:Water.temp...degC.,p=0.00887

#PFOS_detected_field_F<-filter(PFOS_detected_field, Sex=="F")
#PFOS_obs_field_F<- lm(Observed ~  Log10_PFOS*Water.temp...degC. + mass_g , data = PFOS_detected_field_F)
#car::Anova(PFOS_obs_field_F,type = 2)   # log10_PFOS:Water.temp...degC. p= 0.7086129 

#PFOS_detected_field_M<-filter(PFOS_detected_field, Sex=="M")
#PFOS_obs_field_M<- lm(Observed ~  Log10_PFOS*Water.temp...degC. + mass_g , data = PFOS_detected_field_M)
#car::Anova(PFOS_obs_field_M,type = 2)   # log10_PFOS:Water.temp...degC.p = 0.09982


##Visualizaition

#Model-predicted values
pfos_range <- range(PFOS_detected_field$Log10_PFOS, na.rm = TRUE)

pfos_seq <- seq(
  pfos_range[1],
  pfos_range[2],
  length.out = 100)


ge <- ggpredict(
  PFOS_obs_field,
  terms = c(
    paste0("Log10_PFOS [", paste(pfos_seq, collapse = ","), "]"),
    "Water.temp...degC. [22.57,24.07,24.57,24.63]"))

ge_df <- as.data.frame(ge)
colnames(ge_df)[colnames(ge_df) == "x"]     <- "Log10_PFOS"
colnames(ge_df)[colnames(ge_df) == "group"] <- "temp_group"
ge_df$temp_group <- factor(ge_df$temp_group, levels = c("22.57","24.07","24.57","24.63"))

PFOS_detected_field$temp_group <- factor(PFOS_detected_field$Water.temp...degC.)

#Plot
log_breaks <- c(0.2, 0.4, 0.6, 0.8, 1.0, 1.2)



PFOS_field_obs <- ggplot() +
  geom_ribbon(data = ge_df, aes(x = Log10_PFOS, ymin = conf.low, ymax = conf.high, fill = temp_group),
              alpha = 0.2, color = NA) +
  geom_line(data = ge_df, aes(x = Log10_PFOS, y = predicted, color = temp_group), linewidth = 1) +
  geom_point(
    data = PFOS_detected_field,
    aes(x = Log10_PFOS, y = Observed, fill = temp_group),
    shape = 21,
    size = 15,
    color = "black",
    stroke = 0.35,
    alpha = 0.8
  ) +
  scale_color_manual(values = c("22.57" = "#F18040", "24.07" = "#0072B2",
                                "24.57" = "#b3d468", "24.63" = "#8CD0C3")) + 
  scale_fill_manual(values = c("22.57" = "#F18040", "24.07" = "#0072B2",
                               "24.57" = "#b3d468", "24.63" = "#8CD0C3"))+
  scale_x_continuous(breaks = log_breaks) +
  labs(x = "Log PFOS (ng/g)", y = "Observed richness",,title = "A",
       color = "Water Temperature (°C)", fill = "Water Temperature (°C)") +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.text.y = element_text(color = "black",size = 38,angle = 90,hjust = 0.5),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    axis.title = element_text(color = 'black', size = 40),
    axis.text = element_text(colour = 'black', size = 38),
    axis.ticks = element_line(color = 'black'),
    axis.ticks.length = unit(0.4, "lines"),
    axis.title.y = element_text(margin = margin(r = 10)),
    plot.title = element_text(hjust = 0,size = 50,face = "bold" ))


PFOS_field_obs

#see this paper https://pmc.ncbi.nlm.nih.gov/articles/PMC12797393


##########
##Shannon 
PFOS_shan_field <- lm(Shannon ~ Sex + Log10_PFOS+mass_g+Water.temp...degC.+Log10_PFOS * Water.temp...degC., data = PFOS_detected_field)
car::Anova(PFOS_shan_field , type = 2)    #Log10_PFOS:Water.temp...degC.,p=0.0169782

emtrends(PFOS_shan_field , ~ Water.temp...degC., var = "Log10_PFOS",
         at = list(Water.temp...degC. = c(22.57, 24.07, 24.57, 24.63)))

#emtrends(PFOS_shan_field, pairwise ~ Water.temp...degC., var = "Log10_PFOS",
#         at = list(Water.temp...degC. = c(22.57, 24.07, 24.57, 24.63)))

PFOS_shan_field_Site <- lm(Shannon ~ Sex + Log10_PFOS+mass_g+Site+Log10_PFOS *Site , data = PFOS_detected_field)
car::Anova(PFOS_shan_field_Site , type = 2)     

##Visualizaition

#Model-predicted values
pfos_range <- range(PFOS_detected_field$Log10_PFOS, na.rm = TRUE)

pfos_seq <- seq(
  pfos_range[1],
  pfos_range[2],
  length.out = 100)


ge <- ggpredict(
  PFOS_shan_field,
  terms = c(
    paste0("Log10_PFOS [", paste(pfos_seq, collapse = ","), "]"),
    "Water.temp...degC. [22.57,24.07,24.57,24.63]"))

ge_df <- as.data.frame(ge)
colnames(ge_df)[colnames(ge_df) == "x"]     <- "Log10_PFOS"
colnames(ge_df)[colnames(ge_df) == "group"] <- "temp_group"
ge_df$temp_group <- factor(ge_df$temp_group, levels = c("22.57","24.07","24.57","24.63"))

PFOS_detected_field$temp_group <- factor(PFOS_detected_field$Water.temp...degC.)
#Plot
range(ge_df$Log10_PFOS)
log_breaks <- c(0.2, 0.4, 0.6, 0.8, 1.0, 1.2)

 

PFOS_field_shan <- ggplot() +
  geom_ribbon(data = ge_df, aes(x = Log10_PFOS, ymin = conf.low, ymax = conf.high, fill = temp_group),
              alpha = 0.2, color = NA) +
  geom_line(data = ge_df, aes(x = Log10_PFOS, y = predicted, color = temp_group), linewidth = 1) +
  geom_point(
    data = PFOS_detected_field,
    aes(x = Log10_PFOS, y = Shannon, fill = temp_group),
    shape = 21,
    size = 15,
    color = "black",
    stroke = 0.35,
    alpha = 0.8)+
  scale_color_manual(values = c("22.57" = "#F18040", "24.07" = "#0072B2",
                                "24.57" = "#b3d468", "24.63" = "#8CD0C3")) + 
  scale_fill_manual(values = c("22.57" = "#F18040", "24.07" = "#0072B2",
                               "24.57" = "#b3d468", "24.63" = "#8CD0C3"))+
  scale_x_continuous(breaks = log_breaks) +
  labs(x = "Log PFOS (ng/g)", y = "Shannon index",title = "B",
       color = "Water\ntemperature (°C)", fill = "Water\ntemperature (°C)") +
  theme(
    legend.title = element_text( size = 26),
    legend.text = element_text( size = 25),
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    guides(fill = guide_legend(override.aes = list(size = 1))),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    axis.title = element_text(color = 'black', size = 40),
    axis.text = element_text(colour = 'black', size = 38),
    axis.ticks = element_line(color = 'black'),
    axis.ticks.length = unit(0.4, "lines"),
    plot.title = element_text(hjust = 0,size = 50,face = "bold" ),
    legend.key.spacing.y = unit(0.4, "cm"),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text.y = element_text(color = "black",size = 38,angle = 90,hjust = 0.5))+
  guides(
    fill = guide_legend(
      override.aes = list(
        size = 4.3,
        alpha = 0.65,
        shape = 21)))


PFOS_field_shan

#see this paper https://pmc.ncbi.nlm.nih.gov/articles/PMC12797393



#####  Beta Diversity #####
merge<-merge(PFOS_detected_field ,Field_ASV, by = "newID")
PFOS_detected_field<-merge[,c(1:77)]
PFOS_detected_field_ASV<-merge[,-c(2:77)]

PFOS_detected_field$Log10_PFOS <- log10(PFOS_detected_field$perfluorooctane.sulfonic.acid.PFOS)  # no constant needed — all values > 0


###Sorensen
Data.Dist_Sor<-vegdist(PFOS_detected_field_ASV[,-1],method="bray", binary=TRUE)

 
adonis2(Data.Dist_Sor~ Sex +Log10_PFOS+ mass_g+Water.temp...degC.+Log10_PFOS * Water.temp...degC. , data=PFOS_detected_field,permutations=9999,by = "terms")

#adonis2(Data.Dist_Sor~ Sex +Log10_PFOS+ mass_g+Site+Log10_PFOS * Site , data=PFOS_detected_field,permutations=9999,by = "terms")

#plots
Sor_PFOS<-Sor.bray.pcoa(PFOS_detected_field_ASV[,-1],Dim=2,Color=PFOS_detected_field$temp_group,binary=TRUE)
PFOS_detected_field$Log10_PFOS_visual <- pmin(PFOS_detected_field$Log10_PFOS,0.66)

Data.df<-vegdist(PFOS_detected_field_ASV[,-1],method="bray", binary=TRUE)
Data.df.PCoA<-cmdscale(Data.df, k = 2, eig = FALSE)
PCoA_Sor<-as.data.frame(Data.df.PCoA)
PCoA_Sor<-cbind(PFOS_detected_field[,c(76,77,78)],PCoA_Sor)



temp_colors <- c("22.57" = "#F18040", "24.07" = "#0072B2",
                 "24.57" = "#b3d468", "24.63" = "#8CD0C3")

Sor_plot <- ggplot(PCoA_Sor, aes(V1, V2)) +
  geom_point(aes(fill = temp_group,alpha = Log10_PFOS_visual),shape = 21,size = 15,color = "black",stroke = 0.35) +
  scale_fill_manual(name = "Water temperature (°C)",values = temp_colors) +
  scale_alpha_continuous(
    name = "Log PFOS (ng/g)",limits = c(0.2, 0.6),range = c(0.10, 1),breaks = c(0.2, 0.4, 0.6),labels = c("0.2", "0.4", "≥0.6")) +
  labs(x = "PC1 (27.8%)",y = "PC2 (5.68%)",title = "C") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  theme(
    panel.background = element_rect(fill = "white", colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    panel.grid = element_blank(),
    axis.title = element_text(color = "black", size = 40),
    axis.text = element_text(color = "black", size = 38),
    axis.text.y = element_text(color = "black",size = 38,angle = 90,hjust = 0.5),
    axis.ticks = element_line(color = "black"),
    legend.position = "none",
    axis.title.y = element_text(margin = margin(r = 10)),
    plot.title = element_text(hjust = 0,size = 50,face = "bold" )) +
    guides(fill = guide_legend(order = 1,override.aes = list(alpha = 1, size = 5)),
    alpha = guide_legend(order = 2,override.aes = list(fill = "grey30",color = "black",size = 5)))

Sor_plot



###BC
Data.Dist_BC<-vegdist(PFOS_detected_field_ASV[,-1],method="bray", binary=FALSE)

adonis2(Data.Dist_BC~ Sex +Log10_PFOS+ mass_g+Water.temp...degC.+Log10_PFOS * Water.temp...degC. , data=PFOS_detected_field,permutations=9999,by = "terms")

#adonis2(Data.Dist_BC~ Sex +Log10_PFOS+ mass_g+Site+Log10_PFOS * Site , data=PFOS_detected_field,permutations=9999,by = "terms")

 
#plots
BC_PFOS<-Sor.bray.pcoa(PFOS_detected_field_ASV[,-1],Dim=2,Color=PFOS_detected_field$temp_group,binary=FALSE)
 
Data.df<-vegdist(PFOS_detected_field_ASV[,-1],method="bray", binary=FALSE)
Data.df.PCoA<-cmdscale(Data.df, k = 2, eig = FALSE)
PCoA_BC<-as.data.frame(Data.df.PCoA)
PCoA_BC<-cbind(PFOS_detected_field[,c(76,77,78)],PCoA_BC)



temp_colors <- c("22.57" = "#F18040", "24.07" = "#0072B2",
                 "24.57" = "#b3d468", "24.63" = "#8CD0C3")

BC_plot <- ggplot(PCoA_BC, aes(V1, V2)) +
  geom_point(aes(fill = temp_group,alpha = Log10_PFOS_visual),shape = 21,size = 15,color = "black",stroke = 0.35) +
  scale_fill_manual(name = "Water\ntemperature (°C)",values = temp_colors) +
  scale_alpha_continuous(
    name = "Log PFOS (ng/g)", limits = c(0.2, 0.6),range = c(0.10, 1),breaks = c(0.2, 0.4, 0.6),labels = c("0.2", "0.4", "≥0.6")) +
  labs(x = "PC1 (25.26%)",y = "PC2 (16.48%)",title = "D") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  theme(
    panel.background = element_rect(fill = "white", colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    panel.grid = element_blank(),
    axis.title = element_text(color = "black", size = 40),
    axis.text = element_text(color = "black", size = 38),
    axis.ticks = element_line(color = "black"),
    legend.title = element_text(size = 26),
    legend.text = element_text(size = 25),
    legend.key = element_blank(),
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    legend.position = "right",
    legend.box = "vertical",
    legend.key.spacing.y = unit(0.4, "cm"),
    axis.text.y = element_text(color = "black",size = 38,angle = 90,hjust = 0.5),
    axis.title.y = element_text(margin = margin(r = 10)),
    plot.title = element_text(hjust = 0,size = 50,face = "bold" )) +
  guides(fill = guide_legend(order = 1,override.aes = list(alpha = 1, size = 6)),
         alpha = guide_legend(order = 2,override.aes = list(fill = "grey30",color = "black",size = 5)))

BC_plot


################################################################## 
#############################  PFTA(TF)  #########################
################################################################### 

 
Field_metadata_alpha_clean$PFTA_TF<-as.factor(Field_metadata_alpha_clean$PFTA_TF)  # 0:61,  1:14

summary(Field_metadata_alpha_clean$PFTA_TF)

##Observed richness
PFTA_obs_field <- lm(Observed ~ Sex + PFTA_TF+mass_g+Water.temp...degC.+PFTA_TF * Water.temp...degC. , data = Field_metadata_alpha_clean)
car::Anova(PFTA_obs_field , type = 2)     

#PFTA_obs_field <- lm(Observed ~ Sex + PFTA_TF+mass_g+Site+PFTA_TF * Site , data = Field_metadata_alpha_clean)
#car::Anova(PFTA_obs_field , type = 2) 

PFTA_site_means <- Field_metadata_alpha_clean %>%
  group_by(PFTA_TF, Site, Water.temp...degC.) %>%
  summarise(
    mean_obs = mean(Observed, na.rm = TRUE),
    mean_shan = mean(Shannon, na.rm = TRUE),
    .groups = "drop")

PFTA_site_means$temp_group <- factor(
  PFTA_site_means$Water.temp...degC.,
  levels = c(22.57, 24.07, 24.57, 24.63))


Field_metadata_alpha_clean$temp_group <- factor(Field_metadata_alpha_clean$Water.temp...degC.)
temp_colors <- c("22.57" = "#F18040", "24.07" = "#0072B2",
                 "24.57" = "#b3d468", "24.63" = "#8CD0C3")


PFTA_obs_field <- ggplot(Field_metadata_alpha_clean,aes(x = PFTA_TF, y = Observed)) +
  stat_boxplot(geom = "errorbar",width = 0.15) +
  geom_boxplot( width = 0.55,outlier.shape = NA,colour = "black") +
  geom_jitter(aes(colour = temp_group),width = 0.12,size = 15, alpha = 0.7) +
  geom_point(data = PFTA_site_means,aes(x = PFTA_TF,y = mean_obs,fill = temp_group,group = temp_group),
    size = 15,stroke = 1, shape = 24,color = "black") +
  geom_line(data = PFTA_site_means,
    aes(x = PFTA_TF,y = mean_obs,colour = temp_group,group = temp_group),linewidth = 0.8) +
  scale_colour_manual(values = temp_colors,name = "Water temperature (°C)") +
  scale_fill_manual(values = temp_colors)+
  scale_x_discrete(labels = c("0" = "Undetected","1" = "Detected")) +
  labs(x = "PFTA",y = "Observed richness", title = "E")+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    axis.title = element_text(color = 'black', family = "Arial", size = 40),
    axis.text = element_text(colour = 'black', size = 38, margin = unit(0.6, "lines")),
    axis.ticks = element_line(color = 'black'), 
    axis.ticks.length = unit(0.4, "lines"), 
    legend.position = "none",
    axis.title.y = element_text(margin = margin(r = 10)),
    plot.title = element_text(hjust = 0,size = 50,face = "bold"))





##Shannon
PFTA_shan_field <- lm(Shannon ~ Sex + PFTA_TF+mass_g+Water.temp...degC.+PFTA_TF * Water.temp...degC. , data = Field_metadata_alpha_clean)
car::Anova(PFTA_shan_field , type = 2)    

#PFTA_shan_field <- lm(Shannon ~ Sex + PFTA_TF+mass_g+Site+PFTA_TF * Site , data = Field_metadata_alpha_clean)
#car::Anova(PFTA_shan_field , type = 2) 


PFTA_shan_field <- ggplot(Field_metadata_alpha_clean,aes(x = PFTA_TF, y = Shannon)) +
  stat_boxplot(geom = "errorbar",width = 0.15) +
  geom_boxplot( width = 0.55,outlier.shape = NA,colour = "black") +
  geom_jitter(aes(colour = temp_group),width = 0.12,size = 15, alpha = 0.7) +
  geom_point(data = PFTA_site_means,aes(x = PFTA_TF,y = mean_shan,fill = temp_group,group = temp_group),
             size = 10,stroke = 1, shape = 24,color = "black") +
  geom_line(data = PFTA_site_means,
            aes(x = PFTA_TF,y = mean_shan,colour = temp_group,group = temp_group),linewidth = 0.8) +
  scale_colour_manual(values = temp_colors,name = "Water\ntemperature (°C)") +
  scale_fill_manual(values = temp_colors, guide = "none")+
  scale_x_discrete(labels = c("0" = "Undetected","1" = "Detected")) +
  labs(x = "PFTA",y = "Shannon index", title = "F")+
  theme(
    legend.title = element_text(size = 26),
    legend.text = element_text( size = 25),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.key.spacing.y = unit(0.4, "cm"),
    axis.title.y = element_text(margin = margin(r = 15)),
    panel.background = element_blank(),
    axis.text.y = element_text(color = "black",size = 38,angle = 90,hjust = 0.5),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    axis.title = element_text(color = 'black', family = "Arial", size = 40),
    axis.text = element_text(colour = 'black', size = 38, margin = unit(0.6, "lines")),
    axis.ticks = element_line(color = 'black'), 
    axis.ticks.length = unit(0.4, "lines"), 
    plot.title = element_text(hjust = 0,size = 50,face = "bold"))+
  guides(
    colour = guide_legend(
      title = "Water\ntemperature (°C)",
      override.aes = list(
        size = 6,       # dot size for temperature legend
        stroke = 1)))




#####  Beta Diversity #####
merge<-merge(Field_metadata_alpha_clean ,Field_ASV, by = "newID")
Field_metadata_alpha_clean<-merge[,c(1:76)]
Field_metadata_alpha_clean_ASV<-merge[,-c(2:76)]

Field_metadata_alpha_clean$PFTA_TF


###Sorensen
Data.Dist_Sor<-vegdist(Field_metadata_alpha_clean_ASV[,-1],method="bray", binary=TRUE)

adonis2(Data.Dist_Sor~ Sex +PFTA_TF+ mass_g+Water.temp...degC.+PFTA_TF * Water.temp...degC. , data=Field_metadata_alpha_clean,permutations=9999,by = "terms")

#adonis2(Data.Dist_Sor~ Sex +PFTA_TF+ mass_g+Site+PFTA_TF * Site , data=Field_metadata_alpha_clean,permutations=9999,by = "terms")


#plots
Sor_PFTA<-Sor.bray.pcoa(Field_metadata_alpha_clean_ASV[,-1],Dim=2,Color=Field_metadata_alpha_clean$temp_group,binary=TRUE)

Data.df<-vegdist(Field_metadata_alpha_clean_ASV[,-1],method="bray", binary=TRUE)
Data.df.PCoA<-cmdscale(Data.df, k = 2, eig = FALSE)
PCoA_Sor<-as.data.frame(Data.df.PCoA)
PCoA_Sor<-cbind(Field_metadata_alpha_clean[,c(70,76)],PCoA_Sor)


PCoA_Sor$PFTA_TF <- factor(
  PCoA_Sor$PFTA_TF,
  levels = c(0, 1),
  labels = c("Undetected", "Detected"))

temp_colors <- c("22.57" = "#F18040", "24.07" = "#0072B2",
                 "24.57" = "#b3d468", "24.63" = "#8CD0C3")


Sor_PFTA <- ggplot(PCoA_Sor, aes(V1, V2)) +
  # Undetected = open circles, colored border
  geom_point(data = subset(PCoA_Sor, PFTA_TF == "Undetected"),aes(colour = temp_group),
    shape = 21,fill = NA,size = 15,stroke = 1.2) +
  # Detected = filled circles, temperature color
  geom_point(data = subset(PCoA_Sor, PFTA_TF == "Detected"), aes(fill = temp_group,colour = temp_group),
    shape = 21,size = 15,stroke = 1) +
  scale_colour_manual(values = temp_colors,name = "Water Temp (°C)") +
  scale_fill_manual(values = temp_colors,guide = "none") +
  # Dummy layers only for PFTA legend
  geom_point(aes(x = Inf, y = Inf, shape = "Undetected"),colour = "black",fill = NA,size = 0.01,inherit.aes = FALSE) +
  geom_point(aes(x = Inf, y = Inf, shape = "Detected"),colour = "black",fill = "black",size = 0.01,inherit.aes = FALSE) +
  scale_shape_manual(name = "PFTA",values = c("Undetected" = 21,"Detected" = 21),breaks = c("Undetected", "Detected")) +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  labs( x = "PC1 (28.17%)",y = "PC2 (5.49%)", title="G") +
  theme(
    panel.background = element_rect(fill = "white", colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    panel.grid = element_blank(),
    axis.title = element_text(color = "black", size = 40),
    axis.text = element_text(color = "black", size = 38),
    axis.ticks = element_line(color = "black"),
    legend.position = "none",
    axis.text.y = element_text(color = "black",size = 38,angle = 90,hjust = 0.5),
    axis.title.y = element_text(margin = margin(r = 10)),
    plot.title = element_text(hjust = 0,size = 50,face = "bold" ))

Sor_PFTA


 
###Bray-Curtis
Data.Dist_BC<-vegdist(Field_metadata_alpha_clean_ASV[,-1],method="bray", binary=FALSE)

adonis2(Data.Dist_BC~ Sex +PFTA_TF+ mass_g+Water.temp...degC.+PFTA_TF * Water.temp...degC. , data=Field_metadata_alpha_clean,permutations=9999,by = "terms")

#adonis2(Data.Dist_BC~ Sex +PFTA_TF+ mass_g+Site+PFTA_TF * Site , data=Field_metadata_alpha_clean,permutations=9999,by = "terms")

#plots
BC_PFTA<-Sor.bray.pcoa(Field_metadata_alpha_clean_ASV[,-1],Dim=2,Color=Field_metadata_alpha_clean$temp_group,binary=FALSE)

Data.df<-vegdist(Field_metadata_alpha_clean_ASV[,-1],method="bray", binary=FALSE)
Data.df.PCoA<-cmdscale(Data.df, k = 2, eig = FALSE)
PCoA_BC<-as.data.frame(Data.df.PCoA)
PCoA_BC<-cbind(Field_metadata_alpha_clean[,c(70,76)],PCoA_BC)


temp_colors <- c("22.57" = "#F18040", "24.07" = "#0072B2",
                 "24.57" = "#b3d468", "24.63" = "#8CD0C3")


PCoA_BC$PFTA_TF <- factor(
  PCoA_BC$PFTA_TF,
  levels = c(0, 1),
  labels = c("Undetected", "Detected"))

BC_PFTA <- ggplot(PCoA_BC, aes(V1, V2)) +
  # Undetected = open circles, colored border
  geom_point(data = subset(PCoA_BC, PFTA_TF == "Undetected"),aes(colour = temp_group),
             shape = 21,fill = NA,size = 15,stroke = 1.2) +
  # Detected = filled circles, temperature color
  geom_point(data = subset(PCoA_BC, PFTA_TF == "Detected"), aes(fill = temp_group,colour = temp_group),
             shape = 21,size = 15,stroke = 1) +
  scale_colour_manual(values = temp_colors,name = "Water\ntemperature (°C)") +
  scale_fill_manual(values = temp_colors,guide = "none") +
  # Dummy layers only for PFTA legend
  geom_point(aes(x = Inf, y = Inf, shape = "Undetected"),colour = "black",fill = NA,size = 0.01,inherit.aes = FALSE) +
  geom_point(aes(x = Inf, y = Inf, shape = "Detected"),colour = "black",fill = "black",size = 0.01,inherit.aes = FALSE) +
  scale_shape_manual(name = "PFTA",values = c("Undetected" = 21,"Detected" = 21),
                     breaks = c("Undetected", "Detected")) +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  labs( x = "PC1 (25.67%)",y = "PC2 (15.48%)", title = "H") +
  theme(
    panel.background = element_rect(fill = "white", colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    panel.grid = element_blank(),
    axis.title = element_text(color = "black", size = 40),
    axis.text = element_text(color = "black", size = 38),
    axis.ticks = element_line(color = "black"),
    legend.title = element_text(size = 26),
    legend.text = element_text(size = 25),
    legend.key = element_blank(),
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    legend.position = "right",
    legend.key.spacing.y = unit(0.4, "cm"),
    legend.box = "vertical",
    axis.text.y = element_text(color = "black",size = 38,angle = 90,hjust = 0.5),
    axis.title.y = element_text(margin = margin(r = 10)),
    plot.title = element_text(hjust = 0,size = 50,face = "bold" ))  +
  guides(
    colour = guide_legend(
      title = "Water\ntemperature (°C)",
      override.aes = list(
        size = 6,       # dot size for temperature legend
        stroke = 1)),
    shape = guide_legend(
      title = "PFTA",
      override.aes = list(
        size = 6 )))

BC_PFTA


png("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/PFOSxTemp_PFTAxTemp_gut_field_1.png",res=600, height=25, width=60, units="in")

combined <- ggdraw() +
  draw_plot(PFOS_field_obs,  x = 0.00, y = 0.50, width = 0.21, height = 0.50) +
  draw_plot(PFOS_field_shan, x = 0.235, y = 0.50, width = 0.265, height = 0.50) +
  draw_plot(Sor_plot,        x = 0.50, y = 0.50, width = 0.21, height = 0.50) +
  draw_plot(BC_plot,         x = 0.734, y = 0.50, width = 0.26, height = 0.50) +
  
  # Row 2
  draw_plot(PFTA_obs_field,  x = 0.00, y = 0.00, width = 0.21, height = 0.50) +
  draw_plot(PFTA_shan_field, x = 0.235, y = 0.00, width = 0.265, height = 0.50) +
  draw_plot(Sor_PFTA,        x = 0.50, y = 0.00, width = 0.21, height = 0.50) +
  draw_plot(BC_PFTA,         x = 0.734, y = 0.00, width = 0.26, height = 0.50)

print(combined)

dev.off()


######################################################################################################  
#############################  PFTA(TF) : sensitivtly analysis without temp without the 22.57C 
#######################################################################################################  

Field_metadata_alpha_clean$PFTA_TF<-as.factor(Field_metadata_alpha_clean$PFTA_TF)  # 0:61,  1:14

summary(Field_metadata_alpha_clean$PFTA_TF)

Field_metadata_alpha_clean<-filter(Field_metadata_alpha_clean , Water.temp...degC. != "22.57")
Field_metadata_alpha_clean$Water.temp...degC.

##Observed richness
PFTA_obs_field <- lm(Observed ~ Sex + PFTA_TF+mass_g+Water.temp...degC.+PFTA_TF * Water.temp...degC. , data = Field_metadata_alpha_clean)
car::Anova(PFTA_obs_field , type = 2)     

##Shannon
PFTA_shan_field <- lm(Shannon ~ Sex + PFTA_TF+mass_g+Water.temp...degC.+PFTA_TF * Water.temp...degC. , data = Field_metadata_alpha_clean)
car::Anova(PFTA_shan_field , type = 2)    


####  Beta Diversity #####
merge<-merge(Field_metadata_alpha_clean ,Field_ASV, by = "newID")
Field_metadata_alpha_clean<-merge[,c(1:76)]
Field_metadata_alpha_clean_ASV<-merge[,-c(2:76)]

Field_metadata_alpha_clean$PFTA_TF


###Sorensen
Data.Dist_Sor<-vegdist(Field_metadata_alpha_clean_ASV[,-1],method="bray", binary=TRUE)

adonis2(Data.Dist_Sor~ Sex +PFTA_TF+ mass_g+Water.temp...degC.+PFTA_TF * Water.temp...degC. , data=Field_metadata_alpha_clean,permutations=9999,by = "terms")


###BC
Data.Dist_BC<-vegdist(Field_metadata_alpha_clean_ASV[,-1],method="bray", binary=FALSE)

adonis2(Data.Dist_BC~ Sex +PFTA_TF+ mass_g+Water.temp...degC.+PFTA_TF * Water.temp...degC. , data=Field_metadata_alpha_clean,permutations=9999,by = "terms")


############################################################################################################ 
############ Supplementary Figure 8 . PFOA and sumPFAS on gut fish samples    ############################### 
############################################################################################################ 


################################################################## 
#############################  PFOA(TF)  #########################
################################################################### 
summary(Field_metadata_alpha_clean)

Field_metadata_alpha_clean$PFOA_TF<-as.factor(Field_metadata_alpha_clean$PFOA_TF)  

summary(Field_metadata_alpha_clean$PFOA_TF) # 0:62,  1:13

##Observed richness
PFOA_obs_field <- lm(Observed ~ Sex + PFOA_TF+mass_g+Water.temp...degC.+PFOA_TF * Water.temp...degC. , data = Field_metadata_alpha_clean)
car::Anova(PFOA_obs_field , type = 2)     

#PFOA_obs_field <- lm(Observed ~ Sex + PFOA_TF+mass_g+Site+PFOA_TF * Site , data = Field_metadata_alpha_clean)
#car::Anova(PFOA_obs_field , type = 2) 

PFOA_site_means <- Field_metadata_alpha_clean %>%
  group_by(PFOA_TF, Site, Water.temp...degC.) %>%
  summarise(
    mean_obs = mean(Observed, na.rm = TRUE),
    mean_shan = mean(Shannon, na.rm = TRUE),
    .groups = "drop")

PFOA_site_means$temp_group <- factor(
  PFOA_site_means$Water.temp...degC.,
  levels = c(22.57, 24.07, 24.57, 24.63))


Field_metadata_alpha_clean$temp_group <- factor(Field_metadata_alpha_clean$Water.temp...degC.)
temp_colors <- c("22.57" = "#F18040", "24.07" = "#0072B2",
                 "24.57" = "#b3d468", "24.63" = "#8CD0C3")


PFOA_obs_field <- ggplot(Field_metadata_alpha_clean,aes(x = PFOA_TF, y = Observed)) +
  stat_boxplot(geom = "errorbar",width = 0.15) +
  geom_boxplot( width = 0.55,outlier.shape = NA,colour = "black") +
  geom_jitter(aes(colour = temp_group),width = 0.12,size = 15, alpha = 0.7) +
  geom_point(data = PFOA_site_means,aes(x = PFOA_TF,y = mean_obs,fill = temp_group,group = temp_group),
             size = 15,stroke = 1, shape = 24,color = "black") +
  geom_line(data = PFOA_site_means,
            aes(x = PFOA_TF,y = mean_obs,colour = temp_group,group = temp_group),linewidth = 0.8) +
  scale_colour_manual(values = temp_colors,name = "Water\ntemperature (°C)") +
  scale_fill_manual(values = temp_colors)+
  scale_x_discrete(labels = c("0" = "Undetected","1" = "Detected")) +
  labs(x = "PFOA",y = "Observed richness", title = "E")+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    axis.title = element_text(color = 'black', family = "Arial", size = 40),
    axis.text = element_text(colour = 'black', size = 38, margin = unit(0.6, "lines")),
    axis.ticks = element_line(color = 'black'), 
    axis.ticks.length = unit(0.4, "lines"), 
    legend.position = "none",
    axis.title.y = element_text(margin = margin(r = 10)),
    plot.title = element_text(hjust = 0,size = 50,face = "bold"))






##Shannon
PFOA_shan_field <- lm(Shannon ~ Sex + PFOA_TF+mass_g+Water.temp...degC.+PFOA_TF * Water.temp...degC. , data = Field_metadata_alpha_clean)
car::Anova(PFOA_shan_field , type = 2)    

#PFOA_shan_field <- lm(Shannon ~ Sex + PFOA_TF+mass_g+Site+PFOA_TF * Site, data = Field_metadata_alpha_clean)
#car::Anova(PFOA_shan_field , type = 2)    



PFOA_shan_field <- ggplot(Field_metadata_alpha_clean,aes(x = PFOA_TF, y = Shannon)) +
  stat_boxplot(geom = "errorbar",width = 0.15) +
  geom_boxplot( width = 0.55,outlier.shape = NA,colour = "black") +
  geom_jitter(aes(colour = temp_group),width = 0.12,size = 15, alpha = 0.7) +
  geom_point(data = PFOA_site_means,aes(x = PFOA_TF,y = mean_shan,fill = temp_group,group = temp_group),
             size = 15,stroke = 1, shape = 24,color = "black") +
  geom_line(data = PFOA_site_means,
            aes(x = PFOA_TF,y = mean_shan,colour = temp_group,group = temp_group),linewidth = 0.8) +
  scale_colour_manual(values = temp_colors,name = "Water\ntemperature (°C)") +
  scale_fill_manual(values = temp_colors, guide = "none")+
  scale_x_discrete(labels = c("0" = "Undetected","1" = "Detected")) +
  labs(x = "PFOA",y = "Shannon index", title = "F")+
  theme(
    legend.title = element_text(size = 26),
    legend.text = element_text( size = 25),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.key.spacing.y = unit(0.4, "cm"),
    axis.title.y = element_text(margin = margin(r = 10)),
    panel.background = element_blank(),
    axis.text.y = element_text(color = "black",size = 38,angle = 90,hjust = 0.5),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    axis.title = element_text(color = 'black', family = "Arial", size = 40),
    axis.text = element_text(colour = 'black', size = 38, margin = unit(0.6, "lines")),
    axis.ticks = element_line(color = 'black'), 
    axis.ticks.length = unit(0.4, "lines"), 
    plot.title = element_text(hjust = 0,size = 50,face = "bold"))+
  guides(
    colour = guide_legend(
      title = "Water\ntemperature (°C)",
      override.aes = list(
        size = 6,       # dot size for temperature legend
        stroke = 1)))

PFOA_shan_field


#####  Beta Diversity #####
#merge<-merge(Field_metadata_alpha_clean ,Field_ASV, by = "newID")
#Field_metadata_alpha_clean<-merge[,c(1:76)]
#Field_metadata_alpha_clean_ASV<-merge[,-c(2:76)]

###Sorensen
Data.Dist_Sor<-vegdist(Field_metadata_alpha_clean_ASV[,-1],method="bray", binary=TRUE)

adonis2(Data.Dist_Sor~ Sex +PFOA_TF+ mass_g+Water.temp...degC.+PFOA_TF * Water.temp...degC. , data=Field_metadata_alpha_clean,permutations=9999,by = "terms")

#adonis2(Data.Dist_Sor~ Sex +PFOA_TF+ mass_g+Site+PFOA_TF * Site , data=Field_metadata_alpha_clean,permutations=9999,by = "terms")

#plots
Sor_PFOA<-Sor.bray.pcoa(Field_metadata_alpha_clean_ASV[,-1],Dim=2,Color=Field_metadata_alpha_clean$temp_group,binary=TRUE)

Data.df<-vegdist(Field_metadata_alpha_clean_ASV[,-1],method="bray", binary=TRUE)
Data.df.PCoA<-cmdscale(Data.df, k = 2, eig = FALSE)
PCoA_Sor<-as.data.frame(Data.df.PCoA)
PCoA_Sor<-cbind(Field_metadata_alpha_clean[,c(71,76)],PCoA_Sor)


PCoA_Sor$PFOA_TF <- factor(
  PCoA_Sor$PFOA_TF,
  levels = c(0, 1),
  labels = c("Undetected", "Detected"))

temp_colors <- c("22.57" = "#F18040", "24.07" = "#0072B2",
                 "24.57" = "#b3d468", "24.63" = "#8CD0C3")


Sor_PFOA <- ggplot(PCoA_Sor, aes(V1, V2)) +
  # Undetected = open circles, colored border
  geom_point(data = subset(PCoA_Sor, PFOA_TF == "Undetected"),aes(colour = temp_group),
             shape = 21,fill = NA,size =15,stroke = 1.2) +
  # Detected = filled circles, temperature color
  geom_point(data = subset(PCoA_Sor, PFOA_TF == "Detected"), aes(fill = temp_group,colour = temp_group),
             shape = 21,size =15,stroke = 1) +
  scale_colour_manual(values = temp_colors,name = "Water\ntemperature") +
  scale_fill_manual(values = temp_colors,guide = "none") +
  # Dummy layers only for PFTA legend
  geom_point(aes(x = Inf, y = Inf, shape = "Undetected"),colour = "black",fill = NA,size = 4,inherit.aes = FALSE) +
  geom_point(aes(x = Inf, y = Inf, shape = "Detected"),colour = "black",fill = "black",size = 4,inherit.aes = FALSE) +
  scale_shape_manual(name = "PFTA",values = c("Undetected" = 21,"Detected" = 21),breaks = c("Undetected", "Detected")) +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  labs( x = "PC1 (28.17%)",y = "PC2 (5.49%)", title="G") +
  theme(
    panel.background = element_rect(fill = "white", colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    panel.grid = element_blank(),
    axis.title = element_text(color = "black", size = 40),
    axis.text = element_text(color = "black", size = 38),
    axis.ticks = element_line(color = "black"),
    legend.position = "none",
    axis.text.y = element_text(color = "black",size = 38,angle = 90,hjust = 0.5),
    axis.title.y = element_text(margin = margin(r = 10)),
    plot.title = element_text(hjust = 0,size = 50,face = "bold" ))

Sor_PFOA



###Bray-Curtis
Data.Dist_BC<-vegdist(Field_metadata_alpha_clean_ASV[,-1],method="bray", binary=FALSE)

adonis2(Data.Dist_BC~ Sex +PFOA_TF+ mass_g+Water.temp...degC.+PFOA_TF * Water.temp...degC. , data=Field_metadata_alpha_clean,permutations=9999,by = "terms")

#adonis2(Data.Dist_BC~ Sex +PFOA_TF+ mass_g+Site+PFOA_TF * Site, data=Field_metadata_alpha_clean,permutations=9999,by = "terms")


#plots
BC_PFOA<-Sor.bray.pcoa(Field_metadata_alpha_clean_ASV[,-1],Dim=2,Color=Field_metadata_alpha_clean$temp_group,binary=FALSE)

Data.df<-vegdist(Field_metadata_alpha_clean_ASV[,-1],method="bray", binary=FALSE)
Data.df.PCoA<-cmdscale(Data.df, k = 2, eig = FALSE)
PCoA_BC<-as.data.frame(Data.df.PCoA)
PCoA_BC<-cbind(Field_metadata_alpha_clean[,c(71,76)],PCoA_BC)

PCoA_BC$PFOA_TF <- factor(
  PCoA_BC$PFOA_TF,
  levels = c(0, 1),
  labels = c("Undetected", "Detected"))



temp_colors <- c("22.57" = "#F18040", "24.07" = "#0072B2",
                 "24.57" = "#b3d468", "24.63" = "#8CD0C3")

BC_PFOA <- ggplot(PCoA_BC, aes(V1, V2)) +
  # Undetected = open circles, colored border
  geom_point(data = subset(PCoA_BC, PFOA_TF == "Undetected"),aes(colour = temp_group),
             shape = 21,fill = NA,size = 15,stroke = 1.2) +
  # Detected = filled circles, temperature color
  geom_point(data = subset(PCoA_BC, PFOA_TF == "Detected"), aes(fill = temp_group,colour = temp_group),
             shape = 21,size = 15,stroke = 1) +
  scale_colour_manual(values = temp_colors,name = "Water\ntemperature (°C)") +
  scale_fill_manual(values = temp_colors,guide = "none") +
  # Dummy layers only for PFOA legend
  geom_point(aes(x = Inf, y = Inf, shape = "Undetected"),colour = "black",fill = NA,size = 4,inherit.aes = FALSE) +
  geom_point(aes(x = Inf, y = Inf, shape = "Detected"),colour = "black",fill = "black",size = 4,inherit.aes = FALSE) +
  scale_shape_manual(name = "PFOA",values = c("Undetected" = 21,"Detected" = 21),
                     breaks = c("Undetected", "Detected")) +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  labs( x = "PC1 (25.67%)",y = "PC2 (15.48%)", title = "H") +
  theme(
    panel.background = element_rect(fill = "white", colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    panel.grid = element_blank(),
    axis.title = element_text(color = "black", size = 40),
    axis.text = element_text(color = "black", size = 38),
    axis.ticks = element_line(color = "black"),
    legend.title = element_text(size = 26),
    legend.text = element_text(size = 25),
    legend.key = element_blank(),
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    legend.position = "right",
    legend.key.spacing.y = unit(0.4, "cm"),
    legend.box = "vertical",
    axis.text.y = element_text(color = "black",size = 38,angle = 90,hjust = 0.5),
    axis.title.y = element_text(margin = margin(r = 10)),
    plot.title = element_text(hjust = 0,size = 50,face = "bold" ))  +
  guides(
    colour = guide_legend(
      title = "Water\ntemperature (°C)",
      override.aes = list(
        size = 6,       # dot size for temperature legend
        stroke = 1)),
    shape = guide_legend(
      title = "PFOA",
      override.aes = list(
        size = 6 )))

BC_PFOA




################################################################## 
####  SumPFAS analysis in detected only samples,  n = 69  
################################################################### 
Field_metadata_alpha_clean$SumPFAS <- rowSums(
  Field_metadata_alpha_clean[, c(
    "perfluorooctane.sulfonic.acid.PFOS",
    "Perfluorotetradecanoic.acid.PFTA",
    "Perfluorooctanoic.acid.PFOA",
    "Perfluorotridecanoic.acid.PFTrDA",
    "Perfluorododecanoic.acid.PFDoA",
    "Perfluorohexanesulfonic.acid.PFHxS")],na.rm = TRUE)

Field_metadata_alpha_clean <- Field_metadata_alpha_clean %>%
  mutate(
    Water.temp...degC. = case_when(
      Site == "BR" ~ 24.57,
      Site == "BP" ~ 24.63,
      Site == "ST" ~ 22.57,
      Site == "WH" ~ 24.07,
      TRUE ~ Water.temp...degC.))

sumPFAS_detected_field <- Field_metadata_alpha_clean %>%
  filter(SumPFAS != 0)

sumPFAS_detected_field$Log10_sumPFAS<- log10(sumPFAS_detected_field$SumPFAS)  
sumPFAS_detected_field$temp_group <- factor(sumPFAS_detected_field$Water.temp...degC.)

##Observed richness
sumPFAS_obs_field <- lm(Observed ~ Sex + Log10_sumPFAS+mass_g+Water.temp...degC.+Log10_sumPFAS * Water.temp...degC. , data = sumPFAS_detected_field)
car::Anova(sumPFAS_obs_field , type = 2)    

emtrends(sumPFAS_obs_field , ~ Water.temp...degC., var = "Log10_sumPFAS",
         at = list(Water.temp...degC. = c(22.57, 24.07, 24.57, 24.63)))

#sumPFAS_obs_field_Site <- lm(Observed ~ Sex + Log10_sumPFAS+mass_g+Site+Log10_sumPFAS *Site , data = sumPFAS_detected_field)
#car::Anova(sumPFAS_obs_field_Site , type = 2)   

##Visualizaition

#Model-predicted values
pfos_range <- range(sumPFAS_detected_field$Log10_sumPFAS, na.rm = TRUE)

pfos_seq <- seq(
  pfos_range[1],
  pfos_range[2],
  length.out = 100)


ge <- ggpredict(
  sumPFAS_obs_field,
  terms = c(
    paste0("Log10_sumPFAS [", paste(pfos_seq, collapse = ","), "]"),
    "Water.temp...degC. [22.57,24.07,24.57,24.63]"))

ge_df <- as.data.frame(ge)
colnames(ge_df)[colnames(ge_df) == "x"]     <- "Log10_sumPFAS"
colnames(ge_df)[colnames(ge_df) == "group"] <- "temp_group"
ge_df$temp_group <- factor(ge_df$temp_group, levels = c("22.57","24.07","24.57","24.63"))
 
#Plot
log_breaks <- c(0.2, 0.4, 0.6, 0.8, 1.0, 1.2)


sumPFAS_field_obs <- ggplot() +
  geom_ribbon(data = ge_df, aes(x = Log10_sumPFAS, ymin = conf.low, ymax = conf.high, fill = temp_group),
              alpha = 0.2, color = NA) +
  geom_line(data = ge_df, aes(x = Log10_sumPFAS, y = predicted, color = temp_group), linewidth = 1) +
  geom_point(
    data = sumPFAS_detected_field,
    aes(x = Log10_sumPFAS, y = Observed, fill = temp_group),
    shape = 21,
    size = 15,
    color = "black",
    stroke = 0.35,
    alpha = 0.8) +
  scale_color_manual(values = c("22.57" = "#F18040", "24.07" = "#0072B2",
                                "24.57" = "#b3d468", "24.63" = "#8CD0C3")) + 
  scale_fill_manual(values = c("22.57" = "#F18040", "24.07" = "#0072B2",
                               "24.57" = "#b3d468", "24.63" = "#8CD0C3"))+
  scale_x_continuous(breaks = log_breaks) +
  labs(x = "Log ΣPFAS (ng/g)", y = "Observed richness",title = "A",
       color = "Water\ntemperature", fill = "Water\ntemperature") +
  theme(
    legend.position = "none",
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.text.y = element_text(color = "black",size = 38,angle = 90,hjust = 0.5),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    axis.title = element_text(color = 'black', size = 40),
    axis.text = element_text(colour = 'black', size = 38),
    axis.ticks = element_line(color = 'black'),
    axis.ticks.length = unit(0.4, "lines"),
    axis.title.y = element_text(margin = margin(r = 10)),
    plot.title = element_text(hjust = 0,size = 50,face = "bold" ))

sumPFAS_field_obs


##########
##Shannon 
sumPFAS_shan_field <- lm(Shannon ~ Sex + Log10_sumPFAS+mass_g+Water.temp...degC.+Log10_sumPFAS * Water.temp...degC., data = sumPFAS_detected_field)
car::Anova(sumPFAS_shan_field , type = 2)     

emtrends(sumPFAS_shan_field , ~ Water.temp...degC., var = "Log10_sumPFAS",
         at = list(Water.temp...degC. = c(22.57, 24.07, 24.57, 24.63)))

#sumPFAS_shan_field_Site <- lm(Shannon ~ Sex + Log10_sumPFAS+mass_g+Site+Log10_sumPFAS *Site , data = sumPFAS_detected_field)
#car::Anova(sumPFAS_shan_field_Site , type = 2)     

##Visualizaition

#Model-predicted values
pfos_range <- range(sumPFAS_detected_field$Log10_sumPFAS, na.rm = TRUE)

pfos_seq <- seq(
  pfos_range[1],
  pfos_range[2],
  length.out = 100)


ge <- ggpredict(
  sumPFAS_shan_field,
  terms = c(
    paste0("Log10_sumPFAS [", paste(pfos_seq, collapse = ","), "]"),
    "Water.temp...degC. [22.57,24.07,24.57,24.63]"))

ge_df <- as.data.frame(ge)
colnames(ge_df)[colnames(ge_df) == "x"]     <- "Log10_sumPFAS"
colnames(ge_df)[colnames(ge_df) == "group"] <- "temp_group"
ge_df$temp_group <- factor(ge_df$temp_group, levels = c("22.57","24.07","24.57","24.63"))

#Plot
range(ge_df$Log10_sumPFAS)
log_breaks <- c(0.2, 0.4, 0.6, 0.8, 1.0, 1.2)

sumPFAS_field_shan <- ggplot() +
  geom_ribbon(data = ge_df, aes(x = Log10_sumPFAS, ymin = conf.low, ymax = conf.high, fill = temp_group),
              alpha = 0.2, color = NA) +
  geom_line(data = ge_df, aes(x = Log10_sumPFAS, y = predicted, color = temp_group), linewidth = 1) +
  geom_point(
    data = sumPFAS_detected_field,
    aes(x = Log10_sumPFAS, y = Shannon, fill = temp_group),
    shape = 21,
    size = 15,
    color = "black",
    stroke = 0.35,
    alpha = 0.8)+
  scale_color_manual(values = c("22.57" = "#F18040", "24.07" = "#0072B2",
                                "24.57" = "#b3d468", "24.63" = "#8CD0C3")) + 
  scale_fill_manual(values = c("22.57" = "#F18040", "24.07" = "#0072B2",
                               "24.57" = "#b3d468", "24.63" = "#8CD0C3"))+
  scale_x_continuous(breaks = log_breaks) +
  labs(x = "Log ΣPFAS (ng/g)", y = "Shannon index",title = "B",
       color = "Water\ntemperature (°C)", fill = "Water\ntemperature (°C)") +
  theme(
    legend.title = element_text( size = 26),
    legend.text = element_text( size = 25),
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    guides(fill = guide_legend(override.aes = list(size = 1))),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    axis.title = element_text(color = 'black', size = 40),
    axis.text = element_text(colour = 'black', size = 38),
    axis.ticks = element_line(color = 'black'),
    axis.ticks.length = unit(0.4, "lines"),
    plot.title = element_text(hjust = 0,size = 50,face = "bold" ),
    legend.key.spacing.y = unit(0.4, "cm"),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text.y = element_text(color = "black",size = 38,angle = 90,hjust = 0.5))+
  guides(
    fill = guide_legend(
      override.aes = list(
        size = 4.3,
        alpha = 0.65,
        shape = 21)))



sumPFAS_field_shan

 

#####  Beta Diversity #####
merge<-merge(sumPFAS_detected_field ,Field_ASV, by = "newID")
sumPFAS_detected_field<-merge[,c(1:78)]
sumPFAS_detected_field_ASV<-merge[,-c(2:78)]

###Sorensen
Data.Dist_Sor<-vegdist(sumPFAS_detected_field_ASV[,-1],method="bray", binary=TRUE)

adonis2(Data.Dist_Sor~ Sex+Log10_sumPFAS+ mass_g+Water.temp...degC.+Log10_sumPFAS * Water.temp...degC. , data=sumPFAS_detected_field,permutations=9999,by = "terms")

#adonis2(Data.Dist_Sor~ Sex +Log10_sumPFAS+ mass_g+Site+Log10_sumPFAS * Site , data=sumPFAS_detected_field,permutations=9999,by = "terms")

#plots
Sor_sumPFAS<-Sor.bray.pcoa(sumPFAS_detected_field_ASV[,-1],Dim=2,Color=sumPFAS_detected_field$temp_group,binary=TRUE)

Data.df<-vegdist(sumPFAS_detected_field_ASV[,-1],method="bray", binary=TRUE)
Data.df.PCoA<-cmdscale(Data.df, k = 2, eig = FALSE)
PCoA_Sor<-as.data.frame(Data.df.PCoA)
PCoA_Sor<-cbind(sumPFAS_detected_field[,c(76,77,78)],PCoA_Sor)



range(PCoA_Sor$Log10_sumPFAS)

temp_colors <- c("22.57" = "#F18040", "24.07" = "#0072B2",
                 "24.57" = "#b3d468", "24.63" = "#8CD0C3")

Sor_plot_sumPFAS <- ggplot(PCoA_Sor, aes(V1, V2)) +
  geom_point(aes(fill = temp_group,alpha = Log10_sumPFAS),shape = 21,size = 15,color = "black",stroke = 0.35) +
  scale_fill_manual(name = "Water\ntemperature",values = temp_colors) +
  scale_alpha_continuous(
    name = "Log ΣPFAS (ng/g)",
    range = c(0.05, 1),
    breaks = c(0.3, 0.7, 1.1)) +
  labs(x = "PC1 (27.74%)",y = "PC2 (5.41%)",title = "C") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  theme(
    panel.background = element_rect(fill = "white", colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    panel.grid = element_blank(),
    axis.title = element_text(color = "black", size = 40),
    axis.text = element_text(color = "black", size = 38),
    axis.text.y = element_text(color = "black",size = 38,angle = 90,hjust = 0.5),
    axis.ticks = element_line(color = "black"),
    legend.position = "none",
    axis.title.y = element_text(margin = margin(r = 10)),
    plot.title = element_text(hjust = 0,size = 50,face = "bold" )) +
  guides(fill = guide_legend(order = 1,override.aes = list(alpha = 1, size = 5)),
         alpha = guide_legend(order = 2,override.aes = list(fill = "grey30",color = "black",size = 5)))

Sor_plot_sumPFAS



###BC
Data.Dist_BC<-vegdist(sumPFAS_detected_field_ASV[,-1],method="bray", binary=FALSE)

adonis2(Data.Dist_BC~ Sex +Log10_sumPFAS+ mass_g+Water.temp...degC.+Log10_sumPFAS * Water.temp...degC. , data=sumPFAS_detected_field,permutations=9999,by = "terms")

#adonis2(Data.Dist_BC~ Sex +Log10_sumPFAS+ mass_g+Site+Log10_sumPFAS * Site , data=sumPFAS_detected_field,permutations=9999,by = "terms")


#plots
BC_PFOS<-Sor.bray.pcoa(sumPFAS_detected_field_ASV[,-1],Dim=2,Color=sumPFAS_detected_field$temp_group,binary=FALSE)

Data.df<-vegdist(sumPFAS_detected_field_ASV[,-1],method="bray", binary=FALSE)
Data.df.PCoA<-cmdscale(Data.df, k = 2, eig = FALSE)
PCoA_BC<-as.data.frame(Data.df.PCoA)
PCoA_BC<-cbind(sumPFAS_detected_field[,c(76,77,78)],PCoA_BC)

PCoA_BC$temp_group

temp_colors <- c("22.57" = "#F18040", "24.07" = "#0072B2",
                 "24.57" = "#b3d468", "24.63" = "#8CD0C3")

BC_plot_sumPFAS <- ggplot(PCoA_BC, aes(V1, V2)) +
  geom_point(aes(fill = temp_group,alpha = Log10_sumPFAS),shape = 21,size = 15,color = "black",stroke = 0.35) +
  scale_fill_manual(name = "Water\ntemperature (°C)",values = temp_colors) +
  scale_alpha_continuous(
    name = "Log ΣPFAS (ng/g)",
    range = c(0.05, 1),
    breaks = c(0.3, 0.7, 1.1),labels = c("0.3", "0.7", "≥1.1")) +
  labs(x = "PC1 (26.11%)",y = "PC2 (15.98)",title = "D") +
  geom_vline(xintercept = 0, linetype = "dotted") +
  geom_hline(yintercept = 0, linetype = "dotted") +
  theme(
    panel.background = element_rect(fill = "white", colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
    panel.grid = element_blank(),
    axis.title = element_text(color = "black", size = 40),
    axis.text = element_text(color = "black", size = 38),
    axis.ticks = element_line(color = "black"),
    legend.title = element_text(size = 26),
    legend.text = element_text(size = 25),
    legend.key = element_blank(),
    legend.background = element_blank(),
    legend.box.background = element_blank(),
    legend.position = "right",
    legend.box = "vertical",
    legend.key.spacing.y = unit(0.4, "cm"),
    axis.text.y = element_text(color = "black",size = 38,angle = 90,hjust = 0.5),
    axis.title.y = element_text(margin = margin(r = 10)),
    plot.title = element_text(hjust = 0,size = 50,face = "bold" )) +
  guides(fill = guide_legend(order = 1,override.aes = list(alpha = 1, size = 6)),
         alpha = guide_legend(order = 2,override.aes = list(fill = "grey30",color = "black",size = 5)))

BC_plot_sumPFAS


png("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/PFOAxTemp_sumPFASxTemp_gut_field.png",res=600, height=25, width=60, units="in")

combined <- ggdraw() +
  
  # Row 1: ΣPFAS
  draw_plot(sumPFAS_field_obs,  x = 0.005,  y = 0.50, width = 0.207,  height = 0.50) +
  draw_plot(sumPFAS_field_shan, x = 0.235, y = 0.50, width = 0.26, height = 0.50) +
  draw_plot(Sor_plot_sumPFAS,   x = 0.50,  y = 0.50, width = 0.21,  height = 0.50) +
  draw_plot(BC_plot_sumPFAS,    x = 0.734, y = 0.50, width = 0.26,  height = 0.50) +
  
  # Row 2: PFOA
  draw_plot(PFOA_obs_field,     x = 0.00,  y = 0.00, width = 0.21,  height = 0.50) +
  draw_plot(PFOA_shan_field,    x = 0.235, y = 0.00, width = 0.26, height = 0.50) +
  draw_plot(Sor_PFOA,           x = 0.50,  y = 0.00, width = 0.21,  height = 0.50) +
  draw_plot(BC_PFOA,            x = 0.734, y = 0.00, width = 0.26,  height = 0.50)

 
print(combined)

dev.off()



############################################################################################################ 
############ Figure 2 . field samples Ancombc individual microbial analysis    ##########################################  
############################################################################################################ 


######################### log PFOS * Water temp ######################### 
########################   two continuous variables ################ 

##Ancombc
#Taxonomy table
## row names : taxa names
## column names: taxonomy levels
## make it as a matrix
Taxa_raw<-read.csv("Unrarefied_ASV_field.csv", header=T,stringsAsFactors = FALSE)
Taxa_raw<-column_to_rownames(Taxa_raw, var="SampleID")
Taxa_raw<-t(Taxa_raw)
Taxa_raw<-as.data.frame(Taxa_raw)
Taxa_raw<-rownames_to_column(Taxa_raw, var="Taxa")
Taxa<-Taxa_raw[,1]
Taxa<-as.data.frame(Taxa)


grab_rank <- function(x, r) {
  pat <- paste0("(?<=", r, "__).*?(?=(?:\\.(?:d|p|c|o|f|g)__|$))")
  str_extract(x, pat)
}

Taxa_name_new<- Taxa %>%
  mutate(
    Domain    = grab_rank(Taxa, "d"),
    Phylum    = grab_rank(Taxa, "p"),
    Class     = grab_rank(Taxa, "c"),
    Order     = grab_rank(Taxa, "o"),
    Family    = grab_rank(Taxa, "f"),
    Genus_raw = grab_rank(Taxa, "g")
  ) %>%
  mutate(across(
    c(Domain, Phylum, Class, Order, Family, Genus_raw),
    ~ ifelse(
      str_detect(.x,
                 "(?i)^(uncultured|unclassified|unassigned|unknown.*|-|__)$|
         ^[dpcfg]__?uncultured$"
      ),
      NA, str_trim(.x)
    )
  )) %>%
  mutate(
    Genus = case_when(
      !is.na(Genus_raw) ~ Genus_raw,
      !is.na(Family)    ~ paste0("uncultured_f_", Family),
      !is.na(Order)     ~ paste0("uncultured_o_", Order),
      !is.na(Class)     ~ paste0("uncultured_c_", Class),
      !is.na(Phylum)    ~ paste0("uncultured_p_", Phylum),
      TRUE              ~ "uncultured_unassigned"
    )
  ) %>%
  select(-Genus_raw) %>%
  mutate(across(
    c(Domain, Phylum, Class, Order, Family, Genus),
    ~ .x %>%
      str_replace_all("\\.+_+\\.+_+", "_") %>%   
      str_replace_all("_{2,}", "_") %>%          
      str_remove_all("(^\\.|\\.$|^_|_$)") %>%     
      str_replace_all("\\.$", "") %>%            
      str_replace_all("_$", ""))) 

Taxa_name_new<-column_to_rownames(Taxa_name_new, var="Taxa")
Taxa_name_new1<-as.matrix(Taxa_name_new)


##OTU Table requirements##
## row names : taxa names, any of the taxonomy level 
## column names: sample IDs
## make it as a matrix
 
ASV_new<-read.csv("Unrarefied_ASV_field.csv", header=T,stringsAsFactors = FALSE)


Field_metadata<-read.csv("Field_metadata.csv",header=T)
Field_metadata_gut<- filter(Field_metadata, SampleType =="Gut")
PFOS_detected_field <- Field_metadata_gut %>%
  filter(!is.na(perfluorooctane.sulfonic.acid.PFOS)) %>%
  mutate(Log10_PFOS = log10(perfluorooctane.sulfonic.acid.PFOS))

PFOS_detected_field <- PFOS_detected_field  %>%
  mutate(
    Water.temp...degC. = case_when(
      Site == "BR" ~ 24.57,
      Site == "BP" ~ 24.63,
      Site == "ST" ~ 22.57,
      Site == "WH" ~ 24.07,
      TRUE ~ Water.temp...degC.))



merge<-merge(ASV_new,PFOS_detected_field, by.y="newID", by.x="SampleID")
ASV_new<-merge[, 1:1251]

ASV_new<-column_to_rownames(ASV_new, var="SampleID")

ASV_guts_ancombc<-t(ASV_new)
ASV_guts_ancombc<-as.matrix(ASV_guts_ancombc)

ASV_guts_ancombc_numeric <- apply(ASV_guts_ancombc, 2, as.numeric)
rownames(ASV_guts_ancombc_numeric) <- rownames(ASV_guts_ancombc)


 
#metadata
#row names : sample IDs
#column names: variables names
# make it as a data frame
guts_anombc<-merge[, -c(2:1251)] 
guts_anombc<-column_to_rownames(guts_anombc, var = "SampleID")
guts_anombc<-as.data.frame(guts_anombc)

all(colnames(ASV_guts_ancombc_numeric) == rownames(guts_anombc))  #TRUE
all(rownames(ASV_guts_ancombc_numeric) == rownames(Taxa_name_new))  #TRUE
                          
phyloseq<-phyloseq(otu_table(ASV_guts_ancombc_numeric,taxa_are_rows = TRUE),tax_table(Taxa_name_new),sample_data(guts_anombc))


output_PFOS_temp<-ancombc2(data = phyloseq, assay_name = "counts", 
                      tax_level = "Genus", 
                      fix_formula = "Sex + mass_g + Log10_PFOS * Water.temp...degC.",
                      p_adj_method = "BH", prv_cut = 0.1, 
                      group = NULL, struc_zero = FALSE, neg_lb = FALSE, 
                      alpha = 0.1, global = FALSE)


taxa_PFOS_temp<-output_PFOS_temp[["res"]]
taxa_PFOS_temp<-as.data.frame(taxa_PFOS_temp)


#write.csv(taxa_PFOS_temp,"/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis/ANCOMBC2_PFOS_temp_interaction_full_.csv", row.names = F)

sig_df_p<- taxa_PFOS_temp[taxa_PFOS_temp$`p_Log10_PFOS:Water.temp...degC.`< 0.05, ]
sig_df_p$taxon
 
sig_df_q <- taxa_PFOS_temp[taxa_PFOS_temp$`q_Log10_PFOS:Water.temp...degC.`< 0.1, ]
sig_df_q$taxon    




######  4-panel plot  ######

#check the aggreated genus 
#unique
#d__Bacteria.p__Actinobacteriota.c__Coriobacteriia.o__OPB41.f__OPB41.g__OPB41
#d__Bacteria.p__Chloroflexi.c__Anaerolineae.o__Caldilineales.f__Caldilineaceae.g__Caldilineaceae
#d__Bacteria.p__Verrucomicrobiota.c__Verrucomicrobiae.o__Verrucomicrobiales.__.__

#duplicates
#d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Chromatiales.f__Sedimenticolaceae.__
#d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Chromatiales.f__Sedimenticolaceae.g__uncultured


#calculate the relative abundance using unrarefied table 
ASV_guts_rel<-as.matrix(ASV_new)
ASV_guts_rel<-make_relative(ASV_guts_rel)
ASV_guts_rel<-t(ASV_guts_rel)
ASV_guts_rel<-as.data.frame(ASV_guts_rel)
ASV_guts_rel<-rownames_to_column(ASV_guts_rel, var="Taxa")

 
#summarize the duplicates
taxa_to_combine <- c(
  "d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Chromatiales.f__Sedimenticolaceae.__",
  "d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__Chromatiales.f__Sedimenticolaceae.g__uncultured")

# Filter to just these two rows, then sum across them (column-wise) for each sample
combined_row <- ASV_guts_rel %>%
  filter(Taxa %in% taxa_to_combine) %>%
  summarise(across(-Taxa, sum, na.rm = TRUE)) %>%
  mutate(Taxa = "uncultured_f_Sedimenticolaceae", .before = 1)
 

#Together with all significant taxa
# The three single, already-resolved taxa (pulled directly, no combining needed)
taxa_single <- c(
  "d__Bacteria.p__Actinobacteriota.c__Coriobacteriia.o__OPB41.f__OPB41.g__OPB41",
  "d__Bacteria.p__Chloroflexi.c__Anaerolineae.o__Caldilineales.f__Caldilineaceae.g__Caldilineaceae",
  "d__Bacteria.p__Verrucomicrobiota.c__Verrucomicrobiae.o__Verrucomicrobiales.__.__"
)


rows_single <- ASV_guts_rel %>%
  filter(Taxa %in% taxa_single)

# Combine with the previously built Sedimenticolaceae row
selected_taxa_df <- bind_rows(rows_single, combined_row)

# Check it
selected_taxa_df$Taxa

selected_taxa_df$Taxa <- c("uncultured_o_Verrucomicrobiales", "OPB41", "Caldilineaceae","uncultured_f_Sedimenticolaceae")

selected_taxa_df <- as.data.frame(selected_taxa_df)
selected_taxa_df <- column_to_rownames(selected_taxa_df, var= "Taxa")
selected_taxa_df <- t(selected_taxa_df)
selected_taxa_df <- as.data.frame(selected_taxa_df)
selected_taxa_df <- rownames_to_column(selected_taxa_df, var= "newID")

guts_anombc<-rownames_to_column(guts_anombc, var="newID")
all(selected_taxa_df$newID == guts_anombc$newID)  #[1] TRUE

# selected_taxa_df, n= 63

#change it to long format
otu_long <- selected_taxa_df %>%
  pivot_longer(
    cols = -newID,        # all taxa columns
    names_to  = "taxa",
    values_to = "Rel_abun" )

Long_format_all<-left_join(otu_long, guts_anombc, by="newID" )
Long_format_all$Log_Rel_abun <- log10(Long_format_all$Rel_abun + 1e-5)

temp_colors <- c("22.57" = "#F18040", "24.07" = "#0072B2",
                 "24.57" = "#b3d468", "24.63" = "#8CD0C3")


taxa_rel <- ggplot(Long_format_all, aes(x = Log10_PFOS, y = Log_Rel_abun)) +
  geom_point(aes(color = temp_group), alpha = 0.7, size = 1.6) +
  geom_smooth(aes(color = temp_group, group = temp_group),
              method = "lm", se = FALSE, linewidth = 0.9) +
  scale_color_manual(values = temp_colors) +
  facet_wrap(~ taxa, scales = "free_y") +
  labs(x = "Log-transformed PFOS",
       y = "Log-transformed relative abundance",
       color = "Water Temperature (°C)") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.text = element_text(size = 15),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 15),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 13))


ggsave(
  filename = "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/PFOS_temp_taxa_interaction.svg",
  plot = taxa_rel,
  device = svglite::svglite,
  width = 11,
  height = 8,
  units = "in")


######################### PFTA (TF )* Water temp ######################### 
########################   two continuous variables ################ 



##OTU Table requirements##
## row names : taxa names, any of the taxonomy level 
## column names: sample IDs
## make it as a matrix
Field_metadata<-read.csv("Field_metadata.csv",header=T)
Field_metadata_gut<- filter(Field_metadata, SampleType =="Gut")
Field_metadata_gut <- Field_metadata_gut  %>%
  mutate(
    Water.temp...degC. = case_when(
      Site == "BR" ~ 24.57,
      Site == "BP" ~ 24.63,
      Site == "ST" ~ 22.57,
      Site == "WH" ~ 24.07,
      TRUE ~ Water.temp...degC.))


ASV_new<-read.csv("Unrarefied_ASV_field.csv", header=T,stringsAsFactors = FALSE)
merge<-merge(ASV_new,Field_metadata_gut, by.y="newID", by.x="SampleID")
ASV_new<-merge[, 1:1251]

ASV_new<-column_to_rownames(ASV_new, var="SampleID")

ASV_guts_ancombc<-t(ASV_new)
ASV_guts_ancombc<-as.matrix(ASV_guts_ancombc)

ASV_guts_ancombc_numeric <- apply(ASV_guts_ancombc, 2, as.numeric)
rownames(ASV_guts_ancombc_numeric) <- rownames(ASV_guts_ancombc)


#metadata
#row names : sample IDs
#column names: variables names
# make it as a data frame
guts_anombc<-merge[, -c(2:1251)] 
guts_anombc<-column_to_rownames(guts_anombc, var = "SampleID")
guts_anombc<-as.data.frame(guts_anombc)

all(colnames(ASV_guts_ancombc_numeric) == rownames(guts_anombc))  #TRUE
all(rownames(ASV_guts_ancombc_numeric) == rownames(Taxa_name_new))  #TRUE

phyloseq<-phyloseq(otu_table(ASV_guts_ancombc_numeric,taxa_are_rows = TRUE),tax_table(Taxa_name_new),sample_data(guts_anombc))

output_PFTA_temp<-ancombc2(data = phyloseq, assay_name = "counts", 
                           tax_level = "Genus", 
                           fix_formula = "Sex + mass_g + PFTA_TF * Water.temp...degC.",
                           p_adj_method = "BH", prv_cut = 0.1, 
                           group = NULL, struc_zero = FALSE, neg_lb = FALSE, 
                           alpha = 0.1, global = FALSE)

taxa_PFTA_temp<-output_PFTA_temp[["res"]]
taxa_PFTA_temp<-as.data.frame(taxa_PFTA_temp)

#write.csv(taxa_PFTA_temp,"/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis/ANCOMBC2_PFTA_temp_interaction.csv", row.names = F)

sig_df_q <- taxa_PFTA_temp[taxa_PFTA_temp$`q_PFTA_TF:Water.temp...degC.`< 0.1, ]
sig_df_q$taxon

#[1] "uncultured_o_Microtrichales"      "uncultured_o_Frankiales"          "uncultured_f_Microbacteriaceae"   "uncultured_o_Micrococcales"      
#[5] "uncultured_c_Actinobacteria"      "Malaciobacter"                    "Sulfurovum"                       "uncultured_f_Caldilineaceae"     
#[9] "Cyanobium_PCC.6307"               "uncultured_f_Desulfosarcinaceae"  "uncultured_f_Desulfocapsaceae"    "Leuconostoc"                     
#[13] "Weissella"                        "Lactococcus"                      "uncultured_f_Gemmataceae"         "Pirellula"                       
#[17] "uncultured_o_Planctomycetales"    "uncultured_f_Comamonadaceae"      "Uruburuella"                      "Enterovibrio"                    
#[21] "Salinivibrio"                     "Vibrio"                           "uncultured_c_Gammaproteobacteria"




#A sensitivity analysis - dropping 22.57 entirely
phyloseq_no2257 <- phyloseq %>% subset_samples(Water.temp...degC. != 22.57)

output_PFTA_temp_sensitivity <- ancombc2(data = phyloseq_no2257, assay_name = "counts",
                                         tax_level = "Genus",
                                         fix_formula = "Sex + mass_g + PFTA_TF * Water.temp...degC.",
                                         p_adj_method = "BH", prv_cut = 0.1,
                                         group = NULL, struc_zero = FALSE, neg_lb = FALSE,
                                         alpha = 0.1, global = FALSE)


taxa_PFTA_temp_no2257<-output_PFTA_temp_sensitivity[["res"]]
taxa_PFTA_temp_no2257<-as.data.frame(taxa_PFTA_temp_no2257)

#write.csv(taxa_PFTA_temp,"/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis/ANCOMBC2_PFTA_temp_interaction_wo_22.57C.csv", row.names = F)

sig_df_q_no2257 <- taxa_PFTA_temp_no2257[taxa_PFTA_temp_no2257$`q_PFTA_TF1:Water.temp...degC.`< 0.1, ]
sig_df_q_no2257$taxon

#[1] "uncultured_o_Microtrichales"      "uncultured_o_Frankiales"          "uncultured_f_Microbacteriaceae"   "uncultured_o_Micrococcales"      
#[5] "uncultured_c_Actinobacteria"      "Malaciobacter"                    "Sulfurovum"                       "uncultured_f_Caldilineaceae"     
#[9] "Cyanobium_PCC.6307"               "uncultured_f_Desulfosarcinaceae"  "uncultured_f_Desulfocapsaceae"    "Leuconostoc"                     
#[13] "Pirellula"                        "uncultured_o_Planctomycetales"    "uncultured_f_Comamonadaceae"      "Uruburuella"                     
#[17] "Enterovibrio"                     "Salinivibrio"                     "Vibrio"                           "uncultured_c_Gammaproteobacteria"



 

##Bubble plot 

### Visualization  ###

#uncultured_o_Microtrichales
#d__Bacteria.p__Actinobacteriota.c__Acidimicrobiia.o__Microtrichales.f__uncultured.g__uncultured
#d__Bacteria.p__Actinobacteriota.c__Acidimicrobiia.o__Microtrichales.__.__


#uncultured_o_Frankiales
#d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Frankiales.__.__
#d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__Frankiales.f__uncultured.g__uncultured


#uncultured_c_Actinobacteria
#d__Bacteria.p__Actinobacteriota.c__Actinobacteria.__.__.__
#d__Bacteria.p__Actinobacteriota.c__Actinobacteria.o__uncultured.f__uncultured.g__uncultured


#uncultured_f_Caldilineaceae
#d__Bacteria.p__Chloroflexi.c__Anaerolineae.o__Caldilineales.f__Caldilineaceae.g__uncultured
#d__Bacteria.p__Chloroflexi.c__Anaerolineae.o__Caldilineales.f__Caldilineaceae.__

#uncultured_f_Desulfosarcinaceae
#d__Bacteria.p__Desulfobacterota.c__Desulfobacteria.o__Desulfobacterales.f__Desulfosarcinaceae.__
#d__Bacteria.p__Desulfobacterota.c__Desulfobacteria.o__Desulfobacterales.f__Desulfosarcinaceae.g__uncultured

#uncultured_f_Desulfocapsaceae
#d__Bacteria.p__Desulfobacterota.c__Desulfobulbia.o__Desulfobulbales.f__Desulfocapsaceae.__
#d__Bacteria.p__Desulfobacterota.c__Desulfobulbia.o__Desulfobulbales.f__Desulfocapsaceae.g__uncultured

#uncultured_f_Gemmataceae
#d__Bacteria.p__Planctomycetota.c__Planctomycetes.o__Gemmatales.f__Gemmataceae.g__uncultured
#d__Bacteria.p__Planctomycetota.c__Planctomycetes.o__Gemmatales.f__Gemmataceae.__

#uncultured_o_Planctomycetales
#d__Bacteria.p__Planctomycetota.c__Planctomycetes.o__Planctomycetales.__.__
#d__Bacteria.p__Planctomycetota.c__Planctomycetes.o__Planctomycetales.f__uncultured.g__uncultured

#uncultured_c_Gammaproteobacteria
#d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.__.__.__
#d__Bacteria.p__Proteobacteria.c__Gammaproteobacteria.o__uncultured.f__uncultured.g__uncultured

sig_names <- sig_df_q$taxon

dup_check <- table(
  Taxa_name_new[Taxa_name_new[, "Genus"] %in% sig_names, "Genus"])
dup_check

dup_only <- dup_check[dup_check > 1]
dup_only


#calculate the relative abundance using unrarefied table 
ASV_guts_rel<-as.matrix(ASV_new)
ASV_guts_rel<-make_relative(ASV_guts_rel)
ASV_guts_rel<-t(ASV_guts_rel)
ASV_guts_rel<-as.data.frame(ASV_guts_rel)
ASV_guts_rel<-rownames_to_column(ASV_guts_rel, var="Taxa")


dup_names <- names(dup_only)

Taxa_name_new <- as.data.frame(Taxa_name_new)
taxa_duplicates<- Taxa_name_new %>%
  filter(Genus %in% dup_names) 

taxa_duplicates<-rownames_to_column(taxa_duplicates, var="Taxa")
taxa_duplicates<-taxa_duplicates[,c(1,7)]

combine<-merge(taxa_duplicates,ASV_guts_rel, by="Taxa")
 
combined_dup <- combine %>%
  group_by(Genus) %>%
  summarise(
    across(where(is.numeric), \(x) sum(x, na.rm = TRUE)),
    .groups = "drop")

#unique 
unique_only <- dup_check[dup_check == 1]
unique_only

unique_names <- names(unique_only)

single_taxa <- Taxa_name_new %>%
  filter(Genus %in% unique_names)

single_taxa<-rownames_to_column(single_taxa, var="Taxa")
single_taxa<-single_taxa[,c(1,7)]

combine_single<-merge(single_taxa,ASV_guts_rel, by="Taxa")
combine_single<-combine_single[,-1]
  
  
final_rel_abun<-rbind(combine_single,combined_dup)

final_rel_abun <- as.data.frame(final_rel_abun)
final_rel_abun <- column_to_rownames(final_rel_abun, var= "Genus")
final_rel_abun <- t(final_rel_abun)
final_rel_abun <- as.data.frame(final_rel_abun)
final_rel_abun <- rownames_to_column(final_rel_abun, var= "newID")

all(final_rel_abun$newID == guts_anombc$newID)  #[1] TRUE



#############################################
##### Sup table 8, rel abundance table 
#############################################
rek_abun_metadata<-rownames_to_column(guts_anombc, "newID")
rel_abun<-merge(final_rel_abun, rek_abun_metadata, by="newID")
rel_abun<-rel_abun[,c(1:24,32,93)]

 
# Identify the taxa columns (everything except newID, Water.temp, PFTA_TF)
taxa_cols <- setdiff(names(rel_abun), c("newID", "Water.temp...degC.", "PFTA_TF"))

# Step 1: reshape wide -> long (one row per sample x taxon)
rel_abun_long <- rel_abun %>%
  pivot_longer(cols = all_of(taxa_cols), names_to = "taxon", values_to = "Rel_abun") %>%
  mutate(PFTA_status = ifelse(PFTA_TF == 1, "Detected", "Undetected"))

# Step 2: compute median (IQR) per taxon x temperature x PFTA status
summary_long <- rel_abun_long %>%
  group_by(taxon, `Water.temp...degC.`, PFTA_status) %>%
  summarise(
    n          = n(),
    n_detected = sum(Rel_abun > 0),
    median_val = median(Rel_abun[Rel_abun > 0], na.rm = TRUE) * 100,
    q1_val     = quantile(Rel_abun[Rel_abun > 0], 0.25, na.rm = TRUE) * 100,
    q3_val     = quantile(Rel_abun[Rel_abun > 0], 0.75, na.rm = TRUE) * 100,
    .groups = "drop"
  ) %>%
  mutate(
    IQR_val    = q3_val - q1_val,
    median_IQR = ifelse(n_detected > 0,
                        sprintf("%.2f (%.2f)", median_val, IQR_val),
                        "0 (0)"),
    col_label  = paste0(`Water.temp...degC.`, "_", PFTA_status)
  )

# Step 3: pivot to wide table — rows = taxa, columns = temp_PFTAstatus combinations
final_table <- summary_long %>%
  select(taxon, col_label, median_IQR) %>%
  pivot_wider(names_from = col_label, values_from = median_IQR, values_fill = "No samples")

 
#write.csv(final_table, "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis/ancombc_rel_abun_PFTA.csv", row.names = F)




# final_rel_abun, n=75

#colnames(guts_anombc)[colnames(guts_anombc) == "SampleID"] <- "newID"

#change it to long format
otu_long <- final_rel_abun %>%
  pivot_longer(
    cols = -newID,        # all taxa columns
    names_to  = "taxa",
    values_to = "Rel_abun" )

#guts_anombc<-rownames_to_column(guts_anombc, var="newID")
Long_format_all<-left_join(otu_long, guts_anombc, by="newID" )


Long_format_all$PFTA_Temp <- paste0(
  Long_format_all$temp_group,
  "_",
  ifelse(Long_format_all$PFTA_TF == 1, "T", "F"))


#plot
order_dataset <- c("22.57_T","22.57_F",
                   "24.07_T","24.07_F",
                   "24.57_T","24.57_F", 
                   "24.63_T","24.63_F")

Long_format_all$taxa<-as.factor(Long_format_all$taxa)
Long_format_all$PFTA_Temp <- factor(
  Long_format_all$PFTA_Temp,
  levels = order_dataset)



bubble_df <- Long_format_all %>%
  group_by(taxa, PFTA_Temp, PFTA_TF, temp_group) %>%
  summarise(
    Rel_abun = sum(Rel_abun, na.rm = TRUE),
    .groups = "drop")

bubble_df$pft <- factor(
  ifelse(bubble_df$PFTA_TF == 1, "Detected", "Undetected"),
  levels = c("Detected", "Undetected"))

bubble_df$temp_group <- factor(
  bubble_df$temp_group,
  levels = c("22.57", "24.07", "24.57", "24.63"))


# Build marker data: one open circle per taxon, at pft="Detected", temp_group="22.57"
empty_marker <- data.frame(
  taxa = unique(bubble_df$taxa),
  pft = "Detected",
  temp_group = unique(bubble_df$temp_group)[1]  # whichever value represents 22.57 in your data (numeric or character, matching bubble_df$temp_group)
)

bubble_plot_pfta <- ggplot(bubble_df, aes(x = pft, y = taxa)) +
  geom_point(aes(size = Rel_abun), shape = 21, fill = "#1F4E79", color = "#1F4E79", stroke = 0.8) +
  # Add open circles for the empty 22.57°C/Detected column
  geom_point(data = empty_marker, aes(x = pft, y = taxa),
             shape = 4, size = 3, color = "black", stroke = 0.8) +
  scale_size_continuous(range = c(2, 6), name = "Relative abundance") +
  scale_x_discrete(drop = FALSE) +
  facet_grid(. ~ temp_group, switch = "x", labeller = labeller(
    temp_group = function(x) paste0(x, "°C"))) +
  theme_test() +
  theme(
    panel.grid = element_blank(),
    panel.spacing.x = unit(0, "lines"),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.x = element_text(size = 13, color = "black", angle = 0),
    axis.text.y = element_text(size = 13, color = "black"),
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.x = element_text(size = 13, color = "black"),
    legend.title = element_text(size = 13, color = "black"),
    legend.text = element_text(size = 13, color = "black"))



#positive lfc_PFTA_TF1:WaterTemp
#the temperature–abundance slope is more positive in PFTA-detected fish than in undetected fish.
 

ggsave(
  filename = "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/PFTA_temp_taxa_interaction.svg",
  plot = bubble_plot_pfta,
  device = svglite::svglite,
  width = 13,
  height = 8,
  units = "in")
 



############################################################################################################ 
############ Supplementary Figure 5. Field gut and watern source tracking using FEAST    ###################
############################################################################################################ 

############ Use site not temperature as the groups ############ 

############ Field water samples ################## 

##Field metadata 
Field_metadata<-read.csv("Field_metadata.csv",header=T)
FEAST_field_metadata<-Field_metadata[,c(2,4,3)]
FEAST_field_metadata$Site<-as.factor(FEAST_field_metadata$Site)
summary(FEAST_field_metadata)

# Seperate into 4 FEAST based on sites
#####################
# Site: BP
FEAST_field_metadata_BP<-filter(FEAST_field_metadata,Site =="BP" )

## non rarefied data 
ASV_new<-read.csv("Unrarefied_ASV_field.csv", header=T,stringsAsFactors = FALSE)
merge<-merge(ASV_new,FEAST_field_metadata_BP, by.y="newID", by.x="SampleID")
FEAST_field_ASV_BP<-merge[, 1:1251]
FEAST_field_metadata_BP<-merge[, c(1, 1252:1253)]

FEAST_field_ASV_BP<-column_to_rownames(FEAST_field_ASV_BP, var="SampleID")

FEAST_field_metadata_BP <- FEAST_field_metadata_BP %>%
  mutate(
    SourceSink = ifelse(SampleType == "Gut", "sink", "source"),
    id = NA_integer_)

sink_rows <- which(FEAST_field_metadata_BP$SourceSink == "sink")
FEAST_field_metadata_BP$id[sink_rows] <- seq_along(sink_rows)

colnames(FEAST_field_metadata_BP)[colnames(FEAST_field_metadata_BP) == "SampleType"] <- "Env"
FEAST_field_metadata_BP<-column_to_rownames(FEAST_field_metadata_BP, var="SampleID")

class(FEAST_field_metadata_BP)
FEAST_field_ASV_BP<-as.matrix(FEAST_field_ASV_BP)
class(FEAST_field_ASV_BP)  #[1] "matrix" "array" 


FEAST_output_BP <- FEAST(C = FEAST_field_ASV_BP, metadata = FEAST_field_metadata_BP,
                         different_sources_flag = 0,
                         dir_path = "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis", 
                         outfile = "FEAST_BP")


#####################
# Site: BR
FEAST_field_metadata_BR<-filter(FEAST_field_metadata,Site =="BR" )

## non rarefied data 
ASV_new<-read.csv("Unrarefied_ASV_field.csv", header=T,stringsAsFactors = FALSE)
merge<-merge(ASV_new,FEAST_field_metadata_BR, by.y="newID", by.x="SampleID")
FEAST_field_ASV_BR<-merge[, 1:1251]
FEAST_field_metadata_BR<-merge[, c(1, 1252:1253)]

FEAST_field_ASV_BR<-column_to_rownames(FEAST_field_ASV_BR, var="SampleID")

FEAST_field_metadata_BR <- FEAST_field_metadata_BR %>%
  mutate(
    SourceSink = ifelse(SampleType == "Gut", "sink", "source"),
    id = NA_integer_)

sink_rows <- which(FEAST_field_metadata_BR$SourceSink == "sink")
FEAST_field_metadata_BR$id[sink_rows] <- seq_along(sink_rows)

colnames(FEAST_field_metadata_BR)[colnames(FEAST_field_metadata_BR) == "SampleType"] <- "Env"
FEAST_field_metadata_BR<-column_to_rownames(FEAST_field_metadata_BR, var="SampleID")

class(FEAST_field_metadata_BR)
FEAST_field_ASV_BR<-as.matrix(FEAST_field_ASV_BR)
class(FEAST_field_ASV_BR)  #[1] "matrix" "array" 


FEAST_output_BR<- FEAST(C = FEAST_field_ASV_BR, metadata = FEAST_field_metadata_BR,
                           different_sources_flag = 0,
                           dir_path = "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis", 
                           outfile = "FEAST_BR")


#####################
# Site: ST
FEAST_field_metadata_ST<-filter(FEAST_field_metadata, Site =="ST" )

## non rarefied data 
ASV_new<-read.csv("Unrarefied_ASV_field.csv", header=T,stringsAsFactors = FALSE)
merge<-merge(ASV_new,FEAST_field_metadata_ST, by.y="newID", by.x="SampleID")
FEAST_field_ASV_ST<-merge[, 1:1251]
FEAST_field_metadata_ST<-merge[, c(1, 1252:1253)]

FEAST_field_ASV_ST<-column_to_rownames(FEAST_field_ASV_ST, var="SampleID")



FEAST_field_metadata_ST <- FEAST_field_metadata_ST %>%
  mutate(
    SourceSink = ifelse(SampleType == "Gut", "sink", "source"),
    id = NA_integer_)

sink_rows <- which(FEAST_field_metadata_ST$SourceSink == "sink")
FEAST_field_metadata_ST$id[sink_rows] <- seq_along(sink_rows)

colnames(FEAST_field_metadata_ST)[colnames(FEAST_field_metadata_ST) == "SampleType"] <- "Env"
FEAST_field_metadata_ST<-column_to_rownames(FEAST_field_metadata_ST, var="SampleID")

class(FEAST_field_metadata_ST)
FEAST_field_ASV_ST<-as.matrix(FEAST_field_ASV_ST)
class(FEAST_field_ASV_ST)  #[1] "matrix" "array" 


FEAST_output_ST<- FEAST(C = FEAST_field_ASV_ST, metadata = FEAST_field_metadata_ST,
                          different_sources_flag = 0,
                          dir_path = "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis", 
                          outfile = "FEAST_ST")




#####################
# Site: WH
FEAST_field_metadata_WH<-filter(FEAST_field_metadata,Site =="WH" )

## non rarefied data 
ASV_new<-read.csv("Unrarefied_ASV_field.csv", header=T,stringsAsFactors = FALSE)
merge<-merge(ASV_new,FEAST_field_metadata_WH, by.y="newID", by.x="SampleID")
FEAST_field_ASV_WH<-merge[, 1:1251]
FEAST_field_metadata_WH<-merge[, c(1, 1252:1253)]

FEAST_field_ASV_WH<-column_to_rownames(FEAST_field_ASV_WH, var="SampleID")

FEAST_field_metadata_WH <- FEAST_field_metadata_WH %>%
  mutate(
    SourceSink = ifelse(SampleType == "Gut", "sink", "source"),
    id = NA_integer_)

sink_rows <- which(FEAST_field_metadata_WH$SourceSink == "sink")
FEAST_field_metadata_WH$id[sink_rows] <- seq_along(sink_rows)

colnames(FEAST_field_metadata_WH)[colnames(FEAST_field_metadata_WH) == "SampleType"] <- "Env"
FEAST_field_metadata_WH<-column_to_rownames(FEAST_field_metadata_WH, var="SampleID")

class(FEAST_field_metadata_WH)
FEAST_field_ASV_WH<-as.matrix(FEAST_field_ASV_WH)
class(FEAST_field_ASV_WH)  #[1] "matrix" "array" 


FEAST_output_WH<- FEAST(C = FEAST_field_ASV_WH, metadata = FEAST_field_metadata_WH,
                          different_sources_flag = 0,
                          dir_path = "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis", 
                          outfile = "FEAST_WH")




#Stacked barchart 

# 1. Combine the 4 separate FEAST outputs (each a matrix, since different_sources_flag = 0)
#    Adjust object names to match whatever you actually named each run
FEAST_output_WH <- read.table("FEAST_WH_source_contributions_matrix.txt") %>%
  rownames_to_column("Sink") %>% 
  mutate(Site = "WH")

FEAST_output_BP <- read.table("FEAST_BP_source_contributions_matrix.txt") %>%
  rownames_to_column("Sink") %>% 
  mutate(Site = "BP")

FEAST_output_ST <- read.table("FEAST_ST_source_contributions_matrix.txt") %>%
  rownames_to_column("Sink") %>% 
  mutate(Site = "ST")

FEAST_output_BR <-read.table("FEAST_BR_source_contributions_matrix.txt") %>%
  rownames_to_column("Sink") %>% 
  mutate(Site = "BR")
  
 
feast_all <- bind_rows(FEAST_output_WH, FEAST_output_BP, FEAST_output_ST, FEAST_output_BR)

feast_long <- feast_all %>%
  pivot_longer(cols = -c(Sink, Site), names_to = "Source", values_to = "Proportion") %>%
  filter(!is.na(Proportion))

build_panel <- function(data, site, palette) {
  d <- data %>% filter(Site == site)
  sources_here <- unique(d$Source)
  water_sources <- setdiff(sources_here, "Unknown")
  n_sources <- length(water_sources)
  
  cols <- setNames(
    c(brewer.pal(max(3, n_sources), palette)[1:n_sources], "#FF69B4"),
    c(water_sources, "Unknown")
  )
  
  display_labels <- setNames(
    c(paste("Water Sample", seq_along(water_sources)), "Unknown"),
    c(water_sources, "Unknown")
  )
  
  ggplot(d, aes(x = Sink, y = Proportion, fill = Source)) +
    geom_col() +
    scale_fill_manual(values = cols, labels = display_labels, name = "Source") +
    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    labs(title = site, x = NULL, y = "Source contribution") +
    theme_bw() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid = element_blank(),
      plot.title = element_text(hjust = 0.5)
    )
}


# Re-run exactly as before
p1 <- build_panel(feast_long, "BP", "Blues")
p2 <- build_panel(feast_long, "BR", "Purples")
p3 <- build_panel(feast_long, "ST", "Greens")
p4 <- build_panel(feast_long, "WH", "Oranges")

combined <- (p1 | p2) / (p3 | p4)

ggsave(
  filename = "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/FEAST_Field_Sites.svg",
  plot = combined,
  device = svglite::svglite,
  width = 9,
  height = 5,
  units = "in")


#water-source contribution differs across temperature groups I want to do this

water_contrib <- feast_long %>%
  mutate(SourceType = ifelse(Source == "Unknown", "Unknown", "Water")) %>%
  group_by(Sink, Site, SourceType) %>%
  summarise(Proportion = sum(Proportion), .groups = "drop") %>%
  filter(SourceType == "Water")

kruskal.test(Proportion ~ Site, data = water_contrib)  # p-value = 1.283e-06
dunn_result<-dunn.test(x = water_contrib$Proportion, g = factor(water_contrib$Site), method = "bh")

 
dunn_df <- data.frame(
  group1 = sub(" - .*", "", dunn_result$comparisons),
  group2 = sub(".* - ", "", dunn_result$comparisons),
  p.adj = dunn_result$P.adjusted) %>%
  filter(p.adj <= 0.1) %>%                                    # keep only significant comparisons
  mutate(y.position = max(water_contrib$Proportion) * seq(1.05, 1.3, length.out = n()))


water_contrib<-ggplot(water_contrib, aes(x = factor(Site), y = Proportion, fill = factor(Site))) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.7, size = 2) +
  scale_fill_manual(values = temp_colors)  +
  stat_pvalue_manual(dunn_df, label = "p.adj", tip.length = 0.01) +
  labs(x = "Gut microbiota", y = "Contribution of water microbiota (%)") +
  theme_bw() +
  theme(
    axis.title = element_text(size = 16, color = "black"),   # axis titles (x/y names)
    axis.text = element_text(size = 13, color = "black"),    # axis tick labels (values)
    panel.grid = element_blank(),
    legend.position = "none")


 
ggsave(
  filename = "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/FEAST_water_contrib_Field_Site.svg",
  plot = water_contrib,
  device = svglite::svglite,
  width = 6,
  height = 6,
  units = "in")


######################################
##Bray-Curtis dissimilarity panel C


##BP
Data.df<-vegdist(FEAST_field_ASV_BP,method="bray", binary=FALSE)
BC_matrix_BP <- as.matrix(Data.df)

BC_matrix_gut_water<-BC_matrix_BP[c(1:20),c(21,22)]

BP_BC_results <- data.frame(
  SampleID = rownames(BC_matrix_gut_water),
  Site = "BP",
  BC_Water1 = BC_matrix_gut_water[, 1],
  BC_Water2 = BC_matrix_gut_water[, 2],
  Mean_GutWater_BC = rowMeans(BC_matrix_gut_water))


##BR
Data.df<-vegdist(FEAST_field_ASV_BR,method="bray", binary=FALSE)
BC_matrix_BR <- as.matrix(Data.df)

BC_matrix_gut_water<-BC_matrix_BR[c(1:19),c(21,22)]

BR_BC_results <- data.frame(
  SampleID = rownames(BC_matrix_gut_water),
  Site = "BR",
  BC_Water1 = BC_matrix_gut_water[, 1],
  BC_Water2 = BC_matrix_gut_water[, 2],
  Mean_GutWater_BC = rowMeans(BC_matrix_gut_water))




##ST
Data.df<-vegdist(FEAST_field_ASV_ST,method="bray", binary=FALSE)
BC_matrix_ST <- as.matrix(Data.df)

BC_matrix_gut_water<-BC_matrix_ST[c(4:21),c(1:3)]

ST_BC_results <- data.frame(
  SampleID = rownames(BC_matrix_gut_water),
  Site = "ST",
  BC_Water1 = BC_matrix_gut_water[, 1],
  BC_Water2 = BC_matrix_gut_water[, 2],
  C_Water3 = BC_matrix_gut_water[, 3],
  Mean_GutWater_BC = rowMeans(BC_matrix_gut_water))



##WH
Data.df<-vegdist(FEAST_field_ASV_WH,method="bray", binary=FALSE)
BC_matrix_WH <- as.matrix(Data.df)

BC_matrix_gut_water<-BC_matrix_WH[c(4:21),c(1:3)]

WH_BC_results <- data.frame(
  SampleID = rownames(BC_matrix_gut_water),
  Site = "WH",
  BC_Water1 = BC_matrix_gut_water[, 1],
  BC_Water2 = BC_matrix_gut_water[, 2],
  C_Water3 = BC_matrix_gut_water[, 3],
  Mean_GutWater_BC = rowMeans(BC_matrix_gut_water))



Field_BC_results_df <- bind_rows(
  BR_BC_results,
  BP_BC_results,
  ST_BC_results,
  WH_BC_results
)



Field_BC_results_df$Site <- factor(
  Field_BC_results_df$Site,
  levels = c("BR", "BP", "ST", "WH"))



###Stats
kruskal.test(Mean_GutWater_BC ~ Site, data = Field_BC_results_df)  # p-value = 1.283e-06
dunn_result<-dunn.test(x = Field_BC_results_df$Mean_GutWater_BC, g = factor(Field_BC_results_df$Site), method = "bh")



dunn_df <- data.frame(
  group1 = sub(" - .*", "", dunn_result$comparisons),
  group2 = sub(".* - ", "", dunn_result$comparisons),
  p.adj = dunn_result$P.adjusted) %>%
  filter(p.adj <= 0.1) %>%                                    # keep only significant comparisons
  mutate(y.position = max(Field_BC_results_df$Mean_GutWater_BC) * seq(1.04, 1.01, length.out = n()))


BC_field_site<-ggplot(Field_BC_results_df, aes(x = factor(Site), y = Mean_GutWater_BC, fill = factor(Site))) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.7, size = 2) +
  scale_fill_manual(values = temp_colors)  +
  stat_pvalue_manual(dunn_df, label = "p.adj", tip.length = 0.01) +
  labs(x = NULL, y = "Mean gut-water Bray-Curtis dissimilarity") +
  theme_bw() +
  theme(
    axis.title = element_text(size = 16, color = "black"),   # axis titles (x/y names)
    axis.text = element_text(size = 13, color = "black"),    # axis tick labels (values)
    panel.grid = element_blank(),
    legend.position = "none")

BC_field_site


ggsave(
  filename = "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/FEAST_BC_field_site.svg",
  plot = BC_field_site,
  device = svglite::svglite,
  width = 6,
  height = 6,
  units = "in")


 




########################################################################################################################################################
############################## Figure 3 &  Sup table 9. Lab PFAS analysis  ########################################################################################
########################################################################################################################################################

####################################
############## Lab  data  ##########
####################################

#Lab data
Lab_ASV<-read.csv("Lab_ASV_table.csv",header=T)  #109 
Lab_ASV$sample_type<-as.factor(Lab_ASV$sample_type)
summary(Lab_ASV$sample_type) #82 gut samples, 27 water samples

Lab_metadata_guts<-read.csv("Lab_metadata_guts.csv",header=T)  #82 gut samples, 
merge<-merge(Lab_metadata_guts,Lab_ASV, by = "sampleid_single")
Lab_ASV<-merge[,c(1, 15:534)]
all(Lab_metadata_guts$sampleid_single  == Lab_ASV$sampleid_single) #TRUE

Lab_metadata_guts$sampleid_single<-as.character(Lab_metadata_guts$sampleid_single)

all(Lab_metadata_guts$sampleid_single == Lab_ASV$sampleid_single) #TRUE


## Alpha diversity
## Observed Richness and Shannon
Lab_metadata_guts<-column_to_rownames(Lab_metadata_guts, var="sampleid_single")
Lab_ASV_alpha<-column_to_rownames(Lab_ASV, var="sampleid_single")
t_Lab_ASV_alpha<-t(Lab_ASV_alpha)
Lab_ASV_alpha<-otu_table(t_Lab_ASV_alpha, taxa_are_rows=TRUE)

Lab_phyloseq_alpha<-phyloseq(otu_table(Lab_ASV_alpha),sample_data(Lab_metadata_guts))
Lab_alpha_index<-estimate_richness(Lab_phyloseq_alpha, measures=c("Observed","Shannon"))

Lab_alpha_index<-rownames_to_column(Lab_alpha_index, var="sampleid_single")
Lab_alpha_index$sampleid_single <- sub("^X", "", Lab_alpha_index$sampleid_single)

Lab_metadata_guts<-rownames_to_column(Lab_metadata_guts, var="sampleid_single")
Lab_metadata_alpha<-merge(Lab_metadata_guts, Lab_alpha_index, by="sampleid_single")

Lab_metadata_alpha$Sex <-as.factor(Lab_metadata_alpha$Sex)
Lab_metadata_alpha$Treatment <-as.factor(Lab_metadata_alpha$Treatment)
Lab_metadata_alpha$Temperature<-as.factor(Lab_metadata_alpha$Temperature)



# Analysis using both clean and PFAS-exposed fish 
summary(Lab_metadata_alpha)

Lab_metadata_alpha$Evenness <- Lab_metadata_alpha$Shannon / log(Lab_metadata_alpha$Observed)

Lab_metadata_guts$Temperature<-as.factor(Lab_metadata_guts$Temperature) #factor
Lab_metadata_guts$Treatment<-as.factor(Lab_metadata_guts$Treatment)
Lab_metadata_guts$Sex<-as.factor(Lab_metadata_guts$Sex)
Lab_metadata_guts$Mass
Lab_metadata_guts$Aquarium.ID<-as.factor(Lab_metadata_guts$Aquarium.ID)

### Alpha diversity
Lab_obs <- lmer(Observed ~ Sex +Mass + Treatment*Temperature + (1 | Aquarium.ID), data = Lab_metadata_alpha)
summary(Lab_obs)
car::Anova(Lab_obs,type = 2)

Lab_shan <- lmer(Shannon ~ Sex+Mass + Treatment*Temperature + (1 | Aquarium.ID), data = Lab_metadata_alpha)
summary(Lab_shan)
car::Anova(Lab_shan,type = 2)

Lab_even <- lmer(Evenness ~ Sex+Mass + Treatment*Temperature + (1 | Aquarium.ID), data = Lab_metadata_alpha)
summary(Lab_even)
car::Anova(Lab_even,type = 2)

#Beta diversity
merge<-merge(Lab_ASV, Lab_metadata_alpha, by="sampleid_single")
Lab_ASV <- merge[,c(1:521)]
Lab_metadata_alpha<- merge[,c(1, 522:536)]

Lab_metadata_alpha$sampleid_single
Lab_ASV$sampleid_single


###Sorensen
Data.Dist_Sor<-vegdist(Lab_ASV[,-1],method="bray", binary=TRUE)

adonis2(Data.Dist_Sor ~ Sex+Mass + Treatment*Temperature,
        strata = Lab_metadata_alpha$Aquarium.ID,
        data = Lab_metadata_alpha,
        permutations = 9999,
        by = "terms")



###Bray-Curtis
Data.Dist_BC<-vegdist(Lab_ASV[,-1],method="bray", binary=FALSE)

adonis2(Data.Dist_BC ~ Sex +Mass + Treatment*Temperature,
        strata = Lab_metadata_alpha$Aquarium.ID,
        data = Lab_metadata_alpha,
        permutations = 9999,
        by = "terms")





############
### PFOS ####
############
# Analysis using only PFAS-exposed fish#

Lab_metadata_alpha$LogPFOS <- log10(Lab_metadata_alpha$PFOS.)
Lab_PFAS <- subset(Lab_metadata_alpha,  Treatment == "PFAS")

Lab_PFAS$Temperature
Lab_PFAS$Aquarium.ID<-as.factor(Lab_PFAS$Aquarium.ID)
Lab_PFAS$Sex

### Alpha diversity

##########
##Observed richness
Lab_obs_PFOS <- lmer(Observed ~ Sex +Mass  +Temperature * LogPFOS   + (1 | Aquarium.ID), data = Lab_PFAS)
summary(Lab_obs_PFOS)
car::Anova(Lab_obs_PFOS,type = 2)

emtrends(Lab_obs_PFOS  , ~ Temperature, var = "LogPFOS")  #water temperature is a categorical variable
 
##Visualizaition
Lab_PFAS$Log10_PFOS <- log10(Lab_PFAS$PFOS.)  # no constant needed — all values > 0

#Model-predicted values
pfos_range <- range(Lab_PFAS$Log10_PFOS, na.rm = TRUE)

pfos_seq <- seq(
  pfos_range[1],
  pfos_range[2],
  length.out = 100)


ge <- ggpredict(
  Lab_obs_PFOS,
  terms = c(
    paste0("LogPFOS [", paste(seq(min(Lab_PFAS$LogPFOS), max(Lab_PFAS$LogPFOS), length.out = 50), collapse = ","), "]"),
    "Temperature"))

ge_df <- as.data.frame(ge)
colnames(ge_df)[colnames(ge_df) == "x"]     <- "Log10_PFOS"
colnames(ge_df)[colnames(ge_df) == "group"] <- "temp_group"
ge_df$temp_group <- factor(ge_df$temp_group, levels = c("24","26","28.5"))

 
#Plot
range(ge_df$Log10_PFOS)
log_breaks <- c(2.0,2.2,2.4,2.6,2.8,3.0,3.2,3.4)

 

PFOS_lab_obs <- ggplot() +
  geom_ribbon(data = ge_df, aes(x = Log10_PFOS, ymin = conf.low, ymax = conf.high, fill = temp_group),
              alpha = 0.2, color = NA) +
  geom_line(data = ge_df, aes(x = Log10_PFOS, y = predicted, color = temp_group), linewidth = 1) +
  geom_point(
    data = Lab_PFAS,
    aes(x = LogPFOS, y = Observed, fill = Temperature),
    shape = 21,
    size = 10,
    color = "black",
    stroke = 0.35,
    alpha = 0.8)+
  scale_color_manual(values = c("24" = "#F18040", "26" = "#0072B2", "28.5" = "#8CD0C3")) + 
  scale_fill_manual(values = c("24" = "#F18040", "26" = "#0072B2","28.5" = "#8CD0C3"))+
  scale_x_continuous(breaks = log_breaks) +
  labs(x = "Log PFOS (ng/g)", y = "Observed richness",title = "A",
       color = "Water\ntemperature (°C)", fill = "Water\ntemperature (°C)") +
  theme(
    legend.title = element_text( size = 23),
    legend.text = element_text( size = 22),
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    guides(fill = guide_legend(override.aes = list(size = 1))),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    axis.title = element_text(color = 'black', size = 28),
    axis.text = element_text(colour = 'black', size = 25),
    axis.ticks = element_line(color = 'black'),
    axis.ticks.length = unit(0.4, "lines"),
    plot.title = element_text(hjust = 0,size = 40,face = "bold" ),
    legend.key.spacing.y = unit(0.4, "cm"),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text.y = element_text(color = "black",size = 25,angle = 90,hjust = 0.5))+
  guides(
    fill = guide_legend(
      override.aes = list(
        size = 4.3,
        alpha = 0.65,
        shape = 21)))



############
#Shannon
Lab_shan_PFOS <- lmer(Shannon ~ Sex+Mass + Temperature * LogPFOS  + (1 | Aquarium.ID), data = Lab_PFAS)
summary(Lab_shan_PFOS)
car::Anova(Lab_shan_PFOS,type = 2)

emtrends(Lab_shan_PFOS  , ~ Temperature, var = "LogPFOS")  #water temperature is a categorical variable

##Visualizaition
Lab_PFAS$Log10_PFOS <- log10(Lab_PFAS$PFOS.)  # no constant needed — all values > 0

#Model-predicted values
pfos_range <- range(Lab_PFAS$Log10_PFOS, na.rm = TRUE)

pfos_seq <- seq(
  pfos_range[1],
  pfos_range[2],
  length.out = 100)


ge <- ggpredict(
  Lab_shan_PFOS,
  terms = c(
    paste0("LogPFOS [", paste(seq(min(Lab_PFAS$LogPFOS), max(Lab_PFAS$LogPFOS), length.out = 50), collapse = ","), "]"),
    "Temperature"))

ge_df <- as.data.frame(ge)
colnames(ge_df)[colnames(ge_df) == "x"]     <- "Log10_PFOS"
colnames(ge_df)[colnames(ge_df) == "group"] <- "temp_group"
ge_df$temp_group <- factor(ge_df$temp_group, levels = c("24","26","28.5"))


#Plot
range(ge_df$Log10_PFOS)
log_breaks <- c(2.0,2.2,2.4,2.6,2.8,3.0,3.2,3.4)



PFOS_lab_shan <- ggplot() +
  geom_ribbon(data = ge_df, aes(x = Log10_PFOS, ymin = conf.low, ymax = conf.high, fill = temp_group),
              alpha = 0.2, color = NA) +
  geom_line(data = ge_df, aes(x = Log10_PFOS, y = predicted, color = temp_group), linewidth = 1) +
  geom_point(
    data = Lab_PFAS,
    aes(x = LogPFOS, y = Shannon, fill = Temperature),
    shape = 21,
    size = 10,
    color = "black",
    stroke = 0.35,
    alpha = 0.8)+
  scale_color_manual(values = c("24" = "#F18040", "26" = "#0072B2", "28.5" = "#8CD0C3")) + 
  scale_fill_manual(values = c("24" = "#F18040", "26" = "#0072B2","28.5" = "#8CD0C3"))+
  scale_x_continuous(breaks = log_breaks) +
  labs(x = "Log PFOS (ng/g)", y = "Shannon index",title = "B",
       color = "Water\ntemperature (°C)", fill = "Water\ntemperature (°C)") +
  theme(
    legend.title = element_text( size = 23),
    legend.text = element_text( size = 22),
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    guides(fill = guide_legend(override.aes = list(size = 1))),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    axis.title = element_text(color = 'black', size = 28),
    axis.text = element_text(colour = 'black', size = 25),
    axis.ticks = element_line(color = 'black'),
    axis.ticks.length = unit(0.4, "lines"),
    plot.title = element_text(hjust = 0,size = 40,face = "bold" ),
    legend.key.spacing.y = unit(0.4, "cm"),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text.y = element_text(color = "black",size = 25,angle = 90,hjust = 0.5))+
  guides(
    fill = guide_legend(
      override.aes = list(
        size = 4.3,
        alpha = 0.65,
        shape = 21)))



###########
### Evenness 
Lab_even_PFOS <- lmer(Evenness ~ Sex+Mass + Temperature * LogPFOS  + (1 | Aquarium.ID), data = Lab_PFAS)
summary(Lab_even_PFOS)
car::Anova(Lab_even_PFOS,type = 2)


emtrends(Lab_even_PFOS , ~ Temperature, var = "LogPFOS")  #water temperature is a categorical variable

##Visualizaition
Lab_PFAS$Log10_PFOS <- log10(Lab_PFAS$PFOS.)  # no constant needed — all values > 0

#Model-predicted values
pfos_range <- range(Lab_PFAS$Log10_PFOS, na.rm = TRUE)

pfos_seq <- seq(
  pfos_range[1],
  pfos_range[2],
  length.out = 100)


ge <- ggpredict(
  Lab_even_PFOS,
  terms = c(
    paste0("LogPFOS [", paste(seq(min(Lab_PFAS$LogPFOS), max(Lab_PFAS$LogPFOS), length.out = 50), collapse = ","), "]"),
    "Temperature"))

ge_df <- as.data.frame(ge)
colnames(ge_df)[colnames(ge_df) == "x"]     <- "Log10_PFOS"
colnames(ge_df)[colnames(ge_df) == "group"] <- "temp_group"
ge_df$temp_group <- factor(ge_df$temp_group, levels = c("24","26","28.5"))


#Plot
range(ge_df$Log10_PFOS)
log_breaks <- c(2.0,2.2,2.4,2.6,2.8,3.0,3.2,3.4)



PFOS_lab_even <- ggplot() +
  geom_ribbon(data = ge_df, aes(x = Log10_PFOS, ymin = conf.low, ymax = conf.high, fill = temp_group),
              alpha = 0.2, color = NA) +
  geom_line(data = ge_df, aes(x = Log10_PFOS, y = predicted, color = temp_group), linewidth = 1) +
  geom_point(
    data = Lab_PFAS,
    aes(x = LogPFOS, y = Evenness, fill = Temperature),
    shape = 21,
    size = 10,
    color = "black",
    stroke = 0.35,
    alpha = 0.8)+
  scale_color_manual(values = c("24" = "#F18040", "26" = "#0072B2", "28.5" = "#8CD0C3")) + 
  scale_fill_manual(values = c("24" = "#F18040", "26" = "#0072B2","28.5" = "#8CD0C3"))+
  scale_x_continuous(breaks = log_breaks) +
  labs(x = "Log PFOS (ng/g)", y = "Pielou's evennes",title = "C",
       color = "Water\ntemperature (°C)", fill = "Water\ntemperature (°C)") +
  theme(
    legend.title = element_text( size = 23),
    legend.text = element_text( size = 22),
    panel.grid.major = element_blank(), panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    guides(fill = guide_legend(override.aes = list(size = 1))),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    axis.title = element_text(color = 'black', size = 28),
    axis.text = element_text(colour = 'black', size = 25),
    axis.ticks = element_line(color = 'black'),
    axis.ticks.length = unit(0.4, "lines"),
    plot.title = element_text(hjust = 0,size = 40,face = "bold" ),
    legend.key.spacing.y = unit(0.4, "cm"),
    axis.title.y = element_text(margin = margin(r = 10)),
    axis.text.y = element_text(color = "black",size = 25,angle = 90,hjust = 0.5))+
  guides(
    fill = guide_legend(
      override.aes = list(
        size = 4.3,
        alpha = 0.65,
        shape = 21)))



combined_fig <- (PFOS_lab_obs + PFOS_lab_shan + PFOS_lab_even) +
  plot_layout(ncol = 3, guides = "collect") &
  theme(legend.position = "right")

ggsave("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/Figures/lab_PFOS_temp_alpha_diversity_combined.png", combined_fig,
       width = 24, height = 8, dpi = 400, bg = "white")







#Beta diversity
merge<-merge(Lab_ASV, Lab_PFAS, by="sampleid_single")
Lab_ASV_PFAS <- merge[,c(1:521)]
Lab_PFAS<- merge[,c(1, 522:536)]


###Sorensen

Data.Dist_Sor<-vegdist(Lab_ASV_PFAS[,-1],method="bray", binary=TRUE)

adonis2(Data.Dist_Sor ~ Sex+Mass + Temperature * LogPFOS,
        strata = Lab_PFAS$Aquarium.ID,
        data = Lab_PFAS,
        permutations = 9999,
        by = "terms")


###Bray-Curtis
Data.Dist_BC<-vegdist(Lab_ASV_PFAS[,-1],method="bray", binary=FALSE)

adonis2(Data.Dist_BC ~ Sex +Mass + Temperature * LogPFOS,
        strata = Lab_PFAS$Aquarium.ID,
        data = Lab_PFAS,
        permutations = 9999,
        by = "terms")


############
### PFOA ####
############
Lab_PFAS$LogPFOA <- log10(Lab_PFAS$PFOA)

### Alpha diversity
Lab_obs_PFOA <- lmer(Observed ~ Sex +Mass  +Temperature * LogPFOA   + (1 | Aquarium.ID), data = Lab_PFAS)
summary(Lab_obs_PFOA)
car::Anova(Lab_obs_PFOA,type = 2)


Lab_shan_PFOA <- lmer(Shannon ~ Sex+Mass + Temperature * LogPFOA  + (1 | Aquarium.ID), data = Lab_PFAS)
summary(Lab_shan_PFOA)
car::Anova(Lab_shan_PFOA,type = 2)

Lab_even_PFOA <- lmer(Evenness ~ Sex+Mass + Temperature * LogPFOA  + (1 | Aquarium.ID), data = Lab_PFAS)
summary(Lab_even_PFOA)
car::Anova(Lab_even_PFOA,type = 2)


#Beta diversity
 
###Sorensen

Data.Dist_Sor<-vegdist(Lab_ASV_PFAS[,-1],method="bray", binary=TRUE)

adonis2(Data.Dist_Sor ~ Sex+Mass + Temperature * LogPFOA,
        strata = Lab_PFAS$Aquarium.ID,
        data = Lab_PFAS,
        permutations = 9999,
        by = "terms")



###Bray-Curtis
Data.Dist_BC<-vegdist(Lab_ASV_PFAS[,-1],method="bray", binary=FALSE)

adonis2(Data.Dist_BC ~ Sex +Mass + Temperature * LogPFOA,
        strata = Lab_PFAS$Aquarium.ID,
        data = Lab_PFAS,
        permutations = 9999,
        by = "terms")




############
###SumPFAS####
############
Lab_PFAS$LogsumPFAS <- log10(Lab_PFAS$TOTAL..)

### Alpha diversity
Lab_obs_LogsumPFAS <- lmer(Observed ~ Sex +Mass  +Temperature * LogsumPFAS  + (1 | Aquarium.ID), data = Lab_PFAS)
summary(Lab_obs_LogsumPFAS)
car::Anova(Lab_obs_LogsumPFAS,type = 2)


Lab_shan_LogsumPFAS <- lmer(Shannon ~ Sex+Mass + Temperature * LogsumPFAS  + (1 | Aquarium.ID), data = Lab_PFAS)
summary(Lab_shan_LogsumPFAS)
car::Anova(Lab_shan_LogsumPFAS,type = 2)

Lab_even_LogsumPFAS <- lmer(Evenness ~ Sex+Mass + Temperature * LogsumPFAS  + (1 | Aquarium.ID), data = Lab_PFAS)
summary(Lab_even_LogsumPFAS)
car::Anova(Lab_even_LogsumPFAS,type = 2)

#Beta diversity

###Sorensen
Data.Dist_Sor<-vegdist(Lab_ASV_PFAS[,-1],method="bray", binary=TRUE)

adonis2(Data.Dist_Sor ~ Sex+Mass + Temperature * LogsumPFAS,
        strata = Lab_PFAS$Aquarium.ID,
        data = Lab_PFAS,
        permutations = 9999,
        by = "terms")



###Bray-Curtis
Data.Dist_BC<-vegdist(Lab_ASV_PFAS[,-1],method="bray", binary=FALSE)

adonis2(Data.Dist_BC ~ Sex +Mass + Temperature * LogsumPFAS,
        strata = Lab_PFAS$Aquarium.ID,
        data = Lab_PFAS,
        permutations = 9999,
        by = "terms")



############################################################################################################ 
####################### Sup Figure 11 . Lab data treatment and temperature ##########################################  
############################################################################################################ 

#Lab data
Lab_ASV<-read.csv("Lab_ASV_table.csv",header=T)  #109 
Lab_ASV$sample_type<-as.factor(Lab_ASV$sample_type)
summary(Lab_ASV$sample_type) #82 gut samples, 27 water samples

Lab_metadata_guts<-read.csv("Lab_metadata_guts.csv",header=T)  #82 gut samples, 
merge<-merge(Lab_metadata_guts,Lab_ASV, by = "sampleid_single")
Lab_ASV<-merge[,c(1, 15:534)]
all(Lab_metadata_guts$sampleid_single  == Lab_ASV$sampleid_single) #TRUE

Lab_metadata_guts$sampleid_single<-as.character(Lab_metadata_guts$sampleid_single)

all(Lab_metadata_guts$sampleid_single == Lab_ASV$sampleid_single) #TRUE


## Alpha diversity
## Observed Richness and Shannon
Lab_metadata_guts<-column_to_rownames(Lab_metadata_guts, var="sampleid_single")
Lab_ASV_alpha<-column_to_rownames(Lab_ASV, var="sampleid_single")
t_Lab_ASV_alpha<-t(Lab_ASV_alpha)
Lab_ASV_alpha<-otu_table(t_Lab_ASV_alpha, taxa_are_rows=TRUE)

Lab_phyloseq_alpha<-phyloseq(otu_table(Lab_ASV_alpha),sample_data(Lab_metadata_guts))
Lab_alpha_index<-estimate_richness(Lab_phyloseq_alpha, measures=c("Observed","Shannon"))

Lab_alpha_index<-rownames_to_column(Lab_alpha_index, var="sampleid_single")
Lab_alpha_index$sampleid_single <- sub("^X", "", Lab_alpha_index$sampleid_single)

Lab_metadata_guts<-rownames_to_column(Lab_metadata_guts, var="sampleid_single")
Lab_metadata_alpha<-merge(Lab_metadata_guts, Lab_alpha_index, by="sampleid_single")

Lab_metadata_alpha$Sex <-as.factor(Lab_metadata_alpha$Sex)
Lab_metadata_alpha$Treatment <-as.factor(Lab_metadata_alpha$Treatment)
Lab_metadata_alpha$Temperature<-as.factor(Lab_metadata_alpha$Temperature)



# Analysis using both clean and PFAS-exposed fish 
summary(Lab_metadata_alpha)

Lab_metadata_alpha$Evenness <- Lab_metadata_alpha$Shannon / log(Lab_metadata_alpha$Observed)


### Alpha diversity
Lab_obs <- lmer(Observed ~ Sex +Mass + Treatment*Temperature + (1 | Aquarium.ID), data = Lab_metadata_alpha)
summary(Lab_obs)
car::Anova(Lab_obs,type = 2)


Lab_shan <- lmer(Shannon ~ Sex+Mass + Treatment*Temperature + (1 | Aquarium.ID), data = Lab_metadata_alpha)
summary(Lab_shan)
car::Anova(Lab_shan,type = 2)

##############################################
## treatment and gut microbiota visual

means_se_trt_Observed <- Lab_metadata_alpha %>%
  group_by(Treatment) %>%
  summarise(mean_val = mean(Observed, na.rm = TRUE),
            se_val = std.error(Observed))

means_se_trt_Shannon <- Lab_metadata_alpha%>%
  group_by(Treatment) %>%
  summarise(mean_val = mean(Shannon, na.rm = TRUE),
            se_val = std.error(Shannon))


#observed
stripchart(Observed ~ Treatment , data = Lab_metadata_alpha,
           method = "jitter", pch = 16, col =c("#E79F00", "#0072B2"),
           vertical = TRUE, jitter = 0.15,cex.lab=2,cex =2.5,cex.axis=2, 
           xlim = c(0.6, 2.4), ylim = c(10, max(Lab_metadata_alpha$Observed)),
           xaxt = "n", ylab = "Observed richness")

axis(1, at = 1:2, labels = c("Clean","PFAS"), cex.axis = 2)
title(main = "A", cex.main=3,line=0.6,adj = 0)
points(1:2, means_se_trt_Observed$mean_val, pch = 16, col = "black", cex = 2.5)
arrows(1:2, means_se_trt_Observed$mean_val - means_se_trt_Observed$se_val,
       1:2, means_se_trt_Observed$mean_val + means_se_trt_Observed$se_val,
       angle = 90, code = 2, length = 0, col = "black", lwd = 2) 

p1 <- recordPlot()

#shannon
stripchart(Shannon ~ Treatment , data = Lab_metadata_alpha,
           method = "jitter", pch = 16, col = c("#E79F00", "#0072B2"),
           vertical = TRUE, jitter = 0.15,cex.lab=2,cex =2.5,cex.axis=2, 
           xlim = c(0.6, 2.4), ylim = c(0.4, max(Lab_metadata_alpha$Shannon)),
           xaxt = "n", ylab = "Shannon index")

axis(1, at = 1:2, labels = c("Clean","PFAS"), cex.axis = 2)
title(main = "B", cex.main=3,line=0.6,adj = 0)
points(1:2, means_se_trt_Shannon$mean_val, pch = 16, col = "black", cex = 2.5)
arrows(1:2, means_se_trt_Shannon$mean_val - means_se_trt_Shannon$se_val,
       1:2, means_se_trt_Shannon$mean_val + means_se_trt_Shannon$se_val,
       angle = 90, code = 2, length = 0, col = "black", lwd = 2) 

p2<- recordPlot()



#Beta diversity
merge<-merge(Lab_ASV, Lab_metadata_alpha, by="sampleid_single")
Lab_ASV <- merge[,c(1:521)]
Lab_metadata_alpha<- merge[,c(1, 522:536)]

Lab_metadata_alpha$sampleid_single
Lab_ASV$sampleid_single


###Sorensen
Data.Dist_Sor<-vegdist(Lab_ASV[,-1],method="bray", binary=TRUE)

adonis2(Data.Dist_Sor ~ Sex+Mass + Treatment*Temperature,
        strata = Lab_metadata_alpha$Aquarium.ID,
        data = Lab_metadata_alpha,
        permutations = 9999,
        by = "terms")



###Bray-Curtis
Data.Dist_BC<-vegdist(Lab_ASV[,-1],method="bray", binary=FALSE)

adonis2(Data.Dist_BC ~ Sex +Mass + Treatment*Temperature,
        strata = Lab_metadata_alpha$Aquarium.ID,
        data = Lab_metadata_alpha,
        permutations = 9999,
        by = "terms")



Sor<-Sor.bray.pcoa(Lab_ASV[,-1],Dim=2,Color=Lab_metadata_alpha$Treatment,binary=TRUE)
Color<-ifelse(grepl("Clean",Lab_metadata_alpha$Treatment), "#E79F00","#0072B2")

plot(Sor,col=1, pch=21,xlim=c(-.43,.3),ylim=c(-0.3,.38),xlab="PC1 (20.58%)",ylab="PC2 (16.89%)",bg=Color, cex=2.5, cex.lab = 2,cex.axis=2)
ordiellipse(Sor,Lab_metadata_alpha$Treatment,col=c("#E79F00","#0072B2"),lwd=3)
legend(-0.45,0.2,c("Clean","PFAS"), pch=21,col=1,pt.bg=c("#E79F00","#0072B2"),cex=1)
title(main = "C", cex.main=3,line=0.6,adj = 0)

p3<- recordPlot()

Bray<-Sor.bray.pcoa(Lab_ASV[,-1],Dim=2,Color=Lab_metadata_alpha$Treatment,binary=FALSE)
Color<-ifelse(grepl("Clean",Lab_metadata_alpha$Treatment), "#E79F00","#0072B2")

plot(Bray,col=1, pch=21,xlim=c(-.45,.5),ylim=c(-.38,.23),xlab="PC1 (47.07%)",ylab="PC2 (15.38%)",bg=Color, cex=2.5, cex.lab = 2,cex.axis=2)
ordiellipse(Bray,Lab_metadata_alpha$Treatment,col=c("#E79F00","#0072B2"),lwd=3)
legend(-0.4,-0.28,c("Clean","PFAS"), pch=21,col=1,pt.bg=c("#E79F00","#0072B2"),cex=1)
title(main = "D", cex.main=3,line=0.6,adj = 0)
p4<- recordPlot()


##############################################
## Temperature and gut microbiota visual

means_se_temp_Observed <- Lab_metadata_alpha %>%
  group_by(Temperature) %>%
  summarise(mean_val = mean(Observed, na.rm = TRUE),
            se_val = std.error(Observed))

means_se_temp_Shannon <- Lab_metadata_alpha %>%
  group_by(Temperature) %>%
  summarise(mean_val = mean(Shannon, na.rm = TRUE),
            se_val = std.error(Shannon))


#observed
stripchart(Observed ~ Temperature , data = Lab_metadata_alpha,
           method = "jitter", pch = 16,col = c("#66c5cc", "#f6cf71","#f89c74"),
           vertical = TRUE, jitter = 0.15,cex.lab=2,cex =2.5,cex.axis=2, 
           xlim = c(0.6, 3.4), ylim = c(10, max(Lab_metadata_alpha$Observed)),
           xaxt = "n", ylab = "Observed richness")

axis(1, at = 1:3, labels = c("24°C","26°C","28.5°C"), cex.axis = 2)
title(main = "E", cex.main=3,line=0.6,adj = 0)
points(1:3, means_se_temp_Observed$mean_val, pch = 16, col = "black", cex = 2.5)
arrows(1:3, means_se_temp_Observed$mean_val - means_se_temp_Observed$se_val,
       1:3, means_se_temp_Observed$mean_val + means_se_temp_Observed$se_val,
       angle = 90, code = 2, length = 0, col = "black", lwd = 2) 

p5<- recordPlot()

#shannon
stripchart(Shannon ~ Temperature , data = Lab_metadata_alpha,
           method = "jitter", pch = 16, col = c("#66c5cc", "#f6cf71","#f89c74"),
           vertical = TRUE, jitter = 0.15,cex.lab=2,cex =2.5,cex.axis=2, 
           xlim = c(0.6, 3.4), ylim = c(0.4, max(Lab_metadata_alpha$Shannon)),
           xaxt = "n", ylab = "Shannon index")

axis(1, at = 1:3, labels = c("24°C","26°C","28.5°C"), cex.axis = 2)
title(main = "F", cex.main=3,line=0.6,adj = 0)
points(1:3, means_se_temp_Shannon$mean_val, pch = 16, col = "black", cex = 2.5)
arrows(1:3, means_se_temp_Shannon$mean_val - means_se_temp_Shannon$se_val,
       1:3, means_se_temp_Shannon$mean_val + means_se_temp_Shannon$se_val,
       angle = 90, code = 2, length = 0, col = "black", lwd = 2) 

p6<- recordPlot()



Sor_temp<-Sor.bray.pcoa(Lab_ASV[,-1],Dim=2,Color=Lab_metadata_alpha$Temperature,binary=TRUE)
Color_temp<-ifelse(grepl("24", Lab_metadata_alpha$Temperature),"#66c5cc", 
                   ifelse(grepl("26", Lab_metadata_alpha$Temperature),"#f6cf71","#f89c74"))

plot(Sor_temp,col=1, pch=21,xlim=c(-.43,.3),ylim=c(-0.3,.38), xlab="PC1 (20.58%)",ylab="PC2 (16.89%)",bg=Color_temp, cex=2.5, cex.lab = 2,cex.axis=2)
ordiellipse(Sor,Lab_metadata_alpha$Temperature,col=c("#66c5cc", "#f6cf71","#f89c74"),lwd=3)
legend(-0.4,0.35,c("24°C","26°C","28.5°C"), pch=21,col=1,pt.bg=c("#66c5cc", "#f6cf71","#f89c74"),cex=1.2)
title(main = "G", cex.main=3,line=0.6,adj = 0)
p7<- recordPlot()


Bray_temp<-Sor.bray.pcoa(Lab_ASV[,-1],Dim=2,Color=Lab_metadata_alpha$Temperature,binary=FALSE)

plot(Bray_temp,col=1, pch=21,xlim=c(-.45,.5),ylim=c(-.38,.23),xlab="PC1 (47.07%)",ylab="PC2 (15.38%)",bg=Color_temp, cex=2.5, cex.lab = 2,cex.axis=2)
ordiellipse(Bray,Lab_metadata_alpha$Temperature,col=c("#66c5cc", "#f6cf71","#f89c74"),lwd=3)
legend(-0.4,-0.23,c("24°C","26°C","28.5°C"), pch=21,col=1,pt.bg=c("#66c5cc", "#f6cf71","#f89c74"),cex=1.2)
title(main = "H", cex.main=3,line=0.6,adj = 0)
p8<- recordPlot()




png("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/Figures/Alpha_Beta_Gut_Microbiota_tempertature_trtment.png",res=300, height=8, width=15, units="in")
par(mfrow = c(2,4),oma = c(3,1,0,0) + 0.1,mar = c(4.3,4.4,2.5,1) + 0.1)


#observed
stripchart(Observed ~ Treatment , data = Lab_metadata_alpha,
           method = "jitter", pch = 16, col =c("#E79F00", "#0072B2"),
           vertical = TRUE, jitter = 0.15,cex.lab=2,cex =2.5,cex.axis=2, 
           xlim = c(0.6, 2.4), ylim = c(10, max(Lab_metadata_alpha$Observed)),
           xaxt = "n", ylab = "Observed richness")

axis(1, at = 1:2, labels = c("Clean","PFAS"), cex.axis = 2)
title(main = "A", cex.main=3,line=0.6,adj = 0)
points(1:2, means_se_trt_Observed$mean_val, pch = 16, col = "black", cex = 2.5)
arrows(1:2, means_se_trt_Observed$mean_val - means_se_trt_Observed$se_val,
       1:2, means_se_trt_Observed$mean_val + means_se_trt_Observed$se_val,
       angle = 90, code = 2, length = 0, col = "black", lwd = 2) 
 

#shannon
stripchart(Shannon ~ Treatment , data = Lab_metadata_alpha,
           method = "jitter", pch = 16, col = c("#E79F00", "#0072B2"),
           vertical = TRUE, jitter = 0.15,cex.lab=2,cex =2.5,cex.axis=2, 
           xlim = c(0.6, 2.4), ylim = c(0.4, max(Lab_metadata_alpha$Shannon)),
           xaxt = "n", ylab = "Shannon index")

axis(1, at = 1:2, labels = c("Clean","PFAS"), cex.axis = 2)
title(main = "B", cex.main=3,line=0.6,adj = 0)
points(1:2, means_se_trt_Shannon$mean_val, pch = 16, col = "black", cex = 2.5)
arrows(1:2, means_se_trt_Shannon$mean_val - means_se_trt_Shannon$se_val,
       1:2, means_se_trt_Shannon$mean_val + means_se_trt_Shannon$se_val,
       angle = 90, code = 2, length = 0, col = "black", lwd = 2) 

 

Color<-ifelse(grepl("Clean",Lab_metadata_alpha$Treatment), "#E79F00","#0072B2")

plot(Sor,col=1, pch=21,xlim=c(-.43,.3),ylim=c(-0.3,.38),xlab="PC1 (20.58%)",ylab="PC2 (16.89%)",bg=Color, cex=2.5, cex.lab = 2,cex.axis=2)
ordiellipse(Sor,Lab_metadata_alpha$Treatment,col=c("#E79F00","#0072B2"),lwd=3)
legend(-0.42,0.39,c("Clean","PFAS"), pch=21,col=1,pt.bg=c("#E79F00","#0072B2"),cex=1)
title(main = "C", cex.main=3,line=0.6,adj = 0)

plot(Bray,col=1, pch=21,xlim=c(-.45,.5),ylim=c(-.38,.23),xlab="PC1 (47.07%)",ylab="PC2 (15.38%)",bg=Color, cex=2.5, cex.lab = 2,cex.axis=2)
ordiellipse(Bray,Lab_metadata_alpha$Treatment,col=c("#E79F00","#0072B2"),lwd=3)
legend(-0.43,-0.23,c("Clean","PFAS"), pch=21,col=1,pt.bg=c("#E79F00","#0072B2"),cex=1)
title(main = "D", cex.main=3,line=0.6,adj = 0)



#observed
stripchart(Observed ~ Temperature , data = Lab_metadata_alpha,
           method = "jitter", pch = 16,col = c("#66c5cc", "#f6cf71","#f89c74"),
           vertical = TRUE, jitter = 0.15,cex.lab=2,cex =2.5,cex.axis=2, 
           xlim = c(0.6, 3.4), ylim = c(10, max(Lab_metadata_alpha$Observed)),
           xaxt = "n", ylab = "Observed richness")

axis(1, at = 1:3, labels = c("24°C","26°C","28.5°C"), cex.axis = 2)
title(main = "E", cex.main=3,line=0.6,adj = 0)
points(1:3, means_se_temp_Observed$mean_val, pch = 16, col = "black", cex = 2.5)
arrows(1:3, means_se_temp_Observed$mean_val - means_se_temp_Observed$se_val,
       1:3, means_se_temp_Observed$mean_val + means_se_temp_Observed$se_val,
       angle = 90, code = 2, length = 0, col = "black", lwd = 2) 

 

#shannon
stripchart(Shannon ~ Temperature , data = Lab_metadata_alpha,
           method = "jitter", pch = 16, col = c("#66c5cc", "#f6cf71","#f89c74"),
           vertical = TRUE, jitter = 0.15,cex.lab=2,cex =2.5,cex.axis=2, 
           xlim = c(0.6, 3.4), ylim = c(0.4, max(Lab_metadata_alpha$Shannon)),
           xaxt = "n", ylab = "Shannon index")

axis(1, at = 1:3, labels = c("24°C","26°C","28.5°C"), cex.axis = 2)
title(main = "F", cex.main=3,line=0.6,adj = 0)
points(1:3, means_se_temp_Shannon$mean_val, pch = 16, col = "black", cex = 2.5)
arrows(1:3, means_se_temp_Shannon$mean_val - means_se_temp_Shannon$se_val,
       1:3, means_se_temp_Shannon$mean_val + means_se_temp_Shannon$se_val,
       angle = 90, code = 2, length = 0, col = "black", lwd = 2) 


Color_temp<-ifelse(grepl("24", Lab_metadata_alpha$Temperature),"#66c5cc", 
                   ifelse(grepl("26", Lab_metadata_alpha$Temperature),"#f6cf71","#f89c74"))

plot(Sor_temp,col=1, pch=21,xlim=c(-.43,.3),ylim=c(-0.3,.38), xlab="PC1 (20.58%)",ylab="PC2 (16.89%)",bg=Color_temp, cex=2.5, cex.lab = 2,cex.axis=2)
ordiellipse(Sor,Lab_metadata_alpha$Temperature,col=c("#66c5cc", "#f6cf71","#f89c74"),lwd=3)
legend(-0.42,0.39,c("24°C","26°C","28.5°C"), pch=21,col=1,pt.bg=c("#66c5cc", "#f6cf71","#f89c74"),cex=1)
title(main = "G", cex.main=3,line=0.6,adj = 0)
 
plot(Bray_temp,col=1, pch=21,xlim=c(-.45,.5),ylim=c(-.38,.23),xlab="PC1 (47.07%)",ylab="PC2 (15.38%)",bg=Color_temp, cex=2.5, cex.lab = 2,cex.axis=2)
ordiellipse(Bray,Lab_metadata_alpha$Temperature,col=c("#66c5cc", "#f6cf71","#f89c74"),lwd=3)
legend(-0.43,-0.23,c("24°C","26°C","28.5°C"), pch=21,col=1,pt.bg=c("#66c5cc", "#f6cf71","#f89c74"),cex=1)
title(main = "H", cex.main=3,line=0.6,adj = 0)

dev.off()



############################################################################################################ 
####################### Sup Figure 12, Sup table 10 . Lab data treatment and temperature interaction #####################
############################################################################################################ 

###### Alpha diversity ######

# Temperature is significant on beta diversity sorensen. see sup table 5

#individual analysis by temperature
#summary table
alpha_summary <- Lab_metadata_alpha %>%
  group_by(Temperature, Treatment) %>%
  summarise(
    Observed_mean = mean(Observed, na.rm = TRUE),
    Observed_se = sd(Observed, na.rm = TRUE) / sqrt(sum(!is.na(Observed))),
    Shannon_mean = mean(Shannon, na.rm = TRUE),
    Shannon_se = sd(Shannon, na.rm = TRUE) / sqrt(sum(!is.na(Shannon))),
    n = sum(!is.na(Observed)),
    .groups = "drop")

#temp24<-filter(Lab_metadata_alpha, Lab_metadata_alpha$Temperature == "24°C")
#lm_obs_24 <- lm(Observed ~ Sex+Mass+Treatment,data = temp24)
#car::Anova(lm_obs_24, type='II')  #p= 0.01493

lmm_obs_24 <- lmer(Observed ~ Sex +Mass + Treatment + (1 | Aquarium.ID), data = temp24)
summary(lmm_obs_24)
car::Anova(lmm_obs_24, type='II') #p= 0.05437

#temp26<-filter(Lab_metadata_alpha, Lab_metadata_alpha$Temperature == "26°C")
#lm_obs_26 <- lm(Observed ~ Treatment,data = temp26)
#car::Anova(lm_obs_26, type='II')  #p= 0.3576

lmm_obs_26 <- lmer(Observed ~ Sex +Mass + Treatment + (1 | Aquarium.ID), data = temp26)
summary(lmm_obs_26)
car::Anova(lmm_obs_26, type='II') #p= 0.28308

#temp285<-filter(Lab_metadata_alpha, Lab_metadata_alpha$Temperature == "28.5°C")
#lm_obs_285 <- lm(Observed ~ Treatment,data = temp285)
#car::Anova(lm_obs_285, type='II')  #p=0.5082

lmm_obs_285 <- lmer(Observed ~ Sex +Mass + Treatment + (1 | Aquarium.ID), data = temp285)
summary(lmm_obs_285)
car::Anova(lmm_obs_285, type='II') #p= 0.28308

Lab_metadata_alpha$Temperature <- factor(
  Lab_metadata_alpha$Temperature,
  levels = c("24", "26", "28.5"),
  labels = c("24°C", "26°C", "28.5°C"))


obs<-ggplot(Lab_metadata_alpha, aes(x = Treatment, y = Observed, color = Treatment)) +
  geom_jitter(width = 0.12, size = 4.5, alpha = 0.7) +
  stat_summary(fun = mean, geom = "point", size = 4, color = "black") +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.12, color = "black") +
  facet_grid(. ~ Temperature) +
  labs(x = NULL, y = "Observed richness", color = "Treatment",title = "A") +
  scale_color_manual(
    values = c("Clean" = "#E79F00", "PFAS" = "#0072B2")) +
  theme(
    plot.margin = margin( r = 4, b = 23, l = 5),
    plot.title = element_text(size = 35,face = "bold",hjust = 0),
    panel.background = element_rect(fill = "white", colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "gray85", colour = "black"),
    strip.text = element_text(size = 20, face = "bold"),
    axis.title.y = element_text(color = "black",family = "Arial",size = 22, margin = margin(r = 12)),
    axis.text = element_text(colour = "black", size = 19, margin = unit(0.6, "lines")),
    axis.ticks = element_line(color = "black"),
    axis.ticks.length = unit(0.4, "lines"),
    axis.text.y = element_text(angle = 90,vjust = 0.5,hjust = 0.5),
    legend.position = "none")



#SHannon


#individual analysis by temperature
#temp24<-filter(Lab_metadata_alpha, Lab_metadata_alpha$Temperature == "24°C")
#lm_shan_24 <- lm(Shannon ~ Treatment,data = temp24)
#car::Anova(lm_shan_24, type='II')  #p= 0.1042

lmm_shan_24 <- lmer(Shannon ~ Sex +Mass + Treatment + (1 | Aquarium.ID), data = temp24)
summary(lmm_shan_24)
car::Anova(lmm_shan_24, type='II') 

#temp26<-filter(Lab_metadata_alpha, Lab_metadata_alpha$Temperature == "26°C")
#lm_shan_26 <- lm(Shannon ~ Treatment,data = temp26)
#car::Anova(lm_shan_26, type='II')  #p= 0.3088

lmm_shan_26 <- lmer(Shannon ~ Sex +Mass + Treatment + (1 | Aquarium.ID), data = temp26)
summary(lmm_shan_26)
car::Anova(lmm_shan_26, type='II')  


#temp285<-filter(Lab_metadata_alpha, Lab_metadata_alpha$Temperature == "28.5°C")
#lm_shan_285 <- lm(Shannon ~ Treatment,data = temp285)
#car::Anova(lm_shan_285, type='II')  #p=0.2876

lmm_shan_285 <- lmer(Shannon ~ Sex +Mass + Treatment + (1 | Aquarium.ID), data = temp285)
summary(lmm_shan_285)
car::Anova(lmm_shan_285, type='II') 



shan<-ggplot(Lab_metadata_alpha, aes(x = Treatment, y =Shannon, color = Treatment)) +
  geom_jitter(width = 0.12, size = 4.5, alpha = 0.7) +
  stat_summary(fun = mean, geom = "point", size = 4, color = "black") +
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.12, color = "black") +
  facet_grid(. ~ Temperature) +
  labs(x = NULL, y = "Shannon index", color = "Treatment",title = "B") +
  scale_color_manual(
    values = c("Clean" = "#E79F00", "PFAS" = "#0072B2")) +
  theme(
    plot.margin = margin(r = 4, b = 23, l = 12),
    axis.text.y = element_text(angle = 90,vjust = 0.5,hjust = 0.5),
    plot.title = element_text(size = 35,face = "bold",hjust = 0),
    panel.background = element_rect(fill = "white", colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "gray85", colour = "black"),
    strip.text = element_text(size = 20, face = "bold"),
    axis.title.y = element_text(color = "black",family = "Arial",size = 22, margin = margin(r = 12)),
    axis.text = element_text(colour = "black", size = 19, margin = unit(0.6, "lines")),
    axis.ticks = element_line(color = "black"),
    axis.ticks.length = unit(0.4, "lines"),
    legend.position = "none")



#eveness 

lmm_even_24 <- lmer(Evenness ~ Sex +Mass + Treatment + (1 | Aquarium.ID), data = temp24)
summary(lmm_even_24)
car::Anova(lmm_even_24, type='II') 

lmm_even_26 <- lmer(Evenness ~ Sex +Mass + Treatment + (1 | Aquarium.ID), data = temp26)
summary(lmm_even_26)
car::Anova(lmm_even_26, type='II')  


lmm_even_285 <- lmer(Evenness ~ Sex +Mass + Treatment + (1 | Aquarium.ID), data = temp285)
summary(lmm_even_285)
car::Anova(lmm_even_285, type='II') 

###################### 
### Beta diversity ###
###################### 

#temp24
Lab_metadata_alpha_temp24<-filter(Lab_metadata_alpha, Lab_metadata_alpha$Temperature == "24°C")
merge<-merge(Lab_ASV, Lab_metadata_alpha_temp24, by ="sampleid_single")
ASV_gut_24<-merge[,c(1:521)]
Lab_metadata_alpha_temp24<-merge[,c(1, 522:536)]

Data.df_24<-vegdist(ASV_gut_24[,-1],method="bray", binary=TRUE)
#adonis2(Data.df_24~Treatment, data=Lab_metadata_alpha_temp24,permutations=9999,by = "margin") #p=0.0109

adonis2(Data.df_24 ~ Sex+Mass + Treatment,
        strata = Lab_metadata_alpha_temp24$Aquarium.ID,
        data = Lab_metadata_alpha_temp24,
        permutations = 9999,
        by = "margin")  

#temp26
Lab_metadata_alpha_temp26<-filter(Lab_metadata_alpha, Lab_metadata_alpha$Temperature == "26°C")
merge<-merge(Lab_ASV, Lab_metadata_alpha_temp26, by ="sampleid_single")
ASV_gut_26<-merge[,c(1:521)]
Lab_metadata_alpha_temp26<-merge[,c(1, 522:536)]

Data.df_26<-vegdist(ASV_gut_26[,-1],method="bray", binary=TRUE)
#adonis2(Data.df_26~Treatment, data=Lab_metadata_alpha_temp26,permutations=9999,by = "margin") #p=0.2572

adonis2(Data.df_26 ~ Sex+Mass + Treatment,
        strata = Lab_metadata_alpha_temp26$Aquarium.ID,
        data = Lab_metadata_alpha_temp26,
        permutations = 9999,
        by = "margin")  


#temp28.5
Lab_metadata_alpha_temp28<-filter(Lab_metadata_alpha, Lab_metadata_alpha$Temperature == "28.5°C")
merge<-merge(Lab_ASV, Lab_metadata_alpha_temp28, by ="sampleid_single")
ASV_gut_28<-merge[,c(1:521)]
Lab_metadata_alpha_temp28<-merge[,c(1, 522:536)]

Data.df_28<-vegdist(ASV_gut_28[,-1],method="bray", binary=TRUE)
#adonis2(Data.df_28~Treatment, data=Lab_metadata_alpha_temp28,permutations=9999,by = "margin") #p=0.0616

adonis2(Data.df_28 ~ Sex+Mass + Treatment,
        strata = Lab_metadata_alpha_temp28$Aquarium.ID,
        data = Lab_metadata_alpha_temp28,
        permutations = 9999,
        by = "margin")  

#visual
Data.df<-vegdist(Lab_ASV[,-1],method="bray", binary=TRUE)
Data.df.PCoA<-cmdscale(Data.df, k = 2, eig = FALSE)  
PCoA_Sor<-as.data.frame(Data.df.PCoA)
PCoA_Sor<-cbind(PCoA_Sor, Trt=Lab_metadata_alpha$Treatment, Temp=Lab_metadata_alpha$Temperature)

pcoa_sor <- ggplot(PCoA_Sor, aes(x = V1, y = V2, color = Trt)) +
  geom_point(size = 4.5, alpha = 0.8) +
  stat_ellipse(aes(group = Trt), linewidth = 1.1) +
  facet_grid(. ~ Temp) +
  labs(x = "PC1 (20.58%)",y = "PC2 (16.89%)",color = "Treatment",title = "C") +
  scale_color_manual(
    values = c("Clean" = "#E79F00", "PFAS" = "#0072B2")) +
  theme(
    plot.title = element_text(size = 35,face = "bold",hjust = 0),
    panel.background = element_rect(fill = "white", colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "gray85", colour = "black"),
    strip.text = element_text(size = 20, face = "bold"),
    axis.text.y = element_text(angle = 90,vjust = 0.5,hjust = 0.5),
    axis.title = element_text(color = "black", family = "Arial", size = 20),
    axis.text = element_text(colour = "black", size = 19, margin = unit(0.6, "lines")),
    axis.ticks = element_line(color = "black"),
    axis.ticks.length = unit(0.4, "lines"),
    legend.position = "none")


#Bray-Curtis
Data.df<-vegdist(Lab_ASV[,-1],method="bray", binary=FALSE)
Data.df.PCoA<-cmdscale(Data.df, k = 2, eig = FALSE)  
PCoA_Bray<-as.data.frame(Data.df.PCoA)
PCoA_Bray<-cbind(PCoA_Bray, Trt=Lab_metadata_alpha$Treatment, Temp=Lab_metadata_alpha$Temperature)

 
#individual analysis by temperature
#temp24
Data.df_24<-vegdist(ASV_gut_24[,-1],method="bray", binary=FALSE)
#adonis2(Data.df_24~Treatment, data=Lab_metadata_alpha_temp24,permutations=9999,by = "margin") #p=  0.3789

adonis2(Data.df_24 ~ Sex+Mass + Treatment,
        strata = Lab_metadata_alpha_temp24$Aquarium.ID,
        data = Lab_metadata_alpha_temp24,
        permutations = 9999,
        by = "margin")  

#temp26
Data.df_26<-vegdist(ASV_gut_26[,-1],method="bray", binary=FALSE)
#adonis2(Data.df_26~Treatment, data=Lab_metadata_alpha_temp26,permutations=9999,by = "margin") #p=0.1766

adonis2(Data.df_26 ~ Sex+Mass + Treatment,
        strata = Lab_metadata_alpha_temp26$Aquarium.ID,
        data = Lab_metadata_alpha_temp26,
        permutations = 9999,
        by = "margin")  

#temp28.5
Data.df_28<-vegdist(ASV_gut_28[,-1],method="bray", binary=FALSE)
#adonis2(Data.df_28~Treatment, data=Lab_metadata_alpha_temp28,permutations=9999,by = "margin") #p=0.0047

adonis2(Data.df_28 ~ Sex+Mass + Treatment,
        strata = Lab_metadata_alpha_temp28$Aquarium.ID,
        data = Lab_metadata_alpha_temp28,
        permutations = 9999,
        by = "margin")  




pcoa_bray<- ggplot(PCoA_Bray, aes(x = V1, y = V2, color = Trt)) +
  geom_point(size = 4.5, alpha = 0.8) +
  stat_ellipse(aes(group = Trt), linewidth = 1.1) +
  facet_grid(. ~ Temp) +
  labs(x = "PC1 (47.07%)",y = "PC2 (15.38%)",color = "Treatment",title = "D") +
  scale_color_manual(
    values = c("Clean" = "#E79F00", "PFAS" = "#0072B2")) +
  theme(
    plot.title = element_text(size = 35,face = "bold",hjust = 0),
    panel.background = element_rect(fill = "white", colour = "black"),
    panel.border = element_rect(colour = "black", fill = NA, size = 1),
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "gray85", colour = "black"),
    strip.text = element_text(size = 20, face = "bold"),
    axis.title = element_text(color = "black", family = "Arial", size = 22),
    axis.text.y = element_text(angle = 90,vjust = 0.5,hjust = 0.5),
    axis.text = element_text(colour = "black", size = 19, margin = unit(0.6, "lines")),
    axis.ticks = element_line(color = "black"),
    axis.ticks.length = unit(0.4, "lines"),
    legend.title = element_text(family = "Arial", size = 18),
    legend.text = element_text(family = "Arial", size = 16),
    legend.justification = "center",
    legend.key = element_blank(),
    legend.box = "vertical",
    legend.spacing.y = unit(0.5, "cm"))

 
png("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/Figures/Alpha_Beta_Lab_gut_Microbiota_trt*temp.png",res=400, height=14, width=17, units="in")

combined <- ggdraw() +
  # Top row
  draw_plot(obs,       x = 0.00, y = 0.50, width = 0.425, height = 0.50) +
  draw_plot(shan,      x = 0.49, y = 0.50, width = 0.43, height = 0.50) +
  
  # Bottom row
  draw_plot(pcoa_sor,  x = 0.00, y = 0.00, width = 0.425, height = 0.50) +
  draw_plot(pcoa_bray, x = 0.50, y = 0.00, width = 0.5, height = 0.50)

print(combined)

dev.off()



############################################################################################################ 
################################  Sup Figure 13.  Stackedbarchart on lab samples   #########################  
############################################################################################################ 

#Lab data
Lab_ASV<-read.csv("Lab_ASV_table.csv",header=T)  #109 
Lab_ASV$sample_type<-as.factor(Lab_ASV$sample_type)
summary(Lab_ASV$sample_type) #82 gut samples, 27 water samples
#Lab_metadata_original<-read.csv("Lab_metadata_all_samples_original.csv",header=T)
#Waiting for margot to send me the lab water pfas data

Lab_metadata_guts<-read.csv("Lab_metadata_guts.csv",header=T)  #82 gut samples, 
merge<-merge(Lab_metadata_guts,Lab_ASV, by = "sampleid_single")
Lab_ASV<-merge[,c(1, 14:534)]
all(Lab_metadata_guts$sampleid_single  == Lab_ASV$sampleid_single) #TRUE


ASV_name<-t(Lab_ASV[,-c(1,2)])
ASV_name <- as.data.frame(ASV_name)
ASV_name <- data.frame(Taxa=rownames(ASV_name))


grab_rank <- function(x, r) {
  pat <- paste0("(?<=", r, "__).*?(?=(?:\\.(?:d|p|c|o|f|g)__|$))")
  str_extract(x, pat)
}

ASV_name_new <- ASV_name %>%
  mutate(
    Domain    = grab_rank(Taxa, "d"),
    Phylum    = grab_rank(Taxa, "p"),
    Class     = grab_rank(Taxa, "c"),
    Order     = grab_rank(Taxa, "o"),
    Family    = grab_rank(Taxa, "f"),
    Genus_raw = grab_rank(Taxa, "g")
  ) %>%
  mutate(across(
    c(Domain, Phylum, Class, Order, Family, Genus_raw),
    ~ ifelse(
      str_detect(.x,
                 "(?i)^(uncultured|unclassified|unassigned|unknown.*|-|__)$|
         ^[dpcfg]__?uncultured$"
      ),
      NA, str_trim(.x)
    )
  )) %>%
  mutate(
    Genus = case_when(
      !is.na(Genus_raw) ~ Genus_raw,
      !is.na(Family)    ~ paste0("uncultured_f_", Family),
      !is.na(Order)     ~ paste0("uncultured_o_", Order),
      !is.na(Class)     ~ paste0("uncultured_c_", Class),
      !is.na(Phylum)    ~ paste0("uncultured_p_", Phylum),
      TRUE              ~ "uncultured_unassigned"
    )
  ) %>%
  select(-Genus_raw) %>%
  mutate(across(
    c(Domain, Phylum, Class, Order, Family, Genus),
    ~ .x %>%
      str_replace_all("\\.+_+\\.+_+", "_") %>%   
      str_replace_all("_{2,}", "_") %>%          
      str_remove_all("(^\\.|\\.$|^_|_$)") %>%     
      str_replace_all("\\.$", "") %>%            
      str_replace_all("_$", "")                   
  ))             


StackedBarPlot<-function(OTU,Group="Samples",TaxName,N=19){
  colnames(OTU)<-TaxName
  Rowsum<-as.matrix(rowSums(OTU))
  abun<-matrix(0,nrow=nrow(OTU),ncol=ncol(OTU))
  for (i in 1:nrow(OTU)){
    for (j in 1:ncol(OTU)){
      abun[i,j]=(OTU[i,j])/(Rowsum[i])*100
    }
  }
  colnames(abun)<-colnames(OTU)
  abun<-abun[,order(-colSums(abun))]
  taxa_list<-colnames(abun)[1:N]      
  N<-length(taxa_list)
  new_x<-data.frame(abun[,colnames(abun) %in% taxa_list],Others=rowSums(abun[,!colnames(abun) %in% taxa_list]))
  if (ncol(new_x)>(N+1)){
    Other<-rowSums(new_x[,c((N+1):ncol(new_x))])
    new_x<-new_x[,c(1:N)]
    new_x$Other<-Other
  }
  abun_groups<-cbind(Group,new_x)
  new_x <- abun_groups
  grouping_info<-new_x$Group
  new_x2<-new_x[,-1]
  tempname<-c(taxa_list,"Other")
  colnames(new_x2)<-tempname
  df<-NULL
  for (i in 1:dim(new_x2)[2]){
    tmp<-data.frame(row.names=NULL,Sample=rownames(new_x2),Taxa=rep(colnames(new_x2)[i],dim(new_x2)[1]),Value=new_x2[,i],Type=grouping_info)
    if(i==1){df<-tmp} else {df<-rbind(df,tmp)}
  }
  colours <- c("#F0A3FF", "#0075DC", "#993F00","#4C005C","#2BCE48","#FFCC99","#808080","#94FFB5","#8F7C00","#9DCC00","#C20088","#003380","#FFA405","#FFA8BB","#426600","#FF0010","#5EF1F2","#00998F","#740AFF","#990000","#FFFF00");
  p<-ggplot(df,aes(Sample,Value,fill=fct_reorder(Taxa,Value)))+geom_bar(stat="identity")+facet_grid(. ~ Type, drop=TRUE,scale="free",space="free_x")
  p<-p+scale_fill_manual(values=colours[1:(N+1)],name = "Taxa")
  p<-p+theme_bw(base_size = 28)+ylab("Relative Abundance %")+xlab("Sample ID")
  p<-p+ scale_y_continuous(expand = c(0,0))+theme(strip.background = element_rect(fill="gray85"))+theme(panel.spacing = unit(0, "lines"))
  p<-p+theme(axis.text.x=element_text(angle=90,hjust=1,vjust=0.5))+theme(axis.title.x=element_blank(),
  legend.title = element_text(size = 20),
  legend.text = element_text(size = 18),
  legend.spacing.y = unit(0.5, "cm"),
  legend.key.height = unit(0.8, "cm"),
  axis.text.x=element_blank(),axis.ticks.x=element_blank())
  return(p)
}


### Gut samples stacked bar chart
Lab_metadata_guts$Temperature <- factor(
  Lab_metadata_guts$Temperature,
  levels = c(24, 26, 28.5),
  labels = c("24°C", "26°C", "28.5°C")
)

a<- StackedBarPlot(OTU=Lab_ASV[,-c(1,2)],TaxName=ASV_name_new$Genus,Group = Lab_metadata_guts$Temperature)
b<- StackedBarPlot(OTU=Lab_ASV[,-c(1,2)],TaxName=ASV_name_new$Genus,Group = Lab_metadata_guts$Treatment)


StackedBarPlot <- function(OTU, Metadata, TaxName, N = 19) {
  
  # Convert OTU to numeric matrix
  OTU <- as.matrix(OTU)
  storage.mode(OTU) <- "numeric"
  
  stopifnot(
    ncol(OTU) == length(TaxName),
    nrow(OTU) == nrow(Metadata)
  )
  
  # Assign taxa names
  TaxName[is.na(TaxName) | TaxName == ""] <- "uncultured_unassigned"
  colnames(OTU) <- TaxName
  
  # Combine ASVs with identical genus names
  OTU <- t(rowsum(t(OTU), group = colnames(OTU)))
  
  # Calculate relative abundance
  Rowsum <- rowSums(OTU)
  
  abun <- matrix(
    0,
    nrow = nrow(OTU),
    ncol = ncol(OTU)
  )
  
  for (i in 1:nrow(OTU)) {
    for (j in 1:ncol(OTU)) {
      if (Rowsum[i] > 0) {
        abun[i, j] <- OTU[i, j] / Rowsum[i] * 100
      }
    }
  }
  
  colnames(abun) <- colnames(OTU)
  rownames(abun) <- rownames(OTU)
  
  # Rank genera by total relative abundance
  abun <- abun[, order(-colSums(abun)), drop = FALSE]
  
  # Select top N genera
  N <- min(N, ncol(abun))
  taxa_list <- colnames(abun)[1:N]
  
  # Combine remaining taxa into Other
  new_x <- as.data.frame(abun[, taxa_list, drop = FALSE])
  
  new_x$Other <- rowSums(
    abun[, !colnames(abun) %in% taxa_list, drop = FALSE]
  )
  
  # Prepare metadata
  Metadata <- Metadata %>%
    mutate(
      Temperature = factor(
        as.numeric(str_remove(as.character(Temperature), "°C")),
        levels = c(24, 26, 28.5),
        labels = c("24°C", "26°C", "28.5°C")
      ),
      Treatment = factor(
        Treatment,
        levels = c("Clean", "PFAS")
      )
    )
  
  # Create unique sample numbers
  new_x$Sample <- seq_len(nrow(new_x))
  
  # Convert to long format
  df <- new_x %>%
    pivot_longer(
      cols = -Sample,
      names_to = "Taxa",
      values_to = "Value"
    ) %>%
    left_join(
      data.frame(
        Sample = seq_len(nrow(Metadata)),
        Temperature = Metadata$Temperature,
        Treatment = Metadata$Treatment
      ),
      by = "Sample"
    )
  
  # Preserve taxa order
  df$Taxa <- factor(
    df$Taxa,
    levels = c(taxa_list, "Other")
  )
  
  df$Sample <- factor(
    df$Sample,
    levels = seq_len(nrow(new_x))
  )
  
  # Original colors
  colours <- c(
    "#F0A3FF", "#0075DC", "#993F00",
    "#4C005C", "#2BCE48", "#FFCC99",
    "#808080", "#94FFB5", "#8F7C00",
    "#9DCC00", "#C20088", "#003380",
    "#FFA405", "#FFA8BB", "#426600",
    "#FF0010", "#5EF1F2", "#00998F",
    "#740AFF", "#990000", "#FFFF00"
  )
  
  # Plot
  p <- ggplot(
    df,
    aes(
      x = Sample,
      y = Value,
      fill = Taxa
    )
  ) +
    geom_bar(
      stat = "identity",
    ) +
    
    # Temperature header with Clean/PFAS subgroups
    facet_grid(
      . ~ Temperature + Treatment,
      drop = TRUE,
      scales = "free_x",
      space = "free_x"
    ) +
    
    scale_fill_manual(
      values = setNames(
        colours[1:(N + 1)],
        c(taxa_list, "Other")
      ),
      name = "Taxa"
    ) +
    
    scale_y_continuous(
      expand = c(0, 0)
    ) +
    
    coord_cartesian(ylim = c(0, 100)) +
    
    theme_bw(base_size = 28) +
    
    labs(
      x = NULL,
      y = "Relative abundance (%)"
    ) +
    
    theme(
      strip.background = element_rect(
        fill = "gray85",
        color = "black"
      ),
      
      strip.text = element_text(
        size = 20,
        face = "bold"
      ),
      
      panel.spacing = unit(0, "lines"),
      
      panel.grid = element_blank(),
      
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      
      axis.title.x = element_blank(),
      
      axis.title.y = element_text(size = 24),
      
      legend.title = element_text(size = 20),
      legend.text = element_text(size = 18),
      legend.spacing.y = unit(0.5, "cm"),
      legend.key.height = unit(0.8, "cm")
    )
  
  return(p)
}

c<- StackedBarPlot(
  OTU = Lab_ASV[, -c(1, 2)],
  Metadata = Lab_metadata_guts,
  TaxName = ASV_name_new$Genus,
  N = 19)


 
p <- (a / b / c) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(
      size = 35,
      face = "bold"
    ),
    plot.tag.position = c(0.01, 0.99)
  )


ggsave(
  "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/Sup_Fig13_Stackedbarchart_lab_trt_temp.svg",
  plot = p,
  width = 20,
  height = 30,
  dpi = 500)


############################################################################################################ 
############ Supplementary Figure 14. FEAST analysis on lab samples by  #############################
############################################################################################################ 

#unrarefied ASV
ASV_new_gut<-read.csv("Unrarefied_ASV_lab_gut_water.csv", header=T,stringsAsFactors = FALSE)  #139


lab_water_metadata<-read.csv("Lab_water_metadata.csv",header=T)  #35 water samples
Lab_metadata_guts<-read.csv("Lab_metadata_guts.csv",header=T)  #82 gut samples, 

lab_water_metadata <- lab_water_metadata %>%
  rename(sampleid_single = SampleID) %>%
  mutate(sampleid_single = as.character(sampleid_single))
lab_water_metadata$SampleType <- "Water"

Lab_metadata_guts <- Lab_metadata_guts %>%
  mutate(sampleid_single = as.character(sampleid_single))

feast_lab_metadata <- bind_rows(
  lab_water_metadata %>%
    mutate(
      Temperature = as.numeric(gsub("C$", "", Temperature)),
      SourceSink = "Source",
      id = Aquarium.ID,
      newID = as.character(sampleid_single)
    ),
  Lab_metadata_guts %>%
    mutate(
      SourceSink = "Sink",
      id = Aquarium.ID,
      newID = as.character(sampleid_single)))

#merge

#feast_lab_ASV<-merge[,c(1,18:749)]
#write.csv(feast_lab_ASV,"Unrarefied_ASV_Lab_gut_water.csv", row.names = F)

feast_lab_ASV<-read.csv("Unrarefied_ASV_Lab_gut_water.csv", header = T)
merge <-merge(feast_lab_metadata,feast_lab_ASV,by="sampleid_single")
feast_lab_ASV<-merge[,c(1,18:749)]
feast_lab_metadata<-merge[,-c(18:749)]

feast_lab_ASV<-column_to_rownames(feast_lab_ASV, var="sampleid_single")

 
feast_lab_metadata_final <- feast_lab_metadata %>%
  mutate(
    SourceSink = tolower(SourceSink),
    Env = SampleType,
    Aquarium = Aquarium.ID
  ) %>%
  select(sampleid_single, Env, SourceSink, Aquarium) %>%
  group_by(Env) %>%
  mutate(Env = paste(Env, row_number())) %>%
  ungroup() %>%
  column_to_rownames("sampleid_single")


feast_lab_ASV<-as.matrix(feast_lab_ASV)
class(feast_lab_ASV)  #[1] "matrix" "array" 
 

##Run FEAST in each acquairum











# Output directory
output_dir <- file.path(
  getwd(),
  "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis")

 
# Convert metadata rownames to SampleID
feast_lab_metadata_check <- rownames_to_column(
  feast_lab_metadata_final,
  var = "SampleID"
)

# Get all aquarium IDs
aquariums <- unique(feast_lab_metadata_check$Aquarium)

# Store results
FEAST_lab_results <- list()
FEAST_lab_summary <- list()

# Run FEAST for each aquarium
for (tank in aquariums) {
  
  cat("\nRunning FEAST for Aquarium:", tank, "\n")
  
  # 1. Select metadata for this aquarium
  acq_meta <- feast_lab_metadata_check %>%
    filter(Aquarium == tank)
  
  # 2. Check number of sources and sinks
  n_source <- sum(acq_meta$SourceSink == "source")
  n_sink <- sum(acq_meta$SourceSink == "sink")
  
  if (n_source != 1 || n_sink == 0) {
    warning(paste("Skipping Aquarium", tank,
                  "- Sources:", n_source,
                  "Sinks:", n_sink))
    next
  }
  
  # 3. Assign unique IDs to gut sinks
  # Same procedure as your Aquarium 1 code
  acq_meta <- acq_meta %>%
    mutate(
      id = if_else(
        SourceSink == "sink",
        cumsum(SourceSink == "sink"),
        NA_integer_
      )
    ) %>%
    select(-Aquarium) %>%
    column_to_rownames(var = "SampleID")
  
  # 4. Select ASV counts
  acq_ASV <- feast_lab_ASV[
    rownames(acq_meta), ,
    drop = FALSE
  ]
  
  # 5. Set a reproducible seed for each aquarium
  set.seed(1000 + as.integer(as.character(tank)))
  
  # 6. Run FEAST
  FEAST_output <- FEAST(
    C = acq_ASV,
    metadata = acq_meta,
    different_sources_flag = 0,
    dir_path = getwd(),
    outfile = paste0("FEAST_lab_Acq_", tank)
  )
  
  # 7. Store full FEAST output
  FEAST_lab_results[[as.character(tank)]] <- FEAST_output
  
  # 8. Identify water-source output
  water_name <- setdiff(
    names(FEAST_output),
    c(
      "Unknown",
      "unknown_source",
      "unknown_source_rarefy",
      "data_prop"
    )
  )
  
  # 9. Extract contributions
  sink_samples <- rownames(acq_meta)[
    acq_meta$SourceSink == "sink"
  ]
  
  stopifnot(
    length(water_name) == 1,
    length(FEAST_output[[water_name]]) == length(sink_samples),
    length(FEAST_output[["Unknown"]]) == length(sink_samples)
  )
  
  FEAST_lab_summary[[as.character(tank)]] <- data.frame(
    sampleid_single = sink_samples,
    Aquarium = tank,
    WaterContribution = as.numeric(
      FEAST_output[[water_name]]
    ),
    UnknownContribution = as.numeric(
      FEAST_output[["Unknown"]]
    )
  )
  
}

# 10. Combine all aquarium results
FEAST_lab_results_df <- bind_rows(FEAST_lab_summary)

 


#Double check the codes, doing feast on acquarium 1, 5 and 36
#Acquarium 1
feast_lab_metadata_check<-rownames_to_column(feast_lab_metadata_final, var="SampleID")
acq_1<-filter(feast_lab_metadata_check,feast_lab_metadata_check$Aquarium =="1")

acq_1 <- acq_1 %>%
  mutate(
    id = if_else(
      SourceSink == "sink",
      cumsum(SourceSink == "sink"),
      NA_integer_
    )
  ) %>%
  select(-Aquarium) %>%
  column_to_rownames(var="SampleID")

acq_1_ASV <- feast_lab_ASV[
  rownames(acq_1),,
  drop = FALSE]
 
set.seed(1001)
FEAST_output_acq1 <- FEAST(C = acq_1_ASV, metadata = acq_1,
                         different_sources_flag = 0,
                         dir_path = "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis", 
                         outfile = "FEAST_lab_Acq_1")

FEAST_output_acq1$`1W_Water 10` 
FEAST_output_acq1$Unknown

 

#Acquarium 4 
feast_lab_metadata_check<-rownames_to_column(feast_lab_metadata_final, var="SampleID")
acq_4<-filter(feast_lab_metadata_check,feast_lab_metadata_check$Aquarium =="4")

acq_4 <- acq_4 %>%
  mutate(
    id = if_else(
      SourceSink == "sink",
      cumsum(SourceSink == "sink"),
      NA_integer_
    )
  ) %>%
  select(-Aquarium) %>%
  column_to_rownames(var="SampleID")

acq_4_ASV <- feast_lab_ASV[
  rownames(acq_4),,
  drop = FALSE]

set.seed(1001)
FEAST_output_acq4 <- FEAST(C = acq_4_ASV, metadata = acq_4,
                           different_sources_flag = 0,
                           dir_path = "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis", 
                           outfile = "FEAST_lab_Acq_4")

FEAST_output_acq4$`4W_Water 30`
FEAST_output_acq4$Unknown
 
 
# Calculate mean FEAST contributions per aquarium
# Add treatment and temperature
FEAST_lab_results_df <- FEAST_lab_results_df %>%
  mutate(
    sampleid_single = as.character(sampleid_single),
    Aquarium = as.character(Aquarium)
  ) %>%
  left_join(
    feast_lab_metadata %>%
      mutate(
        sampleid_single = as.character(sampleid_single)
      ) %>%
      select(
        sampleid_single,
        Treatment,
        Temperature
      ) %>%
      distinct(sampleid_single, .keep_all = TRUE),
    by = "sampleid_single"
  ) %>%
  mutate(
    Treatment = factor(
      Treatment,
      levels = c("Clean", "PFAS")
    ),
    Temperature = factor(
      as.numeric(as.character(Temperature)),
      levels = c(24, 26, 28.5)
    )
  )

 

FEAST_tank_summary <- FEAST_lab_results_df %>%
  group_by(
    Aquarium,
    Treatment,
    Temperature
  ) %>%
  summarise(
    n_fish = n(),
    MeanWaterContribution = mean(
      WaterContribution,
      na.rm = TRUE
    ),
    SDWaterContribution = sd(
      WaterContribution,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

 

#stats
model_FEAST <- lm(
  MeanWaterContribution ~ Treatment * Temperature,
  data = FEAST_tank_summary)

car::Anova(model_FEAST,type = 2)
#This tests whether estimated water contributions differ by treatment, temperature, or their interaction.

 
##Visualization
FEAST_tank_plot <- ggplot(
  FEAST_tank_summary,
  aes(
    x = Treatment,
    y = MeanWaterContribution,
    fill = Treatment
  )
) +
  geom_boxplot(
    width = 0.5,
    alpha = 0.6,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    size = 2.5,
    alpha = 0.8
  ) +
  facet_wrap(
    ~ Temperature,
    nrow = 1,
    labeller = labeller(
      Temperature = c(
        "24" = "24°C",
        "26" = "26°C",
        "28.5" = "28.5°C"
      )
    )
  ) +
  scale_fill_manual(
    values = c(
      "Clean" = "#0075DC",
      "PFAS" = "#C20088"
    )
  ) +
  coord_cartesian(ylim = c(0.3, 1)) +
  theme_bw(base_size = 18) +
  labs(
    x = NULL,
    y = "Mean estimated water-source contribution"
  ) +
  theme(
    strip.background = element_rect(fill = "gray85"),
    legend.position = "none"
  )

FEAST_tank_plot


########################################
#### PlotB: calculate BC per tank 
########################################
 
 

# Metadata
feast_lab_metadata_check <- rownames_to_column(
  feast_lab_metadata_final,
  var = "SampleID"
)

# All aquarium IDs
aquariums <- unique(feast_lab_metadata_check$Aquarium)

# Store results
BC_lab_results <- list()
BC_lab_matrices <- list()

for (tank in aquariums) {
  
  cat("\nCalculating Bray-Curtis for Aquarium:", tank, "\n")
  
  # Select metadata for this aquarium
  acq_meta <- feast_lab_metadata_check %>%
    filter(Aquarium == tank)
  
  # Same metadata preparation as Aquarium 1
  acq_meta <- acq_meta %>%
    mutate(
      id = if_else(
        SourceSink == "sink",
        cumsum(SourceSink == "sink"),
        NA_integer_
      )
    ) %>%
    select(-Aquarium) %>%
    column_to_rownames(var = "SampleID")
  
  # Select corresponding ASV data
  acq_ASV <- feast_lab_ASV[
    rownames(acq_meta), ,
    drop = FALSE
  ]
  
  # Calculate Bray-Curtis using raw ASV counts
  # EXACTLY the same as your Aquarium 1 calculation
  Data.df <- vegdist(
    acq_ASV,
    method = "bray",
    binary = FALSE
  )
  
  BC_matrix <- as.matrix(Data.df)
  
  # Store full Bray-Curtis matrix
  BC_lab_matrices[[as.character(tank)]] <- BC_matrix
  
  # Identify gut and water samples
  gut_samples <- rownames(acq_meta)[
    acq_meta$SourceSink == "sink"
  ]
  
  water_samples <- rownames(acq_meta)[
    acq_meta$SourceSink == "source"
  ]
  
  # Skip aquariums without exactly one water sample
  # or at least one gut sample
  if (length(water_samples) != 1 ||
      length(gut_samples) == 0) {
    warning(paste("Skipping Aquarium", tank))
    next
  }
  
  # Extract gut-water Bray-Curtis dissimilarities
  BC_lab_results[[as.character(tank)]] <- data.frame(
    sampleid_single = gut_samples,
    Aquarium = tank,
    GutWater_BC = as.numeric(
      BC_matrix[gut_samples, water_samples]
    )
  )
}

# Combine fish-level results
BC_lab_results_df <- bind_rows(BC_lab_results)

 
##Double check the R codes

#Acquarium 1
feast_lab_metadata_check<-rownames_to_column(feast_lab_metadata_final, var="SampleID")
acq_1<-filter(feast_lab_metadata_check,feast_lab_metadata_check$Aquarium =="1")

acq_1 <- acq_1 %>%
  mutate(
    id = if_else(
      SourceSink == "sink",
      cumsum(SourceSink == "sink"),
      NA_integer_
    )
  ) %>%
  select(-Aquarium) %>%
  column_to_rownames(var="SampleID")

acq_1_ASV <- feast_lab_ASV[
  rownames(acq_1),,
  drop = FALSE]

Data.df<-vegdist(acq_1_ASV,method="bray", binary=FALSE)
BC_matrix <- as.matrix(Data.df)

 

#Acquarium  4
feast_lab_metadata_check<-rownames_to_column(feast_lab_metadata_final, var="SampleID")
acq_4<-filter(feast_lab_metadata_check,feast_lab_metadata_check$Aquarium =="4")

acq_4 <- acq_4 %>%
  mutate(
    id = if_else(
      SourceSink == "sink",
      cumsum(SourceSink == "sink"),
      NA_integer_
    )
  ) %>%
  select(-Aquarium) %>%
  column_to_rownames(var="SampleID")

acq_4_ASV <- feast_lab_ASV[
  rownames(acq_4),,
  drop = FALSE]
 
Data.df<-vegdist(acq_4_ASV,method="bray", binary=FALSE)
BC_matrix_4 <- as.matrix(Data.df)



#next step calculate mean Bray–Curtis per aquarium
BC_tank_summary <- BC_lab_results_df %>%
  group_by(Aquarium) %>%
  summarise(
    n_fish = n(),
    Mean_BC = mean(GutWater_BC),
    SD_BC = sd(GutWater_BC),
    .groups = "drop")


BC_tank_summary <- BC_tank_summary %>%
  mutate(Aquarium = as.character(Aquarium)) %>%
  left_join(
    FEAST_tank_summary %>%
      mutate(Aquarium = as.character(Aquarium)) %>%
      select(Aquarium, Treatment, Temperature),
    by = "Aquarium")


###Stats
model_BC <- lm(
  Mean_BC ~ Treatment * Temperature,
  data = BC_tank_summary
)

car::Anova(model_BC, type = 2)


BC_tank_plot <- ggplot(
  BC_tank_summary,
  aes(
    x = Treatment,
    y = Mean_BC,
    fill = Treatment
  )
) +
  geom_boxplot(
    width = 0.55,
    alpha = 0.6,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.12,
    size = 2.5,
    alpha = 0.8
  ) +
  facet_wrap(
    ~ Temperature,
    nrow = 1,
    labeller = labeller(
      Temperature = c(
        "24" = "24°C",
        "26" = "26°C",
        "28.5" = "28.5°C"
      )
    )
  ) +
  theme_bw(base_size = 18) +
  labs(
    x = "PFAS treatment",
    y = "Mean gut-water Bray-Curtis dissimilarity"
  ) +
  theme(legend.position = "none")

BC_tank_plot




p <- (FEAST_tank_plot / BC_tank_plot) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(size = 30, face = "bold"),
    plot.tag.position = c(0.01, 0.99)
  )


ggsave(
  "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/Figures/Sup_Fig14_FEAST_BrayCurtis_Lab.png",
  plot = p,
  width = 12,
  height = 12,
  dpi = 600
)






############################################################################################################ 
############ Sup table 11-13 & Sup Figure 15 . Ancombc individual microbial analysis on lab samples   ########## 
############################################################################################################ 


#########################  PFOS * temp  ######################### 
########################  among PFAS exposed group  ################ 

##Ancombc
#Taxonomy table
## row names : taxa names
## column names: taxonomy levels
## make it as a matrix
Taxa_raw<-read.csv("Unrarefied_ASV_lab.csv", header=T,stringsAsFactors = FALSE)
Taxa_raw<-column_to_rownames(Taxa_raw, var="realid")
Taxa_raw<-t(Taxa_raw)
Taxa_raw<-as.data.frame(Taxa_raw)
Taxa_raw<-rownames_to_column(Taxa_raw, var="Taxa")
Taxa<-Taxa_raw[,1]
Taxa<-as.data.frame(Taxa)


grab_rank <- function(x, r) {
  pat <- paste0("(?<=", r, "__).*?(?=(?:\\.(?:d|p|c|o|f|g)__|$))")
  str_extract(x, pat)
}

Taxa_name_new<- Taxa %>%
  mutate(
    Domain    = grab_rank(Taxa, "d"),
    Phylum    = grab_rank(Taxa, "p"),
    Class     = grab_rank(Taxa, "c"),
    Order     = grab_rank(Taxa, "o"),
    Family    = grab_rank(Taxa, "f"),
    Genus_raw = grab_rank(Taxa, "g")
  ) %>%
  mutate(across(
    c(Domain, Phylum, Class, Order, Family, Genus_raw),
    ~ ifelse(
      str_detect(.x,
                 "(?i)^(uncultured|unclassified|unassigned|unknown.*|-|__)$|
         ^[dpcfg]__?uncultured$"
      ),
      NA, str_trim(.x)
    )
  )) %>%
  mutate(
    Genus = case_when(
      !is.na(Genus_raw) ~ Genus_raw,
      !is.na(Family)    ~ paste0("uncultured_f_", Family),
      !is.na(Order)     ~ paste0("uncultured_o_", Order),
      !is.na(Class)     ~ paste0("uncultured_c_", Class),
      !is.na(Phylum)    ~ paste0("uncultured_p_", Phylum),
      TRUE              ~ "uncultured_unassigned"
    )
  ) %>%
  select(-Genus_raw) %>%
  mutate(across(
    c(Domain, Phylum, Class, Order, Family, Genus),
    ~ .x %>%
      str_replace_all("\\.+_+\\.+_+", "_") %>%   
      str_replace_all("_{2,}", "_") %>%          
      str_remove_all("(^\\.|\\.$|^_|_$)") %>%     
      str_replace_all("\\.$", "") %>%            
      str_replace_all("_$", ""))) 

Taxa_name_new<-column_to_rownames(Taxa_name_new, var="Taxa")
Taxa_name_new <-as.matrix(Taxa_name_new)


##OTU Table requirements##
## row names : taxa names, any of the taxonomy level 
## column names: sample IDs
## make it as a matrix

ASV_new<-read.csv("Unrarefied_ASV_lab.csv", header=T,stringsAsFactors = FALSE)
merge<-merge(ASV_new,Lab_PFAS, by.x="realid", by.y="sampleid_single")
ASV_new<-merge[, 1:733]

ASV_new<-column_to_rownames(ASV_new, var="realid")

ASV_guts_ancombc<-t(ASV_new)
ASV_guts_ancombc<-as.matrix(ASV_guts_ancombc)

ASV_guts_ancombc_numeric <- apply(ASV_guts_ancombc, 2, as.numeric)
rownames(ASV_guts_ancombc_numeric) <- rownames(ASV_guts_ancombc)



#metadata
#row names : sample IDs
#column names: variables names
# make it as a data frame
guts_anombc<-merge[, -c(2:733)] 
guts_anombc<-column_to_rownames(guts_anombc, var = "realid")
guts_anombc<-as.data.frame(guts_anombc)

all(colnames(ASV_guts_ancombc_numeric) == rownames(guts_anombc))  #TRUE
all(rownames(ASV_guts_ancombc_numeric) == rownames(Taxa_name_new))  #TRUE


guts_anombc$Temperature
guts_anombc$LogPFOS <- log10(guts_anombc$PFOS.)
guts_anombc$Aquarium.ID

phyloseq<-phyloseq(otu_table(ASV_guts_ancombc_numeric,taxa_are_rows = TRUE),tax_table(Taxa_name_new),sample_data(guts_anombc))

output_PFOS_temp<-ancombc2(data = phyloseq, assay_name = "counts", 
                           tax_level = "Genus", 
                           fix_formula = "Sex + Mass+ LogPFOS * Temperature",
                           rand_formula = "(1|Aquarium.ID)",
                           p_adj_method = "BH", prv_cut = 0.3, 
                           group = NULL, struc_zero = FALSE, neg_lb = FALSE, 
                           alpha = 0.1, global = FALSE)


taxa_PFOS_temp <-output_PFOS_temp[["res"]]
taxa_PFOS_temp <-as.data.frame(taxa_PFOS_temp)

#write.csv(taxa_PFOS_temp,"/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis/ANCOMBC2_PFOS_temp_interaction_Lab.csv", row.names = F)

sig_df_p1<- taxa_PFOS_temp[taxa_PFOS_temp$`p_LogPFOS:Temperature26`< 0.05, ]
sig_df_p1$taxon   # "uncultured_o_Microtrichales" "Luteolibacter"         

sig_df_p2<- taxa_PFOS_temp[taxa_PFOS_temp$`p_LogPFOS:Temperature28.5`< 0.05, ]
sig_df_p2$taxon  #"uncultured_o_Rhizobiales"

sig_df_q1 <- taxa_PFOS_temp[taxa_PFOS_temp$`q_LogPFOS:Temperature26`< 0.1, ]
sig_df_q1$taxon   #0

sig_df_q2 <- taxa_PFOS_temp[taxa_PFOS_temp$`q_LogPFOS:Temperature28.5`< 0.1, ]
sig_df_q2$taxon   #0



##Visualization
######  3-panel plot  ######

#check the aggreated genus 
#unique
#d__Bacteria.p__Verrucomicrobiota.c__Verrucomicrobiae.o__Verrucomicrobiales.f__Rubritaleaceae.g__Luteolibacter
#d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.__.__

 
#duplicates
# uncultured_o_Microtrichales has a dupicate
#d__Bacteria.p__Actinobacteriota.c__Acidimicrobiia.o__Microtrichales.f__uncultured.g__uncultured
#d__Bacteria.p__Actinobacteriota.c__Acidimicrobiia.o__Microtrichales.__.__


#calculate the relative abundance using unrarefied table 
ASV_guts_rel<-as.matrix(ASV_new)
ASV_guts_rel<-make_relative(ASV_guts_rel)
ASV_guts_rel<-t(ASV_guts_rel)
ASV_guts_rel<-as.data.frame(ASV_guts_rel)
ASV_guts_rel<-rownames_to_column(ASV_guts_rel, var="Taxa")


#summarize the duplicates
taxa_to_combine <- c(
  "d__Bacteria.p__Actinobacteriota.c__Acidimicrobiia.o__Microtrichales.f__uncultured.g__uncultured",
  "d__Bacteria.p__Actinobacteriota.c__Acidimicrobiia.o__Microtrichales.__.__")

# Filter to just these two rows, then sum across them (column-wise) for each sample
combined_row <- ASV_guts_rel %>%
  filter(Taxa %in% taxa_to_combine) %>%
  summarise(across(-Taxa, sum, na.rm = TRUE)) %>%
  mutate(Taxa = "uncultured_o_Microtrichales", .before = 1)


#Together with all significant taxa
# The three single, already-resolved taxa (pulled directly, no combining needed)
taxa_single <- c(
  "d__Bacteria.p__Verrucomicrobiota.c__Verrucomicrobiae.o__Verrucomicrobiales.f__Rubritaleaceae.g__Luteolibacter",
  "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.__.__")


rows_single <- ASV_guts_rel %>%
  filter(Taxa %in% taxa_single)

# Combine with the previously built Sedimenticolaceae row
selected_taxa_df <- bind_rows(rows_single, combined_row)

# Check it
selected_taxa_df$Taxa

selected_taxa_df$Taxa <- c("Luteolibacter","uncultured_o_Rhizobiales", "uncultured_o_Microtrichales")

selected_taxa_df <- as.data.frame(selected_taxa_df)
selected_taxa_df <- column_to_rownames(selected_taxa_df, var= "Taxa")
selected_taxa_df <- t(selected_taxa_df)
selected_taxa_df <- as.data.frame(selected_taxa_df)
selected_taxa_df <- rownames_to_column(selected_taxa_df, var= "newID")

guts_anombc<-rownames_to_column(guts_anombc, var="newID")
all(selected_taxa_df$newID == guts_anombc$newID)  #[1] TRUE

 

#change it to long format
otu_long <- selected_taxa_df %>%
  pivot_longer(
    cols = -newID,        # all taxa columns
    names_to  = "taxa",
    values_to = "Rel_abun" )

Long_format_all<-left_join(otu_long, guts_anombc, by="newID" )
Long_format_all$Log_Rel_abun <- log10(Long_format_all$Rel_abun + 1e-5)

temp_colors <- c("24" = "#F18040", "26" = "#0072B2","28.5" = "#8CD0C3")



taxa_rel <- ggplot(Long_format_all, aes(x = LogPFOS, y = Log_Rel_abun)) +
  geom_point(aes(color = Temperature), alpha = 0.7, size = 1.6) +
  geom_smooth(aes(color = Temperature, group = Temperature),
              method = "lm", se = FALSE, linewidth = 0.9) +
  scale_color_manual(values = temp_colors) +
  facet_wrap(~ taxa, scales = "free_y") +
  labs(x = "Log-transformed PFOS",
       y = "Log-transformed relative abundance",
       color = "Water Temperature (°C)") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.text = element_text(size = 15),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 15),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 13))

 

ggsave(
  filename = "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/PFOS_temp_taxa_interaction_lab.svg",
  plot = taxa_rel,
  device = svglite::svglite,
  width = 16,
  height = 5,
  units = "in")


#########################  PFOA* temp  ######################### 
########################  among PFAS exposed group  ################ 

output_PFOA_temp<-ancombc2(data = phyloseq, assay_name = "counts", 
                           tax_level = "Genus", 
                           fix_formula = "Sex + Mass+ LogPFOA * Temperature",
                           rand_formula = "(1|Aquarium.ID)",
                           p_adj_method = "BH", prv_cut = 0.3, 
                           group = NULL, struc_zero = FALSE, neg_lb = FALSE, 
                           alpha = 0.1, global = FALSE)


taxa_PFOA_temp <-output_PFOA_temp[["res"]]
taxa_PFOA_temp <-as.data.frame(taxa_PFOA_temp)

#write.csv(taxa_PFOA_temp,"/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis/ANCOMBC2_PFOA_temp_interaction_Lab.csv", row.names = F)

sig_df_p1<- taxa_PFOA_temp[taxa_PFOA_temp$`p_LogPFOA:Temperature26`< 0.05, ]
sig_df_p1$taxon   # 0    

sig_df_p2<- taxa_PFOA_temp[taxa_PFOA_temp$`p_LogPFOA:Temperature28.5`< 0.05, ]
sig_df_p2$taxon  "Hyphomicrobium" "Nordella"  

sig_df_q1 <- taxa_PFOA_temp[taxa_PFOA_temp$`q_LogPFOA:Temperature26`< 0.1, ]
sig_df_q1$taxon    #0

sig_df_q2 <- taxa_PFOA_temp[taxa_PFOS_temp$`q_LogPFOA:Temperature28.5`< 0.1, ]
sig_df_q2$taxon   #0


##Visualization
######  2-panel plot  ######

#check the aggreated genus 
#unique
#d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__Hyphomicrobiaceae.g__Hyphomicrobium
#d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__Rhizobiales_Incertae_Sedis.g__Nordella



#calculate the relative abundance using unrarefied table 
ASV_guts_rel<-as.matrix(ASV_new)
ASV_guts_rel<-make_relative(ASV_guts_rel)
ASV_guts_rel<-t(ASV_guts_rel)
ASV_guts_rel<-as.data.frame(ASV_guts_rel)
ASV_guts_rel<-rownames_to_column(ASV_guts_rel, var="Taxa")
 
 
taxa_single <- c(
  "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__Hyphomicrobiaceae.g__Hyphomicrobium",
  "d__Bacteria.p__Proteobacteria.c__Alphaproteobacteria.o__Rhizobiales.f__Rhizobiales_Incertae_Sedis.g__Nordella")


selected_taxa_df <- ASV_guts_rel %>%
  filter(Taxa %in% taxa_single)
 
# Check it
selected_taxa_df$Taxa

selected_taxa_df$Taxa <- c( "Nordella","Hyphomicrobium")

selected_taxa_df <- as.data.frame(selected_taxa_df)
selected_taxa_df <- column_to_rownames(selected_taxa_df, var= "Taxa")
selected_taxa_df <- t(selected_taxa_df)
selected_taxa_df <- as.data.frame(selected_taxa_df)
selected_taxa_df <- rownames_to_column(selected_taxa_df, var= "newID")

guts_anombc<-rownames_to_column(guts_anombc, var="newID")
all(selected_taxa_df$newID == guts_anombc$newID)  #[1] TRUE



#change it to long format
otu_long <- selected_taxa_df %>%
  pivot_longer(
    cols = -newID,        # all taxa columns
    names_to  = "taxa",
    values_to = "Rel_abun" )

Long_format_all<-left_join(otu_long, guts_anombc, by="newID" )
Long_format_all$Log_Rel_abun <- log10(Long_format_all$Rel_abun + 1e-5)

temp_colors <- c("24" = "#F18040", "26" = "#0072B2","28.5" = "#8CD0C3")

Long_format_all$taxa <- factor(
  Long_format_all$taxa,
  levels = c("Hyphomicrobium", "Nordella", " "))


taxa_rel_pfoa <- ggplot(Long_format_all, aes(x = LogPFOA, y = Log_Rel_abun)) +
  geom_point(aes(color = Temperature), alpha = 0.7, size = 1.6) +
  geom_smooth(aes(color = Temperature, group = Temperature),
              method = "lm", se = FALSE, linewidth = 0.9) +
  scale_color_manual(values = temp_colors) +
  facet_wrap(~ taxa, nrow = 1, drop = FALSE, scales = "free_y") +
  labs(x = "Log-transformed PFOA",
       y = "Log-transformed relative abundance",
       color = "Water Temperature (°C)") +
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    strip.text = element_text(size = 15),
    axis.title = element_text(size = 15),
    axis.text = element_text(size = 15),
    legend.title = element_text(size = 13),
    legend.text = element_text(size = 13))

 



ggsave(
  filename = "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/PFOA_temp_taxa_interaction_lab.svg",
  plot = taxa_rel_pfoa,
  device = svglite::svglite,
  width = 3,
  height =3,
  units = "in")

 

p <- (taxa_rel/taxa_rel_pfoa ) +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(size = 30, face = "bold"),
    plot.tag.position = c(0.01, 0.99)
  )

p


ggsave(
  filename = "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated Field and Lab Data/Figures/PFOS_PFOA_temp_taxa_interaction_lab.svg",
  plot = p,
  device = svglite::svglite,
  width =  16,
  height =9,
  units = "in")




#########################  trt * temp  ######################### 
########################  among all samples  ################ 


##OTU Table requirements##
## row names : taxa names, any of the taxonomy level 
## column names: sample IDs
## make it as a matrix
Lab_metadata_guts<-read.csv("Lab_metadata_guts.csv",header=T)  #82 gut samples, 

ASV_new<-read.csv("Unrarefied_ASV_lab.csv", header=T,stringsAsFactors = FALSE)
merge<-merge(ASV_new,Lab_metadata_guts, by.x="realid", by.y="sampleid_single")
ASV_new<-merge[, 1:733]

ASV_new<-column_to_rownames(ASV_new, var="realid")

ASV_guts_ancombc<-t(ASV_new)
ASV_guts_ancombc<-as.matrix(ASV_guts_ancombc)

ASV_guts_ancombc_numeric <- apply(ASV_guts_ancombc, 2, as.numeric)
rownames(ASV_guts_ancombc_numeric) <- rownames(ASV_guts_ancombc)



#metadata
#row names : sample IDs
#column names: variables names
# make it as a data frame
guts_anombc<-merge[, -c(2:733)] 
guts_anombc<-column_to_rownames(guts_anombc, var = "realid")
guts_anombc<-as.data.frame(guts_anombc)

all(colnames(ASV_guts_ancombc_numeric) == rownames(guts_anombc))  #TRUE
all(rownames(ASV_guts_ancombc_numeric) == rownames(Taxa_name_new))  #TRUE


guts_anombc$Temperature<-as.factor(guts_anombc$Temperature)
guts_anombc$Aquarium.ID<-as.factor(guts_anombc$Aquarium.ID)
guts_anombc$Treatment<-as.factor(guts_anombc$Treatment)

phyloseq<-phyloseq(otu_table(ASV_guts_ancombc_numeric,taxa_are_rows = TRUE),tax_table(Taxa_name_new),sample_data(guts_anombc))

output_trt_temp<-ancombc2(data = phyloseq, assay_name = "counts", 
                           tax_level = "Genus", 
                           fix_formula = "Sex + Mass+ Treatment * Temperature",
                           rand_formula = "(1|Aquarium.ID)",
                           p_adj_method = "BH", prv_cut = 0.3, 
                           group = NULL, struc_zero = FALSE, neg_lb = FALSE, 
                           alpha = 0.1, global = FALSE)


taxa_trt_temp <-output_trt_temp[["res"]]
taxa_trt_temp <-as.data.frame(taxa_trt_temp)

#write.csv(taxa_trt_temp,"/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis/ANCOMBC2_trt_temp_interaction_Lab.csv", row.names = F)

sig_df_p1<- taxa_trt_temp[taxa_trt_temp$`p_TreatmentPFAS:Temperature`, ]
sig_df_p1$taxon   # 0      

 


############################################################################################################ 
############ PICRUST on field samples , only report the abundance results not prevalence ########## 
############################################################################################################ 

################################################################################################
######## Community-level pathway analysis: identify pathways associated with LogPFOS × Temperature     
################################################################################################

pathway_unstrat<-read_tsv("EC_MetaCyc_path_abun_unstrat_descrip_Field.tsv")   
sample_cols <- names(pathway_unstrat)[-(1:2)]
length(sample_cols)

 
pathway_unstrat <- pathway_unstrat[,-1]
pathway_unstrat <-column_to_rownames(pathway_unstrat, var="description")
pathway_unstrat <-t(pathway_unstrat)
pathway_unstrat <-as.data.frame(pathway_unstrat)
pathway_unstrat <-rownames_to_column(pathway_unstrat, var="SampleID")


#metadata among PFOS detected data
Field_metadata<-read.csv("Field_metadata.csv",header=T)
Field_metadata_gut<- filter(Field_metadata, SampleType =="Gut")
PFOS_detected_field <- Field_metadata_gut %>%
  filter(!is.na(perfluorooctane.sulfonic.acid.PFOS)) %>%
  mutate(Log10_PFOS = log10(perfluorooctane.sulfonic.acid.PFOS))
PFOS_detected_field <- PFOS_detected_field  %>%
  mutate(
    Water.temp...degC. = case_when(
      Site == "BR" ~ 24.57,
      Site == "BP" ~ 24.63,
      Site == "ST" ~ 22.57,
      Site == "WH" ~ 24.07,
      TRUE ~ Water.temp...degC.))

merge<-merge(pathway_unstrat, PFOS_detected_field, by.x="SampleID",by.y="newID")
pathway_unstrat <-merge[,c(1:539)]
PFOS_detected_field <-merge[,-c(2:539)]

 
PFOS_detected_field$Water.temp...degC.<-as.numeric(PFOS_detected_field$Water.temp...degC.)
PFOS_detected_field$Sex<-as.factor(PFOS_detected_field$Sex)
PFOS_detected_field$PFTA_TF<-as.factor(PFOS_detected_field$PFTA_TF)
summary(PFOS_detected_field)

PFOS_detected_field<-column_to_rownames(PFOS_detected_field, var="SampleID")
pathway_unstrat<-column_to_rownames(pathway_unstrat, var="SampleID")


fit_out <- maaslin3(
  input_data = pathway_unstrat,
  input_metadata = PFOS_detected_field,
  output = 'PFOS*Temp_field_picrust_output',
  formula = '~ Log10_PFOS * Water.temp...degC. + Sex + mass_g',
  plot_summary_plot = TRUE,
  plot_associations = TRUE)

 
 


#########################################################################################################
######## Community-level pathway analysis: identify pathways associated with PFTA(TF) × Temperature    
########  Among all samples 
#########################################################################################################
 

Field_metadata<-read.csv("Field_metadata.csv",header=T)
Field_metadata_gut<- filter(Field_metadata, SampleType =="Gut")


Field_metadata_gut <- Field_metadata_gut  %>%
  mutate(
    Water.temp...degC. = case_when(
      Site == "BR" ~ 24.57,
      Site == "BP" ~ 24.63,
      Site == "ST" ~ 22.57,
      Site == "WH" ~ 24.07,
      TRUE ~ Water.temp...degC.))

merge<-merge(pathway_unstrat, Field_metadata_gut, by.x="SampleID",by.y="newID")
pathway_unstrat <-merge[,c(1:539)]
Field_metadata_gut <-merge[,-c(2:539)]


Field_metadata_gut$Water.temp...degC.<-as.numeric(Field_metadata_gut$Water.temp...degC.)
Field_metadata_gut$Sex<-as.factor(Field_metadata_gut$Sex)
Field_metadata_gut$PFTA_TF<-as.factor(Field_metadata_gut$PFTA_TF)
summary(Field_metadata_gut)

Field_metadata_gut<-column_to_rownames(Field_metadata_gut, var="SampleID")
pathway_unstrat<-column_to_rownames(pathway_unstrat, var="SampleID")

fit_out <- maaslin3(
  input_data = pathway_unstrat,
  input_metadata = Field_metadata_gut,
  output = 'PFTA*Temp_field_picrust_output',
  formula = '~ PFTA_TF * Water.temp...degC. + Sex + mass_g',
  plot_summary_plot = TRUE,
  plot_associations = TRUE)




############################################################################################################ 
############ PICRUST on LAB samples    ########## 
############################################################################################################ 



################################################################################################
######## Community-level pathway analysis: identify pathways associated with LogPFOS × Temperature    
######## Among PFAS exposed sample
################################################################################################

pathway_unstrat<-read_tsv("EC_MetaCyc_path_abun_unstrat_descrip_Lab.tsv")   
sample_cols <- names(pathway_unstrat)[-(1:2)]
length(sample_cols)
 
#sport check passed: colSums(pathway_unstrat[,3]) 59.633499/760240.8 =  7.844028e-05
pathway_unstrat <- pathway_unstrat[,-1]
pathway_unstrat <-column_to_rownames(pathway_unstrat, var="description")
pathway_unstrat <-t(pathway_unstrat)
pathway_unstrat <-as.data.frame(pathway_unstrat)
pathway_unstrat <-rownames_to_column(pathway_unstrat, var="sampleid_single")


#metadata among PFOS detected data
Lab_metadata<-read.csv("Lab_metadata_guts.csv",header=T)
Lab_metadata$LogPFOS <- log10(Lab_metadata$PFOS.)
Lab_PFAS <- subset(Lab_metadata,  Treatment == "PFAS")   #n=57

merge<-merge(pathway_unstrat, Lab_PFAS, by="sampleid_single")
pathway_unstrat <-merge[,c(1:520)]
Lab_PFAS <-merge[,-c(2:520)]

Lab_PFAS$Temperature<-as.factor(Lab_PFAS$Temperature)
Lab_PFAS$Mass<-as.numeric(Lab_PFAS$Mass)
Lab_PFAS$Sex<-as.factor(Lab_PFAS$Sex)
Lab_PFAS$Aquarium.ID<-as.factor(Lab_PFAS$Aquarium.ID)

Lab_PFAS<-column_to_rownames(Lab_PFAS, var="sampleid_single")
pathway_unstrat<-column_to_rownames(pathway_unstrat, var="sampleid_single")

summary(Lab_PFAS)


fit_out <- maaslin3(
  input_data = pathway_unstrat,
  input_metadata = Lab_PFAS,
  output = 'PFOS*Temp_Lab_picrust_output',
  formula = '~ Sex+Mass + Temperature * LogPFOS  + (1 | Aquarium.ID)',
  plot_summary_plot = TRUE,
  plot_associations = TRUE,small_random_effects=TRUE)

 
sig_results<-read_tsv("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis/PFOSxTemp_Lab_picrust_output/significant_results.tsv")

all_results<-read_tsv("/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/R\ analysis/PFOSxTemp_Lab_picrust_output/all_results.tsv")

##make a forest plot on significant pathways
sig_results_filter <- sig_results %>%
  filter(
    name %in% c("Temperature26:LogPFOS", "Temperature28.5:LogPFOS"), model =="abundance")

sig_sig_results_filter <- sig_results_filter %>%
  filter(qval_individual < 0.1)
 
unique_sig_features <- unique(sig_sig_results_filter$feature)  #51


all_results_filter <- all_results %>%
  filter(
    name %in% c("Temperature26:LogPFOS", "Temperature28.5:LogPFOS"), model =="abundance")

all_results_unique <- all_results_filter %>%
  filter(feature %in% unique_sig_features)  #102

#use metacyc database for class info
data(MetaCyc_pathway_map)
MetaCyc_pathway_database<- as.data.frame(MetaCyc_pathway_map)
MetaCyc_pathway_database<-rownames_to_column(MetaCyc_pathway_database, var="Abbrev")

all_results<-merge(all_results_unique,MetaCyc_pathway_database, by.x="feature", by.y="pathway")


plot_df <- all_results%>%
  mutate(
    term_label  = dplyr::recode(name,
                         "Temperature26:LogPFOS" = "26°C vs 24°C",
                         "Temperature28.5:LogPFOS" = "28.5°C vs 24°C"),
    deviation    = coef - null_hypothesis,     # how far coef sits from the median — the "triangle"
    ci_low       = coef - 1.96 * stderr,
    ci_high      = coef + 1.96 * stderr)


pathway_order <- plot_df %>%
  distinct(feature, Superclass1, Superclass2) %>%
  arrange(Superclass1, Superclass2, feature) %>%
  pull(feature)

plot_df$feature <- factor(plot_df$feature, levels = pathway_order)

class_df <- plot_df %>%
  distinct(feature, Superclass1, Superclass2)

class_df$feature <- factor(class_df$feature, levels = pathway_order)


strip1 <- ggplot(class_df, aes(x = 1, y = feature, fill = Superclass1)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_brewer(palette = "Set2", name = "Superclass1") +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 13),
    legend.key.size = unit(0.7, "cm"))

n_classes2 <- length(unique(class_df$Superclass2))

# Combine two qualitative palettes to get enough TRULY distinct colors
paired_combined <- c(brewer.pal(12, "Paired"), brewer.pal(8, "Dark2"))[1:n_classes2]

strip2 <- ggplot(class_df, aes(x = 1, y = feature, fill = Superclass2)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_manual(values = paired_combined, name = "Superclass2") +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 15),
    legend.text = element_text(size = 13),
    legend.key.size = unit(0.7, "cm"))

plot_df_clean <- plot_df %>%
  filter(feature != "D-galacturonate degradation II")

plot_df_clean <- plot_df_clean %>%
  mutate(
    Significance = case_when(
      `qval_individual` > 0.1 ~ "q-value > 0.1",
      `qval_individual` <= 0.1 ~ "q-value ≤ 0.1",
      TRUE ~ NA_character_
    ),
    Significance = factor(
      Significance,
      levels = c("q-value ≤ 0.1", "q-value > 0.1")))




main_plot <- ggplot(plot_df_clean, aes(y = feature)) +
  
  # Confidence intervals
  geom_errorbar(
    aes(
      x = coef,
      xmin = ci_low,
      xmax = ci_high,
      color = term_label,
      linetype = Significance,
      group = term_label
    ),
    orientation = "y",
    position = position_dodge(width = 0.6),
    width = 0,
    linewidth = 0.5
  ) +
  
  # Coefficient points
  geom_point(
    aes(
      x = coef,
      color = term_label,
      group = term_label
    ),
    position = position_dodge(width = 0.6),
    size = 2,
    shape = 16
  ) +
  
  # Temperature contrast colors
  scale_color_manual(
    values = c(
      "26°C vs 24°C" = "#E69F00",
      "28.5°C vs 24°C" = "#0072B2"
    )
  ) +
  
  # Significance line types
  scale_linetype_manual(
    values = c(
      "q-value ≤ 0.1" = "solid",
      "q-value > 0.1" = "dotted"
    ),
    name = "Significance",
    drop = FALSE
  ) +
  
  labs(
    x = "Coefficient",
    y = NULL,
    color = "Temperature contrast"
  ) +
  
  theme_bw(base_size = 15) +
  theme(
    axis.text.y = element_text(size = 15),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  )

final_plot <- strip1 + strip2 + main_plot +
  plot_layout(widths = c(0.05, 0.05, 1), guides = "collect")
final_plot 


ggsave(
  "/Users/sihanbu/Library/CloudStorage/OneDrive-UniversityofConnecticut/Research/LISS/2026Aug26_Intergrated\ Field\ and\ Lab\ Data/Figures/PICRUSt2_PFOS_Temp_coefficients_3.png",
  plot = final_plot ,
  width = 20,
  height = 18,
  dpi=500,
  units = "in")



################################################################################################
######## Community-level pathway analysis: identify pathways associated with LogPFOA × Temperature    
######## Among PFAS exposed sample
################################################################################################

pathway_unstrat<-read_tsv("EC_MetaCyc_path_abun_unstrat_descrip_Lab.tsv")   
sample_cols <- names(pathway_unstrat)[-(1:2)]
length(sample_cols)

pathway_rel <- pathway_unstrat
for (s in sample_cols) {
  pathway_rel[[s]] <- pathway_unstrat[[s]] / sum(pathway_unstrat[[s]], na.rm = TRUE)
}

#sport check passed: colSums(pathway_unstrat[,3]) 59.633499/760240.8 =  7.844028e-05
pathway_rel <- pathway_rel[,-1]
pathway_rel <-column_to_rownames(pathway_rel, var="description")
pathway_rel <-t(pathway_rel)
pathway_rel <-as.data.frame(pathway_rel)
pathway_rel <-rownames_to_column(pathway_rel, var="sampleid_single")


#metadata among PFOS detected data
Lab_metadata<-read.csv("Lab_metadata_guts.csv",header=T)
Lab_metadata$LogPFOA <- log10(Lab_metadata$PFOA)
Lab_PFAS <- subset(Lab_metadata,  Treatment == "PFAS")   #n=57

merge<-merge(pathway_rel, Lab_PFAS, by="sampleid_single")
pathway_rel <-merge[,c(1:520)]
Lab_PFAS <-merge[,-c(2:520)]

Lab_PFAS$Temperature<-as.factor(Lab_PFAS$Temperature)
Lab_PFAS$Mass<-as.numeric(Lab_PFAS$Mass)
Lab_PFAS$Sex<-as.factor(Lab_PFAS$Sex)
Lab_PFAS$Aquarium.ID<-as.factor(Lab_PFAS$Aquarium.ID)

Lab_PFAS<-column_to_rownames(Lab_PFAS, var="sampleid_single")
pathway_rel<-column_to_rownames(pathway_rel, var="sampleid_single")

summary(Lab_PFAS)


fit_out <- maaslin3(
  input_data = pathway_rel,
  input_metadata = Lab_PFAS,
  output = 'PFOA*Temp_Lab_picrust_Maaslin3_output',
  formula = '~ Sex+Mass + Temperature * LogPFOA  + (1 | Aquarium.ID)',
  plot_summary_plot = TRUE,
  plot_associations = TRUE,
  small_random_effects=TRUE)


