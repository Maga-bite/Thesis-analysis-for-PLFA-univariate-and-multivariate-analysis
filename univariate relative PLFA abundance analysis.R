install.packages("ggplot2")
install.packages("tidyverse")
install.packages("lme4")
install.packages("lmerTest")
install.packages("emmeans")

################################################################################

setwd("C:/Users/Tommy/Desktop/RE_ File PLFA/file dati wd")
list.files()

file <- file.choose(new = FALSE) #to manually select the file

data <- read.csv( file,  header = TRUE,  dec = ".",  sep = ";",  na.strings = c("#N/A", "NA", ""))

PLFA <- data[, c(1:10, 12:16, 18, 19, 22, 24:26, 28, 30:32)] #exclusion of the standards and the PLFA under 0.5%

colnames(PLFA) <- c(  "Gram_pos",                    # 1  iC14.0
                      "General_biomass",             # 2  C14.0
                      "Gram_pos",                    # 3  iC15.0
                      "Gram_pos",                    # 4  aC15.0
                      "Unspecified",                 # 5  met.C15.0
                      "General_biomass",             # 6  C15.0
                      "Gram_pos",                    # 7  iC16.0
                      "Unspecified",                 # 8  iC16.1w6
                      "General_biomass",             # 9  C16.0
                      "Unspecified",                 # 10 C16.1w9t
                      "Unspecified",                 # 11 C16.1w9c
                      "Mixed_Gram_neg_Actino",       # 12 C16.1w7c.16.0.10me
                      "AMF",                         # 13 C16.1w5c
                      "Gram_pos",                    # 14 iC17.0
                      "Gram_pos",                    # 15 aC17.0
                      "General_biomass",             # 16 C17.0
                      "Mixed_Gram_neg_Actino",       # 17 Cy17.0.C17.1w8c.17.0.10me
                      "General_biomass",             # 18 C18.0
                      "Fungi",                       # 19 C18.1w9c
                      "Gram_neg",                    # 20 C18.1w7c
                      "Unspecified",                 # 21 C18.1w5c
                      "Fungi",                       # 22 C18.2w6c9c
                      "Unspecified",                 # 23 C19.1w9c
                      "Unspecified",                 # 24 C18.3w3c6c9c
                      "General_biomass"              # 25 C20.0
)

rownames(PLFA) <- c(
  "A-1", "A-2", "A-3", "A-4", "A-5", "A-6", "A-7", "A-8",
  "B-1", "B-2", "B-3", "B-4", "B-5", "B-6", "B-7", "B-8",
  "C-1", "C-2", "C-3", "C-4", "C-5", "C-6", "C-7", "C-8",
  "D-1", "D-2", "D-3", "D-4", "D-5", "D-6", "D-7", "D-8",
  "E-1", "E-2", "E-3", "E-4", "E-5", "E-6", "E-7", "E-8",
  "F-1", "F-2", "F-3", "F-4", "F-5", "F-6", "F-7", "F-8")

sapply(PLFA, class) #to check if the values N/A are considered as numbers or charachters

# CHECK: how many negative values there are (they are set to 0 below)
sum(PLFA < 0, na.rm = TRUE)

# Negative values -> 0 (must be done BEFORE summing the groups)
PLFA[!is.na(PLFA) & PLFA < 0] <- 0

# NA -> 0
PLFA[is.na(PLFA)] <- 0

# Sum PLFAs belonging to the same microbial group
data_group <- as.data.frame(t(rowsum(t(PLFA), group = colnames(PLFA), na.rm = TRUE)))

# Calculate Fungi:Bacteria ratio
data_group$FB_ratio <- ( data_group$Fungi + data_group$AMF) / 
  ( data_group$Gram_pos +
      data_group$Gram_neg +
      data_group$Mixed_Gram_neg_Actino )

# Total bacteria (Gram+ + Gram- + mixed Gram-/Actino) and total fungi (Fungi + AMF)
# calculated here so that they are also available in PLFA_long for the plots
data_group$Bacteria_total <- data_group$Gram_pos + data_group$Gram_neg +
  data_group$Mixed_Gram_neg_Actino

data_group$Fungal_total <- data_group$Fungi + data_group$AMF


#to have a data frame that differs between the different groups and sample

#function [sub(pattern, replacement, x] has three components:
#pattern
#replacement: what you replace it with
#x: is what object or vector u are working with.

# Extract group letter
data_group$Group <- sub("-.*", "", rownames(data_group))

# Extract sample number
data_group$Sample <- sub(".*-", "", rownames(data_group))

data_group[, c("Sample", "Group")] #To check
#can be used even with the actual site names

# CHECK:
data_group[, c("Group")]

data_group$Group <- factor(
  data_group$Group,
  levels = c("A", "B", "C", "D", "E", "F"),
  labels = c("Fagiana", "Gavia", "Malga Coot", "Tribil", "Torricchio", "Val Venosta")
)

levels(data_group$Group)

table(data_group$Group)   # dovrebbe dare 8 campioni per area

group <- data_group$Group

# CHECK:

data_group[, c("Group")]

# ADD TREATMENT
data_group$Treatment <- c(
  "Control",
  "Drought",
  "Control",
  "Drought",
  "Control",
  "Drought",
  "Drought",
  "Control",
  "Drought",
  "Control",
  "Control",
  "Drought",
  "Control",
  "Drought",
  "Drought",
  "Control",
  "Drought",
  "Control",
  "Drought",
  "Drought",
  "Control",
  "Control",
  "Control",
  "Drought",
  "Control",
  "Drought",
  "Control",
  "Drought",
  "Control",
  "Drought",
  "Control",
  "Drought",
  "Drought",
  "Control",
  "Drought",
  "Control",
  "Drought",
  "Control",
  "Control",
  "Drought",
  "Drought",
  "Control",
  "Drought",
  "Control",
  "Drought",
  "Drought",
  "Control",
  "Control")

# Make Treatment a factor
data_group$Treatment <- factor(
  data_group$Treatment,
  levels = c("Control", "Drought"))

#to visualize and check the association
data_group[, c("Sample", "Group", "Treatment")]

library(ggplot2)
library(tidyverse)

PLFA_long <- data_group %>%
  pivot_longer(
    cols = c( "Gram_pos", "Gram_neg",
              "Mixed_Gram_neg_Actino",
              "Fungi",
              "AMF",
              "General_biomass",
              "Unspecified",
              "Bacteria_total",
              "Fungal_total",
              "FB_ratio" ),
    names_to = "Microbial_group",
    values_to = "Abundance" )

View(PLFA_long)

Treatment_fill_scale <- scale_fill_manual(values = c(
  "Control"   = "#2A788E", 
  "Drought" = "#5DC863"  
))


################################################################################
#Plotting of the data
################################################################################

#THIS PLOT IS TO SEE THE GENERAL STATE OF THE DIFFERENT SITES 
#WITHOUT THE ACTUAL EFFECT OF THE SITE EFFECT
#to get an idea for each microbial group how much there is of it and in what scale


#fast plot to see the abundance in PLFA nmol of each group 

overview_plot <- ggplot( filter(PLFA_long, !Microbial_group %in% c("Bacteria_total", "Fungal_total")),
                         aes( x = Group,    y = Abundance,    fill = Group  )) +
  geom_boxplot( alpha = 0.7,    outlier.shape = NA  ) +
  stat_boxplot( geom = "errorbar",    width = 0.35,    linewidth = 0.35) +
  geom_jitter( width = 0.12,    size = 1.3,    alpha = 0.6  ) +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x" ) +
  theme_bw() +  
  theme(  panel.grid = element_blank(),    legend.position = "bottom") +
  guides( fill = guide_legend(nrow = 1)  ) +
  xlab("Group") +  ylab(expression("PLFA abundance (nmol g"^{-1}*" soil)"))

overview_plot

B1 <- PLFA_long %>%
  filter(Microbial_group == "Gram_pos") %>%
  ggplot(aes( x = Group,    y = Abundance,    fill = Group )) +
  geom_boxplot( alpha = 0.7,    outlier.shape = NA  ) +
  stat_boxplot( geom = "errorbar",    width = 0.35,    linewidth = 0.35  ) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x", labeller = as_labeller(c(
                 Gram_pos = "Gram-positive bacteria" ))) +
  theme( panel.grid = element_blank(), legend.position = "none" ) +
  scale_y_continuous(
    limits = c(0, NA),  breaks = function(x) pretty(x, n = 6)  ) +
  labs( x = "",    y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

B1

# Gram-negative bacteria
B2 <- PLFA_long %>%
  filter(Microbial_group == "Gram_neg") %>%
  ggplot(aes(x = Group, y = Abundance, fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  stat_boxplot(geom = "errorbar", width = 0.35, linewidth = 0.35) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap( ~ Microbial_group, scales = "free_y",  axes = "all_x",
              axis.labels = "all_x", labeller = as_labeller(c(
                Gram_neg = "Gram-negative bacteria" ))) +
  theme( panel.grid = element_blank(), legend.position = "none" ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 6)) +
  labs( x = "", y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

B2


# FB Ratio
B3 <- PLFA_long %>%
  filter(Microbial_group == "FB_ratio") %>%
  ggplot(aes(x = Group, y = Abundance, fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  stat_boxplot(geom = "errorbar", width = 0.35, linewidth = 0.35) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap( ~ Microbial_group, scales = "free_y", axes = "all_x",
              axis.labels = "all_x", labeller = as_labeller(c( 
                FB_ratio = "Ratio Fungi-Bacteria" ))) +
  theme( panel.grid = element_blank(), legend.position = "none" ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 6)) +
  labs( x = "", y = expression("Fungi-Bacteria Ratio")
  )

B3


# Fungi
B4 <- PLFA_long %>%
  filter(Microbial_group == "Fungi") %>%
  ggplot(aes(x = Group, y = Abundance, fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  stat_boxplot(geom = "errorbar", width = 0.35, linewidth = 0.35) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap( ~ Microbial_group, scales = "free_y", axes = "all_x",
              axis.labels = "all_x",labeller = as_labeller(c(
                Fungi = "Fungi"))) +
  theme( panel.grid = element_blank(), legend.position = "none" ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 6)) +
  labs( x = "", y = expression("PLFA abundance (nmol g"^{-1}*" soil)"))

B4


# General biomass
B5 <- PLFA_long %>%
  filter(Microbial_group == "General_biomass") %>%
  ggplot(aes(x = Group, y = Abundance, fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  stat_boxplot(geom = "errorbar", width = 0.35, linewidth = 0.35) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap( ~ Microbial_group, scales = "free_y", axes = "all_x",
              axis.labels = "all_x", labeller = as_labeller(c( 
                General_biomass = "General microbial biomass" ))) +
  theme( panel.grid = element_blank(), legend.position = "none" ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 6)) +
  labs( x = "", y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

B5


# Unspecified PLFAs
B6 <- PLFA_long %>%
  filter(Microbial_group == "Unspecified") %>%
  ggplot(aes(x = Group, y = Abundance, fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  stat_boxplot(geom = "errorbar", width = 0.35, linewidth = 0.35) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap( ~ Microbial_group, scales = "free_y", axes = "all_x",
              axis.labels = "all_x", labeller = as_labeller(c(
                Unspecified = "Unspecified PLFAs" ))) +
  theme( panel.grid = element_blank(), legend.position = "none" ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 6)) +
  labs( x = "", y = expression("PLFA abundance (nmol g"^{-1}*" soil)"))

B6

# AMF
B7 <- PLFA_long %>%
  filter(Microbial_group == "AMF") %>%
  ggplot(aes(x = Group, y = Abundance, fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  stat_boxplot(geom = "errorbar", width = 0.35, linewidth = 0.35) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap( ~ Microbial_group, scales = "free_y", axes = "all_x",
              axis.labels = "all_x", labeller = as_labeller(c(
                AMF = "AMF" ))) +
  theme( panel.grid = element_blank(), legend.position = "none" ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 6)) +
  labs( x = "", y = expression("PLFA abundance (nmol g"^{-1}*" soil)"))

B7


# Total bacteria
B8 <- PLFA_long %>%
  filter(Microbial_group == "Bacteria_total") %>%
  ggplot(aes(x = Group, y = Abundance, fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  stat_boxplot(geom = "errorbar", width = 0.35, linewidth = 0.35) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap( ~ Microbial_group, scales = "free_y", axes = "all_x",
              axis.labels = "all_x", labeller = as_labeller(c(
                Bacteria_total = "Total bacteria" ))) +
  theme( panel.grid = element_blank(), legend.position = "none" ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 6)) +
  labs( x = "", y = expression("PLFA abundance (nmol g"^{-1}*" soil)"))

B8


# Total fungi
B9 <- PLFA_long %>%
  filter(Microbial_group == "Fungal_total") %>%
  ggplot(aes(x = Group, y = Abundance, fill = Group)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  stat_boxplot(geom = "errorbar", width = 0.35, linewidth = 0.35) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap( ~ Microbial_group, scales = "free_y", axes = "all_x",
              axis.labels = "all_x", labeller = as_labeller(c(
                Fungal_total = "Total fungi" ))) +
  theme( panel.grid = element_blank(), legend.position = "none" ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 6)) +
  labs( x = "", y = expression("PLFA abundance (nmol g"^{-1}*" soil)"))

B9


library(patchwork)

# Row 1: Gram+, Gram-, AMF, legend
# Row 2: Total bacteria, Total fungi, F:B ratio, General biomass
# Regular 4-column grid: each letter is a cell, so all the panels have the same size
layout_sites <- "
ABCH
DEFG
"

# guide_area() is the cell H, where the common legend is placed
general_abundance_sites <- B1 + B2 + B7 + B8 + B9 + B3 + B5 + guide_area() +
  plot_layout(design = layout_sites, widths = 1, heights = 1, guides = "collect") &
  theme(legend.position = "right",
        legend.direction = "vertical",
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12),
        legend.key.size = unit(0.9, "cm"),
        axis.text.x = element_text(angle = 30, hjust = 1)) &
  guides(fill = guide_legend(ncol = 1, title = "Site"))

general_abundance_sites

################################################################################
#THIS PLOT IS TO SEE THE GENERAL EFFECT OF DROUGHT COMPARED TO THE CONTROL 
#WITHOUT THE ACTUAL EFFECT OF THE SITE EFFECT
################################################################################

# Gram+
p1 <- PLFA_long %>%
  filter(Microbial_group == "Gram_pos") %>%
  ggplot(aes( x = Treatment,    y = Abundance,    fill = Treatment  )) +
  geom_boxplot( alpha = 0.7,    outlier.shape = NA  ) +
  stat_boxplot( geom = "errorbar",    width = 0.35,    linewidth = 0.35  ) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x", labeller = as_labeller(c(
                 Gram_pos = "Gram-positive bacteria" )) ) +
  Treatment_fill_scale +
  theme( panel.grid = element_blank() ) +
  scale_y_continuous(
    limits = c(0, NA),  breaks = function(x) pretty(x, n = 6)  ) +
  labs(    x = "",    y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

p1


# Gram-
p2 <- PLFA_long %>%
  filter(Microbial_group == "Gram_neg") %>%
  ggplot(aes( x = Treatment,    y = Abundance,    fill = Treatment  )) +
  geom_boxplot( alpha = 0.7,    outlier.shape = NA  ) +
  stat_boxplot( geom = "errorbar",    width = 0.35,    linewidth = 0.35  ) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x", labeller = as_labeller(c(
                 Gram_neg = "Gram-negative bacteria" )) ) +
  Treatment_fill_scale +
  theme( panel.grid = element_blank() ) +
  scale_y_continuous(
    limits = c(0, NA),  breaks = function(x) pretty(x, n = 4)  ) +
  labs(    x = "",    y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

p2

# FB RATIO
p3 <- PLFA_long %>%
  filter(Microbial_group == "FB_ratio") %>%
  ggplot(aes( x = Treatment,    y = Abundance,    fill = Treatment  )) +
  geom_boxplot( alpha = 0.7,    outlier.shape = NA  ) +
  stat_boxplot( geom = "errorbar",    width = 0.35,    linewidth = 0.35  ) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x", labeller = as_labeller(c(
                 FB_ratio = "Ratio Fungi-Bacteria" )) ) +
  Treatment_fill_scale +
  theme( panel.grid = element_blank() ) +
  scale_y_continuous(
    limits = c(0, NA),  breaks = function(x) pretty(x, n = 3)  ) +
  labs(    x = "",    y = expression("Fungi-Bacteria Ratio")
  )

p3

# Fungi
p4 <- PLFA_long %>%
  filter(Microbial_group == "Fungi") %>%
  ggplot(aes( x = Treatment,    y = Abundance,    fill = Treatment  )) +
  geom_boxplot( alpha = 0.7,    outlier.shape = NA  ) +
  stat_boxplot( geom = "errorbar",    width = 0.35,    linewidth = 0.35  ) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x", labeller = as_labeller(c(
                 Fungi = "Fungi" )) ) +
  Treatment_fill_scale +
  theme( panel.grid = element_blank() ) +
  scale_y_continuous(
    limits = c(0, NA),  breaks = function(x) pretty(x, n = 3)  ) +
  labs(    x = "",    y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

p4

# General biomass
p5 <- PLFA_long %>%
  filter(Microbial_group == "General_biomass") %>%
  ggplot(aes( x = Treatment,    y = Abundance,    fill = Treatment  )) +
  geom_boxplot( alpha = 0.7,    outlier.shape = NA  ) +
  stat_boxplot( geom = "errorbar",    width = 0.35,    linewidth = 0.35  ) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x", labeller = as_labeller(c(
                 General_biomass = "General microbial biomass" )) ) +
  Treatment_fill_scale +
  theme( panel.grid = element_blank() ) +
  scale_y_continuous(
    limits = c(0, NA),  breaks = function(x) pretty(x, n = 3)  ) +
  labs(    x = "",    y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

p5

# Unspecified
p6 <- PLFA_long %>%
  filter(Microbial_group == "Unspecified") %>%
  ggplot(aes( x = Treatment,    y = Abundance,    fill = Treatment  )) +
  geom_boxplot( alpha = 0.7,    outlier.shape = NA  ) +
  stat_boxplot( geom = "errorbar",    width = 0.35,    linewidth = 0.35  ) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x", labeller = as_labeller(c(
                 Unspecified = "Unspecified PLFAs" )) ) +
  Treatment_fill_scale +
  theme( panel.grid = element_blank() ) +
  scale_y_continuous(
    limits = c(0, NA),  breaks = function(x) pretty(x, n = 7)  ) +
  labs(    x = "",    y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

p6

# AMF
p7 <- PLFA_long %>%
  filter(Microbial_group == "AMF") %>%
  ggplot(aes( x = Treatment,    y = Abundance,    fill = Treatment  )) +
  geom_boxplot( alpha = 0.7,    outlier.shape = NA  ) +
  stat_boxplot( geom = "errorbar",    width = 0.35,    linewidth = 0.35  ) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x", labeller = as_labeller(c(
                 AMF = "AMF" )) ) +
  Treatment_fill_scale +
  theme( panel.grid = element_blank() ) +
  scale_y_continuous(
    limits = c(0, NA),  breaks = function(x) pretty(x, n = 6)  ) +
  labs(    x = "",    y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

p7

# Total bacteria
p8 <- PLFA_long %>%
  filter(Microbial_group == "Bacteria_total") %>%
  ggplot(aes( x = Treatment,    y = Abundance,    fill = Treatment  )) +
  geom_boxplot( alpha = 0.7,    outlier.shape = NA  ) +
  stat_boxplot( geom = "errorbar",    width = 0.35,    linewidth = 0.35  ) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x", labeller = as_labeller(c(
                 Bacteria_total = "Total bacteria" )) ) +
  Treatment_fill_scale +
  theme( panel.grid = element_blank() ) +
  scale_y_continuous(
    limits = c(0, NA),  breaks = function(x) pretty(x, n = 6)  ) +
  labs(    x = "",    y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

p8

# Total fungi
p9 <- PLFA_long %>%
  filter(Microbial_group == "Fungal_total") %>%
  ggplot(aes( x = Treatment,    y = Abundance,    fill = Treatment  )) +
  geom_boxplot( alpha = 0.7,    outlier.shape = NA  ) +
  stat_boxplot( geom = "errorbar",    width = 0.35,    linewidth = 0.35  ) +
  geom_jitter(width = 0.1, size = 2, color = "#440154", alpha = 0.6) +
  theme_bw() +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x", labeller = as_labeller(c(
                 Fungal_total = "Total fungi" )) ) +
  Treatment_fill_scale +
  theme( panel.grid = element_blank() ) +
  scale_y_continuous(
    limits = c(0, NA),  breaks = function(x) pretty(x, n = 6)  ) +
  labs(    x = "",    y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

p9

library(patchwork)

# Row 1: Gram+, Gram-, AMF, legend
# Row 2: Total bacteria, Total fungi, F:B ratio, General biomass
# Regular 4-column grid: each letter is a cell, so all the panels have the same size
layout_treatment <- "
ABCH
DEFG
"

# guide_area() is the cell H, where the common legend is placed
general_abundance_with_factor <- p1 + p2 + p7 + p8 + p9 + p3 + p5 + guide_area() +
  plot_layout(design = layout_treatment, widths = 1, heights = 1, guides = "collect") &
  theme(legend.position = "right",
        legend.direction = "vertical",
        legend.title = element_text(size = 14),
        legend.text = element_text(size = 12),
        legend.key.size = unit(0.9, "cm")) &
  guides(fill = guide_legend(ncol = 1))

# Display combined plot
general_abundance_with_factor

################################################################################  
# TRYING TO GRAPH THE EFFECT OF THE TREATMENT ON THE BACTERIA AND THE FUNGI/BACTERIA RATIO
################################################################################

g1 <- PLFA_long %>%
  filter(Microbial_group == "Gram_pos") %>%
  ggplot(aes(x = Group, y = Abundance, fill = Treatment)) +
  geom_boxplot( alpha = 0.7, outlier.shape = NA, width = 0.6, position = position_dodge(width = 0.75) ) +
  stat_boxplot( geom = "errorbar", width = 0.35, linewidth = 0.35, position = position_dodge(width = 0.75) ) +
  geom_point( position = position_jitterdodge( jitter.width = 0.1, dodge.width = 0.75, seed = 123 ),
              size = 2, color = "#440154", alpha = 0.6) +
  scale_fill_manual(values = c(
    "Control"   = "#2A788E", 
    "Drought" = "#5DC863" )) +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x", labeller = as_labeller(c(
                 Gram_pos = "Gram-positive bacteria" )) ) +
  theme( panel.grid = element_blank() ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 5) ) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  labs(    x = "",    y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

g1

g2 <- PLFA_long %>%
  filter(Microbial_group == "Gram_neg") %>%
  ggplot(aes(x = Group, y = Abundance, fill = Treatment)) +
  geom_boxplot( alpha = 0.7, outlier.shape = NA, width = 0.6, position = position_dodge(width = 0.75) ) +
  stat_boxplot( geom = "errorbar", width = 0.35, linewidth = 0.35, position = position_dodge(width = 0.75) ) +
  geom_point( position = position_jitterdodge( jitter.width = 0.1, dodge.width = 0.75, seed = 123 ),
              size = 2, color = "#440154", alpha = 0.6) +
  scale_fill_manual(values = c(
    "Control"   = "#2A788E", 
    "Drought" = "#5DC863" )) +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x", labeller = as_labeller(c(
                 Gram_neg = "Gram-negative bacteria" )) ) +
  theme( panel.grid = element_blank() ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 5) ) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  labs(    x = "",    y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

g2


g3 <- PLFA_long %>%
  filter(Microbial_group == "FB_ratio") %>%
  ggplot(aes(x = Group, y = Abundance, fill = Treatment)) +
  geom_boxplot( alpha = 0.7, outlier.shape = NA, width = 0.6, position = position_dodge(width = 0.75) ) +
  stat_boxplot( geom = "errorbar", width = 0.35, linewidth = 0.35, position = position_dodge(width = 0.75) ) +
  geom_point( position = position_jitterdodge( jitter.width = 0.1, dodge.width = 0.75, seed = 123 ),
              size = 2, color = "#440154", alpha = 0.6) +
  scale_fill_manual(values = c(
    "Control"   = "#2A788E", 
    "Drought" = "#5DC863" )) +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x", labeller = as_labeller(c(
                 FB_ratio = "Ratio Fungi-Bacteria" )) ) +
  theme( panel.grid = element_blank() ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 5) ) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  labs(    x = "",    y = expression("Fungi-Bacteria Ratio")
  )

g3


g1/g2/g3

combined_plot <- (
  g1 / g2 / g3
) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")


combined_plot

# AMF
g4 <- PLFA_long %>%
  filter(Microbial_group == "AMF") %>%
  ggplot(aes(x = Group, y = Abundance, fill = Treatment)) +
  geom_boxplot( alpha = 0.7, outlier.shape = NA, width = 0.6, position = position_dodge(width = 0.75) ) +
  stat_boxplot( geom = "errorbar", width = 0.35, linewidth = 0.35, position = position_dodge(width = 0.75) ) +
  geom_point( position = position_jitterdodge( jitter.width = 0.1, dodge.width = 0.75, seed = 123 ),
              size = 2, color = "#440154", alpha = 0.6) +
  Treatment_fill_scale +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x", labeller = as_labeller(c(
                 AMF = "AMF" )) ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 5) ) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  labs(    x = "",    y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

g4

# Total bacteria
g5 <- PLFA_long %>%
  filter(Microbial_group == "Bacteria_total") %>%
  ggplot(aes(x = Group, y = Abundance, fill = Treatment)) +
  geom_boxplot( alpha = 0.7, outlier.shape = NA, width = 0.6, position = position_dodge(width = 0.75) ) +
  stat_boxplot( geom = "errorbar", width = 0.35, linewidth = 0.35, position = position_dodge(width = 0.75) ) +
  geom_point( position = position_jitterdodge( jitter.width = 0.1, dodge.width = 0.75, seed = 123 ),
              size = 2, color = "#440154", alpha = 0.6) +
  Treatment_fill_scale +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x", labeller = as_labeller(c(
                 Bacteria_total = "Total bacteria" )) ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 5) ) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  labs(    x = "",    y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

g5

# Total fungi
g6 <- PLFA_long %>%
  filter(Microbial_group == "Fungal_total") %>%
  ggplot(aes(x = Group, y = Abundance, fill = Treatment)) +
  geom_boxplot( alpha = 0.7, outlier.shape = NA, width = 0.6, position = position_dodge(width = 0.75) ) +
  stat_boxplot( geom = "errorbar", width = 0.35, linewidth = 0.35, position = position_dodge(width = 0.75) ) +
  geom_point( position = position_jitterdodge( jitter.width = 0.1, dodge.width = 0.75, seed = 123 ),
              size = 2, color = "#440154", alpha = 0.6) +
  Treatment_fill_scale +
  facet_wrap(  ~ Microbial_group,    scales = "free_y", axes = "all_x",
               axis.labels = "all_x", labeller = as_labeller(c(
                 Fungal_total = "Total fungi" )) ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 5) ) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  labs(    x = "",    y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

g6

# Row 1: Gram+, Gram-
# Row 2: AMF, Total bacteria
# Row 3: Total fungi, F:B ratio
combined_plot_all <- g1 + g2 + g4 + g5 + g6 + g3 +
  plot_layout(ncol = 2, widths = 1, heights = 1, guides = "collect") &
  theme(legend.position = "bottom")

combined_plot_all



################################################################################
#STATISTICAL ANALYSIS
################################################################################

# Packages
library(lme4)
library(lmerTest)
library(emmeans)

# Make sure variables are factors
PLFA_long$Group <- factor(PLFA_long$Group)

PLFA_long$Treatment <- factor(
  PLFA_long$Treatment,
  levels = c("Control", "Drought")
)

################################################################################
# LINEAR MIXED MODELS
################################################################################

library(nlme)

# Fungal_total and Bacteria_total are already calculated at the beginning of the script


# Gram positive
m_grampos <- lme(
  Gram_pos ~ Treatment, random = ~1 | Group, data = data_group
)

# Gram negative
m_gramneg <- lme(
  Gram_neg ~ Treatment, random = ~1 | Group, data = data_group
)

# AMF
m_AMF <- lme(
  AMF ~ Treatment, random = ~1 | Group, data = data_group
)

# Total bacteria (Gram+ + Gram- + mixed Gram-/Actino)
m_bact_tot <- lme(
  Bacteria_total ~ Treatment, random = ~1 | Group, data = data_group
)

# Total fungi (Fungi + AMF)
m_fungi_total <- lme(
  Fungal_total ~ Treatment, random = ~1 | Group, data = data_group
)

# Fungi:Bacteria ratio
m_FB <- lme(
  FB_ratio ~ Treatment, random = ~1 | Group, data = data_group
)

# General microbial biomass
m_general <- lme(
  General_biomass ~ Treatment, random = ~1 | Group, data = data_group
)

# Unspecified microbial PLFAs
m_unspecified <- lme( 
  Unspecified ~ Treatment, random = ~1 | Group, data = data_group
)


################################################################################
#Statistical analysis done with linear mixed models
################################################################################

summary(m_grampos)
anova(m_grampos)

plot(
  m_grampos,
  resid(., scaled = TRUE) ~ fitted(.),
  abline = 0
)

plot(ranef(m_grampos))

qqnorm(m_grampos)

shapiro.test(resid(m_grampos))

#not normal needs to be transformed

m_grampos_log <- lme(
  log(Gram_pos) ~ Treatment,  random = ~1 | Group,  data = data_group)

summary(m_grampos_log)

anova(m_grampos_log)

plot(
  m_grampos_log,  resid(., scaled = TRUE) ~ fitted(.),  abline = 0
)

plot( ranef(m_grampos_log)
)

qqnorm(m_grampos_log)

shapiro.test(
  resid(m_grampos_log)
)

################################################################################
#now for the gram- bacteria 

summary(m_gramneg)
anova(m_gramneg)

plot(
  m_gramneg,
  resid(., scaled = TRUE) ~ fitted(.),
  abline = 0
)

plot(ranef(m_gramneg))

qqnorm(m_gramneg)

shapiro.test(resid(m_gramneg))

#not normal needs to be transformed

m_gramneg_log <- lme(
  log(Gram_neg) ~ Treatment,  random = ~1 | Group,  data = data_group)

summary(m_gramneg_log)

anova(m_gramneg_log)

plot(
  m_gramneg_log,  resid(., scaled = TRUE) ~ fitted(.),  abline = 0
)

plot( ranef(m_gramneg_log)
)

qqnorm(m_gramneg_log)

shapiro.test(
  resid(m_gramneg_log)
)

################################################################################
# AMF

summary(m_AMF)
anova(m_AMF)

# Residuals vs fitted values
plot(
  m_AMF,
  resid(., scaled = TRUE) ~ fitted(.),
  abline = 0
)

# Random effects
plot(ranef(m_AMF))

# QQ-plot
qqnorm(m_AMF)

# Shapiro-Wilk normality test
shapiro.test(resid(m_AMF))

# Log transformation

m_AMF_log <- lme(
  log(AMF) ~ Treatment,
  random = ~1 | Group,
  data = data_group
)

summary(m_AMF_log)
anova(m_AMF_log)

# Residuals vs fitted values
plot(
  m_AMF_log,
  resid(., scaled = TRUE) ~ fitted(.),
  abline = 0
)

# Random effects
plot(ranef(m_AMF_log))

# QQ-plot
qqnorm(m_AMF_log)

# Shapiro-Wilk normality test
shapiro.test(resid(m_AMF_log))

################################################################################
# TOTAL BACTERIA (Gram+ + Gram- + mixed Gram-/Actino)

summary(m_bact_tot)
anova(m_bact_tot)

# Residuals vs fitted values
plot(
  m_bact_tot,
  resid(., scaled = TRUE) ~ fitted(.),
  abline = 0
)

# Random effects
plot(ranef(m_bact_tot))

# QQ-plot
qqnorm(m_bact_tot)

# Shapiro-Wilk normality test
shapiro.test(resid(m_bact_tot))

# Log transformation

m_bact_log <- lme(
  log(Bacteria_total) ~ Treatment,
  random = ~1 | Group,
  data = data_group
)

summary(m_bact_log)
anova(m_bact_log)

# Residuals vs fitted values
plot(
  m_bact_log,
  resid(., scaled = TRUE) ~ fitted(.),
  abline = 0
)

# Random effects
plot(ranef(m_bact_log))

# QQ-plot
qqnorm(m_bact_log)

# Shapiro-Wilk normality test
shapiro.test(resid(m_bact_log))

################################################################################
#now for the total fungi (Fungi + AMF)

summary(m_fungi_total)
anova(m_fungi_total)

plot(
  m_fungi_total,
  resid(., scaled = TRUE) ~ fitted(.),
  abline = 0
)

plot(ranef(m_fungi_total))

qqnorm(m_fungi_total)

shapiro.test(resid(m_fungi_total))

#not normal needs to be transformed

m_fungi_log <- lme(
  log(Fungal_total) ~ Treatment,  random = ~1 | Group,  data = data_group)

summary(m_fungi_log)

anova(m_fungi_log)

plot(
  m_fungi_log,  resid(., scaled = TRUE) ~ fitted(.),  abline = 0
)

plot( ranef(m_fungi_log)
)

qqnorm(m_fungi_log)

shapiro.test(
  resid(m_fungi_log)
)

################################################################################
#Now the ratio F/B

summary(m_FB)
anova(m_FB)

plot(
  m_FB,
  resid(., scaled = TRUE) ~ fitted(.),
  abline = 0
)

plot(ranef(m_FB))

qqnorm(m_FB)

shapiro.test(resid(m_FB))

#transformation to be sure

m_FB_log <- lme(
  log(FB_ratio) ~ Treatment,  random = ~1 | Group,  data = data_group)

summary(m_FB_log)

anova(m_FB_log)

plot(
  m_FB_log,  resid(., scaled = TRUE) ~ fitted(.),  abline = 0
)

plot( ranef(m_FB_log)
)

qqnorm(m_FB_log)

shapiro.test(
  resid(m_FB_log)
)

################################################################################
# GENERAL BIOMASS

summary(m_general)
anova(m_general)

# Residuals vs fitted values
plot(
  m_general,
  resid(., scaled = TRUE) ~ fitted(.),
  abline = 0
)

# Random effects
plot(ranef(m_general))

# QQ-plot
qqnorm(m_general)

# Shapiro-Wilk normality test
shapiro.test(resid(m_general))


# Log transformation

m_general_log <- lme(
  log(General_biomass) ~ Treatment,
  random = ~1 | Group,
  data = data_group
)

summary(m_general_log)
anova(m_general_log)

# Residuals vs fitted values
plot(
  m_general_log,
  resid(., scaled = TRUE) ~ fitted(.),
  abline = 0
)

# Random effects
plot(ranef(m_general_log))

# QQ-plot
qqnorm(m_general_log)

# Shapiro-Wilk normality test
shapiro.test(resid(m_general_log))

################################################################################
# UNSPECIFIED MICROBIAL PLFAs

summary(m_unspecified)
anova(m_unspecified)

# Residuals vs fitted values
plot(
  m_unspecified,
  resid(., scaled = TRUE) ~ fitted(.),
  abline = 0
)

# Random effects
plot(ranef(m_unspecified))

# QQ-plot
qqnorm(m_unspecified)

# Shapiro-Wilk normality test
shapiro.test(resid(m_unspecified))

# Log transformation

m_unspecified_log <- lme(
  log(Unspecified) ~ Treatment,
  random = ~1 | Group,
  data = data_group
)

summary(m_unspecified_log)
anova(m_unspecified_log)

# Residuals vs fitted values
plot(
  m_unspecified_log,
  resid(., scaled = TRUE) ~ fitted(.),
  abline = 0
)

# Random effects
plot(ranef(m_unspecified_log))

# QQ-plot
qqnorm(m_unspecified_log)

# Shapiro-Wilk normality test
shapiro.test(resid(m_unspecified_log))

################################################################################

library(nlme)
library(dplyr)
library(purrr)

models <- list(
  "Gram-positive"        = m_grampos_log,
  "Gram-negative"        = m_gramneg_log,
  "AMF"                  = m_AMF_log,
  "Total bacteria"       = m_bact_log,
  "Total fungi"          = m_fungi_log,
  "Fungi:Bacteria ratio" = m_FB_log,
  "General biomass"      = m_general_log,
  "Unspecified PLFAs"    = m_unspecified_log
)

LMM_results <- imap_dfr(models, function(model, group) {
  
  fixed <- summary(model)$tTable
  beta  <- fixed["TreatmentDrought", "Value"]
  se    <- fixed["TreatmentDrought", "Std.Error"]
  p     <- fixed["TreatmentDrought", "p-value"]
  
  # 95% confidence interval of the drought effect (log scale)
  ci <- intervals(model, which = "fixed")$fixed["TreatmentDrought", ]
  
  # Variance components: site (Group) and residual
  vc <- as.numeric(VarCorr(model)[, "Variance"])
  
  tibble(
    Microbial_group        = group,
    Beta                   = round(beta, 3),
    SE                     = round(se, 3),
    Drought_effect_percent = round((exp(beta) - 1) * 100, 1),
    CI_lower_percent       = round((exp(ci["lower"]) - 1) * 100, 1),
    CI_upper_percent       = round((exp(ci["upper"]) - 1) * 100, 1),
    p_value                = signif(p, 3),
    Site_SD_log            = round(sqrt(vc[1]), 3),
    ICC                    = round(vc[1] / sum(vc), 2),
    Shapiro_p              = signif(shapiro.test(resid(model))$p.value, 2)
  )
}) %>%
  mutate(p_adj_BH = signif(p.adjust(p_value, method = "BH"), 3))

print(LMM_results, width = Inf)





################################################################################
# SAVE ALL PLOTS - ABUNDANCE AND LMM
################################################################################

library(ggplot2)
library(patchwork)


################################################################################
# FOLDERS

# Main folder where all the figures are saved
out_dir <- "C:/Users/Tommy/Desktop/RE_ File PLFA/Presentation_PNG"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
if (!dir.exists(out_dir)) stop("Folder not found and not created: ", out_dir)

dir.create(file.path(out_dir, "6_Abundance_Sites"), showWarnings = FALSE)
dir.create(file.path(out_dir, "7_Abundance_Treatment"), showWarnings = FALSE)
dir.create(file.path(out_dir, "8_Abundance_Site_Treatment"), showWarnings = FALSE)
dir.create(file.path(out_dir, "9_LMM_Diagnostics"), showWarnings = FALSE)


################################################################################
# HELPER FUNCTIONS

# Shows the plot and saves it with the given name and size (ggplot objects)
save_plot <- function(plot, file, width, height) {
  print(plot)
  ggsave(file, plot = plot, width = width, height = height, dpi = 300, bg = "white")
}

# nlme diagnostic plots are lattice objects, not ggplot: they are saved with png()
save_lattice <- function(plot, file, width, height) {
  png(file, width = width, height = height, units = "in", res = 300)
  print(plot)
  dev.off()
}


################################################################################
# 6. ABUNDANCE OF EACH MICROBIAL GROUP IN THE DIFFERENT SITES

folder <- paste0(out_dir, "/6_Abundance_Sites/")

# Overview: all microbial groups in one figure
save_plot(overview_plot, paste0(folder, "Abundance_Sites_all_groups.png"), width = 14, height = 9)

# One file per microbial group
plots_sites <- list(
  "Gram_positive"   = B1,
  "Gram_negative"   = B2,
  "FB_ratio"        = B3,
  "Fungi"           = B4,
  "General_biomass" = B5,
  "Unspecified"     = B6,
  "AMF"             = B7,
  "Total_bacteria"  = B8,
  "Total_fungi"     = B9
)

for (name in names(plots_sites)) {
  save_plot(plots_sites[[name]],
            paste0(folder, "Abundance_Sites_", name, ".png"),
            width = 7, height = 5)
}

# Combined: seven panels
save_plot(general_abundance_sites, paste0(folder, "Abundance_Sites_combined.png"), width = 17, height = 9)


################################################################################
# 7. CONTROL VS DROUGHT (ALL SITES POOLED)

folder <- paste0(out_dir, "/7_Abundance_Treatment/")

plots_treatment <- list(
  "Gram_positive"   = p1,
  "Gram_negative"   = p2,
  "FB_ratio"        = p3,
  "Fungi"           = p4,
  "General_biomass" = p5,
  "Unspecified"     = p6,
  "AMF"             = p7,
  "Total_bacteria"  = p8,
  "Total_fungi"     = p9
)

for (name in names(plots_treatment)) {
  save_plot(plots_treatment[[name]],
            paste0(folder, "Treatment_", name, ".png"),
            width = 5, height = 5)
}

# Combined: seven panels
save_plot(general_abundance_with_factor, paste0(folder, "Treatment_combined.png"), width = 17, height = 9)


################################################################################
# 8. CONTROL VS DROUGHT WITHIN EACH SITE

folder <- paste0(out_dir, "/8_Abundance_Site_Treatment/")

plots_site_treatment <- list(
  "Gram_positive" = g1,
  "Gram_negative" = g2,
  "FB_ratio"      = g3,
  "AMF"            = g4,
  "Total_bacteria" = g5,
  "Total_fungi"    = g6
)

for (name in names(plots_site_treatment)) {
  save_plot(plots_site_treatment[[name]],
            paste0(folder, "Site_Treatment_", name, ".png"),
            width = 9, height = 5)
}

# Combined: Gram+, Gram- and F:B stacked
save_plot(combined_plot, paste0(folder, "Site_Treatment_combined.png"), width = 8, height = 12)

# Combined: six panels (also AMF, Total bacteria and Total fungi)
save_plot(combined_plot_all, paste0(folder, "Site_Treatment_combined_all.png"), width = 15, height = 12)


################################################################################
# 9. LMM DIAGNOSTICS (raw and log-transformed models)

folder <- paste0(out_dir, "/9_LMM_Diagnostics/")

diag_models <- list(
  "Gram_positive_raw"   = m_grampos,
  "Gram_positive_log"   = m_grampos_log,
  "Gram_negative_raw"   = m_gramneg,
  "Gram_negative_log"   = m_gramneg_log,
  "AMF_raw"             = m_AMF,
  "AMF_log"             = m_AMF_log,
  "Total_bacteria_raw"  = m_bact_tot,
  "Total_bacteria_log"  = m_bact_log,
  "Total_fungi_raw"     = m_fungi_total,
  "Total_fungi_log"     = m_fungi_log,
  "FB_ratio_raw"        = m_FB,
  "FB_ratio_log"        = m_FB_log,
  "General_biomass_raw" = m_general,
  "General_biomass_log" = m_general_log,
  "Unspecified_raw"     = m_unspecified,
  "Unspecified_log"     = m_unspecified_log
)

for (name in names(diag_models)) {
  
  m <- diag_models[[name]]
  
  # The three diagnostic plots
  res_fit <- plot(m, resid(., scaled = TRUE) ~ fitted(.), abline = 0,
                  main = "Residuals vs fitted")
  res_qq  <- qqnorm(m, main = "Normal Q-Q plot")
  re_plot <- plot(ranef(m), main = "Random effects (sites)")
  
  # Single files
  save_lattice(res_fit, paste0(folder, "Diag_", name, "_ResidFitted.png"), width = 6, height = 5)
  save_lattice(res_qq,  paste0(folder, "Diag_", name, "_QQ.png"),          width = 6, height = 5)
  save_lattice(re_plot, paste0(folder, "Diag_", name, "_RanEf.png"),       width = 6, height = 5)
  
  # Combined: the three plots side by side
  png(paste0(folder, "Diag_", name, "_combined.png"),
      width = 15, height = 5, units = "in", res = 300)
  print(res_fit, split = c(1, 1, 3, 1), more = TRUE)
  print(res_qq,  split = c(2, 1, 3, 1), more = TRUE)
  print(re_plot, split = c(3, 1, 3, 1), more = FALSE)
  dev.off()
}

# CHECK: number of figures saved and folder
cat(length(list.files(out_dir, pattern = "\\.png$", recursive = TRUE)), "figures in:", out_dir, "\n")
