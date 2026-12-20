setwd("C:/Users/Tommy/Desktop/RE_ File PLFA/file dati wd")
list.files()

file <- file.choose(new = FALSE) #to manually select the file

data <- read.csv( file,  header = TRUE,  dec = ".",  sep = ";",  na.strings = c("#N/A", "NA", ""))

################################################################################
# DATA CLEANING AND PREPARATION
################################################################################

# Each row represents one soil sample.
# Samples belong to six different sampling zones (A-F), with eight samples per zone.

rownames(data) <- c(
  "A-1", "A-2", "A-3", "A-4", "A-5", "A-6", "A-7", "A-8",
  "B-1", "B-2", "B-3", "B-4", "B-5", "B-6", "B-7", "B-8",
  "C-1", "C-2", "C-3", "C-4", "C-5", "C-6", "C-7", "C-8",
  "D-1", "D-2", "D-3", "D-4", "D-5", "D-6", "D-7", "D-8",
  "E-1", "E-2", "E-3", "E-4", "E-5", "E-6", "E-7", "E-8",
  "F-1", "F-2", "F-3", "F-4", "F-5", "F-6", "F-7", "F-8")

sapply(data, class)

# Non-detected PLFAs are replaced by zero
# Small negative values produced by blank correction are also set to zero

data[is.na(data)] <- 0

data[data < 0] <- 0
# from blank correction since they were almost 0 and not a big value

dpcr <- data[, c(2,3)] #exclusion of the numbers

#Preliminary PCA

library(vegan)

# A preliminary Detrended Correspondence Analysis (DCA) is used
# to evaluate gradient lengths.

# Short gradients support the use of a linear ordination method, such as PCA

ord <- decorana(dpcr)

ord


# DCA axis lengths:

#                      DCA1    DCA2     DCA3     DCA4

#Axis lengths         0.5147 0.514689 0.5146893 0.5146893


################################################################################
# EXPLORATORY PCA
################################################################################

library(FactoMineR)
library(factoextra)


# An initial PCA is performed to inspect the general structure of the dataset before adding information 
# Treatment and sampling zone.

res.pca <- PCA(
  dpcr,
  scale.unit = TRUE,
  graph = FALSE
)


# CHECK:
# Explained variance of the PCA axes.

res.pca$eig


# Preliminary visualization of samples.

fviz_pca_ind(
  res.pca,
  geom.ind = "point"
)

# Scree plot: to evaluate how much variance is explained by each PC.

fviz_eig(
  res.pca,
  addlabels = TRUE
)

################################################################################
# DEFINITION OF TREATMENT
################################################################################

# Treatment is NOT included as an active variable in the PCA.
# It is added afterwards to interpret and visualize the PCA scores.

Treatment <- c(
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
  "Control"
)


Treatment <- factor(
  Treatment,
  levels = c("Control", "Drought")
)


# CHECK:
# Verify treatment assignment.

data.frame(
  Sample = rownames(dpcr),
  Treatment = Treatment
)

################################################################################
# DEFINITION OF SAMPLING ZONES
################################################################################

# A-F represent six different sampling zones.
# Sampling zone is not an active variable of the PCA.
# It is used afterwards to identify spatial structure in the ordination.

dpcr$Group <- sub("-.*", "", rownames(dpcr))

# CHECK:
dpcr[, c("Group")]

dpcr$Group <- factor(
  dpcr$Group,
  levels = c("A", "B", "C", "D", "E", "F"),
  labels = c("Fagiana", "Gavia", "Malga Coot", "Tribil", "Torricchio", "Val Venosta")
)

levels(dpcr$Group)

table(dpcr$Group)   # dovrebbe dare 8 campioni per area

group <- dpcr$Group

# CHECK:

dpcr[, c("Group")]

library(tidyverse)

# Group was added  only as metadata, 
# PCA must contain only numerical dpcr variables. Group is excluded before the final PCA.

dpcr_PCA <- dpcr %>%
  select(where(is.numeric))


# CHECK:

dim(dpcr_PCA)

colnames(dpcr_PCA)

################################################################################
# GENERAL PCA - ALL SAMPLES
################################################################################

# PCA is calculated using all 48 samples 

# scale.unit = TRUE standardizes the PLFA variables => variables with larger numerical variance do not automatically dominate

res.pca <- PCA(
  dpcr_PCA,
  scale.unit = TRUE,
  graph = FALSE
)



################################################################################
# EXPLAINED VARIANCE
################################################################################

# Eigenvalues indicate how much of the total multivariate variation is represented by each principal component.

res.pca$eig

#eigenvalue percentage of variance cumulative percentage of variance
#comp 1  1.2175812               60.87906                          60.87906
#comp 2  0.7824188               39.12094                         100.00000


# Current results used in the plots:

# PC1 =  60.9%
# PC2 =  39.1%


################################################################################
# EXTRACTION OF PCA SCORES
################################################################################

# PCA scores represent the position of each sample in PCA space.

# Treatment and Group are added AFTER PCA only for visualization and interpretation.

PCA_scores <- as.data.frame(res.pca$ind$coord)

PCA_scores$Sample <- rownames(PCA_scores)

PCA_scores$Group <- dpcr$Group

PCA_scores$Treatment <- Treatment

PCA_scores$Treatment <- factor(
  PCA_scores$Treatment,
  levels = c("Control", "Drought")
)


# CHECK:

PCA_scores[, c("Sample", "Group", "Treatment")]

table(PCA_scores$Group, PCA_scores$Treatment)



################################################################################
# GENERAL PCA - PC1 × PC2
################################################################################

# Colour represents experimental Treatment.
# Shape represents sampling zone.

# This allows visual evaluation of:
# - potential Control-Drought separation;
# - spatial differences among sampling zones.

pca_plot12 <- ggplot(
  PCA_scores,
  aes( x = Dim.1, y = Dim.2, color = Treatment, shape = Group )) +
  geom_point( size = 3.5, alpha = 0.8 ) +
  geom_hline( yintercept = 0, linetype = "dashed", linewidth = 0.4, color = "black" ) +
  geom_vline( xintercept = 0, linetype = "dashed", linewidth = 0.4, color = "black" ) +
  scale_color_manual( values = c( "Control" = "#2A788E", "Drought" = "#5DC863" )) +
  scale_shape_manual( values = c(
    "Fagiana"     = 16,
    "Gavia"       = 17,
    "Malga Coot"  = 15,
    "Tribil"      = 18,
    "Torricchio"  = 3,
    "Val Venosta" = 8 )) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  theme( panel.border = element_rect( color = "black", fill = NA, linewidth = 0.7 )) +
  labs( x = "PC1 (60.9%)", y = "PC2 (31.1%)",
        color = "Treatment", shape = "Group" )

pca_plot12



################################################################################
# ABUNDANCE 
################################################################################

# Calculate Fungi:Bacteria ratio
dpcr_PCA$FB_ratio <-  dpcr_PCA$ITS / dpcr_PCA$X16S


g1 <- dpcr_PCA %>%
  ggplot(aes(x = Group, y = Abundance, fill = Treatment)) +
  geom_boxplot( alpha = 0.7, outlier.shape = NA, width = 0.6, position = position_dodge(width = 0.75) ) +
  stat_boxplot( geom = "errorbar", width = 0.35, linewidth = 0.35, position = position_dodge(width = 0.75) ) +
  geom_point( position = position_jitterdodge( jitter.width = 0.1, dodge.width = 0.75, seed = 123 ),
              size = 2, color = "#440154", alpha = 0.6) +
  scale_fill_manual(values = c(
    "Control"   = "#2A788E", 
    "Drought" = "#5DC863" )) +
  facet_wrap( scales = "free_y", axes = "all_x",
               axis.labels = "all_x" ) +
  theme( panel.grid = element_blank() ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 5) ) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  labs(    x = "",    y = expression(" abundance (nmol g"^{-1}*" soil)")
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
               axis.labels = "all_x" ) +
  theme( panel.grid = element_blank() ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 5) ) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  labs(    x = "",    y = expression("PLFA abundance (nmol g"^{-1}*" soil)")
  )

g2


g3 <- g3 <- PLFA_long %>%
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
               axis.labels = "all_x" ) +
  theme( panel.grid = element_blank() ) +
  scale_y_continuous( limits = c(0, NA), breaks = function(x) pretty(x, n = 5) ) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  labs(    x = "",    y = expression("Fungi-Bacteria Ratio")
  )

g3


g1/g2/g3






















