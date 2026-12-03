# MULTIVARIATE ANALYSIS OF PLFA COMPOSITION

################################################################################
# DATA PREPARATION AND PACKAGE DOWNLOAD
################################################################################

install.packages("ggplot2")
install.packages("tidyverse")
install.packages("vegan")
install.packages("FactoMineR")
install.packages("factoextra")
install.packages("patchwork")

setwd("C:/Users/Tommy/Desktop/RE_ File PLFA/file dati wd")
list.files()


file <- file.choose(new = FALSE) #to manually select the file

data <- read.csv( file,  header = TRUE,  dec = ".",  sep = ";",  na.strings = c("#N/A", "NA", ""))

PLFA <- data[, c(1:10, 12:16, 18, 19, 22, 24:26, 28, 30:32)] #exclusion of the standards and the PLFA under 0.5%



################################################################################
# DATA CLEANING AND PREPARATION
################################################################################

# Each row represents one soil sample.
# Samples belong to six different sampling zones (A-F), with eight samples per zone.

rownames(PLFA) <- c(
  "A-1", "A-2", "A-3", "A-4", "A-5", "A-6", "A-7", "A-8",
  "B-1", "B-2", "B-3", "B-4", "B-5", "B-6", "B-7", "B-8",
  "C-1", "C-2", "C-3", "C-4", "C-5", "C-6", "C-7", "C-8",
  "D-1", "D-2", "D-3", "D-4", "D-5", "D-6", "D-7", "D-8",
  "E-1", "E-2", "E-3", "E-4", "E-5", "E-6", "E-7", "E-8",
  "F-1", "F-2", "F-3", "F-4", "F-5", "F-6", "F-7", "F-8")


# CHECK:
# Verify that PLFA variables are numeric

sapply(PLFA, class)

# Non-detected PLFAs are replaced by zero
# Small negative values produced by blank correction are also set to zero

PLFA[is.na(PLFA)] <- 0

PLFA[PLFA < 0] <- 0
# from blank correction since they were almost 0 and not a big value


################################################################################
# TRANSFORMATION OF PLFA DATA INTO PERCENTAGES
################################################################################

# PCA is performed on relative PLFA composition rather than absolute abundance.
# For each sample: individual PLFA / total PLFA × 100
# This focuses the analysis on differences in PLFA composition rather than differences caused simply by total PLFA abundance.

PLFA_percentage <- t(
  apply( PLFA, 1, function(x) {x * 100 / sum(x)} )
)

PLFA_percentage <- as.data.frame(PLFA_percentage)


# CHECK:
# Every sample should sum to approximately 100%.

View(PLFA_percentage)

rowSums(PLFA_percentage)



################################################################################
# PRELIMINARY DCA TO CHOOSE THE ORDINATION METHOD
################################################################################

library(vegan)

# A preliminary Detrended Correspondence Analysis (DCA) is used
# to evaluate gradient lengths.

# Short gradients support the use of a linear ordination method, such as PCA

ord <- decorana(PLFA_percentage)

ord


# DCA axis lengths:

#                      DCA1    DCA2     DCA3     DCA4

#Axis lengths         0.62750 0.46446 0.338972 0.268703


# All gradients are very short
# Therefore, a linear ordination method (PCA) is appropriate.



################################################################################
# EXPLORATORY PCA
################################################################################

library(FactoMineR)
library(factoextra)


# An initial PCA is performed to inspect the general structure of the dataset before adding information 
# Treatment and sampling zone.

res.pca <- PCA(
  PLFA_percentage,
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
  Sample = rownames(PLFA_percentage),
  Treatment = Treatment
)



################################################################################
# DEFINITION OF SAMPLING ZONES
################################################################################

# A-F represent six different sampling zones.
# Sampling zone is not an active variable of the PCA.
# It is used afterwards to identify spatial structure in the ordination.

PLFA_percentage$Group <- sub("-.*", "", rownames(PLFA_percentage))

# CHECK:
PLFA_percentage[, c("Group")]

PLFA_percentage$Group <- factor(
  PLFA_percentage$Group,
  levels = c("A", "B", "C", "D", "E", "F"),
  labels = c("Fagiana", "Gavia", "Malga Coot", "Tribil", "Torricchio", "Val Venosta")
)

levels(PLFA_percentage$Group)

table(PLFA_percentage$Group)   # dovrebbe dare 8 campioni per area

group <- PLFA_percentage$Group

# CHECK:

PLFA_percentage[, c("Group")]


################################################################################
# PREPARATION OF THE FINAL PCA MATRIX
################################################################################

library(tidyverse)

# Group was added to PLFA_percentage only as metadata, 
# PCA must contain only numerical PLFA variables. Group is excluded before the final PCA.

PLFA_PCA <- PLFA_percentage %>%
  select(where(is.numeric))


# CHECK:

dim(PLFA_PCA)

colnames(PLFA_PCA)



################################################################################
# GENERAL PCA - ALL SAMPLES
################################################################################

# PCA is calculated using all 48 samples 

# scale.unit = TRUE standardizes the PLFA variables => variables with larger numerical variance do not automatically dominate

res.pca <- PCA(
  PLFA_PCA,
  scale.unit = TRUE,
  graph = FALSE
)



################################################################################
# EXPLAINED VARIANCE
################################################################################

# Eigenvalues indicate how much of the total multivariate variation is represented by each principal component.

res.pca$eig

#eigenvalue percentage of variance cumulative percentage of variance
#comp 1  8.566685              34.266741                          34.26674
#comp 2  5.645262              22.581049                          56.84779
#comp 3  4.093894              16.375575                          73.22337
#comp 4  2.015119               8.060477                          81.28384
#comp 5  1.433447               5.733786                          87.01763



# Current results used in the plots:

# PC1 = 34.26%
# PC2 = 22.58%
# PC3 = 16.37%

# PC1 + PC2 + PC3 ≈ 73% of total variance.



################################################################################
# EXTRACTION OF PCA SCORES
################################################################################

# PCA scores represent the position of each sample in PCA space.

# Treatment and Group are added AFTER PCA only for visualization and interpretation.

PCA_scores <- as.data.frame(res.pca$ind$coord)

PCA_scores$Sample <- rownames(PCA_scores)

PCA_scores$Group <- PLFA_percentage$Group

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
  labs( x = "PC1 (34.26%)", y = "PC2 (22.58%)",
        color = "Treatment", shape = "Group" )

pca_plot12

################################################################################
# GENERAL PCA - PC1 × PC3
################################################################################

# PC3 explains a substantial additional proportion of variance

pca_plot13 <- ggplot(
  PCA_scores,
  aes( x = Dim.1, y = Dim.3, color = Treatment, shape = Group )) +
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
  labs( x = "PC1 (34.26%)", y = "PC3 (16.37%)",
        color = "Treatment", shape = "Group" )

pca_plot13


# PC1 = 34.26%
# PC2 = 22.58%
# PC3 = 16.37%

################################################################################
# LOADINGS AND CONTRIBUTIONS - GENERAL PCA
################################################################################

# PCA sample scores show WHERE samples are located.

# Loadings and contributions help explain WHICH PLFAs drive the observed PCA structure.

# var$coord:
# gives coordinates/loadings of each PLFA on each PC. The sign (+/-) indicates the direction of association.

# var$contrib:
# gives the relative contribution of each PLFA to each PC. High contribution = PLFA is important in constructing that axis.

var <- get_pca_var(res.pca)

var$coord

var$contrib


# Top 10 contributors to PC1

fviz_contrib(
  res.pca,
  choice = "var",
  axes = 1,
  top = 10
)


# Top 10 contributors to PC2

fviz_contrib(
  res.pca,
  choice = "var",
  axes = 2,
  top = 10
)


# Top 10 contributors to PC3

fviz_contrib(
  res.pca,
  choice = "var",
  axes = 3,
  top = 10
)




################################################################################
# SEPARATE PCA ANALYSES FOR CONTROL AND DROUGHT
################################################################################


################################################################################
# SEPARATION OF CONTROL AND DROUGHT DATA
################################################################################

# Two additional PCA analyses are performed separately for Control and Drought.

# Their purpose is to allow investigation of which PLFAs structure variability within each treatment separately.

# IMPORTANT:
# The PC axes produced by the two PCA analyses are independent.
# Therefore, PC1-Control is not mathematically identical to PC1-Drought.

# Numerical PCA scores from the two analyses should therefore
# not be directly compared.

PLFA_PCA_DC <- PLFA_percentage %>%
  select(where(is.numeric))


# CHECK:

length(Treatment)

nrow(PLFA_PCA_DC)

table(Treatment)


# Rows belonging to each treatment

control_rows <- Treatment == "Control"

drought_rows <- Treatment == "Drought"


# Separate PLFA matrices

PLFA_control <- PLFA_PCA_DC[control_rows, , drop = FALSE]

PLFA_drought <- PLFA_PCA_DC[drought_rows, , drop = FALSE]


# CHECK:

dim(PLFA_control)

dim(PLFA_drought)

rownames(PLFA_control)

rownames(PLFA_drought)



################################################################################
# CONTROL PCA
################################################################################

res.pca_control <- PCA(
  PLFA_control,
  scale.unit = TRUE,
  graph = FALSE
)


# Explained variance

res.pca_control$eig


PCA_control_scores <- as.data.frame(
  res.pca_control$ind$coord)

PCA_control_scores$Sample <- rownames(PCA_control_scores)

PCA_control_scores$Group <- group[control_rows]

# CHECK:
table(PCA_control_scores$Group)   # 4 campioni per area, nessun NA


# CHECK:

PCA_control_scores[, c("Sample", "Group")]



################################################################################
# DROUGHT PCA
################################################################################

res.pca_drought <- PCA(
  PLFA_drought,
  scale.unit = TRUE,
  graph = FALSE
)


# Explained variance

res.pca_drought$eig


# PCA scores

PCA_drought_scores <- as.data.frame(res.pca_drought$ind$coord)
PCA_drought_scores$Sample <- rownames(PCA_drought_scores)
PCA_drought_scores$Group  <- group[drought_rows]

# CHECK:
table(PCA_drought_scores$Group)   # 4 campioni per area, nessun NA


# CHECK:

PCA_drought_scores[, c("Sample", "Group")]



################################################################################
# EXTRACTION OF EXPLAINED VARIANCE
################################################################################

# Percentages are extracted automatically to correctly label
# the axes of the treatment-specific PCA plots.

PC1_control <- round(res.pca_control$eig[1, 2], 1)
PC2_control <- round(res.pca_control$eig[2, 2], 1)
PC3_control <- round(res.pca_control$eig[3, 2], 1)

PC1_control
PC2_control
PC3_control


PC1_drought <- round(res.pca_drought$eig[1, 2], 1)
PC2_drought <- round(res.pca_drought$eig[2, 2], 1)
PC3_drought <- round(res.pca_drought$eig[3, 2], 1)

PC1_drought
PC2_drought
PC3_drought



################################################################################
# CONTROL AND DROUGHT PCA PLOTS
################################################################################

# Separate PC1-PC2 and PC1-PC3 plots are generated.

# Shapes identify sampling zones.

# These plots describe how spatial variability is structured within Control and Drought separately.

################################################################################
# CONTROL - PC1 × PC2

PCA_control_scores$Treatment <- "Control"

pca_control_12 <- ggplot(
  PCA_control_scores,
  aes( x = Dim.1, y = Dim.2, shape = Group )) +
  geom_point( size = 3.5, alpha = 0.8, color = "#2A788E" ) +
  geom_hline( yintercept = 0, linetype = "dashed", linewidth = 0.4, color = "black" ) +
  geom_vline( xintercept = 0, linetype = "dashed", linewidth = 0.4, color = "black" ) +
  scale_shape_manual( values = c(
    "Fagiana"     = 16,
    "Gavia"       = 17,
    "Malga Coot"  = 15,
    "Tribil"      = 18,
    "Torricchio"  = 3,
    "Val Venosta" = 8 )) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  facet_wrap( ~ Treatment, axes = "all", axis.labels = "all" ) +
  theme( panel.border = element_rect( color = "black", fill = NA, linewidth = 0.7 )) +
  labs( x = paste0("PC1 (", PC1_control, "%)"),
        y = paste0("PC2 (", PC2_control, "%)"), shape = "Group" )

pca_control_12

################################################################################
# DROUGHT - PC1 × PC2

PCA_drought_scores$Treatment <- "Drought"

pca_drought_12 <- ggplot(
  PCA_drought_scores,
  aes( x = Dim.1, y = Dim.2, shape = Group )) +
  geom_point( size = 3.5, alpha = 0.8, color = "#5DC863" ) +
  geom_hline( yintercept = 0, linetype = "dashed", linewidth = 0.4, color = "black" ) +
  geom_vline( xintercept = 0, linetype = "dashed", linewidth = 0.4, color = "black" ) +
  scale_shape_manual( values = c(
    "Fagiana"     = 16,
    "Gavia"       = 17,
    "Malga Coot"  = 15,
    "Tribil"      = 18,
    "Torricchio"  = 3,
    "Val Venosta" = 8 )) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  facet_wrap( ~ Treatment, axes = "all", axis.labels = "all" ) +  
  theme( panel.border = element_rect( color = "black", fill = NA, linewidth = 0.7 )) +
  labs( x = paste0("PC1 (", PC1_drought, "%)"),
        y = paste0("PC2 (", PC2_drought, "%)"), shape = "Group" )

pca_drought_12


################################################################################
################################################################################
# CONTROL - PC1 × PC3

pca_control_13 <- ggplot(
  PCA_control_scores,
  aes( x = Dim.1, y = Dim.3, shape = Group )) +
  geom_point( size = 3.5, alpha = 0.8, color = "#2A788E" ) +
  geom_hline( yintercept = 0, linetype = "dashed", linewidth = 0.4, color = "black" ) +
  geom_vline( xintercept = 0, linetype = "dashed", linewidth = 0.4, color = "black" ) +
  scale_shape_manual( values = c(
    "Fagiana"     = 16,
    "Gavia"       = 17,
    "Malga Coot"  = 15,
    "Tribil"      = 18,
    "Torricchio"  = 3,
    "Val Venosta" = 8 )) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  facet_wrap( ~ Treatment, axes = "all", axis.labels = "all" ) +  theme( panel.border = element_rect( color = "black", fill = NA, linewidth = 0.7 )) +
  labs( x = paste0("PC1 (", PC1_control, "%)"),
        y = paste0("PC3 (", PC3_control, "%)"), shape = "Group" )

pca_control_13


################################################################################
# DROUGHT - PC1 × PC3

pca_drought_13 <- ggplot(
  PCA_drought_scores,
  aes( x = Dim.1, y = Dim.3, shape = Group )) +
  geom_point( size = 3.5, alpha = 0.8, color = "#5DC863" ) +
  geom_hline( yintercept = 0, linetype = "dashed", linewidth = 0.4, color = "black" ) +
  geom_vline( xintercept = 0, linetype = "dashed", linewidth = 0.4, color = "black" ) +
  scale_shape_manual( values = c(
    "Fagiana"     = 16,
    "Gavia"       = 17,
    "Malga Coot"  = 15,
    "Tribil"      = 18,
    "Torricchio"  = 3,
    "Val Venosta" = 8 )) +
  theme_bw() +
  theme(panel.grid = element_blank()) +
  facet_wrap( ~ Treatment, axes = "all", axis.labels = "all" ) +
  theme( panel.border = element_rect( color = "black", fill = NA, linewidth = 0.7 )) +
  labs( x = paste0("PC1 (", PC1_drought, "%)"),
        y = paste0("PC3 (", PC3_drought, "%)"), shape = "Group" )

pca_drought_13



################################################################################
# COMBINE CONTROL AND DROUGHT PCA PLOTS
################################################################################

library(patchwork)

(pca_control_12 + pca_drought_12) /
  (pca_control_13 + pca_drought_13)



################################################################################
# LOADINGS AND CONTRIBUTIONS - CONTROL PCA
################################################################################

# Identify which PLFA variables are responsible for the structure observed within Control samples.

var_control <- get_pca_var(res.pca_control)

var_control$coord

var_control$contrib


# PC1

fviz_contrib(
  res.pca_control,
  choice = "var",
  axes = 1,
  top = 10
)


# PC2

fviz_contrib(
  res.pca_control,
  choice = "var",
  axes = 2,
  top = 10
)


# PC3

fviz_contrib(
  res.pca_control,
  choice = "var",
  axes = 3,
  top = 10
)



################################################################################
# LOADINGS AND CONTRIBUTIONS - DROUGHT PCA
################################################################################

# Identify which PLFA variables are responsible for the structure observed within Drought samples.

var_drought <- get_pca_var(res.pca_drought)

var_drought$coord

var_drought$contrib


# PC1

fviz_contrib(
  res.pca_drought,
  choice = "var",
  axes = 1,
  top = 10
)


# PC2

fviz_contrib(
  res.pca_drought,
  choice = "var",
  axes = 2,
  top = 10
)


# PC3

fviz_contrib(
  res.pca_drought,
  choice = "var",
  axes = 3,
  top = 10
)




################################################################################
# PCA FOR EACH SAMPLING ZONE
################################################################################

PCA_by_group <- list()
PCA_scores_by_group <- list()


for(g in levels(group)) {
  
  # Select samples belonging to the sampling zone
  group_rows <- group == g
  
  PLFA_group <- PLFA_PCA[
    group_rows,
    ,
    drop = FALSE]
  
  
  # Remove PLFAs with zero variance within this sampling zone
  # because they cannot contribute to the PCA
  PLFA_group <- PLFA_group[
    ,
    apply(PLFA_group, 2, sd, na.rm = TRUE) > 0,
    drop = FALSE
  ]
  
  
  # Run PCA
  res_group <- PCA(
    PLFA_group,
    scale.unit = TRUE,
    graph = FALSE
  )
  
  
  # Store PCA result
  PCA_by_group[[g]] <- res_group
  
  
  # Extract sample scores
  scores_group <- as.data.frame(
    res_group$ind$coord
  )
  
  scores_group$Sample <- rownames(scores_group)
  
  
  # Add treatment information
  scores_group$Treatment <- Treatment[group_rows]
  
  scores_group$Treatment <- factor(
    scores_group$Treatment,
    levels = c("Control", "Drought")
  )
  
  
  # Add sampling zone
  scores_group$Group <- g
  
  
  # Store scores
  PCA_scores_by_group[[g]] <- scores_group
}


################################################################################
# CHECK
################################################################################

PCA_scores_by_group[["Fagiana"]]


################################################################################
# PCA PLOTS FOR EACH SAMPLING ZONE
################################################################################

PCA_plots_by_group <- list()


for(g in levels(group)) {
  
  res_group <- PCA_by_group[[g]]
  scores_group <- PCA_scores_by_group[[g]]
  
  
  # Explained variance
  PC1 <- round(res_group$eig[1, 2], 1)
  PC2 <- round(res_group$eig[2, 2], 1)
  
  
  # PCA plot
  p <- ggplot(
    scores_group, aes( x = Dim.1, y = Dim.2, color = Treatment )) +
    geom_point( size = 3.5, alpha = 0.8 ) +
    geom_hline( yintercept = 0, linetype = "dashed", linewidth = 0.4, color = "black" ) +
    geom_vline( xintercept = 0, linetype = "dashed", linewidth = 0.4, color = "black" ) +
    scale_color_manual( values = c( "Control" = "#2A788E", "Drought" = "#5DC863" )) +
    theme_bw() +
    theme(panel.grid = element_blank()) +
    facet_wrap( ~ Group, scales = "free", axes = "all", axis.labels = "all" ) +
    theme( panel.grid = element_blank(), legend.position = "bottom" ) +
    labs( x = paste0("PC1 (", PC1, "%)"), y = paste0("PC2 (", PC2, "%)"), color = "Treatment" )
  
  
  PCA_plots_by_group[[g]] <- p
}


(PCA_plots_by_group$Fagiana +
    PCA_plots_by_group$Gavia +
    PCA_plots_by_group$`Malga Coot` +
    PCA_plots_by_group$Tribil +
    PCA_plots_by_group$Torricchio +
    PCA_plots_by_group$`Val Venosta`) +
  
  plot_layout(
    ncol = 3,
    guides = "collect"
  ) &
  
  theme(
    legend.position = "bottom"
  )


PLFA_groups <- data.frame(
  
  PLFA_classification <- data.frame(
    
      PLFA = c(
        "iC14.0",                      # 1
        "C14.0",                       # 2
        "iC15.0",                      # 3
        "aC15.0",                      # 4
        "met.C15.0",                   # 5
        "C15.0",                       # 6
        "iC16.0",                      # 7
        "iC16.1w6",                    # 8
        "C16.0",                       # 9
        "C16.1w9t",                    # 10
        "C16.1w9c",                    # 11
        "C16.1w7c+16.0.10me",          # 12
        "C16.1w5c",                    # 13
        "iC17.0",                      # 14
        "aC17.0",                      # 15
        "C17.0",                       # 16
        "Cy17.0+C17.1w8c+17.0.10me",   # 17
        "C18.0",                       # 18
        "C18.1w9c",                    # 19
        "C18.1w7c",                    # 20
        "C18.1w5c",                    # 21
        "C18.2w6c9c",                  # 22
        "C19.1w9c",                    # 23
        "C18.3w3c6c9c",                # 24
        "C20.0"                        # 25
      ),
      
      Microbial_group = c(
        "Gram_pos",                    # 1  iC14.0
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
      )) )



PLFA_groups

table(PLFA_groups$Microbial_group)

################################################################################
# TOP 5 PLFA CONTRIBUTORS + DIRECTION OF LOADINGS
################################################################################

library(dplyr)
library(ggplot2)
library(factoextra)
library(patchwork)

# Prepare PLFA names for matching

# read.csv() may transform ":" into "." in column names.
# make.names() allows the PLFA classification table to match the PCA variable names.

PLFA_groups$PLFA_key <- make.names(PLFA_groups$PLFA)


# Colours for microbial groups

Microbial_colors <- c(
  "Gram_pos"                    = "#440154",
  "Gram_neg"                    = "#3b528b",
  "Mixed_Gram_neg_Actino"       = "#277f8e",
  "AMF"                         = "#73d095",
  "Fungi"                       = "#AADC32",
  "General_biomass"             = "#fde725",
  "Unspecified"                 = "#BDBDBD"
)

Microbial_labels <- c(
  "Gram_pos" = "Gram-positive",
  "Gram_neg" = "Gram-negative",
  "Mixed_Gram_neg_Actino" = "Gram-negative/Actino",
  "AMF" = "AMF",
  "Fungi" = "Fungi",
  "General_biomass" = "General biomass",
  "Unspecified" = "Unspecified"
)

# Lists to store results

PCA_variable_data_by_group <- list()

PCA_contrib_PC1_by_group <- list()
PCA_contrib_PC2_by_group <- list()

PCA_contrib_plots_by_group <- list()


################################################################################
# LOOP THROUGH SAMPLING ZONES
################################################################################

for(g in levels(group)) {
  
  # PCA result for sampling zone
  res_group <- PCA_by_group[[g]]
  
  # Extract loadings and contributions
  var_group <- get_pca_var(res_group)
  
  
  ##############################################################################
  # COMPLETE TABLE OF LOADINGS AND CONTRIBUTIONS
  ##############################################################################
  
  variable_data <- data.frame(
    
    PLFA_original = rownames(var_group$contrib),
    
    Loading_PC1 = var_group$coord[, 1],
    Contribution_PC1 = var_group$contrib[, 1],
    
    Loading_PC2 = var_group$coord[, 2],
    Contribution_PC2 = var_group$contrib[, 2]
    
  )
  
  # Key used to match microbial-group classification
  variable_data$PLFA_key <- make.names(variable_data$PLFA_original)
  
  # Add microbial group and original readable PLFA name
  variable_data <- variable_data %>%
    
    left_join(
      PLFA_groups %>%
        select(
          PLFA_key,
          PLFA,
          Microbial_group
        ),
      by = "PLFA_key"
    )
  
  # Store complete table
  PCA_variable_data_by_group[[g]] <- variable_data
  
  
  ##############################################################################
  # PC1 - TOP 5 CONTRIBUTORS
  ##############################################################################
  
  PC1_data <- variable_data %>%
    
    arrange(desc(Contribution_PC1)) %>%
    
    slice_head(n = 5) %>%
    
    mutate(
      
      # Contribution with sign derived from loading
      Signed_contribution =
        Contribution_PC1 * sign(Loading_PC1),
      
      Direction = ifelse(
        Loading_PC1 > 0,
        "Positive",
        "Negative"
      )
      
    ) %>%
    
    arrange(Signed_contribution)
  
  # Add group information for facet label
  PC1_data$Group <- paste(g, "- PC1")
 
  # Store PC1 data
  PCA_contrib_PC1_by_group[[g]] <- PC1_data
  
  
  ##############################################################################
  # PC2 - TOP 5 CONTRIBUTORS
  ##############################################################################
  
  PC2_data <- variable_data %>%
    
    arrange(desc(Contribution_PC2)) %>%
    
    slice_head(n = 5) %>%
    
    mutate(
      
      # Contribution with sign derived from loading
      Signed_contribution =
        Contribution_PC2 * sign(Loading_PC2),
      
      Direction = ifelse(
        Loading_PC2 > 0,
        "Positive",
        "Negative"
      )
      
    ) %>%
    
    arrange(Signed_contribution)
  
  # Add group information for facet label
  PC2_data$Group <- paste(g, "- PC2")
  
  # Store PC2 data
  PCA_contrib_PC2_by_group[[g]] <- PC2_data
  
  
  ##############################################################################
  # PC1 PLOT
  ##############################################################################
  
  p_PC1 <- ggplot(
    
    PC1_data,
    
    aes(
      x = Signed_contribution,
      y = reorder(PLFA, Signed_contribution),
      fill = Microbial_group
    )
    
  ) +
    
    geom_col(
      width = 0.7,
      color = "black",
      linewidth = 0.4
    ) +
    
    geom_vline(
      xintercept = 0,
      color = "black",
      linewidth = 0.5
    ) +
    
    scale_fill_manual(
      values = Microbial_colors,
      limits = names(Microbial_colors),
      breaks = names(Microbial_colors),
      labels = Microbial_labels[names(Microbial_colors)],
      drop = FALSE,
      name = NULL
    ) +
    
    facet_wrap(
      ~ Group,
      axes = "all",
      axis.labels = "all"
    ) +
    
    theme_bw() +
    
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.7
      ),
      legend.position = "none"
    ) +
    
    labs(
      title = NULL,
      x = "Signed contribution to PC1 (%)",
      y = "",
      fill = "Microbial group"
    )
  
  
  ##############################################################################
  # PC2 PLOT
  ##############################################################################
  
  p_PC2 <- ggplot(
    
    PC2_data,
    
    aes(
      x = Signed_contribution,
      y = reorder(PLFA, Signed_contribution),
      fill = Microbial_group
    )
    
  ) +
    
    geom_col(
      width = 0.7,
      color = "black",
      linewidth = 0.4
    ) +
    
    geom_vline(
      xintercept = 0,
      color = "black",
      linewidth = 0.5
    ) +
    
    scale_fill_manual(
      values = Microbial_colors,
      limits = names(Microbial_colors),
      breaks = names(Microbial_colors),
      labels = Microbial_labels[names(Microbial_colors)],
      drop = FALSE,
      name = NULL
    ) +
    
    facet_wrap(
      ~ Group,
      axes = "all",
      axis.labels = "all"
    ) +
    
    theme_bw() +
    
    theme(
      panel.grid = element_blank(),
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 0.7
      ),
      legend.position = "none"
    ) +
    
    labs(
      title = NULL,
      x = "Signed contribution to PC2 (%)",
      y = "",
      fill = "Microbial group"
    )
  
  p_PC1 <- p_PC1 +
    labs(x = NULL) +
    theme(
      axis.text.x = element_text(size = 9),
      axis.text.y = element_text(size = 9),
      strip.text = element_text(size = 10)
    )
  
  p_PC2 <- p_PC2 +
    labs(x = NULL) +
    theme(
      axis.text.x = element_text(size = 9),
      axis.text.y = element_text(size = 9),
      strip.text = element_text(size = 10)
    )
  
  ##############################################################################
  # STORE PC1 AND PC2 AS SEPARATE PLOTS
  ##############################################################################
  
  PCA_contrib_plots_by_group[[g]] <- list(
    PC1 = p_PC1,
    PC2 = p_PC2
  )
  
}

PCA_contrib_plots_by_group$Fagiana$PC1
PCA_contrib_plots_by_group$Fagiana$PC2


################################################################################
# COMBINE PCA CONTRIBUTION PLOTS
################################################################################

library(ggplot2)
library(cowplot)

# Extract individual plots in the desired order (zone PC1, zone PC2, ...)
PCA_all_plots <- list()

for (g in levels(group)) {
  PCA_all_plots[[paste0(g, "_PC1")]] <- PCA_contrib_plots_by_group[[g]]$PC1
  PCA_all_plots[[paste0(g, "_PC2")]] <- PCA_contrib_plots_by_group[[g]]$PC2
}

# Align panels
PCA_aligned_plots <- cowplot::align_plots(
  plotlist = PCA_all_plots,
  align = "hv",
  axis = "tblr"
)

# Combine 12 plots (4 columns x 3 rows)
PCA_final_plot <- cowplot::plot_grid(
  plotlist = PCA_aligned_plots,
  ncol = 4,
  nrow = 3
)


################################################################################
# COMMON LEGEND
################################################################################

# Dummy dataset containing ALL microbial groups,
# so the legend shows every group even if absent from some panels

legend_data <- data.frame(
  Microbial_group = factor(names(Microbial_colors), levels = names(Microbial_colors)),
  Value = 1
)

legend_plot <- ggplot(legend_data, aes(x = Microbial_group, y = Value, fill = Microbial_group)) +
  geom_col(color = "black", linewidth = 0.3, show.legend = TRUE) +
  scale_fill_manual(
    values = Microbial_colors,
    breaks = names(Microbial_colors),
    labels = Microbial_labels[names(Microbial_colors)],
    drop = FALSE,
    name = NULL ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.text = element_text(size = 11),
    legend.key.size = grid::unit(0.5, "cm"),
    legend.spacing.x = grid::unit(0.3, "cm")
  )

common_legend <- cowplot::get_legend(legend_plot)


# COMBINE PLOTS AND LEGEND

PCA_complete_plot <- cowplot::plot_grid(
  PCA_final_plot,
  common_legend,
  ncol = 1,
  rel_heights = c(1, 0.12)
)

print(PCA_complete_plot)


################################################################################
# TOP 5 PLFA CONTRIBUTORS - GENERAL, CONTROL AND DROUGHT PCA
################################################################################

# PCA to analyse
PCA_list <- list(
  General = res.pca,
  Control = res.pca_control,
  Drought = res.pca_drought
)

# Axes to plot (use 1:2 for PC1 and PC2 only)
# Basically a c(1,2,3)
axes_to_plot <- 1:3

# Lists to store results after 
PCA_variable_data_by_PCA <- list()
PCA_contrib_data_by_PCA  <- list()
PCA_contrib_plots_by_PCA <- list()


################################################################################
# LOOP THROUGH GENERAL, CONTROL AND DROUGHT PCA
################################################################################

for (pca_name in names(PCA_list)) {
  
  # PCA result
  res_p <- PCA_list[[pca_name]]
  
  # Extract loadings and contributions
  var_p <- get_pca_var(res_p)
  
  
  ##############################################################################
  # COMPLETE TABLE OF LOADINGS AND CONTRIBUTIONS
  ##############################################################################
  
  variable_data <- data.frame(
    PLFA_original = rownames(var_p$contrib)
  )
  
  #paste0 connects everything without spaces in between
  for (k in axes_to_plot) {
    variable_data[[paste0("Loading_PC", k)]]      <- var_p$coord[, k]
    variable_data[[paste0("Contribution_PC", k)]] <- var_p$contrib[, k]
  }
  
  # Key used to match microbial-group classification
  # Modifies the names in the columns to match to the ones that R accepts
  # like the +, : or spaces
  # it applies to a text the transformation for read.csv()
  variable_data$PLFA_key <- make.names(variable_data$PLFA_original)
  
  # Add microbial group and original readable PLFA name
  
  # PLFA_groups %>% select(PLFA_key, PLFA, Microbial_group)
  #    keeps only three columns of the classification table:
  #    - PLFA_key        = matching key (same format as the PCA variable names);
  #    - PLFA            = original readable PLFA name (with "+"), used as plot label;
  #    - Microbial_group = microbial group, used to colour the bars.
  
  # 2) %>% passes variable_data as the first (left) table to left_join().
  
  # 3) left_join(..., by = "PLFA_key") merges the two tables:
  #    for each row of variable_data, it looks for the row of PLFA_groups
  #    with the same PLFA_key and copies its PLFA and Microbial_group columns.
  #
  #    "Left" means that variable_data (the left table) is kept as reference:
  #    - all its rows are kept;
  #    - if a PLFA has no match, the row is kept but gets NA in PLFA and Microbial_group;
  #    - rows of PLFA_groups with no match are ignored.
  variable_data <- variable_data %>%
    left_join(
      PLFA_groups %>%
        select(PLFA_key, PLFA, Microbial_group),
      by = "PLFA_key"
    )
  
  # Store complete table
  PCA_variable_data_by_PCA[[pca_name]] <- variable_data
  
  PCA_contrib_data_by_PCA[[pca_name]]  <- list()
  PCA_contrib_plots_by_PCA[[pca_name]] <- list()
  
  
  ##############################################################################
  # LOOP THROUGH AXES: TOP 5 CONTRIBUTORS + PLOT
  ##############################################################################
  
  for (k in axes_to_plot) {
    
    loading_col <- paste0("Loading_PC", k)
    contrib_col <- paste0("Contribution_PC", k)
    
    # Explained variance of the axis (for the panel title)
    explained <- round(res_p$eig[k, 2], 1)
    
    PC_data <- variable_data %>%
      
      # mutate() creates new columns
      # .data[[loading_col]] means "the column that has its name in written 
      # inside loading_col" => Loading_PC(k)
      mutate(
        Loading      = .data[[loading_col]],
        Contribution = .data[[contrib_col]]
      ) %>%
      
      # orders the PLFA by the highest to lowest contribution (desc = decrescente)
      arrange(desc(Contribution)) %>%
      
      slice_head(n = 5) %>%
      
      mutate(
        # sign(Loading) returns +1 if the loading is positive and -1 if it is negative.
        #
        # Signed_contribution: the contribution is always positive (it is a percentage).
        # Multiplying it by the sign of the loading makes it negative for PLFAs
        # located on the negative side of the axis.
        # In the plot, these PLFAs will have bars pointing to the left,
        # the others to the right.
        Signed_contribution = Contribution * sign(Loading),
        
        # Direction: text label, "Positive" or "Negative".
        # It is not used in the plot; it is only kept in the table as information.
        Direction = ifelse(
          Loading > 0,
          "Positive",
          "Negative"
        )
      ) %>%
      
      arrange(Signed_contribution)
    
    # Facet label
    PC_data$Group <- paste0(pca_name, " - PC", k, " (", explained, "%)")
    
    # Store data
    PCA_contrib_data_by_PCA[[pca_name]][[paste0("PC", k)]] <- PC_data
    
    
    # PLOT
    
    p_PC <- ggplot(
      PC_data,
      aes( x = Signed_contribution, y = reorder(PLFA, Signed_contribution),
        fill = Microbial_group ) ) +
      geom_col(width = 0.7, color = "black", linewidth = 0.4) +
      geom_vline(xintercept = 0, color = "black", linewidth = 0.5) +
      scale_fill_manual(
        values = Microbial_colors,
        limits = names(Microbial_colors),
        breaks = names(Microbial_colors),
        labels = Microbial_labels[names(Microbial_colors)],
        drop = FALSE,
        name = NULL
      ) +
      facet_wrap(~ Group, axes = "all", axis.labels = "all") +
      theme_bw() +
      theme(
        panel.grid = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.7),
        legend.position = "none",
        axis.text.x = element_text(size = 9),
        axis.text.y = element_text(size = 9),
        strip.text = element_text(size = 10)
      ) +
      labs(title = NULL, x = NULL, y = "")
    
    # Store plot
    PCA_contrib_plots_by_PCA[[pca_name]][[paste0("PC", k)]] <- p_PC
  }
}

# CHECK
PCA_contrib_plots_by_PCA$General$PC1
PCA_contrib_plots_by_PCA$General$PC2

PCA_contrib_plots_by_PCA$Control$PC1
PCA_contrib_plots_by_PCA$Drought$PC1


################################################################################
# COMBINE CONTRIBUTION PLOTS - ONE FIGURE FOR EACH PCA
################################################################################

# One separate figure is created for General, Control and Drought.
# Each figure contains PC1, PC2 and PC3 side by side + the common legend.

# IMPORTANT:
# General, Control and Drought axes come from independent PCAs.
# The sign of the bars is NOT comparable between figures.

PCA_complete_plot_by_PCA <- list()

for (pca_name in names(PCA_list)) {
  
  # Plots of this PCA, in axis order (PC1, PC2, PC3)
  plots_p <- PCA_contrib_plots_by_PCA[[pca_name]][paste0("PC", axes_to_plot)]
  
  # Align panels
  aligned_p <- cowplot::align_plots(
    plotlist = plots_p,
    align = "hv",
    axis = "tblr"
  )
  
  # Combine plots (1 row x number of axes)
  final_p <- cowplot::plot_grid(
    plotlist = aligned_p,
    ncol = length(axes_to_plot),
    nrow = 1
  )
  
  # Add common legend
  complete_p <- cowplot::plot_grid(
    final_p,
    common_legend,
    ncol = 1,
    rel_heights = c(1, 0.25)
  )
  
  # Store figure
  PCA_complete_plot_by_PCA[[pca_name]] <- complete_p
}


# Visualize
print(PCA_complete_plot_by_PCA$General)
print(PCA_complete_plot_by_PCA$Control)
print(PCA_complete_plot_by_PCA$Drought)



################################################################################
# SAVE ALL PLOTS
################################################################################

library(ggplot2)
library(patchwork)
library(cowplot)


################################################################################
# FOLDERS


dir.create("Presentation_PNG", showWarnings = FALSE)

dir.create("Presentation_PNG/1_PCA_General",                showWarnings = FALSE)
dir.create("Presentation_PNG/2_PCA_Control_Drought",        showWarnings = FALSE)
dir.create("Presentation_PNG/3_PCA_Zones",                  showWarnings = FALSE)
dir.create("Presentation_PNG/4_Contributions_Zones",        showWarnings = FALSE)
dir.create("Presentation_PNG/5_Contributions_General_Control_Drought", showWarnings = FALSE)


################################################################################
# HELPER FUNCTION

# Shows the plot and saves it with the given name and size.
save_plot <- function(plot, file, width, height) {
  print(plot)
  ggsave(file, plot = plot, width = width, height = height, dpi = 300, bg = "white")
}

# Removes spaces from zone names used in file names ("Malga Coot" -> "Malga_Coot")
clean_name <- function(x) gsub(" ", "_", x)


################################################################################
# 1. GENERAL PCA

folder <- "Presentation_PNG/1_PCA_General/"

save_plot(pca_plot12, paste0(folder, "PCA_General_PC1_PC2.png"), width = 10, height = 7)
save_plot(pca_plot13, paste0(folder, "PCA_General_PC1_PC3.png"), width = 10, height = 7)

# Combined: PC1xPC2 + PC1xPC3
PCA_general_combined <- pca_plot12 + pca_plot13

save_plot(PCA_general_combined, paste0(folder, "PCA_General_combined.png"), width = 16, height = 7)


################################################################################
# 2. CONTROL AND DROUGHT PCA

folder <- "Presentation_PNG/2_PCA_Control_Drought/"

save_plot(pca_control_12, paste0(folder, "PCA_Control_PC1_PC2.png"), width = 10, height = 7)
save_plot(pca_control_13, paste0(folder, "PCA_Control_PC1_PC3.png"), width = 10, height = 7)
save_plot(pca_drought_12, paste0(folder, "PCA_Drought_PC1_PC2.png"), width = 10, height = 7)
save_plot(pca_drought_13, paste0(folder, "PCA_Drought_PC1_PC3.png"), width = 10, height = 7)

# Combined: Control (left) and Drought (right), PC1xPC2 (top) and PC1xPC3 (bottom)
PCA_treatment_combined <- (pca_control_12 + pca_drought_12) /
  (pca_control_13 + pca_drought_13)

save_plot(PCA_treatment_combined, paste0(folder, "PCA_Control_Drought_combined.png"), width = 16, height = 12)


################################################################################
# 3. PCA FOR EACH SAMPLING ZONE

folder <- "Presentation_PNG/3_PCA_Zones/"

# One file per zone
for (g in levels(group)) {
  save_plot(PCA_plots_by_group[[g]],
            paste0(folder, "PCA_Zone_", clean_name(g), ".png"),
            width = 7, height = 6)
}

# Combined: all six zones
PCA_zones_combined <- wrap_plots(PCA_plots_by_group, ncol = 3, guides = "collect") &
  theme(legend.position = "bottom")

save_plot(PCA_zones_combined, paste0(folder, "PCA_Zones_combined.png"), width = 16, height = 10)


################################################################################
# 4. CONTRIBUTIONS - EACH SAMPLING ZONE

folder <- "Presentation_PNG/4_Contributions_Zones/"

# Single panels (PC1 and PC2 of each zone)
# The legend was hidden in the panels: it is switched back on for the single files.
for (g in levels(group)) {
  for (pc in c("PC1", "PC2")) {
    
    p <- PCA_contrib_plots_by_group[[g]][[pc]] +
      theme(legend.position = "bottom") +
      guides(fill = guide_legend(nrow = 2))
    
    save_plot(p,
              paste0(folder, "Contrib_Zone_", clean_name(g), "_", pc, ".png"),
              width = 7, height = 5)
  }
}

# One figure per zone: PC1 + PC2 side by side + common legend
for (g in levels(group)) {
  
  aligned_g <- cowplot::align_plots(
    plotlist = PCA_contrib_plots_by_group[[g]][c("PC1", "PC2")],
    align = "hv", axis = "tblr"
  )
  
  panels_g <- cowplot::plot_grid(plotlist = aligned_g, ncol = 2, nrow = 1)
  
  figure_g <- cowplot::plot_grid(panels_g, common_legend,
                                 ncol = 1, rel_heights = c(1, 0.25))
  
  save_plot(figure_g,
            paste0(folder, "Contrib_Zone_", clean_name(g), ".png"),
            width = 12, height = 5)
}

# Combined: all zones (12 panels + common legend)
save_plot(PCA_complete_plot, paste0(folder, "Contrib_Zones_combined.png"), width = 18, height = 12)


################################################################################
# 5. CONTRIBUTIONS - GENERAL, CONTROL AND DROUGHT PCA

folder <- "Presentation_PNG/5_Contributions_General_Control_Drought/"

# Single panels (PC1, PC2, PC3 of each PCA)
for (pca_name in names(PCA_list)) {
  for (k in axes_to_plot) {
    
    pc <- paste0("PC", k)
    
    p <- PCA_contrib_plots_by_PCA[[pca_name]][[pc]] +
      theme(legend.position = "bottom") +
      guides(fill = guide_legend(nrow = 2))
    
    save_plot(p,
              paste0(folder, "Contrib_", pca_name, "_", pc, ".png"),
              width = 7, height = 5)
  }
}

# One figure per PCA: PC1 + PC2 + PC3 side by side + common legend
for (pca_name in names(PCA_list)) {
  save_plot(PCA_complete_plot_by_PCA[[pca_name]],
            paste0(folder, "Contrib_", pca_name, ".png"),
            width = 15, height = 5)
}

# One figure per PCA: PC1 + PC2 only, side by side + common legend
for (pca_name in names(PCA_list)) {
  
  aligned_p <- cowplot::align_plots(
    plotlist = PCA_contrib_plots_by_PCA[[pca_name]][c("PC1", "PC2")],
    align = "hv", axis = "tblr"
  )
  
  panels_p <- cowplot::plot_grid(plotlist = aligned_p, ncol = 2, nrow = 1)
  
  figure_p <- cowplot::plot_grid(panels_p, common_legend,
                                 ncol = 1, rel_heights = c(1, 0.25))
  
  save_plot(figure_p,
            paste0(folder, "Contrib_", pca_name, "_PC1_PC2.png"),
            width = 12, height = 5)
}


################################################################################
# PERMANOVA + PERMDISP
################################################################################


library(vegan)


################################################################################
# METADATA
################################################################################

# "Treatment" = experimental treatment: Control or Drought

# "Group" = sampling zone: A, B, C, D, E, F

# Each sampling zone contains both Control and Drought samples, sampling zone must be taken into account when testing 
# the overall effect of drought.

metadata <- data.frame(
  Treatment = Treatment,
  Group = group
)

rownames(metadata) <- rownames(PLFA_PCA)


# Check that metadata and PLFA matrix have the same sample order

head(metadata)

identical(
  rownames(metadata),
  rownames(PLFA_PCA)
)


# Check experimental design

table(metadata$Treatment)

table(metadata$Group)

table(
  metadata$Group,
  metadata$Treatment
)


################################################################################
# BRAY-CURTIS DISSIMILARITY MATRIX
################################################################################

# PERMANOVA does not operate directly on PCA scores.
# It tests differences in the original multivariate PLFA composition
# through a distance/dissimilarity matrix.

# Bray-Curtis dissimilarity is used because:

# - PLFA data represent multivariate ecological composition;
# - the variables are expressed as relative abundances (%);
# - the dataset contains several zeros;
# - Bray-Curtis focuses on differences in composition/abundance between samples.

# The same PLFA percentage matrix used for the PCA is used here.

PLFA_bray <- vegdist(
  PLFA_PCA,
  method = "bray"
)


################################################################################
# EXPLORATORY PERMANOVA - TREATMENT ONLY
################################################################################

# First, test Control vs Drought without accounting for sampling zone.

# IMPORTANT:
# This is only an exploratory/un-adjusted test.

# Because the six sampling zones are very different from each other, this model includes all spatial variation in the residual variation
# it should NOT be used as the main test of drought effect.

set.seed(123)

permanova_treatment_unadjusted <- adonis2(
  PLFA_bray ~ Treatment,
  data = metadata,
  permutations = 9999
)

permanova_treatment_unadjusted


################################################################################
# PERMANOVA - SAMPLING ZONE + TREATMENT
################################################################################

# Sampling zone is now explicitly included in the model.

# Model:

# PLFA composition ~ Treatment + Sampling zone

# This allows us to evaluate:

# 1) whether PLFA composition differs among sampling zones;
# 2) whether Treatment explains additional variation after accounting for differences among sampling zones.

# by = "margin" tests each term while accounting for the other term
# included in the model.

set.seed(123)

permanova_main <- adonis2(
  PLFA_bray ~ Treatment + Group,
  data = metadata,
  permutations = 9999,
  by = "margin"
)

permanova_main


################################################################################
# PERMANOVA - TREATMENT × SAMPLING ZONE INTERACTION
################################################################################

# The interaction tests whether the response to drought depends
# on the sampling zone.

# Model:

# PLFA composition ~ Treatment + Group + Treatment:Group

# Treatment:Group asks:

# "Does drought affect PLFA composition differently in zones A-F?"

# by = "terms" gets the individual terms of the model

# Since the design is balanced, Treatment and Group are well represented across the dataset.

set.seed(123)

permanova_interaction <- adonis2(
  PLFA_bray ~ Treatment * Group,
  data = metadata,
  permutations = 9999,
  by = "terms"
)

permanova_interaction


################################################################################
# MAIN TEST OF DROUGHT EFFECT, ACCOUNTING FOR SAMPLING ZONE
################################################################################

# This is the most important test for the overall effect of drought.

# Sampling zone is included FIRST in the model:

# PLFA composition ~ Group + Treatment

# Therefore, the large amount of variation associated with sampling zone
# is accounted for before testing Treatment.

# In addition:

# strata = metadata$Group

# restricts permutations within each sampling zone.

# This is appropriate because Control and Drought samples should be
# compared within the spatial structure represented by A-F rather than
# freely permuting samples among completely different sampling zones.

# IMPORTANT:
# In this model, Group is ALSO used as the permutation stratum.
# Therefore, DO NOT interpret the permutation p-value of Group here.

# Interpret ONLY the Treatment test from this model.

# The Group effect should instead be evaluated from "permanova_main".

set.seed(123)

permanova_treatment_final <- adonis2(
  PLFA_bray ~ Group + Treatment,
  data = metadata,
  permutations = 9999,
  strata = metadata$Group,
  by = "terms"
)

permanova_treatment_final


################################################################################
# PERMDISP - TREATMENT
################################################################################

# A significant PERMANOVA can result from:

# 1) different multivariate centroids (different composition);
# OR
# 2) different within-group dispersions.

# PERMDISP therefore tests whether Control and Drought have similar
# multivariate dispersion around their respective centroids.

# Ideally:

# PERMDISP p > 0.05

# This means there is no evidence that Control and Drought differ
# simply because one treatment is more variable than the other.

disp_treatment <- betadisper(
  PLFA_bray,
  metadata$Treatment
)

disp_treatment


set.seed(123)

permdisp_treatment <- permutest(
  disp_treatment,
  permutations = 9999
)

permdisp_treatment


# Optional diagnostic plots

plot(disp_treatment)

boxplot(disp_treatment)


################################################################################
# PERMDISP - SAMPLING ZONE
################################################################################

# The same assumption must also be checked for sampling zones A-F.

# A significant result indicates that at least some sampling zones
# differ in their internal multivariate variability.

# If PERMDISP is significant, a significant PERMANOVA effect of Group
# must be interpreted cautiously because both differences in centroid
# and differences in dispersion may contribute to the result.

disp_group <- betadisper(
  PLFA_bray,
  metadata$Group
)

disp_group


set.seed(123)

permdisp_group <- permutest(
  disp_group,
  permutations = 9999
)

permdisp_group


# Optional diagnostic plots

plot(disp_group)

boxplot(disp_group)


################################################################################
# PAIRWISE PERMDISP FOR SAMPLING ZONES
################################################################################

# Run this because the overall PERMDISP for Group is significant.

# It allows us to investigate which sampling zones contribute most
# to the heterogeneity of multivariate dispersion.

set.seed(123)

permdisp_group_pairwise <- permutest(
  disp_group,
  permutations = 9999,
  pairwise = TRUE
)

permdisp_group_pairwise


################################################################################
# FINAL OUTPUTS TO KEEP
################################################################################

# Unadjusted effect of Treatment
# -> exploratory only

permanova_treatment_unadjusted


# Effects of Treatment and sampling zone
# -> use Group result from here

permanova_main


# Test whether drought response differs among sampling zones

permanova_interaction


# Main test of drought after accounting for sampling zone
# -> interpret Treatment only

permanova_treatment_final


# Check homogeneity of dispersion between Control and Drought

permdisp_treatment


# Check homogeneity of dispersion among sampling zones

permdisp_group


# If Group dispersion is heterogeneous:
# identify which zones differ

permdisp_group_pairwise


################################################################################
# INTERPRETATION OF CURRENT RESULTS
################################################################################

# =============================================================================
# INTERPRETAZIONE INIZIALE – PERMANOVA e PERMDISP sui profili PLFA (Bray-Curtis)
# n = 48 campioni, 6 siti (Group) x 2 trattamenti (Treatment), 8 campioni per sito
# =============================================================================

# --- 1) PERMANOVA solo Treatment (non aggiustata) ----------------------------
# Il trattamento da solo spiega lo 0.28% della variabilità della composizione
# PLFA (R2 = 0.003; F = 0.13; p = 0.98). Nessun effetto rilevabile.
# Qui però tutta la variabilità tra siti finisce nei residui e "nasconde"
# un eventuale effetto del trattamento. Per questo serve il modello con Group.

# --- 2) PERMANOVA additiva Treatment + Group (effetti marginali) -------------
# - Group (sito): effetto molto forte e significativo (R2 = 0.856; F = 49.8;
#   p = 0.0001). Il sito spiega circa l'86% della variabilità totale: la
#   composizione della comunità microbica è determinata soprattutto da
#   suolo, clima e uso del suolo, cioè dal sito di provenienza.
# - Treatment: sempre non significativo (R2 = 0.003; p = 0.48), anche dopo
#   aver tolto la variabilità dovuta al sito. L'F sale da 0.13 a 0.81 solo
#   perché si riduce il residuo, ma l'effetto resta trascurabile.
# - Residuo: circa 14%, quindi il modello spiega gran parte della variabilità.

# --- 3) PERMANOVA con interazione Treatment * Group (sequenziale) ------------
# L'interazione non è significativa (R2 = 0.012; F = 0.68; p = 0.80):
# il trattamento non ha effetto in nessun sito, cioè non c'è un sito in cui
# "funziona" e uno in cui no. La risposta, o meglio la mancata risposta,
# è coerente tra i siti. Si può tenere il modello additivo (punto 2).

# --- 4) PERMANOVA con permutazioni ristrette entro sito (strata = Group) -----
# Questo è il test più corretto per il trattamento, perché le permutazioni
# avvengono solo all'interno di ogni sito e rispettano la struttura a blocchi
# del disegno. Treatment: p = 0.54, quindi si conferma l'assenza di effetto.
# ATTENZIONE: la riga "Group" di questo output NON va interpretata.
# Con strata = Group le etichette di sito non vengono mai permutate, quindi
# il p-value di Group (0.54, identico a quello di Treatment) non ha
# significato. Per l'effetto del sito usare il modello del punto 2.

# --- 5) PERMDISP – omogeneità delle dispersioni ------------------------------
# a) Treatment: dispersioni omogenee (F = 0.003; p = 0.96). I due trattamenti
#    hanno la stessa variabilità interna, quindi l'assunzione della PERMANOVA
#    è rispettata e il risultato "nessun effetto del trattamento" è affidabile.
#
# b) Group: dispersioni eterogenee tra siti (F = 4.68; p = 0.0025).
#    Alcuni siti hanno una variabilità interna diversa dagli altri, quindi
#    l'effetto significativo di Group nella PERMANOVA potrebbe essere in parte
#    dovuto a differenze di dispersione e non solo di posizione (centroide).
#    Detto questo, con R2 = 0.86 e F di circa 50 è molto improbabile che
#    l'effetto sito dipenda solo dalla dispersione: i siti differiscono
#    realmente nella composizione PLFA. Conviene comunque citarlo come
#    limite e verificarlo visivamente con PCoA/NMDS.
#
# c) Pairwise PERMDISP: l'eterogeneità dipende quasi solo da FAGIANA, che ha
#    una dispersione diversa da tutti gli altri siti (p da 0.001 a 0.013).
#    Tra gli altri 5 siti (Gavia, Malga Coot, Tribil, Torricchio,
#    Val Venosta) non ci sono differenze di dispersione (tutti p > 0.48).
#    NB: i p pairwise NON sono corretti per confronti multipli (15 test).
#    Con correzione di Holm restano significativi Fagiana vs Val Venosta,
#    Gavia e Malga Coot (p.adj circa 0.02-0.03). Fagiana vs Tribil
#    (p.adj circa 0.06) e Fagiana vs Torricchio (circa 0.15) non lo sono più.
#    -> da controllare con p.adjust(..., method = "holm").
#    -> verificare con boxplot(betadisper) se a Fagiana la dispersione è
#       maggiore o minore degli altri siti.

# --- SINTESI ------------------------------------------------------------------
# 1. La composizione della comunità microbica (PLFA) dipende fortemente
#    dal sito (circa 86% della variabilità spiegata).
# 2. Il trattamento non modifica la composizione PLFA, né in generale né
#    all'interno dei singoli siti: interazione n.s., test stratificato n.s.
# 3. Il risultato sul trattamento è solido (dispersioni omogenee).
# 4. L'effetto sito va riportato con la nota sull'eterogeneità delle
#    dispersioni, che si deve soprattutto al sito Fagiana.
# =============================================================================
