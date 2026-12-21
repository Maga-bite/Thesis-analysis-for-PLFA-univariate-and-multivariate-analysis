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



################################################################################
################################################################################
################################################################################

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
################################################################################
################################################################################


scatter_qpcr <- ggplot(qPCR_mod,
                       aes(x = Bacteria, y = Fungi,
                           color = Treatment, shape = Group)) +
  # linee a rapporto F:B costante (diagonali in scala log)
  geom_abline(intercept = log10(c(0.001, 0.01, 0.1)), slope = 1,
              linetype = "dotted", color = "grey50") +
  geom_point(size = 3.5, alpha = 0.8) +
  scale_x_log10() +
  scale_y_log10() +
  scale_color_manual(values = c("Control" = "#2A788E", "Drought" = "#5DC863")) +
  scale_shape_manual(values = c(
    "Fagiana" = 16, "Gavia" = 17, "Malga Coot" = 15,
    "Tribil" = 18, "Torricchio" = 3, "Val Venosta" = 8)) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.7)) +
  labs(x = expression("16S rRNA gene copies g"^{-1}*" soil"),
       y = expression("ITS gene copies g"^{-1}*" soil"),
       color = "Treatment", shape = "Group")

scatter_qpcr

cor.test(log(qPCR_mod$Bacteria), log(qPCR_mod$Fungi), method = "spearman")



################################################################################
# qPCR ABUNDANCE - Bacteria, Fungi, F:B ratio
################################################################################

library(tidyverse)
library(patchwork)

qPCR <- data.frame(
  Sample    = rownames(data),
  Group     = dpcr$Group,
  Treatment = Treatment,
  Bacteria  = data$X16S,
  Fungi     = data$ITS
) %>%
  mutate(FB_ratio = ifelse(Bacteria > 0, Fungi / Bacteria, NA))

qPCR_long <- qPCR %>%
  pivot_longer(
    cols      = c(Bacteria, Fungi, FB_ratio),
    names_to  = "Microbial_group",
    values_to = "Abundance"
  ) %>%
  mutate(Microbial_group = factor(
    Microbial_group,
    levels = c("Bacteria", "Fungi", "FB_ratio"),
    labels = c("Bacteria (16S)", "Fungi (ITS)", "F:B ratio")
  ))

# CHECK:
table(qPCR_long$Microbial_group, qPCR_long$Treatment)


plot_qpcr <- function(df, group_label, y_lab) {
  df %>%
    filter(Microbial_group == group_label) %>%
    ggplot(aes(x = Group, y = Abundance, fill = Treatment)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.6,
                 position = position_dodge(width = 0.75)) +
    stat_boxplot(geom = "errorbar", width = 0.35, linewidth = 0.35,
                 position = position_dodge(width = 0.75)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.1,
                                               dodge.width = 0.75, seed = 123),
               size = 2, color = "#440154", alpha = 0.6) +
    scale_fill_manual(values = c("Control" = "#2A788E",
                                 "Drought" = "#5DC863")) +
    facet_wrap(~ Microbial_group, scales = "free_y",
               axes = "all_x", axis.labels = "all_x") +
    scale_y_continuous(limits = c(0, NA),
                       breaks = function(x) pretty(x, n = 5)) +
    theme_bw() +
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = 30, hjust = 1)) +
    labs(x = "", y = y_lab)
}


q1 <- plot_qpcr(qPCR_long, "Bacteria (16S)",
                expression("16S rRNA gene copies g"^{-1}*" soil"))

q2 <- plot_qpcr(qPCR_long, "Fungi (ITS)",
                expression("ITS gene copies g"^{-1}*" soil"))

q3 <- plot_qpcr(qPCR_long, "F:B ratio",
                "Fungi:Bacteria ratio (ITS:16S)")

q1 / q2 / q3 + plot_layout(guides = "collect")


################################################################################
# LINEAR MIXED MODELS - qPCR
################################################################################

library(nlme)
library(emmeans)

# Dataset per i modelli: formato largo (una colonna per variabile)
# I campioni con valore 0 vengono esclusi, perché log(0) = -Inf
qPCR_mod <- qPCR %>%
  filter(Bacteria > 0, Fungi > 0) %>%
  mutate(
    Group     = factor(Group),
    Treatment = factor(Treatment, levels = c("Control", "Drought"))
  )

# CHECK: quanti campioni restano per sito e trattamento
table(qPCR_mod$Group, qPCR_mod$Treatment)


################################################################################
# MODELLI - dati non trasformati e log-trasformati
################################################################################

# Sito (Group) come effetto random: si stima l'effetto generale della siccità
vars <- c("Bacteria", "Fungi", "FB_ratio")

models <- list()

for (v in vars) {
  
  # Non trasformato
  models[[v]] <- lme(
    as.formula(paste0(v, " ~ Treatment")),
    random = ~ 1 | Group,
    data   = qPCR_mod
  )
  
  # Log-trasformato
  models[[paste0(v, "_log")]] <- lme(
    as.formula(paste0("log(", v, ") ~ Treatment")),
    random = ~ 1 | Group,
    data   = qPCR_mod
  )
}

names(models)


################################################################################
# RISULTATI E CONTROLLO DELLE ASSUNZIONI
################################################################################

for (m in names(models)) {
  
  cat("\n\n====================", m, "====================\n")
  
  print(summary(models[[m]]))
  print(anova(models[[m]]))
  
  # Normalità dei residui
  print(shapiro.test(resid(models[[m]])))
  
  # Residui vs fitted e QQ-plot
  # (dentro un ciclo i grafici di nlme vanno stampati con print)
  print(plot(models[[m]], resid(., scaled = TRUE) ~ fitted(.),
             abline = 0, main = m))
  print(qqnorm(models[[m]], main = m))
  
  # Intercette random dei siti
  print(plot(ranef(models[[m]]), main = m))
}


################################################################################
# EFFETTO DELLA SICCITÀ RIPORTATO SULLA SCALA ORIGINALE
################################################################################

# Per i modelli log, type = "response" restituisce il rapporto Drought/Control
# (es. 0.80 = -20% con la siccità)

emmeans(models[["Bacteria_log"]], pairwise ~ Treatment, type = "response")
emmeans(models[["Fungi_log"]],    pairwise ~ Treatment, type = "response")
emmeans(models[["FB_ratio_log"]], pairwise ~ Treatment, type = "response")

################################################################################
# SAVE ALL PLOTS - qPCR (PCA, ABUNDANCE AND LMM)
################################################################################

library(ggplot2)
library(patchwork)


################################################################################
# FOLDERS

dir.create("Presentation_PNG", showWarnings = FALSE)

dir.create("Presentation_PNG/10_qPCR_PCA",             showWarnings = FALSE)
dir.create("Presentation_PNG/11_qPCR_Site_Treatment",  showWarnings = FALSE)
dir.create("Presentation_PNG/12_qPCR_LMM_Diagnostics", showWarnings = FALSE)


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
# 10. qPCR PCA

folder <- "Presentation_PNG/10_qPCR_PCA/"

# PCA PC1 x PC2 (Treatment = colour, Group = shape)
save_plot(pca_plot12, paste0(folder, "qPCR_PCA_PC1_PC2.png"), width = 7, height = 5)

# Scree plot
scree_qpcr <- fviz_eig(res.pca, addlabels = TRUE)
save_plot(scree_qpcr, paste0(folder, "qPCR_PCA_Scree.png"), width = 6, height = 4)


################################################################################
# 11. qPCR: CONTROL VS DROUGHT WITHIN EACH SITE

folder <- "Presentation_PNG/11_qPCR_Site_Treatment/"

plots_qpcr_site <- list(
  "Bacteria_16S" = q1,
  "Fungi_ITS"    = q2,
  "FB_ratio"     = q3
)

for (name in names(plots_qpcr_site)) {
  save_plot(plots_qpcr_site[[name]],
            paste0(folder, "qPCR_Site_Treatment_", name, ".png"),
            width = 9, height = 5)
}

# Combined: Bacteria, Fungi and F:B stacked, with a shared legend
qpcr_combined <- q1 / q2 / q3 + plot_layout(guides = "collect")

save_plot(qpcr_combined, paste0(folder, "qPCR_Site_Treatment_combined.png"), width = 8, height = 12)


################################################################################
# 12. qPCR LMM DIAGNOSTICS (raw and log-transformed models)

folder <- "Presentation_PNG/12_qPCR_LMM_Diagnostics/"

diag_models_qpcr <- list(
  "Bacteria_raw" = models[["Bacteria"]],
  "Bacteria_log" = models[["Bacteria_log"]],
  "Fungi_raw"    = models[["Fungi"]],
  "Fungi_log"    = models[["Fungi_log"]],
  "FB_ratio_raw" = models[["FB_ratio"]],
  "FB_ratio_log" = models[["FB_ratio_log"]]
)

for (name in names(diag_models_qpcr)) {
  
  m <- diag_models_qpcr[[name]]
  
  # The three diagnostic plots
  res_fit <- plot(m, resid(., scaled = TRUE) ~ fitted(.), abline = 0,
                  main = "Residuals vs fitted")
  res_qq  <- qqnorm(m, main = "Normal Q-Q plot")
  re_plot <- plot(ranef(m), main = "Random effects (sites)")
  
  # Single files
  save_lattice(res_fit, paste0(folder, "qPCR_Diag_", name, "_ResidFitted.png"), width = 6, height = 5)
  save_lattice(res_qq,  paste0(folder, "qPCR_Diag_", name, "_QQ.png"),          width = 6, height = 5)
  save_lattice(re_plot, paste0(folder, "qPCR_Diag_", name, "_RanEf.png"),       width = 6, height = 5)
  
  # Combined: the three plots side by side
  png(paste0(folder, "qPCR_Diag_", name, "_combined.png"),
      width = 15, height = 5, units = "in", res = 300)
  print(res_fit, split = c(1, 1, 3, 1), more = TRUE)
  print(res_qq,  split = c(2, 1, 3, 1), more = TRUE)
  print(re_plot, split = c(3, 1, 3, 1), more = FALSE)
  dev.off()
}
