# Q10 Thermal Sensitivity - Complete Analysis
# Seebacher et al. (2015) supplemental dataset
# Author: August Reardon
#
# Sections:
#   1.  Load and clean data
#   2.  Calculate Q10 values (acute, post-acclimation, plasticity)
#  3.  OUTLIER COMPARISON: with vs without exclusion criteria
#  3B. WorldClim environmental variability analysis
#  3C. Phylogenetic sensitivity (taxonomic random effects)
#   4.  Figure: Acute vs Post-acclimation Q10 on same graph
#   5.  Figure: Plasticity vs latitude
#  6.  Figure: Habitat map
#  7.  Figure: Q10 vs latitude by habitat (combined)
#   8.  Figure: Q10 vs latitude by habitat (faceted)
#  9.  Figure: Q10 distribution by habitat (boxplot)
#  10. 4-panel habitat figure
# 11. Summary statistics and regression by habitat#

for (pkg in c("readxl", "ggplot2", "dplyr", "tidyr", "maps", "gridExtra", "effsize")) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    install.packages(pkg)
    library(pkg, character.only = TRUE)
  }
}


# STEP 1: LOAD AND CLEAN DATA
#============================================================

df <- read_excel("Seebacher et al supplemental data.xlsx", sheet = 1, skip = 5)

cat("Raw data loaded:", nrow(df), "rows\n")

df_raw <- data.frame(
Species   = as.character(df$Species),
Genus     = as.character(df$Genus),
  Habitat   = as.character(df$Habitat),
 Latitude  = as.numeric(df$lat),
 Longitude = as.numeric(df$long),
 T1        = as.numeric(df$`1.0`),
  T2        = as.numeric(df$`2.0`),
  R1_1      = as.numeric(df$`R1,1`),
  R1_2      = as.numeric(df$`R1,2`),
  R2_1      = as.numeric(df$`R2,1`),
  R2_2      = as.numeric(df$`R2,2`)
)

sapply(df_raw[, c("Latitude","Longitude","T1","T2","R1_1","R1_2","R2_1","R2_2")],
       function(x) sum(is.na(x)))

df_raw$Habitat <- dplyr::recode(df_raw$Habitat,
                                "f" = "Freshwater", "m" = "Marine", "t" = "Terrestrial"
)

df_base <- df_raw %>%
  filter(
    !is.na(Latitude), !is.na(Longitude),
    !is.na(T1), !is.na(T2),
    !is.na(R1_1), !is.na(R1_2),
    R1_1 > 0, R1_2 > 0
  )

cat("Rows after removing NAs and non-positive rates:", nrow(df_base), "\n")

# ============================================================
# STEP 2: CALCULATE Q10 VALUES
# ============================================================

df_base <- df_base %>%
  mutate(
    Abs_Latitude = abs(Latitude),
    Temp_diff    = T2 - T1,
    Q10_cold     = (R1_2 / R1_1)^(10 / Temp_diff),
    Q10_warm     = ifelse(!is.na(R2_1) & !is.na(R2_2) & R2_1 > 0 & R2_2 > 0,
                          (R2_2 / R2_1)^(10 / Temp_diff),
                          NA),
    Q10_acute    = rowMeans(cbind(Q10_cold, Q10_warm), na.rm = TRUE),
    Q10_post     = ifelse(!is.na(R2_2) & R2_2 > 0,
                (R2_2 / R1_1)^(10 / Temp_diff),
            NA),
    Plasticity   = Q10_acute - Q10_post
  )

# ============================================================
# STEP 3: OUTLIER COMPARISON
# ============================================================

cat("\n", strrep("=", 60), "\n")
cat("STEP 3: OUTLIER COMPARISON\n")
cat(strrep("=", 60), "\n\n")

df_nofilter <- df_base %>%
  filter(!is.na(Q10_acute), is.finite(Q10_acute))

cor_nofilter <- cor.test(df_nofilter$Q10_acute, df_nofilter$Abs_Latitude)
lm_nofilter  <- lm(Q10_acute ~ Abs_Latitude, data = df_nofilter)



cat("VERSION A: No exclusion criteria\n")
cat("  n=", nrow(df_nofilter), "\n")
cat("  Mean Q10=", round(mean(df_nofilter$Q10_acute, na.rm = TRUE), 3), "\n")
cat("  SD Q10=", round(sd(df_nofilter$Q10_acute,   na.rm = TRUE), 3), "\n")
cat("  Max Q10         =", round(max(df_nofilter$Q10_acute,  na.rm = TRUE), 3), "\n")
cat("  r=", round(cor_nofilter$estimate, 4), "\n")
cat("  p=", format.pval(cor_nofilter$p.value, digits = 3), "\n")
cat("  slope=", round(coef(lm_nofilter)[2], 5), "\n")
cat("  95% CI for r =",
    round(cor_nofilter$conf.int[1], 3), "to",
    round(cor_nofilter$conf.int[2], 3), "\n\n")

df_filtered <- df_base %>%
  filter(
    Temp_diff >= 5,
    Q10_acute > 0.5, Q10_acute < 10,
    is.finite(Q10_acute)
  )

cor_filtered <- cor.test(df_filtered$Q10_acute, df_filtered$Abs_Latitude)
lm_filtered  <- lm(Q10_acute ~ Abs_Latitude, data = df_filtered)

cat("VERSION B: Seebacher exclusion criteria applied\n")
cat("  (deltaT >= 5 degrees, Q10 between 0.5 and 10)\n")
cat("  n =", nrow(df_filtered), "\n")
cat("  Rows excluded=", nrow(df_nofilter) - nrow(df_filtered), "\n")
cat("  Mean Q10 =", round(mean(df_filtered$Q10_acute, na.rm = TRUE), 3), "\n")
cat("  SD Q10=", round(sd(df_filtered$Q10_acute,   na.rm = TRUE), 3), "\n")
cat("  Max Q10=", round(max(df_filtered$Q10_acute,  na.rm = TRUE), 3), "\n")
cat("  r =", round(cor_filtered$estimate, 4), "\n")
cat("  p  =", format.pval(cor_filtered$p.value, digits = 3), "\n")
cat("  slope  =", round(coef(lm_filtered)[2], 5), "\n")
cat("  95% CI for r =", round(cor_filtered$conf.int[1], 3), "to", round(cor_filtered$conf.int[2], 3), "\n\n")

cat(strrep("-", 60), "\n")
cat("COMPARISON SUMMARY\n")
cat(strrep("-", 60), "\n")
comparison_table <- data.frame(
  Dataset  = c("No filter", "Filtered"),
  N    = c(nrow(df_nofilter), nrow(df_filtered)),
  Mean_Q10 = round(c(mean(df_nofilter$Q10_acute, na.rm = TRUE), mean(df_filtered$Q10_acute, na.rm = TRUE)), 3),
  SD_Q10   = round(c(sd(df_nofilter$Q10_acute, na.rm = TRUE), sd(df_filtered$Q10_acute, na.rm = TRUE)), 3),
  r = round(c(cor_nofilter$estimate, cor_filtered$estimate), 4),
  p  = c(format.pval(cor_nofilter$p.value, digits = 3), format.pval(cor_filtered$p.value, digits = 3)),
  slope  = round(c(coef(lm_nofilter)[2], coef(lm_filtered)[2]), 5)
)
print(comparison_table)
write.csv(comparison_table, "outlier_comparison.csv", row.names = FALSE)
cat("Saved: outlier_comparison.csv\n")

# Define df_clean here so Steps 3B and 3C can use it
df_clean <- df_filtered

# ============================================================
# STEP 3B: WORLDCLIM ENVIRONMENTAL VARIABILITY ANALYSIS
# ============================================================

if (!require("geodata", quietly = TRUE)) {
  install.packages("geodata")
  library(geodata)
}
if (!require("terra", quietly = TRUE)) {
  install.packages("terra")
  library(terra)
}

cat("\n", strrep("=", 60), "\n")
cat("STEP 3B: WORLDCLIM ENVIRONMENTAL VARIABILITY\n")
cat(strrep("=", 60), "\n\n")

wc <- worldclim_global(var = "bio", res = 10, path = tempdir())

coords_sv <- vect(df_clean[, c("Longitude", "Latitude")],
                geom = c("Longitude", "Latitude"),
             crs = "EPSG:4326")

bio_vals <- terra::extract(wc[[c("wc2.1_10m_bio_4", "wc2.1_10m_bio_7")]],
                           coords_sv, method = "bilinear")

# First buffer pass: 55km for coastal species
na_idx <- which(is.na(bio_vals[, 2]))
if (length(na_idx) > 0) {
  bio_buffer <- terra::extract(
    wc[[c("wc2.1_10m_bio_4", "wc2.1_10m_bio_7")]],
    coords_sv[na_idx],
    buffer = 55000,
    fun = mean, na.rm = TRUE
  )
  bio_vals[na_idx, ] <- bio_buffer
}

# Second buffer pass: 150km for marine species over open ocean
na_idx2 <- which(is.na(bio_vals[, 2]))
if (length(na_idx2) > 0) {
  bio_buffer2 <- terra::extract(
    wc[[c("wc2.1_10m_bio_4", "wc2.1_10m_bio_7")]],
    coords_sv[na_idx2],
    buffer = 150000,
    fun = mean, na.rm = TRUE
  )
  bio_vals[na_idx2, ] <- bio_buffer2
}

df_clean$Bio4 <- bio_vals[, 2]
df_clean$Bio7 <- bio_vals[, 3]

n_extracted <- sum(!is.na(df_clean$Bio4))
cat("WorldClim extraction:\n")
cat("  Observations with valid Bio4/Bio7:", n_extracted, "of", nrow(df_clean), "\n")
cat("  Missing (coastal/island edge effects):", nrow(df_clean) - n_extracted, "\n\n")

cr_bio4_lat <- cor.test(df_clean$Bio4, df_clean$Abs_Latitude, use = "complete.obs")
cr_bio7_lat <- cor.test(df_clean$Bio7, df_clean$Abs_Latitude, use = "complete.obs")
cat("Sanity check — Bio4 and Bio7 vs absolute latitude:\n")
cat("Bio4 ~ Abs_Latitude: r =", round(cr_bio4_lat$estimate, 3),
    " p =", format.pval(cr_bio4_lat$p.value, digits = 3), "\n")
cat("  Bio7 ~ Abs_Latitude: r =", round(cr_bio7_lat$estimate, 3),
    " p =", format.pval(cr_bio7_lat$p.value, digits = 3), "\n\n")

cat(strrep("-", 60), "\n")
cat("PRIMARY: Acute Q10 ~ Bio4 (Temperature Seasonality)\n")
df_bio <- df_clean %>% filter(!is.na(Bio4), !is.na(Q10_acute))
lm_bio4_acute <- lm(Q10_acute ~ Bio4, data = df_bio)
cr_bio4_acute <- cor.test(df_bio$Q10_acute, df_bio$Bio4)
cat(" n =", nrow(df_bio),
    " r =", round(cr_bio4_acute$estimate, 4),
    "p =", format.pval(cr_bio4_acute$p.value, digits = 3),
    "slope =", round(coef(lm_bio4_acute)[2], 6), "\n\n")

cat("MAIN: Acute Q10 ~ Bio7 (Annual Temperature Range)\n")
df_bio7 <- df_clean %>% filter(!is.na(Bio7), !is.na(Q10_acute))
lm_bio7_acute <- lm(Q10_acute ~ Bio7, data = df_bio7)
cr_bio7_acute <- cor.test(df_bio7$Q10_acute, df_bio7$Bio7)
cat("n =", nrow(df_bio7),
    "r =", round(cr_bio7_acute$estimate, 4),
    "p =", format.pval(cr_bio7_acute$p.value, digits = 3),
    "slope =", round(coef(lm_bio7_acute)[2], 6), "\n\n")

cat("MAIN: Plasticity ~ Bio4\n")
df_plast_bio <- df_clean %>%
  filter(!is.na(Bio4), !is.na(Plasticity), is.finite(Plasticity))
lm_bio4_plast <- lm(Plasticity ~ Bio4, data = df_plast_bio)
cr_bio4_plast <- cor.test(df_plast_bio$Plasticity, df_plast_bio$Bio4)
cat("n =", nrow(df_plast_bio),
    "  r =", round(cr_bio4_plast$estimate, 4),
    "p =", format.pval(cr_bio4_plast$p.value, digits = 3),
    " slope =", round(coef(lm_bio4_plast)[2], 6), "\n\n")

cat("MAIN: Plasticity ~ Bio7\n")
df_plast_bio7 <- df_clean %>%
  filter(!is.na(Bio7), !is.na(Plasticity), is.finite(Plasticity))
lm_bio7_plast <- lm(Plasticity ~ Bio7, data = df_plast_bio7)
cr_bio7_plast <- cor.test(df_plast_bio7$Plasticity, df_plast_bio7$Bio7)
cat(" n =", nrow(df_plast_bio7),
    " r =", round(cr_bio7_plast$estimate, 4),
    " p =", format.pval(cr_bio7_plast$p.value, digits = 3),
    " slope =", round(coef(lm_bio7_plast)[2], 6), "\n\n")

cat(strrep("-", 60), "\n")
cat("COMPARISON: Latitude vs Bio4 vs Bio7 as predictors of Plasticity\n")
cat(strrep("-", 60), "\n")
predictor_comparison <- data.frame(
  Predictor = c("Abs_Latitude", "Bio4_Seasonality", "Bio7_AnnualRange"),
  r         = round(c(
    cor(df_plast_bio$Plasticity, df_plast_bio$Abs_Latitude, use = "complete.obs"),
  cr_bio4_plast$estimate,
  cor(df_plast_bio7$Plasticity, df_plast_bio7$Bio7, use = "complete.obs")
  ), 4),
  r_squared = round(c(
    cor(df_plast_bio$Plasticity, df_plast_bio$Abs_Latitude, use = "complete.obs")^2,
    cr_bio4_plast$estimate^2,
    cor(df_plast_bio7$Plasticity, df_plast_bio7$Bio7, use = "complete.obs")^2
  ), 4),
  p = c(
  format.pval(cor.test(df_plast_bio$Plasticity, df_plast_bio$Abs_Latitude)$p.value, digits = 3),
   format.pval(cr_bio4_plast$p.value, digits = 3),
  format.pval(cr_bio7_plast$p.value, digits = 3)
  )
)
print(predictor_comparison)
write.csv(predictor_comparison, "predictor_comparison.csv", row.names = FALSE)
cat("Saved: predictor_comparison.csv\n\n")

# ============================================================
# STEP 3B-SUPPLEMENT: BIO4 ANALYSIS — FRESHWATER + TERRESTRIAL ONLY
# (Bio4 is an air-temperature metric; excluding marine to avoid
#  mismatch between terrestrial climate and ocean thermal regimes)
# ============================================================
cat("\n", strrep("=", 60), "\n")
cat("STEP 3B-SUPPLEMENT: BIO4 — FRESHWATER + TERRESTRIAL ONLY\n")
cat(strrep("=", 60), "\n\n")

df_land <- df_clean %>%
  filter(Habitat %in% c("Freshwater", "Terrestrial"),
         !is.na(Bio4), !is.na(Plasticity), is.finite(Plasticity),
         !is.na(Q10_acute))

cat("Sample size (freshwater + terrestrial):", nrow(df_land), "\n")
cat("  Freshwater:  ", sum(df_land$Habitat == "Freshwater"), "\n")
cat("  Terrestrial: ", sum(df_land$Habitat == "Terrestrial"), "\n\n")

# --- Acute Q10 ~ Bio4 ---
lm_bio4_acute_land  <- lm(Q10_acute ~ Bio4, data = df_land)
cr_bio4_acute_land  <- cor.test(df_land$Q10_acute, df_land$Bio4)
cat("Acute Q10 ~ Bio4 (land only):\n")
cat("  n =", nrow(df_land),
    "  r =", round(cr_bio4_acute_land$estimate, 4),
    "  p =", format.pval(cr_bio4_acute_land$p.value, digits = 3),
    "  slope =", round(coef(lm_bio4_acute_land)[2], 6), "\n\n")

# --- Plasticity ~ Bio4 ---
lm_bio4_plast_land  <- lm(Plasticity ~ Bio4, data = df_land)
cr_bio4_plast_land  <- cor.test(df_land$Plasticity, df_land$Bio4)
cat("Plasticity ~ Bio4 (land only):\n")
cat("  n =", nrow(df_land),
    "  r =", round(cr_bio4_plast_land$estimate, 4),
    "  p =", format.pval(cr_bio4_plast_land$p.value, digits = 3),
    "  slope =", round(coef(lm_bio4_plast_land)[2], 6), "\n\n")

# --- Plasticity ~ Latitude on same subset (for apples-to-apples) ---
lm_lat_plast_land  <- lm(Plasticity ~ Abs_Latitude, data = df_land)
cr_lat_plast_land  <- cor.test(df_land$Plasticity, df_land$Abs_Latitude)
cat("Plasticity ~ Abs_Latitude (land only, for comparison):\n")
cat("  n =", nrow(df_land),
    "  r =", round(cr_lat_plast_land$estimate, 4),
    "  p =", format.pval(cr_lat_plast_land$p.value, digits = 3),
    "  slope =", round(coef(lm_lat_plast_land)[2], 6), "\n\n")

# --- Comparison table ---
land_table <- data.frame(
  Predictor = c("Abs_Latitude", "Bio4"),
  Response  = c("Plasticity",   "Plasticity"),
  n         = c(nrow(df_land),  nrow(df_land)),
  r         = round(c(cr_lat_plast_land$estimate,
                      cr_bio4_plast_land$estimate), 4),
  r_squared = round(c(cr_lat_plast_land$estimate^2,
                      cr_bio4_plast_land$estimate^2), 4),
  p         = c(format.pval(cr_lat_plast_land$p.value, digits = 3),
                format.pval(cr_bio4_plast_land$p.value, digits = 3)),
  slope     = round(c(coef(lm_lat_plast_land)[2],
                      coef(lm_bio4_plast_land)[2]), 6)
)
print(land_table)
write.csv(land_table, "bio4_land_only_comparison.csv", row.names = FALSE)
cat("Saved: bio4_land_only_comparison.csv\n\n")

# --- Optional: mixed model with genus random effect on land subset ---
if (requireNamespace("lmerTest", quietly = TRUE)) {
  df_land_lme <- df_land %>% filter(!is.na(Genus))
  m_bio4_land_genus <- lmerTest::lmer(Plasticity ~ Bio4 + (1 | Genus),
                                      data = df_land_lme, REML = FALSE)
  fe <- summary(m_bio4_land_genus)$coefficients["Bio4", ]
  cat("Mixed model — Plasticity ~ Bio4 + (1|Genus), land only:\n")
  cat("  n =", nrow(df_land_lme),
      "  slope =", round(fe["Estimate"], 6),
      "  p =", format.pval(fe["Pr(>|t|)"], digits = 3), "\n")
}

# ============================================================
# STEP 3C: PHYLOGENETIC SENSITIVITY — TAXONOMIC RANDOM EFFECTS
# ============================================================

if (!require("lmerTest", quietly = TRUE)) {
  install.packages("lmerTest")
  library(lmerTest)
}

cat("\n", strrep("=", 60), "\n")
cat("STEP 3C: PHYLOGENETIC SENSITIVITY (TAXONOMIC RANDOM EFFECTS)\n")
cat(strrep("=", 60), "\n\n")

if (!"Genus" %in% names(df_clean) || all(is.na(df_clean$Genus))) {
  cat("WARNING: Genus column missing or empty. Skipping.\n\n")
} else {
  
  df_lme <- df_clean %>%
    filter(!is.na(Plasticity), is.finite(Plasticity),
           !is.na(Abs_Latitude), !is.na(Genus))
  
  cat("Sample for mixed model: n =", nrow(df_lme), "\n")
  cat("Unique genera:", length(unique(df_lme$Genus)), "\n\n")
  
  m_ols <- lm(Plasticity ~ Abs_Latitude, data = df_lme)
  
  m_genus <- lmerTest::lmer(Plasticity ~ Abs_Latitude + (1 | Genus),
                            data = df_lme, REML = FALSE)
  
  df_lme_bio <- df_clean %>%
    filter(!is.na(Plasticity), is.finite(Plasticity),
           !is.na(Abs_Latitude), !is.na(Genus), !is.na(Bio4))
  
  m_bio4_genus <- lmerTest::lmer(Plasticity ~ Bio4 + (1 | Genus),
                                 data = df_lme_bio, REML = FALSE)
  
  fe_lat  <- summary(m_genus)$coefficients["Abs_Latitude", ]
  fe_bio4 <- summary(m_bio4_genus)$coefficients["Bio4", ]
  
  cat("OLS — Plasticity ~ Latitude (no phylo control):\n")
  cat(" slope =", round(coef(m_ols)[2], 5),
      "  p =", format.pval(summary(m_ols)$coefficients[2, 4], digits = 3), "\n\n")
  
  cat("Mixed model — Plasticity ~ Latitude + (1|Genus):\n")
  cat("  slope =", round(fe_lat["Estimate"], 5),
      " p =", format.pval(fe_lat["Pr(>|t|)"], digits = 3), "\n")
  cat(" (if slope changes substantially, genus explains variance beyond latitude)\n\n")
  
  cat("Mixed model — Plasticity ~ Bio4 + (1|Genus):\n")
  cat(" slope =", round(fe_bio4["Estimate"], 5),
      "  p =", format.pval(fe_bio4["Pr(>|t|)"], digits = 3), "\n\n")
  

  
  sens_table <- data.frame(
    Model     = c("OLS (no phylo control)",
                  "lmer + genus random effect",
                  "lmer + genus (Bio4 predictor)"),
    Predictor = c("Abs_Latitude", "Abs_Latitude", "Bio4"),
    Slope     = round(c(coef(m_ols)[2],
                        fe_lat["Estimate"],
                        fe_bio4["Estimate"]), 5),
    P_value   = c(
      format.pval(summary(m_ols)$coefficients[2, 4], digits = 3),
      format.pval(fe_lat["Pr(>|t|)"], digits = 3),
      format.pval(fe_bio4["Pr(>|t|)"], digits = 3)
    )
  )
  print(sens_table)
  write.csv(sens_table, "phylo_sensitivity_table.csv", row.names = FALSE)
  cat("Saved: phylo_sensitivity_table.csv\n")
}

# ============================================================
# STEP 4: DEFINE CHART THEME
# ============================================================

my_theme <- theme_minimal(base_size = 13) +
  theme(
    plot.title      = element_text(face = "bold", size = 13),
    plot.subtitle   = element_text(size = 10, color = "grey40"),
    axis.title      = element_text(size = 11),
    legend.position = "bottom",
    legend.title    = element_text(face = "bold"),
    strip.text      = element_text(face = "bold")
  )

habitat_colors <- c(
  "Freshwater"  = "#2196F3",
  "Marine"      = "#1B5E20",
  "Terrestrial" = "#E64A19"
)

# ============================================================
# STEP 5: FIGURE — ACUTE VS POST-ACCLIMATION Q10
# ============================================================

df_both <- df_clean %>%
  filter(!is.na(Q10_acute), !is.na(Q10_post)) %>%
  tidyr::pivot_longer(
    cols      = c(Q10_acute, Q10_post),
    names_to  = "Type",
    values_to = "Q10"
  ) %>%
  mutate(Type = dplyr::recode(Type,
                              "Q10_acute" = "Acute",
                              "Q10_post"  = "Post-acclimation"
  ))

fig_acute_vs_post <- ggplot(df_both,
                            aes(x = Abs_Latitude, y = Q10,
                                color = Type, fill = Type)) +
  geom_point(size = 1.6, alpha = 0.5) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.15, linewidth = 1.1) +
  scale_color_manual(
    values = c("Acute" = "#E53935", "Post-acclimation" = "#1E88E5"),
    name   = NULL
  ) +
  scale_fill_manual(
    values = c("Acute" = "#E53935", "Post-acclimation" = "#1E88E5"),
    name   = NULL
  ) +
  labs(
    title    = "Acute and Post-acclimation Thermal Sensitivity Across Latitude",
    subtitle = "Same species used for both lines",
    x        = "Absolute Latitude (°)",
    y        = expression(Q[10])
  ) +
  my_theme

print(fig_acute_vs_post)
ggsave("Fig_acute_vs_postacclimation.png",
       plot = fig_acute_vs_post, width = 9, height = 6, dpi = 300)
cat("Saved: Fig_acute_vs_postacclimation.png\n")

cat("\n", strrep("=", 60), "\n")
cat("REGRESSION: ACUTE VS POST-ACCLIMATION Q10 VS LATITUDE\n")
cat(strrep("=", 60), "\n\n")

for (type in c("Acute", "Post-acclimation")) {
  sub <- df_both %>% filter(Type == type)
  m   <- lm(Q10 ~ Abs_Latitude, data = sub)
  cr  <- cor.test(sub$Q10, sub$Abs_Latitude)
  cat(type, "(n =", nrow(sub), ")\n")
  cat("  r =", round(cr$estimate, 4),
      "  p =", format.pval(cr$p.value, digits = 3),
      "  slope =", round(coef(m)[2], 5), "\n\n")
}

# ============================================================
# STEP 6: FIGURE — PLASTICITY VS LATITUDE
# ============================================================

df_plasticity <- df_clean %>%
  filter(!is.na(Plasticity), is.finite(Plasticity))

fig_plasticity <- ggplot(df_plasticity,
                         aes(x = Abs_Latitude, y = Plasticity)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey50", linewidth = 0.7) +
  geom_point(aes(color = Habitat), size = 1.8, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE,
              color = "black", linewidth = 1, alpha = 0.15) +
  scale_color_manual(values = habitat_colors, name = "Habitat") +
  labs(
    title    = "Thermal Plasticity vs Absolute Latitude",
    subtitle = expression("Plasticity = Q"[10]^"acute" ~ "-" ~ Q[10]^"post"),
    x        = "Absolute Latitude (°)",
    y        = expression("Plasticity (" * Q[10]^"acute" ~ "-" ~ Q[10]^"post" * ")")
  ) +
  my_theme

print(fig_plasticity)
ggsave("Fig_plasticity_vs_latitude.png",
       plot = fig_plasticity, width = 9, height = 6, dpi = 300)
cat("Saved: Fig_plasticity_vs_latitude.png\n")

lm_plast <- lm(Plasticity ~ Abs_Latitude, data = df_plasticity)
cr_plast  <- cor.test(df_plasticity$Plasticity, df_plasticity$Abs_Latitude)

cat("\n", strrep("=", 60), "\n")
cat("REGRESSION: PLASTICITY VS LATITUDE\n")
cat(strrep("=", 60), "\n\n")
cat("n               =", nrow(df_plasticity), "\n")
cat("r               =", round(cr_plast$estimate, 4), "\n")
cat("p               =", format.pval(cr_plast$p.value, digits = 3), "\n")
cat("slope           =", round(coef(lm_plast)[2], 5), "\n")
cat("Mean plasticity =", round(mean(df_plasticity$Plasticity), 3), "\n")
cat("SD plasticity   =", round(sd(df_plasticity$Plasticity), 3), "\n")

# ---- Figure: Plasticity ~ Bio4 ----
df_fig_bio4 <- df_clean %>%
  filter(!is.na(Bio4), !is.na(Plasticity), is.finite(Plasticity))

fig_bio4_plasticity <- ggplot(df_fig_bio4,
                              aes(x = Bio4, y = Plasticity)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey50", linewidth = 0.7) +
  geom_point(aes(color = Habitat), size = 1.8, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE,
              color = "black", linewidth = 1, alpha = 0.15) +
  scale_color_manual(values = habitat_colors, name = "Habitat") +
  labs(
    title    = "Thermal Plasticity vs Temperature Seasonality (Bio4)",
    subtitle = "Direct measure of thermal variability vs latitude proxy",
    x        = "Temperature Seasonality — Bio4 (SD × 100)",
    y        = expression("Plasticity (" * Q[10]^"acute" ~ "-" ~ Q[10]^"post" * ")")
  ) +
  my_theme

ggsave("Fig_plasticity_vs_Bio4.png",
       plot = fig_bio4_plasticity, width = 9, height = 6, dpi = 300)
cat("Saved: Fig_plasticity_vs_Bio4.png\n")

# ---- Figure: Side-by-side Latitude vs Bio4 ----
p_lat <- ggplot(df_plast_bio,
                aes(x = Abs_Latitude, y = Plasticity)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey50", linewidth = 0.6) +
  geom_point(aes(color = Habitat), size = 1.6, alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE,
              color = "black", linewidth = 0.9, alpha = 0.15) +
  scale_color_manual(values = habitat_colors, name = "Habitat") +
  labs(title = "Latitude as predictor",
       x = "Absolute Latitude (°)",
       y = expression("Plasticity")) +
  my_theme + theme(legend.position = "none")

p_bio4 <- ggplot(df_fig_bio4,
                 aes(x = Bio4, y = Plasticity)) +
  geom_hline(yintercept = 0, linetype = "dashed",
             color = "grey50", linewidth = 0.6) +
  geom_point(aes(color = Habitat), size = 1.6, alpha = 0.6) +
  geom_smooth(method = "lm", se = TRUE,
              color = "black", linewidth = 0.9, alpha = 0.15) +
  scale_color_manual(values = habitat_colors, name = "Habitat") +
  labs(title = "Bio4 seasonality as predictor",
       x = "Temperature Seasonality (Bio4)",
       y = "") +
  my_theme

fig_predictor_compare <- gridExtra::arrangeGrob(
  p_lat, p_bio4, ncol = 2,
  top = grid::textGrob(
    "Latitude vs Direct Thermal Variability as Predictors of Plasticity",
    gp = grid::gpar(fontsize = 13, fontface = "bold")
  )
)
ggsave("Fig_predictor_comparison.png",
       plot = fig_predictor_compare, width = 12, height = 6, dpi = 300)
cat("Saved: Fig_predictor_comparison.png\n")

# ============================================================
# STEP 7: FIGURE — SAMPLING LOCATIONS MAP
# ============================================================

world_map <- map_data("world")

fig_map <- ggplot() +
  geom_polygon(data = world_map,
               aes(x = long, y = lat, group = group),
               fill = "grey88", color = "white", linewidth = 0.2) +
  geom_point(data = df_clean,
             aes(x = Longitude, y = Latitude, color = Habitat),
             size = 1.8, alpha = 0.75) +
  scale_color_manual(values = habitat_colors, name = "Habitat") +
  coord_fixed(ratio = 1.3, xlim = c(-180, 180), ylim = c(-70, 80)) +
  labs(
    title = "Geographic Distribution of Study Species",
    x     = "Longitude (°)",
    y     = "Latitude (°)"
  ) +
  my_theme

print(fig_map)
ggsave("Fig_map.png", plot = fig_map, width = 10, height = 5, dpi = 300)
cat("Saved: Fig_map.png\n")

# ============================================================
# STEP 8: FIGURE — Q10 VS LATITUDE BY HABITAT (COMBINED)
# ============================================================

fig_scatter <- ggplot(df_clean,
                      aes(x = Abs_Latitude, y = Q10_acute, color = Habitat)) +
  geom_point(size = 1.8, alpha = 0.65) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.15, linewidth = 1) +
  scale_color_manual(values = habitat_colors, name = "Habitat") +
  labs(
    title = "Acute Q10 vs Absolute Latitude by Habitat",
    x     = "Absolute Latitude (°)",
    y     = expression(Q[10])
  ) +
  my_theme

print(fig_scatter)
ggsave("Fig_scatter_by_habitat.png",
       plot = fig_scatter, width = 8, height = 6, dpi = 300)
cat("Saved: Fig_scatter_by_habitat.png\n")

# ============================================================
# STEP 9: FIGURE — Q10 VS LATITUDE FACETED BY HABITAT
# ============================================================

fig_facet <- ggplot(df_clean,
                    aes(x = Abs_Latitude, y = Q10_acute, color = Habitat)) +
  geom_point(size = 1.6, alpha = 0.65) +
  geom_smooth(method = "lm", se = TRUE,
              color = "black", linewidth = 0.9, alpha = 0.2) +
  facet_wrap(~ Habitat) +
  scale_color_manual(values = habitat_colors, guide = "none") +
  labs(
    title = "Acute Q10 vs Latitude: Habitat-Specific Patterns",
    x     = "Absolute Latitude (°)",
    y     = expression(Q[10])
  ) +
  my_theme +
  theme(strip.background = element_rect(fill = "grey92", color = NA))

print(fig_facet)
ggsave("Fig_facet_by_habitat.png",
       plot = fig_facet, width = 10, height = 5, dpi = 300)
cat("Saved: Fig_facet_by_habitat.png\n")

# ============================================================
# STEP 10: FIGURE — Q10 DISTRIBUTION BY HABITAT (BOXPLOT)
# ============================================================

fig_box <- ggplot(df_clean,
                  aes(x = Habitat, y = Q10_acute, fill = Habitat)) +
  geom_boxplot(alpha = 0.7, outlier.shape = 21,
               outlier.size = 1.5, outlier.alpha = 0.5) +
  geom_jitter(width = 0.18, alpha = 0.3, size = 1, color = "grey30") +
  scale_fill_manual(values = habitat_colors, guide = "none") +
  labs(
    title = expression(Q[10] ~ "Distribution by Habitat Type"),
    x     = "Habitat",
    y     = expression(Q[10])
  ) +
  my_theme

print(fig_box)
ggsave("Fig_boxplot_by_habitat.png",
       plot = fig_box, width = 7, height = 6, dpi = 300)
cat("Saved: Fig_boxplot_by_habitat.png\n")

# ============================================================
# STEP 11: 4-PANEL HABITAT FIGURE
# ============================================================

four_panel <- arrangeGrob(
  fig_map, fig_scatter,
  fig_facet, fig_box,
  ncol = 2,
  top  = grid::textGrob(
    "Habitat Analysis: Acute Q10",
    gp = grid::gpar(fontsize = 14, fontface = "bold")
  )
)

ggsave("Figure_Habitat_4panel.png",
       plot = four_panel, width = 14, height = 11, dpi = 300)
cat("Saved: Figure_Habitat_4panel.png\n")

# ============================================================
# STEP 12: SUMMARY STATISTICS AND REGRESSION BY HABITAT
# ============================================================

cat("\n", strrep("=", 60), "\n")
cat("SUMMARY STATISTICS BY HABITAT\n")
cat(strrep("=", 60), "\n\n")

habitat_summary <- df_clean %>%
  group_by(Habitat) %>%
  summarise(
    N          = n(),
    Mean_Q10   = round(mean(Q10_acute,   na.rm = TRUE), 3),
    SD_Q10     = round(sd(Q10_acute,     na.rm = TRUE), 3),
    Median_Q10 = round(median(Q10_acute, na.rm = TRUE), 3),
    .groups    = "drop"
  )
print(habitat_summary)

cat("\n", strrep("=", 60), "\n")
cat("REGRESSION: Q10 ~ LATITUDE BY HABITAT\n")
cat(strrep("=", 60), "\n\n")

for (h in unique(df_clean$Habitat)) {
  sub <- df_clean %>% filter(Habitat == h)
  if (nrow(sub) < 5) next
  m  <- lm(Q10_acute ~ Abs_Latitude, data = sub)
  cr <- cor.test(sub$Q10_acute, sub$Abs_Latitude)
  cat("Habitat:", h, "(n =", nrow(sub), ")\n")
  cat("  r =", round(cr$estimate, 4),
      "  p =", format.pval(cr$p.value, digits = 3),
      "  slope =", round(coef(m)[2], 5), "\n\n")
}

cat(strrep("=", 60), "\n")
cat("ANOVA: DOES Q10 DIFFER BETWEEN HABITATS?\n")
cat(strrep("=", 60), "\n\n")

anova_result <- aov(Q10_acute ~ Habitat, data = df_clean)
print(summary(anova_result))

if (summary(anova_result)[[1]][["Pr(>F)"]][1] < 0.05) {
  cat("\nTukey HSD Post-hoc:\n")
  print(TukeyHSD(anova_result))
}


# ============================================================
# STEP 13: SAVE DATASETS
# ============================================================

write.csv(df_clean,      "Q10_data_filtered.csv",   row.names = FALSE)
write.csv(df_nofilter,   "Q10_data_nofilter.csv",    row.names = FALSE)
write.csv(df_plasticity, "Q10_plasticity_data.csv",  row.names = FALSE)

# ============================================================
# 3-PANEL PROGRESSION:
#   (a) Seebacher's original (no filters)
#   (b) + ΔT >= 5 °C  (Clarke 2004)
#   (c) + biological plausibility & both-Q10 requirement
#       (this is what kills the acute vs post plot)
# ============================================================

# ---- Recompute Q10_acute on df_post so we can apply the full criteria
# (we need R1_2 and R2_1 too for the acute-vs-post requirement)
df_post_full <- data.frame(
  Species   = as.character(df$Species),
  Habitat   = as.character(df$Habitat),
  Latitude  = suppressWarnings(as.numeric(df$lat)),
  T1        = suppressWarnings(as.numeric(df$`1.0`)),
  T2        = suppressWarnings(as.numeric(df$`2.0`)),
  R1_1      = suppressWarnings(as.numeric(df$`R1,1`)),
  R1_2      = suppressWarnings(as.numeric(df$`R1,2`)),
  R2_1      = suppressWarnings(as.numeric(df$`R2,1`)),
  R2_2      = suppressWarnings(as.numeric(df$`R2,2`))
) %>%
  mutate(Habitat = dplyr::recode(Habitat,
                                 "f" = "Freshwater",
                                 "m" = "Marine",
                                 "t" = "Terrestrial")) %>%
  filter(!is.na(Latitude), !is.na(T1), !is.na(T2),
         Habitat %in% c("Freshwater","Marine","Terrestrial")) %>%
  mutate(
    Abs_Latitude = abs(Latitude),
    dT           = T2 - T1,
    Q10_post     = ifelse(R1_1 > 0 & R2_2 > 0 & dT > 0,
                          (R2_2 / R1_1)^(10 / dT), NA_real_),
    Q10_cold     = ifelse(R1_1 > 0 & R1_2 > 0 & dT > 0,
                          (R1_2 / R1_1)^(10 / dT), NA_real_),
    Q10_warm     = ifelse(R2_1 > 0 & R2_2 > 0 & dT > 0,
                          (R2_2 / R2_1)^(10 / dT), NA_real_),
    Q10_acute    = rowMeans(cbind(Q10_cold, Q10_warm), na.rm = TRUE)
  )

# ---- (c) Full exclusion criteria ---------------------------
df_post_strict <- df_post_full %>%
  filter(
    dT >= 5,
    is.finite(Q10_post),  Q10_post  > 0.5, Q10_post  < 10,
    is.finite(Q10_acute), Q10_acute > 0.5, Q10_acute < 10
  )

fit_strict <- lm(Q10_post ~ Abs_Latitude, data = df_post_strict)

cat("FULL EXCLUSION (dT>=5, both Q10s finite & in (0.5,10)):\n")
print(summary(fit_strict)$coefficients)
cat("  r =", round(cor(df_post_strict$Abs_Latitude,
                       df_post_strict$Q10_post), 4),
    "  n =", nrow(df_post_strict), "\n\n")

# ---- Build the third panel (uses your panel_base) ----------
p_strict <- panel_base(
  df_post_strict,
  title       = "Reanalysis: full exclusion criteria",
  slope_label = sprintf("n = %d   slope = %.4f   p = %.3f",
                        nrow(df_post_strict),
                        coef(fit_strict)[2],
                        summary(fit_strict)$coefficients[2, 4])
)

# ---- 3-panel figure ----------------------------------------
fig_three <- p_seebacher + p_filtered + p_strict +
  plot_annotation(
    tag_levels = "a",
    title    = "Effect of stepwise exclusion criteria on the latitude–Q10 relationship",
    subtitle = "Same data, increasingly conservative filters"
  ) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

print(fig_three)

ggsave("Fig_Seebacher_3panel_progression.png",
       plot = fig_three, width = 15, height = 5.2, dpi = 300)
cat("Saved: Fig_Seebacher_3panel_progression.png\n")

sample_sizes <- tibble::tibble(
  Stage          = c("Original (Seebacher)",
                     "ΔT ≥ 5 °C",
                     "Full exclusion criteria"),
  n    = c(nrow(df_post),
           nrow(df_post_filt),
           nrow(df_post_strict)),
  Mean_Q10_post  = round(c(mean(df_post$Q10_post),
                           mean(df_post_filt$Q10_post),
                           mean(df_post_strict$Q10_post)), 3),
  Slope          = round(c(coef(fit_seebacher)[2],
                           coef(fit_filtered)[2],
                           coef(fit_strict)[2]), 5),
  p_value        = signif(c(summary(fit_seebacher)$coefficients[2, 4],
                            summary(fit_filtered)$coefficients[2, 4],
                            summary(fit_strict)$coefficients[2, 4]), 3)
)
print(sample_sizes)
write.csv(sample_sizes, "exclusion_progression.csv", row.names = FALSE)