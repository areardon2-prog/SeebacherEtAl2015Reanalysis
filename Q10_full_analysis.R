


required_pkgs <- c(
  "readxl", "ggplot2", "dplyr", "tidyr",
  "maps", "gridExtra", "patchwork"   # patchwork added for later multi-panel figures
)

for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("Installing ", pkg, " ...")
    tryCatch(
      install.packages(pkg, repos = "https://cloud.r-project.org"),
      error = function(e) stop("Failed to install '", pkg, "': ", e$message)
    )
  }
  library(pkg, character.only = TRUE)
}


df <- read_excel("Seebacher et al supplemental data.xlsx", sheet = 1, skip = 5)

cat("Raw data loaded:", nrow(df), "rows\n")

# Extract all columns needed for analysis
df_raw <- data.frame(
  Species   = as.character(df$Species),
  Genus     = as.character(df$Genus),
  Habitat   = as.character(df$Habitat),
  Latitude  = as.numeric(df$lat),
  Longitude = as.numeric(df$long),
  T1        = as.numeric(df$`1.0`),   # Cold acclimation temperature
  T2        = as.numeric(df$`2.0`),   # Warm acclimation temperature
  R1_1      = as.numeric(df$`R1,1`),  # Cold-acclimated, measured at T1
  R1_2      = as.numeric(df$`R1,2`),  # Cold-acclimated, measured at T2
  R2_1      = as.numeric(df$`R2,1`),  # Warm-acclimated, measured at T1
  R2_2      = as.numeric(df$`R2,2`)   # Warm-acclimated, measured at T2
)

# Recode habitat abbreviations to full names
df_raw$Habitat <- dplyr::recode(df_raw$Habitat,
  "f" = "Freshwater",
  "m" = "Marine",
  "t" = "Terrestrial"
)

# Remove rows missing essential values or with non-positive rates
df_base <- df_raw %>%
  filter(
    !is.na(Latitude), !is.na(Longitude),
    !is.na(T1), !is.na(T2),
    !is.na(R1_1), !is.na(R1_2),
    R1_1 > 0, R1_2 > 0
  )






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



cat("\n", strrep("=", 60), "\n")
cat("STEP 3: OUTLIER COMPARISON\n")
cat(strrep("=", 60), "\n\n")

# --- VERSION A: No exclusion criteria ---
df_nofilter <- df_base %>%
  filter(!is.na(Q10_acute), is.finite(Q10_acute))

cor_nofilter <- cor.test(df_nofilter$Q10_acute, df_nofilter$Abs_Latitude)
lm_nofilter  <- lm(Q10_acute ~ Abs_Latitude, data = df_nofilter)

cat("VERSION A: No exclusion criteria\n")
cat("  n               =", nrow(df_nofilter), "\n")
cat("  Mean Q10        =", round(mean(df_nofilter$Q10_acute, na.rm = TRUE), 3), "\n")
cat("  SD Q10          =", round(sd(df_nofilter$Q10_acute,   na.rm = TRUE), 3), "\n")
cat("  Max Q10         =", round(max(df_nofilter$Q10_acute,  na.rm = TRUE), 3), "\n")
cat("  r               =", round(cor_nofilter$estimate, 4), "\n")
cat("  p               =", format.pval(cor_nofilter$p.value, digits = 3), "\n")
cat("  slope           =", round(coef(lm_nofilter)[2], 5), "\n")
cat("  95% CI for r    =",
    round(cor_nofilter$conf.int[1], 3), "to",
    round(cor_nofilter$conf.int[2], 3), "\n\n")

# --- VERSION B: Seebacher exclusion criteria ---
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
cat("  n          =", nrow(df_filtered), "\n")
cat("  Rows excluded   =", nrow(df_nofilter) - nrow(df_filtered), "\n")
cat("  Mean Q10        =", round(mean(df_filtered$Q10_acute, na.rm = TRUE), 3), "\n")
cat("  SD Q10      =", round(sd(df_filtered$Q10_acute,   na.rm = TRUE), 3), "\n")
cat("  Max Q10    =", round(max(df_filtered$Q10_acute,  na.rm = TRUE), 3), "\n")
cat("  r     =", round(cor_filtered$estimate, 4), "\n")
cat("  p       =", format.pval(cor_filtered$p.value, digits = 3), "\n")
cat("  slope           =", round(coef(lm_filtered)[2], 5), "\n")
cat("  95% CI for r    =",
    round(cor_filtered$conf.int[1], 3), "to",
    round(cor_filtered$conf.int[2], 3), "\n\n")

# Print side byside comparison table
cat(strrep("-", 60), "\n")
cat("COMPARISON SUMMARY\n")
cat(strrep("-", 60), "\n")
comparison_table <- data.frame(
  Dataset  = c("No filter", "Filtered"),
  N        = c(nrow(df_nofilter), nrow(df_filtered)),
  Mean_Q10 = round(c(mean(df_nofilter$Q10_acute, na.rm = TRUE),
                     mean(df_filtered$Q10_acute, na.rm = TRUE)), 3),
  SD_Q10   = round(c(sd(df_nofilter$Q10_acute, na.rm = TRUE),
                     sd(df_filtered$Q10_acute, na.rm = TRUE)), 3),
  r        = round(c(cor_nofilter$estimate, cor_filtered$estimate), 4),
  p        = c(format.pval(cor_nofilter$p.value, digits = 3),
               format.pval(cor_filtered$p.value, digits = 3)),
  slope    = round(c(coef(lm_nofilter)[2], coef(lm_filtered)[2]), 5)
)
print(comparison_table)
write.csv(comparison_table, "outlier_comparison.csv", row.names = FALSE)
cat("Saved: outlier_comparison.csv\n")

# Use filtered dataset for all figures from here on
df_clean <- df_filtered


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

# Need species that have both acute and post-acclimation Q10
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

# Regression stats for both lines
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



fig_facet <- ggplot(df_clean,
                    aes(x = Abs_Latitude, y = Q10_acute, color = Habitat)) +
  geom_point(size = 1.6, alpha = 0.65) +
  geom_smooth(method = "lm", se = TRUE,
              color = "black", linewidth = 0.9, alpha = 0.2) +
  facet_wrap(~ Habitat, scales = "free_y") +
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



fig_box <- ggplot(df_clean,
                  aes(x = Habitat, y = Q10_acute, fill = Habitat)) +
  geom_boxplot(alpha = 0.7, outlier.shape = 21,
               outlier.size = 1.5, outlier.alpha = 0.5) +
  geom_jitter(width = 0.18, alpha = 0.3, size = 1, color = "grey30") +
  scale_fill_manual(values = habitat_colors, guide = "none") +
  labs(
    title = expression(
    "Acute" ~ Q[10] ~ " Distribution by Habitat Type"),
    x     = "Habitat",
    y     = expression(Q[10])
  ) +
  my_theme

print(fig_box)
ggsave("Fig_boxplot_by_habitat.png",
       plot = fig_box, width = 7, height = 6, dpi = 300)
cat("Saved: Fig_boxplot_by_habitat.png\n")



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


write.csv(df_clean,      "Q10_data_filtered.csv",   row.names = FALSE)
write.csv(df_nofilter,   "Q10_data_nofilter.csv",    row.names = FALSE)
write.csv(df_plasticity, "Q10_plasticity_data.csv",  row.names = FALSE)

#SEEBACHER RECREATED FIGURE

library(readxl)
library(ggplot2)
library(dplyr)
library(patchwork)   # for side-by-side panels

# ---- 1. Load and minimally clean ---------------------------
df <- read_excel("Seebacher et al supplemental data (1).xlsx",
                 sheet = 1, skip = 5)

df_post <- data.frame(
  Species   = as.character(df$Species),
  Habitat = as.character(df$Habitat),
  Latitude = suppressWarnings(as.numeric(df$lat)),
  Longitude = suppressWarnings(as.numeric(df$long)),
  T1      = suppressWarnings(as.numeric(df$`1.0`)),
  T2    = suppressWarnings(as.numeric(df$`2.0`)),
  R1_1      = suppressWarnings(as.numeric(df$`R1,1`)),
  R2_2 = suppressWarnings(as.numeric(df$`R2,2`))
) %>%
  mutate(Habitat = dplyr::recode(Habitat,
         "f" = "Freshwater",
                    "m" = "Marine",
         "t" = "Terrestrial")) %>%
  filter(!is.na(Latitude), !is.na(T1), !is.na(T2),
         !is.na(R1_1), !is.na(R2_2),
         R1_1 > 0, R2_2 > 0,
         (T2 - T1) > 0,
         Habitat %in% c("Freshwater","Marine","Terrestrial")) %>%
  mutate(
    Abs_Latitude = abs(Latitude),
    dT           = T2 - T1,
    Q10_post     = (R2_2 / R1_1)^(10 / dT)
  )

cat("Def 1 dataset (Seebacher's operational definition):\n")
cat("  n =", nrow(df_post), "\n")
cat("  mean Q10 =", round(mean(df_post$Q10_post), 3), "\n\n")

# ---- 2. Seebacher's figure: NO dT filter -------------------
fit_seebacher <- lm(Q10_post ~ Abs_Latitude, data = df_post)
cat("SEEBACHER REPLICATION (no dT filter):\n")
print(summary(fit_seebacher)$coefficients)
cat("  r =", round(cor(df_post$Abs_Latitude, df_post$Q10_post), 4),
    "  n =", nrow(df_post), "\n\n")

# ---- 3. Your reanalysis: with dT >= 5 filter ---------------
df_post_filt <- df_post %>% filter(dT >= 5)
fit_filtered <- lm(Q10_post ~ Abs_Latitude, data = df_post_filt)
cat("YOUR REANALYSIS (dT >= 5 filter applied):\n")
print(summary(fit_filtered)$coefficients)
cat("  r =", round(cor(df_post_filt$Abs_Latitude, df_post_filt$Q10_post), 4),
    "  n =", nrow(df_post_filt), "\n\n")

# ---- 4. Seebacher-style figure (matches published colors) --
seebacher_cols <- c(
  "Freshwater"  = "#2E8B57",
  "Marine"      = "#1F4FD6",
  "Terrestrial" = "#D22B2B"
)

panel_base <- function(dat, title, slope_label) {
  ggplot(dat, aes(x = Abs_Latitude, y = Q10_post)) +
    geom_point(aes(color = Habitat), shape = 1, size = 2,
               stroke = 0.7, alpha = 0.9) +
    geom_smooth(aes(group = 1), method = "lm", formula = y ~ x,
                se = FALSE, color = "black", linewidth = 0.8) +
    scale_color_manual(values = seebacher_cols, name = NULL) +
    scale_x_continuous(limits = c(0, 80),
         breaks = seq(0, 80, by = 20), expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 8),
           breaks = seq(0, 8, by = 2), expand = c(0, 0)) +
    labs(x = "Latitude (absolute)",
         y = expression("Post-acclimation " * italic(Q)[10]),
         title = title, subtitle = slope_label) +
    theme_classic(base_size = 11) +
    theme(legend.position = "bottom",
     plot.title      = element_text(face = "bold", size = 11),
          plot.subtitle   = element_text(size = 9, color = "grey30"),
    axis.line       = element_line(color = "black"),
    panel.grid      = element_blank())
}

p_seebacher <- panel_base(
  df_post,
  title = "Seebacher et al. (2015) replication",
  slope_label = sprintf("n = %d   slope = %.4f   p = %.3f",
                        nrow(df_post),
                        coef(fit_seebacher)[2],
                        summary(fit_seebacher)$coefficients[2,4])
)

p_filtered <- panel_base(
  df_post_filt,
  title = "Reanalysis: ΔT ≥ 5 °C (Clarke 2004)",
  slope_label = sprintf("n = %d   slope = %.4f   p = %.3f",
                        nrow(df_post_filt),
                        coef(fit_filtered)[2],
                        summary(fit_filtered)$coefficients[2,4])
)

fig_compare <- p_seebacher + p_filtered +
  plot_annotation(tag_levels = "a") +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

print(fig_compare)

ggsave("Fig_Seebacher_replication_vs_reanalysis.png",
       plot = fig_compare, width = 11, height = 5.2, dpi = 300)
cat("Saved: Fig_Seebacher_replication_vs_reanalysis.png\n")


ggsave("Fig1c_Seebacher_exact_replication.png",
       plot = p_seebacher, width = 6, height = 5, dpi = 300)
cat("Saved: Fig1c_Seebacher_exact_replication.png\n")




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