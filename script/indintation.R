# ============================================================
# INDENTATION / HARDNESS ANALYSIS
# Antipathes grandis and Stichopathes sp.
# ============================================================

# Install packages once if needed:
# install.packages(c(
#   "tidyverse",
#   "readr",
#   "car",
#   "rstatix",
#   "ggpubr"
# ))

library(tidyverse)
library(readr)
library(car)
library(rstatix)
library(ggpubr)

# ============================================================
# 1. Input and output paths
# ============================================================

input_file <- paste0(
  "/Users/talimass/Documents/Documents - MacBook Pro/",
  "GitHub/Black-coral/data/Indintation.csv"
)

out_dir <- paste0(
  "/Users/talimass/Documents/Documents - MacBook Pro/",
  "GitHub/Black-coral/output/Indentation"
)

if (!dir.exists(out_dir)) {
  dir.create(
    out_dir,
    recursive = TRUE
  )
}

cat(
  "Input file:\n",
  input_file,
  "\n\nOutput folder:\n",
  out_dir,
  "\n\n"
)

# ============================================================
# 2. Import and clean data
# ============================================================

dat <- read_csv(
  input_file,
  show_col_types = FALSE
) %>%
  rename(
    Coral = `Coral name`,
    Section = `section number`,
    Location = location,
    Hardness = `Hardness HV 0.1`
  ) %>%
  mutate(
    Coral = as.character(Coral) %>%
      str_replace_all("\u00A0", " ") %>%
      str_squish(),
    
    Coral = case_when(
      Coral == "Anti"  ~ "Antipathes grandis",
      Coral == "Stico" ~ "Stichopathes sp",
      TRUE             ~ Coral
    ),
    
    Location = as.character(Location) %>%
      str_replace_all("\u00A0", " ") %>%
      str_to_lower() %>%
      str_squish(),
    
    # Rename locations to match the XRF dataset
    Location = case_when(
      Location %in% c("middle", "inner") ~ "Inner",
      Location %in% c("spin", "spine")   ~ "Spine",
      Location %in% c("top", "outer")    ~ "Outer",
      TRUE                               ~ Location
    ),
    
    Hardness = as.numeric(Hardness),
    
    Coral = factor(
      Coral,
      levels = c(
        "Antipathes grandis",
        "Stichopathes sp"
      )
    ),
    
    Location = factor(
      Location,
      levels = c(
        "Inner",
        "Spine",
        "Outer"
      )
    )
  ) %>%
  filter(
    !is.na(Coral),
    !is.na(Location),
    !is.na(Hardness)
  )

if (nrow(dat) == 0) {
  stop(
    "No observations remain after cleaning. ",
    "Check the coral and location names in the input file."
  )
}

cat("Number of observations:", nrow(dat), "\n\n")

print(
  table(
    dat$Coral,
    dat$Location,
    useNA = "ifany"
  )
)

write_csv(
  dat,
  file.path(
    out_dir,
    "Indentation_cleaned.csv"
  )
)

# ============================================================
# 3. Assumption checks
# ============================================================

shapiro_by_coral <- dat %>%
  group_by(Coral) %>%
  shapiro_test(Hardness)

cat("\nShapiro-Wilk tests by species:\n")
print(shapiro_by_coral)

write_csv(
  shapiro_by_coral,
  file.path(
    out_dir,
    "Shapiro_by_Coral.csv"
  )
)

shapiro_by_location <- dat %>%
  group_by(
    Coral,
    Location
  ) %>%
  filter(n() >= 3) %>%
  shapiro_test(Hardness)

cat("\nShapiro-Wilk tests by species and location:\n")
print(shapiro_by_location)

write_csv(
  shapiro_by_location,
  file.path(
    out_dir,
    "Shapiro_by_Coral_and_Location.csv"
  )
)

levene_between_coral <- car::leveneTest(
  Hardness ~ Coral,
  data = dat
)

cat("\nLevene test between species:\n")
print(levene_between_coral)

write.csv(
  as.data.frame(levene_between_coral),
  file.path(
    out_dir,
    "Levene_between_Corals.csv"
  ),
  row.names = FALSE
)

levene_species_location <- car::leveneTest(
  Hardness ~ interaction(Coral, Location),
  data = dat
)

cat("\nLevene test across species and locations:\n")
print(levene_species_location)

write.csv(
  as.data.frame(levene_species_location),
  file.path(
    out_dir,
    "Levene_Coral_by_Location.csv"
  ),
  row.names = FALSE
)

# ============================================================
# 4. Overall comparison between species
# ============================================================

kw_between <- dat %>%
  kruskal_test(
    Hardness ~ Coral
  )

kw_between_eff <- dat %>%
  kruskal_effsize(
    Hardness ~ Coral
  )

dunn_between <- dat %>%
  dunn_test(
    Hardness ~ Coral,
    p.adjust.method = "holm"
  )

cat("\nKruskal-Wallis comparison between species:\n")
print(kw_between)

cat("\nKruskal-Wallis effect size:\n")
print(kw_between_eff)

cat("\nDunn comparison between species:\n")
print(dunn_between)

write_csv(
  kw_between,
  file.path(
    out_dir,
    "KruskalWallis_between_corals.csv"
  )
)

write_csv(
  kw_between_eff,
  file.path(
    out_dir,
    "KruskalWallis_effectsize_between_corals.csv"
  )
)

write_csv(
  dunn_between,
  file.path(
    out_dir,
    "Dunn_posthoc_between_corals.csv"
  )
)

# ============================================================
# 5. Comparisons among locations within each species
# ============================================================

valid_dat <- dat %>%
  group_by(Coral) %>%
  filter(
    n_distinct(Location) >= 2
  ) %>%
  ungroup()

kw_within <- valid_dat %>%
  group_by(Coral) %>%
  kruskal_test(
    Hardness ~ Location
  ) %>%
  ungroup()

eff_within <- valid_dat %>%
  group_by(Coral) %>%
  kruskal_effsize(
    Hardness ~ Location
  ) %>%
  ungroup()

dunn_within <- valid_dat %>%
  group_by(Coral) %>%
  dunn_test(
    Hardness ~ Location,
    p.adjust.method = "holm"
  ) %>%
  ungroup()

cat("\nKruskal-Wallis tests among locations within species:\n")
print(kw_within)

cat("\nLocation effect sizes within species:\n")
print(eff_within)

cat("\nDunn location comparisons within species:\n")
print(dunn_within)

write_csv(
  kw_within,
  file.path(
    out_dir,
    "KW_within_coral_by_location.csv"
  )
)

write_csv(
  eff_within,
  file.path(
    out_dir,
    "EffectSize_within_coral_by_location.csv"
  )
)

write_csv(
  dunn_within,
  file.path(
    out_dir,
    "Dunn_within_coral_by_location.csv"
  )
)

# Save a separate Dunn table for each species
safe_name <- function(x) {
  
  x <- as.character(x)
  
  x <- gsub(
    "[^A-Za-z0-9]+",
    "_",
    x
  )
  
  gsub(
    "_+$",
    "",
    x
  )
}

dunn_within %>%
  group_split(Coral) %>%
  walk(function(dfc) {
    
    coral_name <- unique(dfc$Coral)
    file_name <- safe_name(coral_name)
    
    write_csv(
      dfc,
      file.path(
        out_dir,
        paste0(
          "Dunn_",
          file_name,
          "_by_location.csv"
        )
      )
    )
  })

# ============================================================
# 6. Prepare statistical annotations
# ============================================================

significance_symbol <- function(p) {
  
  case_when(
    is.na(p)  ~ "",
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ ""
  )
}

# ------------------------------------------------------------
# A. Species comparison annotation
# ------------------------------------------------------------

hardness_range <- diff(
  range(
    dat$Hardness,
    na.rm = TRUE
  )
)

if (!is.finite(hardness_range) || hardness_range == 0) {
  hardness_range <- 1
}

dunn_between_sig <- dunn_between %>%
  mutate(
    significance = significance_symbol(p.adj),
    y.position = max(
      dat$Hardness,
      na.rm = TRUE
    ) + 0.10 * hardness_range
  ) %>%
  filter(
    significance != ""
  )

# ------------------------------------------------------------
# B. Location comparison annotations
# ------------------------------------------------------------

location_panel_positions <- dat %>%
  group_by(Coral) %>%
  summarise(
    panel_max = max(
      Hardness,
      na.rm = TRUE
    ),
    panel_min = min(
      Hardness,
      na.rm = TRUE
    ),
    panel_range = panel_max - panel_min,
    .groups = "drop"
  ) %>%
  mutate(
    panel_range = pmax(
      panel_range,
      1
    )
  )

dunn_within_sig <- dunn_within %>%
  mutate(
    significance = significance_symbol(p.adj)
  ) %>%
  filter(
    significance != ""
  ) %>%
  group_by(Coral) %>%
  arrange(
    p.adj,
    .by_group = TRUE
  ) %>%
  mutate(
    comparison_number = row_number()
  ) %>%
  ungroup() %>%
  left_join(
    location_panel_positions,
    by = "Coral"
  ) %>%
  mutate(
    y.position = panel_max +
      panel_range *
      (
        0.12 +
          0.16 * (comparison_number - 1)
      )
  )

cat("\nSignificant comparison between species:\n")
print(dunn_between_sig)

cat("\nSignificant location comparisons within species:\n")
print(dunn_within_sig)

# ============================================================
# 7. Descriptive statistics
# ============================================================

summary_between <- dat %>%
  group_by(Coral) %>%
  summarise(
    n = n(),
    mean = mean(
      Hardness,
      na.rm = TRUE
    ),
    sd = sd(
      Hardness,
      na.rm = TRUE
    ),
    median = median(
      Hardness,
      na.rm = TRUE
    ),
    q25 = quantile(
      Hardness,
      0.25,
      na.rm = TRUE
    ),
    q75 = quantile(
      Hardness,
      0.75,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

summary_within <- dat %>%
  group_by(
    Coral,
    Location
  ) %>%
  summarise(
    n = n(),
    mean = mean(
      Hardness,
      na.rm = TRUE
    ),
    sd = sd(
      Hardness,
      na.rm = TRUE
    ),
    median = median(
      Hardness,
      na.rm = TRUE
    ),
    q25 = quantile(
      Hardness,
      0.25,
      na.rm = TRUE
    ),
    q75 = quantile(
      Hardness,
      0.75,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

cat("\nSummary by species:\n")
print(summary_between)

cat("\nSummary by species and skeletal location:\n")
print(summary_within)

write_csv(
  summary_between,
  file.path(
    out_dir,
    "Summary_by_Coral.csv"
  )
)

write_csv(
  summary_within,
  file.path(
    out_dir,
    "Summary_by_Coral_and_Location.csv"
  )
)

# ============================================================
# 8. Plot A: Overall hardness comparison between species
# ============================================================

p1 <- ggplot(
  dat,
  aes(
    x = Coral,
    y = Hardness,
    fill = Coral
  )
) +
  geom_boxplot(
    alpha = 0.65,
    outlier.shape = NA,
    width = 0.45
  ) +
  stat_boxplot(
    geom = "errorbar",
    width = 0.35
  ) +
  geom_jitter(
    colour = "black",
    width = 0.08,
    height = 0,
    size = 1.8,
    alpha = 0.65
  ) +
  ggpubr::stat_pvalue_manual(
    dunn_between_sig,
    label = "significance",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.015,
    bracket.size = 0.5,
    size = 6,
    hide.ns = TRUE,
    inherit.aes = FALSE
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0.05, 0.20)
    )
  ) +
  labs(
    x = NULL,
    y = "Hardness HV 0.1"
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "none",
    
    axis.text.x = element_text(
      face = "italic",
      size = 14
    ),
    
    axis.text.y = element_text(
      size = 14
    ),
    
    axis.title.y = element_text(
      size = 14
    )
  )

print(p1)

ggsave(
  filename = file.path(
    out_dir,
    "Hardness_by_Coral_with_statistics.png"
  ),
  plot = p1,
  width = 8,
  height = 5.5,
  dpi = 300
)

ggsave(
  filename = file.path(
    out_dir,
    "Hardness_by_Coral_with_statistics.pdf"
  ),
  plot = p1,
  width = 8,
  height = 5.5
)

# ============================================================
# 9. Plot B: Hardness by location within each species
# ============================================================

p2 <- ggplot(
  dat,
  aes(
    x = Location,
    y = Hardness,
    fill = Location
  )
) +
  geom_boxplot(
    alpha = 0.65,
    outlier.shape = NA,
    width = 0.65
  ) +
  stat_boxplot(
    geom = "errorbar",
    width = 0.45
  ) +
  geom_jitter(
    colour = "black",
    width = 0.08,
    height = 0,
    size = 1.8,
    alpha = 0.65
  ) +
  ggpubr::stat_pvalue_manual(
    dunn_within_sig,
    label = "significance",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.015,
    bracket.size = 0.5,
    size = 5.5,
    hide.ns = TRUE,
    inherit.aes = FALSE
  ) +
  facet_wrap(
    ~ Coral,
    ncol = 2,
    strip.position = "bottom",
    scales = "free_y"
  ) +
  scale_fill_manual(
    values = c(
      "Inner" = "#ff7f0e",
      "Spine" = "#2ca02c",
      "Outer" = "#1f77b4"
    ),
    breaks = c(
      "Inner",
      "Spine",
      "Outer"
    )
  ) +
  scale_x_discrete(
    labels = c(
      "Inner" = "Inner",
      "Spine" = "Spine",
      "Outer" = "Outer"
    )
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0.05, 0.30)
    )
  ) +
  labs(
    x = NULL,
    y = "Hardness HV 0.1",
    fill = "Skeletal location"
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    strip.background = element_blank(),
    
    strip.placement = "outside",
    
    strip.text = element_text(
      face = "italic",
      size = 14
    ),
    
    axis.text.x = element_text(
      size = 12,
      angle = 30,
      hjust = 1
    ),
    
    axis.text.y = element_text(
      size = 14
    ),
    
    axis.title.y = element_text(
      size = 14
    ),
    
    legend.title = element_text(
      size = 12
    ),
    
    legend.text = element_text(
      size = 11
    )
  )

print(p2)

ggsave(
  filename = file.path(
    out_dir,
    "Hardness_by_Location_within_Coral_with_statistics.png"
  ),
  plot = p2,
  width = 10,
  height = 6.5,
  dpi = 300
)

ggsave(
  filename = file.path(
    out_dir,
    "Hardness_by_Location_within_Coral_with_statistics.pdf"
  ),
  plot = p2,
  width = 10,
  height = 6.5
)

# ============================================================
# 10. Completion message
# ============================================================

cat(
  "\n========================================\n",
  "Indentation analysis completed.\n",
  "All figures and statistical tables were saved to:\n",
  out_dir,
  "\n========================================\n"
)