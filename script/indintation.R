# ---- Setup ----
library(tidyverse)
library(readr)

dat <- read_csv("/Users/talimass/Documents/Documents - MacBook Pro/GitHub/Black-coral/data/Indintation.csv") %>%
  rename(
    Coral = `Coral name`,
    Section = `section number`,
    Location = location,
    Hardness = `Hardness HV 0.1`
  ) %>%
  mutate(
    Coral = as.factor(Coral),
    Location = as.factor(Location)
  ) %>%
  filter(!is.na(Hardness), !is.na(Location))   # remove NA values


# ---- Choose your output folder ----
out_dir <- "/Users/talimass/Documents/Documents - MacBook Pro/GitHub/Black-coral/output"
if(!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# ---- Boxplot A: Hardness by Coral (overall, colored by Coral) ----
p1 <- ggplot(dat, aes(x = Coral, y = Hardness, fill = Coral)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA, width = 0.4) +        # narrower boxes
  geom_jitter(color = "black", width = 0.1, size = 1, alpha = 0.6) +  # black jitter points
  stat_boxplot(geom = "errorbar", width = 0.4) +                      # match error bar width
  labs(
    #title = "Hardness (HV 0.1) by Coral",
    #x = "Coral name",
    y = "Hardness HV 0.1"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(face = "italic", size = 14),  # change 14 to preferred size
    axis.text.y = element_text(size = 14)
  )

# 👉 View in R
print(p1)

# Save plot
ggsave(filename = file.path(out_dir, "Hardness_by_Coral.png"),
       plot = p1, width = 8, height = 5, dpi = 300)

# ---- Plot B: Hardness by Location within each Coral ----
p2 <- ggplot(dat, aes(x = Location, y = Hardness, fill = Location)) +
  geom_boxplot(alpha = 0.6, outlier.shape = NA) +
  geom_jitter(color = "black", width = 0.1, size = 1, alpha = 0.6) +
  stat_boxplot(geom = "errorbar", width = 0.75) +
  facet_wrap(~ Coral, ncol = 2, strip.position = "bottom") +  # coral names at bottom
  labs(
    #title = "Hardness (HV 0.1) by Location within Each Coral",
    x = NULL,   # remove axis title
    y = "Hardness HV 0.1"
  ) +
  scale_fill_manual(
    values = c(
      "top"    = "#1f77b4",  # blue
      "middle" = "#ff7f0e",  # orange
      "spin"   = "#2ca02c"   # green
    )
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.placement  = "outside",
    strip.text       = element_text(face = "italic", size = 14),  # larger facet labels
    axis.text.y      = element_text(size = 14),                   # larger y-axis text
    axis.text.x      = element_blank(),
    axis.ticks.x     = element_blank()
  )



print(p2)

ggsave(filename = file.path(out_dir, "Hardness_by_Location_within_Coral.png"),
       plot = p2, width = 10, height = 6, dpi = 300)
-----------------------------------
  # ---- Setup ----
# install.packages(c("tidyverse","readr","car","rstatix"))  # if needed
library(tidyverse)
library(readr)
library(car)       # Levene's test
library(rstatix)   # tidy tests (shapiro_test, anova_test, kruskal_test, dunn_test, etc.)

dat <- read_csv("/Users/talimass/Documents/Documents - MacBook Pro/GitHub/Black coral/data/Indintation.csv") %>%
  rename(
    Coral = `Coral name`,
    Section = `section number`,
    Location = location,
    Hardness = `Hardness HV 0.1`
  ) %>%
  mutate(
    Coral = as.factor(Coral),
    Location = as.factor(Location)
  ) %>%
  filter(!is.na(Hardness))   # remove NA values

# =========================
# A) BETWEEN CORAL NAMES
# =========================

# --- Assumption checks (parametric path) ---
# Normality within each Coral
shapiro_by_coral <- dat %>% group_by(Coral) %>% shapiro_test(Hardness)
print(shapiro_by_coral)

# Homogeneity of variance
levene_between_coral <- car::leveneTest(Hardness ~ Coral, data = dat)
print(levene_between_coral)

# --- Parametric: One-way ANOVA + Tukey (use if Shapiro p>0.05 for all groups AND Levene p>0.05) ---
#fit_coral <- aov(Hardness ~ Coral, data = dat)
#summary(fit_coral)

# Effect size
#eta_between <- rstatix::eta_squared(fit_coral, partial = FALSE)
#print(eta_between)

# Post-hoc (Tukey)
#tukey_between <- TukeyHSD(fit_coral)
#print(tukey_between)

# --- Nonparametric: Kruskal–Wallis + Dunn (use if assumptions fail) ---
# Kruskal–Wallis test (overall test)
kw_between <- kruskal_test(dat, Hardness ~ Coral)
print(kw_between)

# Effect size (eta-squared for Kruskal-Wallis)
kw_between_eff <- kruskal_effsize(dat, Hardness ~ Coral)
print(kw_between_eff)

# Dunn post-hoc comparisons with Holm correction
dunn_between <- dunn_test(dat, Hardness ~ Coral, p.adjust.method = "holm")
print(dunn_between)

# ---- Save results to CSV ----
write_csv(kw_between,      file.path(out_dir, "KruskalWallis_between_corals.csv"))
write_csv(kw_between_eff,  file.path(out_dir, "KruskalWallis_effectsize_between_corals.csv"))
write_csv(dunn_between,    file.path(out_dir, "Dunn_posthoc_between_corals.csv"))

# =========================
# B)  Within-coral tests: Hardness ~ Location, save to files ====
# Uses: Kruskal–Wallis (overall per coral) + Dunn post-hoc (Holm)
# If 'dat' already exists in your session, this will reuse it.
# =========================


# Clean: drop NA Hardness
dat <- dat %>% filter(!is.na(Hardness))



# Keep only corals with at least 2 distinct locations
valid_dat <- dat %>%
  group_by(Coral) %>%
  filter(n_distinct(Location) >= 2) %>%
  ungroup()

# --- Kruskal–Wallis per coral
kw_within <- valid_dat %>%
  group_by(Coral) %>%
  kruskal_test(Hardness ~ Location) %>%
  ungroup()

print("===== Kruskal–Wallis results per Coral =====")
print(kw_within)

write_csv(kw_within, file.path(out_dir, "KW_within_coral_by_location.csv"))

# --- Effect size per coral
eff_within <- valid_dat %>%
  group_by(Coral) %>%
  kruskal_effsize(Hardness ~ Location) %>%
  ungroup()

print("===== Effect sizes (eta²[H]) per Coral =====")
print(eff_within)



# --- Dunn post-hoc per coral
dunn_within <- valid_dat %>%
  group_by(Coral) %>%
  dunn_test(Hardness ~ Location, p.adjust.method = "holm") %>%
  ungroup()

print("===== Dunn post-hoc (Holm adjusted) per Coral =====")
print(dunn_within)

# Save combined tables
write_csv(kw_within,  file.path(out_dir, "KW_within_coral_by_location.csv"))
write_csv(eff_within, file.path(out_dir, "EffectSize_within_coral_by_location.csv"))
write_csv(dunn_within, file.path(out_dir, "Dunn_within_coral_by_location.csv"))

# --- (Optional) also save one Dunn CSV per coral for convenience
safe_name <- function(x) {
  x <- as.character(x)
  x <- gsub("[^A-Za-z0-9]+", "_", x)   # replace non-alphanumerics with _
  gsub("_+$", "", x)                   # trim trailing underscores
}

dunn_within %>%
  group_split(Coral) %>%
  walk(function(dfc) {
    nm <- safe_name(unique(dfc$Coral))
    write_csv(dfc, file.path(out_dir, paste0("Dunn_", nm, "_by_location.csv")))
  })

# ---- Quick console summary
message("Saved files to: ", out_dir)
print(kw_within)
print(eff_within)
print(dunn_within)


# =========================
# C) Nice, compact tables (optional)
# =========================
# Summary between corals
summary_between <- dat %>%
  group_by(Coral) %>%
  summarise(
    n = n(),
    mean = mean(Hardness, na.rm = TRUE),
    sd = sd(Hardness, na.rm = TRUE),
    median = median(Hardness, na.rm = TRUE),
    q25 = quantile(Hardness, 0.25, na.rm = TRUE),
    q75 = quantile(Hardness, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

print("===== Summary by Coral =====")
print(summary_between)

# Save to CSV
write_csv(summary_between, file.path(out_dir, "Summary_by_Coral.csv"))

# Summary within corals by location
summary_within <- dat %>%
  group_by(Coral, Location) %>%
  summarise(
    n = n(),
    mean = mean(Hardness, na.rm = TRUE),
    sd = sd(Hardness, na.rm = TRUE),
    median = median(Hardness, na.rm = TRUE),
    q25 = quantile(Hardness, 0.25, na.rm = TRUE),
    q75 = quantile(Hardness, 0.75, na.rm = TRUE),
    .groups = "drop"
  )

print("===== Summary by Coral and Location =====")
print(summary_within)

# Save to CSV
write_csv(summary_within, file.path(out_dir, "Summary_by_Coral_and_Location.csv"))

message("Summaries saved to: ", out_dir)
