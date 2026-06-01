install.packages("car")    
install.packages("lme4")   
install.packages("lsmeans")
install.packages("multcomp")
install.packages("heplots")
install.packages("lsr")
library(lsr)
library(car)
library(lme4)
library(lsmeans)
library(multcomp)
library(MuMIn)
library(heplots)
library(dplyr)
library(forcats)
library(RColorBrewer)
library(ggplot2)
library(patchwork)
library(tidyr)
library(glue)

main_file2  #from Data_prep.R

pubtheme <- theme_bw() +
  theme(panel.background = element_blank(),
        title = element_text(size = 10),
        strip.background = element_blank(),
        strip.text = element_text( size = 10, face = "italic"),
        panel.border = element_rect(linewidth = 3, fill = NA),
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 14, face = "bold"),
        legend.box.background = element_blank(),
        legend.key = element_rect(fill = NA),
        legend.background=element_blank(),
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 10),
        axis.ticks.length = unit(0.25, "cm"))


####################


############ models ############

# ---------------------------------
# Full factorial models & checks
# ---------------------------------

vcmax_full <- lm(
  vcmax ~ co2.trt * water.trt * nutrient.trt * species,
  data = main_file2
)

plot(vcmax_full, main = "vcmax")
qqnorm(residuals(vcmax_full))
qqline(residuals(vcmax_full))
densityPlot(residuals(vcmax_full))
shapiro.test(residuals(vcmax_full)) # all normal
outlierTest(vcmax_full)             # all normal

Anova(vcmax_full, type="II")



total_leaf_area_full <- lm(
  total.leaf.area ~ co2.trt * water.trt * nutrient.trt * species,
  data = main_file2
)

plot(total_leaf_area_full, main = "total leaf area")
qqnorm(residuals(total_leaf_area_full))
qqline(residuals(total_leaf_area_full))
densityPlot(residuals(total_leaf_area_full))
shapiro.test(residuals(total_leaf_area_full)) # 
outlierTest(total_leaf_area_full)             # 2 outliers. no reason to exclude

Anova(total_leaf_area_full, type="II")



lar_full <- lm(
  LAR ~ co2.trt * water.trt * nutrient.trt * species,
  data = main_file2
)

plot(lar_full, main = "leaf area ratio")
qqnorm(residuals(lar_full))
qqline(residuals(lar_full))
densityPlot(residuals(lar_full))
shapiro.test(residuals(lar_full)) # all normal
outlierTest(lar_full)             # all normal

Anova(lar_full, type="II")

# ---------------------------------
# ANOVAs
# ---------------------------------

Anova(vcmax_full)
Anova(total_leaf_area_full)
Anova(lar_full)


# ---------------------------------
# Estimated marginal means
# ---------------------------------

emm_co2 <- emmeans(vcmax_full, ~ co2.trt | species)
emm_co2

emm_nutrient <- emmeans(vcmax_full, ~ nutrient.trt)
emm_nutrient

emm_water <- emmeans(vcmax_full, ~ water.trt)
emm_water


# ---------------------------------
# Pairwise contrasts
# ---------------------------------

contrast(emm_nutrient, method = "revpairwise")

contrast(emm_co2, method = "revpairwise")

contrast(emm_water, method = "revpairwise")

####################### check interactions ###########################
####################### Vcmax ######################################
emm_w_vc_sp <- emmeans(vcmax_full, ~ water.trt | species)

# Water contrast (pairwise) within each species
water_contr_vc_sp <- contrast(emm_w_vc_sp, method = "revpairwise")  # or "pairwise"
summary(water_contr_vc_sp, infer = TRUE)

emm_n_vc_sp <- emmeans(vcmax_full, ~ nutrient.trt | species)

# Water contrast (pairwise) within each species
nutrient_contr_vc_sp <- contrast(emm_n_vc_sp, method = "revpairwise")  # or "pairwise"
summary(nutrient_contr_vc_sp, infer = TRUE)

emm_c_vc_sp <- emmeans(vcmax_full, ~ species )

# Water contrast (pairwise) within each species
CO2_contr_vc_sp <- contrast(emm_c_vc_sp, method = "revpairwise")  # or "pairwise"
summary(CO2_contr_vc_sp, infer = TRUE)

####################### totla ######################################
emm_w_la_sp <- emmeans(total_leaf_area_full, ~ water.trt | species)

# Water contrast (pairwise) within each species
water_contr_la_sp <- contrast(emm_w_la_sp, method = "revpairwise")  # or "pairwise"
summary(water_contr_la_sp, infer = TRUE)

emm_n_la_sp <- emmeans(total_leaf_area_full, ~ nutrient.trt | species | co2.trt)

# nutrient contrast (pairwise) within each species
nutrient_contr_la_sp <- contrast(emm_n_la_sp, method = "revpairwise")  # or "pairwise"
summary(nutrient_contr_la_sp, infer = TRUE)


emm_c_la_sp <- emmeans(total_leaf_area_full, ~ co2.trt | nutrient.trt | species)

# CO2 contrast (pairwise) within each species
CO2_contr_la_sp <- contrast(emm_c_la_sp, method = "revpairwise")  # or "pairwise"
summary(CO2_contr_la_sp, infer = TRUE)

####################### LAR ######################################
emm_w_lar_sp <- emmeans(lar_full, ~ nutrient.trt)

# Water contrast (pairwise) within each species
water_contr_lar_sp <- contrast(emm_w_lar_sp, method = "revpairwise")  # or "pairwise"
summary(water_contr_lar_sp, infer = TRUE)

emm_c_lar_w_sp <- emmeans(lar_full, ~ co2.trt | water.trt | species)

# nutrient contrast (pairwise) within each species
co2_contr_lar_sp <- contrast(emm_c_lar_w_sp, method = "revpairwise")  # or "pairwise"
summary(co2_contr_lar_sp, infer = TRUE)


emm_c_lar_sp <- emmeans(lar_full, ~  water.trt | co2.trt | species)

# CO2 contrast (pairwise) within each species
CO2_contr_lar_sp <- contrast(emm_c_lar_sp, method = "revpairwise")  # or "pairwise"
summary(CO2_contr_lar_sp, infer = TRUE)


emm_w_lar_sp <- emmeans(lar_full, ~ water.trt | nutrient.trt | species)

# CO2 contrast (pairwise) within each species
water_contr_lar_sp <- contrast(emm_w_lar_sp, method = "revpairwise")  # or "pairwise"
summary(water_contr_lar_sp, infer = TRUE)




########################################################## ANOVA tables ######################################
# Example ANOVA
Anova(lm(bulk.lma ~ co2.trt * nutrient.trt * water.trt * species,
         data = main_file2))

# Traits
traits <- c(
  "vcmax",
  "jmax",
  "focal.lma",
  "Narea.g",
  "a.sat",
  "gs",
  "ci.ca",
  "total.leaf.area",
  "plant.wt",
  "root.wt",
  "leaf.wt",
  "stem.wt",
  "c.cost.n",
  "LAR"
)

# Fit full factorial model
fit_trait_model <- function(trait, data) {
  
  form <- as.formula(
    paste(trait,
          "~ co2.trt * water.trt * nutrient.trt * species")
  )
  
  lm(form, data = data)
}

models <- traits |>
  set_names() |>
  map(fit_trait_model, data = main_file2)

# p-value stars helper
p_stars <- function(p) {
  case_when(
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE      ~ ""
  )
}

# Extract TYPE II ANOVA for all traits
anova_all <- imap_dfr(models, ~ {
  
  a <- broom::tidy(car::Anova(.x, type = 2))
  
  df_res <- df.residual(.x)
  
  a %>%
    mutate(
      trait = .y,
      df1   = df,
      df2   = df_res
    )
})

# Format cells
anova_formatted <- anova_all %>%
  mutate(
    cell = case_when(
      is.na(statistic) | is.na(p.value) ~ NA_character_,
      
      p.value >= 0.10 ~ "N.S",
      
      TRUE ~ paste0(
        "F", df1, ",", df2,
        " = ",
        round(statistic, 2),
        " P = ",
        format.pval(p.value, digits = 3, eps = 1e-3),
        p_stars(p.value)
      )
    )
  )

# Wide table
anova_table_byfactor <- anova_formatted %>%
  dplyr::select(Factor = term, trait, cell) %>%
  pivot_wider(
    names_from  = trait,
    values_from = cell
  )

print(anova_table_byfactor, n = Inf)


#################################################################
############## plotting #########################################
#################################################################

library(glue)
library(dplyr)
library(emmeans)
library(ggplot2)
library(tidyr)
library(cowplot)

## ============================================================
## Helper functions
## ============================================================

norm_contrast <- function(s) sub("\\s*[/:]\\s*", " / ", s)

get_ratio <- function(m, var, lab, low, high){
  em <- emmeans(m, specs = as.formula(paste0("~", var)))
  
  lev <- levels(em)[[1]]
  w   <- as.numeric(lev == high) - as.numeric(lev == low)
  nm  <- paste(high, "/", low)
  ct  <- contrast(em, method = list(nm = w))
  sm  <- summary(ct, infer = c(TRUE, TRUE), type = "response")
  
  tibble(
    Treatment = lab,
    contrast  = paste(low, "\u2192", high),
    ratio     = sm$ratio,
    lower     = sm$lower.CL,
    upper     = sm$upper.CL,
    p         = sm$p.value,
    pct       = (sm$ratio - 1) * 100,
    pct_lo    = (sm$lower.CL - 1) * 100,
    pct_hi    = (sm$upper.CL - 1) * 100
  )
}

.extract_emm_contrast <- function(emm_contrast_summary, to_percent = TRUE) {
  df <- as.data.frame(emm_contrast_summary)
  
  base_col <- dplyr::case_when(
    "ratio"    %in% names(df) ~ "ratio",
    "response" %in% names(df) ~ "response",
    TRUE                      ~ "estimate"
  )
  lo_col <- if ("lower.CL" %in% names(df)) "lower.CL" else "asymp.LCL"
  hi_col <- if ("upper.CL" %in% names(df)) "upper.CL" else "asymp.UCL"
  
  if (base_col == "estimate") {
    df <- df %>%
      mutate(ratio = exp(.data[[base_col]]),
             lower = exp(.data[[lo_col]]),
             upper = exp(.data[[hi_col]]))
    base_col <- "ratio"; lo_col <- "lower"; hi_col <- "upper"
  }
  
  fixed_cols <- c("contrast", "ratio", "lower", "upper", "p.value",
                  "SE", "df", "null", "z.ratio", "t.ratio")
  by_cols <- setdiff(names(df), c(fixed_cols, base_col, lo_col, hi_col))
  
  out <- df %>%
    mutate(
      ratio = .data[[base_col]],
      lower = .data[[lo_col]],
      upper = .data[[hi_col]]
    ) %>%
    dplyr::select(all_of(by_cols), ratio, lower, upper, p.value)
  
  if (!to_percent) return(out)
  
  out %>%
    mutate(
      pct    = (ratio - 1) * 100,
      pct_lo = (lower - 1) * 100,
      pct_hi = (upper - 1) * 100
    )
}

sp_contrast <- function(model, var, label, low, high) {
  em  <- emmeans(model, specs = as.formula(paste0("~ ", var, " | species")))
  lev <- levels(em)[[1]]
  stopifnot(all(c(low, high) %in% lev))
  
  w  <- as.numeric(lev == high) - as.numeric(lev == low)
  nm <- paste0(high, " / ", low)
  
  sm <- summary(contrast(em, method = setNames(list(w), nm)),
                infer = c(TRUE, TRUE), type = "response")
  
  .extract_emm_contrast(sm, to_percent = TRUE) %>%
    mutate(Treatment = label) %>%
    dplyr::select(species, Treatment, pct, pct_lo, pct_hi, p.value)
}

bycell_contrast <- function(model, focal, by_factors, low, high) {
  spec_str <- paste0("~ ", focal, " | ", paste(by_factors, collapse = "*"))
  em  <- emmeans(model, specs = as.formula(spec_str))
  
  lev <- levels(em)[[1]]
  stopifnot(all(c(low, high) %in% lev))
  w  <- as.numeric(lev == high) - as.numeric(lev == low)
  nm <- paste0(high, " / ", low)
  
  sm <- summary(contrast(em, method = setNames(list(w), nm)),
                infer = c(TRUE, TRUE), type = "response")
  
  .extract_emm_contrast(sm, to_percent = TRUE)
}

## ============================================================
## Aesthetics (shared)
## ============================================================
species_shapes <- c("Acacia" = 21, "Jarrah" = 22, "Ryegrass" = 24)
pal_water      <- c("RWA" = "#e41a1c", "WW" = "#377eb8")
pal_fill_co2   <- c("1000ppm" = "grey40", "400ppm" = "#FFFFFF")
size_nutr      <- c("High" = 5, "Low" = 3)
stroke_const   <- 1.2
ov_pt_shape    <- 23; ov_pt_size <- 1
ov_col         <- "black"; ov_fill <- "#f1c40f"; ov_lwd <- 1.2

fill_guide <- guide_legend(
  title = expression("CO"[2]),
  override.aes = list(shape = 21, size = 4, colour = "grey30", fill = c("grey40", NA))
)

## ============================================================
## Models
## ============================================================
m_Vc  <- lm(log(vcmax)          ~ co2.trt * water.trt * nutrient.trt * species, data = main_file2)
m_LA  <- lm(log(total.leaf.area) ~ co2.trt * water.trt * nutrient.trt * species, data = main_file2)
m_LAR <- lm(log(LAR)            ~ co2.trt * water.trt * nutrient.trt * species, data = main_file2)

## ============================================================
## Section 1: vcmax ~ total.leaf.area
## ============================================================

## --- overall marginal contrasts ---
Vc_CO2 <- get_ratio(m_Vc, "co2.trt",      "CO2",      low = "400ppm", high = "1000ppm")
Vc_Wat <- get_ratio(m_Vc, "water.trt",    "Water",    low = "RWA",    high = "WW")
Vc_Nut <- get_ratio(m_Vc, "nutrient.trt", "Nutrient", low = "Low",    high = "High")

LA_CO2 <- get_ratio(m_LA, "co2.trt",      "CO2",      low = "400ppm", high = "1000ppm")
LA_Wat <- get_ratio(m_LA, "water.trt",    "Water",    low = "RWA",    high = "WW")
LA_Nut <- get_ratio(m_LA, "nutrient.trt", "Nutrient", low = "Low",    high = "High")

summ_Vc <- bind_rows(Vc_CO2, Vc_Wat, Vc_Nut) %>% mutate(contrast = norm_contrast(contrast))
summ_LA <- bind_rows(LA_CO2, LA_Wat, LA_Nut) %>% mutate(contrast = norm_contrast(contrast))

sum_xy_s1 <- left_join(
  summ_Vc %>% dplyr::select(Treatment, contrast, x = pct, x_lo = pct_lo, x_hi = pct_hi, p_x = p),
  summ_LA %>% dplyr::select(Treatment, contrast, y = pct, y_lo = pct_lo, y_hi = pct_hi, p_y = p),
  by = c("Treatment","contrast")
) %>% mutate(Treatment = factor(Treatment, levels = c("Water","Nutrient","CO2")))

## --- by-cell contrasts ---
Vc_Water_cells <- bycell_contrast(m_Vc, "water.trt", c("species","co2.trt","nutrient.trt"),
                                  low = "RWA", high = "WW") %>%
  rename(x = pct, x_lo = pct_lo, x_hi = pct_hi, p_x = p.value) %>%
  dplyr::select(species, co2.trt, nutrient.trt, x, x_lo, x_hi, p_x)

LA_Water_cells <- bycell_contrast(m_LA, "water.trt", c("species","co2.trt","nutrient.trt"),
                                  low = "RWA", high = "WW") %>%
  rename(y = pct, y_lo = pct_lo, y_hi = pct_hi, p_y = p.value) %>%
  dplyr::select(species, co2.trt, nutrient.trt, y, y_lo, y_hi, p_y)

plot_water_s1 <- left_join(Vc_Water_cells, LA_Water_cells, by = c("species","co2.trt","nutrient.trt"))

Vc_CO2_cells <- bycell_contrast(m_Vc, "co2.trt", c("species","water.trt","nutrient.trt"),
                                low = "400ppm", high = "1000ppm") %>%
  rename(x = pct, x_lo = pct_lo, x_hi = pct_hi, p_x = p.value) %>%
  dplyr::select(species, water.trt, nutrient.trt, x, x_lo, x_hi, p_x)

LA_CO2_cells <- bycell_contrast(m_LA, "co2.trt", c("species","water.trt","nutrient.trt"),
                                low = "400ppm", high = "1000ppm") %>%
  rename(y = pct, y_lo = pct_lo, y_hi = pct_hi, p_y = p.value) %>%
  dplyr::select(species, water.trt, nutrient.trt, y, y_lo, y_hi, p_y)

plot_co2_s1 <- left_join(Vc_CO2_cells, LA_CO2_cells, by = c("species","water.trt","nutrient.trt"))

Vc_N_cells <- bycell_contrast(m_Vc, "nutrient.trt", c("species","co2.trt","water.trt"),
                              low = "Low", high = "High") %>%
  rename(x = pct, x_lo = pct_lo, x_hi = pct_hi, p_x = p.value) %>%
  dplyr::select(species, co2.trt, water.trt, x, x_lo, x_hi, p_x)

LA_N_cells <- bycell_contrast(m_LA, "nutrient.trt", c("species","co2.trt","water.trt"),
                              low = "Low", high = "High") %>%
  rename(y = pct, y_lo = pct_lo, y_hi = pct_hi, p_y = p.value) %>%
  dplyr::select(species, co2.trt, water.trt, y, y_lo, y_hi, p_y)

plot_nutr_s1 <- left_join(Vc_N_cells, LA_N_cells, by = c("species","co2.trt","water.trt"))

## --- plots s1 ---
p_water_s1 <- ggplot(plot_water_s1, aes(x = x, y = y)) +
  geom_hline(yintercept = 0, colour = "black") +
  geom_vline(xintercept = 0, colour = "black") +
  geom_errorbarh(aes(xmin = x_lo, xmax = x_hi), height = 0, colour = "grey55") +
  geom_errorbar (aes(ymin = y_lo, ymax = y_hi), width  = 0, colour = "grey55") +
  geom_point(aes(shape = species, fill = co2.trt, size = nutrient.trt),
             colour = "grey20", stroke = 1.1) +
  scale_shape_manual(values = species_shapes) +
  scale_fill_manual(values = pal_fill_co2, breaks = c("1000ppm","400ppm"),
                    guide = guide_legend(title = expression(CO[2]),
                                         override.aes = list(shape = 21, size = 4,
                                                             colour = "grey30",
                                                             fill = c("grey40", NA)))) +
  scale_size_manual(values = size_nutr, guide = guide_legend(title = "Nutrient")) +
  labs(title = "Water effects", subtitle = "% change (WW / RWA) with 95% CIs",
       x = "% change in vcmax", y = "% change in total leaf area") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "right")

p_co2_s1 <- ggplot(plot_co2_s1, aes(x = x, y = y)) +
  geom_hline(yintercept = 0, colour = "black") +
  geom_vline(xintercept = 0, colour = "black") +
  geom_errorbarh(aes(xmin = x_lo, xmax = x_hi), height = 0, colour = "grey55") +
  geom_errorbar (aes(ymin = y_lo, ymax = y_hi), width  = 0, colour = "grey55") +
  geom_point(aes(shape = species, colour = water.trt, size = nutrient.trt),
             fill = "#FFFFFF", stroke = stroke_const) +
  scale_shape_manual(values = species_shapes) +
  scale_colour_manual(values = pal_water, drop = FALSE) +
  scale_size_manual(values = size_nutr, guide = guide_legend(title = "Nutrient")) +
  labs(title = expression("CO"[2]*" effects"),
       subtitle = expression("% change (1000ppm / 400ppm) with 95% CIs"),
       x = "% change in vcmax", y = "% change in total leaf area") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "right")

p_nutr_s1 <- ggplot(plot_nutr_s1, aes(x = x, y = y)) +
  geom_hline(yintercept = 0, colour = "black") +
  geom_vline(xintercept = 0, colour = "black") +
  geom_errorbarh(aes(xmin = x_lo, xmax = x_hi), height = 0, colour = "grey55") +
  geom_errorbar (aes(ymin = y_lo, ymax = y_hi), width  = 0, colour = "grey55") +
  geom_point(aes(shape = species, colour = water.trt, fill = co2.trt),
             size = 4, stroke = stroke_const) +
  scale_shape_manual(values = species_shapes) +
  scale_colour_manual(values = pal_water, drop = FALSE) +
  scale_fill_manual(values = pal_fill_co2, breaks = c("1000ppm","400ppm"),
                    guide = fill_guide) +
  labs(title = "Nutrient effects", subtitle = "% change (High / Low) with 95% CIs",
       x = "% change in vcmax", y = "% change in total leaf area") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "right")

## --- overlay overall effects ---
ov_water_s1 <- dplyr::filter(sum_xy_s1, Treatment == "Water")
ov_nutr_s1  <- dplyr::filter(sum_xy_s1, Treatment == "Nutrient")
ov_co2_s1   <- dplyr::filter(sum_xy_s1, Treatment == "CO2")

add_overall <- function(p, ov) {
  p +
    geom_errorbarh(data = ov, aes(xmin = x_lo, xmax = x_hi, y = y),
                   inherit.aes = FALSE, height = 0, colour = ov_col, linewidth = ov_lwd) +
    geom_errorbar (data = ov, aes(x = x, ymin = y_lo, ymax = y_hi),
                   inherit.aes = FALSE, width  = 0, colour = ov_col, linewidth = ov_lwd) +
    geom_point    (data = ov, aes(x = x, y = y), inherit.aes = FALSE,
                   shape = ov_pt_shape, size = ov_pt_size,
                   fill = ov_fill, colour = ov_col, stroke = ov_lwd)
}

p_water_plus_s1 <- add_overall(p_water_s1, ov_water_s1)
p_nutr_plus_s1  <- add_overall(p_nutr_s1,  ov_nutr_s1)
p_co2_plus_s1   <- add_overall(p_co2_s1,   ov_co2_s1)

## --- harmonize axes ---
harmonize_axes <- function(plot_list) {
  all_x <- unlist(lapply(plot_list, function(d) c(d$x, d$x_lo, d$x_hi)))
  all_y <- unlist(lapply(plot_list, function(d) c(d$y, d$y_lo, d$y_hi)))
  x_r <- range(all_x, na.rm = TRUE); y_r <- range(all_y, na.rm = TRUE)
  pad_x <- 0.05 * diff(x_r); pad_y <- 0.05 * diff(y_r)
  list(x = c(x_r[1] - pad_x, x_r[2] + pad_x),
       y = c(y_r[1] - pad_y, y_r[2] + pad_y))
}

lims_s1 <- harmonize_axes(list(plot_water_s1, plot_nutr_s1, plot_co2_s1))

p_water_plus_s1 <- p_water_plus_s1 + coord_cartesian(xlim = lims_s1$x, ylim = lims_s1$y) + theme(legend.position = "none")
p_nutr_plus_s1  <- p_nutr_plus_s1  + coord_cartesian(xlim = lims_s1$x, ylim = lims_s1$y) + theme(legend.position = "none")
p_co2_plus_s1   <- p_co2_plus_s1   + coord_cartesian(xlim = lims_s1$x, ylim = lims_s1$y) + theme(legend.position = "none")

## --- shared legends ---
leg_species <- get_legend(
  ggplot(data.frame(species = names(species_shapes), x = 1, y = 1),
         aes(x, y, shape = species)) +
    geom_point(size = 4, fill = "white", colour = "grey25", stroke = stroke_const) +
    scale_shape_manual(values = species_shapes) +
    guides(shape = guide_legend(title = "Species")) +
    theme_minimal() + theme(legend.position = "right")
)

leg_water <- get_legend(
  ggplot(data.frame(water.trt = names(pal_water), x = 1, y = 1),
         aes(x, y, colour = water.trt)) +
    geom_point(size = 4) +
    scale_colour_manual(values = pal_water) +
    guides(colour = guide_legend(title = "Water")) +
    theme_minimal() + theme(legend.position = "right")
)

leg_nutrient <- get_legend(
  ggplot(data.frame(nutrient.trt = names(size_nutr), x = 1, y = 1),
         aes(x, y, size = nutrient.trt)) +
    geom_point(shape = 21, colour = "grey25", fill = "white", stroke = stroke_const) +
    scale_size_manual(values = size_nutr, guide = guide_legend(title = "Nutrient")) +
    theme_minimal() + theme(legend.position = "right")
)

leg_co2 <- get_legend(
  ggplot(data.frame(co2.trt = names(pal_fill_co2), x = 1, y = 1),
         aes(x, y, fill = co2.trt)) +
    geom_point(shape = 21, size = 4, colour = "grey25", stroke = stroke_const) +
    scale_fill_manual(values = pal_fill_co2, breaks = c("1000ppm","400ppm"),
                      guide = guide_legend(title = expression(CO[2]))) +
    theme_minimal() + theme(legend.position = "right")
)

leg_overall <- get_legend(
  ggplot(data.frame(Overall = "Main effect", x = 1, y = 1),
         aes(x, y, shape = Overall)) +
    geom_point(size = 4, fill = "#f0c419", colour = "#b08d00", stroke = stroke_const) +
    scale_shape_manual(values = c("Main effect" = 23)) +
    guides(shape = guide_legend(title = NULL,
                                override.aes = list(shape = 23, size = 4,
                                                    fill = "#f0c419", colour = "#b08d00",
                                                    stroke = stroke_const))) +
    theme_minimal() + theme(legend.position = "right")
)

legend_col <- plot_grid(leg_overall, leg_species, leg_water, leg_nutrient, leg_co2,
                        ncol = 1, align = "v", rel_heights = c(1,1,1,1,1))

## --- assemble and save ---
row_s1    <- plot_grid(p_co2_plus_s1, p_nutr_plus_s1, p_water_plus_s1, nrow = 1, align = "hv")
final_s1  <- plot_grid(row_s1, legend_col, ncol = 2, rel_widths = c(1, 0.10))
final_s1

#ggsave("LA_Vcmax.pdf", plot = final_s1, width = 14, height = 6.5, units = "in")


## ============================================================
## Section 2: vcmax ~ LAR
## ============================================================

LAR_CO2 <- get_ratio(m_LAR, "co2.trt",      "CO2",      low = "400ppm", high = "1000ppm")
LAR_Wat <- get_ratio(m_LAR, "water.trt",    "Water",    low = "RWA",    high = "WW")
LAR_Nut <- get_ratio(m_LAR, "nutrient.trt", "Nutrient", low = "Low",    high = "High")

summ_LAR <- bind_rows(LAR_CO2, LAR_Wat, LAR_Nut) %>% mutate(contrast = norm_contrast(contrast))

sum_xy_s2 <- left_join(
  summ_Vc  %>% dplyr::select(Treatment, contrast, x = pct, x_lo = pct_lo, x_hi = pct_hi, p_x = p),
  summ_LAR %>% dplyr::select(Treatment, contrast, y = pct, y_lo = pct_lo, y_hi = pct_hi, p_y = p),
  by = c("Treatment","contrast")
) %>% mutate(Treatment = factor(Treatment, levels = c("Water","Nutrient","CO2")))

Vc_Water_cells_s2 <- bycell_contrast(m_Vc, "water.trt", c("species","co2.trt","nutrient.trt"),
                                     low = "RWA", high = "WW") %>%
  rename(x = pct, x_lo = pct_lo, x_hi = pct_hi, p_x = p.value) %>%
  dplyr::select(species, co2.trt, nutrient.trt, x, x_lo, x_hi, p_x)

LAR_Water_cells <- bycell_contrast(m_LAR, "water.trt", c("species","co2.trt","nutrient.trt"),
                                   low = "RWA", high = "WW") %>%
  rename(y = pct, y_lo = pct_lo, y_hi = pct_hi, p_y = p.value) %>%
  dplyr::select(species, co2.trt, nutrient.trt, y, y_lo, y_hi, p_y)

plot_water_s2 <- left_join(Vc_Water_cells_s2, LAR_Water_cells, by = c("species","co2.trt","nutrient.trt"))

Vc_CO2_cells_s2 <- bycell_contrast(m_Vc, "co2.trt", c("species","water.trt","nutrient.trt"),
                                   low = "400ppm", high = "1000ppm") %>%
  rename(x = pct, x_lo = pct_lo, x_hi = pct_hi, p_x = p.value) %>%
  dplyr::select(species, water.trt, nutrient.trt, x, x_lo, x_hi, p_x)

LAR_CO2_cells <- bycell_contrast(m_LAR, "co2.trt", c("species","water.trt","nutrient.trt"),
                                 low = "400ppm", high = "1000ppm") %>%
  rename(y = pct, y_lo = pct_lo, y_hi = pct_hi, p_y = p.value) %>%
  dplyr::select(species, water.trt, nutrient.trt, y, y_lo, y_hi, p_y)

plot_co2_s2 <- left_join(Vc_CO2_cells_s2, LAR_CO2_cells, by = c("species","water.trt","nutrient.trt"))

Vc_N_cells_s2 <- bycell_contrast(m_Vc, "nutrient.trt", c("species","co2.trt","water.trt"),
                                 low = "Low", high = "High") %>%
  rename(x = pct, x_lo = pct_lo, x_hi = pct_hi, p_x = p.value) %>%
  dplyr::select(species, co2.trt, water.trt, x, x_lo, x_hi, p_x)

LAR_N_cells <- bycell_contrast(m_LAR, "nutrient.trt", c("species","co2.trt","water.trt"),
                               low = "Low", high = "High") %>%
  rename(y = pct, y_lo = pct_lo, y_hi = pct_hi, p_y = p.value) %>%
  dplyr::select(species, co2.trt, water.trt, y, y_lo, y_hi, p_y)

plot_nutr_s2 <- left_join(Vc_N_cells_s2, LAR_N_cells, by = c("species","co2.trt","water.trt"))

p_water_s2 <- ggplot(plot_water_s2, aes(x = x, y = y)) +
  geom_hline(yintercept = 0, colour = "black") +
  geom_vline(xintercept = 0, colour = "black") +
  geom_errorbarh(aes(xmin = x_lo, xmax = x_hi), height = 0, colour = "grey55") +
  geom_errorbar (aes(ymin = y_lo, ymax = y_hi), width  = 0, colour = "grey55") +
  geom_point(aes(shape = species, fill = co2.trt, size = nutrient.trt),
             colour = "grey20", stroke = 1.1) +
  scale_shape_manual(values = species_shapes) +
  scale_fill_manual(values = pal_fill_co2, breaks = c("1000ppm","400ppm"),
                    guide = guide_legend(title = expression(CO[2]),
                                         override.aes = list(shape = 21, size = 4,
                                                             colour = "grey30",
                                                             fill = c("grey40", NA)))) +
  scale_size_manual(values = size_nutr, guide = guide_legend(title = "Nutrient")) +
  labs(title = "Water effects", subtitle = "% change (WW / RWA) with 95% CIs",
       x = "% change in vcmax", y = "% change in leaf area ratio") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "right",
        panel.background = element_rect(fill = "#EAF4FF"))

p_co2_s2 <- ggplot(plot_co2_s2, aes(x = x, y = y)) +
  geom_hline(yintercept = 0, colour = "black") +
  geom_vline(xintercept = 0, colour = "black") +
  geom_errorbarh(aes(xmin = x_lo, xmax = x_hi), height = 0, colour = "grey55") +
  geom_errorbar (aes(ymin = y_lo, ymax = y_hi), width  = 0, colour = "grey55") +
  geom_point(aes(shape = species, colour = water.trt, size = nutrient.trt),
             fill = "#FFFFFF", stroke = stroke_const) +
  scale_shape_manual(values = species_shapes) +
  scale_colour_manual(values = pal_water, drop = FALSE) +
  scale_size_manual(values = size_nutr, guide = guide_legend(title = "Nutrient")) +
  labs(title = expression("CO"[2]*" effects"),
       subtitle = expression("% change (1000ppm / 400ppm) with 95% CIs"),
       x = "% change in vcmax", y = "% change in leaf area ratio") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "right",
        panel.background = element_rect(fill = "#EAF4FF"))

p_nutr_s2 <- ggplot(plot_nutr_s2, aes(x = x, y = y)) +
  geom_hline(yintercept = 0, colour = "black") +
  geom_vline(xintercept = 0, colour = "black") +
  geom_errorbarh(aes(xmin = x_lo, xmax = x_hi), height = 0, colour = "grey55") +
  geom_errorbar (aes(ymin = y_lo, ymax = y_hi), width  = 0, colour = "grey55") +
  geom_point(aes(shape = species, colour = water.trt, fill = co2.trt),
             size = 4, stroke = stroke_const) +
  scale_shape_manual(values = species_shapes) +
  scale_colour_manual(values = pal_water, drop = FALSE) +
  scale_fill_manual(values = pal_fill_co2, breaks = c("1000ppm","400ppm"),
                    guide = fill_guide) +
  labs(title = "Nutrient effects", subtitle = "% change (High / Low) with 95% CIs",
       x = "% change in vcmax", y = "% change in leaf area ratio") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "right",
        panel.background = element_rect(fill = "#EAF4FF"))

ov_water_s2 <- dplyr::filter(sum_xy_s2, Treatment == "Water")
ov_nutr_s2  <- dplyr::filter(sum_xy_s2, Treatment == "Nutrient")
ov_co2_s2   <- dplyr::filter(sum_xy_s2, Treatment == "CO2")

p_water_plus_s2 <- add_overall(p_water_s2, ov_water_s2)
p_nutr_plus_s2  <- add_overall(p_nutr_s2,  ov_nutr_s2)
p_co2_plus_s2   <- add_overall(p_co2_s2,   ov_co2_s2)

lims_s2 <- harmonize_axes(list(plot_water_s2, plot_nutr_s2, plot_co2_s2))

p_water_plus_s2 <- p_water_plus_s2 + coord_cartesian(xlim = lims_s2$x, ylim = lims_s2$y) + theme(legend.position = "none")
p_nutr_plus_s2  <- p_nutr_plus_s2  + coord_cartesian(xlim = lims_s2$x, ylim = lims_s2$y) + theme(legend.position = "none")
p_co2_plus_s2   <- p_co2_plus_s2   + coord_cartesian(xlim = lims_s2$x, ylim = lims_s2$y) + theme(legend.position = "none")

row_s2   <- plot_grid(p_co2_plus_s2, p_nutr_plus_s2, p_water_plus_s2, nrow = 1, align = "hv")
final_s2 <- plot_grid(row_s2, legend_col, ncol = 2, rel_widths = c(1, 0.10))
final_s2

#ggsave("LAR_Vcmax_overview.pdf", plot = final_s2, width = 14, height = 6.5, units = "in")

## ============================================================
## Section 3: total.leaf.area ~ LAR
## ============================================================

m_TotLA <- lm(log(total.leaf.area) ~ co2.trt * water.trt * nutrient.trt * species, data = main_file2)

LA_CO2 <- get_ratio(m_TotLA, "co2.trt",      "CO2",      low = "400ppm", high = "1000ppm")
LA_Wat <- get_ratio(m_TotLA, "water.trt",    "Water",    low = "RWA",    high = "WW")
LA_Nut <- get_ratio(m_TotLA, "nutrient.trt", "Nutrient", low = "Low",    high = "High")

LAR_CO2 <- get_ratio(m_LAR, "co2.trt",      "CO2",      low = "400ppm", high = "1000ppm")
LAR_Wat <- get_ratio(m_LAR, "water.trt",    "Water",    low = "RWA",    high = "WW")
LAR_Nut <- get_ratio(m_LAR, "nutrient.trt", "Nutrient", low = "Low",    high = "High")

summ_LA_s3  <- bind_rows(LA_CO2, LA_Wat, LA_Nut)   %>% mutate(contrast = norm_contrast(contrast))
summ_LAR_s3 <- bind_rows(LAR_CO2, LAR_Wat, LAR_Nut) %>% mutate(contrast = norm_contrast(contrast))

sum_xy_s3 <- left_join(
  summ_LA_s3  %>% dplyr::select(Treatment, contrast, x = pct, x_lo = pct_lo, x_hi = pct_hi, p_x = p),
  summ_LAR_s3 %>% dplyr::select(Treatment, contrast, y = pct, y_lo = pct_lo, y_hi = pct_hi, p_y = p),
  by = c("Treatment","contrast")
) %>% mutate(Treatment = factor(Treatment, levels = c("Water","Nutrient","CO2")))

LA_Water_cells_s3 <- bycell_contrast(m_TotLA, "water.trt", c("species","co2.trt","nutrient.trt"),
                                     low = "RWA", high = "WW") %>%
  rename(x = pct, x_lo = pct_lo, x_hi = pct_hi, p_x = p.value) %>%
  dplyr::select(species, co2.trt, nutrient.trt, x, x_lo, x_hi, p_x)

LAR_Water_cells_s3 <- bycell_contrast(m_LAR, "water.trt", c("species","co2.trt","nutrient.trt"),
                                      low = "RWA", high = "WW") %>%
  rename(y = pct, y_lo = pct_lo, y_hi = pct_hi, p_y = p.value) %>%
  dplyr::select(species, co2.trt, nutrient.trt, y, y_lo, y_hi, p_y)

plot_water_s3 <- left_join(LA_Water_cells_s3, LAR_Water_cells_s3, by = c("species","co2.trt","nutrient.trt"))

LA_CO2_cells_s3 <- bycell_contrast(m_TotLA, "co2.trt", c("species","water.trt","nutrient.trt"),
                                   low = "400ppm", high = "1000ppm") %>%
  rename(x = pct, x_lo = pct_lo, x_hi = pct_hi, p_x = p.value) %>%
  dplyr::select(species, water.trt, nutrient.trt, x, x_lo, x_hi, p_x)

LAR_CO2_cells_s3 <- bycell_contrast(m_LAR, "co2.trt", c("species","water.trt","nutrient.trt"),
                                    low = "400ppm", high = "1000ppm") %>%
  rename(y = pct, y_lo = pct_lo, y_hi = pct_hi, p_y = p.value) %>%
  dplyr::select(species, water.trt, nutrient.trt, y, y_lo, y_hi, p_y)

plot_co2_s3 <- left_join(LA_CO2_cells_s3, LAR_CO2_cells_s3, by = c("species","water.trt","nutrient.trt"))

LA_N_cells_s3 <- bycell_contrast(m_TotLA, "nutrient.trt", c("species","co2.trt","water.trt"),
                                 low = "Low", high = "High") %>%
  rename(x = pct, x_lo = pct_lo, x_hi = pct_hi, p_x = p.value) %>%
  dplyr::select(species, co2.trt, water.trt, x, x_lo, x_hi, p_x)

LAR_N_cells_s3 <- bycell_contrast(m_LAR, "nutrient.trt", c("species","co2.trt","water.trt"),
                                  low = "Low", high = "High") %>%
  rename(y = pct, y_lo = pct_lo, y_hi = pct_hi, p_y = p.value) %>%
  dplyr::select(species, co2.trt, water.trt, y, y_lo, y_hi, p_y)

plot_nutr_s3 <- left_join(LA_N_cells_s3, LAR_N_cells_s3, by = c("species","co2.trt","water.trt"))

p_water_s3 <- ggplot(plot_water_s3, aes(x = x, y = y)) +
  geom_hline(yintercept = 0, colour = "black") +
  geom_vline(xintercept = 0, colour = "black") +
  geom_errorbarh(aes(xmin = x_lo, xmax = x_hi), height = 0, colour = "grey55") +
  geom_errorbar (aes(ymin = y_lo, ymax = y_hi), width  = 0, colour = "grey55") +
  geom_point(aes(shape = species, fill = co2.trt, size = nutrient.trt),
             colour = "grey20", stroke = 1.1) +
  scale_shape_manual(values = species_shapes) +
  scale_fill_manual(values = pal_fill_co2, breaks = c("1000ppm","400ppm"),
                    guide = guide_legend(title = expression(CO[2]),
                                         override.aes = list(shape = 21, size = 4,
                                                             colour = "grey30",
                                                             fill = c("grey40", NA)))) +
  scale_size_manual(values = size_nutr, guide = guide_legend(title = "Nutrient")) +
  labs(title = "Water effects", subtitle = "% change (WW / RWA) with 95% CIs",
       x = "% change in total leaf area", y = "% change in leaf area ratio") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "right",
        panel.background = element_rect(fill = "#E8F5E9"))

p_co2_s3 <- ggplot(plot_co2_s3, aes(x = x, y = y)) +
  geom_hline(yintercept = 0, colour = "black") +
  geom_vline(xintercept = 0, colour = "black") +
  geom_errorbarh(aes(xmin = x_lo, xmax = x_hi), height = 0, colour = "grey55") +
  geom_errorbar (aes(ymin = y_lo, ymax = y_hi), width  = 0, colour = "grey55") +
  geom_point(aes(shape = species, colour = water.trt, size = nutrient.trt),
             fill = "#FFFFFF", stroke = stroke_const) +
  scale_shape_manual(values = species_shapes) +
  scale_colour_manual(values = pal_water, drop = FALSE) +
  scale_size_manual(values = size_nutr, guide = guide_legend(title = "Nutrient")) +
  labs(title = expression("CO"[2]*" effects"),
       subtitle = expression("% change (1000ppm / 400ppm) with 95% CIs"),
       x = "% change in total leaf area", y = "% change in leaf area ratio") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "right",
        panel.background = element_rect(fill = "#E8F5E9"))

p_nutr_s3 <- ggplot(plot_nutr_s3, aes(x = x, y = y)) +
  geom_hline(yintercept = 0, colour = "black") +
  geom_vline(xintercept = 0, colour = "black") +
  geom_errorbarh(aes(xmin = x_lo, xmax = x_hi), height = 0, colour = "grey55") +
  geom_errorbar (aes(ymin = y_lo, ymax = y_hi), width  = 0, colour = "grey55") +
  geom_point(aes(shape = species, colour = water.trt, fill = co2.trt),
             size = 4, stroke = stroke_const) +
  scale_shape_manual(values = species_shapes) +
  scale_colour_manual(values = pal_water, drop = FALSE) +
  scale_fill_manual(values = pal_fill_co2, breaks = c("1000ppm","400ppm"),
                    guide = guide_legend(title = expression(CO[2]),
                                         override.aes = list(shape = 21, size = 4,
                                                             colour = "grey30",
                                                             fill = c("grey40", NA)))) +
  labs(title = "Nutrient effects", subtitle = "% change (High / Low) with 95% CIs",
       x = "% change in total leaf area", y = "% change in leaf area ratio") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "right",
        panel.background = element_rect(fill = "#E8F5E9"))

ov_water_s3 <- dplyr::filter(sum_xy_s3, Treatment == "Water")
ov_nutr_s3  <- dplyr::filter(sum_xy_s3, Treatment == "Nutrient")
ov_co2_s3   <- dplyr::filter(sum_xy_s3, Treatment == "CO2")

p_water_plus_s3 <- add_overall(p_water_s3, ov_water_s3)
p_nutr_plus_s3  <- add_overall(p_nutr_s3,  ov_nutr_s3)
p_co2_plus_s3   <- add_overall(p_co2_s3,   ov_co2_s3)

lims_s3 <- harmonize_axes(list(plot_water_s3, plot_nutr_s3, plot_co2_s3))

p_water_plus_s3 <- p_water_plus_s3 + coord_cartesian(xlim = lims_s3$x, ylim = lims_s3$y) + theme(legend.position = "none")
p_nutr_plus_s3  <- p_nutr_plus_s3  + coord_cartesian(xlim = lims_s3$x, ylim = lims_s3$y) + theme(legend.position = "none")
p_co2_plus_s3   <- p_co2_plus_s3   + coord_cartesian(xlim = lims_s3$x, ylim = lims_s3$y) + theme(legend.position = "none")

row_s3   <- plot_grid(p_co2_plus_s3, p_nutr_plus_s3, p_water_plus_s3, nrow = 1, align = "hv")
final_s3 <- plot_grid(row_s3, legend_col, ncol = 2, rel_widths = c(1, 0.10))
final_s3

#ggsave("TotLA_LAR_overview.pdf", plot = final_s3, width = 14, height = 6.5, units = "in")


## ============================================================
## 3x2 combined grids
## ============================================================


row_top_3x2    <- plot_grid(p_co2_plus_s1, p_nutr_plus_s1, p_water_plus_s1, nrow = 1, align = "hv")
row_bottom_3x2 <- plot_grid(p_co2_plus_s2, p_nutr_plus_s2, p_water_plus_s2, nrow = 1, align = "hv")
grid_3x2       <- plot_grid(row_top_3x2, row_bottom_3x2, ncol = 1, rel_heights = c(1, 1))
final_3x2      <- plot_grid(grid_3x2, legend_col, ncol = 2, rel_widths = c(1, 0.10))
final_3x2
#ggsave("Vcmax_TotLA__LAR_TotLA_3x2.pdf", plot = final_3x2, width = 14, height = 12.5, units = "in")

