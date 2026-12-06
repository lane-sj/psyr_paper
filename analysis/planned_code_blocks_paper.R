################################################################################
#######       planned analysis code blocks for PsyR tutorial paper        ######
#######                    Sadie Lane, Nov 2026                           ######
################################################################################

library(afex)
library(emmeans)
library(PsyR)
library(tidyverse)
library(flextable)

setwd("C:/Users/Sadie/PsyR/psyr_paper/dat")

costs <- read_csv(
  "costs.csv",
  na = c("", "NA")
)

costs <- costs |>
  mutate(
    Group = factor(
      Group,
      levels = c("Active control", "Similar-task", "Task-specific")
    ),
    Session = factor(
      Session,
      levels = c("Pre", "Post", "Follow-up")
    ),
  )

set_flextable_defaults(
  theme_fun = "theme_apa",
  table_align = "center",
  digits = 3
)

# first block -------------------------------------------------------------

# Use the multivariate representation for emmeans follow-up contrasts.
afex::afex_options(emmeans_model = "multivariate")

# Fit the complete Group by Session mixed-design ANOVA.
mod <- afex::aov_ez(
  id = "id",
  dv = "cost",
  data = costs,
  between = "Group",
  within = "Session",
  anova_table = list(correction = "none", es = "none")
)

# Get row means
emms_btwn <- emmeans::emmeans(
  object = mod,
  specs = "Group"
)

# Get col means
emms_wthn <- emmeans::emmeans(
  object = mod,
  specs = "Session"
)

# Estimate the nine Group by Session cell means and retain
# their fitted covariance matrix.
cell_means <- emmeans::emmeans(
  object = mod,
  specs = c("Group", "Session")
)


# second block ------------------------------------------------------------

# Group contrasts, entered in mean-difference scaling.
btwn_conts <- list(
  "TS - ST" = c(0, -1, 1),
  "Practice - Control" = c(-1, .5, .5)
)

# Session contrasts, also in mean-difference scaling.
wthn_conts <- list(
  "Pre-practice - Post-practice" = c(1, -1, 0),
  "Pre-practice - Follow-up" = c(1, 0, -1)
)

# Simple Effects Coefficient Vectors
sfx_pointers <- list(
  "Post*" = c(0, 1, 0),
  "FU*" = c(0, 0, 1)
)

# emmeans crosses the two group mfx contrasts with the two session
# mfx contrasts, producing all four interaction contrasts.
btwn_out <- emmeans::contrast(
  object = emms_btwn,
  method = btwn_conts
)

wthn_out <- emmeans::contrast(
  object = emms_wthn,
  method = wthn_conts
)

int_out <- emmeans::contrast(
  object = cell_means,
  interaction = list(btwn_conts, wthn_conts)
)

# emmeans crosses the two group mfx contrasts with the two simple
# effects coefficient vectors, producing two simple effects contrasts.

sfx_out <- emmeans::contrast(
  object = cell_means,
  interaction = list(btwn_conts, sfx_pointers)
)

# third block -------------------------------------------------------------
all_fx <- list(btwn_out, wthn_out, int_out, sfx_out)
alphas = 2*.05
family_group <- rep("planned", length(all_fx))

# Pool the baseline and product contrasts into one protected family.
planned_sci <- PsyR::psyci(
  model = mod,
  contrast_tables = all_fx,
  method = "bf",
  alpha = alphas,
  family_group = family_group
)


# make a flextable for the paper :) ---------------------------------------

flex_out <- planned_sci |>
  unclass() |>
  bind_rows() |>
  rename(
    Group = Group_custom,
    Session = Session_custom
  ) |>
  mutate(
    Group = coalesce(contrast, Group),
    Session = coalesce(contrast, Session)
  ) |>
  select(estimmate:F_value, p_value_adjusted)



  unclass() %>%
  bind_rows() %>%
  mutate(
    Auditory = coalesce(Auditory_custom, contrast),
    Visual = coalesce(Visual_custom, contrast)
  ) %>%
  select(estimate, SE, lower, upper, Auditory, Visual) %>%
  relocate(Auditory, Visual)

display_integer_scis[1, 2] <- NA
display_integer_scis[2, 2] <- NA
display_integer_scis[3, 1] <- NA
display_integer_scis[4, 1] <- NA
