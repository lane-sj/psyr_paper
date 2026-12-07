################################################################################
#######       planned analysis code blocks for PsyR tutorial paper        ######
#######                    Sadie Lane, Nov 2026                           ######
################################################################################

library(afex)
library(emmeans)
devtools::load_all()
library(tidyverse)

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

# second block conts and output -------------------------------------------

# Group contrasts, entered in mean-difference scaling.
btwn_conts <- list(
  "TS - Control" = c(-1, 0, 1),
  "TS - ST~Control" = c(-.5, -.5, 1),
  "ST - Control" = c(0, -1, 1)
)

# Session contrasts, also in mean-difference scaling.
wthn_conts <- list(
  "Pre-practice - Any" = c(1, -.5, -.5)
)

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

# third block -------------------------------------------------------------
all_fx <- list(btwn_out, wthn_out, int_out)

ph_sci <- PsyR::psyci(
  model = mod,
  contrast_tables = all_fx,
  method = "ph"
)


flex_out <- ph_sci |>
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
  select(Group, Session, estimate:SE, F_value, F_crit, p_adj, lower, upper)
flex_out[1, 2] <- NA
flex_out[2, 2] <- NA
flex_out[3, 1] <- NA
flex_out[4, 1] <- NA

flextable::flextable(flex_out)

flex_out <- flex_out |>
  slice()

my_table <- flex_out |>
  flextable() |>
  width(j = 1:2, width = 3, unit = "cm") |>
  fontsize(j = 1:9, size = 10) |>
  bold(i = c(, ))

save_as_image(my_table, path = "psyr_fig3.png", expand = 10, res = 200)
