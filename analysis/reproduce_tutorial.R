# Reproduce the analyses reported in the PsyR tutorial paper.

library(afex)
library(emmeans)
library(PsyR)
library(dplyr)
library(tidyr)

afex_options(emmeans_model = "multivariate")

# Set factor levels in the same order used by the contrast coefficients.
dat <- read.csv("data/multitasking_tutorial_candidate.csv")
dat$group <- factor(
  dat$group,
  levels = c("Task-specific", "Similar-task", "Active control")
)
dat$session <- factor(
  dat$session,
  levels = c("Pre", "Post", "Follow-up")
)
dat$condition <- factor(dat$condition, levels = c("Single", "Multitask"))

# Calculate each participant's multitasking cost.
costs <- dat |>
  pivot_wider(names_from = condition, values_from = rt) |>
  mutate(cost = Multitask - Single)

# Fit the 3 Group by 3 Session mixed model.
mod <- aov_ez(
  id = "id",
  dv = "cost",
  data = costs,
  between = "group",
  within = "session",
  anova_table = list(correction = "none", es = "none")
)

raw_between <- list(
  "TS - ST" = c(1, -1, 0),
  "Practice - Control" = c(1, 1, -2)
)
raw_within <- list(
  "Pre - Post" = c(1, -1, 0),
  "Pre - Follow-up" = c(1, 0, -1)
)

# Scale coefficients so their positive and negative parts sum to +1 and -1.
between_contrasts <- rescale_contrasts(
  raw_between,
  mode = "mean_difference"
)
stopifnot(isTRUE(all.equal(
  unname(between_contrasts[["Practice - Control"]]),
  c(.5, .5, -1)
)))

within_contrasts <- rescale_contrasts(
  raw_within,
  mode = "mean_difference"
)

emm_between <- emmeans(mod, "group")
emm_within <- emmeans(mod, "session")
emm_interaction <- emmeans(mod, c("group", "session"))

between_tests <- contrast(emm_between, between_contrasts)
within_tests <- contrast(emm_within, within_contrasts)
interaction_tests <- contrast(
  emm_interaction,
  interaction = list(between_contrasts, within_contrasts)
)

# Select Pre and cross it with the two group contrasts.
baseline_tests <- contrast(
  emm_interaction,
  interaction = list(
    between_contrasts,
    list("Pre*" = c(1, 0, 0))
  )
)

# Pool the two baseline rows and all 2 x 2 product rows into one family.
planned_bonferroni <- psyci(
  model = mod,
  contrast_tables = list(baseline_tests, interaction_tests),
  method = "bf",
  alpha = .05,
  family_group = c("planned", "planned")
)
planned_bonferroni

# Regression checks for the manuscript's six-member planned family.
planned_rows <- bind_rows(lapply(planned_bonferroni, as.data.frame))
stopifnot(
  nrow(planned_rows) == 6L,
  identical(unique(planned_rows$df), 147),
  isTRUE(all.equal(unique(planned_rows$cc), 2.674432, tolerance = 5e-7)),
  identical(
    planned_rows$lower > 0 | planned_rows$upper < 0,
    planned_rows$psyr_p_value < .05
  )
)

# Sensitivity analyses use the same six raw tests. Bonferroni remains primary.
planned_unadjusted <- bind_rows(
  as.data.frame(summary(baseline_tests)),
  as.data.frame(summary(interaction_tests))
) |>
  mutate(
    p_holm = p.adjust(p.value, method = "holm"),
    p_sidak = pmin(1, 1 - (1 - p.value)^6),
    p_protected_unadjusted = p.value
  )
planned_unadjusted

# Define the data-dependent marginal contrasts used in the post-hoc tutorial.
posthoc_group_contrasts <- rescale_contrasts(
  list(
    "TS - mean(ST, Control)" = c(2, -1, -1),
    "ST - Control" = c(0, 1, -1)
  ),
  mode = "mean_difference"
)
posthoc_session_contrasts <- rescale_contrasts(
  list(
    "Pre - mean(Post, Follow-up)" = c(2, -1, -1),
    "Post - Follow-up" = c(0, 1, -1)
  ),
  mode = "mean_difference"
)

posthoc_between_tests <- contrast(emm_between, posthoc_group_contrasts)
posthoc_within_tests <- contrast(emm_within, posthoc_session_contrasts)

# PsyR uses Scheffe for the complete marginal Group contrast space, Hotelling
# T-squared for the complete marginal Session contrast space, and Roy's GCR for
# the between x within product space. Each table is a separate family here.
posthoc <- psyci(
  model = mod,
  contrast_tables = list(
    posthoc_between_tests,
    posthoc_within_tests,
    interaction_tests
  ),
  method = "ph",
  family_list = list("b", "w", "bw"),
  alpha = .05
)
posthoc

stopifnot(
  isTRUE(all.equal(unique(posthoc[[1]]$cc), 2.472901394, tolerance = 5e-9)),
  isTRUE(all.equal(unique(posthoc[[2]]$cc), 2.481530146, tolerance = 5e-9)),
  isTRUE(all.equal(
    attr(posthoc, "scale_info")$divisor,
    101.118923463396,
    tolerance = 5e-10
  )),
  identical(
    lapply(posthoc[1:2], function(x) x$lower > 0 | x$upper < 0),
    lapply(posthoc[1:2], function(x) x$psyr_p_value < .05)
  )
)

# The emmeans p.value column is retained for provenance. Interpret PsyR's
# lower/upper limits and psyr_p_value together because they use the same
# reference distribution.
posthoc[[3]][, c(
  "group_custom", "session_custom", "estimate", "SE", "df", "cc",
  "lower", "upper", "psyr_p_value"
)]

# Simple effects are still mixed-family contrasts because the group comparison
# is conditioned on a selected level of the within-subject factor.
session_selectors <- list(
  "Pre*" = c(1, 0, 0),
  "Post*" = c(0, 1, 0),
  "Follow-up*" = c(0, 0, 1)
)
simple_group_tests <- contrast(
  emm_interaction,
  interaction = list(between_contrasts, session_selectors)
)
psyci(
  model = mod,
  contrast_tables = list(simple_group_tests),
  method = "bf",
  alpha = .05
)
