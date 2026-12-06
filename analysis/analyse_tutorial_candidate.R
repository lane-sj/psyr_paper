# Reproduce the planned and post-hoc analyses for the candidate tutorial data.

library(afex)
library(emmeans)
library(PsyR)
library(dplyr)
library(tidyr)

afex_options(emmeans_model = "multivariate")

dat <- read.csv("data/multitasking_tutorial_candidate.csv")
# Set factor levels in the same order used by the contrast coefficients.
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
cell_emmeans <- emmeans(mod, c("group", "session"))

product_contrast <- function(group_weights, session_weights) {
  as.vector(outer(group_weights, session_weights))
}

# Planned family -----------------------------------------------------------

# Put all component contrasts on the mean-difference scale. The second raw
# group vector is deliberately supplied as c(1, 1, -2): rescaling makes its
# positive coefficients sum to +1 and its negative coefficients sum to -1.
planned_between <- rescale_contrasts(
  list(
    "TS - ST" = c(1, -1, 0),
    "Practice - Control" = c(1, 1, -2)
  ),
  mode = "mean_difference"
)
stopifnot(isTRUE(all.equal(
  unname(planned_between[["Practice - Control"]]),
  c(.5, .5, -1)
)))

planned_within <- rescale_contrasts(
  list(
    "Pre - Post" = c(1, -1, 0),
    "Pre - Follow-up" = c(1, 0, -1)
  ),
  mode = "mean_difference"
)

# Cross both group contrasts with both session contrasts to create all 2 x 2
# planned product contrasts.
planned_products <- contrast(
  cell_emmeans,
  interaction = list(planned_between, planned_within)
)

# Select Pre, then cross that selector with the two genuine group contrasts.
planned_baselines <- contrast(
  cell_emmeans,
  interaction = list(
    planned_between,
    list("Pre*" = c(1, 0, 0))
  )
)

# Pool the two baseline rows and four product rows into one protected family.
planned_sci <- psyci(
  model = mod,
  contrast_tables = list(planned_baselines, planned_products),
  method = "bf",
  alpha = .05,
  family_group = c("planned", "planned")
)

extract_planned_results <- function(table) {
  as.data.frame(table) |>
    transmute(
      contrast = if_else(
        session_custom == "Pre*",
        paste(group_custom, "at Pre"),
        paste(group_custom, "x", session_custom)
      ),
      estimate,
      SE,
      df,
      cc,
      lower,
      upper,
      p.value,
      psyr_p_value,
      excludes_zero = lower > 0 | upper < 0
    )
}

planned_order <- c(
  "TS - ST x Pre - Post",
  "TS - ST x Pre - Follow-up",
  "Practice - Control x Pre - Post",
  "Practice - Control x Pre - Follow-up",
  "TS - ST at Pre",
  "Practice - Control at Pre"
)
planned_family_table <- bind_rows(lapply(
  planned_sci,
  extract_planned_results
)) |>
  mutate(contrast = factor(contrast, levels = planned_order)) |>
  arrange(contrast) |>
  mutate(contrast = as.character(contrast))

stopifnot(
  nrow(planned_family_table) == 6L,
  identical(unique(planned_family_table$df), 147),
  isTRUE(all.equal(
    unique(planned_family_table$cc),
    2.674432,
    tolerance = 5e-7
  )),
  identical(
    planned_family_table$excludes_zero,
    planned_family_table$psyr_p_value < .05
  ),
  identical(
    planned_family_table$contrast[planned_family_table$excludes_zero],
    planned_order[1:3]
  )
)

# Regression check for PsyR's selector filtering: a standalone all-groups-at-
# Pre selector is removed, while the two completed group-at-Pre contrasts and
# four products remain in a six-member Bonferroni family.
baselines_with_selector <- contrast(
  cell_emmeans,
  interaction = list(
    c(planned_between, list("All groups*" = c(1, 1, 1))),
    list("Pre*" = c(1, 0, 0))
  )
)
selector_check <- psyci(
  model = mod,
  contrast_tables = list(baselines_with_selector, planned_products),
  method = "bf",
  alpha = .05,
  family_group = c("planned", "planned"),
  family_list = list("bw", "bw"),
  family_check = "none"
)
dropped_selectors <- attr(
  selector_check[[1L]],
  "psyr_dropped_noncontrasts"
)
stopifnot(
  nrow(dropped_selectors) == 1L,
  grepl("All groups.*Pre", dropped_selectors$label),
  identical(unname(vapply(selector_check, nrow, integer(1))), c(2L, 4L)),
  all(vapply(
    selector_check,
    function(x) identical(attr(x, "psyr_family_size"), 6L),
    logical(1)
  ))
)

# Post-hoc marginal families ----------------------------------------------

posthoc_group_coefficients <- rescale_contrasts(
  list(
    "TS - mean(ST, Control)" = c(2, -1, -1),
    "ST - Control" = c(0, 1, -1)
  ),
  mode = "mean_difference"
)
posthoc_session_coefficients <- rescale_contrasts(
  list(
    "Pre - mean(Post, Follow-up)" = c(2, -1, -1),
    "Post - Follow-up" = c(0, 1, -1)
  ),
  mode = "mean_difference"
)

posthoc_between_tests <- contrast(
  emmeans(mod, "group"),
  posthoc_group_coefficients
)
posthoc_within_tests <- contrast(
  emmeans(mod, "session"),
  posthoc_session_coefficients
)

posthoc_between_sci <- psyci(
  model = mod,
  contrast_tables = posthoc_between_tests,
  method = "ph",
  family_list = "b",
  alpha = .05
)
posthoc_within_sci <- psyci(
  model = mod,
  contrast_tables = posthoc_within_tests,
  method = "ph",
  family_list = "w",
  alpha = .05
)

extract_marginal_posthoc <- function(result, family) {
  raw <- as.data.frame(result[[1L]])
  standardised <- as.data.frame(attr(result, "scaled_tables")[[1L]])
  data.frame(
    family = family,
    contrast = raw$contrast,
    estimate = raw$estimate,
    SE = raw$SE,
    df = raw$df,
    cc = raw$cc,
    lower = raw$lower,
    upper = raw$upper,
    p.value = raw$p.value,
    psyr_p_value = raw$psyr_p_value,
    standardised_estimate = standardised$estimate,
    standardised_SE = standardised$SE,
    standardised_lower = standardised$lower,
    standardised_upper = standardised$upper,
    excludes_zero = raw$lower > 0 | raw$upper < 0
  )
}

posthoc_marginal_table <- bind_rows(
  extract_marginal_posthoc(posthoc_between_sci, "between"),
  extract_marginal_posthoc(posthoc_within_sci, "within")
)
posthoc_scale <- attr(posthoc_between_sci, "scale_info")$divisor

stopifnot(
  nrow(posthoc_marginal_table) == 4L,
  identical(unique(posthoc_marginal_table$df), 147),
  isTRUE(all.equal(
    unique(posthoc_marginal_table$cc[posthoc_marginal_table$family == "between"]),
    2.472901394,
    tolerance = 5e-9
  )),
  isTRUE(all.equal(
    unique(posthoc_marginal_table$cc[posthoc_marginal_table$family == "within"]),
    2.481530146,
    tolerance = 5e-9
  )),
  isTRUE(all.equal(posthoc_scale, 101.118923463396, tolerance = 5e-10)),
  identical(
    posthoc_marginal_table$excludes_zero,
    posthoc_marginal_table$psyr_p_value < .05
  )
)

# Post-hoc all-factorial family -------------------------------------------
#
# The requested group comparisons averaged over Post and Follow-up are B(W)
# subset effects. The requested session comparisons averaged over the two
# practice groups are W(B) subset effects. Because both types are present,
# together with product interactions and simple effects, Bird's coherent
# unrestricted analysis is one all-factorial family. It combines the three
# conventional B, W, and BW families.
posthoc_tests <- contrast(
  cell_emmeans,
  list(
    "Between | later: TS - mean(ST, Control)" =
      product_contrast(c(1, -.5, -.5), c(0, .5, .5)),
    "Between | later: ST - Control" =
      product_contrast(c(0, 1, -1), c(0, .5, .5)),
    "Within | practice: Pre - mean(Post, Follow-up)" =
      product_contrast(c(.5, .5, 0), c(1, -.5, -.5)),
    "Within | practice: Post - Follow-up" =
      product_contrast(c(.5, .5, 0), c(0, 1, -1)),
    "Interaction: TS - mean(ST, Control) x Pre - mean(Post, Follow-up)" =
      product_contrast(c(1, -.5, -.5), c(1, -.5, -.5)),
    "Interaction: ST - Control x Pre - mean(Post, Follow-up)" =
      product_contrast(c(0, 1, -1), c(1, -.5, -.5)),
    "Simple between at Follow-up: TS - mean(ST, Control)" =
      product_contrast(c(1, -.5, -.5), c(0, 0, 1)),
    "Simple between at Follow-up: ST - Control" =
      product_contrast(c(0, 1, -1), c(0, 0, 1))
  )
)

posthoc_alpha <- 1 - (1 - .05)^3
posthoc <- psyci(
  model = mod,
  contrast_tables = posthoc_tests,
  method = "ph",
  family_list = "bw",
  alpha = posthoc_alpha,
  independent = FALSE,
  nu1 = 3,
  family_check = "none"
)

posthoc_table <- as.data.frame(posthoc[[1]])
posthoc_table$conceptual_set <- c(
  "between subset", "between subset",
  "within subset", "within subset",
  "interaction", "interaction",
  "simple effect", "simple effect"
)
# PsyR's GCR p-value is the smallest all-family theta. Inverting the combined
# theta gives an adjusted p-value on the conventional per-family .05 scale.
posthoc_table$adjusted_p_value <-
  1 - (1 - posthoc_table$psyr_p_value)^(1 / 3)
posthoc_table$significant <-
  posthoc_table$lower > 0 | posthoc_table$upper < 0

cell_means <- costs |>
  group_by(group, session) |>
  summarise(
    mean = mean(cost),
    SE = sd(cost) / sqrt(n()),
    lower = mean - qt(.975, df = n() - 1) * SE,
    upper = mean + qt(.975, df = n() - 1) * SE,
    .groups = "drop"
  )

draw_planned_output_figure <- function(results) {
  grid::grid.newpage()
  grid::grid.rect(gp = grid::gpar(fill = "white", col = NA))

  grid::grid.text(
    "Reading the six planned Bonferroni results",
    x = .035,
    y = .955,
    just = c("left", "centre"),
    gp = grid::gpar(fontsize = 17, fontface = "bold", col = "#17324D")
  )
  grid::grid.text(
    sprintf(
      "Raw-score effects (ms); one protected family, K = %d, df = %d, cc = %.2f",
      nrow(results), unique(results$df), unique(results$cc)
    ),
    x = .035,
    y = .91,
    just = c("left", "centre"),
    gp = grid::gpar(fontsize = 9.5, col = "#4B5563")
  )

  display <- data.frame(
    Contrast = sub(" x ", "\nx ", results$contrast, fixed = TRUE),
    `Estimate [1]` = sprintf("%.2f", results$estimate),
    SE = sprintf("%.2f", results$SE),
    df = sprintf("%d", as.integer(results$df)),
    cc = sprintf("%.2f", results$cc),
    `Lower [2]` = sprintf("%.2f", results$lower),
    `Upper [2]` = sprintf("%.2f", results$upper),
    `psyr_p_value [3]` = ifelse(
      results$psyr_p_value < .001,
      "<.001",
      sprintf("%.3f", results$psyr_p_value)
    ),
    check.names = FALSE
  )

  left <- .035
  total_width <- .93
  widths <- c(.315, .105, .075, .055, .105, .085, .085, .175)
  widths <- widths / sum(widths) * total_width
  edges <- c(left, left + cumsum(widths))
  centres <- edges[-length(edges)] + widths / 2
  header_y <- .84
  header_height <- .075
  row_height <- .072

  for (column in seq_along(widths)) {
    grid::grid.rect(
      x = centres[column],
      y = header_y,
      width = widths[column],
      height = header_height,
      gp = grid::gpar(fill = "#17324D", col = "white", lwd = .7)
    )
    grid::grid.text(
      names(display)[column],
      x = if (column == 1L) edges[column] + .008 else centres[column],
      y = header_y,
      just = if (column == 1L) c("left", "centre") else "centre",
      gp = grid::gpar(fontsize = 7.9, fontface = "bold", col = "white")
    )
  }

  for (row in seq_len(nrow(display))) {
    row_y <- header_y - header_height / 2 - (row - .5) * row_height
    fill <- if (results$excludes_zero[row]) {
      "#DCEEF8"
    } else if (row %% 2L == 0L) {
      "#F3F4F6"
    } else {
      "#FAFAFA"
    }
    for (column in seq_along(widths)) {
      grid::grid.rect(
        x = centres[column],
        y = row_y,
        width = widths[column],
        height = row_height,
        gp = grid::gpar(fill = fill, col = "#D1D5DB", lwd = .55)
      )
      grid::grid.text(
        display[row, column],
        x = if (column == 1L) edges[column] + .008 else centres[column],
        y = row_y,
        just = if (column == 1L) c("left", "centre") else "centre",
        gp = grid::gpar(
          fontsize = if (column == 1L) 7.7 else 7.8,
          fontface = if (results$excludes_zero[row]) "bold" else "plain",
          col = "#111827"
        )
      )
    }
  }

  annotations <- list(
    list(
      number = "1",
      title = "Read the estimate",
      text = paste(
        "For a product contrast, the estimate is the difference between",
        "two group changes. Baseline rows compare groups at Pre."
      )
    ),
    list(
      number = "2",
      title = "Check the SCI against zero",
      text = paste(
        "Lower and upper are the simultaneous limits. Shaded rows exclude",
        "zero; containing zero does not establish equality."
      )
    ),
    list(
      number = "3",
      title = "Pair the interval with PsyR's p value",
      text = paste(
        "Use psyr_p_value with the SCI. Both use the same Bonferroni",
        "procedure, so their .05 decisions agree."
      )
    )
  )
  box_width <- .29
  box_centres <- c(.18, .50, .82)
  box_y <- .145
  box_height <- .205

  for (index in seq_along(annotations)) {
    note <- annotations[[index]]
    grid::grid.roundrect(
      x = box_centres[index],
      y = box_y,
      width = box_width,
      height = box_height,
      r = grid::unit(.025, "snpc"),
      gp = grid::gpar(fill = "#F8FAFC", col = "#9CA3AF", lwd = .8)
    )
    grid::grid.circle(
      x = box_centres[index] - box_width / 2 + .035,
      y = box_y + .055,
      r = grid::unit(.014, "snpc"),
      gp = grid::gpar(fill = "#2C7FB8", col = NA)
    )
    grid::grid.text(
      note$number,
      x = box_centres[index] - box_width / 2 + .035,
      y = box_y + .055,
      gp = grid::gpar(fontsize = 8.5, fontface = "bold", col = "white")
    )
    grid::grid.text(
      note$title,
      x = box_centres[index] - box_width / 2 + .06,
      y = box_y + .055,
      just = c("left", "centre"),
      gp = grid::gpar(fontsize = 8.3, fontface = "bold", col = "#17324D")
    )
    wrapped <- paste(strwrap(note$text, width = 43), collapse = "\n")
    grid::grid.text(
      wrapped,
      x = box_centres[index] - box_width / 2 + .018,
      y = box_y - .005,
      just = c("left", "top"),
      gp = grid::gpar(fontsize = 7.7, lineheight = 1.15, col = "#374151")
    )
  }
}

save_planned_output_figure <- function(results, path, format) {
  if (format == "pdf") {
    grDevices::pdf(path, width = 8.1, height = 5.7, useDingbats = FALSE)
  } else {
    grDevices::png(path, width = 2430, height = 1710, res = 300)
  }
  draw_planned_output_figure(results)
  invisible(grDevices::dev.off())
}

write.csv(
  cell_means,
  "data/tutorial_candidate_cell_means.csv",
  row.names = FALSE
)
write.csv(
  planned_family_table,
  "data/tutorial_candidate_planned_results.csv",
  row.names = FALSE
)
write.csv(
  posthoc_table,
  "data/tutorial_candidate_posthoc_results.csv",
  row.names = FALSE
)
write.csv(
  posthoc_marginal_table,
  "data/tutorial_candidate_posthoc_marginal_results.csv",
  row.names = FALSE
)
archived_planned_results <- read.csv(
  "data/tutorial_candidate_planned_results.csv",
  check.names = FALSE
)
save_planned_output_figure(
  archived_planned_results,
  "figures/tutorial_planned_results.pdf",
  "pdf"
)
save_planned_output_figure(
  archived_planned_results,
  "figures/tutorial_planned_results.png",
  "png"
)

cat("\nCELL MEANS\n")
print(cell_means)
cat("\nPLANNED FAMILY\n")
print(planned_family_table)
cat("\nPOST-HOC MARGINAL FAMILIES\n")
print(posthoc_marginal_table)
cat("\nPOST-HOC ALL-FACTORIAL FAMILY\n")
print(posthoc_table)
