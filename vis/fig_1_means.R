################################################################################
#########        Script for producing line graph of b x (w) data       #########
#########                   Sadie Joyce Lane, UNSW                     #########
################################################################################

rm(list=ls())
library(tidyverse)
library(paletteer)
library(ggdist)
library(ggpp)

setwd("C:/Users/Sadie/PsyR/psyr_paper/vis")
source("plot_style.R")

setwd("C:/Users/Sadie/PsyR/psyr_paper/dat")

costs <- read_csv(
  "costs.csv",
  na = c("", "NA")
)

# tidy --------------------------------------------------------------------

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

# pallettes ---------------------------------------------------------------

pal_fill <- c("#D9A64890", "#4887D990", "#D948A990")
pal_colour <- c("#D9A648FF", "#4887D9FF", "#D948A9FF")

# plot --------------------------------------------------------------------

costs |>
  ggplot(aes(x = Session, y = cost)) +
  stat_summary(
    fun = mean, geom = "line", linewidth = 1.2,
    aes(group = Group, colour = Group)
  ) +
  stat_summary(
    fun = mean, geom = "point", size = 4, stroke = 1.1,
    aes(group = Group, colour = Group, fill = Group, shape = Group)
  ) +
  stat_summary(
    geom = "errorbar", fun.data = mean_se, width = 0.05, linewidth = 1.3,
    alpha = 0.7, aes(group = Group, colour = Group)
  ) +
  scale_fill_manual(values = pal_fill) +
  scale_colour_manual(values = pal_colour) +
  scale_shape_manual(values = c(
    "Task-specific" = 21,
    "Similar-task" = 23,
    "Active control" = 24
    )
  ) +
  coord_cartesian(ylim = c(0, 300), ) +
  plot_style() +
  theme(
    axis.title = element_text(face = "bold"),
    axis.title.x = element_blank(),
    axis.text.x = element_text(margin = margin (t = 10)),
    axis.title.y = element_text(margin = margin (r = 15)),
    axis.line = element_line(colour = "grey"),
    axis.ticks = element_line(colour = "grey"),
    strip.background = element_rect(fill = "white", color = "white", linewidth = 0.5),
    legend.position = c(0.2, 0.2)
  ) +
  labs(
    y = "Multitasking Cost (ms)"
  )


ggsave(
  "fig1_psyr_paper.png",
  path = ("C:/Users/Sadie/PsyR/psyr_paper/vis/plots"),
  width = 7,
  height = 4,
)

ggsave(
  "fig1_psyr_paper.svg",
  path = ("C:/Users/Sadie/PsyR/psyr_paper/vis/plots"),
  width = 7,
  height = 4,
)

ggsave(
  "fig1_psyr_paper.pdf",
  path = ("C:/Users/Sadie/PsyR/psyr_paper/vis/plots"),
  width = 7,
  height = 4,
)

