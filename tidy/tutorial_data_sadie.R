#get data into rt cost form as in tut
library(tidyverse)

df <- read_csv(
  "multitasking_simulated.csv",
  na = c("", "NA")
)


costs <- df |>
  mutate(
    Group = factor(
      group,
      levels = c("Active control", "Similar-task", "Task-specific")
    ),
    Session = factor(
      session,
      levels = c("Pre", "Post", "Follow-up")
    ),
  ) |>
  select(id, Group, Session, condition, rt) |>
  pivot_wider(
    names_from = condition,
    values_from = rt
  ) |>
  mutate(
    cost = Multitask - Single
  )

write_csv(costs, file = "C:/Users/Sadie/PsyR/psyr_paper/dat/costs.csv")
