# Question 3(c): power along drifting alternatives theta_n = h / n^r,
# h = 0.5, r in {1/4, 1/2, 1}, for the UMP test of 3(a).
#
#   Exact power:  pi_n(theta_n) = Phi(sqrt(n) * h / n^r - z_{0.95})
#                               = Phi(h * n^(1/2 - r) - z_{0.95})
#   Limit as n -> infinity:
#     r = 1/4:  h * n^(1/4) -> infinity     => power -> 1
#     r = 1/2:  h * n^0 = h                 => power -> Phi(h - z_{0.95})
#     r = 1:    h * n^(-1/2) -> 0           => power -> Phi(-z_{0.95}) = alpha

source("code/00_setup.R")
set.seed(SEED)

R = 1000
alpha = 0.05
z_crit = qnorm(1 - alpha)
h = 0.5
r_grid = c(1 / 4, 1 / 2, 1)
n_grid = c(1, 25, 100, 400, 1600)

power_exact = function(n, r) pnorm(h * n^(1 / 2 - r) - z_crit)

power_limit = function(r) {
  case_when(
    r < 1 / 2 ~ 1,
    r == 1 / 2 ~ pnorm(h - z_crit),
    r > 1 / 2 ~ alpha
  )
}

r_label = function(r) {
  factor(
    case_when(r == 1 / 4 ~ "r = 1/4", r == 1 / 2 ~ "r = 1/2", r == 1 ~ "r = 1"),
    levels = c("r = 1/4", "r = 1/2", "r = 1")
  )
}

simulate_cell = function(n, r) {
  theta_n = h / n^r
  y = matrix(rnorm(R * n, mean = theta_n, sd = 1), nrow = R, ncol = n)
  reject = sqrt(n) * rowMeans(y) > z_crit
  tibble(n = n, r = r, theta_n = theta_n, simulated = mean(reject))
}

results = expand_grid(r = r_grid, n = n_grid) |>
  pmap(simulate_cell) |>
  list_rbind() |>
  mutate(
    exact = power_exact(n, r),
    limit = power_limit(r),
    mc_se = sqrt(exact * (1 - exact) / R)
  )

write_csv(results, file.path(tab_dir, "q3c_local_power.csv"))

# Exact power on a fine log-spaced grid, and the limits
exact_curves = expand_grid(r = r_grid, n = 10^seq(0, log10(1600), length.out = 300)) |>
  mutate(exact = power_exact(n, r))

limits = tibble(r = r_grid, limit = power_limit(r))

r_colours = c("r = 1/4" = "#2ca02c", "r = 1/2" = "#1f77b4", "r = 1" = "#d62728")

fig = ggplot() +
  geom_hline(
    data = limits,
    aes(yintercept = limit, colour = r_label(r)),
    linetype = "dashed",
    linewidth = 0.4
  ) +
  geom_line(data = exact_curves, aes(n, exact, colour = r_label(r))) +
  geom_point(data = results, aes(n, simulated, colour = r_label(r), shape = r_label(r)), size = 2.2) +
  scale_x_log10(breaks = n_grid) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2)) +
  scale_colour_manual(values = r_colours) +
  labs(
    x = "n (log scale)",
    y = "Rejection frequency",
    colour = NULL,
    shape = NULL,
    caption = sprintf(
      "Points: simulated, R = %d. Solid: exact power. Dashed: limit as n grows. h = %.1f. Seed = %d.",
      R, h, SEED
    )
  )

save_fig(fig, "q3c_local_power.pdf")

results |>
  mutate(across(c(theta_n, exact, limit, mc_se), \(x) round(x, 4))) |>
  print(n = Inf)
