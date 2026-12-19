# Question 3(b): simulated vs exact power of the UMP test for
# H0: theta <= 0 vs H1: theta > 0 with Y_1, ..., Y_n iid N(theta, 1).
#
#   UMP test:     reject iff sqrt(n) * Ybar > z_{0.95}
#   Exact power:  pi_n(theta) = Phi(sqrt(n) * theta - z_{0.95})
#
# Figure 1: simulated (R = 1000) and exact power for n in {1, 25, 100}.
# Figure 2: n = 25, rejection frequencies from the first 10 and all 1000
#           repetitions of the same simulated samples, with exact power.

source("code/00_setup.R")
set.seed(SEED)

R = 1000
R_small = 10
alpha = 0.05
z_crit = qnorm(1 - alpha)
n_grid = c(1, 25, 100)
theta_grid = round(seq(0, 1, by = 0.1), 1)

power_exact = function(theta, n) pnorm(sqrt(n) * theta - z_crit)

simulate_cell = function(n, theta) {
  y = matrix(rnorm(R * n, mean = theta, sd = 1), nrow = R, ncol = n)
  reject = sqrt(n) * rowMeans(y) > z_crit

  tibble(
    n = n,
    theta = theta,
    sim_R1000 = mean(reject),
    sim_R10 = mean(reject[seq_len(R_small)])
  )
}

results = expand_grid(n = n_grid, theta = theta_grid) |>
  pmap(simulate_cell) |>
  list_rbind() |>
  mutate(
    exact = power_exact(theta, n),
    mc_se_R1000 = sqrt(exact * (1 - exact) / R),
    mc_se_R10 = sqrt(exact * (1 - exact) / R_small)
  )

write_csv(results, file.path(tab_dir, "q3b_power.csv"))

# Figure 1: power curves for the three sample sizes -------------------------
exact_curves = expand_grid(n = n_grid, theta = seq(0, 1, by = 0.005)) |>
  mutate(exact = power_exact(theta, n))

n_lab = \(n) factor(paste0("n = ", n), levels = paste0("n = ", n_grid))

fig_power = ggplot() +
  geom_hline(yintercept = alpha, linetype = "dotted", colour = "grey50") +
  geom_line(data = exact_curves, aes(theta, exact, colour = n_lab(n))) +
  geom_point(data = results, aes(theta, sim_R1000, colour = n_lab(n), shape = n_lab(n)), size = 2) +
  scale_colour_manual(values = c("#d62728", "#1f77b4", "#2ca02c")) +
  scale_x_continuous(breaks = theta_grid) +
  labs(
    x = expression(theta),
    y = "Rejection frequency",
    colour = NULL,
    shape = NULL,
    caption = sprintf("Points: simulated, R = %d. Lines: exact power. Seed = %d.", R, SEED)
  )

save_fig(fig_power, "q3b_power.pdf")

# Figure 2: n = 25, first 10 vs all 1000 repetitions ------------------------
series_breaks = c("sim_R10", "sim_R1000")
series_labels = c(
  sim_R10 = sprintf("Simulated, first %d repetitions", R_small),
  sim_R1000 = sprintf("Simulated, all %d repetitions", R)
)

results_n25 = results |>
  filter(n == 25) |>
  pivot_longer(c(sim_R10, sim_R1000), names_to = "series", values_to = "freq")

fig_n25 = ggplot() +
  geom_hline(yintercept = alpha, linetype = "dotted", colour = "grey50") +
  geom_line(data = filter(exact_curves, n == 25), aes(theta, exact), colour = "black") +
  geom_point(
    data = results_n25,
    aes(theta, freq, colour = series, shape = series),
    size = 2.2,
    position = position_dodge(width = 0.02)
  ) +
  scale_colour_manual(values = c(sim_R10 = "#ff7f0e", sim_R1000 = "#1f77b4"), breaks = series_breaks, labels = series_labels) +
  scale_shape_manual(values = c(sim_R10 = 17, sim_R1000 = 16), breaks = series_breaks, labels = series_labels) +
  scale_x_continuous(breaks = theta_grid) +
  labs(
    x = expression(theta),
    y = "Rejection frequency",
    colour = NULL,
    shape = NULL,
    caption = sprintf("n = 25. Black line: exact power. Same simulated samples in both series. Seed = %d.", SEED)
  )

save_fig(fig_n25, "q3b_n25_R10_vs_R1000.pdf")

# Console summary ------------------------------------------------------------
results |>
  mutate(
    across(c(exact, mc_se_R1000), \(x) round(x, 3)),
    z_R1000 = round((sim_R1000 - exact) / pmax(mc_se_R1000, 1e-12), 2)
  ) |>
  select(n, theta, exact, sim_R1000, sim_R10, mc_se_R1000, z_R1000) |>
  print(n = Inf)

results |>
  filter(n == 25) |>
  summarise(
    max_abs_error_R10 = max(abs(sim_R10 - exact)),
    max_abs_error_R1000 = max(abs(sim_R1000 - exact)),
    cells_where_R10_closer = sum(abs(sim_R10 - exact) < abs(sim_R1000 - exact))
  ) |>
  print()
