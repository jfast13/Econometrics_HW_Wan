# Question 2(d): simulated vs exact power of the randomized UMP test phi*
# and the nonrandomized test phi-dagger.
#
#   phi*(T)  = 1 if T = 0, 0.3 if T = 1, 0 if T >= 2   (exact size 0.1)
#   phi†(T)  = 1 if T = 0                               (size 1/16)
#
# Both tests are applied to the same simulated samples. The randomization
# in phi* uses one extra uniform draw U per sample: reject if T = 0, or
# if T = 1 and U < 0.3.

source("code/00_setup.R")
set.seed(SEED)

R = 5000
R_small = 500 # first R_small samples, used to compare a smaller R on the same draws
n_obs = 4
gamma = 0.3
p_grid = round(seq(0.20, 0.80, by = 0.05), 2)

power_star = function(p) 2.2 * p^4 - 1.2 * p^5
power_dagger = function(p) p^4

simulate_p = function(p) {
  # rgeom() counts failures before the first success, matching P(Y = y) = p(1-p)^y
  y = matrix(rgeom(R * n_obs, prob = p), nrow = R, ncol = n_obs)
  t_stat = rowSums(y)
  u = runif(R)

  reject_star = t_stat == 0 | (t_stat == 1 & u < gamma)
  reject_dagger = t_stat == 0

  first = seq_len(R_small)

  tibble(
    p = p,
    test = c("phi_star", "phi_dagger"),
    simulated = c(mean(reject_star), mean(reject_dagger)),
    simulated_first = c(mean(reject_star[first]), mean(reject_dagger[first]))
  )
}

results = map(p_grid, simulate_p) |>
  list_rbind() |>
  mutate(
    exact = if_else(test == "phi_star", power_star(p), power_dagger(p)),
    mc_se = sqrt(exact * (1 - exact) / R),
    error = simulated - exact,
    error_first = simulated_first - exact,
    first_closer = abs(error_first) < abs(error)
  )

write_csv(results, file.path(tab_dir, "q2d_power.csv"))

# Exact curves on a fine grid for plotting
exact_curves = tibble(p = seq(0.2, 0.8, by = 0.005)) |>
  mutate(phi_star = power_star(p), phi_dagger = power_dagger(p)) |>
  pivot_longer(-p, names_to = "test", values_to = "exact")

test_breaks = c("phi_star", "phi_dagger")
test_labels = expression("Randomized UMP test " * phi^"*", "Nonrandomized test (reject iff T = 0)")

fig = ggplot() +
  geom_vline(xintercept = 0.5, linetype = "dotted", colour = "grey50") +
  geom_hline(yintercept = 0.1, linetype = "dotted", colour = "grey50") +
  geom_line(data = exact_curves, aes(p, exact, colour = test)) +
  geom_point(data = results, aes(p, simulated, colour = test, shape = test), size = 2) +
  scale_colour_manual(values = c(phi_star = "#1f77b4", phi_dagger = "#d62728"), breaks = test_breaks, labels = test_labels) +
  scale_shape_manual(values = c(phi_star = 16, phi_dagger = 17), breaks = test_breaks, labels = test_labels) +
  scale_x_continuous(breaks = p_grid[c(TRUE, FALSE)]) +
  labs(
    x = "p",
    y = "Rejection frequency",
    colour = NULL,
    shape = NULL,
    caption = sprintf("Points: simulated, R = %d. Lines: exact power. Seed = %d.", R, SEED)
  )

save_fig(fig, "q2d_power.pdf")

results |>
  mutate(across(c(simulated, simulated_first, exact, mc_se, error, error_first), \(x) round(x, 4))) |>
  print(n = Inf, width = Inf)

# Gap between the two tests on the same samples, and how often the
# first R_small samples land closer to the truth than all R samples.
results |>
  select(p, test, simulated, exact) |>
  pivot_wider(names_from = test, values_from = c(simulated, exact)) |>
  mutate(
    gap_simulated = simulated_phi_star - simulated_phi_dagger,
    gap_exact = exact_phi_star - exact_phi_dagger
  ) |>
  select(p, gap_simulated, gap_exact) |>
  print(n = Inf)

cat("Cells (out of", nrow(results), ") where the first", R_small, "samples are closer than all", R, ":",
    sum(results$first_closer), "\n")
cat("Rows with |error| > 2 MC SE:", sum(abs(results$error) > 2 * results$mc_se), "\n")
