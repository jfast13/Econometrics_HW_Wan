
SEED = 111

fig_dir = "output/figures"
tab_dir = "output/tables"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir, recursive = TRUE, showWarnings = FALSE)

theme_set(
  theme_bw(base_size = 11) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())
)

save_fig = function(plot, name, width = 6, height = 4) {
  ggsave(file.path(fig_dir, name), plot, width = width, height = height)
}
