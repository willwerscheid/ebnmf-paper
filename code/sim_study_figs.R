source("./code/sim_functions.R")

ss1_K3 <- readRDS("./output/ss1_K3.rds")
# ss1_K4 <- readRDS("./output/ss1_K4.rds")
ss1_K6 <- readRDS("./output/ss1_K6.rds")
# ss1_K8 <- readRDS("./output/ss1_K8.rds")

ss1_K3_cw <- readRDS("./output/ss1_K3_colwise.rds")
# ss1_K4_cw <- readRDS("./output/ss1_K4_colwise.rds")
ss1_K6_cw <- readRDS("./output/ss1_K6_colwise.rds")
# ss1_K8_cw <- readRDS("./output/ss1_K8_colwise.rds")

ss2_K3 <- readRDS("./output/ss2_K3.rds")
# ss2_K4 <- readRDS("./output/ss2_K4.rds")
ss2_K6 <- readRDS("./output/ss2_K6.rds")
# ss2_K8 <- readRDS("./output/ss2_K8.rds")

ss2_K3_cw <- readRDS("./output/ss2_K3_colwise.rds")
# ss2_K4_cw <- readRDS("./output/ss2_K4_colwise.rds")
ss2_K6_cw <- readRDS("./output/ss2_K6_colwise.rds")
# ss2_K8_cw <- readRDS("./output/ss2_K8_colwise.rds")

ss3 <- readRDS("./output/ss3_K20.rds")


### Plot functions -----

filter_metric <- function(df, metric) {
  df <- df |>
    mutate(method = factor(method, levels = unique(df$method)),
           submethod = factor(submethod, levels = unique(df$submethod))) |>
    group_by(K, method, submethod, varied_n, seed) |>
    summarize(metric_val = max(metric_val * (metric_type %in% metric), na.rm = TRUE)) |>
    mutate(metric_val = coalesce(metric_val, 0)) |>
    mutate(varied_n = factor(varied_n)) |>
    group_by(K, method, submethod, varied_n) |>
    summarize(metric_val = mean(metric_val)) |>
    ungroup()
  return(df)
}

filter_scale <- function(df) {
  df |>
    mutate(method = factor(method, levels = unique(df$method)),
           submethod = factor(submethod, levels = unique(df$submethod))) |>
    group_by(K, method, submethod, varied_n, seed) |>
    filter(str_detect(metric_type, "Scale|elapsed")) |>
    filter(metric_type != "Scale4") |>
    mutate(metric_val = ifelse(str_detect(metric_type, "elapsed"), 0, metric_val)) |>
    summarize(metric_val = (1 - sum(metric_val)) / sum(metric_val)) |>
    mutate(varied_n = factor(varied_n)) |>
    group_by(K, method, submethod, varied_n) |>
    summarize(metric_val = mean(metric_val)) |>
    ungroup()
}

make_plots <- function(df, limits, transform, breaks, xlab,
                       colors = c("red4", "blue3", "white"),
                       margins = c(38, 1, 32, 40, 40),
                       fill_legend = "Cosine similarity",
                       ylabs = TRUE,
                       gradient2 = FALSE) {
  all_plots <- list()
  methods <- c("NMF", "EBNMF", "KimPark", "RcppML", "Hoyer")

  for (i in 1:length(methods)) {
    next_df <- df |>
      filter(method == methods[[i]]) |>
      mutate(submethod = fct_rev(fct_drop(submethod))) |>
      mutate(metric_val = pmax(pmin(metric_val, limits[2]), limits[1]))
    if (gradient2) {
      all_plots[[i]] <- ggplot(next_df, aes(x = varied_n, y = submethod, fill = metric_val)) +
        geom_tile() +
        scale_fill_gradient2(low = colors[1], high = colors[2], mid = colors[3], midpoint = 0,
                             limits = limits, trans = transform, breaks = breaks) +
        theme_minimal() +
        labs(x = "", y = methods[[i]], fill = fill_legend) +
        theme(plot.margin = margin(l = margins[i]),
              legend.position = "bottom") +
        facet_wrap(~K, nrow = 1)
    } else {
      all_plots[[i]] <- ggplot(next_df, aes(x = varied_n, y = submethod, fill = metric_val)) +
        geom_tile() +
        scale_fill_gradient(low = colors[1], high = colors[2],
                            limits = limits, trans = transform, breaks = breaks) +
        theme_minimal() +
        labs(x = "", y = methods[[i]], fill = fill_legend) +
        theme(plot.margin = margin(l = margins[i]),
              legend.position = "bottom") +
        facet_wrap(~K, nrow = 1)
    }
    if (methods[[i]] == "NMF") {
      all_plots[[i]] <- all_plots[[i]] +
        labs(y = "")
    } else {
      all_plots[[i]] <- all_plots[[i]] +
        theme(
          strip.background = element_blank(),
          strip.text.x = element_blank()
        )
    }
    if (!ylabs) {
      all_plots[[i]] <- all_plots[[i]] +
        labs(y = "") +
        theme(axis.text.y = element_blank())
    }
    if (i < length(methods)) {
      all_plots[[i]] <- all_plots[[i]] +
        theme(axis.text.x = element_blank())
    } else {
      all_plots[[i]] <- all_plots[[i]] +
        theme(axis.text.x = element_text(angle = 45)) +
        labs(x = xlab)
    }
  }

  legend <- get_legend(all_plots[[1]])
  for (i in 1:length(methods)) {
    all_plots[[i]] <- all_plots[[i]] +
      theme(legend.position = "none")
  }

  return(list(plots = all_plots, legend = legend))
}


### Plots -----


## 1. Cosine similarity plots.

## 1a. Rare population detection.

df1 <- ss1_K3 |> mutate(K = "K = 3") |>
  # bind_rows(ss1_K4 |> mutate(K = "K = 4")) |>
  bind_rows(ss1_K6 |> mutate(K = "K = 6")) |>
  # bind_rows(ss1_K8 |> mutate(K = "K = 8")) |>
  filter(!(method == "RcppML" & submethod %in% c(0.6, 0.7)))
plot_df <- filter_metric(df1, "LLcosine3")
all_plots <- make_plots(plot_df, c(.1, .999), transform_logit(), c(.5, .9, .99),
                        xlab = "Size of small cluster",
                        colors = c("red4", "lightyellow"),
                        margins = c(87, 2, 83, 90, 90))

p1 <- plot_grid(plotlist = all_plots$plots, ncol = 1, rel_heights = 3 + c(1.4, 2.9, 8.8, 7, 11)) #c(1.6, 0.8, 8.8, 7, 11))
leg1 <- all_plots$legend

# p1b <- plot_grid(p1, leg1, ncol = 1, rel_heights = c(9, 1))
# plot(p1b)

df2 <- df1 |>
  filter(K %in% c("K = 6")) |>
  # filter(method != "KimPark" | submethod %in% c("10", "30", "100"),
  #        method != "RcppML" | submethod %in% c("0.05", "0.1"),
  #        method != "Hoyer" | submethod %in% c("0.01", "0.05", "0.1"))
  filter(!(method == "RcppML" & submethod %in% c(0.6, 0.7)))
plot_df2 <- filter_scale(df2) |>
  mutate(submethod = fct_relevel(submethod, "0.01"))
all_plots2 <- make_plots(plot_df2, c(1, 100), transform_log10(), c(1, 10, 100),
                         xlab = "Size of small cluster",
                         colors = c("blue3", "lightyellow"),
                         fill_legend = "SNR",
                         #margins = c(87, 2, 93, 90, 90))
                         margins = c(87, 2, 83, 90, 90))

# df2 <- df
# plot_df2 <- filter_metric(df2, "SparsenessRatio")
# all_plots2 <- make_plots(plot_df2, c(.33, 1.5), transform_log10(), c(.5, 1),
#                          xlab = "Size of small cluster",
#                          margins = rep(30, 5),
#                          fill_legend = "Sparseness (ratio to true)",
#                          colors = c("red4", "blue4", "lightyellow"),
#                          ylabs = FALSE, gradient2 = TRUE)

p2 <- plot_grid(plotlist = all_plots2$plots, ncol = 1, rel_heights = 3 + c(1.4, 2.9, 8.8, 7, 11)) # rel_heights = 3 + c(1.5, 4, 3, 2, 4.5))
leg2 <- all_plots2$legend
# p2b <- plot_grid(p2, leg2, ncol = 1, rel_heights = c(9, 1))
# plot(p2b)

# p <- plot_grid(p1b, p2b, nrow = 1, rel_widths = c(4, 3.1),
#                labels = letters[1:2], label_x = 0.1)
# save_plot("./output/plots/ss1_LL3_allK.pdf", p, base_width = 11, base_height = 8)

## 1b. Admixture detection.

df3 <- ss2_K3 |> mutate(K = "K = 3") |>
  # bind_rows(ss2_K4 |> mutate(K = "K = 4")) |>
  bind_rows(ss2_K6 |> mutate(K = "K = 6")) |>
  # bind_rows(ss2_K8 |> mutate(K = "K = 8")) |>
  filter(!(method == "RcppML" & submethod %in% c(0.6, 0.7))) |>
  mutate(varied_n = varied_n / 500)

plot_df <- filter_metric(df3, c("LLcosine1")) |>
  group_by(K, method, submethod, varied_n) |>
  summarize(metric_val = mean(metric_val)) |>
  ungroup()
# all_plots <- make_plots(plot_df, c(.1, .999), transform_logit(), c(.5, .9, .99),
#                         xlab = "Proportion of 'pure' observations",
#                         colors = c("red4", "lightyellow"),
#                         margins = c(87, 2, 83, 90, 90))
# p3 <- plot_grid(plotlist = all_plots$plots, ncol = 1, rel_heights = 3 + c(1, 3.2, 8.8, 7, 11)) #c(1.6, 0.8, 8.8, 7, 11))

all_plots <- make_plots(plot_df, c(.1, .999), transform_logit(), c(.5, .9, .99),
                        xlab = "Proportion of 'pure' observations",
                        colors = c("red4", "lightyellow"),
                        margins = rep(2, 5))

all_plots$plots <- lapply(all_plots$plots, function(p) {
  p <- p + labs(y = "") + theme(axis.text.y = element_blank())
})
p3 <- plot_grid(plotlist = all_plots$plots, ncol = 1, rel_heights = 3 + c(1.4, 2.9, 8.8, 7, 12)) #c(1.6, 0.8, 8.8, 7, 11))
leg3 <- all_plots$legend

# p3b <- plot_grid(p3, leg3, ncol = 1, rel_heights = c(9, 1))
# plot(p3b)

title1 <- ggdraw() +
  draw_label("Hard Clustering", fontface = 'bold', x = 0.62) +
  theme(plot.margin = margin(0, 0, 0, 7))
p_cossim1 <- plot_grid(title1, p1, ggdraw(), ncol = 1, rel_heights = c(0.1, 0.98, 0.02))

title3 <- ggdraw() +
  draw_label("Soft Clustering", fontface = 'bold', x = 0.5) +
  theme(plot.margin = margin(0, 0, 0, 7))
p_cossim2 <- plot_grid(title3, p3, ncol = 1, rel_heights = c(0.1, 1))

p_cossim3 <- plot_grid(p_cossim1, p_cossim2,
                       ncol = 2, rel_widths = c(0.55, 0.45))
p_cossim <- plot_grid(p_cossim3,
                      plot_grid(ggdraw(), leg1, rel_widths = c(0.1, 1)),
                      ncol = 1, rel_heights = c(1, 0.1))
save_plot("./output/plots/ss1and2_cossim.pdf", p_cossim, base_width = 11, base_height = 8)


# 2. SNR plots.

# df4 <- df3
# plot_df4 <- filter_metric(df4, "SparsenessRatio")
# all_plots2 <- make_plots(plot_df4, c(.33, 1.5), transform_log10(), c(.5, 1),
#                          xlab = "Proportion of 'pure' observations",
#                          margins = rep(30, 5),
#                          fill_legend = "Sparseness (ratio to true)",
#                          colors = c("red4", "blue4", "lightyellow"),
#                          ylabs = FALSE, gradient2 = TRUE)

df4 <- df3 |>
  filter(K %in% c("K = 6")) |>
  # filter(method != "KimPark" | submethod %in% c("10", "30", "100"),
  #        method != "RcppML" | submethod %in% c("0.05", "0.1"),
  #        method != "Hoyer" | submethod %in% c("0.01", "0.05", "0.1"))
  filter(!(method == "RcppML" & submethod %in% c(0.6, 0.7)))
plot_df4 <- filter_scale(df4)|>
  mutate(submethod = fct_relevel(submethod, "0.01"))
all_plots2 <- make_plots(plot_df4, c(1, 100), transform_log10(), c(1, 10, 100),
                         xlab = "Proportion of 'pure' observations",
                         margins = rep(30, 5),
                         colors = c("blue3", "lightyellow"),
                         fill_legend = "SNR",
                         ylabs = FALSE)

p4 <- plot_grid(plotlist = all_plots2$plots, ncol = 1, rel_heights = 3 + c(1.4, 2.9, 8.8, 7, 12)) # rel_heights = 3 + c(1.5, 4, 3, 2, 5.1))
leg4 <- all_plots2$legend

# p4b <- plot_grid(p4, leg4, ncol = 1, rel_heights = c(9, 1))
# plot(p4b)

# p <- plot_grid(p3b, p4b, nrow = 1, rel_widths = c(4, 3.1),
#                labels = letters[1:2], label_x = 0.1)
# save_plot("./output/plots/ss2_LLall_allK.pdf", p, base_width = 11, base_height = 8)

p_snr1 <- plot_grid(title1, p2, ggdraw(), ncol = 1, rel_heights = c(0.1, 0.98, 0.02))
p_snr2 <- plot_grid(title3, p4, ncol = 1, rel_heights = c(0.1, 1))
p_snr3 <- plot_grid(p_snr1, p_snr2, ncol = 2, rel_widths = c(0.58, 0.42)) # rel_widths = c(0.55, 0.45))
p_snr <- plot_grid(p_snr3,
                   plot_grid(ggdraw(), leg2, rel_widths = c(0.1, 1)), #rel_widths = c(0.15, 1)),
                   ncol = 1, rel_heights = c(1, 0.1))
save_plot("./output/plots/ss1and2_snr_all.pdf", p_snr, base_width = 7, base_height = 8)


## Column-wise variance structure.

df1 <- ss1_K3_cw |> mutate(K = "K = 3") |>
  bind_rows(ss1_K6_cw |> mutate(K = "K = 6")) |>
  filter(!(method == "RcppML" & submethod %in% c(0.6, 0.7)))
plot_df <- filter_metric(df1, "LLcosine3")
all_plots <- make_plots(plot_df, c(.1, .999), transform_logit(), c(.5, .9, .99),
                        xlab = "Size of small cluster",
                        colors = c("red4", "lightyellow"),
                        margins = c(87, 2, 83, 90, 90))

p1 <- plot_grid(plotlist = all_plots$plots, ncol = 1, rel_heights = 3 + c(1.4, 2.9, 8.8, 7, 11)) #c(1.6, 0.8, 8.8, 7, 11))
leg1 <- all_plots$legend

df2 <- df1 |>
  filter(K %in% c("K = 6")) |>
  filter(!(method == "RcppML" & submethod %in% c(0.6, 0.7)))
plot_df2 <- filter_scale(df2) |>
  mutate(submethod = fct_relevel(submethod, "0.01"))
all_plots2 <- make_plots(plot_df2, c(1, 100), transform_log10(), c(1, 10, 100),
                         xlab = "Size of small cluster",
                         colors = c("blue3", "lightyellow"),
                         fill_legend = "SNR",
                         #margins = c(87, 2, 93, 90, 90))
                         margins = c(87, 2, 83, 90, 90))

p2 <- plot_grid(plotlist = all_plots2$plots, ncol = 1, rel_heights = 3 + c(1.4, 2.9, 8.8, 7, 11)) # rel_heights = 3 + c(1.5, 4, 3, 2, 4.5))
leg2 <- all_plots2$legend

df3 <- ss2_K3_cw |> mutate(K = "K = 3") |>
  bind_rows(ss2_K6_cw |> mutate(K = "K = 6")) |>
  filter(!(method == "RcppML" & submethod %in% c(0.6, 0.7))) |>
  mutate(varied_n = varied_n / 500)

plot_df <- filter_metric(df3, c("LLcosine1")) |>
  group_by(K, method, submethod, varied_n) |>
  summarize(metric_val = mean(metric_val)) |>
  ungroup()

all_plots <- make_plots(plot_df, c(.1, .999), transform_logit(), c(.5, .9, .99),
                        xlab = "Proportion of 'pure' observations",
                        colors = c("red4", "lightyellow"),
                        margins = rep(2, 5))

all_plots$plots <- lapply(all_plots$plots, function(p) {
  p <- p + labs(y = "") + theme(axis.text.y = element_blank())
})
p3 <- plot_grid(plotlist = all_plots$plots, ncol = 1, rel_heights = 3 + c(1.4, 2.9, 8.8, 7, 12)) #c(1.6, 0.8, 8.8, 7, 11))
leg3 <- all_plots$legend

title1 <- ggdraw() +
  draw_label("Hard Clustering", fontface = 'bold', x = 0.62) +
  theme(plot.margin = margin(0, 0, 0, 7))
p_cossim1 <- plot_grid(title1, p1, ggdraw(), ncol = 1, rel_heights = c(0.1, 0.98, 0.02))

title3 <- ggdraw() +
  draw_label("Soft Clustering", fontface = 'bold', x = 0.5) +
  theme(plot.margin = margin(0, 0, 0, 7))
p_cossim2 <- plot_grid(title3, p3, ncol = 1, rel_heights = c(0.1, 1))

p_cossim3 <- plot_grid(p_cossim1, p_cossim2,
                       ncol = 2, rel_widths = c(0.55, 0.45))
p_cossim <- plot_grid(p_cossim3,
                      plot_grid(ggdraw(), leg1, rel_widths = c(0.1, 1)),
                      ncol = 1, rel_heights = c(1, 0.1))
save_plot("./output/plots/ss1and2cw_cossim.pdf", p_cossim, base_width = 11, base_height = 8)

df4 <- df3 |>
  filter(K %in% c("K = 6")) |>
  filter(!(method == "RcppML" & submethod %in% c(0.6, 0.7)))
plot_df4 <- filter_scale(df4)|>
  mutate(submethod = fct_relevel(submethod, "0.01"))
all_plots2 <- make_plots(plot_df4, c(1, 100), transform_log10(), c(1, 10, 100),
                         xlab = "Proportion of 'pure' observations",
                         margins = rep(30, 5),
                         colors = c("blue3", "lightyellow"),
                         fill_legend = "SNR",
                         ylabs = FALSE)

p4 <- plot_grid(plotlist = all_plots2$plots, ncol = 1, rel_heights = 3 + c(1.4, 2.9, 8.8, 7, 12)) # rel_heights = 3 + c(1.5, 4, 3, 2, 5.1))
leg4 <- all_plots2$legend

p_snr1 <- plot_grid(title1, p2, ggdraw(), ncol = 1, rel_heights = c(0.1, 0.98, 0.02))
p_snr2 <- plot_grid(title3, p4, ncol = 1, rel_heights = c(0.1, 1))
p_snr3 <- plot_grid(p_snr1, p_snr2, ncol = 2, rel_widths = c(0.58, 0.42)) # rel_widths = c(0.55, 0.45))
p_snr <- plot_grid(p_snr3,
                   plot_grid(ggdraw(), leg2, rel_widths = c(0.1, 1)), #rel_widths = c(0.15, 1)),
                   ncol = 1, rel_heights = c(1, 0.1))
save_plot("./output/plots/ss1and2cw_snr_all.pdf", p_snr, base_width = 7, base_height = 8)


## 3. Realistic simulation.

df <- ss3 |> mutate(K = "K = 20") |>
  mutate(method = factor(method, levels = unique(ss3$method)),
         submethod = factor(submethod, levels = unique(ss3$submethod))) |>
  mutate(submethod = fct_relevel(submethod, "0.001", after = 10)) |>
  mutate(submethod = fct_rev(submethod)) |>
  filter(!(method == "RcppML" & submethod %in% c(0.6, 0.7))) |>
  mutate(varied_n = as.numeric(str_extract(metric_type, "[0-9]+"))) |>
  filter(str_detect(metric_type, "LLcosine")) |>
  mutate(varied_n = factor(varied_n, labels =
                             c(1, 2, 3, 4, 5, 9,
                               10, 12, 15, 16, 17,
                               18, 19, 20, 22, 24))) |>
  mutate(metric_val = coalesce(metric_val, 0)) |>
  group_by(K, method, submethod, varied_n) |>
  summarize(metric_val = mean(metric_val))
all_plots <- make_plots(df, c(.1, .99), transform_logit(), c(.5, .9),
                        "Component",
                        colors = c("red4", "lightyellow"),
                        margins = c(88, 2, 93, 91, 86))
p <- plot_grid(plotlist = all_plots$plots, ncol = 1, rel_heights = 3 + c(4.4, 6, 8, 7, 10)) #rel_heights = 3 + c(1.6, 3.5, 2.5, 1, 4))

save_plot("./output/plots/ss3.pdf", p, base_width = 4.75, base_height = 4)
save_plot("./output/plots/ss3_legend.pdf", all_plots$legend, base_width = 3, base_height = 0.75)

df2 <- df |>
  filter(submethod %in% c("NMF", "NMF init, const var", "30", "0.01", "0.1")) |>
  filter(method != "Hoyer" | submethod == "0.1") |>
  filter(method != "RcppML" | submethod == "0.01") |>
  filter(method != "Hoyer", method != "RcppML") # uncomment to show all five methods
p1 <- ggplot(df2, aes(x = varied_n, y = metric_val, color = method)) +
  geom_point(alpha = 0.8) +
  scale_color_brewer(palette = "Set1") +
  labs(x = "", y = "Cosine similarity", color = "Method") +
  theme_minimal() +
  lims(y = c(0.75, 1))
legend <- get_legend(p1)
p1 <- p1 +
  guides(color = "none") +
  theme(plot.margin = margin(l = 13, r = 5)) +
  theme(axis.text.x = element_blank(),
        panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank())

df3 <- df2 |>
  filter(metric_val < 0.75) |>
  group_by(varied_n) |>
  mutate(plot_order = rank(as.numeric(method))) |>
  mutate(plot_order = -(plot_order - mean(plot_order))) |>
  ungroup()
p2 <- ggplot(df3, aes(x = varied_n, y = plot_order, color = method)) +
  geom_point(alpha = 0.8) +
  scale_color_brewer(palette = "Set1", drop = FALSE) +
  scale_y_continuous(breaks = 0, labels = "< 0.75", limits = c(-2.5, 2.5)) +
  scale_x_discrete(drop = FALSE) +
  labs(x = "Component", y = "") +
  guides(color = "none") +
  theme_minimal() +
  theme(panel.grid.minor.y = element_blank(),
        panel.grid.major.x = element_blank())

p3 <- plot_grid(p1, p2, ncol = 1, rel_heights = c(10, 2))
p4 <- plot_grid(p3, legend, nrow = 1, rel_widths = c(10, 2))

save_plot("./output/plots/ss3_scatter.pdf", p4, base_width = 8, base_height = 5)


## 4. Timing comparisons.

# t_df <- ss2_K3 |> mutate(K = "K = 3") |>
#   bind_rows(ss2_K4 |> mutate(K = "K = 4")) |>
#   bind_rows(ss2_K6 |> mutate(K = "K = 6")) |>
#   bind_rows(ss2_K8 |> mutate(K = "K = 8")) |>
#   filter(!(method == "RcppML" & submethod %in% c(0.6, 0.7)))

t_df <- ss2_K6 |> mutate(K = "K = 6") |>
  bind_rows(ss2_K6_cw |> mutate(K = "K = 6cw")) |>
  filter(!(method == "RcppML" & submethod %in% c(0.6, 0.7)))

plot_df <- filter_metric(t_df, c("t_elapsed")) |>
  mutate(method = as.character(method), submethod = as.character(submethod)) |>
#  mutate(method = ifelse(method == "NMF", "RcppML", method)) |>
#  mutate(method = ifelse(method == "RcppML", "RcppML (includes vanilla NMF)", method)) |>
  mutate(method = ifelse(method == "EBNMF", paste0(method, " (", submethod, ")"), method)) |>
  mutate(method = factor(method, levels = c("NMF",
                                            "EBNMF (NMF init, const var)",
                                            "EBNMF (greedy/backfit, const var)",
                                            "EBNMF (NMF init, colwise var)",
                                            "EBNMF (greedy/backfit, colwise var)",
                                            "KimPark",
                                            "RcppML",
                                            "Hoyer"))) |>
  ungroup()

summary_df <- plot_df |>
  # group_by(method, submethod, varied_n) |>
  # summarize(metric_val = sum(metric_val)) |>
  mutate(metric_val = ifelse(str_detect(method, "EBNMF"), metric_val, metric_val / 10)) |>
  group_by(method) |>
  summarize(min = min(metric_val),
            mean = mean(metric_val),
            max = max(metric_val))

library(gt)
gt(summary_df)

ggplot(plot_df, aes(x = K, y = metric_val, color = method)) +
  geom_boxplot(outliers = FALSE) +
  scale_y_log10() +
  scale_color_brewer(palette = "Set2") +
  labs(x = "", y = "Elapsed time (s)", color = "") +
  guides(color = guide_legend(nrow = 4, ncol = 2, position = "bottom", direction = "horizontal")) +
  theme_minimal()

ggsave("./output/plots/ss2_t_elapsed.pdf", width = 7, height = 4.5)
