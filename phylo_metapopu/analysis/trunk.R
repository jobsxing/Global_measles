
pkgs <- c("readr","dplyr","ggplot2","stringr","tidyr","scales","lubridate")
invisible(lapply(pkgs, library, character.only = TRUE))

dir.create("figures", showWarnings = FALSE)

# ---- region palette ----
pal_named <- c(
  "Americas"     = "#407ab2",
  "Europe"       = "#5fb6ab",
  "endemic"      = "#d1d6da",
  "Asia"         = "#e6898f",
  "Oceania"      = "#b95c59"
)

# ---- decimal year -> date ----
dec_to_date <- function(t) {
  yr   <- floor(t)
  frac <- t - yr
  days <- frac * ifelse(leap_year(yr), 366, 365)
  as.Date(paste0(yr, "-01-01")) + days
}

# ---- read PACT skylines ----
f_sky3 <- "out.skylines"
sky3 <- read_tsv(
  file = f_sky3,
  col_types = cols(
    statistic = col_character(),
    time      = col_double(),
    lower     = col_double(),
    mean      = col_double(),
    upper     = col_double()
  )
)

# ---- sky -> monthly normalised trunk proportions ----
process_cluster <- function(sky_df, pal_named) {

  trunk <- sky_df %>% filter(grepl("^pro_", statistic))

  trunk_clean <- trunk %>%
    separate(statistic, into = c("prefix", "year", "region", "status"),
             sep = "_", remove = TRUE) %>%
    mutate(year = as.integer(year)) %>%
    select(-prefix)

  df <- trunk_clean %>%
    select(time, region, mean) %>%
    mutate(
      region = ifelse(grepl("^endemic", region), "endemic", region),
      region = factor(region, levels = names(pal_named))
    )

  df_norm <- df %>%
    group_by(time) %>%
    mutate(total = sum(mean, na.rm = TRUE),
           mean  = ifelse(total > 0, mean/total, 0)) %>%
    ungroup() %>% select(-total)

  df_norm <- df_norm %>%
    mutate(date = dec_to_date(time),
           ym   = format(date, "%Y-%m"))

  df_month_norm <- df_norm %>%
    group_by(ym, region) %>%
    summarise(mean = sum(mean, na.rm = TRUE), .groups = "drop") %>%
    group_by(ym) %>%
    mutate(total = sum(mean),
           mean  = ifelse(total > 0, mean/total, 0)) %>%
    ungroup() %>%
    mutate(ym_date = as.Date(paste0(ym, "-01"))) %>%
    select(-total)

  df_month_norm$region <- factor(
    df_month_norm$region,
    levels = c("Americas", "Europe", "Asia", "Oceania", "endemic")
  )

  return(df_month_norm)
}

make_month_plot <- function(df_month_norm, pal_named,
                            show_legend = TRUE,
                            show_xtext = TRUE,
                            panel_title = "") {
  ggplot(df_month_norm,
         aes(x = ym_date, y = mean, fill = region)) +
    geom_area() +
    scale_fill_manual(values = pal_named, drop = FALSE) +
    scale_y_continuous(
      labels = percent_format(accuracy = 1),
      limits = c(0, 1), expand = c(0, 0)
    ) +
    scale_x_date(
      limits = c(as.Date("2011-01-01"), as.Date("2025-06-30")),
      date_breaks = "6 months",
      date_labels = "%Y-%m"
    ) +
    labs(x = NULL, y = "Trunk probability", fill = NULL,
         title = panel_title) +
    theme_minimal(base_size = 12) +
    theme(
      text = element_text(color = "black"),
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      plot.title = element_text(hjust = 0, face = "bold"),
      panel.grid.minor = element_blank(),
      legend.position = ifelse(show_legend, "bottom", "none"),
      legend.direction = "horizontal",
      legend.text = element_text(color = "black"),
      legend.key.width = unit(1, "cm"),
      axis.text.x = if (show_xtext) {
        element_text(angle = 45, hjust = 1, color = "black")
      } else {
        element_blank()
      }
    )
}

df_month_norm <- process_cluster(sky3, pal_named)

p1 <- make_month_plot(df3_month_norm, pal_named,
                      show_legend = FALSE, show_xtext = TRUE,
                      panel_title = "Genotype D")
