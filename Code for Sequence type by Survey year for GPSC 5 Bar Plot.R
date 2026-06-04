library(tidyverse)
library(scales)

label_if <- function(n, min_n = 0) ifelse(n >= min_n, as.character(n), "")

theme_pneumo <- function(base_size = 13) {
  theme_bw(base_size = base_size) +
    theme(
      axis.line         = element_line(colour = "black", linewidth = 1.2),
      axis.ticks        = element_line(colour = "black", linewidth = 0.9),
      axis.ticks.length = unit(0.25, "cm"),
      axis.text         = element_text(colour = "black", size = rel(0.9)),
      axis.title        = element_text(colour = "black", size = rel(1.0), face = "bold"),
      plot.title        = element_text(face = "bold", size = rel(1.1), hjust = 0),
      legend.title      = element_text(face = "bold", size = rel(0.85)),
      legend.text       = element_text(size = rel(0.72)),
      legend.key.size   = unit(0.45, "cm"),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "grey88", linewidth = 0.4),
      panel.grid.minor  = element_blank(),
      panel.border      = element_blank(),
      panel.background  = element_rect(fill = "white"),
      strip.background  = element_rect(fill = "grey92"),
      strip.text        = element_text(face = "bold")
    )
}

dat <- read.csv("c:/Users/USER/Downloads/Merged_datasets.csv", stringsAsFactors = FALSE)

gpsc5_data <- dat %>% filter(GPSC == "5")

# --- Step 1: summarise counts ---
st5_counts <- gpsc5_data %>%
  count(Survey_year, Sequence_type) %>%
  group_by(Survey_year) %>%
  mutate(total = sum(n), proportion = n / total) %>%
  ungroup() %>%
  mutate(ST_label = ifelse(nchar(Sequence_type) > 10,
                           paste0(substr(Sequence_type, 1, 8), "…"),
                           Sequence_type))

# --- Step 2: force 2012 into factor levels BEFORE plotting ---
all_years_5 <- as.character(sort(unique(c(gpsc5_data$Survey_year, 2012))))

st5_counts <- st5_counts %>%
  mutate(Survey_year_f = factor(Survey_year, levels = all_years_5))

# --- Step 3: calculate PCV x position ---
year_levels_5 <- levels(st5_counts$Survey_year_f)
pcv_x_5 <- which(year_levels_5 == "2012") - 0.5

# --- Step 4: now build the plot ---
p4 <- ggplot(st5_counts,
             aes(x    = Survey_year_f,
                 y    = proportion,
                 fill = fct_reorder(ST_label, n, .desc = TRUE))) +
  geom_col(position = "fill", width = 0.8, colour = "white", linewidth = 0.15) +
  geom_text(aes(label = label_if(n)),
            position = position_fill(vjust = 0.5),
            size = 2.8, colour = "black", fontface = "bold") +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    breaks = c(0, 0.25, 0.50, 0.75, 1.00),
    limits = c(0, 1),
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_fill_viridis_d(option = "turbo", name = "Sequence type") +
  geom_vline(xintercept = pcv_x_5,
             linetype   = "dashed",
             colour     = "black",
             linewidth  = 1.2) +
  annotate("text",
           x = pcv_x_5 - 0.3, y = Inf,
           label = "Pre-PCV13", hjust = 1, vjust = 1.5,
           size = 3.5, fontface = "italic", colour = "grey20") +
  annotate("text",
           x = pcv_x_5 + 0.3, y = Inf,
           label = "Post-PCV13", hjust = 0, vjust = 1.5,
           size = 3.5, fontface = "italic", colour = "grey20") +
  coord_cartesian(clip = "off", ylim = c(0, 1)) +
  labs(title = "Sequence type composition over time (GPSC 5)",
       x = "Survey year", y = "Proportion of isolates") +
  theme_pneumo() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p4)
ggsave("Plot4_ST_GPSC5_barplot.png", p4,
       width = 14, height = 7, dpi = 300, bg = "white")