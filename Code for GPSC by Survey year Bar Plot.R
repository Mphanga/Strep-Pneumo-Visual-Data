library(tidyverse)
library(scales)

# ---------------------------------------------------------------------------
# 0. SHARED THEME — bold axes, clean white background, PCV era annotation
# ---------------------------------------------------------------------------

PCV_YEAR <- 2011.92   # Nov 2011 introduction; vertical line sits between 2011 and 2012

theme_pneumo <- function(base_size = 13) {
  theme_bw(base_size = base_size) +
    theme(
      # Bold axis lines — key supervisor request
      axis.line        = element_line(colour = "black", linewidth = 1.2),
      axis.ticks       = element_line(colour = "black", linewidth = 0.9),
      axis.ticks.length = unit(0.25, "cm"),
      
      # Axis text and titles
      axis.text        = element_text(colour = "black", size = rel(0.9)),
      axis.title       = element_text(colour = "black", size = rel(1.0), face = "bold"),
      
      # Plot title
      plot.title       = element_text(face = "bold", size = rel(1.1), hjust = 0),
      
      # Legend
      legend.title     = element_text(face = "bold", size = rel(0.85)),
      legend.text      = element_text(size = rel(0.72)),
      legend.key.size  = unit(0.45, "cm"),
      
      # Gridlines — keep minor horizontal only
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "grey88", linewidth = 0.4),
      panel.grid.minor   = element_blank(),
      panel.border       = element_blank(),    # remove default box; axis.line takes over
      panel.background   = element_rect(fill = "white"),
      
      # Strip (for facets if used)
      strip.background = element_rect(fill = "grey92"),
      strip.text       = element_text(face = "bold")
    )
}

# Helper: add PCV13 vertical line + era labels to any ggplot
add_pcv_era <- function(p,
                        y_annotation = 1.06,   # relative position of era labels (for 0-1 y scale)
                        label_size   = 3.5,
                        ycoord_unit  = "npc") {
  
  p +
    geom_vline(xintercept = PCV_YEAR,
               linetype   = "dashed",
               colour     = "black",
               linewidth  = 0.8) +
    annotate("text",
             x     = PCV_YEAR - 0.5,
             y     = y_annotation,
             label = "Pre-PCV13",
             hjust = 1,
             size  = label_size,
             fontface = "italic",
             colour   = "grey30") +
    annotate("text",
             x     = PCV_YEAR + 0.5,
             y     = y_annotation,
             label = "Post-PCV13",
             hjust = 0,
             size  = label_size,
             fontface = "italic",
             colour   = "grey30")
}

# Helper: suppress count labels if n is too small (avoids clutter on tiny bars)
label_if <- function(n, min_n = 0) ifelse(n >= min_n, as.character(n), "")
dat <- read.csv("c:/Users/USER/Downloads/Merged_datasets.csv", stringsAsFactors = FALSE)

gpsc_year_counts <- dat %>%
  count(Survey_year, GPSC) %>%
  group_by(Survey_year) %>%
  mutate(
    total      = sum(n),
    proportion = n / total,
    year_label = as.character(Survey_year)
  ) %>%
  ungroup() %>%
  mutate(Survey_year_f = factor(Survey_year))   # discrete x

# --- Build plot ---
p1 <- ggplot(gpsc_year_counts,
             aes(x    = Survey_year_f,
                 y    = proportion,
                 fill = fct_reorder(GPSC, n, .desc = TRUE))) +
  geom_col(position = "fill", width = 0.8, colour = "white", linewidth = 0.15) +
  geom_text(aes(label = label_if(n)),
            position = position_fill(vjust = 0.5),
            size     = 2.8,
            colour   = "white",
            fontface = "bold") +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.1))) +
  scale_fill_viridis_d(option = "turbo", name = "GPSC") +
  labs(title = "GPSC composition by survey year",
       x     = "Survey year",
       y     = "Proportion of isolates") +
  theme_pneumo() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

# Add PCV era line — for discrete x axis we convert to numeric position
# Find x position of the bar just before 2012 and just after 2011
year_levels <- levels(gpsc_year_counts$Survey_year_f)
pcv_x_pos   <- which(year_levels == "2012") - 0.5  # between 2011 and 2012 bars

p1 <- p1 +
  geom_vline(xintercept = pcv_x_pos,
             linetype   = "dashed",
             colour     = "black",
             linewidth  = 0.8) +
  annotate("text", x = pcv_x_pos - 0.3, y = 1.07,
           label = "Pre-PCV13", hjust = 1, size = 3.5,
           fontface = "italic", colour = "grey30") +
  annotate("text", x = pcv_x_pos + 0.3, y = 1.07,
           label = "Post-PCV13", hjust = 0, size = 3.5,
           fontface = "italic", colour = "grey30") +
  coord_cartesian(clip = "off")

print(p1)
ggsave("Plot1_GPSC_by_SurveyYear_stacked.png", p1,
       width = 14, height = 7, dpi = 300, bg = "white")
