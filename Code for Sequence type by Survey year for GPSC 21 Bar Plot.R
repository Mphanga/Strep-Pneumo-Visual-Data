
library(tidyverse)
library(scales)

# =============================================================================
label_if <- function(n, min_n = 0) ifelse(n >= min_n, as.character(n), "")
dat <- read.csv("c:/Users/USER/Downloads/Merged_datasets.csv", stringsAsFactors = FALSE)

gpsc21_data <- dat %>%
  filter(GPSC == "21")

st21_counts <- gpsc21_data %>%
  count(Survey_year, Sequence_type) %>%
  group_by(Survey_year) %>%
  mutate(
    total      = sum(n),
    proportion = n / total
  ) %>%
  ungroup() %>%
  mutate(Survey_year_f = factor(Survey_year))

# Shorten hash-style ST labels for legend readability
st21_counts <- st21_counts %>%
  mutate(ST_label = ifelse(nchar(Sequence_type) > 10,
                           paste0(substr(Sequence_type, 1, 8), "…"),
                           Sequence_type))

year_levels_21 <- levels(st21_counts$Survey_year_f)
pcv_x_21 <- which(year_levels_21 == "2012") - 0.5

p3 <- ggplot(st21_counts,
             aes(x    = Survey_year_f,
                 y    = proportion,
                 fill = fct_reorder(ST_label, n, .desc = TRUE))) +
  geom_col(position = "fill", width = 0.8, colour = "white", linewidth = 0.15) +
  geom_text(aes(label = label_if(n)),
            position = position_fill(vjust = 0.5),
            size = 2.8, colour = "white", fontface = "bold") +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.1))) +
  scale_fill_viridis_d(option = "turbo", name = "Sequence type") +
  geom_vline(xintercept = pcv_x_21,
             linetype = "dashed", colour = "black", linewidth = 0.8) +
  annotate("text", x = pcv_x_21 - 0.3, y = 1.07,
           label = "Pre-PCV13", hjust = 1, size = 3.5,
           fontface = "italic", colour = "grey30") +
  annotate("text", x = pcv_x_21 + 0.3, y = 1.07,
           label = "Post-PCV13", hjust = 0, size = 3.5,
           fontface = "italic", colour = "grey30") +
  coord_cartesian(clip = "off") +
  labs(title = "Sequence type composition over time (GPSC 21)",
       x = "Survey year", y = "Proportion of isolates") +
  theme_pneumo() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p3)
ggsave("Plot3_ST_GPSC21_barplot.png", p3,
       width = 14, height = 7, dpi = 300, bg = "white")
