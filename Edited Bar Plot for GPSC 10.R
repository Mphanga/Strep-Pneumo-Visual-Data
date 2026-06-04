install.packages("tidyverse")
library(tidyverse)

# Load dataset
dat <- read.csv("c:/Users/USER/Downloads/Merged_datasets.csv", stringsAsFactors = FALSE)

# Filter GPSC 10
gpsc10 <- dat %>%
  filter(GPSC == 10)

# Count isolates
st_counts <- gpsc10 %>%
  count(Survey_year, Sequence_type)

# Plot
ggplot(st_counts, aes(x = Survey_year, y = n, fill = Sequence_type)) +
  
  geom_bar(stat = "identity", position = "stack") +
  
  # Add isolate counts with matching colours
  geom_text(
    aes(label = n, colour = Sequence_type),
    position = position_stack(vjust = 0.5),
    size = 3.5,
    show.legend = FALSE
  ) +
  
  scale_fill_viridis_d(option = "D") +
  scale_colour_viridis_d(option = "D") +
  
  labs(
    title = "Sequence Type Distribution within GPSC 10",
    x = "Survey Year",
    y = "Number of Isolates",
    fill = "Sequence Type"
  ) +
  
  theme_minimal(base_size = 14) +
  theme(
    axis.line = element_line(colour = "black", linewidth = 0.8),
    panel.grid.minor = element_blank()
  )