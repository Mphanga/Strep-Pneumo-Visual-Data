# =============================================================================
# Streptococcus pneumoniae Genomic Epidemiology — Malawi Longitudinal Study
# All 13 plots restructured from the working Plot 4 (GPSC 5) template
# Pattern: prepare data fully → force 2012 into factor → calculate pcv_x → plot
# =============================================================================

library(tidyverse)
library(scales)

# ---------------------------------------------------------------------------
# HELPER FUNCTIONS — run these first before any plot
# ---------------------------------------------------------------------------

label_if <- function(n, min_n = 0) ifelse(n >= min_n, as.character(n), "")

theme_pneumo <- function(base_size = 13) {
  theme_bw(base_size = base_size) +
    theme(
      axis.line          = element_line(colour = "black", linewidth = 1.2),
      axis.ticks         = element_line(colour = "black", linewidth = 0.9),
      axis.ticks.length  = unit(0.25, "cm"),
      axis.text          = element_text(colour = "black", size = rel(0.9)),
      axis.title         = element_text(colour = "black", size = rel(1.0), face = "bold"),
      plot.title         = element_text(face = "bold", size = rel(1.1), hjust = 0),
      legend.title       = element_text(face = "bold", size = rel(0.85)),
      legend.text        = element_text(size = rel(0.72)),
      legend.key.size    = unit(0.45, "cm"),
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(colour = "grey88", linewidth = 0.4),
      panel.grid.minor   = element_blank(),
      panel.border       = element_blank(),
      panel.background   = element_rect(fill = "white"),
      strip.background   = element_rect(fill = "grey92"),
      strip.text         = element_text(face = "bold")
    )
}

# ---------------------------------------------------------------------------
# LOAD DATA
# ---------------------------------------------------------------------------

dat <- read.csv("c:/Users/USER/Downloads/Merged_datasets.csv",
                stringsAsFactors = FALSE)


# =============================================================================
# PLOT 1 — GPSC composition by survey year (stacked barplot)
# =============================================================================

# --- Step 1: summarise ---
gpsc_year_counts <- dat %>%
  count(Survey_year, GPSC) %>%
  group_by(Survey_year) %>%
  mutate(total = sum(n), proportion = n / total) %>%
  ungroup()

# --- Step 2: force 2012 into factor levels ---
all_years_p1 <- as.character(sort(unique(c(dat$Survey_year, 2012))))

gpsc_year_counts <- gpsc_year_counts %>%
  mutate(Survey_year_f = factor(Survey_year, levels = all_years_p1))

# --- Step 3: calculate PCV x position ---
year_levels_p1 <- levels(gpsc_year_counts$Survey_year_f)
pcv_x_p1 <- which(year_levels_p1 == "2012") - 0.5

# --- Step 4: plot ---
p1 <- ggplot(gpsc_year_counts,
             aes(x    = Survey_year_f,
                 y    = proportion,
                 fill = fct_reorder(GPSC, n, .desc = TRUE))) +
  geom_col(position = "fill", width = 0.8, colour = "white", linewidth = 0.15) +
  geom_text(aes(label = label_if(n)),
            position = position_fill(vjust = 0.5),
            size = 2.8, colour = "black", fontface = "bold") +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_fill_viridis_d(option = "turbo", name = "GPSC") +
  geom_vline(xintercept = pcv_x_p1,
             linetype = "dashed", colour = "black", linewidth = 0.8) +
  annotate("text", x = pcv_x_p1 - 0.3, y = 1.07,
           label = "Pre-PCV13", hjust = 1,
           size = 3.5, fontface = "italic", colour = "grey30") +
  annotate("text", x = pcv_x_p1 + 0.3, y = 1.07,
           label = "Post-PCV13", hjust = 0,
           size = 3.5, fontface = "italic", colour = "grey30") +
  coord_cartesian(clip = "off") +
  labs(title = "GPSC composition by survey year",
       x = "Survey year", y = "Proportion of isolates") +
  theme_pneumo() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p1)
ggsave("Plot1_GPSC_by_SurveyYear_barplot.png", p1,
       width = 14, height = 7, dpi = 300, bg = "white")


# =============================================================================
# PLOT 2 — Proportion of GPSC by survey year (line plot)
# =============================================================================

# --- Step 1: summarise ---
gpsc_line_counts <- dat %>%
  count(Survey_year, GPSC) %>%
  group_by(Survey_year) %>%
  mutate(total = sum(n), proportion = n / total) %>%
  ungroup()

# --- Step 2: plot (line plots use numeric x so no factor forcing needed) ---
p2 <- ggplot(gpsc_line_counts,
             aes(x      = Survey_year,
                 y      = proportion,
                 colour = fct_reorder(GPSC, n, .desc = TRUE),
                 group  = GPSC)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_x_continuous(breaks = sort(unique(dat$Survey_year))) +
  scale_colour_viridis_d(option = "turbo", name = "GPSC") +
  geom_vline(xintercept = 2011.92,
             linetype = "dashed", colour = "black", linewidth = 0.8) +
  annotate("text", x = 2011.5, y = 1.07,
           label = "Pre-PCV13", hjust = 1,
           size = 3.5, fontface = "italic", colour = "grey30") +
  annotate("text", x = 2012.4, y = 1.07,
           label = "Post-PCV13", hjust = 0,
           size = 3.5, fontface = "italic", colour = "grey30") +
  coord_cartesian(clip = "off") +
  labs(title = "Proportion of GPSC by survey year",
       x = "Survey year", y = "Proportion of isolates") +
  theme_pneumo() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p2)
ggsave("Plot2_GPSC_by_SurveyYear_lineplot.png", p2,
       width = 13, height = 7, dpi = 300, bg = "white")


# =============================================================================
# PLOT 3 — Sequence type composition over time — GPSC 21 (barplot)
# =============================================================================

gpsc21_data <- dat %>% filter(GPSC == "21")

# --- Step 1: summarise ---
st21_counts <- gpsc21_data %>%
  count(Survey_year, Sequence_type) %>%
  group_by(Survey_year) %>%
  mutate(total = sum(n), proportion = n / total) %>%
  ungroup() %>%
  mutate(ST_label = ifelse(nchar(Sequence_type) > 10,
                           paste0(substr(Sequence_type, 1, 8), "…"),
                           Sequence_type))

# --- Step 2: force 2012 into factor levels ---
all_years_21 <- as.character(sort(unique(c(gpsc21_data$Survey_year, 2012))))

st21_counts <- st21_counts %>%
  mutate(Survey_year_f = factor(Survey_year, levels = all_years_21))

# --- Step 3: calculate PCV x position ---
year_levels_21 <- levels(st21_counts$Survey_year_f)
pcv_x_21 <- which(year_levels_21 == "2012") - 0.5

# --- Step 4: plot ---
p3 <- ggplot(st21_counts,
             aes(x    = Survey_year_f,
                 y    = proportion,
                 fill = fct_reorder(ST_label, n, .desc = TRUE))) +
  geom_col(position = "fill", width = 0.8, colour = "white", linewidth = 0.15) +
  geom_text(aes(label = label_if(n)),
            position = position_fill(vjust = 0.5),
            size = 2.8, colour = "black", fontface = "bold") +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_fill_viridis_d(option = "turbo", name = "Sequence type") +
  geom_vline(xintercept = pcv_x_21,
             linetype = "dashed", colour = "black", linewidth = 0.8) +
  annotate("text", x = pcv_x_21 - 0.3, y = 1.07,
           label = "Pre-PCV13", hjust = 1,
           size = 3.5, fontface = "italic", colour = "grey30") +
  annotate("text", x = pcv_x_21 + 0.3, y = 1.07,
           label = "Post-PCV13", hjust = 0,
           size = 3.5, fontface = "italic", colour = "grey30") +
  coord_cartesian(clip = "off") +
  labs(title = "Sequence type composition over time (GPSC 21)",
       x = "Survey year", y = "Proportion of isolates") +
  theme_pneumo() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p3)
ggsave("Plot3_ST_GPSC21_barplot.png", p3,
       width = 14, height = 7, dpi = 300, bg = "white")


# =============================================================================
# PLOT 4 — Sequence type composition over time — GPSC 5 (barplot)
# =============================================================================

gpsc5_data <- dat %>% filter(GPSC == "5")

# --- Step 1: summarise ---
st5_counts <- gpsc5_data %>%
  count(Survey_year, Sequence_type) %>%
  group_by(Survey_year) %>%
  mutate(total = sum(n), proportion = n / total) %>%
  ungroup() %>%
  mutate(ST_label = ifelse(nchar(Sequence_type) > 10,
                           paste0(substr(Sequence_type, 1, 8), "…"),
                           Sequence_type))

# --- Step 2: force 2012 into factor levels ---
all_years_5 <- as.character(sort(unique(c(gpsc5_data$Survey_year, 2012))))

st5_counts <- st5_counts %>%
  mutate(Survey_year_f = factor(Survey_year, levels = all_years_5))

# --- Step 3: calculate PCV x position ---
year_levels_5 <- levels(st5_counts$Survey_year_f)
pcv_x_5 <- which(year_levels_5 == "2012") - 0.5

# --- Step 4: plot ---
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
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_fill_viridis_d(option = "turbo", name = "Sequence type") +
  geom_vline(xintercept = pcv_x_5,
             linetype = "dashed", colour = "black", linewidth = 0.8) +
  annotate("text", x = pcv_x_5 - 0.3, y = 1.07,
           label = "Pre-PCV13", hjust = 1,
           size = 3.5, fontface = "italic", colour = "grey30") +
  annotate("text", x = pcv_x_5 + 0.3, y = 1.07,
           label = "Post-PCV13", hjust = 0,
           size = 3.5, fontface = "italic", colour = "grey30") +
  coord_cartesian(clip = "off") +
  labs(title = "Sequence type composition over time (GPSC 5)",
       x = "Survey year", y = "Proportion of isolates") +
  theme_pneumo() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p4)
ggsave("Plot4_ST_GPSC5_barplot.png", p4,
       width = 14, height = 7, dpi = 300, bg = "white")


# =============================================================================
# PLOT 5 — Sequence types within GPSC 10 (barplot)
# =============================================================================

gpsc10_data <- dat %>% filter(GPSC == "10")

# --- Step 1: summarise ---
st10_counts <- gpsc10_data %>%
  count(Survey_year, Sequence_type) %>%
  group_by(Survey_year) %>%
  mutate(total = sum(n), proportion = n / total) %>%
  ungroup() %>%
  mutate(ST_label = ifelse(nchar(Sequence_type) > 10,
                           paste0(substr(Sequence_type, 1, 8), "…"),
                           Sequence_type))

# --- Step 2: force 2012 into factor levels ---
all_years_10 <- as.character(sort(unique(c(gpsc10_data$Survey_year, 2012))))

st10_counts <- st10_counts %>%
  mutate(Survey_year_f = factor(Survey_year, levels = all_years_10))

# --- Step 3: calculate PCV x position ---
year_levels_10 <- levels(st10_counts$Survey_year_f)
pcv_x_10 <- which(year_levels_10 == "2012") - 0.5

# --- Step 4: plot ---
p5 <- ggplot(st10_counts,
             aes(x    = Survey_year_f,
                 y    = proportion,
                 fill = fct_reorder(ST_label, n, .desc = TRUE))) +
  geom_col(position = "fill", width = 0.8, colour = "white", linewidth = 0.15) +
  geom_text(aes(label = label_if(n)),
            position = position_fill(vjust = 0.5),
            size = 2.8, colour = "black", fontface = "bold") +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_fill_viridis_d(option = "turbo", name = "Sequence type") +
  geom_vline(xintercept = pcv_x_10,
             linetype = "dashed", colour = "black", linewidth = 0.8) +
  annotate("text", x = pcv_x_10 - 0.3, y = 1.07,
           label = "Pre-PCV13", hjust = 1,
           size = 3.5, fontface = "italic", colour = "grey30") +
  annotate("text", x = pcv_x_10 + 0.3, y = 1.07,
           label = "Post-PCV13", hjust = 0,
           size = 3.5, fontface = "italic", colour = "grey30") +
  coord_cartesian(clip = "off") +
  labs(title = "Proportion of sequence types within GPSC 10 over time",
       x = "Survey year", y = "Proportion") +
  theme_pneumo() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p5)
ggsave("Plot5_ST_GPSC10_barplot.png", p5,
       width = 12, height = 7, dpi = 300, bg = "white")


# =============================================================================
# PLOT 6 — Sequence types within GPSC 10 (line plot)
# =============================================================================

# --- Step 1: summarise ---
st10_line <- gpsc10_data %>%
  count(Survey_year, Sequence_type) %>%
  group_by(Survey_year) %>%
  mutate(total = sum(n), proportion = n / total) %>%
  ungroup() %>%
  mutate(ST_label = ifelse(nchar(Sequence_type) > 10,
                           paste0(substr(Sequence_type, 1, 8), "…"),
                           Sequence_type))

# --- Step 2: plot ---
p6 <- ggplot(st10_line,
             aes(x      = Survey_year,
                 y      = proportion,
                 colour = ST_label,
                 group  = ST_label)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.5) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_x_continuous(breaks = sort(unique(gpsc10_data$Survey_year))) +
  scale_colour_viridis_d(option = "turbo", name = "Sequence type") +
  geom_vline(xintercept = 2011.92,
             linetype = "dashed", colour = "black", linewidth = 0.8) +
  annotate("text", x = 2011.5, y = 1.07,
           label = "Pre-PCV13", hjust = 1,
           size = 3.5, fontface = "italic", colour = "grey30") +
  annotate("text", x = 2012.4, y = 1.07,
           label = "Post-PCV13", hjust = 0,
           size = 3.5, fontface = "italic", colour = "grey30") +
  coord_cartesian(clip = "off") +
  labs(title = "Proportion of sequence types within GPSC 10 over time",
       x = "Survey year", y = "Proportion") +
  theme_pneumo() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p6)
ggsave("Plot6_ST_GPSC10_lineplot.png", p6,
       width = 12, height = 7, dpi = 300, bg = "white")


# =============================================================================
# PLOT 7 — Sequence types within GPSC 192 (barplot)
# =============================================================================

gpsc192_data <- dat %>% filter(GPSC == "192")

# --- Step 1: summarise ---
st192_counts <- gpsc192_data %>%
  count(Survey_year, Sequence_type) %>%
  group_by(Survey_year) %>%
  mutate(total = sum(n), proportion = n / total) %>%
  ungroup() %>%
  mutate(ST_label = ifelse(nchar(Sequence_type) > 10,
                           paste0(substr(Sequence_type, 1, 8), "…"),
                           Sequence_type))

# --- Step 2: force 2012 into factor levels ---
all_years_192 <- as.character(sort(unique(c(gpsc192_data$Survey_year, 2012))))

st192_counts <- st192_counts %>%
  mutate(Survey_year_f = factor(Survey_year, levels = all_years_192))

# --- Step 3: calculate PCV x position ---
year_levels_192 <- levels(st192_counts$Survey_year_f)
pcv_x_192 <- which(year_levels_192 == "2012") - 0.5

# --- Step 4: plot ---
p7 <- ggplot(st192_counts,
             aes(x    = Survey_year_f,
                 y    = proportion,
                 fill = fct_reorder(ST_label, n, .desc = TRUE))) +
  geom_col(position = "fill", width = 0.8, colour = "white", linewidth = 0.15) +
  geom_text(aes(label = label_if(n)),
            position = position_fill(vjust = 0.5),
            size = 2.8, colour = "black", fontface = "bold") +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_fill_viridis_d(option = "turbo", name = "Sequence type") +
  geom_vline(xintercept = pcv_x_192,
             linetype = "dashed", colour = "black", linewidth = 0.8) +
  annotate("text", x = pcv_x_192 - 0.3, y = 1.07,
           label = "Pre-PCV13", hjust = 1,
           size = 3.5, fontface = "italic", colour = "grey30") +
  annotate("text", x = pcv_x_192 + 0.3, y = 1.07,
           label = "Post-PCV13", hjust = 0,
           size = 3.5, fontface = "italic", colour = "grey30") +
  coord_cartesian(clip = "off") +
  labs(title = "Proportion of sequence types within GPSC 192 over time",
       x = "Survey year", y = "Proportion") +
  theme_pneumo() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p7)
ggsave("Plot7_ST_GPSC192_barplot.png", p7,
       width = 12, height = 7, dpi = 300, bg = "white")


# =============================================================================
# PLOT 8 — Sequence types within GPSC 192 (line plot)
# =============================================================================

# --- Step 1: summarise ---
st192_line <- gpsc192_data %>%
  count(Survey_year, Sequence_type) %>%
  group_by(Survey_year) %>%
  mutate(total = sum(n), proportion = n / total) %>%
  ungroup() %>%
  mutate(ST_label = ifelse(nchar(Sequence_type) > 10,
                           paste0(substr(Sequence_type, 1, 8), "…"),
                           Sequence_type))

# --- Step 2: plot ---
p8 <- ggplot(st192_line,
             aes(x      = Survey_year,
                 y      = proportion,
                 colour = ST_label,
                 group  = ST_label)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.5) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_x_continuous(breaks = sort(unique(gpsc192_data$Survey_year))) +
  scale_colour_viridis_d(option = "turbo", name = "Sequence type") +
  geom_vline(xintercept = 2011.92,
             linetype = "dashed", colour = "black", linewidth = 0.8) +
  annotate("text", x = 2011.5, y = 1.07,
           label = "Pre-PCV13", hjust = 1,
           size = 3.5, fontface = "italic", colour = "grey30") +
  annotate("text", x = 2012.4, y = 1.07,
           label = "Post-PCV13", hjust = 0,
           size = 3.5, fontface = "italic", colour = "grey30") +
  coord_cartesian(clip = "off") +
  labs(title = "Proportion of sequence types within GPSC 192 over time",
       x = "Survey year", y = "Proportion") +
  theme_pneumo() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p8)
ggsave("Plot8_ST_GPSC192_lineplot.png", p8,
       width = 12, height = 7, dpi = 300, bg = "white")


# =============================================================================
# PLOT 9 — Sequence types within GPSC 202 (barplot)
# =============================================================================

gpsc202_data <- dat %>% filter(GPSC == "202")

# --- Step 1: summarise ---
st202_counts <- gpsc202_data %>%
  count(Survey_year, Sequence_type) %>%
  group_by(Survey_year) %>%
  mutate(total = sum(n), proportion = n / total) %>%
  ungroup() %>%
  mutate(ST_label = ifelse(nchar(Sequence_type) > 10,
                           paste0(substr(Sequence_type, 1, 8), "…"),
                           Sequence_type))

# --- Step 2: force 2012 into factor levels ---
all_years_202 <- as.character(sort(unique(c(gpsc202_data$Survey_year, 2012))))

st202_counts <- st202_counts %>%
  mutate(Survey_year_f = factor(Survey_year, levels = all_years_202))

# --- Step 3: calculate PCV x position ---
year_levels_202 <- levels(st202_counts$Survey_year_f)
pcv_x_202 <- which(year_levels_202 == "2012") - 0.5

# --- Step 4: plot ---
p9 <- ggplot(st202_counts,
             aes(x    = Survey_year_f,
                 y    = proportion,
                 fill = fct_reorder(ST_label, n, .desc = TRUE))) +
  geom_col(position = "fill", width = 0.8, colour = "white", linewidth = 0.15) +
  geom_text(aes(label = label_if(n)),
            position = position_fill(vjust = 0.5),
            size = 2.8, colour = "black", fontface = "bold") +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_fill_viridis_d(option = "turbo", name = "Sequence type") +
  geom_vline(xintercept = pcv_x_202,
             linetype = "dashed", colour = "black", linewidth = 0.8) +
  annotate("text", x = pcv_x_202 - 0.3, y = 1.07,
           label = "Pre-PCV13", hjust = 1,
           size = 3.5, fontface = "italic", colour = "grey30") +
  annotate("text", x = pcv_x_202 + 0.3, y = 1.07,
           label = "Post-PCV13", hjust = 0,
           size = 3.5, fontface = "italic", colour = "grey30") +
  coord_cartesian(clip = "off") +
  labs(title = "Proportion of sequence types within GPSC 202 over time",
       x = "Survey year", y = "Proportion") +
  theme_pneumo() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p9)
ggsave("Plot9_ST_GPSC202_barplot.png", p9,
       width = 11, height = 7, dpi = 300, bg = "white")


# =============================================================================
# PLOT 10 — Sequence type composition — Rare GPSCs (barplot)
#            Rare = any GPSC that is not 21, 5, 10, 192, 202
# =============================================================================

rare_gpsc_data <- dat %>%
  filter(!GPSC %in% c("21", "5", "10", "192", "202"))

# --- Step 1: summarise ---
st_rare_counts <- rare_gpsc_data %>%
  count(Survey_year, Sequence_type) %>%
  group_by(Survey_year) %>%
  mutate(total = sum(n), proportion = n / total) %>%
  ungroup() %>%
  mutate(ST_label = ifelse(nchar(Sequence_type) > 10,
                           paste0(substr(Sequence_type, 1, 8), "…"),
                           Sequence_type))

# --- Step 2: force 2012 into factor levels ---
all_years_rare <- as.character(sort(unique(c(rare_gpsc_data$Survey_year, 2012))))

st_rare_counts <- st_rare_counts %>%
  mutate(Survey_year_f = factor(Survey_year, levels = all_years_rare))

# --- Step 3: calculate PCV x position ---
year_levels_rare <- levels(st_rare_counts$Survey_year_f)
pcv_x_rare <- which(year_levels_rare == "2012") - 0.5

# --- Step 4: plot ---
p10 <- ggplot(st_rare_counts,
              aes(x    = Survey_year_f,
                  y    = proportion,
                  fill = fct_reorder(ST_label, n, .desc = TRUE))) +
  geom_col(position = "fill", width = 0.8, colour = "white", linewidth = 0.15) +
  geom_text(aes(label = label_if(n)),
            position = position_fill(vjust = 0.5),
            size = 2.8, colour = "black", fontface = "bold") +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_fill_viridis_d(option = "turbo", name = "Sequence type") +
  geom_vline(xintercept = pcv_x_rare,
             linetype = "dashed", colour = "black", linewidth = 0.8) +
  annotate("text", x = pcv_x_rare - 0.3, y = 1.07,
           label = "Pre-PCV13", hjust = 1,
           size = 3.5, fontface = "italic", colour = "grey30") +
  annotate("text", x = pcv_x_rare + 0.3, y = 1.07,
           label = "Post-PCV13", hjust = 0,
           size = 3.5, fontface = "italic", colour = "grey30") +
  coord_cartesian(clip = "off") +
  labs(title = "Sequence type composition over time (rare GPSCs only)",
       x = "Survey year", y = "Proportion") +
  theme_pneumo() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p10)
ggsave("Plot10_ST_RareGPSC_barplot.png", p10,
       width = 12, height = 7, dpi = 300, bg = "white")


# =============================================================================
# PLOT 11 — Sequence type trends — Rare GPSCs (line plot)
# =============================================================================

# --- Step 1: summarise ---
st_rare_line <- rare_gpsc_data %>%
  count(Survey_year, Sequence_type) %>%
  group_by(Survey_year) %>%
  mutate(total = sum(n), proportion = n / total) %>%
  ungroup() %>%
  mutate(ST_label = ifelse(nchar(Sequence_type) > 10,
                           paste0(substr(Sequence_type, 1, 8), "…"),
                           Sequence_type))

# --- Step 2: plot ---
p11 <- ggplot(st_rare_line,
              aes(x      = Survey_year,
                  y      = proportion,
                  colour = ST_label,
                  group  = ST_label)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.5) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_x_continuous(breaks = sort(unique(rare_gpsc_data$Survey_year))) +
  scale_colour_viridis_d(option = "turbo", name = "Sequence type") +
  geom_vline(xintercept = 2011.92,
             linetype = "dashed", colour = "black", linewidth = 0.8) +
  annotate("text", x = 2011.5, y = 1.07,
           label = "Pre-PCV13", hjust = 1,
           size = 3.5, fontface = "italic", colour = "grey30") +
  annotate("text", x = 2012.4, y = 1.07,
           label = "Post-PCV13", hjust = 0,
           size = 3.5, fontface = "italic", colour = "grey30") +
  coord_cartesian(clip = "off") +
  labs(title = "Sequence type trends over time (rare GPSCs only)",
       x = "Survey year", y = "Proportion") +
  theme_pneumo() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p11)
ggsave("Plot11_ST_RareGPSC_lineplot.png", p11,
       width = 12, height = 7, dpi = 300, bg = "white")


# =============================================================================
# PLOT 12 — Sequence type trends — ALL data (line plot)
# =============================================================================

# --- Step 1: summarise ---
st_all_line <- dat %>%
  count(Survey_year, Sequence_type) %>%
  group_by(Survey_year) %>%
  mutate(total = sum(n), proportion = n / total) %>%
  ungroup() %>%
  mutate(ST_label = ifelse(nchar(Sequence_type) > 10,
                           paste0(substr(Sequence_type, 1, 8), "…"),
                           Sequence_type))

# --- Step 2: plot ---
p12 <- ggplot(st_all_line,
              aes(x      = Survey_year,
                  y      = proportion,
                  colour = ST_label,
                  group  = ST_label)) +
  geom_line(linewidth = 0.75, alpha = 0.85) +
  geom_point(size = 2, alpha = 0.9) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0.1))
  ) +
  scale_x_continuous(breaks = sort(unique(dat$Survey_year))) +
  scale_colour_viridis_d(option = "turbo", name = "Sequence type",
                         guide  = guide_legend(ncol = 2)) +
  geom_vline(xintercept = 2011.92,
             linetype = "dashed", colour = "black", linewidth = 0.8) +
  annotate("text", x = 2011.5, y = 1.07,
           label = "Pre-PCV13", hjust = 1,
           size = 3.5, fontface = "italic", colour = "grey30") +
  annotate("text", x = 2012.4, y = 1.07,
           label = "Post-PCV13", hjust = 0,
           size = 3.5, fontface = "italic", colour = "grey30") +
  coord_cartesian(clip = "off") +
  labs(title = "Sequence type trends over time (all GPSCs)",
       x = "Survey year", y = "Proportion") +
  theme_pneumo() +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1),
        legend.position = "right")

print(p12)
ggsave("Plot12_ST_All_lineplot.png", p12,
       width = 15, height = 8, dpi = 300, bg = "white")


# =============================================================================
# PLOT 13 — Distribution of penMIC (log2) for GPSC 21 over time (boxplot)
# =============================================================================

mic_data <- dat %>%
  filter(GPSC == "21", !is.na(penMIC)) %>%
  mutate(log2_penMIC = log2(penMIC))

# --- Step 1: force 2012 into factor levels ---
all_years_mic <- as.character(sort(unique(c(mic_data$Survey_year, 2012))))

mic_data <- mic_data %>%
  mutate(Survey_year_f = factor(Survey_year, levels = all_years_mic))

# --- Step 2: calculate PCV x position ---
year_levels_mic <- levels(mic_data$Survey_year_f)
pcv_x_mic <- which(year_levels_mic == "2012") - 0.5

# --- Step 3: count per year for n= labels ---
mic_n <- mic_data %>%
  count(Survey_year_f, name = "n_isolates")

# EUCAST breakpoints on log2 scale
eucast_susceptible <- log2(0.06)
eucast_resistant   <- log2(2)

# --- Step 4: plot ---
p13 <- ggplot(mic_data,
              aes(x = Survey_year_f, y = log2_penMIC)) +
  geom_boxplot(aes(group = Survey_year_f),
               fill    = "steelblue", alpha = 0.35,
               colour  = "grey30",    linewidth = 0.6,
               outlier.shape  = 16,   outlier.size = 1.8,
               outlier.colour = "grey40") +
  geom_jitter(width = 0.15, size = 1.8,
              colour = "steelblue4", alpha = 0.6) +
  geom_text(data = mic_n,
            aes(x     = Survey_year_f,
                y     = max(mic_data$log2_penMIC, na.rm = TRUE) + 0.3,
                label = paste0("n=", n_isolates)),
            inherit.aes = FALSE,
            size = 2.8, colour = "grey30") +
  geom_hline(yintercept = eucast_susceptible,
             linetype = "dashed", colour = "#2196F3", linewidth = 0.9) +
  geom_hline(yintercept = eucast_resistant,
             linetype = "dashed", colour = "#E53935", linewidth = 0.9) +
  annotate("text",
           x     = length(year_levels_mic) + 0.55,
           y     = eucast_resistant,
           label = "EUCAST resistant (> 2 mg/L)",
           hjust = 0, vjust = -0.4,
           size  = 3.0, colour = "#E53935") +
  annotate("text",
           x     = length(year_levels_mic) + 0.55,
           y     = eucast_susceptible,
           label = "EUCAST susceptible (\u2264 0.06 mg/L)",
           hjust = 0, vjust = 1.3,
           size  = 3.0, colour = "#2196F3") +
  geom_vline(xintercept = pcv_x_mic,
             linetype = "dashed", colour = "black", linewidth = 0.8) +
  annotate("text", x = pcv_x_mic - 0.3,
           y     = max(mic_data$log2_penMIC, na.rm = TRUE) + 0.6,
           label = "Pre-PCV13", hjust = 1,
           size = 3.5, fontface = "italic", colour = "grey30") +
  annotate("text", x = pcv_x_mic + 0.3,
           y     = max(mic_data$log2_penMIC, na.rm = TRUE) + 0.6,
           label = "Post-PCV13", hjust = 0,
           size = 3.5, fontface = "italic", colour = "grey30") +
  scale_y_continuous(
    name   = expression(log[2] ~ penMIC ~ (mg/L)),
    breaks = log2(c(0.015625, 0.03125, 0.0625, 0.125,
                    0.25, 0.5, 1, 2, 4)),
    labels = c("0.0156", "0.0313", "0.0625", "0.125",
               "0.25",   "0.5",    "1",      "2",    "4"),
    expand = expansion(mult = c(0.05, 0.15))
  ) +
  coord_cartesian(clip = "off") +
  labs(title = "Distribution of penMIC (log\u2082) for GPSC 21 over time",
       x = "Survey year") +
  theme_pneumo() +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1),
        plot.margin  = margin(10, 160, 10, 10))

print(p13)
ggsave("Plot13_penMIC_GPSC21_boxplot.png", p13,
       width = 14, height = 7, dpi = 300, bg = "white")


# =============================================================================
# Save all 13 plots to a single PDF for supervisor review
# =============================================================================

pdf("All_Plots_Improved.pdf", width = 14, height = 7)
print(p1);  print(p2);  print(p3);  print(p4);  print(p5)
print(p6);  print(p7);  print(p8);  print(p9);  print(p10)
print(p11); print(p12); print(p13)
dev.off()

message("All 13 plots saved successfully.")
