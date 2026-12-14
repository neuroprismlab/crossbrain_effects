# Sankey plot for EffeX studies

library(dplyr)
library(ggforce)
library(reshape2)
library(RColorBrewer)


#########
data <- v$study

# sample size
for (i in 1:nrow(data)) {
  study_name <- data$name[i]
  if (study_name %in% names(v$data)) {
    study_data <- v$data[[study_name]]
    if (!is.null(study_data$pooling.none.motion.regression.mv.none$n)) {
      data$n[i] <- study_data$pooling.none.motion.regression.mv.none$n
    } else if (!is.null(study_data$pooling.none.motion.regression.mv.none$n1) && !is.null(study_data$pooling.none.motion.regression.mv.none$n2)) {
      data$n[i] <- study_data$pooling.none.motion.regression.mv.none$n1 + study_data$pooling.none.motion.regression.mv.none$n2
    } else {
      data$n[i] <- NA
    }
    if (!is.nan(study_data$pooling.none.motion.regression.mv.none$n1)) {
    print(paste0("Study ", study_name, " has n1: ", study_data$pooling.none.motion.regression.mv.none$n1, " and n2: ", study_data$pooling.none.motion.regression.mv.none$n2, ", (n1+n2)/(n1*n2) vs 4/(n1+n2) = " , (study_data$pooling.none.motion.regression.mv.none$n1 + study_data$pooling.none.motion.regression.mv.none$n2)/(study_data$pooling.none.motion.regression.mv.none$n1 * study_data$pooling.none.motion.regression.mv.none$n2), " vs ", 4/(study_data$pooling.none.motion.regression.mv.none$n1 + study_data$pooling.none.motion.regression.mv.none$n2)))
    }
    
  } else {
    data$n[i] <- NA
  }
}

# map n -> n_subs based on the cutpoints 100, 400, 1000, 1500, 35000
data$n_subs <- cut(as.numeric(data$n), breaks = c(100, 400, 1000, 1500, 35000, Inf), labels = c(">100", ">400", ">1000", ">1500", ">35000"), right = TRUE)

data$dataset <- toupper(data$dataset)

# add overarching
data <- data %>%
  mutate(overarching_category = case_when(
    category %in% c("biometric", "sex (demographic)", "age (demographic)") ~ "physical",
    category %in% c("cognitive", "psychiatric") ~ "psychological",
    # category == "cognitive (task)" ~ "task (within-sub)",
    category == "cognitive (task)" & !grepl("voxel", ref) ~ "task connectivity",
    category == "cognitive (task)" & grepl("voxel", ref) ~ "task activation",
    TRUE ~ "other"
  ))
data$overarching_category <- as.factor(data$overarching_category)
data$category <- gsub("\\(demographic\\)", "", data$category)

study_count <- data %>%
  count(dataset) %>%
  arrange(desc(n))

data$dataset <- factor(data$dataset, levels = study_count$dataset)
data$n_subs <- factor(data$n_subs, levels = unique(data$n_subs[order(match(data$dataset, levels(data$dataset)))]))

data <- data %>%
  select(dataset, n_subs, map_type, orig_stat_type, category, overarching_category) %>%
  group_by(dataset, n_subs, map_type, orig_stat_type, category, overarching_category) %>%
  summarise(n = n(), .groups = 'drop')

data <- reshape2::melt(data)

data$map_type <- as.factor(data$map_type)
data$category <- as.factor(data$category)


# Use gather_set_data from ggforce to prepare data for parallel sets plot
# data <- gather_set_data(data, 1:5)
data <- gather_set_data(data, 1:6) # include overarching

# custom_colors <- c("ABCD" = "#66c2a5", "HBN" = "#fc8d62", "HCP" = "#8da0cb", "PNC" = "#e78ac3", "SLIM" = "#a6d854", "UKB" = "#ffd92f")
custom_colors <- c("ABCD" = "#66c2a5", "HBN" = "#fc8d62", "HCP" = "#a6d854", "HCP_EP" = "#ffd92f", "PNC" = "#e78ac3", "SLIM" = "#8da0cb", "UKB" = "blue")
remaining_categories <- setdiff(unique(data$y), names(custom_colors))
color_palette <- colorRampPalette(brewer.pal(12, "Set3"))(length(remaining_categories))
remaining_colors <- setNames(color_palette, remaining_categories)
all_colors <- c(custom_colors, remaining_colors)

# Make factor and reorder in order to control plot order
specific_levels <- c("HCP_EP", "HBN", "SLIM", "HCP", "PNC", "ABCD", "UKB", ">100", ">400", ">1000", ">1500", ">35000","t","t2","r","cognitive (task)","cognitive","psychiatric","biometric","age","sex","task connectivity", "task activation","psychological","physical")

# combine w remaining variables
combined_levels <- c(specific_levels, setdiff(levels(factor(data$y)), specific_levels))
data$y <- factor(data$y, levels = combined_levels)

ggplot(data, aes(x, id = id, split = y, value = value)) +
  geom_parallel_sets(aes(fill = dataset), alpha = 0.3, axis.width = 0.1) +
  geom_parallel_sets_axes(aes(fill = y), alpha = 0.7, axis.width = 0.1) +
  geom_parallel_sets_labels(colour = 'black', cex = 5, fontface = 'bold', angle = '0', hjust = 0, nudge_x = 0.08) +
  theme_minimal() +
  theme(panel.grid = element_blank(), legend.position = "none", plot.margin = margin(0, 90, 0, -20), axis.text.x = element_blank(),  axis.title.x = element_blank()) +
  scale_fill_manual(values = all_colors) +
  coord_cartesian(clip = "off")

# save
fn <- paste0("~/Desktop/sankey_", format(Sys.Date(), "%m-%d-%y"), ".png")
ggsave(fn, width = 12, height = 6, dpi = 300)

# also save summaries from data
fn <- paste0("~/Desktop/sankey_summary_", format(Sys.Date(), "%m-%d-%y"), ".csv")

# write counts for sankey plot
data_summary <- data %>%
  group_by(x, y) %>%
  summarise(total = sum(value), .groups = 'drop')

 write.csv(data_summary, fn, row.names = FALSE)
