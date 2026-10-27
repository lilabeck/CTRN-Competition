# Load the libraries
library(dplyr)
library(ggplot2)
# Managed Plots 2025 ----
# 1. Load the dataset
# Make sure your working directory is set to where the CSV is located
tree_data <- read.csv("Tree_locations_species.csv")[,c(1:6)]
trees<-read.csv("Trees2023.csv")[,c(2,3,4,6)]


# 2. Calculate X and Y coordinates from Distance and Azimuth
tree_data <- tree_data %>%
  # Filter out any rows with missing Distance or Azimuth if necessary
  filter(!is.na(DIST) & !is.na(AZI)) %>%
  mutate(
    # Convert Azimuth from degrees to radians
    Azimuth_rad = AZI * (pi / 180),
    # Calculate Cartesian coordinates
    X = DIST * sin(Azimuth_rad),
    Y = DIST * cos(Azimuth_rad)
  )

KI1<-filter(tree_data,SITEid=="KI"&PLOTid==1)
KI1<-left_join(KI1,trees)

PA4<-filter(tree_data,SITEid=="PA"&PLOTid==4)
PA4<-left_join(PA4,trees)
# 3. Create the top-down maps faceted by Plot
ggplot(KI1, aes(x = X, y = Y)) +
  # Plot trees, sized by DBH and colored by Species
  #label=tree number to label 
  
  geom_point(aes(color = SPP, size=DBH), alpha = 0.7) +
  # Add a cross at (0,0) to represent the plot center
  geom_point(x = 0, y = 0, shape = 3, size = 3, color = "black") +
  # Use a fixed aspect ratio so the maps aren't stretched horizontally or vertically
  coord_fixed() +
  # Clean, minimal theme
  theme_minimal() +
  labs(
    title = "KI Plot 1",
    x = "Distance East-West",
    y = "Distance North-South",
    color = "Species",
    size = "DBH"
  ) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    panel.border = element_rect(color = "black", fill = NA, size = 0.5),
    strip.background = element_rect(fill = "white")
  )

tree_map
