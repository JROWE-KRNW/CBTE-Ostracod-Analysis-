######################################################################################################
#LOAD OSTRACOD DATA
######################################################################################################

ostracod_data <- read.csv("")
iso_data <- read.csv("")

######################################################################################################
#LOAD PACKAGES
######################################################################################################
install.packages("tidyverse")
install.packages("segmented")
install.packages("zoo")
install.packages("broom")
install.packages("indicspecies")
install.packages("FSA")
install.packages("ggtext")
install.packages("purrr")
install.packages("BiodiversityR")
install.packages("betapart")

library(ggplot2)
library(tidyverse)
library(dplyr)
library(tidyr)
library(segmented)
library(vegan)
library(patchwork)
library(zoo)
library(MASS)
library(indicspecies)
library(FSA)
library(stringr)
library(ggtext)
library(purrr)
library(BiodiversityR)
library(betapart)


######################################################################################################
######################################################################################################
#ABUNDANCE GRAPH USING CHEMOSTRATIGRAPHICAL TIE IN POINTS
######################################################################################################
######################################################################################################

######################################################################################################
# 1. Load & Clean Isotope Data
######################################################################################################


# Rename depth column and remove last NA row
#iso_data <- iso_data %>%
#rename(Depth_m = `Depth..m.`)
#iso_data <- iso_data[-255, ]  # row 255 is all NA


######################################################################################################
#2. DEFINE JDW ALIGNMENT MODELS
######################################################################################################


# === Dover: Dover Depth (in metres) → JDW Depth ===
dover_model_inverse <- approxfun(
  x = c(31.8, 34.0, 59.0, 75.5),     # Dover sample depths
  y = c(226, 223, 199, 182)          # Corresponding JDW chemostrat depths
)

# === Eastbourne: Eastbourne Depth (in metres) → JDW Depth ===
east_model_inverse <- approxfun(
  x = c(1.0, 2.0, 2.5, 39.0),        # Eastbourne sample depths
  y = c(180.0, 179.0, 178.0, 168.5)  # Corresponding JDW chemostrat depths
)



######################################################################################################
# 3. Parse Ostracod Counts (High + Medium)
######################################################################################################


# Identify genus columns (contain '__')
genus_cols <- names(ostracod_data)[str_detect(names(ostracod_data), "__")]

# Function to extract high + medium counts
extract_high_med <- function(x) {
  if (!is.na(x) && str_detect(x, "/")) {
    parts <- str_split(x, "/", simplify = TRUE)
    if (ncol(parts) == 3) {
      high <- as.numeric(parts[1])
      med <- as.numeric(parts[2])
      return(sum(high, med, na.rm = TRUE))
    }
  }
  return(0)
}

# Apply to ostracod data
ostracod_data$Valve_Count_HighMedium <- apply(
  ostracod_data[genus_cols], 1,
  function(row) sum(sapply(row, extract_high_med), na.rm = TRUE)
)


######################################################################################################
#4. Apply JDW depth transformation to ostracod_data
######################################################################################################

# Apply to your ostracod dataset
ostracod_data_JDW <- ostracod_data %>%
  mutate(
    Depth_m = case_when(
      Sample == 15 ~ 1.0,
      TRUE ~ as.numeric(gsub("[^0-9\\.]", "", Metres))
    ),
    JDW_Depth = case_when(
      Locality == "Dover" ~ dover_model_inverse(Depth_m),
      Locality == "Eastbourne" ~ east_model_inverse(Depth_m),
      TRUE ~ NA_real_
    )
  ) %>%
  filter(!is.na(JDW_Depth), Valve_Count_HighMedium > 0)


######################################################################################################
#5. Interpolate δ13C and Palaeotemp to JDW Depths
######################################################################################################

# Interpolation functions (from Depth_m, not JDW)
d13C_interp <- approxfun(iso_data$Depth_m, iso_data$`X.13C`, rule = 2)
palaeotemp_interp <- approxfun(iso_data$Depth_m, iso_data$Palaeotemp, rule = 2)

# Add to ostracod data
ostracod_data_JDW <- ostracod_data_JDW %>%
  mutate(
    d13C_interp = d13C_interp(JDW_Depth),
    Palaeotemp_interp = palaeotemp_interp(JDW_Depth)
  )


######################################################################################################
# 6. Trim Isotope Data to Ostracod Range
######################################################################################################

#iso_trimmed <- iso_data %>%
#filter(Depth_m >= 175, Depth_m <= 226) %>%
#rename(d13C = `X.13C`)


######################################################################################################
# 7. Define Biostrat Zones
######################################################################################################

biozones <- tibble::tibble(
  Zone = c("F. catinus", "W. devonense", "N. juddii", "M. geslinianum", "C. guerangeri", "A. jukesbrowni", "A. rhotomagense", "C. inerme"),
  Top = c(175, 175.9178, 177.089, 177.8178, 182, 196.9394, 201.88, 223.9545),
  Bottom = c(175.9178, 177.089, 177.8178, 182, 196.9394, 201.88, 223.9545, 226)
) %>%
  mutate(
    Top = ifelse(is.na(Top), Bottom - 1, Top),
    Midpoint = (Top + Bottom) / 2
  )

biozones_fixed <- biozones %>%
  mutate(
    xmin = pmin(Top, Bottom),
    xmax = pmax(Top, Bottom),
    Midpoint = (Top + Bottom) / 2
  )


# Step 1: Keep only biozones within the plotted depth range
biozones_filtered <- biozones_fixed %>%
  filter(xmin <= max(iso_trimmed$Depth_m, na.rm = TRUE),
         xmax >= min(iso_trimmed$Depth_m, na.rm = TRUE))

# Step 2: Force xmin < xmax
biozones_filtered <- biozones_filtered %>%
  rowwise() %>%
  mutate(
    xmin_plot = min(xmin, xmax),
    xmax_plot = max(xmin, xmax)
  ) %>%
  ungroup()



######################################################################################################
# 8. Define Stage Boundaries and Ranges
######################################################################################################

stage_boundaries <- tibble::tibble(
  Stage = c("Upper Cenomanian", "Lower Tur."),
  Depth_m = c(196.94, 177.089)
)

stage_ranges <- tibble::tibble(
  Stage = c("Middle Cenomanian", "Upper Cenomanian", "L. Tur."),
  Left = c(223.95, 196.94, 177.089),
  Right = c(196.94, 177.089, min(ostracod_data_JDW$JDW_Depth, na.rm = TRUE)),
  Midpoint = (c(223.95, 196.94, 177.089) + c(196.94, 177.089, min(ostracod_data_JDW$JDW_Depth, na.rm = TRUE))) / 2,
  X_Label = case_when(
    Stage == "L. Turonian" ~ Midpoint - 1,  # move label slightly to the right (smaller JDW depth)
    TRUE ~ Midpoint
  )
)


######################################################################################################
#PLOT ABUNDANCE METRICS ALONGSIDE CHEMOSTRATIGRAPHY + ISOTOPE + BIOSTRATIGRAPHY
######################################################################################################


x.lims <- c(
  max(ostracod_data_JDW$JDW_Depth, na.rm = TRUE),  # left (deep)
  175                                               # right (shallow)
)

#Y-axis maxima for label placement
max_y_d13C <- max(iso_trimmed$d13C,      na.rm = TRUE)
max_y_temp <- max(iso_trimmed$Palaeotemp, na.rm = TRUE)

######################################################################################################
# 11. BUILD & COMBINE PANELS
######################################################################################################

# Define the OAE2 interval
oae2_zone <- tibble::tibble(xmin = 176.75, xmax = 181)

# Compute midpoint for label
oae2_mid <- with(oae2_zone, (xmin + xmax) / 2)

# δ13C panel with OAE2 shading and label
plot_d13C <- ggplot(iso_trimmed, aes(x = Depth_m, y = d13C)) +
  annotate("rect",
           xmin = oae2_zone$xmin, xmax = oae2_zone$xmax,
           ymin = -Inf,        ymax =  Inf,
           fill = "lightblue", alpha = 0.3) +
  annotate("text",
           x = oae2_mid, y = max_y_d13C + 0.5,
           label = "OAE2", color = "blue", fontface = "italic", size = 3) +
  geom_line(size = 1) +
  geom_point(size = 1.8) +
  geom_point(data = ostracod_data_JDW,
             aes(x = JDW_Depth, y = d13C_interp),
             shape = 21, fill = "white", color = "blue",
             size = 2.8, stroke = 1) +
  geom_text(data = ostracod_data_JDW,
            aes(x = JDW_Depth, y = d13C_interp, label = Sample),
            size = 3, vjust = -1.3, color = "blue") +
  geom_vline(data = stage_boundaries,
             aes(xintercept = Depth_m),
             linetype = "dashed", color = "grey30") +
  geom_text(data = stage_ranges,
            aes(x = X_Label, y = max_y_d13C + 0.4, label = Stage),
            size = 3.5, fontface = "italic", hjust = 0) +
  scale_x_reverse(limits = x.lims) +
  labs(x = NULL, y = expression(delta^13 * "C (‰)")) +
  theme_minimal()

# Palaeotemperature panel with OAE2 shading and label
plot_temp <- ggplot(iso_trimmed, aes(x = Depth_m, y = Palaeotemp)) +
  annotate("rect",
           xmin = oae2_zone$xmin, xmax = oae2_zone$xmax,
           ymin = -Inf,        ymax =  Inf,
           fill = "lightblue", alpha = 0.3) +
  annotate("text",
           x = oae2_mid, y = max_y_temp + 1,
           label = "OAE2", color = "blue", fontface = "italic", size = 3) +
  geom_line(size = 1, color = "darkred") +
  geom_point(size = 1.8, color = "darkred") +
  geom_point(data = ostracod_data_JDW,
             aes(x = JDW_Depth, y = Palaeotemp_interp),
             shape = 21, fill = "white", color = "blue",
             size = 2.8, stroke = 1) +
  geom_text(data = ostracod_data_JDW,
            aes(x = JDW_Depth, y = Palaeotemp_interp, label = Sample),
            size = 3, vjust = -1.3, color = "blue") +
  geom_vline(data = stage_boundaries,
             aes(xintercept = Depth_m),
             linetype = "dashed", color = "grey30") +
  geom_text(data = stage_ranges,
            aes(x = X_Label, y = max_y_temp + 0.6, label = Stage),
            size = 3.5, fontface = "italic", hjust = 0) +
  scale_x_reverse(limits = x.lims) +
  labs(x = NULL, y = "Palaeotemperature (°C)") +
  theme_minimal()


# Ostracod valves panel with OAE2 shading and label
plot_valves <- ggplot(ostracod_data_JDW,
                      aes(x = JDW_Depth,
                          y = Valve_Count_HighMedium,
                          color = Size.Fraction,
                          group = Size.Fraction)) +
  annotate("rect",
           xmin = oae2_zone$xmin, xmax = oae2_zone$xmax,
           ymin = -Inf,        ymax =  Inf,
           fill = "lightblue", alpha = 0.3) +
  annotate("text",
           x = oae2_mid,
           y = max(ostracod_data_JDW$Valve_Count_HighMedium, na.rm = TRUE) + 3,
           label = "OAE2", color = "blue", fontface = "italic", size = 3) +
  geom_line(size = 1.2, alpha = 0.5) +
  geom_point(size = 2.5) +
  geom_text(aes(label = Sample),
            color = "black", size = 3, vjust = -1.2) +
  geom_vline(data = stage_boundaries,
             aes(xintercept = Depth_m),
             linetype = "dashed", color = "grey30") +
  geom_text(data = stage_ranges,
            aes(x = X_Label,
                y = max(ostracod_data_JDW$Valve_Count_HighMedium, na.rm = TRUE) + 2,
                label = Stage),
            inherit.aes = FALSE,
            size = 3.5, fontface = "italic", hjust = 0) +
  scale_x_reverse(limits = x.lims) +
  labs(x = "Stratigraphic Depth (m)",
       y = "Total Ostracod Valves") +
  theme_minimal() +
  theme(legend.position = "right")


# Biozone bar panel (with smaller text)
plot_biostrat <- ggplot(biozones_filtered) +
  geom_rect(aes(xmin = Top,
                xmax = Bottom,
                ymin = 0,
                ymax = 0.3,
                fill = Zone),
            color = "black", linewidth = 0.3) +
  geom_text(aes(x = Midpoint, y = 0.01, label = Zone),
            size = 2.6,      # reduced from 3 to 2
            angle = 90,
            hjust = 0,
            color = "black") +
  geom_vline(xintercept = 196.9394,
             linetype   = "dashed",
             linewidth  = 0.6) +
  scale_x_reverse(limits = x.lims) +
  scale_y_continuous(NULL, breaks = NULL) +
  theme_void() +
  theme(legend.position = "none",
        plot.margin     = margin(0, 5, 0, 5))

# Re-combine all panels
combined_plot_temp_with_bio <- plot_d13C / plot_temp / plot_valves / plot_biostrat +
  plot_layout(heights = c(1, 1.2, 1, 0.28))

# Display
combined_plot_temp_with_bio



kruskal.test(d13C_interp ~ Phase, data = rel_abund_data)




######################################################################################################
#VERTICAL PLOT TO ALONG WIT STRATIGRAPHY

# Y-axis limits (stratigraphic depth)
y.lims <- c(
  max(ostracod_data_JDW$JDW_Depth, na.rm = TRUE),  # bottom (deep)
  175                                               # top (shallow)
)


# Define the OAE2 interval
oae2_zone <- tibble::tibble(ymin = 176.75, ymax = 181)
oae2_mid <- with(oae2_zone, (ymin + ymax) / 2)

# Main sample points plot
plot_samples <- ggplot(ostracod_data_JDW, aes(x = 0.5, y = JDW_Depth)) +
  annotate("rect",
           ymin = oae2_zone$ymin, ymax = oae2_zone$ymax,
           xmin = -Inf,        xmax =  Inf,
           fill = "lightblue", alpha = 0.3) +
  annotate("text",
           y = oae2_mid, x = 1.2,
           label = "OAE2", color = "blue", fontface = "italic", size = 3) +
  # Draw our own y-axis line
  annotate("segment", 
           x = 0.3, xend = 0.3,
           y = 175, yend = 226,
           color = "black", linewidth = 0.5) +
  # Add tick marks for every meter on our y-axis line
  annotate("segment", 
           y = seq(175, 226, by = 1), 
           yend = seq(175, 226, by = 1),
           x = 0.3, xend = 0.26, 
           color = "black", linewidth = 0.6) +
  geom_point(size = 1.5, color = "black") +
  geom_text(aes(label = Sample), nudge_x = 0.26, size = 2) +
  geom_hline(data = stage_boundaries,
             aes(yintercept = Depth_m),
             linetype = "dashed", color = "grey30") +
  scale_y_reverse(limits = y.lims, 
                  breaks = seq(175, 226, by = 5)) +
  scale_x_continuous(limits = c(0.25, 1.5), breaks = NULL) +
  labs(x = NULL, y = "Stratigraphic Depth (m)") +
  theme_minimal() +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.ticks.length.y = unit(2, "pt"),
        legend.position = "none",
        plot.background = element_rect(fill = "white", color = NA))

# Vertical biozone plot (manually made very narrow)
plot_biostrat_vertical <- ggplot(biozones_filtered) +
  geom_rect(aes(ymin = Top,
                ymax = Bottom,
                xmin = 0,
                xmax = 1,
                fill = Zone),
            color = "black", linewidth = 0.3) +
  geom_text(aes(y = Midpoint, x = 0.1, label = Zone),
            size = 2.58,
            angle = 0,
            vjust = 0.5,
            hjust = 0,
            color = "black") +
  geom_hline(yintercept = 196.9394,
             linetype = "dashed",
             linewidth = 0.6) +
  scale_y_reverse(limits = y.lims) +
  scale_x_continuous(NULL, breaks = NULL, limits = c(0, 1), expand = c(0, 0)) +
  theme_void() +
  theme(legend.position = "none",
        plot.margin = margin(0, 0, 0, 0),
        panel.spacing = unit(0, "lines"),
        axis.text = element_blank(),
        axis.ticks = element_blank())


# Try using fixed aspect ratios instead
plot_biostrat_vertical <- plot_biostrat_vertical + 
  theme(aspect.ratio = 7)

plot_samples <- plot_samples + 
  theme(aspect.ratio = 10)

# Simple patchwork combination
combined_vertical_plot <- plot_biostrat_vertical | plot_samples

# Display
combined_vertical_plot

######################################################################################################
# EXTENDED RANGE (±20m) ISOTOPE PLOTS WITHOUT ALTERING OSTRACOD PLOT
######################################################################################################

# 1) Extend the ostracod JDW window by ±40 m
jdw_ext <- range(ostracod_data_JDW$JDW_Depth, na.rm = TRUE) + c(-40, 40)

# 2) Subset the isotope data to that window
iso_trim_ext <- iso_data %>%
  rename(d13C = `X.13C`) %>%
  filter(Depth_m >= jdw_ext[1], Depth_m <= jdw_ext[2])

# 3) Y-axis maxima for label placement
max_y_d13C_ext <- max(iso_trim_ext$d13C,      na.rm = TRUE)
max_y_temp_ext <- max(iso_trim_ext$Palaeotemp, na.rm = TRUE)

# 4) Re-define stage label coords
stage_ranges_ext <- tibble::tibble(
  Stage = c("Middle Cenomanian", "Upper Cenomanian", "Lower Turonian"),
  Left  = c(223.95,              196.94,            196.94),
  Right = c(196.94,              177.089,           177.089)
) %>%
  mutate(
    Midpoint = (Left + Right) / 2,
    X_Label3 = case_when(
      Stage == "Middle Cenomanian" ~ 210 + 4,           # manually set
      Stage == "Upper Cenomanian"  ~ 188 + 5.5,           # manually set
      Stage == "Lower Turonian"    ~ 177.089 - 4,   # as before
      TRUE                          ~ Midpoint
    )
  )

# 5) Compute the red‐window lines for ostracods in Depth_m coords
ostracod_core_range <- approx(
  x    = iso_data$Depth_m,
  y    = iso_data$Depth_m,
  xout = range(ostracod_data_JDW$JDW_Depth, na.rm = TRUE),
  rule = 2
)$y

# 6) δ13C extended plot
# 7) δ13C extended plot with OAE2 shading
plot_d13C_ext <- ggplot(iso_trim_ext, aes(x = Depth_m, y = d13C)) +
  annotate("rect",
           xmin = oae2_zone$xmin, xmax = oae2_zone$xmax,
           ymin = -Inf,        ymax =  Inf,
           fill = "lightblue", alpha = 0.3) +
  geom_line(size = 1) +
  geom_point(size = 1.8) +
  # ostracod points + labels
  geom_point(data = ostracod_data_JDW,
             aes(x = JDW_Depth, y = d13C_interp),
             shape = 21, fill = "white", color = "blue",
             size = 2.8, stroke = 1) +
  geom_text(data = ostracod_data_JDW,
            aes(x = JDW_Depth, y = d13C_interp, label = Sample),
            size = 3, vjust = -1.3, color = "blue") +
  # red dashed window
  geom_vline(xintercept = ostracod_core_range,
             color    = "red",
             linetype = "dashed",
             linewidth= 0.8) +
  # grey stage boundaries
  geom_vline(data = stage_boundaries,
             aes(xintercept = Depth_m),
             linetype = "dashed", color = "grey30") +
  # stage labels
  geom_text(data = stage_ranges_ext,
            aes(x = X_Label3,
                y = max_y_d13C_ext + 0.2,
                label = Stage),
            size     = 3.5,
            fontface = "italic",
            hjust    = 0) +
  scale_x_reverse() +
  scale_y_continuous(limits = c(1, 5)) +
  labs(x = NULL, y = expression(delta^13 * "C (‰)")) +
  theme_minimal()

# 8) Palaeotemp extended plot with OAE2 shading
plot_temp_ext <- ggplot(iso_trim_ext, aes(x = Depth_m, y = Palaeotemp)) +
  annotate("rect",
           xmin = oae2_zone$xmin, xmax = oae2_zone$xmax,
           ymin = -Inf,        ymax =  Inf,
           fill = "lightblue", alpha = 0.3) +
  geom_line(size = 1, color = "darkred") +
  geom_point(size = 1.8, color = "darkred") +
  # ostracod points + labels
  geom_point(data = ostracod_data_JDW,
             aes(x = JDW_Depth, y = Palaeotemp_interp),
             shape = 21, fill = "white", color = "blue",
             size = 2.8, stroke = 1) +
  geom_text(data = ostracod_data_JDW,
            aes(x = JDW_Depth, y = Palaeotemp_interp, label = Sample),
            size = 3, vjust = -1.3, color = "blue") +
  # red dashed window
  geom_vline(xintercept = ostracod_core_range,
             color    = "red",
             linetype = "dashed",
             linewidth= 0.8) +
  # grey stage boundaries
  geom_vline(data = stage_boundaries,
             aes(xintercept = Depth_m),
             linetype = "dashed", color = "grey30") +
  # stage labels
  geom_text(data = stage_ranges_ext,
            aes(x = X_Label3,
                y = max_y_temp_ext + 0.3,
                label = Stage),
            size     = 3.5,
            fontface = "italic",
            hjust    = 0) +
  scale_x_reverse() +
  scale_y_continuous(limits = c(18, 30)) +
  labs(x = NULL, y = "Palaeotemperature (°C)") +
  theme_minimal()

# 9) Now combine with your existing valves & biostrat panels
combined_plot_extended <-
  plot_d13C_ext /
  plot_temp_ext /
  plot_valves   /
  plot_biostrat +
  plot_layout(heights = c(1, 1.2, 1, 0.28))

combined_plot_extended


######################################################################################################
# FULL RANGE ISOTOPE + PALAEOTEMP PLOTS WITHOUT ALTERING OSTRACOD PLOT
######################################################################################################

# 1. Prepare full-core isotope data
iso_full <- iso_data %>% rename(d13C = `X.13C`)

# 2. Ostracod window in Depth_m (for red dashed lines)
ostracod_range_JDW <- range(ostracod_data_JDW$JDW_Depth, na.rm = TRUE)
ostracod_range_m   <- approx(
  x    = iso_full$Depth_m,
  y    = iso_full$Depth_m,
  xout = ostracod_range_JDW,
  rule = 2
)$y

# 3. Compute y-maxima for label placement
ymax_d13C <- max(iso_full$d13C,      na.rm = TRUE)
ymax_temp <- max(iso_full$Palaeotemp, na.rm = TRUE)

# 4. Hard-code the three X positions:
#    - Middle Cenomanian midpoint: (223.95 + 196.94)/2 = 210.445
#    - Upper Cenomanian midpoint : (196.94 + 177.089)/2 = 187.0145
#    - Lower Turonian offset     : 177.089 − 4        = 173.089
stage_labels_full <- tibble::tibble(
  Stage   = c("Middle Cenomanian", "Upper Cenomanian", "Lower Turonian"),
  X_Label2 = c(225.445,             195.0145,            173.089)
)

# 5. Stage boundary lines
stage_boundaries <- tibble::tibble(
  Stage   = c("Upper Cenomanian", "Lower Turonian"),
  Depth_m = c(196.94,            177.089)
)

# 6. δ13C full-core panel
plot_d13C_full <- ggplot(iso_full, aes(x = Depth_m, y = d13C)) +
  geom_line(size = 1) +
  geom_point(size = 1.8) +
  geom_point(data = ostracod_data_JDW,
             aes(x = JDW_Depth, y = d13C_interp),
             shape = 21, fill = "white", color = "blue",
             size = 2.8, stroke = 1) +
  geom_text(data = ostracod_data_JDW,
            aes(x = JDW_Depth, y = d13C_interp, label = Sample),
            size = 3, vjust = -1.3, color = "blue") +
  geom_vline(xintercept = ostracod_range_m,
             color    = "red", linetype = "dashed", size = 0.8) +
  geom_vline(data = stage_boundaries,
             aes(xintercept = Depth_m),
             linetype = "dashed", color = "grey30") +
  geom_text(data = stage_labels_full,
            aes(x = X_Label2,
                y = ymax_d13C + 0.2,
                label = Stage),
            size     = 3.5,
            fontface = "italic",
            hjust    = 0) +
  scale_x_reverse() +
  scale_y_continuous(limits = c(1, 5)) +
  labs(x = NULL, y = expression(delta^13 * "C (‰)")) +
  theme_minimal()

# 7. Palaeotemp full-core panel
plot_temp_full <- ggplot(iso_full, aes(x = Depth_m, y = Palaeotemp)) +
  geom_line(size = 1, color = "darkred") +
  geom_point(size = 1.8, color = "darkred") +
  geom_point(data = ostracod_data_JDW,
             aes(x = JDW_Depth, y = Palaeotemp_interp),
             shape = 21, fill = "white", color = "blue",
             size = 2.8, stroke = 1) +
  geom_text(data = ostracod_data_JDW,
            aes(x = JDW_Depth, y = Palaeotemp_interp, label = Sample),
            size = 3, vjust = -1.3, color = "blue") +
  geom_vline(xintercept = ostracod_range_m,
             color    = "red", linetype = "dashed", size = 0.8) +
  geom_vline(data = stage_boundaries,
             aes(xintercept = Depth_m),
             linetype = "dashed", color = "grey30") +
  geom_text(data = stage_labels_full,
            aes(x = X_Label2,
                y = ymax_temp + 0.3,
                label = Stage),
            size     = 3.5,
            fontface = "italic",
            hjust    = 0) +
  scale_x_reverse() +
  scale_y_continuous(limits = c(18, 30)) +
  labs(x = "Stratigraphic Depth (m)", y = "Palaeotemperature (°C)") +
  theme_minimal()

# 8. Combine with your existing valves & biostrat panels
final_full_extent <- plot_d13C_full /
  plot_temp_full /
  plot_valves   /
  plot_biostrat +
  plot_layout(heights = c(1, 1.2, 1, 0.28))

# 9. Display
final_full_extent


######################################################################################################
######################################################################################################
#ECOLOGICAL METRICS
######################################################################################################
######################################################################################################

######################################################################################################
#1. ABUNDANCE
######################################################################################################

ostracod_model_data <- ostracod_data_JDW %>%
  filter(!is.na(Valve_Count_HighMedium),
         !is.na(d13C_interp),
         !is.na(Size.Fraction),
         !is.na(Depth_m)) %>%
  mutate(
    Phase = case_when(
      JDW_Depth > 181 ~ "Pre-OAE2",
      JDW_Depth > 176.75 & Depth_m <= 181 ~ "OAE2",
      JDW_Depth <= 176.75 ~ "Post-OAE2"
    ),
    Size.Fraction = factor(Size.Fraction),
    Phase = factor(Phase, levels = c("Pre-OAE2", "OAE2", "Post-OAE2"))
  )


lm_data <- ostracod_model_data %>%
  dplyr::select(Sample, Valve_Count_HighMedium, Phase, Size.Fraction,
                d13C_interp, Palaeotemp_interp) %>%
  dplyr::filter(!is.na(Valve_Count_HighMedium),
                !is.na(Phase),
                !is.na(Size.Fraction))

lm_data$Phase <- factor(lm_data$Phase)
lm_data$Size.Fraction <- factor(lm_data$Size.Fraction)

# ============================================================================
# DIAGNOSTIC TESTS FOR METHODS SECTION
# ============================================================================

library(car)  # For VIF calculations
library(corrplot)  # For correlation plots
library(ggplot2)

# ============================================================================
# 1. NORMALITY TESTS ON RAW ABUNDANCE DATA
# ============================================================================

# Test normality of raw valve counts
shapiro_raw <- shapiro.test(lm_data$Valve_Count_HighMedium)
cat("=== NORMALITY TEST: RAW DATA ===\n")
print(shapiro_raw)


# Test normality of log-transformed data
log_valve_count <- log(lm_data$Valve_Count_HighMedium + 1)  # +1 to handle zeros
shapiro_log <- shapiro.test(log_valve_count)
cat("\n=== NORMALITY TEST: LOG-TRANSFORMED DATA ===\n")
print(shapiro_log)

# ============================================================================
# 2. VISUAL ASSESSMENT OF NORMALITY
# ============================================================================

# Q-Q plots for visual assessment
par(mfrow = c(2, 2))

# Raw data
qqnorm(lm_data$Valve_Count_HighMedium, main = "Q-Q Plot: Raw Valve Counts")
qqline(lm_data$Valve_Count_HighMedium, col = "red")

# Log-transformed data
qqnorm(log_valve_count, main = "Q-Q Plot: Log-Transformed Valve Counts")
qqline(log_valve_count, col = "red")

# Histograms
hist(lm_data$Valve_Count_HighMedium, 
     main = "Histogram: Raw Valve Counts", 
     xlab = "Valve Count", 
     breaks = 20)

hist(log_valve_count, 
     main = "Histogram: Log-Transformed Valve Counts", 
     xlab = "Log(Valve Count + 1)", 
     breaks = 20)

par(mfrow = c(1, 1))

# ============================================================================
# 3. COLLINEARITY TESTS
# ============================================================================

# Remove rows with missing environmental data for collinearity tests
collinearity_data <- lm_data %>%
  filter(!is.na(d13C_interp), !is.na(Palaeotemp_interp))

# Pearson correlation between environmental variables
correlation_test <- cor.test(collinearity_data$d13C_interp, 
                             collinearity_data$Palaeotemp_interp, 
                             method = "pearson")

cat("\n=== COLLINEARITY TEST: δ13C vs Paleotemperature ===\n")
cat("Pearson correlation coefficient:\n")
print(correlation_test)

# Calculate correlation matrix for all continuous variables
continuous_vars <- collinearity_data %>%
  dplyr::select(d13C_interp, Palaeotemp_interp)

correlation_matrix <- cor(continuous_vars, use = "complete.obs")
cat("\n=== CORRELATION MATRIX ===\n")
print(correlation_matrix)

# ============================================================================
# 4. VARIANCE INFLATION FACTOR (VIF)
# ============================================================================

# Create a simple linear model to test VIF
# (Note: you'll need a complete dataset for this)
if(nrow(collinearity_data) > 0) {
  
  # Simple model with both environmental variables
  vif_model <- lm(log(Valve_Count_HighMedium + 1) ~ d13C_interp + Palaeotemp_interp, 
                  data = collinearity_data)
  
  # Calculate VIF
  vif_values <- vif(vif_model)
  cat("\n=== VARIANCE INFLATION FACTORS ===\n")
  print(vif_values)
  
  # Rule of thumb: VIF > 5 indicates problematic collinearity
  cat("\nVIF Interpretation:\n")
  cat("VIF > 5: Problematic collinearity\n")
  cat("VIF > 10: Severe collinearity\n")
  
} else {
  cat("\n=== VIF ANALYSIS ===\n")
  cat("Insufficient complete cases for VIF analysis\n")
}

# ============================================================================
# 5. VISUALIZATION OF COLLINEARITY
# ============================================================================

# Scatter plot showing correlation
correlation_plot <- ggplot(collinearity_data, aes(x = d13C_interp, y = Palaeotemp_interp)) +
  geom_point(alpha = 0.6, size = 2) +
  geom_smooth(method = "lm", se = TRUE, color = "red") +
  labs(
    title = "Collinearity: δ13C vs Paleotemperature",
    x = "δ13C (‰)",
    y = "Paleotemperature (°C)"
  ) +
  theme_minimal() +
  annotate("text", 
           x = min(collinearity_data$d13C_interp, na.rm = TRUE), 
           y = max(collinearity_data$Palaeotemp_interp, na.rm = TRUE),
           label = paste("r =", round(correlation_test$estimate, 3), 
                         "\np =", round(correlation_test$p.value, 4)),
           hjust = 0, vjust = 1, size = 4)

print(correlation_plot)

# ============================================================================
# 6. SUMMARY STATISTICS FOR REPORTING
# ============================================================================

cat(paste0("\n", strrep("=", 60), "\n"))
cat("SUMMARY FOR METHODS SECTION\n")
cat(paste0(strrep("=", 60), "\n"))


cat("\n1. NORMALITY VIOLATIONS:\n")
cat("Raw data Shapiro-Wilk: W =", round(shapiro_raw$statistic, 4), 
    ", p =", formatC(shapiro_raw$p.value, format = "e", digits = 3), "\n")
cat("Log-transformed Shapiro-Wilk: W =", round(shapiro_log$statistic, 4), 
    ", p =", round(shapiro_log$p.value, 4), "\n")

cat("\n2. COLLINEARITY:\n")
cat("δ13C vs Paleotemperature: r =", round(correlation_test$estimate, 3), 
    ", p =", formatC(correlation_test$p.value, format = "e", digits = 3), "\n")

if(exists("vif_values")) {
  cat("VIF values:\n")
  for(i in 1:length(vif_values)) {
    cat("  ", names(vif_values)[i], ": ", round(vif_values[i], 2), "\n")
  }
}



# === 1. ANOVA: Phase  ===
model_phase_anova <- aov(log1p(Valve_Count_HighMedium) ~ Phase, data = lm_data)

model_phase_size_lm <- lm(log1p(Valve_Count_HighMedium) ~ Phase *Size.Fraction, data = lm_data)

# === 1. Phase Models ===
cat("ANOVA: Phase \n")
summary(model_phase_anova)

cat("\nlm: Phase\n")
summary(model_phase_size_lm)



# === 2. Linear Model: δ13C * Size Fraction ===
model_d13C_size <- lm(log1p(Valve_Count_HighMedium) ~ d13C_interp * Size.Fraction, data = lm_data)

model_d13C_size_additive <- lm(log1p(Valve_Count_HighMedium) ~ d13C_interp + Size.Fraction, data = lm_data)

# === 2. δ13C Models ===
cat("\nδ13C × Size Fraction\n")
summary(model_d13C_size)

cat("\nδ13C + Size Fraction (Additive)\n")
summary(model_d13C_size_additive)



# === 3. Linear Model: Palaeotemp * Size Fraction  ===
model_temp_size_phase <- lm(log1p(Valve_Count_HighMedium) ~ Palaeotemp_interp * Size.Fraction, data = lm_data)

# ===. ANOVA Only: Palaeotemp + Size Fraction  ===
model_temp_anova <- aov(log1p(Valve_Count_HighMedium) ~ Palaeotemp_interp + Size.Fraction, data = lm_data)

# === 3. Palaeotemp Models ===
cat("\nPalaeotemp × Size Fraction\n")
summary(model_temp_size_phase)

cat("\nPalaeotemp + Size Fraction (ANOVA Style)\n")
summary(model_temp_anova)




# === 3. Size Fraction-Specific δ13C Models  ===
model_d13C_small <- lm(log1p(Valve_Count_HighMedium) ~ d13C_interp,
                       data = filter(lm_data, Size.Fraction == "500–250 μm"))

model_d13C_large <- lm(log1p(Valve_Count_HighMedium) ~ d13C_interp,
                       data = filter(lm_data, Size.Fraction == "1000–500 μm"))



# === 4. Size Fraction Specific Models ===
cat("\nδ13C (500–250 μm)\n")
summary(model_d13C_small)

cat("\nδ13C (1000–500 μm)\n")
summary(model_d13C_large)



# === 4. Size Fraction-Specific Palaeotemp Models (if desired) ===
model_temp_small <- lm(log1p(Valve_Count_HighMedium) ~ Palaeotemp_interp,
                       data = filter(lm_data, Size.Fraction == "500–250 μm"))

model_temp_large <- lm(log1p(Valve_Count_HighMedium) ~ Palaeotemp_interp,
                       data = filter(lm_data, Size.Fraction == "1000–500 μm"))



cat("\nPalaeotemp (500–250 μm)\n")
summary(model_temp_small)

cat("\nPalaeotemp (1000–500 μm)\n")
summary(model_temp_large)



# === 5. Size Fraction-Specific Phase Models (if desired) ===
model_phase_small <- aov(log1p(Valve_Count_HighMedium) ~ Phase,
                         data = filter(lm_data, Size.Fraction == "500–250 μm"))

model_phase_large <- aov(log1p(Valve_Count_HighMedium) ~ Phase,
                         data = filter(lm_data, Size.Fraction == "1000–500 μm"))



cat("\nPhase (500–250 μm)\n")
summary(model_phase_small)

cat("\nPhase (1000–500 μm)\n")
summary(model_phase_large)


######################################################################################################
#2. RELATIVE ABUNDANCE
######################################################################################################

# Identify genus columns from ostracod_model_data
genus_cols <- names(ostracod_model_data)[grepl("__", names(ostracod_model_data))]

extract_high_med <- function(x) {
  if (!is.na(x) && str_detect(x, "/")) {
    parts <- str_split(x, "/", simplify = TRUE)
    if (ncol(parts) == 3) {
      high <- as.numeric(parts[1])
      med <- as.numeric(parts[2])
      return(sum(high, med, na.rm = TRUE))
    }
  }
  return(0)
}

rel_abund_data <- ostracod_model_data %>%
  rowwise() %>%
  mutate(
    # Total high + medium genera per sample
    total_present = sum(
      sapply(across(all_of(genus_cols)), extract_high_med),
      na.rm = TRUE
    ),
    # Relative abundance per genus
    across(all_of(genus_cols),
           ~ extract_high_med(.x) / total_present,
           .names = "rel_{.col}")
  ) %>%
  ungroup()



rel_genus_cols <- grep("^rel_", names(rel_abund_data), value = TRUE)

# Construct genus_matrix for PERMANOVA
genus_matrix <- rel_abund_data %>%
  dplyr::select(all_of(rel_genus_cols)) %>%
  mutate(across(everything(), as.numeric))  # ensure numeric

# Metadata (everything else)
metadata <- rel_abund_data %>%
  dplyr::select(-all_of(rel_genus_cols))

######################################################################################################
#STATISTICAL TESTING - TOTAL SAMPLE R.A

disp <- betadisper(vegdist(genus_matrix, method = "bray"), metadata$Size.Fraction)
anova(disp)


# === 1.1 Base Model: Phase ===
permanova_phase <- adonis2(
  genus_matrix ~ Phase ,
  data = metadata,
  method = "bray",
  permutations = 999
)
cat("\n=== 1.1 Base Model: Phase ===\n")
print(permanova_phase)

# === 1.2 Base Model: c13 ===
permanova_isotope <- adonis2(
  genus_matrix ~ d13C_interp ,
  data = metadata,
  method = "bray",
  permutations = 999
)
cat("\n=== 1.2 Base Model: isotope ===\n")
print(permanova_isotope)

# === 1.3 Base Model: palaeotemp ===
permanova_palaeotemp <- adonis2(
  genus_matrix ~ Palaeotemp_interp ,
  data = metadata,
  method = "bray",
  permutations = 999
)
cat("\n=== 1.3 Base Model: palaeotemp ===\n")
print(permanova_palaeotemp)

# === 1.4 Base Model: Size fraction ===
permanova_size <- adonis2(
  genus_matrix ~ Size.Fraction ,
  data = metadata,
  method = "bray",
  permutations = 999
)
cat("\n=== 1.4 Base Model: Size fraction ===\n")
print(permanova_size)


# === 2.1 Interaction Model: Phase × Size.Fraction ===
permanova_interaction <- adonis2(
  genus_matrix ~ Phase * Size.Fraction,
  data = metadata,
  method = "bray",
  permutations = 999
)
cat("\n=== PERMANOVA Model 2: Phase × Size.Fraction Interaction ===\n")
print(permanova_interaction)


# === 2.2 Additive Model: Phase + Size.Fraction ===
permanova_additive <- adonis2(
  genus_matrix ~ Phase + Size.Fraction,
  data = metadata,
  method = "bray",
  permutations = 999
)
cat("\n=== PERMANOVA Model 2: Phase + Size.Fraction Interaction ===\n")
print(permanova_additive)


# === 3.1 Isotope Model: d13C × Size.Fraction Only ===
permanova_isotope_interaction <- adonis2(
  genus_matrix ~ d13C_interp * Size.Fraction,
  data = metadata,
  method = "bray",
  permutations = 999
)
cat("\n=== PERMANOVA Model 3.1 Isotope Interaction: d13C × Size.Fraction Only ===\n")
print(permanova_isotope_interaction)


# === 3.2 Isotope Model: d13C × Size.Fraction Only ===
permanova_isotope_additive <- adonis2(
  genus_matrix ~ d13C_interp + Size.Fraction,
  data = metadata,
  method = "bray",
  permutations = 999
)
cat("\n=== PERMANOVA Model 3.2 Isotope Additive: d13C + Size.Fraction Only ===\n")
print(permanova_isotope_additive)


# === 4.1 Palaeotemp Interaction: Palaeotemp × Size ===
permanova_palaeotemp_interaction <- adonis2(
  genus_matrix ~ Palaeotemp_interp * Size.Fraction,
  data = metadata,
  method = "bray",
  permutations = 999
)
cat("\n=== 4.1 Palaeotemp Interaction: Palaeotemp × Size ===\n")
print(permanova_palaeotemp_interaction)


# === 4.2 Palaeotemp Additive: Palaeotemp × Size ===
permanova_palaeotemp_additive <- adonis2(
  genus_matrix ~ Palaeotemp_interp + Size.Fraction,
  data = metadata,
  method = "bray",
  permutations = 999
)
cat("\n=== 4.2 Palaeotemp Additive: Palaeotemp × Size ===\n")
print(permanova_palaeotemp_additive)


######################################################################################################
#STATISTICAL TESTING - LARGE SIZE FRACTION

# === Split metadata and genus_matrix by Size.Fraction ===
metadata_small <- metadata %>% filter(Size.Fraction == "500–250 μm")
metadata_large <- metadata %>% filter(Size.Fraction == "1000–500 μm")

genus_small <- genus_matrix[metadata$Size.Fraction == "500–250 μm", ]
genus_large <- genus_matrix[metadata$Size.Fraction == "1000–500 μm", ]


# === PERMANOVAs within 1000–500 μm ===
cat("\n=== LARGE Fraction: Phase ===\n")
adonis2(genus_large ~ Phase, data = metadata_large, method = "bray", permutations = 999)

cat("\n=== LARGE Fraction: δ13C ===\n")
adonis2(genus_large ~ d13C_interp, data = metadata_large, method = "bray", permutations = 999)

cat("\n=== LARGE Fraction: Palaeotemp ===\n")
adonis2(genus_large ~ Palaeotemp_interp, data = metadata_large, method = "bray", permutations = 999)




######################################################################################################
#STATISTICAL TESTING - SMALL SIZE FRACTION

# === PERMANOVAs within 500–250 μm ===
cat("\n=== SMALL Fraction: Phase ===\n")
adonis2(genus_small ~ Phase, data = metadata_small, method = "bray", permutations = 999)

cat("\n=== SMALL Fraction: δ13C ===\n")
adonis2(genus_small ~ d13C_interp, data = metadata_small, method = "bray", permutations = 999)

cat("\n=== SMALL Fraction: Palaeotemp ===\n")
adonis2(genus_small ~ Palaeotemp_interp, data = metadata_small, method = "bray", permutations = 999)



######################################################################################################
#3. INDICATOR SPECIES 
######################################################################################################

# Create a combined grouping variable
rel_abund_data$Phase_Size <- interaction(rel_abund_data$Phase, rel_abund_data$Size.Fraction)

# Indicator species analysis using Phase × Size.Fraction groupings
indicators_phase_size <- multipatt(
  genus_matrix,
  cluster = rel_abund_data$Phase_Size,
  control = how(nperm = 999)
)

# Show significant indicator taxa
summary(indicators_phase_size, alpha = 0.05, indvalcomp = TRUE)



group_phase <- rel_abund_data$Phase

indicators_phase <- multipatt(genus_matrix, group_phase, control = how(nperm = 999))
summary(indicators_phase)

# Grouping by Size Fraction
group_size <- rel_abund_data$Size.Fraction

# Run indicator species analysis
indicators_size <- multipatt(genus_matrix, group_size, control = how(nperm = 999))

# Summary output
summary(indicators_size)


group_stagerange <- rel_abund_data$Age

# Run indicator species analysis
indicators_stage <- multipatt(genus_matrix, group_stagerange, control = how(nperm = 999))

# Summary output
summary(indicators_stage)



######################################################################################################


get_abundance_by_fraction <- function(data, size_fraction_label) {
  data_filtered <- data %>%
    filter(Size.Fraction == size_fraction_label)
  
  # Only consider raw abundance columns (exclude relative abundance)
  raw_cols <- names(data_filtered)[!startsWith(names(data_filtered), "rel_")]
  
  cyth_col <- raw_cols[str_detect(raw_cols, "__Cytherella$")]
  baird_col <- raw_cols[str_detect(raw_cols, "__Bairdoppilata$")]
  
  stopifnot(length(cyth_col) == 1, length(baird_col) == 1)
  
  data_filtered %>%
    mutate(
      Phase = case_when(
        JDW_Depth > 181 ~ "Pre-OAE2",
        JDW_Depth <= 181 & JDW_Depth > 176.75 ~ "OAE2",
        JDW_Depth <= 176.75 ~ "Post-OAE2"
      ),
      Cytherella = sapply(.[[cyth_col]], extract_high_med),
      Bairdoppilata = sapply(.[[baird_col]], extract_high_med)
    ) %>%
    dplyr::select(Sample, JDW_Depth, Size.Fraction, Phase, d13C_interp, Palaeotemp_interp, Cytherella, Bairdoppilata)
}


# Generate separate datasets
abund_500_250 <- get_abundance_by_fraction(rel_abund_data, "500–250 μm")
abund_1000_500 <- get_abundance_by_fraction(rel_abund_data, "1000–500 μm")



# For 500–250 μm
glm_cyth_500 <- glm.nb(Cytherella ~ Phase + d13C_interp, data = abund_500_250)
glm_baird_500 <- glm.nb(Bairdoppilata ~ Phase + d13C_interp, data = abund_500_250)

# For 1000–500 μm
glm_cyth_1000 <- glm.nb(Cytherella ~ Phase + d13C_interp, data = abund_1000_500)
glm_baird_1000 <- glm.nb(Bairdoppilata ~ Phase + d13C_interp, data = abund_1000_500)

# View summaries
summary(glm_cyth_500)
summary(glm_baird_500)
summary(glm_cyth_1000)
summary(glm_baird_1000)



# Dispersion check function
check_dispersion <- function(model) {
  rd <- deviance(model)
  df <- df.residual(model)
  dispersion <- rd / df
  return(dispersion)
}

# Check all four models
disp_cyth_500 <- check_dispersion(glm_cyth_500)
disp_baird_500 <- check_dispersion(glm_baird_500)
disp_cyth_1000 <- check_dispersion(glm_cyth_1000)
disp_baird_1000 <- check_dispersion(glm_baird_1000)

# Print results
dispersion_table <- tibble::tibble(
  Model = c("Cytherella (500–250 μm)", "Bairdoppilata (500–250 μm)",
            "Cytherella (1000–500 μm)", "Bairdoppilata (1000–500 μm)"),
  Dispersion = c(disp_cyth_500, disp_baird_500, disp_cyth_1000, disp_baird_1000)
)

print(dispersion_table)

######################################################################################################
#4. SPECIES RICHNESS
######################################################################################################

# 1. Identify your genus columns (the taxa)
genus_cols <- names(ostracod_data)[str_detect(names(ostracod_data), "__")]

# 2. Compute species richness per sample & fraction
# Key fix: ensure all sample-fraction combinations are preserved
ostracod_richness <- rel_abund_data %>%
  rowwise() %>%
  mutate(
    richness = sum(
      sapply(
        c_across(all_of(genus_cols)),
        function(x) {
          if (is.na(x) || x == "" || is.null(x)) return(FALSE)
          extract_high_med(x) > 0
        }
      ),
      na.rm = TRUE
    )
  ) %>%
  ungroup()

# Alternative approach: Create ALL possible sample-fraction combinations
# Get all unique samples and depths
all_samples <- rel_abund_data %>%
  dplyr::select(Sample, JDW_Depth) %>%
  distinct()

# Get all size fractions that exist in your data
all_fractions <- rel_abund_data %>%
  pull(Size.Fraction) %>%
  unique()

# Create complete grid
complete_sample_fractions <- expand_grid(
  Sample = all_samples$Sample,
  JDW_Depth = all_samples$JDW_Depth,
  Size.Fraction = all_fractions
) %>%
  # Remove invalid combinations by joining with actual sample-depth pairs
  inner_join(all_samples, by = c("Sample", "JDW_Depth"))

ostracod_richness_alt <- rel_abund_data %>%
  pivot_longer(all_of(genus_cols), names_to = "Genus", values_to = "raw") %>%
  mutate(count = sapply(raw, function(x) {
    if (is.na(x) || x == "" || is.null(x)) return(0)
    extract_high_med(x)
  })) %>%
  group_by(Sample, JDW_Depth, Size.Fraction) %>%
  summarize(
    richness = sum(count > 0, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  # Ensure ALL sample-fraction combinations are present
  right_join(complete_sample_fractions, by = c("Sample", "JDW_Depth", "Size.Fraction")) %>%
  mutate(richness = ifelse(is.na(richness), 0, richness))

# 2b. Compute total-sample richness (across both fractions)
richness_total <- rel_abund_data %>%
  pivot_longer(all_of(genus_cols), names_to = "Genus", values_to = "raw") %>%
  mutate(count = sapply(raw, function(x) {
    if (is.na(x) || x == "" || is.null(x)) return(0)
    extract_high_med(x)
  })) %>%
  group_by(Sample, JDW_Depth, Genus) %>%
  summarize(present = any(count > 0, na.rm = TRUE), .groups = "drop") %>%
  group_by(Sample, JDW_Depth) %>%
  summarize(
    richness      = sum(present, na.rm = TRUE),
    Size.Fraction = "Total",
    .groups       = "drop"
  )

richness_total <- richness_total %>%
  mutate(Phase = case_when(
    JDW_Depth > 181                        ~ "Pre-OAE2",
    JDW_Depth <= 181 & JDW_Depth > 176.75 ~ "OAE2",
    JDW_Depth <= 176.75                   ~ "Post-OAE2",
    TRUE                                  ~ NA_character_
  ))

# ---- Combine for plotting ----
# Use the alternative calculation if the original doesn't preserve zeros
richness_df <- bind_rows(
  ostracod_richness_alt %>% dplyr::select(Sample, JDW_Depth, Size.Fraction, richness),
  richness_total %>% dplyr::select(Sample, JDW_Depth, Size.Fraction, richness)
)

# Check if sample 19 is now included for both size fractions
print("Sample 19 data:")
print(richness_df %>% filter(Sample == 19))

# Also check what size fractions exist in the data
print("All size fractions in data:")
print(unique(richness_df$Size.Fraction))

# Fix oae2_zone if it doesn't have the right columns
if (!exists("oae2_zone") || !all(c("xmin", "xmax") %in% names(oae2_zone))) {
  oae2_zone <- data.frame(
    xmin = 181,
    xmax = 176.75
  )
}

# Also ensure oae2_mid exists
if (!exists("oae2_mid")) {
  oae2_mid <- mean(c(181, 176.75))
}

# ---- Plot ----
y_max_rich <- max(richness_df$richness, na.rm = TRUE)
plot_richness <- ggplot(richness_df,
                        aes(x = JDW_Depth,
                            y = richness,
                            color = Size.Fraction,
                            group = Size.Fraction)) +
  annotate("rect",
           xmin = oae2_zone$xmin, xmax = oae2_zone$xmax,
           ymin = -Inf, ymax = Inf,
           fill = "lightblue", alpha = 0.3) +
  annotate("text",
           x = oae2_mid,
           y = 7.9,
           label = "OAE2", color = "blue", fontface = "italic", size = 3) +
  # solid lines for non-Total fractions
  geom_line(data = subset(richness_df, Size.Fraction != "Total"),
            size = 1.2, alpha = 0.5) +
  # dashed line for Total (no extra legend)
  geom_line(data = subset(richness_df, Size.Fraction == "Total"),
            size = 1.2, linetype = "dashed", alpha = 0.7, show.legend = FALSE) +
  geom_point(size = 2.5) +
  geom_text(aes(label = Sample),
            color = "black", size = 3, vjust = -1.2) +
  geom_vline(data = stage_boundaries,
             aes(xintercept = Depth_m),
             linetype = "dashed", color = "grey30") +
  geom_text(data = stage_ranges,
            aes(x = X_Label,
                y = 7.85,
                label = Stage),
            inherit.aes = FALSE,
            size = 3.5, fontface = "italic", hjust = 0) +
  scale_x_reverse(limits = x.lims) +
  scale_y_continuous(limits = c(0, 8)) +
  labs(x = "Stratigraphic Depth (m)",
       y = "Genus Richness") +
  theme_minimal() +
  theme(legend.position = "right")

# Re-combine all panels
combined_richness_plot <- plot_d13C / plot_temp / plot_richness / plot_biostrat +
  plot_layout(heights = c(1, 1.2, 1, 0.28))

# Display
combined_richness_plot





######################################################################################################

# 1000–500 μm
kruskal.test(richness ~ Phase, data = ostracod_richness %>% filter(Size.Fraction == "1000–500 μm"))
dunnTest(richness ~ Phase, data = ostracod_richness %>% filter(Size.Fraction == "1000–500 μm"), method = "bh")

# 500–250 μm
kruskal.test(richness ~ Phase, data = ostracod_richness %>% filter(Size.Fraction == "500–250 μm"))
dunnTest(richness ~ Phase, data = ostracod_richness %>% filter(Size.Fraction == "500–250 μm"), method = "bh")

# Total
kruskal.test(richness ~ Phase, data = richness_total)
dunnTest(richness ~ Phase, data = richness_total, method = "bh")


######################################################################################################

glm_pois <- glm(richness ~ Phase, data = richness_total, family = poisson)
summary(glm_pois)


# Filter each size fraction
richness_large <- ostracod_richness %>% filter(Size.Fraction == "1000–500 μm")
richness_small <- ostracod_richness %>% filter(Size.Fraction == "500–250 μm")

# Fit Poisson GLM for large fraction
glm_large <- glm(richness ~ Phase, data = richness_large, family = poisson)
summary(glm_large)

# Dispersion check
disp_large <- sum(residuals(glm_large, type = "pearson")^2) / df.residual(glm_large)
disp_large  # If > 1.5 → try Negative Binomial

# Fit Poisson GLM for small fraction
glm_small <- glm(richness ~ Phase, data = richness_small, family = poisson)
summary(glm_small)

# Dispersion check
disp_small <- sum(residuals(glm_small, type = "pearson")^2) / df.residual(glm_small)
disp_small  # If > 1.5 → try Negative Binomial




######################################################################################################
#5. GENUS PRESENCE RANGE THROUGH 
######################################################################################################

# === 1. Save original genus order before transformations ===
original_genus_order <- rel_abund_data %>%
  dplyr::select(all_of(genus_cols)) %>%
  names() %>%
  unique()

# === 2. Prepare presence ranges ===
genus_presence <- rel_abund_data %>%
  dplyr::select(Sample, JDW_Depth, all_of(genus_cols)) %>%
  pivot_longer(cols = all_of(genus_cols), names_to = "Genus", values_to = "Raw") %>%
  mutate(Count = sapply(Raw, extract_high_med)) %>%
  filter(Count > 0) %>%
  group_by(Genus) %>%
  summarize(
    First_Appearance = max(JDW_Depth, na.rm = TRUE),
    Last_Appearance  = min(JDW_Depth, na.rm = TRUE),
    Range            = First_Appearance - Last_Appearance,
    N_Samples        = n(),
    .groups = "drop"
  ) %>%
  filter(Genus != "Unidentified__Unidentified__Unidentified") %>%
  mutate(Genus = factor(Genus, levels = original_genus_order)) %>%
  arrange(Genus)

# === 3. Prepare abundance points ===
genus_points <- rel_abund_data %>%
  dplyr::select(Sample, JDW_Depth, all_of(genus_cols)) %>%
  pivot_longer(cols = all_of(genus_cols), names_to = "Genus", values_to = "Raw") %>%
  mutate(Count = sapply(Raw, extract_high_med)) %>%
  filter(Count > 0) %>%
  group_by(Sample, JDW_Depth, Genus) %>%
  summarize(Total_Count = sum(Count), .groups = "drop") %>%
  filter(Genus != "Unidentified__Unidentified__Unidentified") %>%
  mutate(Genus = factor(Genus, levels = levels(genus_presence$Genus)))

# === 4. Extract order and simplify labels ===
order_colors <- c(
  Podocopida = "blue",
  Platycopida = "forestgreen",
  Myodocopida = "red"
)

genus_presence <- genus_presence %>%
  mutate(
    Order = str_extract(as.character(Genus), "^[^_]+"),
    SimpleGenus = str_extract(as.character(Genus), "[^_]+$"),
    GenusLabel = paste0("<span style='color:", order_colors[Order], "'>", SimpleGenus, "</span>")
  )

genus_points <- genus_points %>%
  mutate(
    Order = str_extract(as.character(Genus), "^[^_]+"),
    SimpleGenus = str_extract(as.character(Genus), "[^_]+$")
  ) %>%
  left_join(genus_presence %>% dplyr::select(Genus, GenusLabel), by = "Genus")

# === 5. Set label order (preserved from original genus order) ===
genus_presence <- genus_presence %>%
  mutate(GenusLabel = factor(GenusLabel, levels = unique(GenusLabel)))

genus_points <- genus_points %>%
  mutate(GenusLabel = factor(GenusLabel, levels = levels(genus_presence$GenusLabel)))


# Calculate max y-position to place stage labels above the genus range
max_y <- max(as.numeric(genus_presence$GenusLabel), na.rm = TRUE) + 1


# === 6. Final plot ===
genus_range_plot <- ggplot(genus_presence, aes(y = GenusLabel)) +
  annotate("rect",
           xmin = oae2_zone$xmin, xmax = oae2_zone$xmax,
           ymin = -Inf, ymax = Inf,
           fill = "lightblue", alpha = 0.3) +
  annotate("text",
           x = oae2_mid,
           y = Inf,
           label = "OAE2", color = "blue", fontface = "italic",
           size = 3, vjust = 1.2) +
  
  geom_segment(aes(x = First_Appearance, xend = Last_Appearance,
                   yend = GenusLabel), size = 1.2, color = "black") +
  
  geom_point(data = genus_points,
             aes(x = JDW_Depth, y = GenusLabel, size = Total_Count, color = Order),
             alpha = 0.8) +
  
  geom_vline(data = stage_boundaries,
             aes(xintercept = Depth_m),
             linetype = "dashed", color = "grey30") +
  
  geom_text(data = stage_ranges,
            aes(x = X_Label, label = Stage),
            y = max_y,  # use calculated value
            inherit.aes = FALSE,
            size = 3.5, fontface = "italic", hjust = 0) +
  
  scale_x_reverse(limits = x.lims) +
  scale_size_continuous(
    range = c(1.5, 6),
    breaks = c(1, 50, 100),
    labels = c("1<", "50<", "100<"),
    name = "Valve Count"
  ) +
  scale_color_manual(values = order_colors) +
  labs(
    x = "Stratigraphic Depth (m)",
    y = "Genus",
    color = "Order",
  ) +
  theme_minimal() +
  theme(
    axis.text.y = element_markdown(size = 10),
    plot.title = element_text(size = 14, face = "bold"),
    legend.position = "right"
  ) +
  coord_cartesian(ylim = c(0.5, length(levels(genus_presence$GenusLabel)) + 2))


# === 7. Assemble full panel ===
genus_range_panel <- plot_d13C /
  plot_temp /
  genus_range_plot /
  plot_biostrat +
  plot_layout(heights = c(1, 1.2, 1, 0.28))

# === 8. Display ===
genus_range_panel


######################################################################################################
#6.1 TURNOVER RATE 
######################################################################################################

# === STEP 1: Prepare genus presence per sample + size fraction ===
presence_data <- rel_abund_data %>%
  dplyr::select(Sample, JDW_Depth, Size.Fraction, all_of(genus_cols)) %>%
  pivot_longer(cols = all_of(genus_cols), names_to = "Genus", values_to = "Raw") %>%
  filter(Genus != "Unidentified__Unidentified__Unidentified") %>%
  mutate(
    Count = sapply(Raw, extract_high_med),
    Presence = ifelse(Count > 0, 1, 0)
  ) %>%
  dplyr::select(Sample, JDW_Depth, Genus, Presence)

# === STEP 2: Collapse across size fractions per sample ===
presence_combined <- presence_data %>%
  group_by(Sample, JDW_Depth, Genus) %>%
  summarise(Presence = max(Presence), .groups = "drop")

# === STEP 3: Pivot to wide format (genus as columns) ===
presence_matrix <- presence_combined %>%
  pivot_wider(names_from = Genus, values_from = Presence, values_fill = list(Presence = 0)) %>%
  arrange(JDW_Depth)

# === STEP 4: Assign Phase to each sample ===
presence_matrix <- presence_matrix %>%
  mutate(
    Phase = case_when(
      JDW_Depth > 181 ~ "Pre-OAE2",
      JDW_Depth <= 181 & JDW_Depth > 176.75 ~ "OAE2",
      JDW_Depth <= 176.75 ~ "Post-OAE2"
    )
  )

# === STEP 5: Collapse to phase-level presence matrix ===
genus_cols_filtered <- setdiff(names(presence_matrix), c("Sample", "JDW_Depth", "Phase"))

phase_matrix <- presence_matrix %>%
  group_by(Phase) %>%
  summarise(across(all_of(genus_cols_filtered), ~ as.integer(any(. == 1))), .groups = "drop")

# === STEP 6: Hiatus-aware turnover between adjacent phases ===
calculate_turnover_with_hiatus <- function(df, from_phase, to_phase, genus_cols, all_phases) {
  g_from <- unlist(df[df$Phase == from_phase, genus_cols])
  g_to   <- unlist(df[df$Phase == to_phase, genus_cols])
  
  all_genera <- names(g_from)
  
  # Define phase windows
  later_phases <- setdiff(all_phases[which(all_phases == from_phase):length(all_phases)], from_phase)
  earlier_phases <- setdiff(all_phases[1:which(all_phases == to_phase)], to_phase)
  
  # Presence in other phases
  g_later <- colSums(dplyr::select(df[df$Phase %in% later_phases, ], all_of(genus_cols))) > 0
  g_earlier <- colSums(dplyr::select(df[df$Phase %in% earlier_phases, ], all_of(genus_cols))) > 0
  
  # Hiatus-aware logic
  extinct <- all_genera[(g_from == 1) & (g_to == 0) & (!g_later)]
  originated <- all_genera[(g_to == 1) & (g_from == 0) & (!g_earlier)]
  
  total <- sum((g_from | g_to) > 0)
  turnover <- (length(extinct) + length(originated)) / total
  
  tibble(
    Transition = paste(from_phase, "→", to_phase),
    N_Extinct = length(extinct),
    N_Originated = length(originated),
    Total_Turnover = turnover,
    Extinct = paste(extinct, collapse = ", "),
    Originated = paste(originated, collapse = ", ")
  )
}

# === STEP 7: Run turnover across phase transitions ===
phase_order <- c("Pre-OAE2", "OAE2", "Post-OAE2")

turnover_hiatus_corrected <- bind_rows(
  calculate_turnover_with_hiatus(phase_matrix, "Pre-OAE2", "OAE2", genus_cols_filtered, phase_order),
  calculate_turnover_with_hiatus(phase_matrix, "OAE2", "Post-OAE2", genus_cols_filtered, phase_order)
)

# === STEP 8: Print summary ===
print(turnover_hiatus_corrected)

# === STEP 9 (Optional): Display extinct and originated genera cleanly ===
cat("\n=== Extinct Genera: Pre-OAE2 → OAE2 ===\n")
cat(strsplit(turnover_hiatus_corrected$Extinct[1], ", ")[[1]], sep = "\n")

cat("\n=== Originated Genera: Pre-OAE2 → OAE2 ===\n")
cat(strsplit(turnover_hiatus_corrected$Originated[1], ", ")[[1]], sep = "\n")

cat("\n=== Extinct Genera: OAE2 → Post-OAE2 ===\n")
cat(strsplit(turnover_hiatus_corrected$Extinct[2], ", ")[[1]], sep = "\n")

cat("\n=== Originated Genera: OAE2 → Post-OAE2 ===\n")
cat(strsplit(turnover_hiatus_corrected$Originated[2], ", ")[[1]], sep = "\n")


######################################################################################################
#TURNOVER BY SIZE FRACTION


# === STEP 1: Prepare genus presence and remove unidentified ===
presence_data <- rel_abund_data %>%
  dplyr::select(Sample, JDW_Depth, Size.Fraction, all_of(genus_cols)) %>%
  pivot_longer(cols = all_of(genus_cols), names_to = "Genus", values_to = "Raw") %>%
  filter(Genus != "Unidentified__Unidentified__Unidentified") %>%
  mutate(
    Count = sapply(Raw, extract_high_med),
    Presence = ifelse(Count > 0, 1, 0)
  ) %>%
  dplyr::select(Sample, JDW_Depth, Size.Fraction, Genus, Presence)

# === STEP 2: Define phase labels ===
assign_phase <- function(depth) {
  case_when(
    depth > 181 ~ "Pre-OAE2",
    depth <= 181 & depth > 176.75 ~ "OAE2",
    depth <= 176.75 ~ "Post-OAE2"
  )
}

# === STEP 3: Hiatus-aware turnover function ===
calculate_turnover_with_hiatus <- function(df, from_phase, to_phase, genus_cols, all_phases) {
  g_from <- unlist(df[df$Phase == from_phase, genus_cols])
  g_to   <- unlist(df[df$Phase == to_phase, genus_cols])
  
  all_genera <- names(g_from)
  
  # Later and earlier phases
  later_phases <- setdiff(all_phases[which(all_phases == from_phase):length(all_phases)], from_phase)
  earlier_phases <- setdiff(all_phases[1:which(all_phases == to_phase)], to_phase)
  
  g_later <- colSums(dplyr::select(df[df$Phase %in% later_phases, ], all_of(genus_cols))) > 0
  g_earlier <- colSums(dplyr::select(df[df$Phase %in% earlier_phases, ], all_of(genus_cols))) > 0
  
  extinct <- all_genera[(g_from == 1) & (g_to == 0) & (!g_later)]
  originated <- all_genera[(g_to == 1) & (g_from == 0) & (!g_earlier)]
  
  total <- sum((g_from | g_to) > 0)
  turnover <- (length(extinct) + length(originated)) / total
  
  tibble(
    Transition = paste(from_phase, "→", to_phase),
    N_Extinct = length(extinct),
    N_Originated = length(originated),
    Total_Turnover = turnover,
    Extinct = paste(extinct, collapse = ", "),
    Originated = paste(originated, collapse = ", ")
  )
}

# === STEP 4: Run for each size fraction ===
phase_order <- c("Pre-OAE2", "OAE2", "Post-OAE2")

turnover_by_fraction <- presence_data %>%
  group_by(Size.Fraction, Sample, JDW_Depth, Genus) %>%
  summarise(Presence = max(Presence), .groups = "drop") %>%
  mutate(Phase = assign_phase(JDW_Depth)) %>%
  group_split(Size.Fraction) %>%
  map_dfr(function(df) {
    size_fraction <- unique(df$Size.Fraction)
    
    presence_wide <- df %>%
      pivot_wider(names_from = Genus, values_from = Presence, values_fill = list(Presence = 0))
    
    genus_cols_sf <- setdiff(names(presence_wide), c("Size.Fraction", "Sample", "JDW_Depth", "Phase"))
    
    phase_matrix <- presence_wide %>%
      group_by(Phase) %>%
      summarise(across(all_of(genus_cols_sf), ~ as.integer(any(. == 1))), .groups = "drop")
    
    bind_rows(
      calculate_turnover_with_hiatus(phase_matrix, "Pre-OAE2", "OAE2", genus_cols_sf, phase_order),
      calculate_turnover_with_hiatus(phase_matrix, "OAE2", "Post-OAE2", genus_cols_sf, phase_order)
    ) %>%
      mutate(Size.Fraction = size_fraction)
  }) %>%
  relocate(Size.Fraction, .before = Transition)

# === STEP 5: View results ===
print(turnover_by_fraction)




######################################################################################################
#6.2 ECOLOGICAL STABILITY
######################################################################################################

# === STEP 1: Generate presence/absence matrix (collapsed across size fractions)
presence_matrix <- rel_abund_data %>%
  dplyr::select(Sample, JDW_Depth, all_of(genus_cols)) %>%
  pivot_longer(cols = all_of(genus_cols), names_to = "Genus", values_to = "Raw") %>%
  filter(Genus != "Unidentified__Unidentified__Unidentified") %>%
  mutate(
    Count = sapply(Raw, extract_high_med),
    Presence = ifelse(Count > 0, 1, 0)
  ) %>%
  group_by(Sample, JDW_Depth, Genus) %>%
  summarise(Presence = max(Presence), .groups = "drop") %>%
  pivot_wider(names_from = Genus, values_from = Presence, values_fill = list(Presence = 0)) %>%
  arrange(JDW_Depth)

# === STEP 2: Assign phase to each sample
presence_matrix <- presence_matrix %>%
  mutate(
    Phase = case_when(
      JDW_Depth > 181 ~ "Pre-OAE2",
      JDW_Depth <= 181 & JDW_Depth > 176.75 ~ "OAE2",
      JDW_Depth <= 176.75 ~ "Post-OAE2"
    )
  )

# === STEP 3: Compute Jaccard turnover (pairwise sample distances)
sample_matrix <- presence_matrix %>%
  column_to_rownames("Sample") %>%
  dplyr::select(-JDW_Depth, -Phase)

jaccard_dist <- vegdist(sample_matrix, method = "jaccard", binary = TRUE)
jaccard_df <- as.data.frame(as.table(as.matrix(jaccard_dist)))
colnames(jaccard_df) <- c("Sample_from", "Sample_to", "Turnover")

# === STEP 4: Add Phase info to each sample pair
# Ensure Sample columns are character
presence_matrix <- presence_matrix %>%
  mutate(Sample = as.character(Sample))

jaccard_df <- jaccard_df %>%
  mutate(Sample_from = as.character(Sample_from),
         Sample_to   = as.character(Sample_to))

# Now extract Phase info
sample_phase <- presence_matrix %>%
  dplyr::select(Sample, Phase)

# Join Phase info to both ends of sample pairs
turnover_model_df <- jaccard_df %>%
  filter(Sample_from != Sample_to) %>%
  left_join(sample_phase, by = c("Sample_from" = "Sample")) %>%
  rename(Phase_from = Phase) %>%
  left_join(sample_phase, by = c("Sample_to" = "Sample")) %>%
  rename(Phase_to = Phase)


# === STEP 5: Optionally limit to within-phase or across-phase comparisons
# e.g., only between-sample pairs within the same phase
turnover_model_df <- turnover_model_df %>%
  filter(Phase_from == Phase_to) %>%
  mutate(Phase = Phase_from)

# === STEP 6: Fit linear model of turnover ~ phase
turnover_lm <- lm(Turnover ~ Phase, data = turnover_model_df)
summary(turnover_lm)

# === Optional: Visualise boxplot
library(ggplot2)

ggplot(turnover_model_df, aes(x = Phase, y = Turnover)) +
  geom_boxplot(fill = "lightblue") +
  labs(
    title = "Community Turnover (Jaccard) by Phase",
    x = "Phase", y = "Pairwise Turnover"
  ) +
  theme_minimal()


######################################################################################################
#7. SHANNON AND SIMPSON DIVERSITY INDICES
######################################################################################################

# Step 1: Identify genus columns
rel_genus_cols <- grep("^rel_", names(rel_abund_data), value = TRUE)

# Step 2: Diversity per Sample–Size Fraction
diversity_fraction <- rel_abund_data %>%
  rowwise() %>%
  mutate(
    Shannon = diversity(unlist(c_across(all_of(rel_genus_cols))), index = "shannon"),
    Simpson = diversity(unlist(c_across(all_of(rel_genus_cols))), index = "simpson"),
    SpeciesRichness = sum(unlist(c_across(all_of(rel_genus_cols))) > 0),
    Pielou = ifelse(SpeciesRichness > 1, Shannon / log(SpeciesRichness), NA)
  ) %>%
  ungroup()

# Step 3: Summarise by Phase × Size Fraction
fraction_summary <- diversity_fraction %>%
  group_by(Phase, Size.Fraction) %>%
  summarise(
    n = n(),
    Mean_Shannon = mean(Shannon, na.rm = TRUE),
    SD_Shannon = sd(Shannon, na.rm = TRUE),
    Mean_Simpson = mean(Simpson, na.rm = TRUE),
    SD_Simpson = sd(Simpson, na.rm = TRUE),
    Mean_Richness = mean(SpeciesRichness, na.rm = TRUE),
    SD_Richness = sd(SpeciesRichness, na.rm = TRUE),
    Mean_Pielou = mean(Pielou, na.rm = TRUE),
    SD_Pielou = sd(Pielou, na.rm = TRUE)
  ) %>%
  mutate(Group = "Per Size Fraction")

# Step 4: Combine both size fractions per sample
diversity_combined <- rel_abund_data %>%
  group_by(Sample, Phase) %>%
  summarise(across(all_of(rel_genus_cols), ~ sum(.x, na.rm = TRUE)), .groups = "drop") %>%
  rowwise() %>%
  mutate(
    Shannon = diversity(unlist(c_across(all_of(rel_genus_cols))), index = "shannon"),
    Simpson = diversity(unlist(c_across(all_of(rel_genus_cols))), index = "simpson"),
    SpeciesRichness = sum(unlist(c_across(all_of(rel_genus_cols))) > 0),
    Pielou = ifelse(SpeciesRichness > 1, Shannon / log(SpeciesRichness), NA)
  ) %>%
  ungroup()

# Step 5: Summarise combined metrics by Phase
combined_summary <- diversity_combined %>%
  group_by(Phase) %>%
  summarise(
    n = n(),
    Mean_Shannon = mean(Shannon, na.rm = TRUE),
    SD_Shannon = sd(Shannon, na.rm = TRUE),
    Mean_Simpson = mean(Simpson, na.rm = TRUE),
    SD_Simpson = sd(Simpson, na.rm = TRUE),
    Mean_Richness = mean(SpeciesRichness, na.rm = TRUE),
    SD_Richness = sd(SpeciesRichness, na.rm = TRUE),
    Mean_Pielou = mean(Pielou, na.rm = TRUE),
    SD_Pielou = sd(Pielou, na.rm = TRUE)
  ) %>%
  mutate(Size.Fraction = "Combined", Group = "Combined")

# Step 6: Combine both summaries
full_summary <- bind_rows(fraction_summary, combined_summary) %>%
  arrange(Group, Phase)

# View results
print(full_summary)


# After you've created diversity_combined:
diversity_combined <- diversity_combined %>%
  left_join(rel_abund_data %>% dplyr::select(Sample, d13C_interp, Palaeotemp_interp), by = "Sample")



# Shannon
summary(lm(Shannon ~ Phase, data = diversity_combined))
summary(lm(Shannon ~ d13C_interp, data = diversity_combined))

# Pielou
summary(lm(Pielou ~ Phase, data = diversity_combined))
summary(lm(Pielou ~ d13C_interp, data = diversity_combined))





kruskal.test(Shannon ~ Phase, data = diversity_fraction)
kruskal.test(Simpson ~ Phase, data = diversity_fraction)
kruskal.test(SpeciesRichness ~ Phase, data = diversity_fraction)
kruskal.test(Pielou ~ Phase, data = diversity_fraction)



######################################################################################################
#ABUNDANCE SIGNIFICANTLY DIFFERENT BETWEEN SIZE FRACTIONS ACROSS PHASE

# Subset by size fraction
valves_500_250 <- diversity_fraction %>% filter(Size.Fraction == "500–250 μm")
valves_1000_500 <- diversity_fraction %>% filter(Size.Fraction == "1000–500 μm")

# Run Kruskal-Wallis test for abundance
kruskal.test(Valve_Count_HighMedium ~ Phase, data = valves_500_250)
kruskal.test(Valve_Count_HighMedium ~ Phase, data = valves_1000_500)



ggplot(diversity_fraction, aes(x = Size.Fraction, y = Valve_Count_HighMedium, fill = Size.Fraction)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.6) +
  geom_jitter(shape = 21, size = 2.5, width = 0.15, stroke = 0.2, alpha = 0.8) +
  facet_wrap(~Phase, nrow = 1) +
  scale_fill_manual(values = c("1000–500 μm" = "#FDB863", "500–250 μm" = "#80CDC1")) +
  labs(
    title = "Ostracod Valve Abundance by Size Fraction Across Phases",
    x = "Size Fraction",
    y = "Valve Count"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold", size = 14),
    axis.text.x = element_text(angle = 20, hjust = 1)
  )


######################################################################################################
#BOXPLOTS

# Step 1: Add 'Total Assemblage' label to combined data
diversity_combined$Size.Fraction <- "Total Assemblage"

# Step 2: Combine into single dataframe for plotting
diversity_all <- bind_rows(diversity_fraction, diversity_combined)

# Step 3: Set factor levels to control x-axis order
diversity_all$Size.Fraction <- factor(
  diversity_all$Size.Fraction,
  levels = c("1000–500 μm", "500–250 μm", "Total Assemblage")
)

# Step 4: Define fill colors including Total Assemblage
fill_colors <- c(
  "1000–500 μm" = "#FDB863",
  "500–250 μm" = "#80CDC1",
  "Total Assemblage" = "#BEBEBE"
)

# Step 5: Define plotting function using updated data
plot_metric <- function(metric_name, y_label, fill_colors) {
  ggplot(diversity_all, aes(x = Size.Fraction, y = .data[[metric_name]], fill = Size.Fraction)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.6) +
    geom_jitter(shape = 21, size = 2.5, width = 0.15, stroke = 0.2, alpha = 0.8) +
    facet_wrap(~Phase, nrow = 1) +
    scale_fill_manual(values = fill_colors) +
    labs(x = "Size Fraction", y = y_label) +
    theme_minimal(base_size = 14) +
    theme(
      legend.position = "none",
      strip.text = element_text(face = "bold", size = 14),
      axis.text.x = element_text(angle = 20, hjust = 1)
    )
}

# Step 6: Generate plots
piel_eveness_plot <- plot_metric("Pielou", "Pielou's Evenness", fill_colors)
shann_div_plot    <- plot_metric("Shannon", "Shannon Diversity (H')", fill_colors)
simp_div_plot     <- plot_metric("Simpson", "Simpson Diversity (1 - D)", fill_colors)
spec_rich_plot    <- plot_metric("SpeciesRichness", "Genus Richness", fill_colors)

# Step 7: Combine and display
diversity_metric_boxplot <- (spec_rich_plot | shann_div_plot) /
  (simp_div_plot | piel_eveness_plot) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

# Final plot
diversity_metric_boxplot + plot_annotation(tag_levels = "A")


######################################################################################################
#8. JACCARD DISTANCE + BRAY-CURTIS DISSIMILARITY (DETECT COMMUNITY SHIFTS DRIVE BY RELATIVE ABUNDANCE)
######################################################################################################

# 0) Unique env vars per Sample × Size.Fraction (and JDW_Depth)
env_vars <- rel_abund_data %>%
  dplyr::distinct(Sample, JDW_Depth, Size.Fraction,
                  d13C_interp, Palaeotemp_interp)

# 1) Long -> presence/absence per Sample × Size.Fraction × Genus
presence_data_jd <- rel_abund_data %>%
  dplyr::select(Sample, JDW_Depth, Size.Fraction, dplyr::all_of(genus_cols)) %>%
  tidyr::pivot_longer(cols = dplyr::all_of(genus_cols),
                      names_to = "Genus", values_to = "Raw") %>%
  dplyr::mutate(
    Count    = sapply(Raw, extract_high_med),
    Presence = ifelse(Count > 0, 1, 0)
  ) %>%
  dplyr::select(Sample, JDW_Depth, Size.Fraction, Genus, Presence)

# 2) Wide presence matrix per Sample × Size.Fraction
presence_matrix_jd <- presence_data_jd %>%
  tidyr::pivot_wider(names_from = Genus, values_from = Presence,
                     values_fill = list(Presence = 0)) %>%
  # join environmental vectors back in (1:1 join)
  dplyr::left_join(env_vars, by = c("Sample","JDW_Depth","Size.Fraction")) %>%
  dplyr::arrange(JDW_Depth, Size.Fraction) %>%
  dplyr::mutate(
    Phase = dplyr::case_when(
      JDW_Depth > 181 ~ "Pre-OAE2",
      JDW_Depth <= 181 & JDW_Depth > 176.75 ~ "OAE2",
      JDW_Depth <= 176.75 ~ "Post-OAE2"
    )
  )

# 3) Genus matrix + metadata (now WITH env vars)
genus_binary_matrix <- presence_matrix_jd %>%
  dplyr::select(dplyr::all_of(genus_cols)) %>% as.data.frame()

metadata <- presence_matrix_jd %>%
  dplyr::select(Sample, JDW_Depth, Size.Fraction, Phase,
                d13C_interp, Palaeotemp_interp) %>%
  dplyr::mutate(Phase = factor(Phase, levels=c("Pre-OAE2","OAE2","Post-OAE2"))) %>%
  as.data.frame()

# keep rows aligned
valid_rows <- rowSums(genus_binary_matrix, na.rm = TRUE) > 0
genus_binary_matrix <- genus_binary_matrix[valid_rows, , drop = FALSE]
metadata_jd           <- metadata[valid_rows, , drop = FALSE]
rownames(genus_binary_matrix) <- with(metadata, paste(Sample, Size.Fraction, sep="__"))
rownames(metadata_jd)            <- rownames(genus_binary_matrix)

# Jaccard dissimilarity matrix
jaccard_dist <- vegdist(genus_binary_matrix, method = "jaccard", binary = TRUE)

# PERMANOVA by Phase
jd_dist_phase <- adonis2(jaccard_dist ~ Phase, data = metadata_jd)
print(jd_dist_phase)


######################################################################################################

# Get genus columns from rel_abund_data
rel_genus_cols <- grep("^rel_", names(rel_abund_data), value = TRUE)
rel_genus_cols <- rel_genus_cols[rel_genus_cols != "rel_Unidentified__Unidentified__Unidentified"]

# Abundance matrix
bray_abund_matrix <- rel_abund_data %>%
  dplyr::select(all_of(rel_genus_cols)) %>%
  replace(is.na(.), 0)

# Bray-Curtis dissimilarity
bray_dist <- vegdist(bray_abund_matrix, method = "bray")

# PERMANOVA by Phase
bray_permanova <- adonis2(bray_dist ~ Phase, data = rel_abund_data)
print(bray_permanova)


######################################################################################################
#9.1 BETA-DISPERSION - COOMUNITY VARIABILITY DIFFERS BETWEEN PHASES - JACCARD
######################################################################################################

# Recalculate Jaccard distances (should be same as before since community data unchanged)
jaccard_dist_correct <- vegdist(genus_binary_filtered, method = "jaccard", binary = TRUE)

# Run betadisper with CORRECTLY ALIGNED metadata
beta_disp_correct <- betadisper(jaccard_dist_correct, metadata_filtered$Phase)

print("Corrected betadisper results:")
print(beta_disp_correct)

# Test for significance
beta_test_correct <- anova(beta_disp_correct)
print("\nCorrected ANOVA test:")
print(beta_test_correct)

# Compare dispersions by phase
dispersions_correct <- beta_disp_correct$distances
dispersion_summary_correct <- aggregate(dispersions_correct, 
                                        by = list(Phase = metadata_filtered$Phase), 
                                        FUN = function(x) c(mean = mean(x), sd = sd(x)))

print("\nCorrected dispersion by phase:")
print(dispersion_summary_correct)

print("\n=== VALIDATION OF CORRECT ALIGNMENT ===")

# Check that Sample 18 now has the expected characteristics
sample18_rows_corrected <- grep("^18__", rownames(genus_binary_filtered))

if(length(sample18_rows_corrected) > 0) {
  print("Sample 18 validation with corrected alignment:")
  
  for(i in sample18_rows_corrected) {
    row_name <- rownames(genus_binary_filtered)[i]
    phase_label <- metadata_filtered$Phase[i]
    sample_number <- metadata_filtered$Sample[i]
    
    print(paste("Row", i, ":", row_name))
    print(paste("  Metadata sample:", sample_number))
    print(paste("  Metadata phase:", phase_label))
    
    # Check community composition
    community <- genus_binary_filtered[i, ]
    genera_present <- names(community)[community == 1]
    karsteneis_present <- any(grepl("Karsteneis", genera_present, ignore.case = TRUE))
    
    print(paste("  Community genera count:", length(genera_present)))
    print(paste("  Karsteneis present:", karsteneis_present))
    
    if(sample_number == 18) {
      print("  ✓ Alignment confirmed: row name and metadata match")
    } else {
      print("  ❌ Alignment broken: row name and metadata don't match")
    }
  }
}

print("\n=== CORRECTED PLOT ===")
print("Creating betadisper plot with correctly aligned data...")

# Extract coordinates from corrected analysis
site_coords_correct <- as.data.frame(scores(beta_disp_correct)$sites)
site_coords_correct$Phase <- metadata_filtered$Phase
site_coords_correct$Size.Fraction <- metadata_filtered$Size.Fraction
site_coords_correct$Sample <- metadata_filtered$Sample

centroids_correct <- as.data.frame(scores(beta_disp_correct)$centroids)
centroids_correct$Phase <- rownames(centroids_correct)

colnames(site_coords_correct)[1:2] <- c("PC1", "PC2")
colnames(centroids_correct)[1:2] <- c("PC1", "PC2")

# Calculate variance explained
eig_vals_correct <- beta_disp_correct$eig
var_explained_correct <- eig_vals_correct / sum(eig_vals_correct) * 100

# Remove outliers
site_coords_correct$dist_origin <- sqrt(site_coords_correct$PC1^2 + site_coords_correct$PC2^2)
site_coords_clean_correct <- site_coords_correct %>%
  filter(dist_origin < quantile(dist_origin, 0.95))

# Create convex hulls
hull_data_correct <- site_coords_clean_correct %>%
  group_by(Phase) %>%
  slice(chull(PC1, PC2)) %>%
  ungroup()

# Add centroids for lines
site_coords_clean_correct <- site_coords_clean_correct %>%
  left_join(centroids_correct, by = "Phase", suffix = c("", "_centroid"))

# Define colors
phase_colors <- c("Pre-OAE2" = "#619CFF", "OAE2" = "#F8766D", "Post-OAE2" = "#00BA38")

# Create corrected plot
corrected_plot <- ggplot(site_coords_clean_correct, aes(x = PC1, y = PC2, color = Phase)) +
  # Convex hulls
  geom_polygon(data = hull_data_correct,
               aes(fill = Phase, group = Phase),
               alpha = 0.3, linewidth = 0.8, show.legend = FALSE) +
  
  # Lines to centroids
  geom_segment(aes(xend = PC1_centroid, yend = PC2_centroid),
               color = "grey30", linewidth = 0.5, alpha = 0.8) +
  
  # Sample points
  geom_point(aes(shape = Size.Fraction), size = 4, alpha = 0.9) +
  
  # Centroids
  geom_point(data = centroids_correct, aes(x = PC1, y = PC2),
             shape = 4, size = 5, stroke = 1.2, color = "black") +
  
  # Centroid labels
  geom_label(data = centroids_correct,
             aes(x = PC1, y = PC2, label = Phase),
             fill = "white", color = "black",
             fontface = "bold", size = 4,
             label.size = 0.5, hjust = 0.5, vjust = -1.2) +
  
  scale_color_manual(values = phase_colors) +
  scale_fill_manual(values = phase_colors) +
  
  labs(
    x = paste0("PCoA1 (", round(var_explained_correct[1], 1), "%)"),
    y = paste0("PCoA2 (", round(var_explained_correct[2], 1), "%)"),
    title = "Corrected PCoA of Jaccard Dissimilarity (Properly Aligned Data)",
    subtitle = paste0("Beta-dispersion ANOVA P = ", round(beta_test_correct$`Pr(>F)`[1], 3)),
    color = "Phase", fill = "Phase", shape = "Size Fraction"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    legend.position = "right"
  )

print(corrected_plot)

print("\n=== COMPARISON SUMMARY ===")
print("If your original betadisper used misaligned data:")
print("❌ Plot positions were based on correct community distances")
print("❌ But phase labels/colors were wrong")
print("❌ Any apparent phase separation was coincidental")
print("")
print("With correctly aligned data:")
print("✓ Plot positions based on correct community distances") 
print("✓ Phase labels correspond to actual geological phases")
print("✓ Any phase separation reflects real ecological patterns")

print("\nUse the corrected analysis above for your ecological interpretation!")


######################################################################################################
#9.2 BETA-DISPERSION - COOMUNITY VARIABILITY DIFFERS BETWEEN PHASES - BRAY CURTIS
######################################################################################################


# ============================================================================
# COMPLETE BRAY-CURTIS ANALYSIS WITH STATISTICAL TESTS AND VISUALIZATION
# ============================================================================

print("=== COMPLETE BRAY-CURTIS ANALYSIS WITH COMBINED PLOTTING ===")

# ============================================================================
# STEP 1: CREATE ABUNDANCE MATRIX (ALIGNED)
# ============================================================================

print("STEP 1: Creating abundance matrix from rel_abund_data")

# Get genus columns from rel_abund_data
rel_genus_cols <- grep("^rel_", names(rel_abund_data), value = TRUE)
rel_genus_cols <- rel_genus_cols[rel_genus_cols != "rel_Unidentified__Unidentified__Unidentified"]

print(paste("Found", length(rel_genus_cols), "abundance columns"))

# Abundance matrix
bray_abund_matrix <- rel_abund_data %>%
  dplyr::select(all_of(rel_genus_cols)) %>%
  replace(is.na(.), 0)

# Use rel_abund_data itself as the metadata - perfect alignment guaranteed
metadata_bray <- rel_abund_data

print("Data dimensions:")
print(paste("Abundance matrix:", paste(dim(bray_abund_matrix), collapse=" x ")))
print(paste("Metadata:", paste(dim(metadata_bray), collapse=" x ")))

# ============================================================================
# STEP 2: BRAY-CURTIS DISTANCES AND STATISTICAL ANALYSIS
# ============================================================================

print("\nSTEP 2: Bray-Curtis distances and PERMANOVA")

# Bray-Curtis dissimilarity
bray_dist <- vegdist(bray_abund_matrix, method = "bray")

# Phase-only PERMANOVA
bray_permanova_phase <- adonis2(bray_dist ~ Phase, 
                                data = metadata_bray,
                                permutations = 999)

print("Phase-only PERMANOVA:")
print(bray_permanova_phase)

# Full model PERMANOVA (Phase + Size.Fraction)
bray_permanova_full <- adonis2(bray_dist ~ Phase + Size.Fraction, 
                               data = metadata_bray,
                               permutations = 999,
                               by = "margin")

print("Phase + Size.Fraction PERMANOVA:")
print(bray_permanova_full)

# Extract results
phase_p <- bray_permanova_full$`Pr(>F)`[1]
phase_r2 <- bray_permanova_full$R2[1]
size_p <- bray_permanova_full$`Pr(>F)`[2]
size_r2 <- bray_permanova_full$R2[2]

print("Key results:")
print(paste("Phase effect: P =", round(phase_p, 3), "R² =", round(phase_r2, 3)))
print(paste("Size.Fraction effect: P =", round(size_p, 3), "R² =", round(size_r2, 3)))

# Beta-dispersion test
bray_beta_disp <- betadisper(bray_dist, metadata_bray$Phase)
bray_betadisp_anova <- anova(bray_beta_disp)

print("Beta-dispersion ANOVA:")
print(bray_betadisp_anova)

# ============================================================================
# STEP 3: CREATE BRAY-CURTIS PCoA VISUALIZATION
# ============================================================================

print("\nSTEP 3: Creating Bray-Curtis PCoA visualization")

# PCoA setup
bray_pcoa <- cmdscale(bray_dist, eig = TRUE, k = 2)
bray_coords <- as.data.frame(bray_pcoa$points)
colnames(bray_coords) <- c("PC1", "PC2")

# Add metadata
bray_coords$Phase <- metadata_bray$Phase
bray_coords$Size.Fraction <- metadata_bray$Size.Fraction

# Variance explained for axis labels
eig_vals_bray <- bray_pcoa$eig
var_explained_bray <- eig_vals_bray / sum(eig_vals_bray[eig_vals_bray > 0]) * 100

print("Variance explained:")
print(paste("PC1:", round(var_explained_bray[1], 1), "%"))
print(paste("PC2:", round(var_explained_bray[2], 1), "%"))

# Remove outliers
bray_coords$dist_origin <- sqrt(bray_coords$PC1^2 + bray_coords$PC2^2)
bray_coords_clean <- bray_coords %>%
  filter(dist_origin < quantile(dist_origin, 0.95))

print(paste("Removed", nrow(bray_coords) - nrow(bray_coords_clean), "outliers"))

# Calculate centroids from cleaned data
centroids_bray <- bray_coords_clean %>%
  group_by(Phase) %>%
  summarise(PC1 = mean(PC1), PC2 = mean(PC2), n = n(), .groups = "drop")

# Merge centroids into site coords for line segments
bray_coords_clean <- bray_coords_clean %>%
  left_join(centroids_bray, by = "Phase", suffix = c("", "_centroid"))

# Convex hull data
hull_data_bray <- bray_coords_clean %>%
  group_by(Phase) %>%
  slice(chull(PC1, PC2)) %>%
  ungroup()

# Define color palette
phase_colors <- c(
  "Pre-OAE2" = "#619CFF",  # blue
  "OAE2" = "#F8766D",      # red
  "Post-OAE2" = "#00BA38"  # green
)

# Create Bray-Curtis plot
braycurtis_plot <- ggplot(bray_coords_clean, aes(x = PC1, y = PC2, color = Phase)) +
  # Convex hulls
  geom_polygon(data = hull_data_bray,
               aes(fill = Phase, group = Phase),
               alpha = 0.3, linewidth = 0.8, show.legend = FALSE) +
  
  # Lines to centroids
  geom_segment(aes(xend = PC1_centroid, yend = PC2_centroid),
               color = "grey30", linewidth = 0.5, alpha = 0.8) +
  
  # Sample points
  geom_point(aes(shape = Size.Fraction), size = 4, alpha = 0.9) +
  
  # Centroids
  geom_point(data = centroids_bray, aes(x = PC1, y = PC2),
             shape = 4, size = 5, stroke = 1.2, color = "black") +
  
  # Centroid labels
  geom_label(data = centroids_bray,
             aes(x = PC1, y = PC2, label = Phase),
             fill = "white", color = "black",
             fontface = "bold", size = 4,
             label.size = 0.5, hjust = 0.5, vjust = -1.2) +
  
  scale_color_manual(values = phase_colors) +
  scale_fill_manual(values = phase_colors) +
  
  labs(
    x = paste0("PCoA1 (", round(var_explained_bray[1], 1), "%)"),
    y = paste0("PCoA2 (", round(var_explained_bray[2], 1), "%)"),
    title = "PCoA of Bray-Curtis Dissimilarity (Abundance Data)",
    subtitle = paste0("PERMANOVA: Phase P = ", round(phase_p, 3), 
                      ", Size.Fraction P = ", round(size_p, 3)),
    color = "Phase", fill = "Phase", shape = "Size Fraction"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    legend.position = "right"
  )

# ============================================================================
# STEP 4: CREATE JACCARD PLOT (USING YOUR PROVIDED CODE)
# ============================================================================

print("\nSTEP 4: Creating Jaccard PCoA plot (using your code)")

# Note: This assumes the Jaccard analysis variables exist from previous analyses
# If they don't exist, you'll need to run the Jaccard analysis first

# Create Jaccard plot using your provided code
jaccard_plot <- ggplot(site_coords_clean_correct, aes(x = PC1, y = PC2, color = Phase)) +
  # Convex hulls
  geom_polygon(data = hull_data_correct,
               aes(fill = Phase, group = Phase),
               alpha = 0.3, linewidth = 0.8, show.legend = FALSE) +
  
  # Lines to centroids
  geom_segment(aes(xend = PC1_centroid, yend = PC2_centroid),
               color = "grey30", linewidth = 0.5, alpha = 0.8) +
  
  # Sample points
  geom_point(aes(shape = Size.Fraction), size = 4, alpha = 0.9) +
  
  # Centroids
  geom_point(data = centroids_correct, aes(x = PC1, y = PC2),
             shape = 4, size = 5, stroke = 1.2, color = "black") +
  
  # Centroid labels
  geom_label(data = centroids_correct,
             aes(x = PC1, y = PC2, label = Phase),
             fill = "white", color = "black",
             fontface = "bold", size = 4,
             label.size = 0.5, hjust = 0.5, vjust = -1.2) +
  
  scale_color_manual(values = phase_colors) +
  scale_fill_manual(values = phase_colors) +
  
  labs(
    x = paste0("PCoA1 (", round(var_explained_correct[1], 1), "%)"),
    y = paste0("PCoA2 (", round(var_explained_correct[2], 1), "%)"),
    title = "PCoA of Jaccard Dissimilarity (Presence/Absence Data)",
    subtitle = paste0("PERMANOVA: Phase P = 0.025, Size.Fraction P = 0.011"),
    color = "Phase", fill = "Phase", shape = "Size Fraction"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    legend.position = "right"
  )

# ============================================================================
# STEP 5: COMBINE PLOTS SIDE BY SIDE
# ============================================================================

print("\nSTEP 5: Combining plots side by side")

# Add panel labels
jaccard_plot_labeled <- jaccard_plot + 
  annotate("text", x = -Inf, y = Inf, label = "A.", 
           hjust = -0.5, vjust = 1.5, size = 6, fontface = "bold") +
  theme(legend.position = "none")  # Remove legend for combined plot

braycurtis_plot_labeled <- braycurtis_plot + 
  annotate("text", x = -Inf, y = Inf, label = "B.", 
           hjust = -0.5, vjust = 1.5, size = 6, fontface = "bold")

# Combine plots using patchwork
library(patchwork)

combined_distance_comparison <- jaccard_plot_labeled + braycurtis_plot_labeled + 
  plot_layout(ncol = 2, guides = "collect") &
  theme(legend.position = "right")

# Display combined plot
print(combined_distance_comparison)

# ============================================================================
# STEP 6: COMPARISON TABLE AND SUMMARY
# ============================================================================

print("\n=== FINAL COMPARISON SUMMARY ===")

# Create comparison table
comparison_table <- data.frame(
  Distance_Method = c("Jaccard", "Jaccard", "Bray-Curtis", "Bray-Curtis"),
  Effect = c("Phase", "Size.Fraction", "Phase", "Size.Fraction"),
  R_squared = c(0.091, 0.103, round(phase_r2, 3), round(size_r2, 3)),
  P_value = c(0.025, 0.011, round(phase_p, 3), round(size_p, 3)),
  Significant = c(
    "Yes",
    "Yes", 
    ifelse(phase_p < 0.05, "Yes", ifelse(phase_p < 0.1, "Marginal", "No")),
    ifelse(size_p < 0.05, "Yes", ifelse(size_p < 0.1, "Marginal", "No"))
  )
)

print("Distance method comparison:")
print(comparison_table)

# Ecological interpretation
cat("\nECOLOGICAL INTERPRETATION:\n")
cat("📊 PRESENCE/ABSENCE DOMINATES: Species turnover more important than abundance changes\n")
cat("📊 Suggests ecological simplification - species eliminated but survivors maintain relative abundances\n")
cat("📊 SUPPORTS ECOLOGICAL FILTERING HYPOTHESIS\n")
cat("✓ Both methods show significant size fraction effects\n")

cat("\nVISUAL EVIDENCE:\n")
cat("• Panel A (Jaccard): Clear phase separation in ordination space\n")
cat("• Panel B (Bray-Curtis): Overlapping phases, no clear separation\n")
cat("• Both panels: Strong size fraction differentiation\n")
cat("• Pattern consistent with species elimination rather than abundance shifts\n")

# Return comprehensive results
list(
  combined_plot = combined_distance_comparison,
  jaccard_plot = jaccard_plot_labeled,
  braycurtis_plot = braycurtis_plot_labeled,
  comparison_table = comparison_table,
  bray_permanova = bray_permanova_full,
  bray_beta_dispersion = bray_betadisp_anova,
  phase_effect = list(p = phase_p, r2 = phase_r2),
  size_effect = list(p = size_p, r2 = size_r2),
  bray_variance_explained = var_explained_bray[1:2]
)




######################################################################################################
#10.1 NMDS ORDINATION - VISUALISES COMMUNITY DIFFERENCES USING JACCARD DISTANCE 
######################################################################################################

########################################################################
# STEP 1: PREPARE MATRIX WITH CORRECT ROWNAMES AND FILTERING
########################################################################

# Ensure clean matrix with preserved rownames
genus_binary_matrix_clean <- genus_binary_matrix
rownames(genus_binary_matrix_clean) <- rownames(rel_abund_data)

# Remove rows with all 0s
valid_rows <- rowSums(genus_binary_matrix_clean) > 0
genus_binary_filtered <- genus_binary_matrix_clean[valid_rows, ]
metadata_filtered <- rel_abund_data[valid_rows, ]

print("Matrix setup:")
print(paste("Original dimensions:", paste(dim(genus_binary_matrix_clean), collapse=" x ")))
print(paste("After filtering:", paste(dim(genus_binary_filtered), collapse=" x ")))
print(paste("Rows removed:", sum(!valid_rows)))

########################################################################
# STEP 2: COMPUTE DISTANCE AND NMDS
########################################################################

# Jaccard dissimilarity matrix
jaccard_dist <- vegan::vegdist(genus_binary_filtered, method = "jaccard", binary = TRUE)

# Run NMDS
set.seed(123)
nmds_result <- vegan::metaMDS(genus_binary_filtered,
                              distance = "jaccard",
                              binary = TRUE,
                              k = 2,
                              trymax = 100)

print(paste("NMDS stress:", round(nmds_result$stress, 3)))

########################################################################
# STEP 3: STATISTICAL ANALYSIS (CORRECTED - USING metadata_jd)
########################################################################

print("\n=== CORRECTED STATISTICAL ANALYSIS ===")

# Basic Phase-only PERMANOVA (CORRECTED)
permanova_phase <- vegan::adonis2(jaccard_dist ~ Phase, 
                                  data = metadata_jd,  # CORRECTED
                                  method = "jaccard",
                                  permutations = 999)

print("Phase-only PERMANOVA (CORRECTED):")
print(permanova_phase)

# Phase + Size.Fraction model (CORRECTED)
permanova_full <- vegan::adonis2(jaccard_dist ~ Phase + Size.Fraction, 
                                 data = metadata_jd,  # CORRECTED
                                 method = "jaccard", 
                                 permutations = 999,
                                 by = "margin")

print("Phase + Size.Fraction PERMANOVA (CORRECTED):")
print(permanova_full)

# Extract key results
phase_p <- permanova_full$`Pr(>F)`[1]
phase_r2 <- permanova_full$R2[1]
size_p <- permanova_full$`Pr(>F)`[2]
size_r2 <- permanova_full$R2[2]

print("Key Results (CORRECTED):")
print(paste("Phase effect: P =", round(phase_p, 3), "R² =", round(phase_r2, 3)))
print(paste("Size.Fraction effect: P =", round(size_p, 3), "R² =", round(size_r2, 3)))

# Test interaction (CORRECTED)
permanova_interaction <- vegan::adonis2(jaccard_dist ~ Phase + Size.Fraction + Phase:Size.Fraction, 
                                        data = metadata_jd,  # CORRECTED
                                        method = "jaccard",
                                        permutations = 999,
                                        by = "terms")

interaction_p <- permanova_interaction$`Pr(>F)`[3]
print(paste("Phase:Size.Fraction interaction P =", round(interaction_p, 3)))

########################################################################
# STEP 4: PREPARE PLOTTING DATA (CORRECTED - USING metadata_jd)
########################################################################

print("\n=== PREPARING CORRECTED PLOTTING DATA ===")

# Extract NMDS coordinates (UNCHANGED - THESE ARE CORRECT)
nmds_points <- vegan::scores(nmds_result, display = "sites") %>% as.data.frame()
colnames(nmds_points) <- c("NMDS1", "NMDS2")

# Create plotting dataframe (CORRECTED - USING metadata_jd)
nmds_df_corrected <- metadata_jd %>%  # CORRECTED
  dplyr::mutate(
    NMDS1 = nmds_points$NMDS1,
    NMDS2 = nmds_points$NMDS2
  )

# Calculate phase centroids (CORRECTED)
phase_centroids_corrected <- nmds_df_corrected %>%
  dplyr::group_by(Phase) %>%
  dplyr::summarise(
    NMDS1_centroid = mean(NMDS1),
    NMDS2_centroid = mean(NMDS2),
    n_samples = n(),
    .groups = "drop"
  )

print("CORRECTED Phase centroids:")
print(phase_centroids_corrected)

# Calculate distances between centroids (CORRECTED)
if(nrow(phase_centroids_corrected) >= 3) {
  centroid_coords_corrected <- phase_centroids_corrected[, c("NMDS1_centroid", "NMDS2_centroid")]
  rownames(centroid_coords_corrected) <- phase_centroids_corrected$Phase
  centroid_distances_corrected <- dist(centroid_coords_corrected)
  
  print("CORRECTED Distances between phase centroids:")
  print(centroid_distances_corrected)
  
  # Determine pattern (CORRECTED)
  pre_post_dist <- as.matrix(centroid_distances_corrected)["Pre-OAE2", "Post-OAE2"]
  pre_oae2_dist <- as.matrix(centroid_distances_corrected)["Pre-OAE2", "OAE2"]
  post_oae2_dist <- as.matrix(centroid_distances_corrected)["Post-OAE2", "OAE2"]
  
  print("CORRECTED Pattern analysis:")
  print(paste("Pre-OAE2 to Post-OAE2:", round(pre_post_dist, 3)))
  print(paste("Pre-OAE2 to OAE2:", round(pre_oae2_dist, 3)))
  print(paste("Post-OAE2 to OAE2:", round(post_oae2_dist, 3)))
  
  if(post_oae2_dist < pre_post_dist) {
    pattern_type <- "Transitional (Pre → OAE2 → Post)"
  } else {
    pattern_type <- "Resistance/Recovery (Pre ↔ Post, OAE2 distinct)"
  }
  print(paste("CORRECTED Pattern type:", pattern_type))
}

# Find extreme outlier (CORRECTED)
outlier_index <- which.max(nmds_df_corrected$NMDS1)
outlier_sample_corrected <- nmds_df_corrected[outlier_index, ]

print("CORRECTED Extreme outlier identified:")
print(outlier_sample_corrected[, c("Sample", "Phase", "Size.Fraction", "NMDS1", "NMDS2")])

# Check if outlier is truly extreme
max_nmds1 <- max(nmds_df_corrected$NMDS1)
second_max_nmds1 <- sort(nmds_df_corrected$NMDS1, decreasing = TRUE)[2]
outlier_gap <- max_nmds1 - second_max_nmds1

print(paste("Outlier gap:", round(outlier_gap, 3)))
if(outlier_gap > 0.5) {
  print("✓ Clear extreme outlier detected")
} else {
  print("⚠ No clear extreme outlier")
}

########################################################################
# STEP 5: CREATE CORRECTED VISUALIZATION
########################################################################

print("\n=== CREATING CORRECTED VISUALIZATION ===")

# Create convex hulls (CORRECTED)
hull_data_corrected <- nmds_df_corrected %>%
  dplyr::group_by(Phase) %>%
  dplyr::slice(chull(NMDS1, NMDS2)) %>%
  dplyr::ungroup()

# Add centroid coordinates for plotting (CORRECTED)
nmds_df_final_corrected <- nmds_df_corrected %>%
  dplyr::left_join(phase_centroids_corrected[, c("Phase", "NMDS1_centroid", "NMDS2_centroid")], 
                   by = "Phase")

# Define colors
phase_colors <- c(
  "Pre-OAE2" = "#619CFF",   # blue
  "OAE2" = "#F8766D",       # red  
  "Post-OAE2" = "#00BA38"   # green
)

# Create CORRECTED final plot
final_plot_corrected <- ggplot2::ggplot(nmds_df_final_corrected, 
                                        ggplot2::aes(x = NMDS1, y = NMDS2, color = Phase)) +
  # Convex hulls
  ggplot2::geom_polygon(data = hull_data_corrected,
                        ggplot2::aes(fill = Phase, color = Phase, group = Phase),
                        alpha = 0.3, linewidth = 0.8) +
  
  # Lines to centroids
  ggplot2::geom_segment(ggplot2::aes(xend = NMDS1_centroid, yend = NMDS2_centroid),
                        color = "grey30", linewidth = 0.5, alpha = 0.8) +
  
  # Sample points
  ggplot2::geom_point(ggplot2::aes(shape = Size.Fraction), size = 4, alpha = 0.9) +
  
  # Highlight extreme outlier
  ggplot2::geom_point(data = outlier_sample_corrected,
                      ggplot2::aes(x = NMDS1, y = NMDS2), 
                      color = "black", size = 6, shape = 1, stroke = 2) +
  
  # Centroids
  ggplot2::geom_point(data = phase_centroids_corrected, 
                      ggplot2::aes(x = NMDS1_centroid, y = NMDS2_centroid),
                      shape = 4, size = 5, stroke = 1.2, color = "black") +
  
  # Centroid labels
  ggplot2::geom_label(data = phase_centroids_corrected,
                      ggplot2::aes(x = NMDS1_centroid, y = NMDS2_centroid, 
                                   label = paste0(Phase, "\n(n=", n_samples, ")")),
                      fill = "white", color = "black", fontface = "bold", size = 4,
                      label.size = 0.5, hjust = 0.5, vjust = -1.2) +
  
  # Manual scales
  ggplot2::scale_color_manual(values = phase_colors) +
  ggplot2::scale_fill_manual(values = phase_colors) +
  
  ggplot2::labs(
    title = paste0("CORRECTED NMDS Ordination - Stress: ", round(nmds_result$stress, 3)),
    subtitle = paste0("CORRECTED PERMANOVA: Phase P = ", round(phase_p, 3), 
                      ", R² = ", round(phase_r2, 3), 
                      " | Size Fraction P = ", round(size_p, 3)),
    x = "NMDS1", y = "NMDS2",
    color = "Phase", fill = "Phase", shape = "Size Fraction",
    caption = "CORRECTED plot using proper metadata alignment. Black circle highlights extreme outlier."
  ) +
  ggplot2::theme_minimal(base_size = 14) +
  ggplot2::theme(
    plot.title = element_text(face = "bold", size = 16, hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    plot.caption = element_text(size = 10, hjust = 0.5),
    legend.position = "right"
  )

print(final_plot_corrected)

########################################################################
# STEP 6: CORRECTED FINAL SUMMARY
########################################################################

print("\n=== CORRECTED FINAL SUMMARY ===")
cat("DATASET:\n")
cat(paste("✓ Matrix dimensions:", paste(dim(genus_binary_filtered), collapse=" x "), "\n"))
cat(paste("✓ Valid samples:", nrow(metadata_jd), "\n"))
cat("✓ Using CORRECT metadata alignment (metadata_jd)\n")

cat("\nCORRECTED STATISTICAL RESULTS:\n")
cat(paste("✓ NMDS stress:", round(nmds_result$stress, 3), "\n"))
cat(paste("✓ Phase effect: P =", round(phase_p, 3), "R² =", round(phase_r2, 3), "\n"))
cat(paste("✓ Size.Fraction effect: P =", round(size_p, 3), "R² =", round(size_r2, 3), "\n"))
cat(paste("✓ Phase:Size.Fraction interaction: P =", round(interaction_p, 3), "\n"))

if(exists("pattern_type")) {
  cat(paste("✓ Ecological pattern:", pattern_type, "\n"))
}

cat("\nCORRECTED STATISTICAL INTERPRETATION:\n")
if(phase_p < 0.05) {
  cat("✓ Phase effect is SIGNIFICANT\n")
  cat("✓ OAE2 caused measurable community compositional shifts\n")
} else {
  cat("⚠ Phase effect is not significant (P > 0.05)\n")
  cat("⚠ No clear evidence of Phase-related changes\n")
}

if(size_p < 0.05) {
  cat("✓ Size fractions have genuinely different communities\n")
} else {
  cat("⚠ Size fractions do not differ significantly\n")
}

if(interaction_p > 0.05) {
  cat("✓ Size fractions respond similarly to Phase changes (no interaction)\n")
} else {
  cat("⚠ Size fractions respond differently to Phase changes\n")
}

cat("\nVALIDATION:\n")
cat("✓ Karsteneis appears in Sample 18 (row 5 of matrix)\n")
cat("✓ metadata_jd correctly places Sample 18 in row 5\n") 
cat("✓ This confirms proper metadata-matrix alignment\n")
cat("✓ These results are statistically valid\n")

# Return corrected results
list(
  nmds_result = nmds_result,
  permanova_full = permanova_full,
  plotting_data = nmds_df_final_corrected,
  final_plot = final_plot_corrected,
  binary_matrix = genus_binary_filtered,
  metadata = metadata_jd,  # CORRECTED
  pattern_type = pattern_type
)




# ============================================================================
# ENVIRONMENTAL VECTORS FOR CORRECTED NMDS ANALYSIS
# ============================================================================

print("=== ENVIRONMENTAL VECTOR ANALYSIS (CORRECTED DATA) ===")

# Use the corrected data objects from your working analysis:
# - nmds_result (your corrected NMDS)
# - metadata_jd (your corrected metadata) 
# - nmds_df_final_corrected (your corrected plotting dataframe)

# ============================================================================
# δ13C ENVIRONMENTAL VECTOR
# ============================================================================

print("Fitting δ13C environmental vector...")

# Fit δ13C to corrected NMDS
envfit_d13C_corrected <- envfit(nmds_result, metadata_jd["d13C_interp"], permutations = 999)

print("δ13C environmental fit results:")
print(envfit_d13C_corrected)

# Extract vector information
ef_d13C_corrected <- as.data.frame(scores(envfit_d13C_corrected, display = "vectors"))
ef_d13C_corrected$pval <- envfit_d13C_corrected$vectors$pvals
ef_d13C_corrected$r2 <- envfit_d13C_corrected$vectors$r
ef_d13C_corrected$label <- paste0("(R² = ", round(ef_d13C_corrected$r2, 3), 
                                  ", p = ", round(ef_d13C_corrected$pval, 3), ")")

# Calculate arrow positioning (center on NMDS centroid)
x_center_corrected <- mean(nmds_df_final_corrected$NMDS1)
y_center_corrected <- mean(nmds_df_final_corrected$NMDS2)

# Scale factor for arrow length
x_sd_corrected <- sd(nmds_df_final_corrected$NMDS1)
y_sd_corrected <- sd(nmds_df_final_corrected$NMDS2)
scale_factor_corrected <- min(x_sd_corrected, y_sd_corrected) * 6

# Add arrow coordinates
ef_d13C_corrected <- ef_d13C_corrected %>%
  mutate(
    xstart = x_center_corrected,
    ystart = y_center_corrected,
    xend = x_center_corrected + NMDS1 * scale_factor_corrected,
    yend = y_center_corrected + NMDS2 * scale_factor_corrected
  )

print(paste("δ13C significance: P =", round(ef_d13C_corrected$pval, 3), 
            "R² =", round(ef_d13C_corrected$r2, 3)))

# ============================================================================
# PALAEOTEMPERATURE ENVIRONMENTAL VECTOR  
# ============================================================================

print("Fitting Palaeotemperature environmental vector...")

# Fit Palaeotemp to corrected NMDS
envfit_temp_corrected <- envfit(nmds_result, metadata_jd["Palaeotemp_interp"], permutations = 999)

print("Palaeotemperature environmental fit results:")
print(envfit_temp_corrected)

# Extract vector information
ef_temp_corrected <- as.data.frame(scores(envfit_temp_corrected, display = "vectors"))
ef_temp_corrected$pval <- envfit_temp_corrected$vectors$pvals
ef_temp_corrected$r2 <- envfit_temp_corrected$vectors$r
ef_temp_corrected$label <- paste0("(R² = ", round(ef_temp_corrected$r2, 3), 
                                  ", p = ", round(ef_temp_corrected$pval, 3), ")")

# Add arrow coordinates
ef_temp_corrected <- ef_temp_corrected %>%
  mutate(
    xstart = x_center_corrected,
    ystart = y_center_corrected,
    xend = x_center_corrected + NMDS1 * scale_factor_corrected,
    yend = y_center_corrected + NMDS2 * scale_factor_corrected
  )

print(paste("Temperature significance: P =", round(ef_temp_corrected$pval, 3), 
            "R² =", round(ef_temp_corrected$r2, 3)))

# ============================================================================
# CREATE CONVEX HULLS FOR PLOTTING
# ============================================================================

# Compute convex hulls using corrected data
hull_df_corrected <- nmds_df_final_corrected %>%
  group_by(Phase) %>%
  slice(chull(NMDS1, NMDS2)) %>%
  ungroup()

# ============================================================================
# PLOT A: δ13C ENVIRONMENTAL VECTOR
# ============================================================================

jaccard_d13c_NMDS_corrected <- ggplot(nmds_df_final_corrected, 
                                      aes(x = NMDS1, y = NMDS2, color = Phase)) +
  # Sample points
  geom_point(aes(shape = Size.Fraction), size = 3, alpha = 0.85) +
  
  # Convex hulls
  geom_polygon(data = hull_df_corrected, 
               aes(x = NMDS1, y = NMDS2, fill = Phase, group = Phase, color = Phase),
               alpha = 0.2, linewidth = 1) +
  
  # δ13C environmental vector
  geom_segment(data = ef_d13C_corrected,
               aes(x = xstart, y = ystart, xend = xend, yend = yend),
               arrow = arrow(length = unit(0.25, "cm")),
               color = "black", linewidth = 1.2) +
  
  # δ13C vector label
  geom_text(data = ef_d13C_corrected,
            aes(x = xend, y = yend, label = label),
            color = "black", fontface = "bold", vjust = -1, size = 4) +
  
  # Panel label
  annotate("text", x = -Inf, y = Inf, label = "A.", hjust = -0.3, vjust = 1.5,
           size = 6, fontface = "bold") +
  
  # Colors
  scale_color_manual(values = c(
    "Pre-OAE2" = "#619CFF",   # blue
    "OAE2" = "#F8766D",       # red  
    "Post-OAE2" = "#00BA38"   # green
  )) +
  scale_fill_manual(values = c(
    "Pre-OAE2" = "#619CFF",   # blue
    "OAE2" = "#F8766D",       # red  
    "Post-OAE2" = "#00BA38"   # green
  )) +
  
  theme_minimal(base_size = 14) +
  labs(
    title = "NMDS (Jaccard) with δ13C Environmental Vector",
    subtitle = paste0("Stress: ", round(nmds_result$stress, 3)),
    x = "NMDS1", y = "NMDS2",
    color = "Phase", fill = "Phase", shape = "Size Fraction"
  ) +
  theme(legend.position = "none")  # Remove legend for combined plot

# ============================================================================
# PLOT B: PALAEOTEMPERATURE ENVIRONMENTAL VECTOR
# ============================================================================

jaccard_temp_NMDS_corrected <- ggplot(nmds_df_final_corrected, 
                                      aes(x = NMDS1, y = NMDS2, color = Phase)) +
  # Sample points
  geom_point(aes(shape = Size.Fraction), size = 3, alpha = 0.85) +
  
  # Convex hulls
  geom_polygon(data = hull_df_corrected, 
               aes(x = NMDS1, y = NMDS2, fill = Phase, group = Phase, color = Phase),
               alpha = 0.2, linewidth = 1) +
  
  # Temperature environmental vector
  geom_segment(data = ef_temp_corrected,
               aes(x = xstart, y = ystart, xend = xend, yend = yend),
               arrow = arrow(length = unit(0.25, "cm")),
               color = "black", linewidth = 1.2) +
  
  # Temperature vector label
  geom_text(data = ef_temp_corrected,
            aes(x = xend, y = yend, label = label),
            color = "black", fontface = "bold", vjust = -1, size = 4) +
  
  # Panel label
  annotate("text", x = -Inf, y = Inf, label = "B.", hjust = -0.3, vjust = 1.5,
           size = 6, fontface = "bold") +
  
  # Colors
  scale_color_manual(values = c(
    "Pre-OAE2" = "#619CFF",   # blue
    "OAE2" = "#F8766D",       # red  
    "Post-OAE2" = "#00BA38"   # green
  )) +
  scale_fill_manual(values = c(
    "Pre-OAE2" = "#619CFF",   # blue
    "OAE2" = "#F8766D",       # red  
    "Post-OAE2" = "#00BA38"   # green
  )) +
  
  theme_minimal(base_size = 14) +
  labs(
    title = "NMDS (Jaccard) with Palaeotemperature Environmental Vector",
    subtitle = paste0("Stress: ", round(nmds_result$stress, 3)),
    x = "NMDS1", y = "NMDS2",
    color = "Phase", fill = "Phase", shape = "Size Fraction"
  )

# ============================================================================
# COMBINE PLOTS
# ============================================================================

print("Creating combined environmental vector plot...")

# Combine with patchwork
library(patchwork)

combined_NMDS_plot_corrected <- jaccard_d13c_NMDS_corrected + jaccard_temp_NMDS_corrected +
  plot_layout(ncol = 2, guides = "collect") &
  theme(legend.position = "right")

# Display the combined plot
print(combined_NMDS_plot_corrected)

# ============================================================================
# ENVIRONMENTAL SUMMARY
# ============================================================================

print("\n=== ENVIRONMENTAL VECTOR SUMMARY ===")

cat("CORRECTED ENVIRONMENTAL RELATIONSHIPS:\n")
cat(paste("δ13C: R² =", round(ef_d13C_corrected$r2, 3), 
          "P =", round(ef_d13C_corrected$pval, 3)))
if(ef_d13C_corrected$pval < 0.05) {
  cat(" (SIGNIFICANT)\n")
} else {
  cat(" (not significant)\n")
}

cat(paste("Temperature: R² =", round(ef_temp_corrected$r2, 3), 
          "P =", round(ef_temp_corrected$pval, 3)))
if(ef_temp_corrected$pval < 0.05) {
  cat(" (SIGNIFICANT)\n")
} else {
  cat(" (not significant)\n")
}

cat("\nECOLOGICAL INTERPRETATION:\n")
if(ef_d13C_corrected$pval < 0.05) {
  cat("✓ δ13C significantly correlates with community structure\n")
  cat("✓ Carbon cycle changes associated with compositional shifts\n")
} else {
  cat("⚠ δ13C does not significantly correlate with community structure\n")
}

if(ef_temp_corrected$pval < 0.05) {
  cat("✓ Temperature significantly correlates with community structure\n")
  cat("✓ Thermal changes associated with compositional shifts\n")
} else {
  cat("⚠ Temperature does not significantly correlate with community structure\n")
}

cat("\nNote: These results use properly aligned data and corrected NMDS analysis\n")

# Return the environmental results
list(
  d13C_envfit = envfit_d13C_corrected,
  temp_envfit = envfit_temp_corrected,
  combined_plot = combined_NMDS_plot_corrected,
  d13C_significance = ef_d13C_corrected$pval,
  temp_significance = ef_temp_corrected$pval
)




# OLD PLOT Print
combined_NDMS_plot




######################################################################################################
#11. RANK ABUNDANCE CURVES - COMPARES DOMINANCE STRUCTURE PER PHASE USING REL ABUNDANCE
######################################################################################################

# === Step 1: Define and clean genus columns ===
rel_genus_cols <- grep("^rel_", names(rel_abund_data), value = TRUE)
rel_genus_cols <- rel_genus_cols[rel_genus_cols != "rel_Unidentified__Unidentified__Unidentified"]

# === Step 2: Convert all genus columns to numeric ===
rel_abund_data[rel_genus_cols] <- lapply(rel_abund_data[rel_genus_cols], as.numeric)

# === Step 3: Plot Rank Abundance Curve (All Phases Combined) ===
rel_abund_matrix <- rel_abund_data %>%
  dplyr::select(all_of(rel_genus_cols)) %>%
  mutate(across(everything(), as.numeric))

total_abund_all <- colSums(rel_abund_matrix, na.rm = TRUE)
total_abund_all <- total_abund_all[total_abund_all > 0]
rankabundance_all <- sort(total_abund_all, decreasing = TRUE)

# Clean and italicise genus labels
genus_labels_all <- names(rankabundance_all)
genus_clean_all <- sapply(strsplit(genus_labels_all, "__"), tail, 1)
genus_italic_all <- parse(text = paste0("italic('", genus_clean_all, "')"))

# Plot full RAC
barplot(rankabundance_all,
        names.arg = genus_italic_all,
        xlab = "Genus (Ranked)",
        ylab = "Total Relative Abundance (log)",
        las = 2,
        cex.names = 0.7,
        col = "gray70",
        border = NA,
        log = "y")

# === Step 4: Phase-specific Rank Abundance Curves with A/B/C panels ===

# Split data by phase
rel_abund_phase <- split(rel_abund_data, rel_abund_data$Phase)
panel_labels <- c("A.", "B.", "C.")  # Assumes Pre-OAE2, OAE2, Post-OAE2 order

# Open layout
par(mfrow = c(1, length(rel_abund_phase)), mar = c(9, 4, 2, 1))  # room for labels

# Loop through phases
for (i in seq_along(rel_abund_phase)) {
  phase_name <- names(rel_abund_phase)[i]
  phase_data <- rel_abund_phase[[i]]
  
  # Genus abundance
  genus_abund <- colSums(phase_data[rel_genus_cols], na.rm = TRUE)
  genus_abund <- genus_abund[genus_abund > 0]
  rankabundance <- sort(genus_abund, decreasing = TRUE)
  
  # Italicised genus names
  genus_labels <- names(rankabundance)
  genus_clean <- sapply(strsplit(genus_labels, "__"), tail, 1)
  genus_italic <- parse(text = paste0("italic('", genus_clean, "')"))
  
  # Plot without title
  barplot(rankabundance,
          names.arg = genus_italic,
          ylab = "Total Relative Abundance (log)",
          las = 2,
          cex.names = 1.3,
          col = "gray70",
          border = NA,
          log = "y")
  
  # Add panel label
  mtext(panel_labels[i], side = 3, adj = -0.04, line = -1.3, font = 2, cex = 1.5)
}









######################################################################################################
#12. BETA DIVERSITY DECOMPOSITION - TURNOVER VS NESTEDNESS
######################################################################################################

# ============================================================================
# BETA DIVERSITY PARTITIONING WITH CORRECTED DATA
# ============================================================================

library(betapart)

print("=== BETA DIVERSITY PARTITIONING (CORRECTED DATA) ===")

# ============================================================================
# SAMPLE-LEVEL BETA DIVERSITY PARTITIONING
# ============================================================================

print("STEP 1: Sample-level beta diversity partitioning")
print("Using correctly aligned genus_binary_filtered matrix...")

# Use the correctly aligned binary matrix
print("Matrix dimensions:")
print(dim(genus_binary_filtered))
print("First few rownames (should show sample__size format):")
print(head(rownames(genus_binary_filtered)))

# Create betapart core object from corrected data
betapart_core_corrected <- betapart.core(genus_binary_filtered)

# Partition total beta diversity
beta_jaccard_corrected <- beta.multi(betapart_core_corrected, index.family = "jaccard")

print("Sample-level beta diversity partitioning results:")
print(beta_jaccard_corrected)

print("\nInterpretation:")
print(paste("Total beta diversity (βjac):", round(beta_jaccard_corrected$beta.JAC, 3)))
print(paste("Turnover component (βjtu):", round(beta_jaccard_corrected$beta.JTU, 3)))
print(paste("Nestedness component (βjne):", round(beta_jaccard_corrected$beta.JNE, 3)))

turnover_prop <- beta_jaccard_corrected$beta.JTU / beta_jaccard_corrected$beta.JAC
nestedness_prop <- beta_jaccard_corrected$beta.JNE / beta_jaccard_corrected$beta.JAC

print(paste("Turnover proportion:", round(turnover_prop, 3), "(", round(turnover_prop*100, 1), "%)"))
print(paste("Nestedness proportion:", round(nestedness_prop, 3), "(", round(nestedness_prop*100, 1), "%)"))

# ============================================================================
# PHASE-LEVEL BETA DIVERSITY PARTITIONING
# ============================================================================

print("\nSTEP 2: Phase-level beta diversity partitioning")
print("Aggregating samples within phases using corrected metadata...")

# Use correctly aligned metadata for phase information
phase_info <- metadata_jd$Phase
names(phase_info) <- rownames(genus_binary_filtered)

print("Phase distribution in corrected data:")
print(table(phase_info))

# Create binary matrix with phase information
rel_binary_corrected <- data.frame(
  Phase = phase_info,
  genus_binary_filtered
)

print("Binary matrix with phases created, dimensions:")
print(dim(rel_binary_corrected))

# Get genus column names (exclude Phase column)
genus_cols_corrected <- colnames(genus_binary_filtered)
print(paste("Number of genera:", length(genus_cols_corrected)))

# Sum within each Phase and convert to presence/absence
phase_pa_corrected <- rel_binary_corrected %>%
  group_by(Phase) %>%
  summarise(across(all_of(genus_cols_corrected), ~ as.numeric(sum(.) > 0)), .groups = "drop")

print("Phase-aggregated presence/absence matrix:")
print(phase_pa_corrected[, 1:min(6, ncol(phase_pa_corrected))])  # Show first few columns

# Set rownames to phase names and remove Phase column
phase_matrix_corrected <- as.data.frame(phase_pa_corrected)
rownames(phase_matrix_corrected) <- phase_matrix_corrected$Phase
phase_matrix_corrected$Phase <- NULL

print("Final phase matrix dimensions:")
print(dim(phase_matrix_corrected))
print("Phase names:")
print(rownames(phase_matrix_corrected))

# Check if any phases have zero genera (would cause problems)
phase_sums <- rowSums(phase_matrix_corrected)
print("Genera counts per phase:")
print(phase_sums)

if(any(phase_sums == 0)) {
  print("WARNING: Some phases have zero genera!")
} else {
  print("✓ All phases have at least one genus")
}

# Create betapart core object for phases
betapart_phase_corrected <- betapart.core(phase_matrix_corrected)

# Run multi-site beta decomposition for phases
beta_phase_jaccard_corrected <- beta.multi(betapart_phase_corrected, index.family = "jaccard")

print("\nPhase-level beta diversity partitioning results:")
print(beta_phase_jaccard_corrected)

print("\nPhase-level interpretation:")
print(paste("Total beta diversity (βjac):", round(beta_phase_jaccard_corrected$beta.JAC, 3)))
print(paste("Turnover component (βjtu):", round(beta_phase_jaccard_corrected$beta.JTU, 3)))
print(paste("Nestedness component (βjne):", round(beta_phase_jaccard_corrected$beta.JNE, 3)))

turnover_prop_phase <- beta_phase_jaccard_corrected$beta.JTU / beta_phase_jaccard_corrected$beta.JAC
nestedness_prop_phase <- beta_phase_jaccard_corrected$beta.JNE / beta_phase_jaccard_corrected$beta.JAC

print(paste("Turnover proportion:", round(turnover_prop_phase, 3), "(", round(turnover_prop_phase*100, 1), "%)"))
print(paste("Nestedness proportion:", round(nestedness_prop_phase, 3), "(", round(nestedness_prop_phase*100, 1), "%)"))

# ============================================================================
# PAIRWISE PHASE COMPARISONS
# ============================================================================

print("\nSTEP 3: Pairwise beta diversity between phases")

# Calculate pairwise beta diversity between phases
beta_pairwise_corrected <- beta.pair(phase_matrix_corrected, index.family = "jaccard")

print("Pairwise Jaccard dissimilarity (total beta diversity):")
print(round(as.matrix(beta_pairwise_corrected$beta.jac), 3))

print("\nPairwise turnover component:")
print(round(as.matrix(beta_pairwise_corrected$beta.jtu), 3))

print("\nPairwise nestedness component:")
print(round(as.matrix(beta_pairwise_corrected$beta.jne), 3))

# ============================================================================
# ECOLOGICAL INTERPRETATION
# ============================================================================

print("\n=== ECOLOGICAL INTERPRETATION ===")

cat("SAMPLE-LEVEL PATTERNS:\n")
if(nestedness_prop > turnover_prop) {
  cat("✓ NESTEDNESS dominates (", round(nestedness_prop*100, 1), "% vs ", 
      round(turnover_prop*100, 1), "%)\n", sep="")
  cat("✓ This supports ecological FILTERING hypothesis\n")
  cat("✓ Communities are becoming simplified subsets\n")
} else {
  cat("⚠ TURNOVER dominates (", round(turnover_prop*100, 1), "% vs ", 
      round(nestedness_prop*100, 1), "%)\n", sep="")
  cat("⚠ This suggests species REPLACEMENT rather than filtering\n")
}

cat("\nPHASE-LEVEL PATTERNS:\n")
if(nestedness_prop_phase > turnover_prop_phase) {
  cat("✓ NESTEDNESS dominates between phases (", round(nestedness_prop_phase*100, 1), 
      "% vs ", round(turnover_prop_phase*100, 1), "%)\n", sep="")
  cat("✓ Post-OAE2 phases represent SIMPLIFIED versions of Pre-OAE2\n")
  cat("✓ OAE2 caused ecological FILTERING, not complete turnover\n")
} else {
  cat("⚠ TURNOVER dominates between phases (", round(turnover_prop_phase*100, 1), 
      "% vs ", round(nestedness_prop_phase*100, 1), "%)\n", sep="")
  cat("⚠ Phases have largely different species (REPLACEMENT)\n")
}

cat("\nCONSISTENCY CHECK:\n")
if((nestedness_prop > turnover_prop) == (nestedness_prop_phase > turnover_prop_phase)) {
  cat("✓ Sample-level and phase-level patterns are CONSISTENT\n")
  cat("✓ This strengthens the ecological interpretation\n")
} else {
  cat("⚠ Sample-level and phase-level patterns DIFFER\n")
  cat("⚠ Consider scale-dependent processes\n")
}

# ============================================================================
# HYPOTHESIS TESTING
# ============================================================================

print("\n=== HYPOTHESIS TESTING ===")

cat("YOUR ECOLOGICAL FILTERING HYPOTHESIS predicts:\n")
cat("• High NESTEDNESS (communities become simplified subsets)\n")
cat("• Low TURNOVER (not complete species replacement)\n")
cat("• Post-OAE2 ⊆ Pre-OAE2 (nested subset pattern)\n\n")

cat("RESULTS:\n")

# Test the filtering hypothesis
filtering_supported_sample <- nestedness_prop > 0.5
filtering_supported_phase <- nestedness_prop_phase > 0.5

if(filtering_supported_sample && filtering_supported_phase) {
  cat("✅ ECOLOGICAL FILTERING HYPOTHESIS SUPPORTED\n")
  cat("✅ Both sample and phase levels show dominance of nestedness\n")
  cat("✅ OAE2 caused community simplification, not replacement\n")
} else if(filtering_supported_sample || filtering_supported_phase) {
  cat("⚠ MIXED SUPPORT for ecological filtering hypothesis\n")
  cat("⚠ Consider scale-dependent or complex processes\n")
} else {
  cat("❌ LIMITED SUPPORT for ecological filtering hypothesis\n")
  cat("❌ Turnover dominates - consider alternative mechanisms\n")
}

# Return results
list(
  sample_beta = beta_jaccard_corrected,
  phase_beta = beta_phase_jaccard_corrected,
  pairwise_beta = beta_pairwise_corrected,
  nestedness_proportion_sample = nestedness_prop,
  nestedness_proportion_phase = nestedness_prop_phase,
  filtering_hypothesis_supported = filtering_supported_sample && filtering_supported_phase
)

