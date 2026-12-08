library(lme4)
library(bbmle)
library(tidyverse)
library(ggplot2)
library(marginaleffects)
library(ggmap)
library(maps)
library(marmap)
library(Polychrome)

#This data set is provided by DEEPEND from the Deep Sea Benefits research cruises.
DSB_unclean <- read.csv("https://raw.githubusercontent.com/nespar/Biometry_NS/refs/heads/main/DSB_allcruises_moll_datasheet_COPY_csv.csv")
DSB_species <- DSB_unclean |>
  rename(Species_name = Species.Original.ID, 
         N_number = N..number.,
         Date1 = Date,
         SampleID = Station)
#Data stored as 2 separate excel sheets, merge to combine data into 1
DSB_trawl_unclean <-read.csv("https://raw.githubusercontent.com/nespar/Biometry_NS/refs/heads/main/DSB1_DSB2_Trawl_Data.csv")
DSB <- merge(DSB_species, DSB_trawl_unclean, by = "SampleID", all.x = TRUE) 

#reassign the classes of the variables to allow for easier analyses/application in R
DSB$N_number <- as.numeric(DSB$N_number)
DSB$ML.TL <- as.numeric(DSB$ML.TL) 
DSB$Ceph.Hetero.ptero <- tolower(DSB$Ceph.Hetero.ptero)
DSB$Ceph.Hetero.ptero <- as.factor(DSB$Ceph.Hetero.ptero)
DSB$Date1 <- as.Date(as.character(DSB$Date1), format = "%Y%m%d")
DSB$Year <- factor(format(DSB$Date1, "%Y"))
str(DSB)
sum(is.na(DSB))

#Get the species richness across depths along with other important environmental variables
DSB_srich_all <- DSB |>
  filter(!is.na(MaxSampleDepth)) |> 
  group_by(Date1) |> 
  summarise(species_rich = n_distinct(Species_name), 
            Lat = first(StartLat),
            Lon = first(StartLon))
            
#Figure.1
gom_bathy <- getNOAA.bathy(
  lon1 = -92,
  lon2 = -82,
  lat1 = 26,
  lat2 = 31,
  resolution = 4
)

bathy_df <- fortify(gom_bathy)

US_map <- map_data("usa")

gom_bathy <- getNOAA.bathy(lon1 = -92, lon2 = -82, lat1 = 26, lat2 = 31, resolution = 4)

bathy_df <- fortify(gom_bathy)
Figure_1 <- ggplot() +
  geom_polygon(data = US_map, aes(x = long, y = lat, group = group), fill = "white", color = "black") +
  geom_contour(data = bathy_df, aes(x = x, y = y, z = z),
               breaks = c(-200, -1000, -2000, -3000), color = "gray60") +
  geom_point(data = DSB_srich_all, aes(Lon, Lat, col = species_rich)) +
  labs(title = "Species Richness Across Sampling Sites in the Gulf of Mexico", 
       caption = "Figure 1. shows the species richness amongst the collected deep-sea pelagic Mollusks across the northern Gulf of Mexico at each sampling site.",
       x = "Longitude", y = "Latitude") +
  coord_cartesian(xlim = c(-92, -82), ylim = c(26, 31)) +
  theme(plot.caption = element_text(hjust = 0.5)) +
  scale_color_viridis_c() +
  theme_minimal()

Figure_1


#Figure.2

#Get the species richness across depths along with other important environmental variables
DSB_srich <- DSB |>
  filter(!is.na(MaxSampleDepth)) |> 
  group_by(SampleID, Ceph.Hetero.ptero) |> 
  summarise(species_rich = n_distinct(Species_name), 
            MaxSampleDepth = first(MaxSampleDepth), 
            End_WaterColumn_Depth = first(End_WaterColumn_Depth),
            Lat = first(StartLat),
            Lon = first(StartLon),
            sample_year = factor(lubridate::year(first(Date1))), .groups = "drop")

DSB_srich$depth_cat <- cut(DSB_srich$MaxSampleDepth,
                     breaks = seq(0, max(DSB_srich$MaxSampleDepth, na.rm = TRUE), by = 100),
                     include.lowest = TRUE)

Figure_2 <- DSB_srich |>
  ggplot(aes(x = depth_cat, y = species_rich, fill = Ceph.Hetero.ptero)) +
  geom_col(width = 0.5) +
  theme(axis.text.x = element_text(angle = 45, hjust = 0.5), plot.caption = element_text(hjust = 0.5)) +
  labs(title = "Species Richness Across Various Depths", y = "Species Richness", x = "Depth Range (m)",
       caption = "Figure 2. shows a bargraph of the total and separate group species richness across depth increments of 100m.")


Figure_2

#Figure 3
DSB_topspp <- DSB |>
  group_by(Ceph.Hetero.ptero, Species_name) |>
  summarise(species_count = sum(N_number, na.rm = TRUE), .groups = "drop") |>
  group_by(Ceph.Hetero.ptero) |>
  slice_max(species_count, n = 5, with_ties = FALSE)
#determine the top most common species across the 3 groups
#Cephs -- Pterygioteuthis sp, Abralia redfieldi, Cranchia scabra, Japetella diaphana, Abralia sp
#Hetero -- Pterotrachea coronata, Pterotrachae scutata, Pterotrachae sp, Cardiapoda placenta, Carinaria lamarcki
#Ptero -- Clio pyramidata, Clio sp, Diacria trispinosa, Diacria sp, Cavolinia sp

#Have to get species counts because species counts are separated by sample/net collection in data set.
DSB_counts <- DSB |>
  group_by(Species_name, Ceph.Hetero.ptero, MaxSampleDepth) |>
  summarise(species_count = sum(N_number, na.rm = TRUE)) |>
  arrange(desc(species_count))

species_order <- c(
  # Ceph
  "Pterygioteuthis sp", "Abralia redfieldi", "Cranchia scabra", "Japetlla diaphana", "Abralia sp",
  # Hetero 
  "Pterotrachea coronata", "Pterotrachea scutata", "Pterotrachea sp", "Cardiapoda placenta", "Carinaria lamarcki",
  # Ptero
  "Clio sp", "Clio pyramidata", "Diacria trispinosa", "Diacria sp",  "Cavolinia sp")

#Plotting the top 5 because graphs with be too convoluted to interpret if all species are shown. 
DSB_top5 <- DSB_counts |>
  filter(Species_name %in% c("Pterygioteuthis sp", "Abralia redfieldi", "Cranchia scabra", "Japetlla diaphana", "Abralia sp",
                             "Pterotrachea coronata", "Pterotrachea scutata", "Pterotrachea sp", "Cardiapoda placenta", "Carinaria lamarcki",
                             "Clio sp", "Clio pyramidata", "Diacria trispinosa", "Diacria sp", "Cavolinia sp")) |>
  mutate(Species_name = factor(Species_name, levels = species_order))

species <- unique(DSB_top5$Species_name)

cols <- setNames(palette36.colors(length(species)), species)


Figure_3 <- DSB_top5 |>
  ggplot(aes(x = MaxSampleDepth, y = species_count, col = Species_name)) +
  geom_point() +
  geom_line() +
  labs(x = "Sample Depth(m)", y = "Species Counts", title = "Species Abundance Across Various Depths",
       caption = "Figure 3. shows the species counts across various depths for the top 5 most abundant species in each group.") +
  scale_color_manual(values = cols) +
  theme(plot.caption = element_text(hjust = 0.5)) +
  facet_wrap(~Ceph.Hetero.ptero, scales = "free")  

Figure_3

#The Models
mean(DSB_srich$species_rich)
var(DSB_srich$species_rich)
hist(DSB_srich$species_rich)
#the mean > var ,so the data is underdispersed.
#Also, with a discrete response variable and a clear right skew, poisson's is a good choice.

DSB_srich |> ggplot(aes(x = MaxSampleDepth, y = species_rich, color = Ceph.Hetero.ptero)) +
  geom_point() +
  labs(x = "Depth", y = "Species Richness", title = "Species Richness Over Depths Across Cephalopods, Heteropods, and Pteropods")

#Model.1 -- The purpose of the Deep Sea Benefits project is to investigate how Mollusk species distribution changes in the Northern Gulf of Mexico across the continental slope to the open ocean. 
#The main question that I am looking into is how species richness of Cephalopods, Pteropods, and Heteropods changes with depth in the Northern Gulf of Mexico.

DSB_fit <- glm(species_rich ~ MaxSampleDepth, family = poisson, data = DSB_srich)

AIC(DSB_fit)

plot_predictions(DSB_fit, condition = list("MaxSampleDepth")) +
  geom_point(data = DSB_srich, aes(x = MaxSampleDepth, y = species_rich, color = Ceph.Hetero.ptero), alpha = 0.6) +
  labs(x = "Sample Depth", y = "Species Richness", title = "Species Richness Over Depths -- base model")

#The most simple model, using Depth as a predictor for species_richness.
#This model would allow us to see that species richness does change with depth across the continental slope.
#The model only encompasses a few of the data points within its prediction, so it is not a strong fit.
#The shape follows the quadratic curve, with only a mild increase at the end

#Model.2
DSB_q <- glm(species_rich ~ (MaxSampleDepth + I(MaxSampleDepth^2)), family = poisson, data = DSB_srich)

AIC(DSB_q)

plot_predictions(DSB_q, condition = list("MaxSampleDepth")) +
  geom_point(data = DSB_srich, aes(x = MaxSampleDepth, y = species_rich, color = Ceph.Hetero.ptero), alpha = 0.6) +
  labs(x = "Sample Depth", y = "Species Richness", title = "Species Richness Over Depths -- q model")

#To expand this model, I added a quadratic component to the depth predictor because it allows the relationship
#to be curved, which is more representative of species richness in the pelagic ocean.
#In the pelagic ocean, there is often more species sampled in shallower depths, with a steep decrease at depths and then levels off. 
#This is results in that concaved shape of the model, which aligns better with more of the data points. 

#Model.3
DSB_group <- glm(species_rich ~ Ceph.Hetero.ptero * (MaxSampleDepth + I(MaxSampleDepth^2)), family = poisson, data = DSB_srich)

AIC(DSB_group)

plot_predictions(DSB_group, condition = list("MaxSampleDepth", "Ceph.Hetero.ptero")) +
  geom_point(data = DSB_srich, aes(x = MaxSampleDepth, y = species_rich, color = Ceph.Hetero.ptero), alpha = 0.6) +
  labs(x = "Sample Depth", y = "Species Richness", title = "Species Richness Over Depths -- group1 model") 

#In this model, I added a parameter for the Ceph.Hetero.Ptero groups. 
#These groups are entirely different in morphology and ecology, such as trophic levels and abundance, so they can not be analyzed as the same for species richness.
#The coefficients and intervals are much easier to interpret with this model because it allows us to interpret the groups separately
#Additionally, the model now encompasses a greater amount of the real data point within the confidence interval bands.


#Model.4 -- curious if the trend that the quadratic component improves was impacted by the pooling of all the groups
DSB_group2 <- glm(species_rich ~ Ceph.Hetero.ptero * (MaxSampleDepth), family = poisson, data = DSB_srich)

AIC(DSB_group2)

plot_predictions(DSB_group2, condition = list("MaxSampleDepth", "Ceph.Hetero.ptero")) +
  geom_point(data = DSB_srich, aes(x = MaxSampleDepth, y = species_rich, color = Ceph.Hetero.ptero), alpha = 0.6) +
  labs(x = "Sample Depth", y = "Species Richness", title = "Species Richness Over Depths -- group2 model") 

#I was then curious if the improvement from the quadratic component was due to the pooling of the groups.
#So, I removed the quadratic component and kept just the group parameter along with the original depth parameter.
#This improved the AIC value for the model. The plot of the model seems to represent the data similarly to the previous one regarding visual comparison of the confidence interval bands. 

#Model.5
DSB_coords <- glm(species_rich ~ Ceph.Hetero.ptero * (MaxSampleDepth) + Lon, family = poisson, data = DSB_srich)

AIC(DSB_coords)

plot_predictions(DSB_coords, condition = list("MaxSampleDepth", "Ceph.Hetero.ptero")) +
  geom_point(data = DSB_srich, aes(x = MaxSampleDepth, y = species_rich, color = Ceph.Hetero.ptero), alpha = 0.6) +
  labs(x = "Sample Depth", y = "Species Richness", title = "Species Richness Over Depths -- WC model") 

#For the next model, I was curious if the longitude of the station where the samples were collected had any signifance to the data.
#In terms of sampling across the continental slope, the use of longitude can offer incite to location on the continental slope. 
#After analyzing this model, it has a slightly worse AIC value compared to the previous model. 
#This indicates that the Longitude is not a critical parameter in gauging diversity differences across the continental slope in teh gulf of mexico.

#Model.6
DSB_year <- glm(species_rich ~ Ceph.Hetero.ptero * (MaxSampleDepth) + sample_year, family = poisson, data = DSB_srich)

AIC(DSB_year)

plot_predictions(DSB_year, condition = list("MaxSampleDepth", "Ceph.Hetero.ptero", "sample_year")) +
  geom_point(data = DSB_srich, aes(x = MaxSampleDepth, y = species_rich, color = Ceph.Hetero.ptero), alpha = 0.6) +
  labs(x = "Sample Depth", y = "Species Richness", title = "Species Richness Over Depths -- year model")

#Due to the fact that the research cruises took place across 3 years, I was curious if that had any impact of the species_richness measured.
#With how deep sea sampling is, the specimens that are collected are highly dependent on what you simply come across. 
#However, I currently only have access to 2 years of data, on account of the data from this year being actively processed.
#While the plots for the different years are largely different, fit of the data is not improved and the AIC value is worse.
#The year parameter does not improve the model and only seems to complicate it.

AICtab(DSB_fit, DSB_q, DSB_group, DSB_group2, DSB_coords, DSB_year, base = TRUE)

#Model that I'm keeping is DSB_group2
DSB_group2 <- glm(species_rich ~ Ceph.Hetero.ptero * (MaxSampleDepth), family = poisson, data = DSB_srich)

AIC(DSB_group2)
exp(coef(DSB_group2))
exp(confint(DSB_group2))

plot_predictions(DSB_group2, condition = list("MaxSampleDepth", "Ceph.Hetero.ptero")) +
  geom_point(data = DSB_srich, aes(x = MaxSampleDepth, y = species_rich, color = Ceph.Hetero.ptero), alpha = 0.6) +
  labs(x = "Sample Depth", y = "Species Richness", title = "Species Richness Over Depths Across Cephalopods, Heteropods, and Pteropods",
       caption = "Figure.4 shows the real data (points) of species richness across depths with the predicted model (lines) with 95% confidence bands.") 

preds_group2 <- predictions(DSB_group2,
  newdata = datagrid(MaxSampleDepth = seq(0, 800, by = 100),
    Ceph.Hetero.ptero = unique(DSB_srich$Ceph.Hetero.ptero)))
preds2_group2

preds2_group2 <- preds_group2 |>
  select(MaxSampleDepth,
         Ceph.Hetero.ptero,
         estimate) |>
  pivot_wider(
    names_from = Ceph.Hetero.ptero,
    values_from = estimate
  )
preds2_group2

write.csv(preds2_group2,
          "preds_group2_table.csv",
          row.names = FALSE)
