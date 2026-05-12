# I always load all the packages I ever used
# IB: I think is better to load only packages used in this script. Both for efficiency,
# and to avoid conflicts among packages, which are rare, but happen.
# ME: correct, I'll make work of it. Probably also keeps a fresher mind which functions belong to which pacakge :)
library(plyr); library(abind); library(permute); library(lme4); 
library(R2WinBUGS); library(coda);library(vegan); library(arm); 
library(lattice); library(sciplot); library(reshape); library(cluster);
library(nortest); library(ggplot2);library(nlme); library(lme4);
library(scales); library(labdsv); library(stats); library(glmmML); 
library(MuMIn); library(effects); library(car); library(MASS); 
library(tidyverse); library(rsq); library(arm); library(plotrix); library(base);
library(sciplot); library(simr); library(readxl); library(emmeans);
library(multcomp);library(ggpubr); library(DHARMa); library(indicspecies);
library(readxl); library(glmmTMB); library(AICcmodavg);
library(devtools); library(grid); library(ggbiplot); library(forcats);
library(geosphere); library(mgcv); library(maps); library(ade4);
library(bipartite); library(metafor); library(SciViews); library(grDevices); 
library(DataCombine); library(report);library(cowplot);
library(fuzzyjoin) # More information: https://www.statology.org/fuzzy-matching-in-r/
library(data.table)
library(stringdist)

#used libs
library(readxl)
library(tidyverse)
library(plyr)
library(fuzzyjoin) 
library(data.table)
library(stringdist)

## Set wd ----
setwd("/Users/32495/Dropbox/Werk/2025_A4P_FunDiv/2026_Marija")
#IB: If working within a project, there is no need to setwd


## Import data ----
###  Import CropPol dataset
data1 = read_csv("CropPol_sampling_data.csv")
str(data1)


### Remove studies for which we do not have all the mandatory metadata
# >>> My thinking was to exclude these, but Marija said to include all
# >>> Hence, the following lines of code can be ignored
# # Import dataset with metadata (field_sampling sheet of CropPol)
# data2 = read_csv("CropPol_field_level_data.csv")
# str(data2)
# # Remove NA's from lat long coordinates, year and sampling date
# data2 = subset(data2, !(is.na(latitude)))  # 372 sites removed
# data2 = subset(data2, !(is.na(longitude)))
# data2 = subset(data2, !(is.na(sampling_year)))
# data2 = subset(data2, !(is.na(sampling_start_month)))   # 1211 sites removed
# Make sure that data1 does not contain sites without lat long coordinates
# data1_filter = data1 %>%
#   semi_join(data2, by = c("study_id", "site_id"))


### Sum abundances per species per site per study, 
# Initially I also wanted to include taking the averages for other numericals
# such as flower, area and time sampled. But this messed up the resulting data,
# probably due to high numbers of NAs
data1 <- data1 %>%   #In general, not overwritting data1 would be safer, but if original data1 will never be used again is ok.
  select(study_id , site_id, sampling_method, pollinator, 
         identified_to, guild, abundance) %>% 
  group_by(study_id , site_id, sampling_method, pollinator, identified_to, guild) %>% 
  summarise(across(abundance, .fns = sum))


### Remove visitation rate data, which are abundance data that are non-integers
#IB: I think for Marija is interested in occurrences, so visiation rates can be turn into 1?
#In any case, for us, it would be ok to keep it, right?
# ME: she said to exclude this type of data. I agree with you that we can keep them, and round them to integers
sort(unique(data1$study_id))
data1 <- data1 %>%
  group_by(study_id) %>%
  filter(!any(abundance %% 1 != 0, na.rm = TRUE)) %>%
  ungroup()
sort(unique(data1$study_id))


### Correct pan/vane trap notation for adding NA for the column plantScientificName
sort(unique(data1$sampling_method))
data1$sampling_method[data1$sampling_method == "bee_bowl"] <- "pan trap"
data1$sampling_method[data1$sampling_method == "pan-traps"] <- "pan trap"
data1$sampling_method[data1$sampling_method == "Pan-traps"] <- "pan trap"
data1$sampling_method[data1$sampling_method == "Pan traps"] <- "pan trap"
data1$sampling_method[data1$sampling_method == "pan_trap"] <- "pan trap"
data1$sampling_method[data1$sampling_method == "Pantrap"] <- "pan trap"
data1$sampling_method[data1$sampling_method == "pantraps"] <- "pan trap"
data1$sampling_method[data1$sampling_method == "Plan traps"] <- "pan trap"
data1$sampling_method[data1$sampling_method == "White pan trap"] <- "pan trap"
data1$sampling_method[data1$sampling_method == "Yellow pan trap"] <- "pan trap"
data1$sampling_method[data1$sampling_method == "Blue pan trap"] <- "vane trap"
data1$sampling_method[data1$sampling_method == "blue_vane"] <- "vane trap"
data1$sampling_method[data1$sampling_method == "blue_vane_trap"] <- "vane trap"
data1$sampling_method[data1$sampling_method == "Blue pan trap"] <- "vane trap"
sort(unique(data1$sampling_method))
# remove data sampled with pitfall traps
data1 = subset(data1, data1$sampling_method != "pitfall")
#IB: Note to self, maybe is worth homogenizing this column for 2.0
#ME: yes, it gets kind of messy, for our EU data we have +40 names of sampling methods
#ME: check,I'll do this for our data already.
### Only retain wild bees and hoverflies
data1_desired_guilds = subset(
  data1, (guild %in% c("bumblebees", "other_wild_bees","syrphids")))


### Retain only specimens with species ID
# Check labeling of "identified_to" 
sort(unique(data1_desired_guilds$identified_to))
#IB: Note to self: This column can be homogenized too.
#ME: check,I'll do this for our data already.
# # Retain resolution species ID
# data1_desired_speciesID = subset(
#   data1_desired_guilds, !(identified_to %in% c("family","Family","gener", "genera",
#                                                "Genera (2 species not differentiated)",
#                                                "Genera","genere","Genus","genus",
#                                                "group","guild","Non identified",
#                                                "Order", "order","subfamily","subgenus",
#                                                "Subgenus","superfamily",
#                                                "Superfamily","tribe","unkown",
#                                                "species_undescribed")))

# Correct typos in identified_to for species
data1_desired_speciesID = data1_desired_guilds 
data1_desired_speciesID$identified_to[data1_desired_speciesID$identified_to 
                                      == "specie"] <- "species"
data1_desired_speciesID$identified_to[data1_desired_speciesID$identified_to 
                                      == "Species"] <- "species"
data1_desired_speciesID$identified_to[data1_desired_speciesID$identified_to
                                      == "species complex"] <- "species"
data1_desired_speciesID$identified_to[data1_desired_speciesID$identified_to
                                      == "species group"] <- "species"
data1_desired_speciesID$identified_to[data1_desired_speciesID$identified_to
                                      == "group of both Bombus terrestris and Bombus lucorum specimens"] <- "species"
# Many bombus terrestris agg. in morphospecies guild
data1_desired_speciesID$identified_to[data1_desired_speciesID$identified_to 
                                      == "morphoespecies"] <- "morphospecies"
data1_desired_speciesID$identified_to[data1_desired_speciesID$identified_to 
                                      == "morpospecies"] <- "morphospecies"
data1_desired_speciesID$identified_to[data1_desired_speciesID$identified_to 
                                      == "morpospecies"] <- "morphospecies"
sort(unique(data1_desired_speciesID$identified_to))

# Retain resolution species ID
data1_desired_speciesID = subset(
  data1_desired_guilds, (identified_to %in% c("species","morphospecies",
                                              "species or morphospecies"
  )))

# Only retain specimens with species ID
data1_desired_speciesID_species = subset(
  data1_desired_speciesID, (identified_to %in% c("species")))
# Also retain bombus terrestris agg. in morphospecies 
data1_desired_speciesID_Bombus = subset(
  data1_desired_speciesID,(identified_to %in% c("morphospecies")))
data1_desired_speciesID_Bombus = subset(
  data1_desired_speciesID,(pollinator %in% c("Bombus lucorum agg",
                                             "Bombus lucorum/terrestris",
                                             "Bombus terrestris-aggregate",
                                             "Bombus.terrestris",
                                             "Bombus.terrestris.agg")))
# Also retain some other species records in "species or morphospecies"
data1_desired_speciesID_spec_morph = subset(
  data1_desired_speciesID,(identified_to %in% c("species or morphospecies")))
data1_desired_speciesID_spec_morph = subset(
  data1_desired_speciesID_spec_morph, (pollinator %in% c("Betassyrphus adligatus",
                                                         "Eumerus obliquus",
                                                         "Ischiodon aegyptius",
                                                         "Paragus longiventris")))

### Put datasets together again
# Put datasets in a list
data_list <- list(data1_desired_speciesID_species, 
                  data1_desired_speciesID_Bombus, 
                  data1_desired_speciesID_spec_morph)
CropPol_all <- bind_rows(data_list)


## First cleaning of species names ----
sort(unique(CropPol_all$pollinator))
# Things to do from here
# - replace dots and underscores with a space
# - Spell genus names in full
# - Remove subgenus and author names
CropPol_all$pollinator2 <- CropPol_all$pollinator |>
  gsub("[_.]+\\s*", " ", x = _) |>                 # replace _ or . with space
  gsub("\\s+", " ", x = _) |>                      # remove multiple spaces
  trimws() |>                                      # remove spaces at the start or end
  gsub("^B\\s+", "Bombus ", x = _) |>              # B terrestris -> Bombus terrestris
  gsub("^B$", "Bombus", x = _) |>                  # B -> Bombus
  gsub("\\s*\\([^)]*\\)", "", x = _) |>            # remove anything in brackets (subgenus/authors)
  trimws()
sort(unique(CropPol_all$pollinator2))

#IB: some weird things still there:
#"Xylocopa N grisescens" 
#"Xylocopa nr latipes"

# Remove genus ID specimens that are wrongly classified as species ID
# these are specimens ending with spp, spec or cf
CropPol_all <- CropPol_all |>
  subset(!grepl("\\s+(spp|spec|cf)\\.?$", pollinator2, ignore.case = TRUE))
sort(unique(CropPol_all$pollinator2))



## Add metadata for template ----

### Import field level data sheet of CropPol with the required metadata
data2 = read_csv("CropPol_field_level_data.csv")
spec(data2)
# Add  metadata: crop, country, lat, long, year and month
CropPol_all <- CropPol_all %>%
  left_join(
    data2 %>%
      select(study_id,site_id,crop,country, 
        latitude,longitude,sampling_start_month,sampling_year,Credit),
    by = c("study_id", "site_id"))


### Retain data from Europe
CropPol_all <- subset(
  CropPol_all, (country %in% c("Belgium","Denmark","France","Germany","Ireland",
                               "Italy","Netherlands","Norway","Poland","Portugal",
                               "Spain","Sweden","Switzerland","UK")))
sort(unique(CropPol_all$country))



## Synonyms and typos corrections ----

### CropPol data
# Adjust wrong species names
# Remove Syrphidae
CropPol_all = subset(CropPol_all, CropPol_all$pollinator2 != "Syrphidae")
# Replace Psithyrus and Psythyrus with Bombus
CropPol_all$pollinator2 <- CropPol_all$pollinator2 |>
  gsub("Psithyrus", "Bombus ", x = _) |>          
  gsub("Psythirus", "Bombus ", x = _)            


### Import wild bee and hoverfly dictionaries
# From Sentil et al. (2026) Scientific Data
# Wild bees
wb_dico = read_xlsx("wildBeeDictionary.xlsx")
str(wb_dico)
# Hoverflies
hf_dico = read_xlsx("hoverflyDictionary.xlsx")
str(hf_dico)
# Merge wild bee and hoverfly dictionaries 
data_list <- list(wb_dico, hf_dico)
pollinator_dico <- bind_rows(data_list)
str(pollinator_dico)
# Only retain TAXON_DICO from dictoinary
pollinator_dico = data.frame(TAXON_DICO)


### 
# Add unique identifier per row for later filtering of 
# the best matching name from the dictionary
CropPol_all$row_id <- seq_len(nrow(CropPol_all))
# Run fuzzy matches to check for species misspellings
CropPol_match <- stringdist_join(CropPol_all, pollinator_dico,
  by = c("pollinator2" = "TAXON_DICO"),
  mode = "left",
  method = "jw",
  max_dist = 0.15,                # Sentil et al. put 99? 
  #There might be some issues such as two valid species that are very close in spelling, so worth checking manually
  distance_col = "dist"
)
# Retain only the best match per species/row
CropPol_best_match <- CropPol_match %>%
  group_by(row_id) %>%
  slice_min(dist, n = 1, with_ties = FALSE) %>%
  ungroup()

#IB: Would be good to re-name columns so are very intuitive.
#e.g. original_name, proposed_name, final_name?
CropPol_best_match <- CropPol_best_match %>%
  rename(original_name = pollinator)%>%
  rename(proposed_name = TAXON_DICO)


### Write to local file
write_csv(CropPol_best_match, "CropPol_for_Marija_names.csv")
