###############################################################
# Load required packages
###############################################################

# Helper function: install and load packages if missing
load_packages <- function(pkgs) {
  pkgs <- unique(pkgs)
  for (p in pkgs) {
    if (!require(p, character.only = TRUE)) {
      if (p == "gapindex") {
        devtools::install_github("afsc-gap-products/gapindex")
      } else {
        install.packages(p)
      }
      library(p, character.only = TRUE)
    }
  }
}

# Main list of packages needed
required_packages <- c("tidyverse", "janitor", "vegan", "RODBC")
load_packages(required_packages)

# Custom functions used later: jaccard() etc.
source("R/functions.R")


###############################################################
# Download and import Oracle data
###############################################################

# Establish connection to Oracle DB (creates `channel`)
source("Z:/Projects/ConnectToOracle.R")

# Query for benthic bag species data from both current and legacy tables
bb_query <- "WITH combined_species AS (
    SELECT
        crs.vessel_id AS vessel,
        crs.cruise,
        hauls.haul,
        rb_cruise.region,
        bbs.species_code,
        bbs.voucher_number,
        rsc.species_name
    FROM RACE_DATA.BENTHIC_BAG_SPECIES bbs
    JOIN RACE_DATA.BENTHIC_BAGS bb
         ON bbs.benthic_bag_id = bb.benthic_bag_id
    JOIN RACE_DATA.HAULS hauls
         ON bb.haul_id = hauls.haul_id
    JOIN RACE_DATA.CRUISES crs
         ON hauls.cruise_id = crs.cruise_id
    JOIN RACEBASE.CRUISE rb_cruise
         ON crs.cruise = rb_cruise.cruise
        AND crs.vessel_id = rb_cruise.vessel
    LEFT JOIN RACE_DATA.RACE_SPECIES_CODES rsc
         ON bbs.species_code = rsc.species_code

    UNION ALL

    SELECT
        rb.vessel,
        rb.cruise,
        rb.haul,
        rb.region,
        rb.species_code,
        rb.voucher_number,
        COALESCE(rb.species_name, rsc.species_name) AS species_name
    FROM RACE_EDIT.RB2_BENTHIC_BAG rb
    LEFT JOIN RACE_DATA.RACE_SPECIES_CODES rsc
         ON rb.species_code = rsc.species_code
)
SELECT *
FROM combined_species;
"

# Import benthic bag records
bb_data <- RODBC::sqlQuery(channel, bb_query) %>%
  tibble::tibble() %>%
  janitor::clean_names() %>%
  tidyr::unite("haul_id", cruise, vessel, haul, remove = FALSE) %>%
  dplyr::mutate(in_bb = 1) %>%
  unique()


# Import catch data and filter only matching benthic bag hauls
catch_data <- RODBC::sqlQuery(
  channel,
  "SELECT
    c.cruise,
    c.vessel,
    c.haul,
    c.species_code,
    c.voucher
FROM RACEBASE.CATCH c;"
) %>%
  tibble::tibble() %>%
  janitor::clean_names() %>%
  dplyr::rename(voucher_number = voucher) %>%
  tidyr::unite("haul_id", cruise, vessel, haul, remove = FALSE) %>%
  dplyr::filter(haul_id %in% bb_data$haul_id) %>% # filter to only hauls with benthic bag data
  dplyr::mutate(in_catch = 1) %>%
  unique()

# Taxonomic classification and valid codes
classy <- RODBC::sqlQuery(channel, "SELECT * FROM GAP_PRODUCTS.TAXONOMIC_CLASSIFICATION") %>%
  tibble::as_tibble() %>%
  janitor::clean_names() %>%
  dplyr::filter(survey_species == 1) %>%
  dplyr::select(species_code, species_name, common_name, family_taxon, class_taxon:phylum_taxon)

# Historical taxonomic code changes
taxchanges <- RODBC::sqlQuery(channel, "SELECT * FROM GAP_PRODUCTS.TAXONOMIC_CHANGES") %>%
  tibble::as_tibble() %>%
  janitor::clean_names()




############################
# Mystery code side quest
############################
# attempting to fix placeholder species codes in benthic bag data

# # importing Jay's old access database of vouchered specimens
# old_vouchers <- read_csv("data/fmDatasheetSpecimenArchive.csv") %>%
#   tibble::as_tibble() %>%
#   janitor::clean_names() %>%
#   # dplyr::filter(!is.na(final_identification))%>%
#   select(field_id = original_identification, field_id_code = original_species_code,
#          species_name = final_identification, species_code = final_species_code)
#
#
#
# # fixing mystery species codes in benthic bag data
# mystery_codes <- bb_data %>%
#   dplyr::filter(!species_code %in% c(classy$species_code, taxchanges$old_species_code)) %>%
#   dplyr::select(mystery_code = species_code, mystery_name = species_name) %>%
#   unique() %>%
#   left_join(classy %>% select(species_code, species_name, common_name), by = c("mystery_name" = "common_name")) %>%
#   left_join(old_vouchers, by = c("mystery_code" = "field_id_code")) %>%
#   mutate(species_code = coalesce(species_code.x, species_code.y)) %>%
#   select(-species_code.x, -species_code.y)


# many placeholder codes remain unidentified, so skipping this step for now


###############################################################
# Combine and clean benthic bag + catch species data
###############################################################

all_data <- bb_data %>%
  dplyr::full_join(catch_data,
    by = c("haul_id", "cruise", "vessel", "haul", "species_code"),
    relationship = "many-to-many"
  ) %>%
  dplyr::mutate(
    in_catch = replace_na(in_catch, 0), # zero filling data
    in_bb = replace_na(in_bb, 0),
    voucher = dplyr::coalesce(voucher_number.x, voucher_number.y)
  ) %>%
  dplyr::select(-species_name, -voucher_number.x, -voucher_number.y) %>%
  dplyr::arrange(cruise, vessel, haul, region) %>%
  group_by(haul_id) %>%
  tidyr::fill(region, .direction = "downup") %>%
  # Remove Bering Sea (not surveyed with benthic bags) and restrict to classified species
    dplyr::filter(region != "BS") %>%
  dplyr::filter(species_code %in% c(classy$species_code, taxchanges$old_species_code)) 



###############################################################
# Biodiversity and overlap analyses
###############################################################
# Calculate Jaccard similarity per haul (0 = identical species, 1 = no overlap)
jac_data <- all_data %>%
  dplyr::group_by(haul_id) %>%
  dplyr::mutate(
    bb_rich = sum(in_bb),
    catch_rich = sum(in_catch)
  ) %>%
  tidyr::nest(data = c(species_code, in_bb, in_catch)) %>%
  dplyr::mutate(
    jaccard_all = purrr::map_dbl(data, ~ jaccard(.x, taxa = "all")),
    jaccard_inverts = purrr::map_dbl(data, ~ jaccard(.x, taxa = "inverts")),
    jaccard_fish = purrr::map_dbl(data, ~ jaccard(.x, taxa = "fish"))
  )

# Regional summary of overlap & richness
jac_data %>%
  dplyr::group_by(region) %>%
  summarize(
    mean_bb_richness = mean(bb_rich, na.rm = TRUE),
    mean_catch_richness = mean(catch_rich, na.rm = TRUE),
    mean_jaccard_all = mean(jaccard_all, na.rm = TRUE),
    mean_jaccard_inverts = mean(jaccard_inverts, na.rm = TRUE),
    mean_jaccard_fish = mean(jaccard_fish, na.rm = TRUE),
    n = n()
  )


# Species only found in benthic bags
bb_only <- all_data %>%
  dplyr::group_by(haul_id, region) %>%
  dplyr::summarize(
    bb_only_species = sum(in_bb == 1 & in_catch == 0),
    perc_bb_only = bb_only_species / n_distinct(species_code),
    bb_only_fish = sum(in_bb == 1 & in_catch == 0 & species_code < 40000),
    bb_only_inverts = sum(in_bb == 1 & in_catch == 0 & species_code > 40000)
  )

# average number of species only in benthic bag by region
bb_only_summary <- bb_only %>%
  dplyr::group_by(region) %>%
  dplyr::summarize(
    bb_only_species = mean(bb_only_species, na.rm = TRUE),
    perc_bb_only = mean(perc_bb_only, na.rm = TRUE),
    bb_only_fish = mean(bb_only_fish, na.rm = TRUE),
    bb_only_inverts = mean(bb_only_inverts, na.rm = TRUE),
    n = n()
  )


###############################################################
# Taxonomic summaries of species lost if benthic bags removed
###############################################################

# Most frequently observed benthic-bag-exclusive taxa
bb_only_species <- all_data %>%
  dplyr::filter(in_bb == 1 & in_catch == 0) %>%
  dplyr::group_by(species_code) %>%
  dplyr::summarize(species_n = n()) %>%
  dplyr::left_join(classy) %>%
  arrange(desc(species_n))

# By phylum
all_data %>%
  dplyr::filter(in_bb == 1 & in_catch == 0) %>%
  dplyr::left_join(classy) %>%
  dplyr::group_by(phylum_taxon) %>%
  dplyr::summarize(phylum_n = n()) %>%
  arrange(desc(phylum_n))

# Most common fish families affected
all_data %>%
  dplyr::filter(in_bb == 1 & in_catch == 0 & species_code < 40000) %>%
  dplyr::left_join(classy) %>%
  dplyr::group_by(species_code, species_name, common_name) %>%
  dplyr::summarize(fish_n = n()) %>%
  arrange(desc(fish_n))


###############################################################
# Importance for vouchers and rare taxa
###############################################################
# Contribution of benthic bags to vouchered specimens
vouch_summary <- all_data %>%
  group_by(cruise) %>%
  summarise(
    bb_vouchered = sum(in_bb == 1 & in_catch == 0 & !is.na(voucher)),
    n_vouchered = sum(!is.na(voucher)),
    perc_vouchered = bb_vouchered / n_vouchered
  ) %>%
  arrange(desc(cruise))

# Contribution to rare species (found ≤2 hauls)
rare_summary <- all_data %>%
  left_join(classy, by = "species_code") %>%
  filter(!grepl(" egg|larva|unid\\.", common_name)) %>%
  group_by(species_code) %>%
  mutate(n_hauls = n_distinct(haul_id)) %>%
  filter(n_hauls <= 2) %>%
  group_by(cruise) %>%
  summarise(
    rare_bb = sum(in_bb == 1 & in_catch == 0),
    rare_total = n_distinct(species_code),
    perc_rare_bb = rare_bb / rare_total
  ) %>%
  arrange(desc(cruise))