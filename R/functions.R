# Jaccard similarity function
jaccard <- function(x, taxa = "both"){
  
  if(taxa == "fish"){
    x <- x %>%
      dplyr::filter(species_code < 40000)
  }
  
  if(taxa == "inverts"){
    x <- x %>%
      dplyr::filter(species_code > 40000)
  }
  
  # Keep only species present in either method for this haul
  species_union <- (x$in_bb + x$in_catch) > 0
  b_vec <- x$in_bb[species_union]
  c_vec <- x$in_catch[species_union]
  
  # If no species present in either, return NA
  if(length(b_vec) == 0 | all(c_vec == 0) | all(b_vec == 0)) return(NA)
  
  # Jaccard distance
  vegan::vegdist(rbind(b_vec, c_vec), method = "jaccard", binary = TRUE)[1]
}
