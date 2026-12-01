#' readMagpieFulldataGdx
#'
#' Read function for data coming from the MAgPIE model.
#'
#' @param subtype type of data to be read in. Available options are
#' land, crop, woodHarvestWeight, woodHarvestArea, fertilizerRegional, clustermap, and for the
#' downscaling along the transitions of the model (lists of gdx symbols at cluster level):
#' landAccounting (cluster land by type and sub-type, upper bounds of the land transitions), landTransitions,
#' ageClasses and ageClassTransitions (\code{magpie4::landTransitions}, \code{magpie4::ageClasses},
#' \code{magpie4::ageClassTransitions}), peatland, landConservation, snv, bii, climateFixYear, restoration
#' (lower bounds of the restoration of secondary forest and other land), secdforestCarbonDensity and
#' reconversionForest (secondary forest protected as reconverted managed forest), reconversionAg (agricultural
#' land to be reconverted)
#' @author Pascal Sauer, Jan Philipp Dietrich, Patrick v. Jeetze
readMagpieFulldataGdx <- function(subtype) {
  "!# @monitor magpie4:::land"
  "!# @monitor magpie4:::croparea"
  "!# @monitor magpie4:::woodProduction"
  "!# @monitor magpie4:::woodHarvestArea"
  "!# @monitor magpie4:::NitrogenBudget"
  "!# @monitor magpie4:::PeatlandArea"
  "!# @monitor magpie4:::BII"
  "!# @monitor magpie4:::ageClasses"
  "!# @monitor magpie4:::landTransitions"
  "!# @monitor magpie4:::landConservation"
  "!# @monitor magpie4:::ageClassTransitions"

  gdx <- "fulldata.gdx"
  stopifnot(file.exists(gdx),
            length(Sys.glob("clustermap_*.rds")) == 1)

  clustermap <- readRDS(Sys.glob("clustermap_*.rds"))

  # Level of a variable of the run.
  .lvl <- function(symbol) {
    return(gdx2::readGDX(gdx, symbol, select = list(type = "level")))
  }

  if (subtype == "land") {
    x <- magpie4::land(gdx, level = "cell", subcategories = c("crop", "forestry"))
    x <- add_columns(x, c("forestry_aff_pltns", "forestry_aff_secdf"), fill = 0)
    if (as.vector(gdx2::readGDX(gdx, "s32_aff_plantation")) == 1) {
      x[, , "forestry_aff_pltns"] <- x[, , "forestry_aff"]
    } else {
      x[, , "forestry_aff_secdf"] <- x[, , "forestry_aff"]
    }
    x <- x[, , "forestry_aff", invert = TRUE]
    getSets(x) <- c("region", "id", "year", "data")
    unit <- "Mha"
    description <- "land use information"
  } else if (subtype == "crop") {
    x <- magpie4::croparea(gdx, level = "cell", product_aggr = FALSE, water_aggr = FALSE)
    attr(x, "gdxdata") <- NULL
    getSets(x) <- c("region", "id", "year", "data", "water")
    unit <- "Mha"
    description <- "crop land information separated by irrigated/rainfed"
  } else if (subtype == "woodHarvestWeight") {
    x <- magpie4::woodProduction(gdx)
    stopifnot(identical(getComment(x), " unit: Pg DM yr-1"))
    unit <- "Pg DM yr-1"
    description <- "roundwood and fuelwood harvest weight separated by source"
  } else if (subtype == "woodHarvestArea") {
    x <- magpie4::woodHarvestArea(gdx)
    stopifnot(identical(getComment(x), " unit: Mha yr-1"))
    unit <- "Mha yr-1"
    description <- "wood harvest area separated by source and age classes"
  } else if (subtype == "fertilizer") {
    x <- magpie4::NitrogenBudget(gdx, level = "cell", cropTypes = TRUE,
                                 threshold = 0.0023, progress = FALSE)
    x <- collapseDim(x[, , "fertilizer"])
    getSets(x) <- c("region", "id", "year", "data")
    unit <- "Tg yr-1"
    description <- "fertilizer per croptype"
  } else if (subtype == "clustermap") {
    return(list(x = clustermap, class = "data.frame"))
  } else if (subtype == "landAccounting") {
    # cluster land by type and by the sub-types of forestry and other land, and the upper bounds of the land
    # transitions
    x <- list(land = .lvl("ov_land"), forestry = .lvl("ov_land_forestry"), other = .lvl("ov_land_other"),
              transitionsUpper = gdx2::readGDX(gdx, "ov_lu_transitions", select = list(type = "upper")))
    return(list(x = x, class = "list"))
  } else if (subtype == "landTransitions") {
    x <- magpie4::landTransitions(gdx, level = "cell")
    unit <- "Mha"
    description <- "land transitions by stage and sub-type in each time step"
  } else if (subtype == "ageClasses") {
    x <- magpie4::ageClasses(gdx, level = "cell")
    unit <- "Mha"
    description <- "area by land type and age class"
  } else if (subtype == "ageClassTransitions") {
    x <- magpie4::ageClassTransitions(gdx, level = "cell")
    unit <- "Mha"
    description <- "flows by process, land type and age class in each time step"
  } else if (subtype == "peatland") {
    x <- magpie4::PeatlandArea(gdx, level = "cell", sum = FALSE)
    unit <- "Mha"
    description <- "peatland area by category"
  } else if (subtype == "landConservation") {
    # land conservation of the model, its policy countries and the fader of future conservation
    x <- list(landConservation = magpie4::landConservation(gdx, level = "cell"),
              policyCountries = gdx2::readGDX(gdx, "policy_countries22"),
              fader = gdx2::readGDX(gdx, "p22_conservation_fader", format = "first_found"))
    return(list(x = x, class = "list"))
  } else if (subtype == "snv") {
    # SNV share of each country (s29_snv_shr in the policy countries, s29_snv_shr_noselect in the
    # others), its fader, and the shares of the relocation targets; module 29 (cropland), or module 30 in
    # runs before the cropland module
    .first <- function(module29, module30) {
      return(gdx2::readGDX(gdx, module29, module30, format = "first_found"))
    }
    iso <- gdx2::readGDX(gdx, "iso")
    shareNoselect <- as.numeric(.first("s29_snv_shr_noselect", "s30_snv_shr_noselect"))
    sharePolicy <- as.numeric(.first("s29_snv_shr", "s30_snv_shr"))
    shareIso <- stats::setNames(rep(shareNoselect, length(iso)), iso)
    shareIso[.first("policy_countries29", "policy_countries30")] <- sharePolicy
    x <- list(shareIso = shareIso,
              fader = .first("i29_snv_scenario_fader", "p30_snv_scenario_fader"),
              relocationX1 = as.numeric(.first("s29_snv_relocation_data_x1", "s30_snv_relocation_data_x1")),
              relocationX2 = as.numeric(.first("s29_snv_relocation_data_x2", "s30_snv_relocation_data_x2")))
    return(list(x = x, class = "list"))
  } else if (subtype == "bii") {
    x <- magpie4::BII(gdx, level = "cell", landClass = "all")
    unit <- "1"
    description <- "BII coefficients by land class"
  } else if (subtype == "restoration") {
    # restoration of the optimisation: the lower bounds of the transitions into secondary forest and other land
    # (q35_secdforest_restoration and q35_other_restoration, p35_land_restoration)
    .lower <- function(symbol) {
      return(collapseDim(gdx2::readGDX(gdx, symbol, select = list(type = "lower")), dim = 3))
    }
    x <- mbind(setNames(.lower("oq35_secdforest_restoration"), "secdforest"),
               setNames(.lower("oq35_other_restoration"), "other"))
    unit <- "Mha"
    description <- "Restoration of secondary forest and other land by cluster"
  } else if (subtype == "secdforestCarbonDensity") {
    x <- collapseDim(gdx2::readGDX(gdx, "pm_carbon_density_secdforest_ac", select = list(ag_pools = "vegc")),
                     dim = 3.2)
    unit <- "tC per ha"
    description <- "Vegetation carbon density of secondary forest by cluster and age class"
  } else if (subtype %in% c("reconversionForest", "reconversionAg")) {
    # module 22, by cluster; zero in runs without reconversion targets
    x <- .reconversion(gdx, unique(clustermap[["cluster"]]), subtype)
    unit <- "Mha"
    description <- c(reconversionForest = "Secondary forest protected as reconverted managed forest by cluster",
                     reconversionAg = "Agricultural land to be reconverted by cluster")[[subtype]]
  } else if (subtype == "climateFixYear") {
    return(list(x = as.numeric(gdx2::readGDX(gdx, "sm_fix_cc")), class = "numeric"))
  } else {
    stop("Unknown subtype '", subtype, "' in readMagpieFulldataGdx")
  }

  attr(x, "gdxMetadata") <- NULL

  return(list(x = x, min = 0, unit = unit, description = description))
}

# Reconversion of module 22 by cluster. reconversionForest: secondary forest protected as reconverted managed
# forest (p22_reconv_forest; in runs before that output target minus shortfall). reconversionAg: agricultural
# land to be reconverted incl. targets moved between clusters (p22_reconv_ag; in runs before that at final values).
.reconversion <- function(gdx, clusters, subtype) {
  target <- gdx2::readGDX(gdx, "i22_reconv_target", react = "silent")
  if (is.null(target)) {
    return(new.magpie(clusters, gdx2::readGDX(gdx, "t"), NULL, fill = 0))
  }
  if (subtype == "reconversionAg") {
    x <- gdx2::readGDX(gdx, "p22_reconv_ag", react = "silent")
    if (is.null(x)) {
      x <- collapseDim(target[, , "ag"], dim = 3)
      .final <- function(name) {
        value <- gdx2::readGDX(gdx, name, react = "silent")
        if (is.null(value)) {
          return(0)
        }
        return(as.vector(value[getCells(x), , ]))
      }
      x <- x + .final("p22_reconv_ag_add") - .final("p22_reconv_ag_moved")
    }
    return(x)
  }
  x <- gdx2::readGDX(gdx, "p22_reconv_forest", react = "silent")
  if (is.null(x)) {
    x <- collapseDim(target[, , "forest"] - gdx2::readGDX(gdx, "p22_reconv_shortfall")[, , "forest"], dim = 3)
  }
  return(x)
}
