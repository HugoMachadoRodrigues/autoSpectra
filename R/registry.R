# R/registry.R - Sensor / model-family registry for autoSpectra
#
# Six official families (two spectral domains x three algorithms):
#   OSSL_VisNIR        - masked soilVAE on 350-2500 nm (partial-coverage instruments)
#   OSSL_MIR           - masked soilVAE on 600-4000 cm-1 (partial-coverage instruments)
#   OSSL_VisNIR_Cubist - Cubist + PCA(120) + SNV (Safanelli 2025 replication)
#   OSSL_MIR_Cubist    - Cubist + PCA(120) + SNV (Safanelli 2025 replication)
#   OSSL_VisNIR_PCAVAE - the same SNV + PCA(120) input, soilVAE ensemble
#   OSSL_MIR_PCAVAE      as the regression model (only the model differs)
#
# Spectral grids match Safanelli et al. (2025) PLoS ONE 20(1):e0296545:
#   VisNIR: 350-2500 nm at 2 nm   -> 1076 bands
#   MIR   : 600-4000 cm-1 at 2 cm-1 -> 1701 bands
#
# Preprocessing pipeline matches Safanelli (SNV alone). The VAE families
# additionally use a binary mask channel and per-mask SNV so partial-coverage
# instruments (e.g., NeoSpectra 1350-2550 nm) work without a separate model.

# ---- OSSL Level-1 soil properties ----------------------------------------

#' All OSSL Level-1 harmonized soil property variable names (43 targets)
#'
#' The 42 properties modelled by Safanelli et al. (2025, Table 2 and S2 Table)
#' plus \code{s.ext}. Where OSSL holds the same element by two lab methods,
#' the Mehlich-3 version carries a \code{.m3} suffix and Bray-1 phosphorus a
#' \code{.bray} suffix.
#' @format A character vector of property codes.
#' @return A character vector of OSSL Level-1 property codes (for example \code{"oc"} for organic carbon), one per soil property the models can predict.
#' @examples
#' head(ossl_l1_properties)
#' @export
ossl_l1_properties <- c(
  "oc", "c.tot", "n.tot",
  "clay.tot", "silt.tot", "sand.tot",
  "ph.h2o", "ph.cacl2",
  "bd", "cec", "caco3",
  "al.ext", "al.ox", "al.dith",
  "ca.ext", "k.ext", "mg.ext", "na.ext",
  "p.ext",
  "fe.ext", "fe.dith", "fe.ox",
  "mn.ext", "zn.ext", "cu.ext", "b.ext",
  "s.tot", "s.ext",
  "al.ext.m3", "ca.ext.m3", "k.ext.m3", "mg.ext.m3", "mn.ext.m3", "na.ext.m3",
  "p.ext.m3", "p.ext.bray", "cf",
  "acidity", "ec", "aggstb",
  "awc.33.1500kPa", "wr.33kPa", "wr.1500kPa"
)

#' Properties that Safanelli log1p-transforms before fitting
#'
#' Per Safanelli et al. 2025 (Methods, p.10): "Except for clay, silt, sand,
#' pH H2O, and pH CaCl2, all other soil properties were natural-log
#' transformed (with offset = 1, log1p() R function) to improve the
#' prediction performance of soil properties with highly skewed distribution."
#' @format A character vector of property codes.
#' @return A character vector with the subset of \code{ossl_l1_properties} that are modelled on the \code{log1p} scale and back-transformed with \code{expm1} after prediction.
#' @examples
#' "oc" %in% ossl_l1_log_transform
#' @export
ossl_l1_log_transform <- setdiff(
  ossl_l1_properties,
  c("clay.tot", "silt.tot", "sand.tot", "ph.h2o", "ph.cacl2")
)

# Exact OSSL v1.2 soillab column behind each property. Pinned explicitly: the
# earlier "column with the fewest NAs" rule silently picked the cmolc/kg
# columns for exchangeable Ca, K, Mg, Na and Al while the labels said mg/kg
# (off by 90-390x), and would change meaning if OSSL added a column.
.ossl_l1_columns <- c(
  oc             = "oc_usda.c729_w.pct",
  c.tot          = "c.tot_usda.a622_w.pct",
  n.tot          = "n.tot_usda.a623_w.pct",
  clay.tot       = "clay.tot_usda.a334_w.pct",
  silt.tot       = "silt.tot_usda.c62_w.pct",
  sand.tot       = "sand.tot_usda.c60_w.pct",
  ph.h2o         = "ph.h2o_usda.a268_index",
  ph.cacl2       = "ph.cacl2_usda.a481_index",
  bd             = "bd_usda.a4_g.cm3",
  cec            = "cec_usda.a723_cmolc.kg",
  caco3          = "caco3_usda.a54_w.pct",
  al.ext         = "al.ext_usda.a69_cmolc.kg",
  al.ox          = "al.ox_usda.a59_w.pct",
  al.dith        = "al.dith_usda.a65_w.pct",
  ca.ext         = "ca.ext_usda.a722_cmolc.kg",
  k.ext          = "k.ext_usda.a725_cmolc.kg",
  mg.ext         = "mg.ext_usda.a724_cmolc.kg",
  na.ext         = "na.ext_usda.a726_cmolc.kg",
  p.ext          = "p.ext_usda.a274_mg.kg",
  fe.ext         = "fe.ext_usda.a1064_mg.kg",
  fe.dith        = "fe.dith_usda.a66_w.pct",
  fe.ox          = "fe.ox_usda.a60_w.pct",
  mn.ext         = "mn.ext_usda.a70_mg.kg",
  zn.ext         = "zn.ext_usda.a1073_mg.kg",
  cu.ext         = "cu.ext_usda.a1063_mg.kg",
  b.ext          = "b.ext_mel3_mg.kg",
  s.tot          = "s.tot_usda.a624_w.pct",
  s.ext          = "s.ext_mel3_mg.kg",
  acidity        = "acidity_usda.a795_cmolc.kg",
  ec             = "ec_usda.a364_ds.m",
  aggstb         = "aggstb_usda.a1_w.pct",
  awc.33.1500kPa = "awc.33.1500kPa_usda.c80_w.frac",
  wr.33kPa       = "wr.33kPa_usda.a415_w.pct",
  wr.1500kPa     = "wr.1500kPa_usda.a417_w.pct",
  al.ext.m3      = "al.ext_usda.a1056_mg.kg",
  ca.ext.m3      = "ca.ext_usda.a1059_mg.kg",
  k.ext.m3       = "k.ext_usda.a1065_mg.kg",
  mg.ext.m3      = "mg.ext_usda.a1066_mg.kg",
  mn.ext.m3      = "mn.ext_usda.a1067_mg.kg",
  na.ext.m3      = "na.ext_usda.a1068_mg.kg",
  p.ext.m3       = "p.ext_usda.a1070_mg.kg",
  p.ext.bray     = "p.ext_usda.a270_mg.kg",
  cf             = "cf_usda.c236_w.pct"
)

#' Fancy display labels for OSSL L1 properties
#' @format A named character vector (property code to label).
#' @return A named character vector: names are OSSL property codes and values are readable labels with units, used in plots and tables.
#' @examples
#' ossl_l1_labels[["oc"]]
#' @export
ossl_l1_labels <- c(
  oc              = "Organic Carbon (OC, %)",
  c.tot           = "Total Carbon (%)",
  n.tot           = "Total Nitrogen (%)",
  clay.tot        = "Clay (%)",
  silt.tot        = "Silt (%)",
  sand.tot        = "Sand (%)",
  ph.h2o          = "pH (H\u2082O)",
  ph.cacl2        = "pH (CaCl\u2082)",
  bd              = "Bulk Density (g/cm\u00b3)",
  cec             = "CEC (cmolc/kg)",
  caco3           = "CaCO\u2083 (%)",
  al.ext          = "Al extractable (cmolc/kg)",
  al.ox           = "Al amorphous (w.pct)",
  al.dith         = "Al crystalline (w.pct)",
  ca.ext          = "Ca extractable (cmolc/kg)",
  k.ext           = "K extractable (cmolc/kg)",
  mg.ext          = "Mg extractable (cmolc/kg)",
  na.ext          = "Na extractable (cmolc/kg)",
  p.ext           = "P extractable (mg/kg)",
  fe.ext          = "Fe extractable (mg/kg)",
  fe.dith         = "Fe crystalline (w.pct)",
  fe.ox           = "Fe amorphous (w.pct)",
  mn.ext          = "Mn extractable (mg/kg)",
  zn.ext          = "Zn extractable (mg/kg)",
  cu.ext          = "Cu extractable (mg/kg)",
  b.ext           = "B extractable (mg/kg)",
  s.tot           = "Total Sulfur (%)",
  s.ext           = "S extractable (mg/kg)",
  acidity         = "Exchangeable Acidity (cmolc/kg)",
  ec              = "Electrical Conductivity (dS/m)",
  aggstb          = "Aggregate Stability (%)",
  awc.33.1500kPa  = "Available Water Content (w.frac)",
  wr.33kPa        = "Water Retention 33 kPa (%)",
  wr.1500kPa      = "Water Retention 1500 kPa (%)",
  al.ext.m3       = "Al extractable, Mehlich-3 (mg/kg)",
  ca.ext.m3       = "Ca extractable, Mehlich-3 (mg/kg)",
  k.ext.m3        = "K extractable, Mehlich-3 (mg/kg)",
  mg.ext.m3       = "Mg extractable, Mehlich-3 (mg/kg)",
  mn.ext.m3       = "Mn extractable, Mehlich-3 (mg/kg)",
  na.ext.m3       = "Na extractable, Mehlich-3 (mg/kg)",
  p.ext.m3        = "P extractable, Mehlich-3 (mg/kg)",
  p.ext.bray      = "P extractable, Bray-1 (mg/kg)",
  cf              = "Coarse fragments > 2 mm (%)"
)

# ---- Instrument metadata -------------------------------------------------

#' VisNIR instruments contributing to OSSL v1.2
#' @format A character vector of instrument names.
#' @return A character vector with the names of the visible-near-infrared instruments whose scans make up the OSSL v1.2 VisNIR library.
#' @examples
#' ossl_visnir_instruments
#' @export
ossl_visnir_instruments <- c(
  "ASD FieldSpec 3 / 4 (Malvern Panalytical) - 350-2500 nm",
  "Foss XDS Rapid Content Analyzer - 400-2500 nm",
  "Bruker MPA FT-NIR - 800-2500 nm",
  "PerkinElmer Spectrum One FT-NIR - 1000-2500 nm",
  "Si-Ware NeoSpectra Handheld - 1350-2550 nm",
  "Other diffuse-reflectance VisNIR (>=350 nm)"
)

#' MIR instruments contributing to OSSL v1.2
#' @format A character vector of instrument names.
#' @return A character vector with the names of the mid-infrared instruments whose scans make up the OSSL v1.2 MIR library.
#' @examples
#' ossl_mir_instruments
#' @export
ossl_mir_instruments <- c(
  "Bruker ALPHA FTIR (ATR diamond crystal)",
  "Bruker Tensor 27 FTIR (DRIFTS)",
  "Bruker Vertex 70 (Pike Autodiff)",
  "PerkinElmer Spectrum Two FT-MIR",
  "Thermo Nicolet FT-MIR (various)",
  "Other FTIR instruments (600-4000 cm-1)"
)

# ---- Model family registry -----------------------------------------------

# Common preprocessing pipelines (match Safanelli 2025)
.SAFANELLI_VISNIR_PP <- c("ABSORBANCE", "SNV")
.SAFANELLI_MIR_PP    <- c("SNV")
# The OSSL VisNIR models (ossl-models, script_02) use reflectance 400-2500 nm
# with SNV, not absorbance. A 7-property CV10 test confirmed it matches or
# beats absorbance 350-2500 nm on every property but oc (-0.003 cor2).
.SAFANELLI_VISNIR_REFL_PP <- c("SNV")
.SAFANELLI_VISNIR_GRID    <- seq(400, 2500, by = 2)

# VAE families add SG smoothing before SNV to denoise the input;
# SNV is then computed per-sample using only the masked (covered) bands.
.VAE_VISNIR_PP       <- c("ABSORBANCE", "SG_SMOOTH(11,2)", "SNV_MASKED")
.VAE_MIR_PP          <- c("SG_SMOOTH(11,2)", "SNV_MASKED")

#' Official autoSpectra model family registry
#'
#' Four model families trained on the full OSSL v1.2 corpus.
#' Two model types per spectral domain:
#'   - soilVAE (masked; accepts partial spectral coverage)
#'   - Cubist + PCA(120) (Safanelli 2025 replication) - benchmark models
#'
#' All families share the same OSSL spectral grids:
#'   VisNIR: 350-2500 nm at 2 nm
#'   MIR   : 600-4000 cm-1 at 2 cm-1
#'
#' @format A named list of model family definitions.
#' @return A named list with one element per model family, named by family
#'   identifier. Each element is a list with the fields \code{id},
#'   \code{label}, \code{sensor_type} (\code{"visnir"} or \code{"mir"}),
#'   \code{algorithm} (\code{"cubist_pca"}, \code{"pca_vae"} or
#'   \code{"vae_masked"}), \code{wavegrid} (the spectral grid the model
#'   expects), \code{preprocess} (the preprocessing steps),
#'   \code{properties} (the soil properties it predicts), \code{instruments}
#'   and the source, OSSL version and citation of the training data. It is an
#'   object, not a function, so it takes no arguments.
#' @examples
#' names(model_registry)
#' @export
model_registry <- list(

  OSSL_VisNIR = list(
    id              = "OSSL_VisNIR",
    label           = "OSSL VisNIR \u2014 masked soilVAE (350-2500 nm, partial coverage)",
    sensor_type     = "visnir",
    algorithm       = "vae_masked",
    sensors_allowed = NULL,
    moisture_levels = "agnostic",
    wavegrid        = seq(350, 2500, by = 2),
    preprocess      = .VAE_VISNIR_PP,
    properties      = ossl_l1_properties,
    source          = "ossl",
    ossl_version    = "v1.2",
    ossl_level      = "L1",
    instruments     = ossl_visnir_instruments,
    citation        = "Safanelli et al. (2025) doi:10.1371/journal.pone.0296545"
  ),

  OSSL_MIR = list(
    id              = "OSSL_MIR",
    label           = "OSSL MIR \u2014 masked soilVAE (600-4000 cm\u207b\u00b9, partial coverage)",
    sensor_type     = "mir",
    algorithm       = "vae_masked",
    sensors_allowed = NULL,
    moisture_levels = "agnostic",
    wavegrid        = seq(600, 4000, by = 2),
    preprocess      = .VAE_MIR_PP,
    properties      = ossl_l1_properties,
    source          = "ossl",
    ossl_version    = "v1.2",
    ossl_level      = "L1",
    instruments     = ossl_mir_instruments,
    citation        = "Safanelli et al. (2025) doi:10.1371/journal.pone.0296545"
  ),

  OSSL_VisNIR_Cubist = list(
    id              = "OSSL_VisNIR_Cubist",
    label           = "OSSL VisNIR \u2014 Cubist + PCA(120) [Safanelli 2025 replication]",
    sensor_type     = "visnir",
    algorithm       = "cubist_pca",
    sensors_allowed = NULL,
    moisture_levels = "agnostic",
    wavegrid        = .SAFANELLI_VISNIR_GRID,
    preprocess      = .SAFANELLI_VISNIR_REFL_PP,
    properties      = ossl_l1_properties,
    source          = "ossl",
    ossl_version    = "v1.2",
    ossl_level      = "L1",
    instruments     = ossl_visnir_instruments,
    citation        = "Safanelli et al. (2025) doi:10.1371/journal.pone.0296545"
  ),

  OSSL_VisNIR_PCAVAE = list(
    id              = "OSSL_VisNIR_PCAVAE",
    label           = "OSSL VisNIR \u2014 PCA(120) + soilVAE ensemble (full coverage)",
    sensor_type     = "visnir",
    algorithm       = "pca_vae",
    sensors_allowed = NULL,
    moisture_levels = "agnostic",
    wavegrid        = .SAFANELLI_VISNIR_GRID,
    preprocess      = .SAFANELLI_VISNIR_REFL_PP,
    properties      = ossl_l1_properties,
    source          = "ossl",
    ossl_version    = "v1.2",
    ossl_level      = "L1",
    instruments     = ossl_visnir_instruments,
    citation        = "Safanelli et al. (2025) doi:10.1371/journal.pone.0296545"
  ),

  OSSL_MIR_PCAVAE = list(
    id              = "OSSL_MIR_PCAVAE",
    label           = "OSSL MIR \u2014 PCA(120) + soilVAE ensemble (full coverage)",
    sensor_type     = "mir",
    algorithm       = "pca_vae",
    sensors_allowed = NULL,
    moisture_levels = "agnostic",
    wavegrid        = seq(600, 4000, by = 2),
    preprocess      = .SAFANELLI_MIR_PP,
    properties      = ossl_l1_properties,
    source          = "ossl",
    ossl_version    = "v1.2",
    ossl_level      = "L1",
    instruments     = ossl_mir_instruments,
    citation        = "Safanelli et al. (2025) doi:10.1371/journal.pone.0296545"
  ),

  OSSL_NeoSpectra_Cubist = list(
    id              = "OSSL_NeoSpectra_Cubist",
    label           = "OSSL NeoSpectra \u2014 Cubist + PCA(120) [Safanelli 2025 replication]",
    sensor_type     = "neospectra",
    algorithm       = "cubist_pca",
    sensors_allowed = NULL,
    moisture_levels = "agnostic",
    wavegrid        = seq(1350, 2550, by = 2),
    preprocess      = .SAFANELLI_VISNIR_PP,
    properties      = ossl_l1_properties,
    source          = "ossl",
    ossl_version    = "v1.2",
    ossl_level      = "L1",
    instruments     = "Si-Ware NeoSpectra handheld (1350-2550 nm)",
    citation        = "Safanelli et al. (2025) doi:10.1371/journal.pone.0296545"
  ),

  OSSL_NeoSpectra_PCAVAE = list(
    id              = "OSSL_NeoSpectra_PCAVAE",
    label           = "OSSL NeoSpectra \u2014 PCA(120) + soilVAE ensemble",
    sensor_type     = "neospectra",
    algorithm       = "pca_vae",
    sensors_allowed = NULL,
    moisture_levels = "agnostic",
    wavegrid        = seq(1350, 2550, by = 2),
    preprocess      = .SAFANELLI_VISNIR_PP,
    properties      = ossl_l1_properties,
    source          = "ossl",
    ossl_version    = "v1.2",
    ossl_level      = "L1",
    instruments     = "Si-Ware NeoSpectra handheld (1350-2550 nm)",
    citation        = "Safanelli et al. (2025) doi:10.1371/journal.pone.0296545"
  ),

  OSSL_MIR_Cubist = list(
    id              = "OSSL_MIR_Cubist",
    label           = "OSSL MIR \u2014 Cubist + PCA(120) [Safanelli 2025 replication]",
    sensor_type     = "mir",
    algorithm       = "cubist_pca",
    sensors_allowed = NULL,
    moisture_levels = "agnostic",
    wavegrid        = seq(600, 4000, by = 2),
    preprocess      = .SAFANELLI_MIR_PP,
    properties      = ossl_l1_properties,
    source          = "ossl",
    ossl_version    = "v1.2",
    ossl_level      = "L1",
    instruments     = ossl_mir_instruments,
    citation        = "Safanelli et al. (2025) doi:10.1371/journal.pone.0296545"
  )
)

# KSSL families: the OSSL Cubist / PCA-VAE pipelines trained on the KSSL rows
# only (dataset.code_ascii_txt == "KSSL.SSL"), as Safanelli et al. (2025)
# report separately ("kssl" models in the S2 Table). Same grid and
# preprocessing as the OSSL family they derive from.
for (.base in c("OSSL_VisNIR_Cubist", "OSSL_MIR_Cubist",
                "OSSL_VisNIR_PCAVAE", "OSSL_MIR_PCAVAE")) {
  .f <- model_registry[[.base]]
  .f$id     <- sub("^OSSL_", "KSSL_", .base)
  .f$label  <- sub("^OSSL ", "KSSL ", .f$label)
  .f$subset <- "kssl"
  model_registry[[.f$id]] <- .f
}
rm(.base, .f)

# Partial-coverage ("sensor-agnostic") PCA-VAE families: the OSSL PCA-VAE
# pipeline trained on one instrument window only. A spectrum that covers a
# window but not the full grid is predicted by the widest window it covers.
# In a pilot (oc, clay.tot, al.ext; ca.ext, s.tot) each window model scored
# within 0.04 R2 of the full-coverage PCA-VAE, against 0.1-0.4 lower for the
# masked soilVAE on the same cut spectra. One MIR window, 700-3800 cm-1,
# covers the three MIR instrument cuts (from 650, from 700, to 3800).
for (.w in list(list(base = "OSSL_VisNIR_PCAVAE", tag = "800",  lo = 800,  hi = 2500),
                list(base = "OSSL_VisNIR_PCAVAE", tag = "1000", lo = 1000, hi = 2500),
                list(base = "OSSL_VisNIR_PCAVAE", tag = "1350", lo = 1350, hi = 2500),
                list(base = "OSSL_MIR_PCAVAE",    tag = "700_3800", lo = 700, hi = 3800))) {
  .f <- model_registry[[.w$base]]
  .f$id       <- paste0(.w$base, "_", .w$tag)
  .f$label    <- sub("\\(full coverage\\)",
                     sprintf("(%g-%g %s window)", .w$lo, .w$hi,
                             if (.f$sensor_type == "mir") "cm-1" else "nm"),
                     .f$label)
  .f$wavegrid <- .f$wavegrid[.f$wavegrid >= .w$lo & .f$wavegrid <= .w$hi]
  .f$window   <- c(.w$lo, .w$hi)
  model_registry[[.f$id]] <- .f
}
rm(.w, .f)

#' Lookup a model family
#'
#' Built-in families come from \code{model_registry}; families made by
#' \code{train_sensor_model()} are read from \code{model_dir}.
#'
#' @param id Family ID string
#' @param model_dir Root model directory searched for families made by
#'   \code{train_sensor_model()}
#' @return Named list describing the family
#' @examples
#' fam <- get_family("OSSL_VisNIR_PCAVAE")
#' fam$label
#' @export
get_family <- function(id, model_dir = .default_model_dir()) {
  fam <- model_registry[[id]]
  if (is.null(fam)) fam <- .custom_family(id, model_dir)
  if (is.null(fam)) stop("Unknown model family: '", id,
    "'. Available: ", paste(names(model_registry), collapse = ", "),
    " (and families made by train_sensor_model() in '", model_dir, "').")
  fam
}

#' Test whether a family matches a sensor type
#'
#' @param fam Family list from \code{model_registry}
#' @param sensor_type Character: \code{"visnir"} or \code{"mir"}
#' @param moisture Ignored; retained for backward compatibility
#' @return Logical
#' @examples
#' family_matches(get_family("OSSL_MIR_Cubist"), "mir")
#' @export
family_matches <- function(fam, sensor_type, moisture = "agnostic") {
  identical(fam$sensor_type, sensor_type)
}

#' Get a display label for a soil property key
#'
#' @param key Soil property key string (e.g. \code{"oc"})
#' @return Human-readable label string
#' @examples
#' property_label("clay.tot")
#' @export
property_label <- function(key) {
  lbl <- ossl_l1_labels[key]
  if (!is.na(lbl)) return(unname(lbl))
  key
}
