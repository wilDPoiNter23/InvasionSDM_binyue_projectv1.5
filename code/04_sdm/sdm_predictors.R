# Predictor policy shared by the SDM fitting entry points.
# Keep the original input stack intact for historical analyses.
is_reclamation_layer <- function(x) {
  grepl("^reclamation_raster([._][0-9]+)?([.]tif(f)?)?$", trimws(x), ignore.case = TRUE)
}

check_sdm_predictors <- function(x) {
  if (!length(x) || anyNA(x) || any(!nzchar(trimws(x)))) {
    stop("SDM predictors must have nonempty names")
  }
  if (any(is_reclamation_layer(x))) {
    stop("Incompatible SDM input contains reclamation_raster. Use a new predictor design.")
  }
  invisible(x)
}

sdm_predictors <- function(stack) {
  keep <- !is_reclamation_layer(names(stack))
  if (!any(keep)) stop("No SDM predictors remain after excluding reclamation_raster")
  if (!all(keep)) stack <- stack[[which(keep)]]
  check_sdm_predictors(names(stack))
  stack
}
