check_continuous_split <- function(split_row) {
  if (length(split_row$ncat) != 1) {stop("Malformed split row.")}
  if (!(split_row$ncat %in% c(-1, 1))) {
    stop("This implementation is for continuous predictors only.\n",
         "Split on ", split_row$var,
         " has ncat = ", split_row$ncat, ".")
  }
}