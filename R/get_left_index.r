get_left_index <- function(node_df, split_row) {
  check_continuous_split(split_row)
  var <- split_row$var[1]
  cut <- as.numeric(split_row$split[1])
  ncat <- split_row$ncat[1]
  x <- node_df[[var]]
  if (ncat == -1) {
    left <- x < cut
  } else {
    left <- x >= cut
  }
  left[is.na(left)] <- FALSE
  which(left)
}