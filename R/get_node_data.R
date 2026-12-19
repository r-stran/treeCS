get_node_data <- function(node, df, splits, csplit) {
  if (node == 1) {
    return(df)
  }
  path <- get_branch(node)
  idx <- rep(TRUE, nrow(df))
  for (i in 1:(length(path) - 1)) {
    parent <- path[i]
    child  <- path[i + 1]
    split_row <- splits[
      splits$node == parent &
        splits$type == "primary",
      ,
      drop = FALSE
    ]
    var <- split_row$var[1]
    k <- split_row$ncat[1]
    split_val <- split_row$split[1]
    if (k == -1) {
      if (child == 2 * parent) {
        idx <- idx & (df[[var]] < split_val)
      } else {
        idx <- idx & (df[[var]] >= split_val)
      }
    } else if (k == 1) {
      if (child == 2 * parent) {
        idx <- idx & (df[[var]] >= split_val)
      } else {
        idx <- idx & (df[[var]] < split_val)
      }
    } else if (k > 1) {
      v <- csplit[split_val, 1:k]
      levs <- levels(df[[var]])
      left_levels <- levs[v == 1]
      right_levels <- levs[v == 3]
      if (child == 2 * parent) {
        idx <- idx & (df[[var]] %in% left_levels)
      } else {
        idx <- idx & (df[[var]] %in% right_levels)
      }
    }
  }
  df[idx, , drop = FALSE]
}