get_splits <- function(fit) {
  frame <- fit$frame
  splits <- fit$splits
  row_idx <- 1
  out <- data.frame()
  for (i in 1:nrow(frame)) {
    if (frame$var[i] != "<leaf>") {
      node <- row.names(frame)[i]
      ncomp <- frame$ncompete[i]
      nsurr <- frame$nsurrogate[i]
      # ------------------------------
      # Primary
      # ------------------------------
      primary <- splits[row_idx, , drop = FALSE]
      tmp_primary <- data.frame(
        node = node,
        var = row.names(primary),
        split = primary[, "index"],
        ncat = primary[, "ncat"],
        type = "primary",
        row.names = NULL
      )
      # ------------------------------
      # Competitors
      # ------------------------------
      start <- row_idx + 1
      end <- start + ncomp - 1
      if (ncomp > 0) {
        comp <- splits[start:end, , drop = FALSE]
        tmp_comp <- data.frame(
          node = node,
          var = row.names(comp),
          split = comp[, "index"],
          ncat = comp[, "ncat"],
          type = "competitor",
          row.names = NULL
        )
        tmp <- rbind(tmp_primary, tmp_comp)
      } else {
        tmp <- tmp_primary
      }
      out <- rbind(out, tmp)
      # move pointer
      row_idx <- row_idx + ncomp + nsurr + 1
    }
  }
  return(out)
}