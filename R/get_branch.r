get_branch <- function(node) {
  path <- c(node)
  while (node != 1) {
    node <- floor(node / 2)
    path <- c(path, node)
  }
  return(rev(path))
}