groups2 <- list(Cancer_Epithelial = "Cancer Epithelial", immune = c("B-cells", "T-cells", "Myeloid"),
  stromal = c("Endothelial", "CAFs", "PVL"), Normal_Epithelial = "Normal Epithelial")
recover2 <- function(object) {
  phi <- object@initial.reference@phi.cs
  phi <- phi / pmax(rowSums(phi), 1e-8 * (rowSums(phi) == 0))
  theta <- object@Post.ini.cs@theta
  theta <- theta[colnames(phi), , drop = FALSE]
  scaler <- object@initial.scaler
  stopifnot(identical(colnames(theta), colnames(scaler)), nrow(phi) == nrow(scaler))
  ans <- lapply(groups2, function(types) {
    stopifnot(all(types %in% names(object@map)))
    states <- unlist(object@map[types], use.names = FALSE)
    stopifnot(length(states) > 0)
    z <- (phi[, states, drop = FALSE] %*% theta[states, , drop = FALSE]) * scaler
    stopifnot(all(is.finite(z)))
    dimnames(z) <- list(rownames(phi), colnames(theta))
    z
  })
  ans
}
fractions2 <- function(object) {
  t(vapply(groups2, function(types) colSums(object@Post.ini.ct@theta[types, , drop = FALSE]),
    numeric(ncol(object@Post.ini.ct@theta))))
}
