# Assignment problem (Hungarian algorithm, O(n^3)): the column for every row of
# the square matrix `w` so that the sum of the chosen elements is largest.
best_matching <- function(w) {
  n <- nrow(w)
  if (n == 0L) return(integer())
  cost <- max(w) - w
  u <- numeric(n + 1L); v <- numeric(n + 1L)
  p <- integer(n + 1L); way <- integer(n + 1L)      # column j (1 = dummy) -> row
  for (i in seq_len(n)) {
    p[1L] <- i; j0 <- 1L
    minv <- rep(Inf, n + 1L); used <- logical(n + 1L)
    repeat {
      used[j0] <- TRUE
      i0 <- p[j0]
      free <- which(!used)
      cur <- cost[i0, free - 1L] - u[i0] - v[free]
      upd <- cur < minv[free]
      minv[free[upd]] <- cur[upd]; way[free[upd]] <- j0
      j1 <- free[which.min(minv[free])]; delta <- minv[j1]
      us <- which(used)
      u[p[us]] <- u[p[us]] + delta; v[us] <- v[us] - delta
      minv[free] <- minv[free] - delta
      j0 <- j1
      if (p[j0] == 0L) break
    }
    repeat {
      j1 <- way[j0]; p[j0] <- p[j1]; j0 <- j1
      if (j0 == 1L) break
    }
  }
  out <- integer(n)
  out[p[-1L]] <- seq_len(n)
  out
}
