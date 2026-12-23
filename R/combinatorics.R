#' Partition alleles into pairs (one pair per ploidy/2 slot)
#'
#' All ways to split the alleles into `ploidy / 2` pairs, of which some can be
#' incomplete or empty if there are fewer alleles than the ploidy. The first
#' allele is paired with each later allele in turn and then with an empty
#' place, and so on with the remaining alleles. Alleles keep their input order
#' within each pair.
#'
#' @param alleles Character vector of unique allele names (at most `ploidy`).
#' @param ploidy Even integer >= 2.
#' @return A list of partitions; each partition is a list of `ploidy / 2`
#'   character vectors (length 0 to 2; empty pairs are `character(0)`).
#' @keywords internal
pair_partitions <- function(alleles, ploidy) {
  if (!is.numeric(ploidy) || length(ploidy) != 1L || is.na(ploidy) ||
      ploidy < 2 || ploidy %% 2 != 0) {
    stop("`ploidy` must be an even integer >= 2.", call. = FALSE)
  }
  alleles <- as.character(alleles)
  if (anyNA(alleles)) stop("`alleles` must not contain NA.", call. = FALSE)
  if (anyDuplicated(alleles)) {
    stop("Duplicate allele names: ",
         paste(unique(alleles[duplicated(alleles)]), collapse = ", "),
         call. = FALSE)
  }
  if (length(alleles) > ploidy) {
    stop("There are more alleles than ploidy (", length(alleles), " > ",
         ploidy, ").", call. = FALSE)
  }
  p <- ploidy / 2
  # pairs of the alleles `idx` with `free` empty places left
  splits <- function(idx, free) {
    if (!length(idx)) return(list(list()))
    out <- list()
    for (j in idx[-1L]) for (m in splits(setdiff(idx[-1L], j), free)) {
      out[[length(out) + 1L]] <- c(list(alleles[c(idx[1L], j)]), m)
    }
    if (free > 0L) for (m in splits(idx[-1L], free - 1L)) {
      out[[length(out) + 1L]] <- c(list(alleles[idx[1L]]), m)
    }
    out
  }
  lapply(splits(seq_along(alleles), ploidy - length(alleles)), function(x) {
    c(x, rep(list(character(0)), p - length(x)))
  })
}

#' Permutations of 1:p, identity first, then lexicographic
#'
#' Row `r` of the result gives subgenome `j` the pair number `m[r, j]` of a
#' partition. Empty pairs are all the same, so permutations that differ only
#' in their order lead to the same assignment, and only the first of them is
#' given.
#'
#' @param p Positive integer.
#' @param empty Numbers of the empty pairs.
#' @return Integer matrix with `p` columns and `factorial(p)` rows, divided by
#'   `factorial(length(empty))`.
#' @keywords internal
subgenome_permutations <- function(p, empty = integer()) {
  if (!is.numeric(p) || length(p) != 1L || is.na(p) || p < 1) {
    stop("`p` must be a positive integer.", call. = FALSE)
  }
  perms <- function(v) {
    if (!length(v)) return(matrix(0L, 1L, 0L))
    first <- v[!v %in% empty[-match(TRUE, empty %in% v, nomatch = length(empty) + 1L)]]
    do.call(rbind, lapply(first, function(x) {
      rest <- perms(v[v != x])
      cbind(rep(x, nrow(rest)), rest)
    }))
  }
  empty <- sort(as.integer(empty))
  m <- perms(seq_len(p))
  dimnames(m) <- NULL
  storage.mode(m) <- "integer"
  m
}

# The first `most` rows of expand.grid(1:n[1], 1:n[2], ...) as a matrix.
first_combinations <- function(n, most) {
  k <- seq_len(min(prod(n), most)) - 1
  before <- cumprod(c(1, n))[seq_along(n)]
  matrix(vapply(seq_along(n), function(i) (k %/% before[i]) %% n[i] + 1, k), length(k))
}
