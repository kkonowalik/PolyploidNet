#' Partition alleles into pairs (one pair per ploidy/2 slot)
#'
#' Alleles are padded with `NA` up to `ploidy` slots. All perfect matchings of
#' the slots are enumerated recursively: the first slot is paired with each
#' later slot in turn, then the remaining slots are processed. `NA` padding is
#' then dropped, and partitions that become identical as sets of pairs (ignoring
#' the order of pairs and the order within a pair) are removed, keeping the
#' first occurrence. Alleles keep their input order within each pair.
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
  slots <- c(alleles, rep(NA_character_, ploidy - length(alleles)))

  # matchings of slot indices, as lists of 2-element integer vectors
  matchings <- function(idx) {
    if (length(idx) == 0L) return(list(list()))
    first <- idx[1]
    out <- list()
    for (j in seq_along(idx)[-1]) {
      rest <- matchings(idx[-c(1L, j)])
      for (m in rest) out[[length(out) + 1L]] <- c(list(c(first, idx[j])), m)
    }
    out
  }

  parts <- lapply(matchings(seq_len(ploidy)), function(m) {
    lapply(m, function(p) {
      a <- slots[p]
      a[!is.na(a)]
    })
  })

  keys <- vapply(parts, function(part) {
    pk <- vapply(part, function(p) paste(sort(p), collapse = "\r"), "")
    paste(sort(pk), collapse = "\n")
  }, "")
  parts[!duplicated(keys)]
}

#' All permutations of 1:p, identity first, then lexicographic
#'
#' @param p Positive integer.
#' @return Integer matrix with `factorial(p)` rows and `p` columns.
#' @keywords internal
subgenome_permutations <- function(p) {
  if (!is.numeric(p) || length(p) != 1L || is.na(p) || p < 1) {
    stop("`p` must be a positive integer.", call. = FALSE)
  }
  perms <- function(v) {
    if (length(v) == 1L) return(matrix(v, 1L, 1L))
    do.call(rbind, lapply(seq_along(v), function(i) {
      cbind(v[i], perms(v[-i]))
    }))
  }
  m <- perms(seq_len(p))
  storage.mode(m) <- "integer"
  m
}

#' Number of step-2 combinations
#'
#' @param p Ploidy.
#' @param n_loci Number of loci.
#' @return `factorial(p)^(n_loci - 1)`.
#' @keywords internal
n_step2_combinations <- function(p, n_loci) {
  factorial(p)^(n_loci - 1)
}

#' Permutation rows that give distinct assignments of pairs to subgenomes
#'
#' Row `r` of `perms` gives subgenome `j` the pair `part[[perms[r, j]]]`. Two
#' rows are equivalent when every subgenome gets the same set of alleles
#' (empty pairs are all the same, the order within a pair is irrelevant). The
#' first row of each class is kept, so the order of `perms` is preserved.
#'
#' @param part A partition: list of `p` character vectors (pairs, possibly
#'   empty), as from [pair_partitions()].
#' @param perms Permutation matrix, as from [subgenome_permutations()].
#' @return Integer vector of the kept row indices of `perms`.
#' @keywords internal
distinct_assignments <- function(part, perms = subgenome_permutations(length(part))) {
  pk <- vapply(part, function(x) paste(sort(x), collapse = "\r"), "")
  keys <- apply(perms, 1L, function(r) paste(pk[r], collapse = "\n"))
  which(!duplicated(keys))
}

#' Number of distinct assignments of a partition's pairs to subgenomes
#'
#' `factorial(p) / factorial(e)`, where `e` is the number of empty pairs; the
#' length of [distinct_assignments()] without enumerating the permutations.
#'
#' @param part A partition (list of `p` character vectors).
#' @return A number.
#' @keywords internal
n_distinct_assignments <- function(part) {
  factorial(length(part)) / factorial(sum(lengths(part) == 0L))
}
