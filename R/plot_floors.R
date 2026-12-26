# The chart "floors" of plot.parent_probabilities(): the tree of the diploids at the
# top, one floor for every ploidy below, and a line from every probable parent to
# its polyploids. layout_floors() calculates all positions (without drawing, so
# that it can be tested), draw_floors() draws them.

# Fixed order of colours that differ for people with colour vision deficiencies, too
chart_colours <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647")

# Probabilities are never written as 1 or 0: the samples cannot show that
number_text <- function(p) ifelse(p > 0.995, ">0.99", ifelse(p < 0.005, "<0.01", sprintf("%.2f", p)))

# One colour per species; with more than eight, one per ploidy
species_colours <- function(name, ploidy) {
  key <- if (length(unique(name)) <= length(chart_colours)) match(name, unique(name)) else match(ploidy, sort(unique(ploidy)))
  chart_colours[pmin(key, length(chart_colours))]
}

# The polyploid of every parental lineage in the tree x$tree (NA: a diploid)
lineage_owner <- function(x, tip) {
  o <- x$origin
  genomes <- ifelse(o$ploidy %% 2L == 0L, o$ploidy %/% 2L, o$ploidy)
  rep(o$polyploid, genomes)[match(tip, paste(rep(o$polyploid, genomes), sequence(genomes), sep = "_"))]
}

# Direct parents as lines: `from` (text), `to`, the probability, and its range
floor_links <- function(x, by, min) {
  if (by == "accession") {
    l <- x$links
    out <- data.frame(from = l$parent, to = l$polyploid, type = l$type, probability = l$probability, low = NA_real_, high = NA_real_)
    if (!is.null(l$lowest)) out[c("low", "high")] <- l[c("lowest", "highest")]
  } else {
    l <- x$taxon_parents
    several <- l$taxon %in% x$taxa$taxon[x$taxa$accessions > 1L]
    out <- data.frame(from = l$parent, to = l$taxon, type = l$type, probability = l$probability,
                      low = ifelse(several, l$from, if (is.null(l$lowest)) NA_real_ else l$lowest),
                      high = ifelse(several, l$to, if (is.null(l$highest)) NA_real_ else l$highest))
  }
  out[out$probability >= min, , drop = FALSE]
}

# `width(text)`: width of a text in units of the x axis (one unit: distance of two diploids)
layout_floors <- function(x, by = "species", polyploid = NULL, min = 0.05, width = function(s) 0.12 * nchar(s)) {
  links <- floor_links(x, by, min)
  o <- x$origin
  o$taxon <- x$settings$taxon[o$polyploid]
  nodes <- if (by == "accession") {
    data.frame(name = o$polyploid, taxon = o$taxon, ploidy = o$ploidy, allo = o$allo, n = 1L)
  } else {
    t <- x$taxa
    data.frame(name = t$taxon, taxon = t$taxon, ploidy = t$ploidy, allo = as.vector(tapply(o$allo, factor(o$taxon, t$taxon), mean)), n = t$accessions)
  }
  nodes$colour <- species_colours(nodes$taxon, nodes$ploidy)
  if (!is.null(polyploid)) {
    keep <- polyploid
    repeat {                                             # with its parents that are polyploids
      i <- links$to %in% nodes$name[nodes$name %in% keep | nodes$taxon %in% keep]
      more <- unique(c(keep, links$from[i & links$type == "polyploid"], unlist(x$groups_of[links$from[i & links$type == "polyploids"]])))
      if (length(more) == length(keep)) break
      keep <- more
    }
    nodes <- nodes[nodes$name %in% keep | nodes$taxon %in% keep, , drop = FALSE]
    links <- links[links$to %in% nodes$name, , drop = FALSE]
  }
  # tree of the diploids; other lineages of polyploids and hybrids are left out
  tree <- x$tree
  g <- attr(tree, "genomes")
  poly <- tree$tip.label[!is.na(lineage_owner(x, tree$tip.label))]
  # (a possible hybrid H has the tips H_1 and H_2 if it is one, and otherwise H)
  hybrid <- x$settings$hybrids
  hybrid <- hybrid[paste0(hybrid, "_1") %in% names(g) & paste0(hybrid, "_2") %in% names(g)]
  tree <- ape::drop.tip(tree, c(poly, paste0(hybrid, rep("_2", length(hybrid)))))
  first <- match(paste0(hybrid, rep("_1", length(hybrid))), tree$tip.label)
  tree$tip.label[first] <- hybrid
  tree$edge.length <- NULL
  n <- length(tree$tip.label)
  kids <- split(tree$edge[, 2L], factor(tree$edge[, 1L], levels = n + seq_len(tree$Nnode)))
  tips_of <- function(v) if (v <= n) v else unlist(lapply(kids[[v - n]], tips_of))
  # relatives that were not sampled: a branch next to the smallest clade with all of the species
  key <- unique(links$from[links$type == "unsampled"])
  clade <- vapply(key, function(k) {
    m <- match(x$groups_of[[k]], tree$tip.label)
    if (length(m) < 2L || anyNA(m)) n + 1L else ape::getMRCA(tree, m)
  }, 1L)
  order_of <- function(v) if (v <= n) v else c(unlist(lapply(kids[[v - n]], order_of)), -which(clade == v))
  place <- function() {                                  # tips from left to right; negative: ghosts
    sequence <- order_of(n + 1L)
    at <- seq_along(sequence)
    list(tip = at[match(seq_len(n), sequence)], ghost = at[match(-seq_along(key), sequence)])
  }
  ploidies <- sort(unique(nodes$ploidy))
  nodes$floor <- match(nodes$ploidy, ploidies)
  nodes$width <- pmax(width(nodes$name) + 0.35, 0.9)
  # (the polyploids in the text of `from`, one or several)
  source <- lapply(seq_len(nrow(links)), function(i) {
    switch(links$type[i], polyploid = which(nodes$taxon == links$from[i]), polyploids = which(nodes$taxon %in% x$groups_of[[links$from[i]]]), integer())
  })
  links$floor0 <- vapply(source, function(i) if (length(i)) max(nodes$floor[i]) else 0L, 1L)
  links$floor0[links$type %in% c("polyploid", "polyploids") & !lengths(source)] <- NA
  source <- source[!is.na(links$floor0)]
  links$floor1 <- nodes$floor[match(links$to, nodes$name)]
  links <- links[!is.na(links$floor0), , drop = FALSE]
  # polyploids: at the mean position of their parents, without overlaps. Lines that
  # skip a floor get a place of their own there (`via`), so that they do not cross a box.
  put <- function(p) {
    at <- rep(NA_real_, nrow(nodes))
    via <- matrix(NA_real_, nrow(links), length(ploidies))
    way <- 0
    from <- function() {
      x <- rep(NA_real_, nrow(links))
      a <- links$type == "species"; b <- links$type == "unsampled"; m <- which(lengths(source) > 0L)
      x[a] <- p$tip[match(links$from[a], tree$tip.label)]
      x[b] <- p$ghost[match(links$from[b], key)]
      x[m] <- vapply(source[m], function(i) mean(at[i]), 0)
      x
    }
    last <- from()                                       # where the line comes from
    for (f in seq_along(ploidies)) {
      new <- links$floor0 == f - 1L & lengths(source) > 0L
      last[new] <- from()[new]
      i <- which(nodes$floor == f)
      want <- vapply(i, function(k) {
        l <- which(links$to == nodes$name[k] & !is.na(last))
        if (length(l)) stats::weighted.mean(last[l], links$probability[l]) else (n + length(key) + 1) / 2
      }, 0)
      # accessions of a species stay together
      want <- stats::ave(want, nodes$taxon[i]) + 1e-3 * (want - mean(want))
      d <- which(links$floor0 < f & links$floor1 > f & !is.na(last))
      want <- c(want, last[d])
      o <- order(want)
      x <- numeric(length(want))
      x[o] <- spread(want[o], c(nodes$width[i] + 0.35, rep(0.3, length(d)))[o])
      at[i] <- x[seq_along(i)]
      via[d, f] <- x[-seq_along(i)]
      way <- way + sum(links$probability[d] * abs(via[d, f] - last[d]))
      last[d] <- via[d, f]
    }
    way <- way + sum(links$probability * abs(last - at[match(links$to, nodes$name)]), na.rm = TRUE)
    list(at = at, from = from(), via = via, way = way)
  }
  # turn clades around while the lines become shorter
  p <- place(); q <- put(p); best <- q$way
  for (round in 1:3) {
    better <- FALSE
    for (v in seq_along(kids)) {
      old <- kids[[v]]
      kids[[v]] <- rev(old)
      p2 <- place(); q2 <- put(p2); new <- q2$way
      if (new < best - 1e-9) { best <- new; p <- p2; q <- q2; better <- TRUE } else kids[[v]] <- old
    }
    if (!better) break
  }
  nodes$x <- q$at
  links$x0 <- q$from
  links$x1 <- nodes$x[match(links$to, nodes$name)]
  links$source <- source
  links$via <- lapply(seq_len(nrow(links)), function(i) q$via[i, ])
  links$colour <- nodes$colour[match(links$to, nodes$name)]
  links <- links[!is.na(links$x0), , drop = FALSE]
  # lines reach a box side by side
  for (k in unique(links$to)) {
    i <- which(links$to == k)
    w <- nodes$width[match(k, nodes$name)] * 0.7
    came <- vapply(i, function(z) { v <- links$via[[z]]; v <- v[!is.na(v)]; if (length(v)) v[length(v)] else links$x0[z] }, 0)
    links$x1[i[order(came)]] <- links$x1[i[1L]] + if (length(i) > 1L) seq(-w / 2, w / 2, length.out = length(i)) else 0
  }
  # heights of the inner nodes: number of branching levels
  level <- numeric(n + tree$Nnode)
  xx <- c(p$tip, numeric(tree$Nnode))
  walk <- function(v) {
    if (v <= n) return(invisible())
    for (k in kids[[v - n]]) walk(k)
    level[v] <<- max(level[kids[[v - n]]]) + 1
    xx[v] <<- mean(range(xx[kids[[v - n]]]))
  }
  walk(n + 1L)
  up <- tree$edge[match(clade, tree$edge[, 2L]), 1L]     # (NA: the root)
  ghosts <- data.frame(name = key, x = p$ghost, from_x = xx[clade], level = ifelse(is.na(up), level[clade] + 0.5, (level[clade] + level[up]) / 2),
                       stringsAsFactors = FALSE)
  list(nodes = nodes, links = links, ghosts = ghosts, ploidies = ploidies, by = by,
       tree = list(edge = tree$edge, x = xx, level = level, label = tree$tip.label, n = n))
}

# Moves points apart until boxes of these widths do not overlap (`want` in increasing order)
spread <- function(want, width) {
  n <- length(want)
  if (n < 2L) return(want)
  gap <- cumsum(c(0, (width[-n] + width[-1L]) / 2))
  y <- want - gap
  # increasing sequence with the least squares (pool adjacent violators)
  stats::isoreg(y)$yf + gap
}

# From the left to the right end of everything
floor_span <- function(l) {
  range(l$tree$x, l$ghosts$x, l$nodes$x - l$nodes$width / 2, l$nodes$x + l$nodes$width / 2, unlist(l$links$via), na.rm = TRUE)
}

draw_floors <- function(x, by, polyploid, min, numbers, main) {
  ink <- "#191919"; soft <- "#666666"; pale <- "#b9b9b9"; surface <- "#ffffff"; band <- "#f4f5f7"
  old <- graphics::par(mar = c(0.4, 0.4, if (is.null(main)) 0.4 else 2.2, 0.4), xpd = NA)
  on.exit(graphics::par(old), add = TRUE)
  graphics::plot.new()
  inches <- graphics::par("pin")
  # sizes of the texts are only known in relation to the width of the chart: two rounds
  first <- layout_floors(x, by, polyploid, min)
  cex <- min(1, max(0.6, inches[1L] / 7))
  left <- 0.45 * cex                                      # inches for the names of the floors
  measure <- function(l) (inches[1L] - left - 0.1) / (diff(floor_span(l)) + 1)
  inch <- measure(first)
  wide <- function(s, c = cex) graphics::strwidth(s, "inches", cex = c)
  for (k in 1:2) {
    l <- layout_floors(x, by, polyploid, min, function(s) wide(s) / inch)
    inch <- measure(l)
  }
  xs <- floor_span(l)
  xlim <- c(xs[1L] - 0.5 - left / inch, xs[2L] + 0.5 + 0.1 / inch)
  # names of the diploids: upright if they do not fit side by side
  dip <- c(l$tree$label, rep("?", nrow(l$ghosts)))
  dip <- trunc_line(dip, 34L)
  turn <- max(wide(dip)) > 0.92 * inch
  line <- graphics::strheight("X", "inches", cex = cex)
  tall <- if (turn) max(wide(dip)) + 0.12 else 2.4 * line
  legend <- 5 * line
  F <- length(l$ploidies)
  room <- inches[2L] - tall - legend
  top <- min(0.26 * room, 0.28 * max(l$tree$level) + 0.2)  # the tree of the diploids
  each <- (room - top) / F
  box <- min(0.42 * each, 3.6 * line)
  graphics::plot.window(xlim, c(0, inches[2L]), xaxs = "i", yaxs = "i")
  tip <- inches[2L] - top                                 # y of the tips of the tree
  base <- tip - tall                                      # lower edge of the diploids' floor
  y_of <- function(f) base - (f - 1) * each - each + box / 2 + 0.1 * each  # middle of the boxes
  for (f in 0:F) {
    lo <- if (f == 0L) base else base - f * each
    hi <- if (f == 0L) inches[2L] else base - (f - 1) * each
    if (f %% 2L == 0L) graphics::rect(xlim[1L], lo, xlim[2L], hi, col = band, border = NA)
    graphics::text(xlim[1L] + 0.08 / inch, if (f == 0L) (tip + base) / 2 else y_of(f), if (f == 0L) "2x" else paste0(l$ploidies[f], "x"),
                   adj = c(0, 0.5), font = 2, cex = 1.15 * cex, col = soft)
  }
  # tree of the diploids
  h <- function(v) tip + 0.05 + (top - 0.2) * v / (max(l$tree$level) + 0.5)
  e <- l$tree$edge
  for (i in seq_len(nrow(e))) {
    a <- e[i, 1L]; b <- e[i, 2L]
    graphics::lines(l$tree$x[c(b, b, a)], h(l$tree$level[c(b, a, a)]), col = soft, lwd = 1.4)
  }
  root <- l$tree$n + 1L
  graphics::segments(l$tree$x[root], h(l$tree$level[root]), y1 = h(l$tree$level[root] + 0.5), col = soft, lwd = 1.4)
  if (nrow(l$ghosts)) for (i in seq_len(nrow(l$ghosts))) {
    g <- l$ghosts[i, ]
    graphics::lines(c(g$from_x, g$x, g$x), h(c(g$level, g$level, 0)), col = soft, lwd = 1.2, lty = 3)
  }
  # lines, the most probable ones last
  N <- l$nodes
  several <- N$taxon %in% x$taxa$taxon[x$taxa$accessions > 1L]
  note <- (if (l$by == "accession") 1.6 else 1.35) * line                                   # room for the text below a box
  # the parts of a line: from a parent, through the floors in between, to the polyploid
  parts <- function(k) {
    up <- k$floor0 > k$floor1                             # (such as a triploid from a tetraploid)
    y0 <- if (k$floor0 == 0L) base + 0.03 else if (up) y_of(k$floor0) + box / 2 else
      y_of(k$floor0) - box / 2 - (if (any(several[k$source[[1L]]])) note else 0) - if (k$type == "polyploids") 0.12 * each else 0
    y1 <- if (up) y_of(k$floor1) - box / 2 - if (several[match(k$to, N$name)]) note else 0 else y_of(k$floor1) + box / 2
    v <- k$via[[1L]]
    f <- which(!is.na(v))
    px <- c(k$x0, rep(v[f], each = 2L), k$x1)
    py <- c(y0, as.vector(rbind(y_of(f) + box / 2, y_of(f) - box / 2)), y1)
    lapply(seq_len(length(px) - 1L), function(i) list(x = px[i + 0:1], y = py[i + 0:1]))
  }
  bend <- function(p, t) {
    m <- (p$y[1L] - p$y[2L]) / 2
    list(x = p$x[1L] * ((1 - t)^3 + 3 * t * (1 - t)^2) + p$x[2L] * (3 * t^2 * (1 - t) + t^3),
         y = p$y[1L] * (1 - t)^3 + 3 * (p$y[1L] - m) * t * (1 - t)^2 + 3 * (p$y[2L] + m) * t^2 * (1 - t) + p$y[2L] * t^3)
  }
  curve_at <- function(k, t) {
    b <- lapply(parts(k), bend, t = t)
    list(x = unlist(lapply(b, `[[`, "x")), y = unlist(lapply(b, `[[`, "y")))
  }
  L <- l$links[order(l$links$probability), , drop = FALSE]
  thick <- function(p) 0.8 + 9 * p * cex
  for (i in seq_len(nrow(L))) {
    p <- curve_at(L[i, ], seq(0, 1, length.out = 60))
    graphics::lines(p$x, p$y, lwd = thick(L$probability[i]), lend = 1, lty = if (L$type[i] %in% c("unsampled", "polyploids")) "33" else 1,
                    col = grDevices::adjustcolor(L$colour[i], 0.25 + 0.55 * L$probability[i]))
    if (L$floor0[i] > L$floor1[i]) {                      # upwards: an arrow
      k <- length(p$x)
      a <- (0.05 + 0.09 * L$probability[i]) * cex
      graphics::polygon(p$x[k] + c(-a, a, 0) / inch, p$y[k] + c(-1.6 * a, -1.6 * a, 0), col = L$colour[i], border = NA)
    }
  }
  # a relative of several polyploids: dotted lines from them to the start of the line
  for (i in which(L$type == "polyploids")) {
    p <- parts(L[i, ])[[1L]]
    k <- L$source[[i]]
    graphics::segments(N$x[k], y_of(N$floor[k]) - box / 2 - ifelse(several[k], note, 0), p$x[1L], p$y[1L], col = soft, lwd = 1.2, lty = 3)
  }
  # names of the diploids
  at <- c(l$tree$x[seq_len(l$tree$n)], l$ghosts$x)
  ghost <- seq_along(dip) > l$tree$n
  graphics::text(at[!ghost], if (turn) tip - 0.05 else tip - tall / 2, dip[!ghost], srt = if (turn) 90 else 0,
                 adj = if (turn) c(1, 0.5) else c(0.5, 0.5), cex = cex, font = 3, col = ink)
  if (any(ghost)) graphics::text(at[ghost], if (turn) tip - 0.05 - 0.6 * line else tip - tall / 2, "?", cex = 1.1 * cex, font = 2, col = soft)
  # polyploids
  y <- y_of(N$floor)
  graphics::rect(N$x - N$width / 2, y - box / 2, N$x + N$width / 2, y + box / 2, col = surface, border = N$colour, lwd = 2)
  graphics::text(N$x, y + 0.2 * box, N$name, cex = cex, font = 2, col = ink)
  graphics::text(N$x, y - 0.22 * box, paste0(ifelse(N$allo >= 0.5, "allo ", "auto "), number_text(pmax(N$allo, 1 - N$allo))), cex = 0.8 * cex, col = soft)
  # what several accessions have in common
  t <- x$taxa[x$taxa$accessions > 1L & x$taxa$taxon %in% N$taxon, , drop = FALSE]
  for (i in seq_len(nrow(t))) {
    k <- which(N$taxon == t$taxon[i])
    text <- paste0(t$accessions[i], " accessions, common origin ", number_text(t$one_origin[i]))
    if (l$by == "accession") {
      text <- paste0(t$taxon[i], ": ", text)
      graphics::segments(min(N$x[k] - N$width[k] / 2), y[k[1L]] - box / 2 - 0.04, max(N$x[k] + N$width[k] / 2), col = N$colour[k[1L]], lwd = 2)
    }
    graphics::text(mean(range(N$x[k])), y[k[1L]] - box / 2 - note + 0.6 * line, text, cex = 0.75 * cex, col = soft)
  }
  # numbers, where they do not cover each other
  if (numbers && nrow(L)) {
    c2 <- 0.78 * cex
    hh <- graphics::strheight("0", "inches", cex = c2)
    used <- cbind(N$x - N$width / 2, y - box / 2 - 1.3 * line, N$x + N$width / 2, y + box / 2)
    for (i in rev(seq_len(nrow(L)))) {
      range <- if (is.na(L$low[i])) "" else sprintf(" (%.2f-%.2f)", L$low[i], L$high[i])
      text <- paste0(number_text(L$probability[i]), range)
      w <- wide(text, c2) / inch / 2 + 0.03 / inch
      try <- c(0.5, 0.42, 0.58, 0.34, 0.66, 0.26, 0.74, 0.18, 0.82)
      z <- parts(L[i, ])
      p <- bend(z[[length(z)]], try)                      # (on the last part of the line)
      overlap <- vapply(seq_along(try), function(k) {
        b <- c(p$x[k] - w, p$y[k] - 0.8 * hh, p$x[k] + w, p$y[k] + 0.8 * hh)
        sum(pmax(0, pmin(used[, 3L], b[3L]) - pmax(used[, 1L], b[1L])) * pmax(0, pmin(used[, 4L], b[4L]) - pmax(used[, 2L], b[2L])))
      }, 0)
      k <- which(overlap <= min(overlap) + 1e-9)[1L]
      b <- c(p$x[k] - w, p$y[k] - 0.8 * hh, p$x[k] + w, p$y[k] + 0.8 * hh)
      graphics::rect(b[1L], b[2L], b[3L], b[4L], col = grDevices::adjustcolor(surface, 0.88), border = NA)
      graphics::text(p$x[k], p$y[k], text, cex = c2, col = ink)
      used <- rbind(used, b)
    }
  }
  # legend
  s <- c(0.1, 0.5, 1)
  yl <- 3.1 * line
  x0 <- xlim[1L] + 0.08 / inch
  graphics::text(x0, yl, "Line width: probability of being a parent", adj = c(0, 0.5), cex = 0.78 * cex, col = soft)
  x1 <- x0 + (wide("Line width: probability of being a parent", 0.78 * cex) + 0.2) / inch
  for (p in s) {
    graphics::segments(x1, yl, x1 + 0.3 / inch, yl, lwd = thick(p), lend = 1, col = pale)
    graphics::text(x1 + 0.36 / inch, yl, format(p), adj = c(0, 0.5), cex = 0.78 * cex, col = soft)
    x1 <- x1 + 0.72 / inch
  }
  several <- l$by == "species" && any(several)
  about <- c(if (any(L$floor0 > L$floor1)) "Arrow: the parent has the higher ploidy.", if (nrow(l$ghosts)) "? and dashed lines: a relative that was not sampled, or is extinct.",
             if (numbers && any(!is.na(L$low))) paste0("In brackets: ", paste(c(if (several) "lowest and highest value of the accessions",
                if (!is.null(x$leave_out)) "without any one of the loci"), collapse = ", or "), "."))
  if (length(about)) graphics::text(x0, 1.3 * line, paste(about, collapse = "  "), adj = c(0, 0.5), cex = 0.78 * cex, col = soft)
  if (!is.null(main)) graphics::title(main = main, adj = 0, col.main = ink)
  invisible(l)
}

# The chart "network": the most probable species tree from left to right. The parental
# lineages of every polyploid are coloured tips, and curves join them at the right.
layout_network <- function(x) {
  tree <- ape::ladderize(x$tree)
  n <- length(tree$tip.label)
  g <- attr(x$tree, "genomes")
  # rows of the tips from the top, as the edges are in the tree
  kids <- split(tree$edge[, 2L], factor(tree$edge[, 1L], levels = n + seq_len(tree$Nnode)))
  tips_of <- function(v) if (v <= n) v else unlist(lapply(kids[[v - n]], tips_of))
  y <- level <- numeric(n + tree$Nnode)
  y[tips_of(n + 1L)] <- rev(seq_len(n))
  walk <- function(v) {
    if (v <= n) return(invisible())
    for (k in kids[[v - n]]) walk(k)
    level[v] <<- max(level[kids[[v - n]]]) + 1
    y[v] <<- mean(range(y[kids[[v - n]]]))
  }
  walk(n + 1L)
  tips <- data.frame(label = tree$tip.label, y = y[seq_len(n)], sets = unname(g[tree$tip.label]), stringsAsFactors = FALSE)
  o <- x$origin
  tips$polyploid <- lineage_owner(x, tips$label)
  tips$sets <- tips$sets * ifelse(x$settings$ploidy[tips$polyploid] %% 2L == 0L, 2, 1)
  # one label per polyploid, at the mean height of its lineages
  want <- vapply(o$polyploid, function(p) mean(tips$y[tips$polyploid %in% p]), 0)
  k <- order(want)
  o <- o[k, ]
  o$y <- spread(want[k], rep(1.7, length(k)))
  o$colour <- species_colours(x$settings$taxon[x$origin$polyploid], x$origin$ploidy)[k]
  list(edge = tree$edge, y = y, level = level, n = n, tips = tips, polyploids = o,
       support = suppressWarnings(as.numeric(tree$node.label)))
}

draw_network <- function(x, main) {
  ink <- "#191919"; soft <- "#666666"
  l <- layout_network(x)
  old <- graphics::par(mar = c(0.6, 0.6, if (is.null(main)) 0.6 else 2.2, 0.6), xpd = NA)
  on.exit(graphics::par(old), add = TRUE)
  graphics::plot.new()
  size <- graphics::par("pin")
  range <- range(l$tips$y, l$polyploids$y) + c(-1.6, 0.6)
  cex <- max(0.55, min(1, size[2L] / diff(range) / 0.24, size[1L] / 6.5))
  wide <- function(s, c = cex) max(0, graphics::strwidth(s, "inches", cex = c))
  title <- paste0(l$polyploids$polyploid, " (", l$polyploids$ploidy, "x)")
  own <- !is.na(l$tips$polyploid)
  left <- max(1, min(0.5 * size[1L], size[1L] - wide(l$tips$label[!own]) - wide(title, 1.05 * cex) - 1.5 * cex))
  graphics::plot.window(c(0, size[1L]), range, xaxs = "i", yaxs = "i")
  at <- function(v) 0.15 + (left - 0.15) * (1 - v / (max(l$level) + 0.4))
  for (i in seq_len(nrow(l$edge))) {
    a <- l$edge[i, 1L]; b <- l$edge[i, 2L]
    k <- if (b <= l$n && own[b]) l$polyploids$colour[match(l$tips$polyploid[b], l$polyploids$polyploid)] else soft
    graphics::segments(at(l$level[a]), l$y[a], at(l$level[a]), l$y[b], col = soft, lwd = 1.5)
    graphics::segments(at(l$level[a]), l$y[b], at(l$level[b]), l$y[b], col = k, lwd = if (k == soft) 1.5 else 2.5)
  }
  root <- l$n + 1L
  graphics::segments(0.05, l$y[root], at(l$level[root]), col = soft, lwd = 1.5)
  # frequencies of the clades
  p <- l$support
  k <- which(!is.na(p) & seq_along(p) > 1L)
  graphics::text(at(l$level[l$n + k]) - 0.04, l$y[l$n + k], sprintf("%.2f", p[k]), adj = c(1, -0.35), cex = 0.68 * cex, col = soft)
  graphics::text(left + 0.08, l$tips$y[!own], l$tips$label[!own], adj = c(0, 0.5), font = 3, cex = cex, col = ink)
  # curves
  end <- size[1L] - wide(title, 1.05 * cex) - 0.25
  s <- seq(0, 1, length.out = 50)
  most <- max(l$tips$sets, 1, na.rm = TRUE)
  for (i in which(own)) {
    q <- match(l$tips$polyploid[i], l$polyploids$polyploid)
    y1 <- l$tips$y[i]; y2 <- l$polyploids$y[q]
    graphics::lines(left + (end - left) * s, y1 + (y2 - y1) * (3 * s^2 - 2 * s^3), lwd = 2 + 6 * l$tips$sets[i] / most, lend = 1,
                    col = grDevices::adjustcolor(l$polyploids$colour[q], 0.75))
    graphics::text(left + 0.06, y1, paste0(l$tips$sets[i], "x"), adj = c(0, -0.75), cex = 0.68 * cex, col = soft)
  }
  o <- l$polyploids
  graphics::points(rep(end, nrow(o)), o$y, pch = 21, cex = 1.8 * cex, bg = "#ffffff", col = o$colour, lwd = 2.5)
  graphics::text(end + 0.15, o$y, title, adj = c(0, 0.2), font = 2, cex = 1.05 * cex, col = ink)
  graphics::text(end + 0.15, o$y, paste(ifelse(o$allo >= 0.5, "allo", "auto"), number_text(pmax(o$allo, o$auto))), adj = c(0, 1.9), cex = 0.78 * cex, col = soft)
  graphics::text(0.05, range[1L] + 0.5, "Numbers in the tree: how often a group was found.  Curves: chromosome sets of each parental lineage.",
                 adj = c(0, 0.5), cex = 0.75 * cex, col = soft)
  if (!is.null(main)) graphics::title(main = main, adj = 0, col.main = ink)
  invisible(l)
}
