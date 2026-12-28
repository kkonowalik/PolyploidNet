# The chart "network" of plot.parent_probabilities(): one history, the most probable one. The tree of
# the diploids is at the left. Every ploidy has a column of its own at the right, the lowest one next to the
# diploids. A line leads from every parental lineage in the tree to its polyploid, and from
# a polyploid to those that descend from it. layout_network() calculates all positions (without
# drawing, so that it can be tested), draw_network() draws them.

# One box per polyploid. With by = "species", accessions that have a common origin in this tree share a box.
network_nodes <- function(x, by) {
  o <- x$origin
  taxon <- unname(x$settings$taxon[o$polyploid])
  origin <- attr(x$tree, "origins")[o$polyploid]
  unit <- if (by == "accession") seq_along(taxon) else match(paste(taxon, origin), unique(paste(taxon, origin)))
  nodes <- do.call(rbind, lapply(split(seq_along(unit), unit), function(i) {
    all <- sum(taxon == taxon[i[1L]])
    name <- if (length(i) == all) taxon[i[1L]] else if (length(i) == 1L) o$polyploid[i] else paste0(o$polyploid[i[1L]], " +", length(i) - 1L)
    data.frame(name = name, taxon = taxon[i[1L]], ploidy = o$ploidy[i[1L]], n = length(i), allo = mean(o$allo[i]), stringsAsFactors = FALSE)
  }))
  list(nodes = nodes, unit = stats::setNames(unit, o$polyploid))
}

layout_network <- function(x, by = "species", tall = 1.9) {
  tree <- x$tree
  line <- attr(tree, "lineages")
  # (a possible hybrid with one lineage in this tree is a normal diploid here)
  line <- line[!(line$name %in% x$settings$hybrids) | line$name %in% line$name[duplicated(line$name)], , drop = FALSE]
  tree$node.label <- NULL
  support <- suppressWarnings(as.numeric(x$tree$node.label))
  y <- network_nodes(x, by)
  nodes <- y$nodes
  line$unit <- unname(y$unit[line$name])               # (NA: a lineage of a hybrid diploid)
  n <- length(tree$tip.label)
  # the tips below every node, by number
  below <- c(as.list(seq_len(n)), unclass(ape::prop.part(tree)))
  up <- match(seq_along(below), tree$edge[, 2L])
  up <- tree$edge[up, 1L]
  tip <- match(line$tip, tree$tip.label)
  owner <- rep(NA_integer_, n)
  owner[tip] <- line$unit
  polyploid_tips <- line$tip[!is.na(line$unit)]
  taxon_of <- nodes$taxon[owner]
  # the box that is meant if a lineage comes from species `q`: the next one in the tree
  nearest <- function(k, q) {
    v <- up[k]
    while (!is.na(v)) {
      u <- owner[below[[v]]][taxon_of[below[[v]]] %in% q]
      if (length(u)) return(u[1L])
      v <- up[v]
    }
    NA_integer_
  }
  line$source <- NA_integer_
  for (i in which(line$type == "polyploid")) line$source[i] <- nearest(tip[i], line$parent[i])
  # accessions in one box: only the one with the most lineages is drawn
  accession <- unique(line$name[!is.na(line$unit)])
  count <- table(factor(line$name[is.na(line$source)], accession))
  show <- vapply(split(accession, y$unit[accession]), function(a) a[which.max(count[a])], "")
  line <- line[is.na(line$unit) | line$name %in% show, , drop = FALSE]
  # lines: from the tree, or from another box
  a <- line[!is.na(line$source), , drop = FALSE]
  key <- paste(a$unit, a$source)
  first <- !duplicated(key)
  probability <- function(unit, parent) {
    if (by == "accession") {
      i <- match(paste(nodes$name[unit], parent, sep = "\r"), paste(x$links$polyploid, x$links$parent, sep = "\r"))
      x$links$probability[i]
    } else {
      i <- match(paste(nodes$taxon[unit], parent, sep = "\r"), paste(x$taxon_parents$taxon, x$taxon_parents$parent, sep = "\r"))
      x$taxon_parents$probability[i]
    }
  }
  b <- line[is.na(line$source) & !is.na(line$unit), , drop = FALSE]
  links <- data.frame(tip = c(b$tip, rep(NA_character_, sum(first))), source = c(b$source, a$source[first]), unit = c(b$unit, a$unit[first]),
                      parent = c(b$parent, a$parent[first]), sets = c(b$amount, as.numeric(tapply(a$amount, factor(key, unique(key)), sum))), stringsAsFactors = FALSE)
  links$to <- nodes$name[links$unit]
  links$chance <- probability(links$unit, links$parent)
  links$probability <- rep(1, nrow(links))              # (all lines have the same weight for the positions)
  # the tree without lineages that come from other boxes, or that belong to an accession that is not shown
  gone <- setdiff(polyploid_tips, links$tip)
  clades <- lapply(below[-seq_len(n)], function(i) setdiff(tree$tip.label[i], gone))
  if (length(gone)) tree <- ape::drop.tip(tree, gone)
  n <- length(tree$tip.label)
  now <- lapply(unclass(ape::prop.part(tree)), function(i) tree$tip.label[i])
  id <- function(s) vapply(s, function(i) paste(sort(i), collapse = "\r"), "")
  support <- support[match(id(now), id(clades))]
  ploidies <- sort(unique(nodes$ploidy))
  nodes$floor <- match(nodes$ploidy, ploidies)
  nodes$width <- rep(tall, nrow(nodes))                  # (in rows: here, floors are columns)
  nodes$text <- with_ploidy(nodes$name, nodes$ploidy)
  source <- lapply(links$source, function(i) if (is.na(i)) integer() else i)
  links$floor0 <- ifelse(is.na(links$source), 0L, nodes$floor[links$source])
  links$floor1 <- nodes$floor[links$unit]
  kids <- split(tree$edge[, 2L], factor(tree$edge[, 1L], levels = n + seq_len(tree$Nnode)))
  row_of <- match(links$tip, tree$tip.label)
  value <- function(kids) {
    tips_of <- function(v) if (v <= n) v else unlist(lapply(kids[[v - n]], tips_of))
    rows <- match(seq_len(n), rev(tips_of(n + 1L)))
    c(list(rows = rows), place_floors(nodes, links, source, as.numeric(rows[row_of]), (n + 1) / 2, gap = 0.5, lane = 0.6))
  }
  q <- turn_clades(kids, value)
  kids <- q$kids
  nodes$x <- q$at
  links$x0 <- q$from
  links$source <- source
  links$via <- lapply(seq_len(nrow(links)), function(i) q$via[i, ])
  links$x1 <- side_by_side(links, nodes, 0.6 * nodes$width)
  links$colour <- species_colours(nodes$taxon, nodes$ploidy)[links$unit]
  nodes$colour <- species_colours(nodes$taxon, nodes$ploidy)
  at <- c(q$rows, numeric(tree$Nnode))
  level <- numeric(n + tree$Nnode)
  walk <- function(v) {
    if (v <= n) return(invisible())
    for (k in kids[[v - n]]) walk(k)
    level[v] <<- max(level[kids[[v - n]]]) + 1
    at[v] <<- mean(range(at[kids[[v - n]]]))
  }
  walk(n + 1L)
  # hybrid diploids: one label for their two lineages
  h <- line[is.na(line$unit), , drop = FALSE]
  marks <- hybrid_marks(x, 0)
  two <- lapply(unique(h$name), function(s) {
    i <- which(h$name == s)
    data.frame(species = s, rows = I(list(q$rows[match(h$tip[i], tree$tip.label)])), share = I(list(h$amount[i])), probability = marks$probability[match(s, marks$species)])
  })
  tips <- data.frame(label = tree$tip.label, y = q$rows, unit = links$unit[match(tree$tip.label, links$tip)], hybrid = h$name[match(tree$tip.label, h$tip)], stringsAsFactors = FALSE)
  tips$chance <- marks$probability[match(ifelse(is.na(tips$hybrid), tips$label, tips$hybrid), marks$species)]
  list(tree = list(edge = tree$edge, y = at, level = level, n = n, support = support), tips = tips, nodes = nodes, links = links,
       hybrids = do.call(rbind, two), ploidies = ploidies)
}

draw_network <- function(x, by, min, numbers, main) {
  ink <- "#191919"; soft <- "#666666"; surface <- "#ffffff"; band <- "#f4f5f7"
  l <- layout_network(x, by)
  N <- l$nodes; L <- l$links; tips <- l$tips
  old <- graphics::par(mar = c(0.4, 0.4, if (is.null(main)) 0.4 else 2.2, 0.4), xpd = NA)
  on.exit(graphics::par(old), add = TRUE)
  graphics::plot.new()
  size <- graphics::par("pin")
  span <- range(tips$y, N$x - N$width / 2, N$x + N$width / 2, unlist(L$via), na.rm = TRUE) + c(-0.6, 0.6)
  F <- length(l$ploidies)
  # names of the diploids; possible hybrids are marked
  dip <- is.na(tips$unit) & is.na(tips$hybrid)
  mark <- dip & !is.na(tips$chance) & tips$chance >= min
  text <- ifelse(dip, paste0(trunc_line(tips$label, 34L), " (2x)", ifelse(mark, paste0(", hybrid? ", number_text(tips$chance)), "")), "")
  H <- l$hybrids
  title <- if (NROW(H)) paste0(H$species, " (2x), hybrid ", number_text(H$probability)) else character()
  sub <- paste(ifelse(N$allo >= 0.5, "allo", "auto"), number_text(pmax(N$allo, 1 - N$allo)))
  sub <- paste0(sub, ifelse(N$n > 1L, paste0(", ", N$n, " accessions"), ""))
  wide <- function(s, c) if (length(s)) max(graphics::strwidth(s, "inches", cex = c)) else 0
  # the largest text with which everything fits
  cex <- 1.05
  repeat {
    line <- graphics::strheight("X", "inches", cex = cex)
    head <- 2.2 * line; foot <- 3 * line
    row <- (size[2L] - head - foot) / diff(span)
    box <- vapply(seq_len(F), function(f) max(graphics::strwidth(N$text[N$floor == f], "inches", cex = cex, font = 2), graphics::strwidth(sub[N$floor == f], "inches", cex = 0.78 * cex)), 0) + 0.16
    names <- max(wide(text, cex) + if (NROW(H)) 0.46 else 0.1, if (NROW(H)) wide(title, cex) + 0.46)
    tree <- max(0.24 * size[1L], min(1.2, 0.35 * size[1L]))
    space <- (size[1L] - tree - names - sum(box) - 0.15) / F
    if (cex < 0.4 || (space >= 0.55 * cex && row >= 1.25 * line)) break
    cex <- cex - 0.05
  }
  space <- max(space, 0.15)
  graphics::plot.window(c(0, size[1L]), c(0, size[2L]), xaxs = "i", yaxs = "i")
  Y <- function(r) foot + (r - span[1L]) * row
  end <- tree + names                                      # right end of the names
  left <- end + space * seq_len(F) + cumsum(c(0, box[-F])) # left edge of the boxes of every ploidy
  # columns
  edge <- c(0, end + 0.35 * space, (left + box + 0.35 * space)[-F], size[1L])
  for (f in 0:F) {
    if (f %% 2L == 0L) graphics::rect(edge[f + 1L], foot - 0.6 * line, edge[f + 2L], size[2L], col = band, border = NA)
    graphics::text(if (f == 0L) 0.1 else left[f] + box[f] / 2, size[2L] - 1.1 * line, if (f == 0L) "2x" else paste0(l$ploidies[f], "x"), adj = c(if (f == 0L) 0 else 0.5, 0.5),
                   font = 2, cex = 1.15 * cex, col = soft)
  }
  # tree
  t <- l$tree
  at <- function(v) 0.12 + (tree - 0.12) * (1 - v / (max(t$level) + 0.4))
  most <- max(L$sets, 1)
  thick <- function(s) (1.2 + 5 * s / most) * cex
  for (i in seq_len(nrow(t$edge))) {
    a <- t$edge[i, 1L]; b <- t$edge[i, 2L]
    k <- if (b <= t$n && !is.na(tips$unit[b])) N$colour[tips$unit[b]] else if (b <= t$n && !is.na(tips$hybrid[b])) hybrid_colour else soft
    graphics::segments(at(t$level[a]), Y(t$y[a]), at(t$level[a]), Y(t$y[b]), col = soft, lwd = 1.5)
    graphics::segments(at(t$level[a]), Y(t$y[b]), at(t$level[b]), Y(t$y[b]), col = k, lwd = if (k == soft) 1.5 else 2.2)
  }
  root <- t$n + 1L
  graphics::segments(0.04, Y(t$y[root]), at(t$level[root]), col = soft, lwd = 1.5)
  k <- which(!is.na(t$support) & seq_along(t$support) > 1L)
  if (numbers) graphics::text(at(t$level[t$n + k]) - 0.03, Y(t$y[t$n + k]), sprintf("%.2f", t$support[k]), adj = c(1, -0.35), cex = 0.66 * cex, col = soft)
  # (the curves of the hybrids need some room in front of the names)
  if (NROW(H)) graphics::segments(tree, Y(tips$y[dip]), tree + 0.36, Y(tips$y[dip]), col = soft, lty = 3)
  graphics::text(tree + if (NROW(H)) 0.42 else 0.06, Y(tips$y), text, adj = c(0, 0.5), font = 3, cex = cex, col = ifelse(mark, hybrid_colour, ink))
  # hybrid diploids: their two lineages meet at the name
  s <- seq(0, 1, length.out = 50)
  smooth <- function(a, b) a + (b - a) * (3 * s^2 - 2 * s^3)
  for (i in seq_len(NROW(H))) {
    r <- H$rows[[i]]
    m <- mean(r)
    for (j in seq_along(r)) {
      graphics::lines(tree + 0.32 * s, Y(smooth(r[j], m)), col = hybrid_colour, lwd = (1 + 4 * H$share[[i]][j]) * cex, lend = 1)
      if (numbers) graphics::text(tree - 0.05, Y(r[j]), sprintf("%.0f%%", 100 * H$share[[i]][j]), adj = c(1, -0.4), cex = 0.66 * cex, col = hybrid_colour)
    }
    graphics::points(tree + 0.34, Y(m), pch = 21, bg = surface, col = hybrid_colour, cex = 1.1 * cex, lwd = 2)
    graphics::text(tree + 0.42, Y(m), title[i], adj = c(0, 0.5), font = 3, cex = cex, col = hybrid_colour)
  }
  # (the ends of the lines stay within the box)
  y <- Y(N$x)
  half <- min(0.5 * N$width[1L] * row, 1.5 * line)
  middle <- N$x[L$unit]
  L$x1 <- middle + (L$x1 - middle) * min(1, 0.65 * half / row / (0.3 * N$width[1L]))
  # lines: horizontal below the names, then to the box, through the columns in between
  points_of <- function(i) {
    f1 <- L$floor1[i]; f0 <- L$floor0[i]
    back <- f0 >= f1                                        # (such as a triploid from a tetraploid)
    px <- if (f0) left[f0] + (if (back) 0 else box[f0]) else tree
    py <- L$x0[i]
    if (!f0) { px <- c(px, end); py <- c(py, py) }
    v <- L$via[[i]]
    for (f in which(!is.na(v))) { px <- c(px, left[f], left[f] + box[f]); py <- c(py, v[f], v[f]) }
    list(x = c(px, if (back) left[f1] + box[f1] else left[f1]), y = c(py, L$x1[i]), back = back)
  }
  for (i in order(-L$sets)) {
    p <- points_of(i)
    m <- length(p$x)
    cx <- unlist(lapply(seq_len(m - 1L), function(k) p$x[k] + (p$x[k + 1L] - p$x[k]) * s))
    cy <- unlist(lapply(seq_len(m - 1L), function(k) smooth(p$y[k], p$y[k + 1L])))
    graphics::lines(cx, Y(cy), lwd = thick(L$sets[i]), lend = 1, col = grDevices::adjustcolor(L$colour[i], 0.75))
    if (is.na(L$tip[i])) {                                  # from a polyploid: an arrow
      a <- 0.075 * cex
      graphics::polygon(p$x[m] + (if (p$back) 1 else -1) * c(1.7, 1.7, 0) * a, Y(p$y[m]) + c(-a, a, 0), col = L$colour[i], border = NA)
    }
    if (!is.na(L$tip[i])) graphics::text(tree + 0.05, Y(L$x0[i]), paste0(format(L$sets[i]), "x"), adj = c(0, -0.6), cex = 0.68 * cex, col = soft)
  }
  # boxes
  graphics::rect(left[N$floor], y - half, left[N$floor] + box[N$floor], y + half, col = surface, border = N$colour, lwd = 2)
  mid <- left[N$floor] + box[N$floor] / 2
  graphics::text(mid, y + 0.36 * half, N$text, font = 2, cex = cex, col = ink)
  graphics::text(mid, y - 0.42 * half, sub, cex = 0.78 * cex, col = soft)
  # probabilities, near the box
  if (numbers && nrow(L)) {
    c2 <- 0.75 * cex
    label <- ifelse(is.na(L$chance), "", number_text(L$chance))
    places <- function(i) {
      p <- points_of(i)
      m <- length(p$x)
      w <- c(0.62, 0.5, 0.74, 0.4, 0.84)
      list(x = p$x[m - 1L] + (p$x[m] - p$x[m - 1L]) * w, y = Y(p$y[m - 1L] + (p$y[m] - p$y[m - 1L]) * (3 * w^2 - 2 * w^3)))
    }
    write_numbers(label, places, cbind(left[N$floor], y - half, left[N$floor] + box[N$floor], y + half),
                  graphics::strwidth(label, "inches", cex = c2) / 2 + 0.02, 0.42 * line, c2, ink, surface)
  }
  about <- c(if (numbers) "Numbers in the tree: how often a group was found; on the lines: probability of this parent.",
             "Line width: chromosome sets from this parent.", if (anyNA(L$tip)) "Arrow: the parent is a polyploid.")
  graphics::text(0.1, 0.9 * line, paste(about, collapse = "  "), adj = c(0, 0.5), cex = min(0.75 * cex, 0.75 * cex * (size[1L] - 0.2) / wide(paste(about, collapse = "  "), 0.75 * cex)), col = soft)
  if (!is.null(main)) graphics::title(main = main, adj = 0, col.main = ink)
  invisible(l)
}
