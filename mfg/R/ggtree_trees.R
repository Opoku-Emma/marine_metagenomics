# Circular taxonomy trees with ggtree from 06's itol/ export: an R alternative to mfg/trees/circular.py (same layers,
# colours and arcs; the arc choice is read from 06's export). Usage: figures/ggtree_trees.sh

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggtree)
  library(ggnewscale)
  library(dplyr)
  library(readr)
})

## === START: Parameters === ##
# Paths, sizes in inches and colours, as in mfg/trees.
ITOL_ROOT <- Sys.getenv("GGTREE_ITOL_ROOT", "results/06_review/itol")
OUT_ROOT <- Sys.getenv("GGTREE_OUT_ROOT", "results/06_review/ggtree")
TREES <- c(main_tree = "Taxonomic placement of the predicted proteins",
           fungal_tree = "Fungal calls in detail")
# Sizes in inches, as in mfg/trees, so both versions look alike.
ARC_SPAN_DEG <- 340          # the gap at the top holds the layer numbers
LEAF_ARC_IN <- 0.05          # arc length per leaf at the tips
MIN_TIP_RADIUS_IN <- 3.0
LAYER_GAP_IN <- 0.04
LAYER_WIDTH_IN <- c(lineage = 0.16, verdict = 0.13, assemblies = 0.12, proteins = 0.75, novelty = 0.5)
ARC_GAP_IN <- 0.12
ARC_WIDTH_IN <- 0.035
ARC_LABEL_PT <- 9.5
ARC_LABEL_CHARS <- 28
LOG_BARS_RATIO <- 100        # log-scale the protein profile when the tallest leaf is 100x the median
NOVELTY_MAX <- 0.7
LEGEND_IN <- 1.8

# Colours from mfg/common/plotting.py.
INK_PRIMARY <- "#0b0b0b"
INK_SECONDARY <- "#52514e"
SURFACE <- "#ffffff"
FUNGAL <- "#eb6834"
FUNGAL_WEAK_FILL <- "#f9cdb9"
FUNGAL_TINT <- "#f7c3ae"     # _tint(FUNGAL, 0.6): extensions of highlighted leaves
BRANCH <- "#8f8d86"
EXTENSION <- "#e4e2dc"
ARC_COLOR <- "#8f8d86"
TRACK <- "#f1f0ec"
PROFILE <- "#9b8a86"
NOVELTY <- "#8a90ab"
PREVALENCE_EDGES <- c(1, 2, 5, 20, 100, 500)
PREVALENCE_RAMP <- c("#e6e2f8", "#c6bef0", "#a295e2", "#7b6bcf", "#5646b3", "#35298a")
PT <- 1 / 72.27              # inches per point
MM_PER_PT <- 25.4 / 72.27    # ggplot sizes text in mm and lines in mm
## === END: Parameters === ##

## === START: Helpers === ##
prevalence_labels <- function() {
  e <- PREVALENCE_EDGES
  c(ifelse(diff(e) == 1, as.character(head(e, -1)), paste0(head(e, -1), "–", e[-1] - 1)),
    paste0("≥", tail(e, 1)))
}

prevalence_class <- function(n) {
  cls <- findInterval(n, PREVALENCE_EDGES)
  factor(ifelse(n > 0, prevalence_labels()[pmax(cls, 1)], NA), levels = prevalence_labels())
}

trim <- function(text, n = ARC_LABEL_CHARS) {
  ifelse(nchar(text) > n, paste0(substr(text, 1, n - 1), "…"), text)
}

# A node is highlighted when any leaf below it is (fungal in the main tree, supported in the close-up).
node_highlight <- function(tree, tip_highlight) {
  n_tips <- length(tree$tip.label)
  children <- split(tree$edge[, 2], tree$edge[, 1])
  hl <- logical(n_tips + tree$Nnode)
  hl[seq_len(n_tips)] <- tip_highlight
  visit <- function(node) {
    if (node <= n_tips) return(hl[node])
    hl[node] <<- any(vapply(children[[as.character(node)]], visit, logical(1)))
    hl[node]
  }
  visit(n_tips + 1)
  hl
}

# Pushes each clade name outward along its angle until it clears placed names (as _place_labels in mfg/trees/circular.py).
place_labels <- function(theta, text, r_start, font_pt) {
  # Bold glyphs run ~0.62 em wide; the padding keeps neighbours from touching.
  w <- nchar(text) * font_pt * 0.62 * PT + 0.06
  h <- font_pt * 1.3 * PT
  placed <- matrix(numeric(0), ncol = 4)
  out <- data.frame(r = numeric(length(theta)), hjust = 0.5, vjust = 0.5, x0 = 0, y0 = 0, x1 = 0, y1 = 0)
  for (i in order(-attr(theta, "width"))) {
    sn <- sin(theta[i]); cs <- cos(theta[i])
    hj <- if (sn > 0.2) 0 else if (sn < -0.2) 1 else 0.5
    vj <- if (abs(sn) <= 0.2) (if (cs > 0) 0 else 1) else 0.5
    for (r in seq(r_start, r_start + 6, by = 0.04)) {
      x <- r * sn; y <- r * cs
      box <- c(x - hj * w[i], y - vj * h, x + (1 - hj) * w[i], y + (1 - vj) * h)
      clear <- nrow(placed) == 0 || all(box[3] < placed[, 1] | box[1] > placed[, 3] |
                                          box[4] < placed[, 2] | box[2] > placed[, 4])
      if (clear) break
    }
    placed <- rbind(placed, box)
    out[i, ] <- c(list(r, hj, vj), as.list(box))
  }
  out   # x0..y1: each name's box in inches from the centre, for the page margins
}
## === END: Helpers === ##

## === START: Draw one tree === ##
# Builds the circular figure for one exported tree and saves it as SVG and PDF.
draw_tree <- function(name, title) {
  dir <- file.path(ITOL_ROOT, name)
  leaves <- read_tsv(file.path(dir, "leaf_data.tsv"), show_col_types = FALSE,
                     col_types = cols(id = "c", label = "c", highlight = "l", .default = col_guess()))
  arcs <- read_tsv(file.path(dir, "clade_arcs.tsv"), show_col_types = FALSE, col_types = cols(highlight = "l"))
  legend <- read_tsv(file.path(dir, "lineage_legend.tsv"), show_col_types = FALSE)
  tree <- treeio::read.newick(file.path(dir, "tree.nwk"), node.label = "label")
  closeup <- name == "fungal_tree"

  n <- nrow(leaves)
  span <- ARC_SPAN_DEG / 360 * 2 * pi
  r_tip_in <- max(MIN_TIP_RADIUS_IN, n * LEAF_ARC_IN / span)

  hl <- node_highlight(tree, leaves$highlight[match(tree$tip.label, leaves$id)])
  # ladderize = FALSE keeps 06's leaf order, so clades sit where they do in the Python figure.
  p <- ggtree(tree, aes(colour = hl, linewidth = hl, linetype = dashed), layout = "rectangular", ladderize = FALSE)
  p$data <- p$data %>%
    mutate(hl = hl[node],
           dashed = isTip & leaves$kind[match(label, leaves$id)] %in% c("unresolved", "folded"))
  depth <- max(p$data$x)
  u <- depth / r_tip_in       # data units per inch
  tips <- p$data %>% filter(isTip) %>% select(id = label, y, x) %>% inner_join(leaves, by = "id") %>% arrange(y)

  # y runs 1..n clockwise from just past the gap; the gap is split around 12 o'clock.
  gap_y <- n * (360 - ARC_SPAN_DEG) / ARC_SPAN_DEG
  y_lo <- 0.5 - gap_y / 2
  y_hi <- n + 0.5 + gap_y / 2
  theta_of <- function(y) (y - y_lo) / (y_hi - y_lo) * 2 * pi

  # Layers, inside out, numbered in drawing order; optional ones only when there is data.
  has_verdicts <- any(tips$supported + tips$weak > 0)
  has_rings <- "assemblies" %in% names(tips)
  has_identity <- any(!is.na(tips$median_identity))
  kinds <- c("lineage", if (has_verdicts) "verdict", if (has_rings) "assemblies", "proteins",
             if (has_identity) "novelty")
  layers <- data.frame(kind = kinds, number = seq_along(kinds), r_in = NA_real_, width = NA_real_)
  r <- r_tip_in + 2 * LAYER_GAP_IN
  for (i in seq_along(kinds)) {
    w <- LAYER_WIDTH_IN[[kinds[i]]]
    layers$r_in[i] <- r
    layers$width[i] <- w
    r <- r + w + LAYER_GAP_IN
  }
  lay <- function(kind) as.list(layers[layers$kind == kind, ])
  r_arc <- r + ARC_GAP_IN

  cell <- function(y, r_in, width) data.frame(xmin = r_in * u, xmax = (r_in + width) * u, ymin = y - 0.5, ymax = y + 0.5)
  track <- function(r_in, width) data.frame(xmin = r_in * u, xmax = (r_in + width) * u, ymin = 0.5, ymax = n + 0.5)

  # Grey branches; highlighted lineages fungal and thicker, dashed into unresolved calls; faint lines carry shallow leaves out.
  g <- p +
    scale_colour_manual(values = c(`TRUE` = FUNGAL, `FALSE` = BRANCH), guide = "none") +
    scale_linewidth_manual(values = c(`TRUE` = 1.1, `FALSE` = 0.6) * MM_PER_PT, guide = "none") +
    scale_linetype_manual(values = c(`TRUE` = "22", `FALSE` = "solid"), guide = "none") +
    new_scale_colour() +
    geom_segment(data = tips, aes(x = x, xend = lay("lineage")$r_in * u, y = y, yend = y, colour = highlight),
                 linewidth = 0.5 * MM_PER_PT, linetype = "solid", inherit.aes = FALSE) +
    scale_colour_manual(values = c(`TRUE` = FUNGAL_TINT, `FALSE` = EXTENSION), guide = "none")

  # 1: lineage, one block per run of leaves sharing a lineage and an arc.
  arc_y <- arcs %>%
    mutate(y_first = tips$y[match(first_id, tips$id)], y_last = tips$y[match(last_id, tips$id)],
           lo = pmin(y_first, y_last), hi = pmax(y_first, y_last))
  arc_index <- vapply(tips$y, function(y) { i <- which(arc_y$lo <= y & y <= arc_y$hi); if (length(i)) i[1] else NA_integer_ },
                      integer(1))
  key <- paste(tips$lineage_legend, arc_index)
  run <- cumsum(c(TRUE, key[-1] != key[-n]))
  L <- lay("lineage")
  blocks <- tips %>% mutate(run = run) %>% group_by(run) %>%
    summarise(lineage_legend = first(lineage_legend), ymin = min(y) - 0.5, ymax = max(y) + 0.5, .groups = "drop") %>%
    mutate(xmin = L$r_in * u, xmax = (L$r_in + L$width) * u)
  g <- g +
    geom_rect(data = blocks, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = lineage_legend),
              colour = SURFACE, linewidth = 0.8 * MM_PER_PT, inherit.aes = FALSE) +
    scale_fill_manual(name = if (closeup) "① Fungal phyla" else "① Main groups",
                      values = setNames(legend$color, legend$name), breaks = legend$name,
                      guide = guide_legend(ncol = 2, order = 1))

  # 2: 06 review, each fungal leaf's cell split by its supported share.
  if (has_verdicts) {
    V <- lay("verdict")
    reviewed <- tips %>% filter(supported + weak > 0) %>% mutate(share = supported / (supported + weak))
    parts <- bind_rows(
      reviewed %>% filter(share > 0) %>%
        transmute(verdict = "supported", xmin = V$r_in * u, xmax = (V$r_in + V$width * share) * u, y),
      reviewed %>% filter(share < 1) %>%
        transmute(verdict = "weak", xmin = (V$r_in + V$width * share) * u, xmax = (V$r_in + V$width) * u, y))
    g <- g + new_scale_fill() +
      geom_rect(data = track(V$r_in, V$width), aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                fill = TRACK, inherit.aes = FALSE) +
      geom_rect(data = parts, aes(xmin = xmin, xmax = xmax, ymin = y - 0.5, ymax = y + 0.5, fill = verdict),
                inherit.aes = FALSE) +
      scale_fill_manual(name = sprintf("%s Review of fungal calls (cell split by share)",
                                       intToUtf8(0x245F + V$number)),
                        values = c(supported = FUNGAL, weak = FUNGAL_WEAK_FILL),
                        guide = guide_legend(order = 2))
  }

  # Assemblies with the leaf.
  if (has_rings) {
    A <- lay("assemblies")
    ring_cells <- tips %>%
      transmute(y, class = prevalence_class(assemblies), xmin = A$r_in * u, xmax = (A$r_in + A$width) * u) %>%
      filter(!is.na(class))
    # A zero-width cell per unused class keeps its legend swatch (show.legend would leak into earlier legends).
    unused <- setdiff(prevalence_labels(), as.character(ring_cells$class))
    if (length(unused)) {
      ring_cells <- bind_rows(ring_cells, data.frame(y = 1, class = factor(unused, levels = prevalence_labels()),
                                                     xmin = A$r_in * u, xmax = A$r_in * u))
    }
    g <- g + new_scale_fill() +
      geom_rect(data = track(A$r_in, A$width), aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
                fill = TRACK, inherit.aes = FALSE) +
      geom_rect(data = ring_cells, aes(xmin = xmin, xmax = xmax, ymin = y - 0.5, ymax = y + 0.5, fill = class),
                inherit.aes = FALSE) +
      scale_fill_manual(name = sprintf("%s Assemblies with the leaf", intToUtf8(0x245F + A$number)),
                        values = setNames(PREVALENCE_RAMP, prevalence_labels()), drop = FALSE,
                        guide = guide_legend(nrow = 1, order = 3, title.position = "top"))
  }

  # Profiles, like the reference's outer layers.
  top_n <- max(tips$proteins)
  is_log <- top_n >= LOG_BARS_RATIO * max(1, sort(tips$proteins)[n %/% 2 + 1])
  bar <- if (is_log) log10(tips$proteins + 1) / log10(top_n + 1) else tips$proteins / top_n
  P <- lay("proteins")
  g <- g + geom_rect(data = cell(tips$y, P$r_in, 0) %>% mutate(xmax = (P$r_in + P$width * bar) * u),
                     aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = PROFILE, inherit.aes = FALSE)
  captions <- c(sprintf("%s Proteins per leaf%s; tallest = %s", intToUtf8(0x245F + P$number),
                        if (is_log) " (log scale)" else "", format(top_n, big.mark = ",")))
  if (has_identity) {
    N <- lay("novelty")
    novelty <- ifelse(is.na(tips$median_identity), 0, pmin(1 - tips$median_identity, NOVELTY_MAX) / NOVELTY_MAX)
    g <- g + geom_rect(data = cell(tips$y, N$r_in, 0) %>% mutate(xmax = (N$r_in + N$width * novelty) * u),
                       aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = NOVELTY, inherit.aes = FALSE)
    captions <- c(captions, sprintf("%s Novelty: 100%% minus identity to the best UniProtKB hit, median per leaf (0 to %d%%)",
                                    intToUtf8(0x245F + N$number), round(100 * NOVELTY_MAX)))
  }

  # Layer numbers in the gap at the top, just left of 12 o'clock.
  g <- g +
    geom_point(data = layers, aes(x = (r_in + width / 2) * u, y = y_hi - gap_y * 0.22), shape = 21, size = 3.2,
               fill = SURFACE, colour = INK_PRIMARY, stroke = 0.3, inherit.aes = FALSE) +
    geom_text(data = layers, aes(x = (r_in + width / 2) * u, y = y_hi - gap_y * 0.22, label = number),
              size = 6.5 * MM_PER_PT, fontface = "bold", colour = INK_PRIMARY, inherit.aes = FALSE)

  # Clade arcs and their names; fungal clades of the main tree in the fungal colour.
  arc_y <- arc_y %>% mutate(mid = (lo + hi) / 2, label = trim(name), colour = ifelse(highlight, FUNGAL, ARC_COLOR),
                            text_colour = ifelse(highlight, FUNGAL, INK_SECONDARY))
  theta <- theta_of(arc_y$mid)
  attr(theta, "width") <- arc_y$hi - arc_y$lo
  where <- place_labels(theta, arc_y$label, r_arc + 0.1, ARC_LABEL_PT)
  arc_y <- bind_cols(arc_y, where)
  g <- g +
    geom_rect(data = arc_y, aes(xmin = r_arc * u, xmax = (r_arc + ARC_WIDTH_IN) * u, ymin = lo - 0.3, ymax = hi + 0.3),
              fill = arc_y$colour, inherit.aes = FALSE) +
    geom_segment(data = filter(arc_y, r > r_arc + 0.11),
                 aes(x = (r_arc + ARC_WIDTH_IN) * u, xend = r * u, y = mid, yend = mid),
                 colour = filter(arc_y, r > r_arc + 0.11)$colour, linewidth = 0.6 * MM_PER_PT, inherit.aes = FALSE) +
    geom_text(data = arc_y, aes(x = r * u, y = mid, label = label, hjust = hjust, vjust = vjust),
              colour = arc_y$text_colour, size = ARC_LABEL_PT * MM_PER_PT, fontface = "bold", inherit.aes = FALSE)

  # The panel holds only the circle; names spill into page margins sized per side.
  reach_in <- r_arc + ARC_WIDTH_IN + 0.05
  side_in <- 2 * reach_in / 0.8
  pad <- function(extent) max(0, extent - side_in / 2) + 0.15
  margins <- c(top = pad(max(where$y1)), right = pad(max(where$x1)),
               bottom = pad(-min(where$y0)), left = pad(-min(where$x0)))
  # Header and legend grow with the figure, as in mfg/trees (scale = size / 12).
  k <- max(1, side_in / 12)
  title_in <- 0.75 * k
  highlight_note <- if (closeup) "Orange branches lead to supported fungal calls" else "Orange branches: fungi"
  g <- g +
    scale_x_continuous(limits = c(0, reach_in * u), expand = c(0, 0), oob = scales::oob_keep) +
    scale_y_continuous(limits = c(y_lo, y_hi), expand = c(0, 0)) +
    coord_polar(theta = "y", start = 0, direction = 1, clip = "off") +
    labs(title = title,
         subtitle = sprintf("%s leaves, %s proteins. %s; dashed = no finer call.",
                            format(n, big.mark = ","), format(sum(tips$proteins), big.mark = ","), highlight_note),
         caption = paste(captions, collapse = "\n")) +
    theme_void(base_size = 9 * k) +
    theme(plot.background = element_rect(fill = SURFACE, colour = NA),
          plot.title = element_text(face = "bold", size = 13 * k, colour = INK_PRIMARY, margin = margin(b = 4 * k)),
          # Room for names above and below the circle sits under the subtitle and before the legend.
          plot.subtitle = element_text(colour = INK_SECONDARY, margin = margin(b = margins[["top"]], unit = "in")),
          legend.box.spacing = unit(margins[["bottom"]], "in"),
          plot.caption = element_text(hjust = 0, colour = INK_SECONDARY, size = 8 * k, lineheight = 1.3),
          plot.caption.position = "plot", plot.title.position = "plot",
          legend.position = "bottom", legend.box = "vertical", legend.justification = "left",
          legend.title = element_text(size = 8 * k, face = "bold", colour = INK_PRIMARY),
          legend.text = element_text(size = 8 * k, colour = INK_SECONDARY),
          legend.key.size = unit(0.14 * k, "in"),
          plot.margin = margin(0.2, margins[["right"]], 0.2, margins[["left"]], unit = "in"))

  width_in <- side_in + margins[["left"]] + margins[["right"]]
  height_in <- side_in + margins[["top"]] + margins[["bottom"]] + title_in + LEGEND_IN * k + 0.4
  dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)
  out_base <- file.path(OUT_ROOT, paste0(sub("_tree$", "", name), "_tree_circular"))
  ggsave(paste0(out_base, ".svg"), g, width = width_in, height = height_in, units = "in",
         device = svglite::svglite, limitsize = FALSE)
  ggsave(paste0(out_base, ".pdf"), g, width = width_in, height = height_in, units = "in",
         device = cairo_pdf, limitsize = FALSE)
  cat(sprintf("[%s] %d leaves, %d arcs, %d layers -> %s.svg/.pdf (%.1f x %.1f in)\n",
              name, n, nrow(arc_y), nrow(layers), out_base, width_in, height_in))
}
## === END: Draw one tree === ##

## === START: Main === ##
for (name in names(TREES)) {
  if (!file.exists(file.path(ITOL_ROOT, name, "leaf_data.tsv"))) {
    cat(sprintf("[%s] No leaf_data.tsv; rerun 06 first (older runs did not export it).\n", name))
    next
  }
  draw_tree(name, TREES[[name]])
}
## === END: Main === ##
