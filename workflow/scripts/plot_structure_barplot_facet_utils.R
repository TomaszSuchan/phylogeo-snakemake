#!/usr/bin/env Rscript
# Shared builder for multi-K ancestry barplot facet panels.
#
# ggplot2 4.x S7 objects do not survive saveRDS (scales/theme properties break on
# reload). Per-K barplot rules therefore capture pre-rendered grobs while the
# ggplot is still live; facet rules only stack those grobs.

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
  library(gtable)
})

.barplot_has_site_labels <- function(p) {
  any(vapply(
    p$layers,
    function(layer) {
      is.data.frame(layer$data) &&
        inherits(layer$geom, "GeomLabel") &&
        nrow(layer$data) > 0L
    },
    logical(1)
  ))
}

.barplot_is_site_tick_segment <- function(layer_data, flip_axis) {
  if (nrow(layer_data) == 0L) {
    return(FALSE)
  }
  if (flip_axis) {
    all(c("x", "xend") %in% names(layer_data)) &&
      is.finite(max(c(layer_data$x, layer_data$xend), na.rm = TRUE)) &&
      max(c(layer_data$x, layer_data$xend), na.rm = TRUE) <= 0
  } else {
    all(c("y", "yend") %in% names(layer_data)) &&
      is.finite(max(c(layer_data$y, layer_data$yend), na.rm = TRUE)) &&
      max(c(layer_data$y, layer_data$yend), na.rm = TRUE) <= 0
  }
}

# Temporarily rewrite layer data, evaluate expr, then restore (avoids serialize()).
.with_layer_data <- function(p, rewrite_fn, expr_fn) {
  backups <- lapply(p$layers, function(layer) {
    if (is.data.frame(layer$data)) layer$data else NULL
  })
  on.exit({
    for (i in seq_along(p$layers)) {
      if (!is.null(backups[[i]])) {
        p$layers[[i]]$data <- backups[[i]]
      }
    }
  })
  rewrite_fn(p)
  expr_fn(p)
}

.grab_plot <- function(p, width_in, height_in) {
  grid::grid.grabExpr(
    print(p),
    width = width_in,
    height = height_in,
    wrap = FALSE,
    wrap.grobs = FALSE
  )
}

.align_plot_grob <- function(grob, width_in, valign = c("center", "bottom"),
                             shift_down_in = 0) {
  valign <- match.arg(valign)
  just_y <- if (valign == "bottom") "bottom" else "center"
  y_pos <- if (valign == "bottom") unit(-shift_down_in, "in") else 0.5
  gTree(
    children = gList(grob),
    vp = viewport(
      x = unit(0, "in"),
      y = y_pos,
      width = unit(width_in, "in"),
      height = unit(1, "npc"),
      just = c("left", just_y),
      clip = "on"
    ),
    cl = "aligned_panel"
  )
}

# Capture facet-ready grobs from a live ggplot (call before saveRDS).
capture_barplot_facet_panel <- function(p,
                                        flip_axis = FALSE,
                                        panel_gap_pt = 8,
                                        panel_width,
                                        panel_height,
                                        bar_height_in,
                                        site_label_height_in,
                                        bottom_margin_pt) {
  flip_axis <- isTRUE(flip_axis)
  half_gap <- panel_gap_pt / 2
  show_site_labels <- .barplot_has_site_labels(p)
  label_bottom_pt <- as.numeric(bottom_margin_pt) + 12
  site_label_row_in <- label_bottom_pt / 72

  axis_label <- if (flip_axis) p$labels$x else p$labels$y
  if (is.null(axis_label) || !nzchar(axis_label)) {
    axis_label <- NULL
  }

  bars_theme <- if (flip_axis) {
    theme(
      axis.text.y = element_blank(),
      axis.title.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.ticks.length.y = unit(0, "pt"),
      axis.title.x = element_blank(),
      plot.margin = margin(half_gap, 5, half_gap, 5, unit = "pt")
    )
  } else {
    theme(
      axis.text.x = element_blank(),
      axis.title.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.ticks.length.x = unit(0, "pt"),
      axis.line.x = element_blank(),
      axis.title.y = element_blank(),
      plot.margin = margin(half_gap, 5, half_gap, 5, unit = "pt")
    )
  }

  bars_grob <- .with_layer_data(
    p,
    rewrite_fn = function(plot) {
      for (i in seq_along(plot$layers)) {
        d <- plot$layers[[i]]$data
        if (!is.data.frame(d)) next
        if (inherits(plot$layers[[i]]$geom, "GeomLabel")) {
          plot$layers[[i]]$data <- d[0, , drop = FALSE]
        } else if (inherits(plot$layers[[i]]$geom, "GeomSegment") &&
                   .barplot_is_site_tick_segment(d, flip_axis)) {
          plot$layers[[i]]$data <- d[0, , drop = FALSE]
        }
      }
    },
    expr_fn = function(plot) .grab_plot(plot + bars_theme, panel_width, bar_height_in)
  )

  labels_grob <- NULL
  if (show_site_labels) {
    built <- ggplot_build(p)
    if (flip_axis) {
      axis_min <- built$layout$panel_params[[1L]]$x.range[1L]
      label_lim <- c(axis_min - 0.18, -0.02)
      labels_theme <- theme(
        axis.text.x = element_text(size = 2.2, colour = "transparent"),
        axis.ticks.x = element_line(),
        axis.title.x = element_blank(),
        axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.ticks.length.y = unit(0, "pt"),
        axis.line.y = element_blank(),
        legend.position = "none",
        panel.grid = element_blank(),
        plot.margin = margin(22, 5, label_bottom_pt, 5, unit = "pt")
      )
      labels_coord <- coord_cartesian(xlim = label_lim, clip = "off")
    } else {
      axis_min <- built$layout$panel_params[[1L]]$y.range[1L]
      label_lim <- c(axis_min - 0.18, -0.02)
      labels_theme <- theme(
        axis.text.y = element_text(size = 5, colour = "transparent"),
        axis.ticks.y = element_line(),
        axis.title.y = element_blank(),
        axis.text.x = element_blank(),
        axis.title.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.ticks.length.x = unit(0, "pt"),
        axis.line.x = element_blank(),
        legend.position = "none",
        panel.grid = element_blank(),
        plot.margin = margin(22, 5, label_bottom_pt, 5, unit = "pt")
      )
      labels_coord <- coord_cartesian(ylim = label_lim, clip = "off")
    }

    labels_grob <- .with_layer_data(
      p,
      rewrite_fn = function(plot) {
        for (i in seq_along(plot$layers)) {
          d <- plot$layers[[i]]$data
          if (!is.data.frame(d)) next
          if (inherits(plot$layers[[i]]$geom, "GeomBar")) {
            plot$layers[[i]]$data <- d[0, , drop = FALSE]
          } else if (inherits(plot$layers[[i]]$geom, "GeomSegment") &&
                     !.barplot_is_site_tick_segment(d, flip_axis)) {
            plot$layers[[i]]$data <- d[0, , drop = FALSE]
          }
        }
      },
      expr_fn = function(plot) {
        .grab_plot(
          plot + labels_coord + labels_theme,
          panel_width,
          site_label_row_in
        )
      }
    )
  }

  list(
    bars_grob = bars_grob,
    labels_grob = labels_grob,
    axis_label = axis_label,
    flip_axis = flip_axis,
    panel_width = as.numeric(panel_width),
    panel_height = as.numeric(panel_height),
    panel_bar_height_in = as.numeric(bar_height_in),
    panel_site_label_height_in = as.numeric(site_label_height_in),
    panel_bottom_margin_pt = as.numeric(bottom_margin_pt),
    site_label_row_in = site_label_row_in
  )
}

read_barplot_facet_panel <- function(path) {
  obj <- readRDS(path)
  if (is.list(obj) && !is.null(obj$bars_grob)) {
    return(obj)
  }
  stop(
    "Barplot RDS is not a facet panel grob list: ", path, ". ",
    "Re-run the corresponding barplot_* rule (ggplot2 4.x cannot reload saved ggplot objects)."
  )
}

build_barplot_facet_gtable <- function(panels, barplot_ks,
                                       label_width_in,
                                       legend_pad_in = 0.4) {
  if (!is.finite(legend_pad_in) || legend_pad_in < 0) {
    legend_pad_in <- 0.4
  }
  ylab_width <- 0.35
  n_panels <- length(panels)
  if (n_panels == 0L) {
    stop("No barplot panels to assemble.")
  }

  panel_width <- panels[[1L]]$panel_width
  bar_height_in <- panels[[1L]]$panel_bar_height_in
  site_label_row_in <- panels[[1L]]$site_label_row_in
  if (is.null(site_label_row_in) || !is.finite(site_label_row_in)) {
    site_label_row_in <- panels[[1L]]$panel_bottom_margin_pt / 72 + 12 / 72
  }
  show_site_label_row <- !is.null(panels[[1L]]$labels_grob)
  axis_label <- panels[[1L]]$axis_label

  plot_width <- panel_width + legend_pad_in
  label_gap_in <- 1 / 72
  row_heights_in <- rep(bar_height_in, n_panels)
  if (show_site_label_row) {
    row_heights_in <- c(row_heights_in, label_gap_in, site_label_row_in)
  }
  label_row <- if (show_site_label_row) n_panels + 2L else NA_integer_

  gt <- gtable(
    heights = unit(row_heights_in, "in"),
    widths = unit(c(ylab_width, label_width_in, plot_width), "in")
  )

  if (!is.null(axis_label)) {
    gt <- gtable_add_grob(
      gt,
      textGrob(axis_label, rot = 90, gp = gpar(fontsize = 8)),
      t = 1,
      b = n_panels,
      l = 1,
      name = "axis_label"
    )
  }

  for (i in seq_len(n_panels)) {
    gt <- gtable_add_grob(
      gt,
      textGrob(paste0("K = ", barplot_ks[[i]]), rot = 90, gp = gpar(fontsize = 9)),
      t = i,
      l = 2,
      name = paste0("k_", i)
    )
    gt <- gtable_add_grob(
      gt,
      .align_plot_grob(panels[[i]]$bars_grob, panel_width, shift_down_in = 0),
      t = i,
      l = 3,
      name = paste0("bar_", i),
      clip = if (show_site_label_row && i == n_panels) "on" else "off"
    )
  }

  if (show_site_label_row) {
    gt <- gtable_add_grob(
      gt,
      .align_plot_grob(
        panels[[1L]]$labels_grob,
        panel_width,
        valign = "bottom",
        shift_down_in = 0.08
      ),
      t = label_row,
      l = 3,
      name = "site_labels",
      clip = "on"
    )
  }

  list(
    gt = gt,
    width = ylab_width + label_width_in + plot_width,
    height = sum(row_heights_in)
  )
}

# Rotate a gtable/grob 90 degrees clockwise. Returns the rotated grob plus the
# swapped page dimensions to pass to ggsave().
rotate_grob_cw <- function(grob, width_in, height_in) {
  rotated <- grid::grobTree(
    grob,
    vp = grid::viewport(
      width = grid::unit(width_in, "in"),
      height = grid::unit(height_in, "in"),
      angle = -90
    )
  )
  list(grob = rotated, width = height_in, height = width_in)
}
