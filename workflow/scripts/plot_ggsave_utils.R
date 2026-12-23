# Shared ggsave helper for PDF output.
#
# The default R pdf() device uses Type 1 fonts (Helvetica, etc.) that lack many
# Unicode glyphs (e.g. Slovak ľ/č, Greek Δ). Missing glyphs render as dots.
# cairo_pdf embeds system fonts with broader Unicode coverage when Cairo is available.

cairo_pdf_device <- function() {
  if (isTRUE(capabilities("cairo"))) grDevices::cairo_pdf else NULL
}

# Settings passed by the rule (plot_defaults or the analysis' own plot block).
plot_dpi <- function() {
  dpi <- snakemake@params[["dpi"]]
  if (is.null(dpi)) 300 else as.numeric(dpi)
}

axis_size_theme <- function() {
  ggplot2::theme(
    axis.title = ggplot2::element_text(size = as.numeric(snakemake@params[["axis_title_size"]])),
    axis.text = ggplot2::element_text(size = as.numeric(snakemake@params[["axis_text_size"]]))
  )
}

ggsave_pdf <- function(
  filename,
  plot = ggplot2::last_plot(),
  ...,
  device = cairo_pdf_device(),
  dpi = plot_dpi(),
  limitsize = FALSE
) {
  # Facet PDFs (many K panels) routinely exceed ggplot2's 50-inch default cap.
  ggplot2::ggsave(
    filename = filename,
    plot = plot,
    device = device,
    dpi = dpi,
    limitsize = limitsize,
    ...
  )
}
