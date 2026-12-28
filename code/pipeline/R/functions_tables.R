# Shared table and figure helpers. Source after R/00_setup.R.
VAR_LABELS <- c(
  ln_iri          = "ln IRI, 2015 secondary roads",
  iri_lw_2015s    = "IRI, 2015 secondary roads (length-weighted, m/km)",
  pov2015_c4aw    = "Poverty rate 2015 (baseline)",
  pov2018_c4aw    = "Poverty rate 2018",
  pov2012_c4aw    = "Poverty rate 2012",
  dpov_1518_c4aw  = "Change in poverty rate 2015–2018",
  ln_built_mean   = "ln built-up area, 2010",
  ln_pop2015      = "ln population, 2015",
  built_mean_2010 = "Built-up area, 2010 (m² per cell, raw scale)",
  pop2015         = "Population, 2015 (raw scale)",
  pov15           = "Poverty rate 2015 (official PSA, baseline)",
  bgy_area_km2    = "Barangay area (km²)",
  ln_area         = "ln barangay area")
var_label <- function(x) { out <- unname(VAR_LABELS[x]); ifelse(is.na(out), x, out) }

MODEL_LABELS <- c(OLS = "OLS", SAR = "SAR (spatial lag)", SEM = "SEM (spatial error)",
                  SDM = "SDM (spatial Durbin)", SAC = "SAC (lag + error)")
model_label <- function(x) { out <- unname(MODEL_LABELS[x]); ifelse(is.na(out), x, out) }

NOTE_W      <- "W = queen contiguity, row-standardised, isolates dropped."
NOTE_FE     <- "All models include region fixed effects (Reg_Name)."
NOTE_IMPACT <- sprintf("LeSage–Pace impact intervals use %s draws with seed %s.",
                       format(IMPACT_DRAWS, big.mark = ",", scientific = FALSE), SEED)

# Trim padding from counts before displaying them in tables.
fmt_n   <- function(n) ifelse(is.na(n), "", trimws(format(n, big.mark = ",", scientific = FALSE, trim = TRUE)))
fmt_est_se <- function(est, se, d = 3) ifelse(is.na(est), "—", ifelse(is.na(se), fmt_num(est, d), sprintf("%s (%s)", fmt_num(est, d), fmt_num(se, d))))
fmt_big    <- function(x, d = 1) ifelse(is.na(x), "", formatC(x, format = "f", digits = d, big.mark = ","))
fmt_pct    <- function(x, d = 1) ifelse(is.na(x), "", sprintf("%s%%", formatC(100 * x, format = "f", digits = d)))
dash_na    <- function(x) ifelse(is.na(x) | x == "", "—", x)
sig_flag   <- function(lo, hi) ifelse(is.na(lo) | is.na(hi), NA, lo > 0 | hi < 0)   # TRUE = interval excludes 0

# Write one CSV per panel and one HTML file per table. Panel names become headings.
write_table <- function(panels, stem, title, notes, out_dir = DIR_TAB, align = NULL) {
  if (is.data.frame(panels)) panels <- list(panels)
  has_knitr <- requireNamespace("knitr", quietly = TRUE)
  html <- character(0)
  for (i in seq_along(panels)) {
    df <- as.data.frame(panels[[i]], stringsAsFactors = FALSE)
    df[] <- lapply(df, function(col) { col <- as.character(col); col[is.na(col)] <- ""; col })
    suffix <- if (length(panels) == 1) "" else if (i == 1) "" else sprintf("_%s", LETTERS[i])
    utils::write.csv(df, file.path(out_dir, paste0(stem, suffix, ".csv")), row.names = FALSE, fileEncoding = "UTF-8")
    panel_name <- names(panels)[i]
    if (!is.null(panel_name) && nzchar(panel_name)) html <- c(html, sprintf('<p class="panel">%s</p>', panel_name))
    al <- if (is.null(align)) c("l", rep("r", ncol(df) - 1)) else align
    if (has_knitr) {
      html <- c(html, knitr::kable(df, format = "html", escape = FALSE, align = al, table.attr = 'class="journal"'))
    } else {
      th <- paste0("<th>", names(df), "</th>", collapse = "")
      tr <- apply(df, 1, function(r) paste0("<tr>", paste0("<td>", r, "</td>", collapse = ""), "</tr>"))
      html <- c(html, sprintf('<table class="journal"><thead><tr>%s</tr></thead><tbody>%s</tbody></table>', th, paste(tr, collapse = "\n")))
    }
  }
  css <- "
  body{font-family:'Times New Roman',Times,serif;font-size:10.5pt;margin:2em;max-width:1400px}
  p.title{font-weight:bold;margin:0 0 .6em 0} p.panel{font-style:italic;margin:1em 0 .3em 0}
  table.journal{border-collapse:collapse;border-top:1.5px solid #000;border-bottom:1.5px solid #000;width:auto}
  table.journal th{border-bottom:1px solid #000;padding:3px 8px;font-weight:normal;text-align:center;vertical-align:bottom}
  table.journal td{padding:2px 8px;border:none;white-space:nowrap}
  table.journal td:first-child{white-space:normal;max-width:34em}
  p.notes{font-size:9.5pt;margin-top:.6em;max-width:120em}"
  doc <- c("<!DOCTYPE html><html><head><meta charset='utf-8'>", sprintf("<title>%s</title>", stem),
           "<style>", css, "</style></head><body>", sprintf('<p class="title">%s</p>', title), html,
           sprintf('<p class="notes"><i>Notes.</i> %s</p>', paste(notes, collapse = " ")), "</body></html>")
  writeLines(doc, file.path(out_dir, paste0(stem, ".html")), useBytes = FALSE)
  invisible(file.path(out_dir, paste0(stem, ".html")))
}

theme_paper <- function(base_size = 9) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_line(colour = "grey90", linewidth = 0.3),
                   plot.background = ggplot2::element_rect(fill = "white", colour = NA),
                   panel.background = ggplot2::element_rect(fill = "white", colour = NA),
                   strip.text = ggplot2::element_text(face = "bold", hjust = 0, size = base_size),
                   strip.background = ggplot2::element_blank(),
                   legend.position = "bottom", legend.title = ggplot2::element_text(size = base_size - 1),
                   legend.text = ggplot2::element_text(size = base_size - 1),
                   plot.title = ggplot2::element_text(face = "bold", size = base_size + 1, hjust = 0),
                   plot.subtitle = ggplot2::element_text(size = base_size, colour = "grey30"),
                   plot.tag = ggplot2::element_text(face = "bold", size = base_size + 3),
                   axis.title = ggplot2::element_text(size = base_size),
                   axis.text = ggplot2::element_text(size = base_size - 1, colour = "grey20"))
}
theme_map <- function(base_size = 9) {
  theme_paper(base_size) +
    ggplot2::theme(panel.grid.major = ggplot2::element_blank(), axis.text = ggplot2::element_blank(),
                   axis.title = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                   legend.position = "right", legend.key.height = grid::unit(0.9, "lines"),
                   legend.key.width = grid::unit(0.5, "lines"))
}
COL_SAMPLE  <- "#1f3b73"   # analytical sample units
COL_ROAD    <- "#c0392b"   # 2015 secondary-road segments
COL_REGION  <- "grey55"    # region boundaries
COL_LAND    <- "grey92"    # land outside the sample (and near-white variant for LISA maps)
COL_LISA    <- c(`High-High` = "#d7191c", `Low-Low` = "#2c7bb6", `High-Low` = "#fdae61", `Low-High` = "#abd9e9",
                 `Not significant` = "grey72", `Outside sample` = "grey97")
COL_IMPACT  <- c(Direct = "#1f3b73", Indirect = "#c0392b", Total = "#7f8c8d")

# Anchor the scale bar and north arrow to the panel so they stay in place when coord_sf expands the bounds.
map_extras <- function(bb, bar_km = 200, base_size = 9) {
  north <- grid::grobTree(
    grid::segmentsGrob(x0 = grid::unit(0.94, "npc"), x1 = grid::unit(0.94, "npc"),
                       y0 = grid::unit(0.875, "npc"), y1 = grid::unit(0.93, "npc"),
                       gp = grid::gpar(lwd = 2, col = "grey15", fill = "grey15"),
                       arrow = grid::arrow(length = grid::unit(2.6, "mm"), type = "closed")),
    grid::textGrob("N", x = grid::unit(0.94, "npc"), y = grid::unit(0.955, "npc"),
                   gp = grid::gpar(fontface = "bold", fontsize = 9, col = "grey15")))
  list(
    ggspatial::annotation_scale(location = "bl", width_hint = 0.2,
                                pad_x = grid::unit(0.02, "npc"), pad_y = grid::unit(0.03, "npc"),
                                height = grid::unit(0.16, "cm"), text_cex = 0.75),
    ggplot2::annotation_custom(north))
}
map_extent <- function(bb) ggplot2::coord_sf(xlim = c(bb["xmin"], bb["xmax"]), ylim = c(bb["ymin"], bb["ymax"]), expand = FALSE, datum = NA)

# Export PNG, PDF, TIFF and JPEG versions of each plot.
save_fig <- function(p, stem, width, height, out_dir = DIR_FIG) {
  png_dev <- if (requireNamespace("ragg", quietly = TRUE)) ragg::agg_png else grDevices::png
  ggplot2::ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = width, height = height, units = "in", dpi = 300, device = png_dev, bg = "white")
  ggplot2::ggsave(file.path(out_dir, paste0(stem, ".pdf")), p, width = width, height = height, units = "in", device = grDevices::cairo_pdf, bg = "white")
  ggplot2::ggsave(file.path(out_dir, paste0(stem, ".tiff")), p, width = width, height = height, units = "in", dpi = 600, compression = "lzw", bg = "white")
  ggplot2::ggsave(file.path(out_dir, paste0(stem, ".jpg")), p, width = width, height = height, units = "in", dpi = 300, quality = 92, bg = "white")
  invisible(stem)
}

# Use lettered panel tags with either layout package.
panel_grid <- function(plots, ncol = length(plots), rel_widths = NULL, rel_heights = NULL) {
  tags <- LETTERS[seq_along(plots)]
  if (requireNamespace("cowplot", quietly = TRUE)) {
    cowplot::plot_grid(plotlist = plots, ncol = ncol, labels = tags, label_size = 12, align = "hv", axis = "tblr",
                       rel_widths = if (is.null(rel_widths)) 1 else rel_widths, rel_heights = if (is.null(rel_heights)) 1 else rel_heights)
  } else {
    plots <- Map(function(p, t) p + ggplot2::labs(tag = t), plots, tags)
    gridExtra::arrangeGrob(grobs = plots, ncol = ncol, widths = rel_widths, heights = rel_heights)
  }
}
