# Build Figures 2–6 and A1–A3 with sf, ragg and Arial.
# Place the stage 11 CSVs and Natural Earth 1:10m Philippines outline and region files in inputs/.
# Voronoi cells approximate barangay locations. Figure 3 omits road lines.

preview <- identical(commandArgs(trailingOnly = TRUE), "--preview")
suppressPackageStartupMessages({
  library(sf)
  library(grid)
  if (!preview) library(ragg)
})
suppressMessages(sf_use_s2(FALSE))  # all geometry work is planar, in UTM 51N or in lon/lat windows

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[startsWith(args, "--file=")])
WORK <- if (length(script)) dirname(normalizePath(script)) else getwd()
INP <- file.path(WORK, "inputs")
OUT <- file.path(WORK, if (preview) "previews" else "figures")
CRS <- 32651
FONT <- if (preview) "sans" else "Arial"
QCOL <- c("#0571b0", "#92c5de", "#f7f7f7", "#f4a582", "#ca0020")
NO_EST <- "#d9d9d9"
LAND <- "#ebebeb"
EDGE <- "#8c8c8c"
INK <- "#262626"
DIVERGE <- rgb(colorRamp(c("#2c7bb6", "#ffffff", "#d7191c"))(seq(0, 1, length.out = 256)), maxColorValue = 255)
REGION_EDGE <- "#595959"
REGION_LIGHT <- "#a6a6a6"
IRI_COL <- c("#1a9641", "#a6d96a", "#fdae61", "#d7191c")
IRI_LAB <- c("good (1–3)", "fair (>3–5)", "poor (>5–7)", "bad (>7)")
COVER_COL <- "#9ecae1"
A3_BASE <- "#e0e0e0"
LISA_COL <- c(HH = "#d7191c", LL = "#2c7bb6", HL = "#fdae61", LH = "#abd9e9")
LISA_LAB <- c(HH = "high-high", LL = "low-low", HL = "high-low", LH = "low-high")
LISA_NS <- "#d3d3d3"
LISA_OUT <- "#f2f2f2"
LISA_SOURCE <- paste("Thiessen cells represent barangay locations. Small dots mark points outside the coastline.",
                     "Coastline: Natural Earth.",
                     "Poverty: ADB gridded estimates. CRS: WGS 84 (EPSG:4326).")
MUN_EDGE <- "#333333"
DEG <- "°"
# Arial metrics in units of font size.
ASCENT <- 0.72       # top of capitals above the baseline
DESCENT <- 0.21      # bottom of descenders below the baseline
LINE_PITCH <- 0.903  # baseline-to-baseline distance at single spacing

EXPECTED <- list(
  barangays = 42033, estimates = 39200, survey_covered = 3458, estimation_sample = 3279,
  quintile_cuts = c(-86.69, -13.57, -6.39, -1.43, 4.71, 73.22),  # Figure 4 classes, percentage points
  fig6_limit = 32.37,                                            # Figure 6A colour limit, percentage points
  municipalities = 1647, fig5_municipalities = c(A = 19, B = 60),
  fig5_cell = c(col = 144, row = 208), fig5_cell_points = 40, fig5_cell_barangays = 39,
  lisa_change = c(HH = 47, LL = 57, HL = 1, LH = 2), lisa_level = c(HH = 110, LL = 4, HL = 0, LH = 0))

check <- function(name, got, tol = 0) {
  want <- EXPECTED[[name]]
  if (length(got) != length(want) || any(abs(got - want) > tol)) {
    stop(sprintf("%s: expected %s, got %s (see EXPECTED at the top of the script)", name,
                 paste(want, collapse = "/"), paste(round(got, 2), collapse = "/")), call. = FALSE)
  }
}

pt <- function(x) x * 96 / 72  # line widths are given in points; R's lwd unit is 1/96 inch

load_points <- function() {
  d <- read.csv(file.path(INP, "figure_input_data.csv"), colClasses = c(Bgy_Code = "character"))
  d$pp <- d$dpov_1518_c4aw * 100
  d$covered <- !is.na(d$iri_lw_2015s) & d$iri_lw_2015s > 0
  keep <- d$in_estimation_sample
  stopifnot(!anyDuplicated(d$Bgy_Code), !anyNA(d$Bgy_Code), !anyNA(keep),
            all(d$covered[keep]), all(is.finite(d$pp[keep])),
            all(complete.cases(d[keep, c("lisa_change", "lisa_level", "fitted_sdm", "residual_sdm")])),
            max(abs(d$dpov_1518_c4aw[keep] - d$fitted_sdm[keep] - d$residual_sdm[keep])) < 1e-6)
  check("barangays", nrow(d))
  check("estimates", sum(!is.na(d$pp)))
  check("survey_covered", sum(d$covered))
  check("estimation_sample", sum(d$in_estimation_sample))
  cuts <- unname(quantile(d$pp, seq(0, 1, 0.2), na.rm = TRUE))
  check("quintile_cuts", cuts, tol = 0.01)
  d$cls <- cut(d$pp, cuts, labels = FALSE, include.lowest = TRUE)
  d$bgy <- seq_len(nrow(d))
  list(pts = st_as_sf(d, coords = c("x_utm51n", "y_utm51n"), crs = CRS, remove = FALSE), cuts = cuts)
}

thiessen <- function(pts, land_geom) {
  # Clip each representative point’s Voronoi cell to the coastline.
  env <- st_bbox(land_geom)
  env[1:2] <- env[1:2] - 50000
  env[3:4] <- env[3:4] + 50000
  vor <- st_collection_extract(st_voronoi(st_combine(st_geometry(pts)), st_as_sfc(env)[[1]]), "POLYGON")
  own <- st_contains(vor, pts)
  stopifnot(all(lengths(own) == 1))  # no two barangays share a representative point
  cells <- st_sf(st_drop_geometry(pts)[unlist(own), ], geometry = vor)
  st_agr(cells) <- "constant"
  # Skip clipping for cells entirely inside an island.
  inside <- seq_len(nrow(cells)) %in% unlist(st_contains(st_cast(land_geom, "POLYGON"), cells))
  clipped <- st_intersection(cells[!inside, ], land_geom)
  clipped <- suppressWarnings(st_collection_extract(clipped, "POLYGON"))
  cells <- rbind(cells[inside, ], clipped[!st_is_empty(clipped), ])
  cells <- cells[order(cells$bgy), ]
  # Use markers for cells outside the generalized coastline so small islands remain visible.
  list(cells = cells, offshore = pts[!pts$bgy %in% cells$bgy, ])
}

fit_limits <- function(b, w, h, aspect = 1, left_share = 0.5) {
  # Expand the shorter dimension to preserve the panel aspect ratio.
  need <- (b[4] - b[2]) * aspect * w / h
  if (need >= b[3] - b[1]) {
    extra <- need - (b[3] - b[1])
    return(list(x = c(b[1] - extra * left_share, b[3] + extra * (1 - left_share)), y = c(b[2], b[4])))
  }
  extra <- (b[3] - b[1]) / (aspect * w / h) - (b[4] - b[2])
  list(x = c(b[1], b[3]), y = c(b[2] - extra / 2, b[4] + extra / 2))
}

panel_vp <- function(rect, lim, clip = "on") {
  viewport(rect[1], rect[2], rect[3], rect[4], just = c("left", "bottom"), xscale = lim$x, yscale = lim$y,
           clip = clip)
}

gtext <- function(text, x, y, va = "baseline", ha = "left", size = 8, face = "plain", col = "black",
                  spacing = 1.2) {
  # Align multiline text using the first line’s cap height or the last line’s descenders.
  if (!is.unit(x)) x <- unit(x, "npc")
  if (!is.unit(y)) y <- unit(y, "npc")
  lines <- strsplit(text, "\n", fixed = TRUE)[[1]]
  n <- length(lines)
  pitch <- spacing * LINE_PITCH * size
  first <- switch(va, top = -ASCENT * size, baseline = 0, bottom = DESCENT * size + (n - 1) * pitch,
                  center = (n - 1) * pitch / 2 - (ASCENT - DESCENT) / 2 * size)
  hj <- c(left = 0, center = 0.5, right = 1)[[ha]]
  for (i in seq_len(n)) {
    grid.text(lines[i], x, y + unit(first - (i - 1) * pitch, "pt"), hjust = hj, vjust = 0,
              gp = gpar(fontfamily = FONT, fontsize = size, fontface = face, col = col))
  }
}

width_pt <- function(s, size = 8) {
  convertWidth(grobWidth(textGrob(s, gp = gpar(fontfamily = FONT, fontsize = size))), "pt", valueOnly = TRUE)
}

polys <- function(g, fill, col = fill, lwd = 0.12) {
  # Even-odd filling preserves polygon holes.
  g <- st_cast(st_geometry(g), "MULTIPOLYGON")
  m <- st_coordinates(g)
  ring <- cumsum(c(TRUE, diff(m[, "L1"]) != 0 | diff(m[, "L2"]) != 0 | diff(m[, "L3"]) != 0))
  grid.path(m[, "X"], m[, "Y"], id = ring, pathId = m[, "L3"], rule = "evenodd", default.units = "native",
            gp = gpar(fill = fill, col = col, lwd = pt(lwd)))
}

outline <- function(g, col, lwd) polys(g, fill = NA, col = col, lwd = lwd)

dots <- function(xy, fill, s, col = NA, lwd = 0) {
  # Marker area is in square points.
  if (!nrow(xy)) return(invisible())
  grid.circle(xy[, 1], xy[, 2], r = unit(sqrt(s) / 2, "pt"), default.units = "native",
              gp = gpar(fill = fill, col = col, lwd = pt(lwd)))
}

offshore_dots <- function(off, colours, keep) {
  # Outline offshore markers with observed values and fade those with missing values.
  xy <- st_coordinates(off)
  keep <- as.logical(keep)
  dots(xy[!keep, , drop = FALSE], "#c8c8c8", 1.2)
  dots(xy[keep, , drop = FALSE], colours[keep], 2.5, EDGE, 0.15)
}

north_arrow <- function(x = 0.92, y = 0.88, h = 0.055) {
  grid.lines(unit(c(x, x), "npc"), unit(c(y, y + h), "npc") + unit(c(2, -2), "pt"),
             arrow = arrow(angle = 27, length = unit(4.9, "pt"), type = "closed"),
             gp = gpar(col = INK, fill = INK, lwd = pt(1.3)))
  gtext("N", x, unit(y + h + 0.006, "npc"), va = "bottom", ha = "center", size = 9, face = "bold", col = INK)
}

scale_bar <- function(lim, km, m_per_unit = 1, x = 0.04, y = 0.03, h = 0.009) {
  sx <- lim$x[1] + x * diff(lim$x)
  sy <- lim$y[1] + y * diff(lim$y)
  hh <- h * diff(lim$y)
  step <- km * 1000 / m_per_unit / 2
  grid.rect(c(sx, sx + step), sy, step, hh, default.units = "native", just = c("left", "bottom"),
            gp = gpar(fill = c(INK, "white"), col = INK, lwd = pt(0.6)))
  gtext(paste(km, "km"), unit(sx + 2 * step + 0.015 * diff(lim$x), "native"), unit(sy + hh / 2, "native"),
        va = "center", col = INK)
}

legend_box <- function(items, x, y, loc = "center left", title = NULL, fs = 8, handlelength = 2,
                       handleheight = 0.7, labelspacing = 0.5, borderpad = 0.4, borderaxespad = 0.5,
                       frame = FALSE, ncol = 1, columnspacing = 2) {
  # Legend dimensions use points or multiples of the font size. loc sets the corner nearest the anchor.
  n <- length(items$label)
  it <- lapply(items, rep_len, n)
  nrow <- ceiling(n / ncol)
  col_of <- (seq_len(n) - 1) %/% nrow
  row_of <- (seq_len(n) - 1) %% nrow
  descent <- 0.35 * fs * (handleheight - 0.7)  # taller swatches sink slightly below the baseline
  hd <- fs * handleheight - descent
  row_desc <- max(descent, DESCENT * fs)
  row_h <- max(hd - descent, ASCENT * fs) + row_desc
  gap <- labelspacing * fs
  hw <- handlelength * fs
  tpad <- 0.8 * fs  # space between swatch and label
  tw <- vapply(it$label, width_pt, 0, size = fs)
  colw <- vapply(seq_len(ncol) - 1, function(k) hw + tpad + max(tw[col_of == k]), 0)
  body_w <- sum(colw) + (ncol - 1) * columnspacing * fs
  body_h <- nrow * row_h + (nrow - 1) * gap
  tl <- if (is.null(title)) character() else strsplit(title, "\n", fixed = TRUE)[[1]]
  title_h <- if (length(tl)) (ASCENT + DESCENT) * fs + (length(tl) - 1) * 1.2 * LINE_PITCH * fs + gap else 0
  title_w <- if (length(tl)) max(vapply(tl, width_pt, 0, size = fs)) else 0
  bw <- max(body_w, title_w) + 2 * borderpad * fs
  bh <- body_h + title_h + 2 * borderpad * fs
  ox <- if (loc == "upper right") -borderaxespad * fs - bw else borderaxespad * fs
  oy <- if (loc == "center left") -bh / 2 else -borderaxespad * fs - bh
  X <- function(dx) x + unit(ox + dx, "pt")
  Y <- function(dy) y + unit(oy + dy, "pt")
  if (frame) {
    grid.rect(X(0), Y(0), unit(bw, "pt"), unit(bh, "pt"), just = c("left", "bottom"),
              gp = gpar(fill = "white", col = NA))
  }
  top <- bh - borderpad * fs
  if (length(tl)) gtext(paste(tl, collapse = "\n"), X(borderpad * fs), Y(top), va = "top", size = fs)
  for (i in seq_len(n)) {
    left <- borderpad * fs + sum(colw[seq_len(col_of[i])]) + col_of[i] * columnspacing * fs
    base <- top - title_h - row_of[i] * (row_h + gap) - row_h + row_desc
    if (it$kind[i] == "line") {
      yy <- base + (hd - descent) / 2
      grid.lines(unit.c(X(left), X(left + hw)), unit.c(Y(yy), Y(yy)),
                 gp = gpar(col = it$col[i], lwd = pt(it$lwd[i]), lty = it$lty[i], lineend = "butt"))
    } else {
      grid.rect(X(left), Y(base - descent), unit(hw, "pt"), unit(hd, "pt"), just = c("left", "bottom"),
                gp = gpar(fill = it$fill[i], col = it$col[i], lwd = pt(it$lwd[i])))
    }
    gtext(it$label[i], X(left + hw + tpad), Y(base), size = fs)
  }
}

national_legend <- function(fill, labels, title = NULL) {
  legend_box(list(label = labels, fill = fill, col = NA, lwd = 0, lty = 1, kind = "patch"),
             unit(0.02, "npc"), unit(0.55, "npc"), title = title, handlelength = 0.9, handleheight = 1.7,
             labelspacing = 0.2, borderpad = 0.3, frame = TRUE)
}

colorbar <- function(lim, ticks, horizontal, fmt) {
  ramp <- if (horizontal) matrix(DIVERGE, nrow = 1) else matrix(rev(DIVERGE), ncol = 1)
  grid.raster(ramp, width = unit(1, "npc"), height = unit(1, "npc"), interpolate = FALSE)
  grid.rect(gp = gpar(fill = NA, col = "black", lwd = pt(0.4)))
  at <- (ticks + lim) / (2 * lim)
  labs <- sprintf(fmt, ticks)
  if (horizontal) {
    grid.segments(at, unit(0, "npc"), at, unit(-2, "pt"), gp = gpar(lwd = pt(0.4)))
    for (i in seq_along(at)) gtext(labs[i], at[i], unit(-5.5, "pt"), va = "top", ha = "center")
  } else {
    grid.segments(unit(1, "npc"), at, unit(1, "npc") + unit(2, "pt"), at, gp = gpar(lwd = pt(0.4)))
    for (i in seq_along(at)) gtext(labs[i], unit(1, "npc") + unit(5.5, "pt"), at[i], va = "center")
  }
}

export <- function(stem, fw, fh, draw) {
  stopifnot(fw <= 7.5, fh <= 8.75)
  dir.create(OUT, showWarnings = FALSE)
  if (preview) {
    png(file.path(OUT, paste0(stem, ".png")), width = fw, height = fh,
        units = "in", res = 160, bg = "white", type = "cairo")
    on.exit(dev.off())
    draw()
    return(invisible(NULL))
  }
  tiff <- file.path(OUT, paste0(stem, ".tiff"))
  agg_tiff(tiff, width = fw, height = fh, units = "in", res = 600, compression = "lzw", background = "white")
  dev.control(displaylist = "enable")  # Replay the TIFF drawing for the PNG preview.
  draw()
  drawing <- recordPlot()
  invisible(dev.off())
  agg_png(file.path(OUT, paste0(stem, ".png")), width = fw, height = fh, units = "in", res = 300,
          background = "white")
  replayPlot(drawing)
  invisible(dev.off())
  stopifnot(file.size(tiff) < 10e6)
  cat(sprintf("wrote %s %.1f MB\n", stem, file.size(tiff) / 1e6))
}

national_map <- function(fw, fh, rect, bounds, left_share, body) {
  lim <- fit_limits(bounds, rect[3] * fw, rect[4] * fh, left_share = left_share)
  pushViewport(panel_vp(rect, lim))
  body(lim)
  popViewport()
  pushViewport(panel_vp(rect, lim, clip = "off"))
  lim
}

iri_class <- function(v) {
  # DPWH roughness classes. Zero indicates no 2015 measurement.
  k <- cut(ifelse(v > 0, v, NA), c(-Inf, 3, 5, 7, Inf), labels = FALSE)
  ifelse(is.na(k), 0L, k)
}

figure2 <- function(cells, offshore, bounds, land, regions) {
  export("Fig2_iri_categories_thiessen", 7.0, 8.6, function() {
    grid.newpage()
    lim <- national_map(7.0, 8.6, c(0.01, 0.01, 0.98, 0.98), bounds, 0.72, function(lim) {
      k <- iri_class(cells$iri_lw_2015s)
      o <- order(k)
      polys(cells[o, ], c(LAND, IRI_COL)[k[o] + 1])
      ko <- iri_class(offshore$iri_lw_2015s)
      offshore_dots(offshore, c(LAND, IRI_COL)[ko + 1], ko > 0)
      outline(regions, REGION_EDGE, 0.35)
      outline(land, REGION_EDGE, 0.35)
    })
    national_legend(c(IRI_COL, LAND), c(IRI_LAB, "No 2015 measure"),
                    "DPWH IRI category\n(barangay length-weighted,\nm/km)")
    north_arrow()
    scale_bar(lim, 200)
    popViewport()
  })
}

figure3 <- function(cells, offshore, bounds, land, regions, n_cov) {
  export("Fig3_survey_coverage_thiessen", 7.0, 8.6, function() {
    grid.newpage()
    lim <- national_map(7.0, 8.6, c(0.01, 0.01, 0.98, 0.98), bounds, 0.72, function(lim) {
      o <- order(cells$covered)
      polys(cells[o, ], ifelse(cells$covered[o], COVER_COL, LAND))
      offshore_dots(offshore, rep(COVER_COL, nrow(offshore)), offshore$covered)
      outline(regions, REGION_EDGE, 0.35)
      outline(land, REGION_EDGE, 0.35)
    })
    covered <- sprintf("Barangay with valid 2015 IRI (n = %s)", format(n_cov, big.mark = ","))
    national_legend(c(LAND, COVER_COL), c("Barangay (no 2015 measure)", covered))
    north_arrow()
    scale_bar(lim, 200)
    popViewport()
  })
}

figure4 <- function(cells, offshore, cuts, bounds, land, regions) {
  export("Fig4_poverty_change_thiessen", 7.0, 8.6, function() {
    grid.newpage()
    gtext("Change in poverty incidence across Philippine barangays, 2015–2018", 0.03, 0.975, va = "top",
          size = 10, face = "bold")
    lim <- national_map(7.0, 8.6, c(0.01, 0.01, 0.98, 0.935), bounds, 0.72, function(lim) {
      k <- ifelse(is.na(cells$cls), 0L, cells$cls)
      o <- order(k)
      polys(cells[o, ], c(NO_EST, QCOL)[k[o] + 1])
      ko <- ifelse(is.na(offshore$cls), 0L, offshore$cls)
      offshore_dots(offshore, c(NO_EST, QCOL)[ko + 1], !is.na(offshore$pp))
      outline(regions, REGION_LIGHT, 0.2)
      outline(land, EDGE, 0.35)
    })
    labels <- sprintf("%.1f to %.1f", cuts[1:5], cuts[2:6])
    national_legend(c(QCOL, NO_EST), c(labels, "No estimate"),
                    "Change in poverty\nincidence, 2015–2018\n(quintiles, percentage\npoints)")
    north_arrow()
    scale_bar(lim, 200)
    popViewport()
  })
}

diverge <- function(v, lim) DIVERGE[pmin(pmax(floor((v + lim) / (2 * lim) * 256), 0), 255) + 1]

figure6 <- function(cells, offshore, bounds, land, regions, n_cov, lim6) {
  export("Fig6_change_and_coverage_thiessen", 7.5, 6.0, function() {
    grid.newpage()
    for (i in 0:1) {
      gtext(c("A", "B")[i + 1], 0.5 * i + 0.012, 0.985, va = "top", size = 12, face = "bold")
      gtext(c("Poverty change where observed", "2015 secondary-road survey coverage")[i + 1], 0.5 * i + 0.05, 0.982,
            va = "top", size = 9, face = "bold")
    }
    lim <- national_map(7.5, 6.0, c(0.005, 0.17, 0.49, 0.77), bounds, 0.6, function(lim) {
      est <- !is.na(cells$pp)
      o <- order(est)
      polys(cells[o, ], ifelse(est[o], diverge(cells$pp[o], lim6), NO_EST))
      offshore_dots(offshore, ifelse(is.na(offshore$pp), NO_EST, diverge(offshore$pp, lim6)), !is.na(offshore$pp))
      outline(regions, REGION_LIGHT, 0.2)
      outline(land, EDGE, 0.3)
    })
    north_arrow(x = 0.9, y = 0.86, h = 0.06)
    scale_bar(lim, 200, x = 0.05, y = 0.02, h = 0.011)
    popViewport()
    lim <- national_map(7.5, 6.0, c(0.505, 0.17, 0.49, 0.77), bounds, 0.6, function(lim) {
      polys(land, LAND, NA)
      polys(cells[cells$covered, ], INK)
      offshore_dots(offshore, rep(INK, nrow(offshore)), offshore$covered)
      outline(regions, REGION_LIGHT, 0.2)
      outline(land, EDGE, 0.3)
    })
    north_arrow(x = 0.9, y = 0.86, h = 0.06)
    scale_bar(lim, 200, x = 0.05, y = 0.02, h = 0.011)
    popViewport()

    pushViewport(viewport(0.07, 0.085, 0.30, 0.022, just = c("left", "bottom")))
    colorbar(lim6, seq(-30, 30, 10), horizontal = TRUE, fmt = "%d")
    popViewport()
    gtext("Poverty change, 2015–2018 (percentage points)", 0.07, 0.122, va = "bottom")
    gtext(sprintf("Colour limits: ±%.2f percentage points", lim6), 0.07, 0.015, va = "bottom", size = 7)
    legend_box(list(label = "No estimate", fill = NO_EST, col = NA, lwd = 0, lty = 1, kind = "patch"),
               unit(0.385, "npc"), unit(0.096, "npc"), handlelength = 1, handleheight = 1, borderaxespad = 0)
    legend_box(list(label = c(sprintf("Covered barangays (n = %s)", format(n_cov, big.mark = ",")),
                              sprintf("Uncovered barangays (n = %s)",
                                      format(nrow(cells) + nrow(offshore) - n_cov, big.mark = ","))),
                    fill = c(INK, LAND), col = EDGE, lwd = 0.3, lty = 1, kind = "patch"),
               unit(0.565, "npc"), unit(0.135, "npc"), loc = "upper left", title = "2015 IRI road-survey coverage",
               handlelength = 1, handleheight = 1, labelspacing = 0.3, borderaxespad = 0)
  })
}

figureA3 <- function(cells, offshore, pts, bounds, land, regions) {
  export("FigA3_sdm_fitted_residual_thiessen", 7.5, 4.6, function() {
    grid.newpage()
    spec <- list(c("A", "fitted_sdm", "In-sample\nfitted change"), c("B", "residual_sdm", "SDM residual"))
    for (i in 0:1) {
      tag <- spec[[i + 1]][1]
      var <- spec[[i + 1]][2]
      gtext(tag, 0.5 * i + 0.012, 0.985, va = "top", size = 12, face = "bold")
      sample <- pts$in_estimation_sample & !is.na(pts[[var]])
      lim <- unname(quantile(abs(pts[[var]][sample]), 0.99))
      ml <- national_map(7.5, 4.6, c(0.5 * i + 0.005, 0.01, 0.49, 0.92), bounds, 0.7, function(ml) {
        polys(land, A3_BASE, NA)
        s <- cells[cells$in_estimation_sample & !is.na(cells[[var]]), ]
        polys(s, diverge(s[[var]], lim))
        o <- offshore[offshore$in_estimation_sample & !is.na(offshore[[var]]), ]
        dots(st_coordinates(o), diverge(o[[var]], lim), 2.5, EDGE, 0.15)
        outline(regions, EDGE, 0.3)
        outline(land, EDGE, 0.3)
      })
      pushViewport(viewport(0.05, 0.36, 0.03, 0.17, just = c("left", "bottom")))
      colorbar(lim, seq(ceiling(-lim / 0.1), floor(lim / 0.1)) * 0.1, horizontal = FALSE, fmt = "%.1f")
      popViewport()
      gtext(spec[[i + 1]][3], 0.05, 0.55, va = "bottom")
      gtext(sprintf("Rate units\nLimits ±%.3f", lim), 0.05, 0.31, va = "top", size = 7)
      north_arrow(x = 0.9, y = 0.86, h = 0.06)
      scale_bar(ml, 200, x = 0.05, y = 0.02, h = 0.011)
      popViewport()
    }
  })
}

lisa_class <- function(df, col) {
  ifelse(!df$in_estimation_sample, "out", ifelse(df[[col]] %in% names(LISA_COL), df[[col]], "ns"))
}

figure_lisa <- function(cells4, pts4, col, title, insets, note, stem) {
  counts <- table(factor(lisa_class(pts4, col), c(names(LISA_COL), "ns", "out")))
  check(col, as.numeric(counts[names(EXPECTED[[col]])]))
  n_sig <- sum(counts[names(LISA_COL)])
  colour <- function(k) ifelse(k %in% names(LISA_COL), LISA_COL[k], ifelse(k == "out", LISA_OUT, LISA_NS))
  rank <- function(k) match(k, c("out", "ns", "LL", "LH", "HL", "HH"))
  cls <- lisa_class(cells4, col)
  ext <- c(114.2, 4.6, 126.7, 21.1)
  lat0 <- (ext[2] + ext[4]) / 2
  asp <- 1 / cos(lat0 * pi / 180)
  rect <- c(0.085, 0.135, 0.9, 0.815)
  lim <- fit_limits(ext, rect[3] * 7.0, rect[4] * 8.6, aspect = asp)
  ax_w <- rect[3] * 7.0
  ax_h <- rect[4] * 8.6

  export(stem, 7.0, 8.6, function() {
    grid.newpage()
    pushViewport(panel_vp(rect, lim))
    xt <- seq(116, 126, 2)
    yt <- seq(6, 20, 2)
    grid.segments(xt, lim$y[1], xt, lim$y[2], default.units = "native", gp = gpar(col = "#ebebeb", lwd = pt(0.5)))
    grid.segments(lim$x[1], yt, lim$x[2], yt, default.units = "native", gp = gpar(col = "#ebebeb", lwd = pt(0.5)))
    o <- order(rank(cls))
    polys(cells4[o, ], colour(cls[o]))
    legend_box(list(label = c(sprintf("%s (n = %d)", LISA_LAB, as.integer(counts[names(LISA_LAB)])),
                              "in sample, not significant", "not in sample"),
                    fill = c(LISA_COL[names(LISA_LAB)], LISA_NS, LISA_OUT), col = NA, lwd = 0, lty = 1, kind = "patch"),
               unit(lim$x[2], "native"), unit(13.85, "native"), loc = "upper right", handlelength = 1.2,
               handleheight = 1.2, labelspacing = 0.3, borderpad = 0.3, frame = TRUE)
    sig <- pts4[pts4$in_estimation_sample & pts4[[col]] %in% names(LISA_COL), ]
    dots(st_coordinates(sig), LISA_COL[sig[[col]]], 18, "white", 0.6)

    for (ins in insets) {
      win <- ins$win
      place <- ins$place
      grid.rect(win[1], win[3], win[2] - win[1], win[4] - win[3], default.units = "native",
                just = c("left", "bottom"), gp = gpar(fill = NA, col = "#555555", lty = ins$lty, lwd = pt(0.8)))
      # Preserve the inset aspect ratio by expanding the shorter side.
      w_in <- (place[2] - place[1]) / diff(lim$x) * ax_w
      h_in <- (place[4] - place[3]) / diff(lim$y) * ax_h
      a <- 1 / cos((win[3] + win[4]) / 2 * pi / 180)
      xs <- win[1:2]
      ys <- win[3:4]
      want <- diff(xs) * (h_in / w_in) / a
      if (want > diff(ys)) {
        ys <- mean(ys) + c(-1, 1) * want / 2
      } else {
        xs <- mean(xs) + c(-1, 1) * diff(ys) * a * w_in / h_in / 2
      }
      pushViewport(viewport(unit(place[1], "native"), unit(place[3], "native"),
                            unit(place[2] - place[1], "native"), unit(place[4] - place[3], "native"),
                            just = c("left", "bottom"), xscale = xs, yscale = ys, clip = "on"))
      grid.rect(gp = gpar(fill = "white", col = NA))
      box <- st_as_sfc(st_bbox(c(xmin = win[1], ymin = win[3], xmax = win[2], ymax = win[4]), crs = 4326))
      hit <- lengths(suppressMessages(st_intersects(cells4, box))) > 0
      sub <- suppressMessages(suppressWarnings(st_intersection(cells4[hit, ], box)))
      sub <- suppressWarnings(st_collection_extract(sub, "POLYGON"))
      k <- lisa_class(sub, col)
      ns <- !k %in% names(LISA_COL)
      o <- order(rank(k[ns]))
      polys(sub[ns, ][o, ], colour(k[ns][o]), "white", 0.1)
      o <- order(rank(k[!ns]))
      polys(sub[!ns, ][o, ], colour(k[!ns][o]), "#333333", 0.3)
      popViewport()
      grid.rect(place[1], place[3], place[2] - place[1], place[4] - place[3], default.units = "native",
                just = c("left", "bottom"), gp = gpar(fill = NA, col = "#555555", lty = ins$lty, lwd = pt(0.8)))
    }
    north_arrow(x = 0.94, y = 0.86, h = 0.06)
    bar <- 200 / (111.32 * cos(lat0 * pi / 180))
    grid.lines(c(115, 115 + bar), c(5.2, 5.2), default.units = "native",
               gp = gpar(col = INK, lwd = pt(2.5), lineend = "butt"))
    gtext("200 km", unit(115 + bar / 2, "native"), unit(5.45, "native"), va = "bottom", ha = "center", col = INK)
    popViewport()

    pushViewport(panel_vp(rect, lim, clip = "off"))
    for (v in xt) gtext(paste0(v, DEG, "E"), unit(v, "native"), unit(-3.5, "pt"), va = "top", ha = "center",
                        col = "#4d4d4d")
    for (v in yt) gtext(paste0(v, DEG, "N"), unit(-3.5, "pt"), unit(v, "native"), va = "center", ha = "right",
                        col = "#4d4d4d")
    popViewport()
    gtext(title, 0.085, 0.985, va = "top", size = 12)
    text <- paste(sub("{n_sig}", n_sig, note, fixed = TRUE), LISA_SOURCE)
    gtext(paste(strwrap(text, width = 129), collapse = "\n"), 0.085, 0.012, va = "bottom", col = "#4d4d4d",
          spacing = 1.25)
  })
}

municipal_outlines <- function(cells, box4) {
  # Approximate municipalities by merging cells with the same eight-character PSGC prefix.
  near <- cells[lengths(st_intersects(cells, st_buffer(st_transform(box4, CRS), 30000))) > 0, ]
  mun <- do.call(c, lapply(split(st_geometry(near), substr(near$Bgy_Code, 1, 8)), st_union))
  mun <- st_transform(mun, 4326)
  list(geom = mun, n = sum(lengths(suppressMessages(st_intersects(mun, box4))) > 0))
}

figure5 <- function(cells, pts, land4) {
  gm <- read.csv(file.path(INP, "raster_grid_metadata.csv"))
  g15 <- gm[gm$grid == "2012/2015", ]
  g18 <- gm[gm$grid == "2018", ]
  # Camarines Sur detail windows in degrees.
  wA <- c(123.10, 123.40, 13.50, 13.75)
  wB <- c(122.70, 123.80, 13.20, 14.15)
  box_of <- function(w) st_as_sfc(st_bbox(c(xmin = w[1], ymin = w[3], xmax = w[2], ymax = w[4]), crs = 4326))

  ll <- st_coordinates(st_transform(pts, 4326))
  inw <- ll[, 1] > wA[1] & ll[, 1] < wA[2] & ll[, 2] > wA[3] & ll[, 2] < wA[4]
  gc <- floor((ll[inw, 1] - g15$xmin_deg) / g15$xres_deg)
  gr <- floor((ll[inw, 2] - g15$ymin_deg) / g15$yres_deg)
  # Highlight the 2015 cell with the most representative points inside the window.
  tab <- table(paste(gc, gr))
  top <- as.integer(strsplit(names(tab)[which.max(tab)], " ")[[1]])
  in_top <- gc == top[1] & gr == top[2]
  n_pts_top <- sum(in_top)
  ids <- pts$c4aw_cell_2015[inw][in_top]
  n_top <- sum(pts$c4aw_cell_2015 == as.numeric(names(which.max(table(ids)))), na.rm = TRUE)
  check("fig5_cell", top)
  check("fig5_cell_points", n_pts_top)
  check("fig5_cell_barangays", n_top)

  fw <- 7.5
  fh <- 4.35
  ax_h <- 2.75
  grid_lines <- function(g, lo, hi, axis) {
    o <- if (axis == "x") g$xmin_deg else g$ymin_deg
    r <- if (axis == "x") g$xres_deg else g$yres_deg
    o + r * (floor((lo - o) / r):ceiling((hi - o) / r))
  }
  prep <- function(w) {
    box4 <- box_of(w)
    near <- cells[lengths(st_intersects(cells, st_buffer(st_transform(box4, CRS), 5000))) > 0, ]
    c(list(box = box4, bgy = st_transform(st_geometry(near), 4326)), municipal_outlines(cells, box4))
  }
  pA <- prep(wA)
  pB <- prep(wB)
  check("fig5_municipalities", c(pA$n, pB$n))

  panel <- function(w, p, left, bgy_edge, bgy_lw, grid_lw, xt, yt, bar_km, letter, title, subtitle = NULL,
                    shade = NULL) {
    lat0 <- (w[3] + w[4]) / 2
    km_per_deg <- 111.32 * cos(lat0 * pi / 180)
    ax_w <- ax_h * (w[2] - w[1]) * km_per_deg / ((w[4] - w[3]) * 111.32)
    lim <- list(x = w[1:2], y = w[3:4])
    rect <- c(left / fw, 0.95 / fh, ax_w / fw, ax_h / fh)
    pushViewport(panel_vp(rect, lim))
    polys(land4, "#f7f7f7", NA)
    outline(p$bgy, bgy_edge, bgy_lw)
    if (!is.null(shade)) shade()
    grid.rect(gp = gpar(fill = NA, col = "#808080", lwd = pt(0.5)))
    for (g in list(list(g15, "#2c7bb6", 1, grid_lw), list(g18, "#d7191c", "32", grid_lw * 0.8))) {
      xv <- grid_lines(g[[1]], w[1], w[2], "x")
      yv <- grid_lines(g[[1]], w[3], w[4], "y")
      gp <- gpar(col = g[[2]], lty = g[[3]], lwd = pt(g[[4]]), lineend = "butt")
      grid.segments(xv, w[3], xv, w[4], default.units = "native", gp = gp)
      grid.segments(w[1], yv, w[2], yv, default.units = "native", gp = gp)
    }
    outline(p$geom, MUN_EDGE, 0.8)
    outline(land4, MUN_EDGE, 0.6)
    grid.rect(c(0.03, 0.885), c(0.025, 0.775), c(0.33, 0.09), c(0.075, 0.2), just = c("left", "bottom"),
              gp = gpar(fill = "white", col = NA, alpha = 0.85))
    north_arrow(x = 0.93, y = 0.80, h = 0.11)
    scale_bar(lim, bar_km, m_per_unit = km_per_deg * 1000, x = 0.05, y = 0.05, h = 0.02)
    popViewport()
    pushViewport(panel_vp(rect, lim, clip = "off"))
    tick <- gpar(col = "#404040", lwd = pt(0.4))
    grid.segments(unit(xt, "native"), unit(0, "npc"), unit(xt, "native"), unit(-2, "pt"), gp = tick)
    grid.segments(unit(0, "npc"), unit(yt, "native"), unit(-2, "pt"), unit(yt, "native"), gp = tick)
    for (v in xt) gtext(sprintf("%.1f%sE", v, DEG), unit(v, "native"), unit(-5.5, "pt"), va = "top", ha = "center",
                        col = "#404040")
    for (v in yt) gtext(sprintf("%.1f%sN", v, DEG), unit(-5.5, "pt"), unit(v, "native"), va = "center",
                        ha = "right", col = "#404040")
    popViewport()
    top_in <- 0.95 + ax_h
    gtext(letter, (left - 0.48) / fw, 0.985, va = "top", size = 12, face = "bold")
    gtext(title, left / fw, (top_in + 0.36) / fh, size = 9, face = "bold")
    if (!is.null(subtitle)) gtext(subtitle, left / fw, (top_in + 0.12) / fh, col = "#4d4d4d")
  }

  export("Fig5_grid_misalignment_thiessen", fw, fh, function() {
    grid.newpage()
    shade <- function() {
      grid.rect(g15$xmin_deg + g15$xres_deg * top[1], g15$ymin_deg + g15$yres_deg * top[2], g15$xres_deg,
                g15$yres_deg, default.units = "native", just = c("left", "bottom"),
                gp = gpar(fill = "#2c7bb6", alpha = 0.28, col = NA))
    }
    panel(wA, pA, 0.55, "#a6a6a6", 0.3, 1.0, c(123.1, 123.2, 123.3, 123.4), c(13.5, 13.6, 13.7), 5, "A",
          "Barangay scale (~30 km window)", sprintf("%d barangay representative points in the shaded cell", n_pts_top),
          shade)
    panel(wB, pB, 4.25, "#d9d9d9", 0.15, 0.6, c(122.8, 123.0, 123.2, 123.4, 123.6), c(13.4, 13.6, 13.8, 14.0),
          20, "B", "Municipality scale (~110 km window)")
    legend_box(list(label = c(sprintf("2012/2015 poverty grid (0.0429%s)", DEG),
                              sprintf("2018 poverty grid (0.0348%s)", DEG),
                              "Municipality (merged barangay cells)", "Barangay (Thiessen cell)"),
                    col = c("#2c7bb6", "#d7191c", MUN_EDGE, "#a6a6a6"), lwd = c(1.0, 0.8, 0.8, 0.5),
                    lty = c("solid", "32", "solid", "solid"), fill = NA, kind = "line"),
               unit(0.5 / fw, "npc"), unit(0.58 / fh, "npc"), loc = "upper left", handlelength = 2.2,
               labelspacing = 0.3, borderaxespad = 0, ncol = 2, columnspacing = 2.5)
  })
  invisible(c(n_mun_a = pA$n, n_mun_b = pB$n))
}

main <- function() {
  t0 <- Sys.time()
  ld <- load_points()
  pts <- ld$pts
  land4 <- st_read(file.path(INP, "natural_earth_philippines_10m.gpkg"), quiet = TRUE)
  land <- st_transform(land4, CRS)
  land_geom <- st_union(st_geometry(land))
  th <- thiessen(pts, land_geom)
  cells <- th$cells
  offshore <- th$offshore
  pc <- st_coordinates(pts)
  lb <- st_bbox(land_geom)
  bounds <- c(min(pc[, 1], lb[["xmin"]]) - 25000, min(pc[, 2], lb[["ymin"]]) - 25000,
              max(pc[, 1], lb[["xmax"]]) + 25000, max(pc[, 2], lb[["ymax"]]) + 25000)

  # Use symmetric limits based on the 2nd and 98th percentiles.
  lim6 <- max(abs(quantile(pts$pp, c(0.02, 0.98), na.rm = TRUE)))
  check("fig6_limit", lim6, tol = 0.01)
  counts <- c(barangays = nrow(pts), estimates = sum(!is.na(pts$pp)), thiessen_cells_on_land = nrow(cells),
              cells_with_estimate = sum(!is.na(cells$pp)), offshore_markers = nrow(offshore),
              offshore_markers_with_estimate = sum(!is.na(offshore$pp)),
              estimates_drawn = sum(!is.na(cells$pp)) + sum(!is.na(offshore$pp)),
              survey_covered = sum(pts$covered), covered_drawn = sum(cells$covered) + sum(offshore$covered),
              municipalities = length(unique(substr(pts$Bgy_Code, 1, 8))))
  print(counts)
  check("estimates", counts[["estimates_drawn"]])  # every estimate appears as a cell or a dot
  check("survey_covered", counts[["covered_drawn"]])
  check("municipalities", counts[["municipalities"]])

  regions <- st_transform(st_read(file.path(INP, "natural_earth_phl_regions_10m.gpkg"), quiet = TRUE), CRS)
  n_cov <- sum(pts$covered)
  cells4 <- st_transform(cells, 4326)
  pts4 <- st_transform(pts, 4326)
  # Inset windows and positions in degrees.
  dense_a1 <- list(win = c(122.86, 124.56, 12.54, 14.23), place = c(114.28, 119.44, 15.06, 20.23), lty = "43")
  hh_a1 <- list(win = c(122.58, 124.29, 11.65, 13.36), place = c(114.28, 118.45, 6.59, 9.98), lty = "12")
  dense_a2 <- list(win = c(122.80, 124.48, 12.90, 14.60), place = c(114.28, 119.44, 15.06, 20.23), lty = "43")
  lisa_note <- paste("Among 3,279 barangays, {n_sig} have a significant local Moran statistic",
                     "after Benjamini–Hochberg adjustment (p < 0.05). {insets}",
                     "Shared poverty raster cells can contribute to local patterns.")

  figure2(cells, offshore, bounds, land, regions)
  figure3(cells, offshore, bounds, land, regions, n_cov)
  figure4(cells, offshore, ld$cuts, bounds, land, regions)
  figure5(cells, pts, land4)
  figure6(cells, offshore, bounds, land, regions, n_cov, lim6)
  figure_lisa(cells4, pts4, "lisa_change", "LISA clusters: poverty change 2015–2018 (C4aw)", list(dense_a1, hh_a1),
              sub("{insets}", "Insets show selected clusters, including a high-high group in the dotted box.", lisa_note,
                  fixed = TRUE),
              "FigA1_lisa_poverty_change_thiessen")
  figure_lisa(cells4, pts4, "lisa_level", "LISA clusters: poverty level 2015 (C4aw)", list(dense_a2),
              sub("{insets}", "The inset shows a selected cluster area.", lisa_note, fixed = TRUE),
              "FigA2_lisa_poverty_level_thiessen")
  figureA3(cells, offshore, pts, bounds, land, regions)
  cat(sprintf("done in %.0f s\n", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

main()
