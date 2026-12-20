# Shared style for the R versions of the preliminary-data figures.
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
INK <- "#000000"; MUTED <- "#6B7780"
TRT <- c(Control = "#8A9199", Herbivory = "#D9891E", Flooding = "#2F6DB5", `Dual stress` = "#A8324E")
ORDER <- paste0("G", 1:10)
CLASS_OF <- c(G1 = "Wild progenitor", G2 = "Wild progenitor", G3 = "Wild relative", G4 = "Wild relative",
              G5 = "Mexican landrace", G6 = "American landrace", G7 = "American landrace",
              G8 = "Inbred landrace", G9 = "Inbred modern", G10 = "Conventional hybrid")
CLASSES <- c("Wild progenitor", "Wild relative", "Mexican landrace", "American landrace",
             "Inbred landrace", "Inbred modern", "Conventional hybrid")
ABBR <- setNames(c("WP", "WR", "ML", "AL", "IL", "IM", "CH"), CLASSES)
CLASS_COL <- setNames(c("#1F5A4E", "#3F8F78", "#86B88F", "#CDBB6A", "#E0994A", "#C96A35", "#9C3B26"), CLASSES)
RANK <- setNames(seq_along(CLASSES) - 1, CLASSES)
theme_fig <- function() theme_classic(base_size = 7) +
  theme(text = element_text(colour = INK), axis.text = element_text(colour = INK, size = 6.5),
        axis.line = element_line(linewidth = 0.3, colour = INK), axis.ticks = element_line(linewidth = 0.3, colour = INK),
        plot.title = element_text(face = "bold", size = 7.5), plot.subtitle = element_text(size = 5.6, colour = INK),
        legend.key.size = unit(3, "mm"), legend.title = element_blank(), legend.text = element_text(size = 6.2),
        plot.tag = element_text(face = "bold", size = 9.5), strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 7.5, hjust = 0))
fmt_p <- function(p) if (p < 0.001) "P < 0.001" else if (p < 0.01) sprintf("P = %.3f", p) else sprintf("P = %.2f", p)
rho_txt <- function(x, y) { ok <- !is.na(y); ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  sprintf("ρ = %+.2f, %s", ct$estimate, fmt_p(ct$p.value)) }
save_fig <- function(p, stem, w, h) { for (e in c("pdf", "png"))
  ggsave(file.path("out", paste0(stem, "_R.", e)), p, width = w, height = h, units = "mm", dpi = 400, bg = "white",
         device = if (e == "pdf") cairo_pdf else "png") }

# ---- hatched stacked bars: solid fill = P < 0.05, hatched = P >= 0.05 -------------------------------
# vp needs columns marker (factor, bottom-to-top order), term (factor, stacking order), R2, P.
hatch_bars <- function(vp, TERMS, markers, half = 0.3, step = 0.9, lean = 1.6) {
  vp <- vp[order(match(vp$marker, markers), match(vp$term, names(TERMS))), ]
  vp$xmax <- ave(100 * vp$R2, vp$marker, FUN = cumsum); vp$xmin <- vp$xmax - 100 * vp$R2
  vp$term <- factor(vp$term, names(TERMS)); vp$yc <- length(markers) + 1 - match(vp$marker, markers); vp$sig <- vp$P < 0.05; vp$col <- unname(TERMS[as.character(vp$term)])
  ns <- vp[!vp$sig, ]
  seg <- do.call(rbind, lapply(seq_len(nrow(ns)), function(i) { r <- ns[i, ]; a <- seq(r$xmin - lean, r$xmax, by = step)
    t0 <- pmax(0, (r$xmin - a) / lean); t1 <- pmin(1, (r$xmax - a) / lean); k <- t1 > t0; if (!any(k)) return(NULL)
    data.frame(x = a[k] + lean * t0[k], xend = a[k] + lean * t1[k], y = r$yc - half + 2 * half * t0[k], yend = r$yc - half + 2 * half * t1[k], col = r$col) }))
  key_hatch <- function(data, params, size) grid::grobTree(
    grid::rectGrob(gp = grid::gpar(fill = "white", col = "black", lwd = 0.6)),
    grid::segmentsGrob(x0 = c(0, 0, 0.5), y0 = c(0.5, 0, 0), x1 = c(0.5, 1, 1), y1 = c(1, 1, 0.5), gp = grid::gpar(col = "black", lwd = 0.6)))
  ggplot() +
    geom_rect(data = vp[vp$sig, ], aes(xmin = xmin, xmax = xmax, ymin = yc - half, ymax = yc + half, fill = term), colour = NA, show.legend = TRUE) +
    geom_rect(data = ns, aes(xmin = xmin, xmax = xmax, ymin = yc - half, ymax = yc + half), fill = "white", colour = ns$col, linewidth = 0.3) +
    geom_segment(data = seg, aes(x = x, xend = xend, y = y, yend = yend), colour = seg$col, linewidth = 0.3) +
    geom_point(data = data.frame(x = NA_real_, y = NA_real_, k = "hatched: P ≥ 0.05"), aes(x, y, shape = k), na.rm = TRUE, key_glyph = key_hatch) +
    scale_shape_manual(values = 22, name = NULL) + scale_fill_manual(values = TERMS, breaks = names(TERMS), drop = FALSE, name = NULL) +
    scale_x_continuous(expand = expansion(c(0, 0.04))) +
    guides(fill = guide_legend(order = 1), shape = guide_legend(order = 2))
}

# ---- generic diagonal hatching for rectangles (data units): slope m = y units per x unit ------------
hatch_rects <- function(d, m, step) do.call(rbind, lapply(seq_len(nrow(d)), function(i) { r <- d[i, ]; if (r$ymax <= r$ymin) return(NULL)
  cc <- seq(r$ymin - m * (r$xmax - r$xmin), r$ymax, by = step)
  x0 <- pmax(r$xmin, r$xmin + (r$ymin - cc) / m); x1 <- pmin(r$xmax, r$xmin + (r$ymax - cc) / m); k <- x1 > x0; if (!any(k)) return(NULL)
  data.frame(x = x0[k], xend = x1[k], y = m * (x0[k] - r$xmin) + cc[k], yend = m * (x1[k] - r$xmin) + cc[k], col = r$col) }))
key_hatch_black <- function(data, params, size) grid::grobTree(
  grid::rectGrob(gp = grid::gpar(fill = "white", col = "black", lwd = 0.6)),
  grid::segmentsGrob(x0 = c(0, 0, 0.5), y0 = c(0.5, 0, 0), x1 = c(0.5, 1, 1), y1 = c(1, 1, 0.5), gp = grid::gpar(col = "black", lwd = 0.6)))
