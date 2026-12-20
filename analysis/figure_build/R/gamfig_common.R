# Shared drawing code for the soil (Fig. 1) and plant (Fig. 2) figures: one variable per panel; small dots, pots; symbols, genotype means ± s.e.m.;
# curves, GAMs along the domestication ranking (gradient_gams.R) with 95% bands, solid where P < 0.05 and dashed otherwise; control as a filled reference area.
source("prelim_common.R")
soil$Treatment <- sub("DualStress", "Dual stress", soil$Treatment)
GP <- read.csv("fig_data/gradient_gam_pred.csv"); GS <- read.csv("fig_data/gradient_gam_stats.csv"); COL <- c(Control = "#7F8891", Flooding = "#2F6DB5", `Dual stress` = "#B23A55")
cx <- sapply(0:6, function(k) mean(xpos[rk == k])); tx <- seq(min(xpos) - 0.3, max(xpos) + 0.3, length.out = 300); trk <- splinefun(cx, 0:6, method = "monoH.FC")(tx); XG <- setNames(xpos, ORDER)
pf <- function(p) if (p < 0.001) "P < 0.001" else sprintf("P = %s", formatC(p, digits = if (p < 0.01) 3 else 2, format = "f"))
panel <- function(df, col, var, trts, off, ylab, ylim, brk, numbers = FALSE, msize = 1.25, sx = 0.035, dy = 0.115, gap = 0.055) {
  set.seed(3); H <- diff(ylim); h <- (if (numbers) 0.05 else 0.06) * H; xl <- c(min(xpos) - 0.75, max(xpos) + 0.75); W <- diff(xl); p <- ggplot()
  for (i in seq_along(trts)) { t <- trts[i]; c_ <- COL[[t]]; q <- GS[GS$variable == var & GS$Treatment == t, ]; sig <- q$P < 0.05; g <- GP[GP$variable == var & GP$Treatment == t, ]
    sm <- data.frame(x = tx, fit = approx(g$rank, g$fit, trk)$y, lo = approx(g$rank, g$lo, trk)$y, hi = approx(g$rank, g$hi, trk)$y)
    d <- df[df$Treatment == t & !is.na(df[[col]]) & df$Genotype %in% ORDER, ]; pots <- data.frame(x = XG[as.character(d$Genotype)] + off[i] + runif(nrow(d), -0.09, 0.09), y = d[[col]]); m <- transform(gm(df, col, t), x = xpos + off[i])
    sy <- ylim[1] + (0.955 - dy * (i - 1)) * H
    if (t == "Control") p <- p + geom_ribbon(data = sm, aes(x, ymin = ylim[1], ymax = fit), fill = c_, alpha = 0.13)          # control as the reference area, from zero to its fitted level
    p <- p + geom_ribbon(data = sm, aes(x, ymin = lo, ymax = hi), fill = c_, alpha = if (sig) 0.14 else 0.07) + geom_point(data = pots, aes(x, y), colour = c_, alpha = 0.32, size = 0.35, stroke = 0) +
      geom_line(data = sm, aes(x, fit), colour = c_, linewidth = if (sig) 0.6 else 0.4, linetype = if (sig) "solid" else "32", lineend = "round") +
      geom_linerange(data = m, aes(x, ymin = mean - se, ymax = mean + se), colour = c_, linewidth = 0.3, na.rm = TRUE) +
      geom_point(data = m, aes(x, mean), shape = 21, size = msize, stroke = if (t == "Control") 0.5 else 0.25, colour = if (t == "Control") c_ else "white", fill = if (t == "Control") "white" else c_, na.rm = TRUE) +
      annotate("point", x = xl[1] + sx * W, y = sy, shape = 21, size = 1.2, stroke = 0.5, colour = c_, fill = if (t == "Control") "white" else c_) +
      annotate("text", x = xl[1] + (sx + gap) * W, y = sy, label = sprintf("R² = %.2f, %s", q$R2, pf(q$P)), hjust = 0, size = TS, colour = INK) }
  p + annotate("rect", xmin = strip$x - 0.5, xmax = strip$x + 0.5, ymin = ylim[1] - h, ymax = ylim[1], fill = strip$col) +
    scale_x_continuous(breaks = if (numbers) xpos else NULL, labels = if (numbers) 1:10 else NULL, limits = xl, expand = c(0, 0)) + scale_y_continuous(breaks = brk, limits = c(ylim[1] - h, ylim[2]), expand = c(0, 0), oob = scales::oob_keep) +
    coord_cartesian(clip = "off") + labs(x = NULL, y = ylab) + th + theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(), plot.margin = margin(3, 2, 2, 2)) }
xl <- ggplot() + annotate("text", x = 0.5, y = 0.5, label = "Genotype (wild → modern)", size = TS, colour = INK) + xlim(0, 1) + ylim(0, 1) + theme_void()
lg <- ggplot(data.frame(x = c(0.33, 0.5, 0.67), t = factor(names(COL), names(COL)))) + geom_segment(aes(x = x - 0.02, xend = x + 0.02, y = 0.5, yend = 0.5, colour = t), linewidth = 0.55, show.legend = FALSE) +
  geom_point(aes(x, 0.5, colour = t, fill = t), shape = 21, size = 1.4, stroke = 0.5, show.legend = FALSE) + geom_text(aes(x + 0.027, 0.5, label = t), hjust = 0, size = TS, colour = INK) +
  scale_colour_manual(values = COL) + scale_fill_manual(values = c(Control = "white", COL[2:3])) + xlim(0, 1) + ylim(0, 1) + theme_void()
TRTS <- c("Control", "Flooding", "Dual stress")
