# Shared data loading and panel helpers for the final proposal figures (R).
source("figstyle.R"); source("permanova.R")
CTRL <- unname(TRT["Control"]); FLOOD <- unname(TRT["Flooding"]); DUAL <- unname(TRT["Dual stress"]); LINE <- "#B8C2CA"; MIN_READS <- 1000
FS <- 7; TS <- FS / .pt; W_MM <- 166      # one font size for all figure text; figures are drawn at their printed width
th <- theme_fig() + theme(text = element_text(size = FS), axis.title = element_text(size = FS), axis.text = element_text(size = FS), legend.text = element_text(size = FS), plot.tag = element_text(face = "bold", size = 9),
                          legend.background = element_blank(), plot.margin = margin(4, 4, 2, 4), legend.key.size = unit(2.6, "mm"), legend.margin = margin(0, 0, 0, 0), legend.spacing = unit(0, "mm"))
rk <- unname(RANK[CLASS_OF[ORDER]]); xpos <- seq_along(ORDER) - 1 + cumsum(c(0, diff(rk) > 0)) * 0.35; JIT <- c(-.12, .12, -.12, .12, 0, -.12, .12, 0, 0, 0)
strip <- data.frame(x = xpos, col = unname(CLASS_COL[CLASS_OF[ORDER]]))
soil <- read.csv("fig_data/soil_data.csv", check.names = FALSE); soil <- soil[soil$`Class.` != "Bulk", ]
plant <- read.csv("fig_data/plant_data.csv"); plant <- plant[trimws(plant$Class) != "Bulk", ]; plant$Treatment[plant$Treatment == "FloodingHerbivory"] <- "Dual stress"
gm <- function(d, col, trt) { s <- d[d$Treatment == trt, ]
  data.frame(x = xpos, rank = rk, Class = factor(CLASS_OF[ORDER], CLASSES), mean = as.numeric(tapply(s[[col]], s$Genotype, mean, na.rm = TRUE)[ORDER]),
             se = as.numeric(tapply(s[[col]], s$Genotype, function(v) sd(v, na.rm = TRUE) / sqrt(sum(!is.na(v))))[ORDER])) }
spear <- function(y) { ok <- !is.na(y); ct <- suppressWarnings(cor.test(rk[ok], y[ok], method = "spearman", exact = FALSE)); c(rho = unname(ct$estimate), P = ct$p.value) }

pools <- function(cols, names, ylab) {      # two soil pools per panel; names are plotmath strings
  st <- character(0)
  d <- do.call(rbind, lapply(1:2, function(i) { c0 <- gm(soil, cols[i], "Control"); f0 <- gm(soil, cols[i], "Flooding"); off <- c(-0.16, 0.16)[i]
    st[i] <<- sprintf('%s*": %s"', names[i], rho_txt(rk, abs(log(f0$mean / c0$mean))))
    rbind(data.frame(x = xpos + off, mean = c0$mean, se = c0$se, other = f0$mean, Water = "Control", Pool = names[i]),
          data.frame(x = xpos + off, mean = f0$mean, se = f0$se, other = c0$mean, Water = "Flooding", Pool = names[i])) }))
  d$Pool <- factor(d$Pool, unique(d$Pool)); top <- max(d$mean + d$se) * 1.25
  ggplot(d, aes(x, mean)) + geom_segment(aes(xend = x, yend = other), colour = "#C9D3DB", linewidth = 0.4) +
    geom_linerange(aes(ymin = mean - se, ymax = mean + se, colour = Water), linewidth = 0.25, show.legend = FALSE) +
    geom_point(aes(shape = Pool, colour = Water, fill = Water), size = 1.3, stroke = 0.45) +
    annotate("tile", x = strip$x, y = -0.055 * top, width = 1, height = 0.035 * top, fill = strip$col) +
    scale_shape_manual(values = c(21, 24), labels = function(l) parse(text = l)) + scale_colour_manual(values = c(Control = CTRL, Flooding = FLOOD)) + scale_fill_manual(values = c(Control = "white", Flooding = FLOOD)) +
    scale_x_continuous(breaks = xpos, labels = 1:10) + scale_y_continuous(limits = c(-0.08 * top, top), expand = c(0, 0)) + labs(x = "Genotype (wild → modern)", y = ylab) + th +
    guides(shape = guide_legend(order = 1, nrow = 1, override.aes = list(fill = "white", colour = INK)),
           colour = guide_legend(order = 2, nrow = 1, override.aes = list(shape = 22)), fill = guide_legend(order = 2, nrow = 1, override.aes = list(shape = 22))) +
    theme(axis.ticks.x = element_blank(), legend.position = c(0.0, 1.03), legend.justification = c(0, 1), legend.box = "horizontal", legend.box.just = "left", legend.text.align = 0,
          legend.text = element_text(size = FS, margin = margin(l = -1, r = 3))) }

by_class <- function(y, se, ylab, text = NULL, right = TRUE, ymax = NULL, fit = TRUE) {      # genotype means against domestication class
  d <- data.frame(rank = rk, xj = rk + JIT, y = y, se = if (is.null(se)) NA_real_ else se, Class = factor(CLASS_OF[ORDER], CLASSES)); s <- spear(y)
  top <- if (is.null(ymax)) max(y + ifelse(is.na(d$se), 0, d$se), na.rm = TRUE) * 1.3 else ymax; if (is.null(text)) text <- sprintf("ρ = %+.2f, %s", s["rho"], fmt_p(s["P"]))
  p <- ggplot(d, aes(xj, y)); if (fit) p <- p + geom_smooth(aes(rank, y), method = "lm", se = FALSE, colour = LINE, linewidth = 0.45, formula = y ~ x, fullrange = TRUE)
  if (!is.null(se)) p <- p + geom_linerange(aes(ymin = y - se, ymax = y + se), colour = MUTED, linewidth = 0.3)
  p + geom_point(aes(fill = Class), shape = 21, colour = "white", size = 1.9, stroke = 0.3, show.legend = FALSE) + scale_fill_manual(values = CLASS_COL) +
    annotate("text", x = if (right) 6.3 else -0.3, y = top, hjust = if (right) 1 else 0, vjust = 1, size = TS, lineheight = 1, label = text) +
    scale_x_continuous(breaks = 0:6, labels = unname(ABBR)) + coord_cartesian(xlim = c(-0.3, 6.3), ylim = c(0, top)) + labs(x = "Domestication class (wild → modern)", y = ylab) + th }

LV <- c("Control", "Flooding", "Dual stress")
regimes <- function(s0, s1, s2, ylab, ymax, legend = TRUE, stat = NULL) {
  if (is.null(stat)) stat <- ""      # control, flooding and dual stress per genotype
  sp <- rbind(cbind(transform(s0, x = x - 0.2), Regime = LV[1]), cbind(s1, Regime = LV[2]), cbind(transform(s2, x = x + 0.2), Regime = LV[3])); sp$Regime <- factor(sp$Regime, LV); ok <- !is.na(s2$mean)
  ggplot(sp, aes(x, mean)) + annotate("segment", x = xpos - 0.2, xend = xpos, y = s0$mean, yend = s1$mean, colour = "#C9D3DB", linewidth = 0.4) +
    annotate("segment", x = xpos[ok], xend = xpos[ok] + 0.2, y = s1$mean[ok], yend = s2$mean[ok], colour = "#C9D3DB", linewidth = 0.4) +
    geom_linerange(aes(ymin = mean - se, ymax = mean + se, colour = Regime), linewidth = 0.3, show.legend = FALSE, na.rm = TRUE) +
    geom_point(aes(colour = Regime, fill = Regime), shape = 21, size = 1.5, stroke = 0.5, na.rm = TRUE) +
    annotate("tile", x = strip$x, y = -0.055 * ymax, width = 1, height = 0.035 * ymax, fill = strip$col) +
    annotate("text", x = max(xpos) + 0.4, y = ymax * (if (legend) 0.875 else 0.99), hjust = 1, vjust = 1, size = TS, lineheight = 1, label = stat) +
    scale_colour_manual(values = setNames(c(CTRL, FLOOD, DUAL), LV)) + scale_fill_manual(values = setNames(c("white", FLOOD, DUAL), LV)) +
    scale_x_continuous(breaks = xpos, labels = 1:10) + scale_y_continuous(limits = c(-0.08 * ymax, ymax), expand = c(0, 0), breaks = scales::breaks_pretty(5)(c(0, ymax * 0.9))) +
    labs(x = "Genotype (wild → modern)", y = ylab) + th + theme(axis.ticks.x = element_blank(), legend.position = if (legend) c(0.0, 1.04) else "none", legend.justification = c(0, 1), legend.direction = "horizontal",
                                              legend.text = element_text(size = FS, margin = margin(l = -1, r = 3)), legend.spacing.x = unit(0, "mm")) }

load_marker <- function(m) { D <- as.matrix(read.csv(sprintf("fig_data/bray_genus_%s.csv", m), row.names = 1, check.names = FALSE)); meta <- read.csv(sprintf("fig_data/meta_%s.csv", m))
  k <- meta$reads >= MIN_READS; list(D = D[k, k], meta = meta[k, ]) }
displacement <- function(m) { L <- load_marker(m); D2 <- L$D^2; meta <- L$meta      # distance between non-flooded and flooded centroids per genotype
  sapply(ORDER, function(g) { a <- which(meta$Genotype == g & meta$Flooding == "Drained"); b <- which(meta$Genotype == g & meta$Flooding == "Flooded")
    sqrt(max(mean(D2[a, b]) - 0.5 * sum(D2[a, a]) / length(a)^2 - 0.5 * sum(D2[b, b]) / length(b)^2, 0)) }) }
class_test <- function(D, meta, nperm = 999, seed = 5) { set.seed(seed); G <- gower(D); obs <- r2_terms(G, list(c = dummies(meta$Class)))["c"]      # class labels permuted among genotypes
  ug <- unique(meta$Genotype); cls <- meta$Class[match(ug, meta$Genotype)]
  cnt <- sum(replicate(nperm, r2_terms(G, list(c = dummies(setNames(sample(cls), ug)[meta$Genotype])))["c"] >= obs)); c(R2 = unname(obs), P = (1 + cnt) / (nperm + 1)) }
al <- function(m, trt) { a <- read.csv(sprintf("fig_data/alpha_%s.csv", m)); a <- a[a$Treatment == trt, ]
  data.frame(x = xpos, mean = as.numeric(tapply(a$richness, a$Genotype, mean)[ORDER]), se = as.numeric(tapply(a$richness, a$Genotype, function(v) sd(v) / sqrt(length(v)))[ORDER])) }
class_key <- function() { labs_ <- paste0(CLASSES, " (", ABBR, ")")
  key <- ggplot(data.frame(x = seq_along(CLASSES), lab = factor(labs_, labs_))) + geom_point(aes(x, 1, colour = lab), shape = 15, size = 2) + scale_colour_manual(values = setNames(unname(CLASS_COL), labs_)) +
    guides(colour = guide_legend(ncol = 4)) + theme_void(base_size = FS) + theme(legend.position = "bottom", legend.title = element_blank(), legend.text = element_text(size = FS, colour = INK), legend.key.size = unit(3, "mm"))
  gk <- ggplotGrob(key); wrap_elements(full = gk$grobs[[which(sapply(gk$grobs, function(g) g$name) == "guide-box")[1]]]) }
