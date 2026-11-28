# Hex logo for ggsprings, drawn with ggsprings itself.
# Draft variants: A = regression, B = centroid, C = single spring.
# The hex has a transparent background outside the hexagon (for dark mode).

library(ggplot2)
library(ggsprings)

# drafts go in dev/; the chosen one is copied to man/figures/logo.png (only one logo.* there!)
out_dir <- Sys.getenv("LOGO_OUT", "dev")

# ---- hexagon geometry (pointy-top, as in hexSticker) -----------------------
hex <- function(r = 1, x0 = 0, y0 = 0) {
  a <- seq(30, 330, by = 60) * pi / 180 + pi / 3
  data.frame(x = x0 + r * cos(a), y = y0 + r * sin(a))
}
hx <- hex(1)

pal <- list(
  fill   = "#1F3B5C",   # dark navy hex
  border = "#E8A33D",   # amber border
  spring = "#9CC9F2",   # light blue springs
  point  = "#F2545B",   # red points
  line   = "#FFFFFF",   # white rod / line
  text   = "#FFFFFF"
)

# Font for the name: a soft, bold serif suggests "springiness".
# (Uses system fonts, so save with ragg; see save_logo() below.)
logo_font <- list(family = "Cooper Black", face = "plain", size = 7.4)

hex_base <- function(name_y = -0.47, name_size = logo_font$size,
                     family = logo_font$family, face = logo_font$face) {
  list(
    geom_polygon(data = hx, aes(x, y), fill = pal$fill, colour = pal$border,
                 linewidth = 2.2, inherit.aes = FALSE),
    annotate("text", x = 0, y = name_y, label = "ggsprings", colour = pal$text,
             size = name_size, fontface = face, family = family),
    coord_equal(xlim = c(-0.93, 0.93), ylim = c(-1.07, 1.07), expand = FALSE),
    theme_void(),
    theme(plot.background = element_rect(fill = "transparent", colour = NA),
          panel.background = element_rect(fill = "transparent", colour = NA))
  )
}

# ---- A: regression line with residual springs --------------------------------
set.seed(7)
xa <- seq(-0.5, 0.5, length.out = 6)
ya <- 0.12 + 0.45 * xa + c(0.24, -0.20, 0.16, -0.26, 0.22, -0.14)
fa <- unname(fitted(lm(ya ~ xa)))
dA <- data.frame(x = xa, y = ya, yend = fa)
logo_A <- ggplot() +
  hex_base() +
  annotate("segment", x = -0.66, xend = 0.66,
           y = coef(lm(ya ~ xa))[1] - 0.66 * coef(lm(ya ~ xa))[2],
           yend = coef(lm(ya ~ xa))[1] + 0.66 * coef(lm(ya ~ xa))[2],
           colour = pal$line, linewidth = 1.6, lineend = "round") +
  geom_spring(data = dA, aes(x, y, xend = x, yend = yend),
              colour = pal$spring, diameter = 2.2, coils = 6, linewidth = 0.9) +
  geom_point(data = dA, aes(x, y), colour = pal$point, size = 4)

# ---- B: springs to the centroid -----------------------------------------------
set.seed(11)
nb <- 9
ang <- seq(0, 2 * pi, length.out = nb + 1)[-1] + runif(nb, -0.2, 0.2)
rad <- runif(nb, 0.38, 0.62)
dB <- data.frame(x = rad * cos(ang), y = 0.16 + 0.72 * rad * sin(ang))
cB <- colMeans(dB)
logo_B <- ggplot() +
  hex_base() +
  geom_spring(data = dB, aes(x, y, xend = cB[1], yend = cB[2]),
              colour = pal$spring, diameter = 2.2, coils = 7, linewidth = 0.9) +
  geom_point(data = dB, aes(x, y), colour = pal$point, size = 4) +
  annotate("point", x = cB[1], y = cB[2], shape = 22, size = 6,
           fill = pal$line, colour = pal$line)

# ---- C: a single bold spring between two points -------------------------------
dC <- data.frame(x = -0.5, y = 0.02, xend = 0.5, yend = 0.5)
logo_C <- ggplot() +
  hex_base() +
  geom_spring(data = dC, aes(x, y, xend = xend, yend = yend),
              colour = pal$spring, diameter = 5, coils = 8, linewidth = 1.6,
              shape = "coil") +
  geom_point(data = dC, aes(x, y), colour = pal$point, size = 7) +
  geom_point(data = dC, aes(xend, yend), colour = pal$point, size = 7)

# ---- save drafts -------------------------------------------------------------
# hexSticker's standard size is 2 x 2.32 in; use the same proportions
save_logo <- function(p, file) {
  ggsave(file, p, width = 2, height = 2.32, dpi = 300, bg = "transparent",
         device = ragg::agg_png)
}
save_logo(logo_A, file.path(out_dir, "logo-A.png"))
save_logo(logo_B, file.path(out_dir, "logo-B.png"))
save_logo(logo_C, file.path(out_dir, "logo-C.png"))

# ---- the chosen logo (2026-11-28): A, regression, in Cooper Black ------------
# Run from the package root. Then pkgdown::build_favicons(overwrite = TRUE).
logo_file <- Sys.getenv("LOGO_FINAL", "man/figures/logo.png")
save_logo(logo_A, logo_file)
