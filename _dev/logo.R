# Hex logo for simultaneous. Run from the package root:
#   Rscript _dev/logo.R
# Writes man/figures/logo.png.
#
# The hexagon reproduces the geometry of the fwb and arg logos exactly
# (measured from their 1000 x 1000 PNGs): a pointy-top hexagon with
# circumradius 425.5 px centered at (500.5, 496.5), filled with the main color
# and rounded by 9.5 px, on a copy in a light tint of it rounded by 60.5 px.
#
# The graphic is a regression line with a pointwise confidence band and a
# wider simultaneous band. The bands have the hourglass shape of the bands of
# a simple linear regression, but the simultaneous band is widened beyond the
# true sup-t width (about 1.3 times the pointwise width here) so that the two
# are easy to tell apart at small sizes.
#
# The name is set in Futura Bold, a macOS system font, so the logo renders as
# intended only where it is installed.

fill_col <- "#E23D80"

# The border is the fill mixed with white, as in the fwb and arg logos
mix_white <- function(col, w) {
  rgb_col <- grDevices::col2rgb(col) / 255
  grDevices::rgb(t(rgb_col + (1 - rgb_col) * w))
}

border_col <- mix_white(fill_col, .7)

# Hexagon geometry, in pixels with y increasing upward
size <- 1000
center <- c(500.5, size - 496.5)
r_hex <- 425.5
angles <- (90 + 60 * 0:5) * pi / 180
hex_x <- center[1] + r_hex * cos(angles)
hex_y <- center[2] + r_hex * sin(angles)

# A stroke of width 2 * rho with round joins around a filled polygon is the
# polygon rounded by rho. One lwd is 1/96 inch, and the device below has 72
# pixels per inch.
px_to_lwd <- function(px) {px * 96 / 72}

# The regression line and the standard errors of the fitted values along a
# grid, for a simple linear regression with 8 equally spaced observations
x_obs <- seq(0, 1, length.out = 8)
X <- cbind(1, x_obs)
V <- .03 * solve(crossprod(X))

x_grid <- seq(0, 1, length.out = 100)
G <- cbind(1, x_grid)
fitted <- drop(G %*% c(.2, .3))
se <- sqrt(rowSums((G %*% V) * G))

# Half-widths of the bands: the pointwise 95% band with 6 residual degrees of
# freedom, and the simultaneous band `sim_ratio` times as wide
sim_ratio <- 1.65
half_pt <- qt(.975, 6) * se
half_sim <- sim_ratio * half_pt

# Plot region of the graphic, in pixels with y increasing upward. It extends
# past the hexagon on both sides, and the graphic is clipped to the hexagon
# before rounding, which leaves a thin rim of the fill color inside the
# border.
plot_x <- c(60, 940)
plot_y <- size - c(825, 410)

to_px_x <- function(x) {plot_x[1] + x * diff(plot_x)}

y_range <- range(fitted - half_sim, fitted + half_sim)
to_px_y <- function(y) {plot_y[1] + (y - y_range[1]) / diff(y_range) * diff(plot_y)}

band_polygon <- function(half, col) {
  grid::grid.polygon(x = to_px_x(c(x_grid, rev(x_grid))),
                     y = to_px_y(c(fitted - half, rev(fitted + half))),
                     default.units = "native",
                     gp = grid::gpar(fill = col, col = NA))
}

# Draws the logo into `file`, with the name in font `family` (a family name,
# or a variant registered with systemfonts::register_variant()) centered
# `name_y` pixels from the top and scaled to `name_width` pixels wide
draw_logo <- function(file, family = "Futura", fontface = "bold",
                      name_y = 340, name_width = 690) {
  ragg::agg_png(file, width = size, height = size,
                res = 72, background = "transparent")
  on.exit(grDevices::dev.off(), add = TRUE)

  grid::pushViewport(grid::viewport(xscale = c(0, size), yscale = c(0, size)))

  # Border, then fill
  grid::grid.polygon(hex_x, hex_y, default.units = "native",
                     gp = grid::gpar(fill = border_col, col = border_col,
                                     lwd = px_to_lwd(2 * 60.5), linejoin = "round"))

  grid::grid.polygon(hex_x, hex_y, default.units = "native",
                     gp = grid::gpar(fill = fill_col, col = fill_col,
                                     lwd = px_to_lwd(2 * 9.5), linejoin = "round"))

  # Simultaneous band, pointwise band, and the line, clipped to the hexagon
  grid::pushViewport(grid::viewport(
    xscale = c(0, size), yscale = c(0, size),
    clip = grid::polygonGrob(hex_x, hex_y, default.units = "native")
  ))

  band_polygon(half_sim, grDevices::adjustcolor("white", alpha.f = .3))
  band_polygon(half_pt, grDevices::adjustcolor("white", alpha.f = .6))

  grid::grid.lines(x = to_px_x(x_grid), y = to_px_y(fitted),
                   default.units = "native",
                   gp = grid::gpar(col = "white", lwd = px_to_lwd(16)))

  grid::popViewport()

  # The name, scaled to a fixed width
  name_gp <- grid::gpar(col = "white", fontfamily = family,
                        fontface = fontface, fontsize = 100)

  width_100 <- grid::textGrob("simultaneous", gp = name_gp) |>
    grid::grobWidth() |>
    grid::convertWidth("native", valueOnly = TRUE)

  name_gp$fontsize <- 100 * name_width / width_100

  grid::grid.text("simultaneous", x = center[1], y = size - name_y,
                  default.units = "native", gp = name_gp)

  grid::popViewport()

  invisible(file)
}

# Loading only the definitions above (e.g., to preview fonts) is done by
# setting options(simultaneous.logo.load_only = TRUE) before sourcing
if (!isTRUE(getOption("simultaneous.logo.load_only"))) {
  draw_logo("man/figures/logo.png")
}
