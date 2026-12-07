###############################################################################
# Plotting helpers for the PHDS 2026 fertility simulation labs
# Daniel Ciganda and Facundo Morini
###############################################################################

# Create alpha-transparent colors.
alpha <- function(col, alpha) {
  rgb(t(col2rgb(col) / 255), alpha = alpha)
}

plot_asfr <- function(dat, pch = 19, cex = 1.3, alpha = 0.7,
                      margin_y = 0.05, margin_x = 0.04,
                      each_x = 2, each_y = 0.02,
                      x_coord = 37, y_coord = 0.5) {
  col <- rgb(131 / 255, 75 / 255, 159 / 255)

  draw_grid <- function(x_coords, y_coords) {
    for (i in seq_along(x_coords)) {
      segments(x0 = x_coords[i], x1 = x_coords[i],
               y0 = min(y_coords), y1 = max(y_coords),
               col = alpha(rgb(0, 0, 0), 0.1))
    }
    for (i in seq_along(y_coords)) {
      segments(x0 = min(x_coords), x1 = max(x_coords),
               y0 = y_coords[i], y1 = y_coords[i],
               col = alpha(rgb(0, 0, 0), 0.1))
    }
  }

  add_empty_plot_with_grid <- function(x_data, y_data, x_label_text, y_label_text) {
    xmargin <- (max(x_data, na.rm = TRUE) - min(x_data, na.rm = TRUE)) * margin_x
    ymargin <- (max(y_data, na.rm = TRUE) - min(y_data, na.rm = TRUE)) * margin_y + 0.025

    new_x <- round(seq(min(x_data, na.rm = TRUE) - xmargin,
                       max(x_data, na.rm = TRUE) + xmargin,
                       by = each_x), 0)
    new_y <- round(seq(0,
                       max(y_data, na.rm = TRUE) + ymargin,
                       by = each_y), 2)

    plot(x_data, y_data, xlab = x_label_text, ylab = y_label_text,
         xlim = c(min(new_x), max(new_x)),
         ylim = c(min(new_y), max(new_y)),
         type = "n", bty = "n", axes = FALSE)

    axis(side = 1, at = round(new_x, 0))
    axis(side = 2, at = round(new_y, 1))
    draw_grid(new_x, new_y)
    par(new = TRUE)
  }

  par(bg = "white")
  add_empty_plot_with_grid(x_data = dat$age, y_data = dat$fx,
                           x_label_text = "Age",
                           y_label_text = "f(x)")

  axis(side = 2, at = seq(min(dat$fx), max(dat$fx), by = 0.1))
  points(dat$age, dat$fx, pch = pch, col = alpha(col, alpha), cex = cex)

  op <- par(family = "sans")
  legend(x_coord, y_coord,
         legend = paste0("Age-specific \n fertility rates \n Hutterite cohort"),
         lwd = 1, col = alpha(col, alpha), lty = 0,
         pch = 16, cex = 1.2, bty = "n",
         y.intersp = 0.8, x.intersp = 0.5)
  par(op)
}

plot_hst <- function(dat, ylim, n, legend = FALSE) {
  plot(dat$edad, dat$id, type = "n", xlim = c(0, 60), ylim = ylim,
       xlab = "Age", ylab = "", axes = FALSE)

  axis(1)

  unique_parities <- sort(unique(dat$paridad))
  color_gradient <- colorRampPalette(c("orange", "red"))
  colors <- color_gradient(length(unique_parities))

  for (i in 1:n) {
    segments(10, i, 50, i, col = "black")
  }

  points(dat$edad, dat$id,
         col = colors[match(dat$paridad, unique_parities)],
         pch = 19, cex = 1)

  if (legend) {
    legend_colors <- rev(color_gradient(100))

    legend_x <- par("usr")[2] * 0.85
    legend_y <- par("usr")[4] * 0.8
    legend_width <- par("usr")[2] * 0.02
    legend_height <- par("usr")[4] * 0.25

    rasterImage(as.raster(matrix(legend_colors, ncol = 1)),
                legend_x, legend_y - legend_height,
                legend_x + legend_width, legend_y,
                interpolate = TRUE)
    rect(legend_x, legend_y - legend_height,
         legend_x + legend_width, legend_y)

    text(legend_x + 0.55, legend_y + legend_height * 0.3,
         "Parity", pos = 1, cex = 0.95)
    text(legend_x + legend_width * 1.2, legend_y,
         max(unique_parities), pos = 4, cex = 0.85)
    text(legend_x + legend_width * 1.2, legend_y - legend_height,
         min(unique_parities), pos = 4, cex = 0.85)
    text(legend_x + legend_width * 1.2, legend_y - legend_height / 2,
         round(mean(range(unique_parities))), pos = 4, cex = 0.85)
  }
}

plot_cum_fec <- function(dat, margin_y = 0.25, each_x = 2, each_y = 0.1,
                         alpha = 0.7) {
  col <- rgb(131 / 255, 75 / 255, 159 / 255)

  draw_grid <- function(x_coords, y_coords) {
    for (i in seq_along(x_coords)) {
      segments(x0 = x_coords[i], x1 = x_coords[i],
               y0 = min(y_coords), y1 = max(y_coords),
               col = alpha(rgb(0, 0, 0), 0.1))
    }
    for (i in seq_along(y_coords)) {
      segments(x0 = min(x_coords), x1 = max(x_coords),
               y0 = y_coords[i], y1 = y_coords[i],
               col = alpha(rgb(0, 0, 0), 0.1))
    }
  }

  new_x <- seq(0, 60, by = each_x)
  max_y <- max(dat$cum_fec, na.rm = TRUE) + margin_y
  new_y <- seq(0, max_y, by = each_y)

  par(bg = "white")
  plot(dat$edad, dat$cum_fec, xlab = "Age", ylab = "Cumulative fertility",
       xlim = c(0, 60), ylim = c(0, max_y),
       type = "n", bty = "n", axes = FALSE)

  axis(side = 1, at = new_x)
  axis(side = 2, at = new_y)
  draw_grid(new_x, new_y)
  par(new = TRUE)
  points(dat$edad, dat$cum_fec, pch = 19, col = alpha(col, alpha), cex = 1)
}

cohort_size <- function(dat) {
  n <- attr(dat, "n_cohort", exact = TRUE)
  if (!is.null(n) && is.finite(n)) {
    return(as.numeric(n))
  }
  max(dat$id, na.rm = TRUE)
}

asfr_from_histories <- function(dat, ages = 10:50) {
  n <- cohort_size(dat)
  if (n == 0 || !is.finite(n) || nrow(dat) == 0) {
    return(setNames(rep(0, length(ages)), ages))
  }
  table(factor(floor(dat$edad), levels = ages)) / n
}

plot_fx <- function(dat, points = FALSE, lines = FALSE, return_fx = FALSE,
                    ages = 10:50, xlab = "Age", ylab = "f(x)", ...) {
  fx <- asfr_from_histories(dat, ages = ages)

  if (points) {
    points(ages, fx, ...)
  } else if (lines) {
    lines(ages, fx, ...)
  } else {
    plot(ages, fx, xlab = xlab, ylab = ylab, ...)
  }

  if (return_fx) {
    return(fx)
  }

  tfr <- sum(fx)
  cat(paste("TFR:", tfr), "\n")
  return(tfr)
}

add_legend <- function(vals, colors) {
  legend_text <- sprintf("%.2f", vals)
  legend("topright", legend = legend_text, col = colors, lty = 1, cex = 0.8)
}

plot_fx_hfd <- function(dat, cohorts, type, legend = TRUE, save = FALSE) {
  dat_original <- dat

  dat$Age[dat$Age == "12-"] <- "12"
  dat$Age[dat$Age == "55+"] <- "55"
  dat[, 2] <- as.numeric(dat[, 2])
  dat <- dat[dat$Cohort %in% cohorts, c(1, 2, 3)]
  names(dat) <- c("Cohort", "Age", "fx")
  dat$fx[dat$fx == "."] <- "0"
  dat$fx <- as.numeric(dat$fx)

  plot.new()
  plot.window(xlim = range(dat$Age), ylim = range(dat$fx))

  cohorts_numeric <- as.numeric(as.character(dat$Cohort))
  min_cohort <- min(cohorts_numeric)
  max_cohort <- max(cohorts_numeric)
  cohort_values <- unique(dat$Cohort)
  cohort_colors <- colorRampPalette(c("orange", "red"))(length(cohort_values))

  for (i in seq_along(cohort_values)) {
    cohort <- cohort_values[i]
    cohort_data <- dat[dat$Cohort == cohort, ]
    if (type == "points") {
      points(cohort_data$Age, cohort_data$fx,
             col = cohort_colors[i], pch = 16, cex = 1)
    } else {
      lines(cohort_data$Age, cohort_data$fx, col = cohort_colors[i])
    }
  }

  axis(1)
  axis(2)
  title(xlab = "Age", ylab = "f(x)")
  box()

  if (legend) {
    if (length(cohort_values) == 1) {
      legend("topright", legend = cohort_values,
             col = cohort_colors,
             pch = if (type == "points") 16 else NULL,
             lty = if (type != "points") 1 else NULL,
             title = "Cohort", cex = 0.9, bty = "n")
    } else {
      legend_image <- as.raster(matrix(rev(cohort_colors), ncol = 1))
      rasterImage(legend_image,
                  xleft = par("usr")[2] * 0.75,
                  ybottom = par("usr")[4] * 0.4,
                  xright = par("usr")[2] * 0.7725,
                  ytop = par("usr")[4] * 0.8)
      text(x = par("usr")[2] * 0.80, y = par("usr")[4] * 0.79,
           labels = max_cohort)
      text(x = par("usr")[2] * 0.80, y = par("usr")[4] * 0.41,
           labels = min_cohort)
      text(x = par("usr")[2] * 0.77, y = par("usr")[4] * 0.84,
           labels = "Cohort", adj = 0.5)
    }
  }

  if (save) {
    pdf(file.path("..", "..", "..", "imagenes", "asfr.pdf"), width = 6, height = 6)
    par(bg = "transparent")
    plot_fx_hfd(dat_original, cohorts, type, legend = legend)
    dev.off()
  }
}
