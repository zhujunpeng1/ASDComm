# Draw manuscript panels from saved R plot objects and input tables.

draw_result <- function(workspace, out, number, draw) {
  plot <- new.env(parent = environment(draw_result))
  plot$ROOT <- file.path(workspace, "正文结果可视化_汉化版_20261103")
  plot$OUT <- file.path(out, "figures")
  dir.create(plot$OUT, recursive = TRUE, showWarnings = FALSE)
  init <- quote({
    try(Sys.setlocale("LC_CTYPE", "English_United States.utf8"), silent = TRUE)
    suppressPackageStartupMessages({
      library(ggplot2)
      library(ggraph)
      library(ggtext)
      library(patchwork)
      library(grid)
      library(ragg)
    })
    FONT <- "Arial"
    HAN <- FONT
    translate <- function(label) {
      if (!is.character(label)) return(label)
      label[label == "all"] <- "Pooled"
      label[label == "Communication strength"] <- "Communication score"
      label[label == "Strength change (ASD − Control)"] <- "Score change (ASD − Control)"
      label[label == "Absolute difference in strength"] <- "Absolute score difference"
      gsub(" <=> ", " ↔ ", label, fixed = TRUE)
    }
    translate_grob <- function(g) {
      if (inherits(g, "text")) {
        g$label <- translate(g$label)
        g$gp$fontfamily <- FONT
      }
      if (!is.null(g$grobs)) g$grobs <- lapply(g$grobs, translate_grob)
      if (length(g$children)) {
        for (i in seq_along(g$children)) g$children[[i]] <- translate_grob(g$children[[i]])
      }
      g
    }
    apply_fonts <- translate_grob
    base_mixed <- function(x, y, s, cex = 1, font = 1, col = "black", xpd = NA) {
      graphics::text(x, y, translate(s), family = FONT, cex = cex, font = font, col = col,
        xpd = xpd)
    }
    sections <- sort(list.dirs(ROOT, recursive = FALSE, full.names = FALSE))
    sections <- grep("^结果[1-5]_", sections, value = TRUE)
    dirs <- rep(OUT, length(sections))

    SCALE <- 1
    cm <- function(x) unit(x * SCALE, "cm")
    theme_print <- function() theme(text = element_text(family = FONT, size = 7 * SCALE), plot.title = element_text(size = 8.5 *
      SCALE, face = "bold"), strip.text = element_text(size = 8.5 * SCALE, face = "bold",
      margin = margin(2, 1, 2, 1)), axis.title = element_text(size = 7 * SCALE), axis.text = element_text(size = 6 *
      SCALE), legend.title = element_text(size = 7 * SCALE), legend.text = element_text(size = 6 *
      SCALE), legend.key.size = unit(3 * SCALE, "mm"), legend.spacing.x = unit(1 * SCALE,
      "mm"), plot.margin = margin(3, 4, 3, 4) * SCALE)
    get_input <- function(i, name) readRDS(file.path(ROOT, sections[i], "输入", paste0(name,
      ".rds")))
    plot_pdf <- function(i, name, w, h, draw) {
      file <- file.path(dirs[i], paste0(name, ".pdf"))
      cairo_pdf(file, width = w * SCALE/2.54, height = h * SCALE/2.54, family = FONT, pointsize = 8)
      on.exit(dev.off())
      draw()
    }
    normalize_grid <- function(g, role = "", dense = FALSE, custom = FALSE) {
      # Rich-text grobs already include text dimensions in their bounds.
      if (inherits(g, "richtext_grob")) return(g)
      name <- if (is.null(g$name)) "" else g$name
      if (inherits(g, "text")) {
        label <- as.character(g$label)
        size <- if (grepl("strip-[lr]|strip.text.y", role)) 5.5 else if (grepl("plot.title|strip",
          role)) 8.5 else if (grepl("axis.title|xlab|ylab|guide.title|legend.title", role)) 7 else if (grepl("guide|legend",
          role)) 6 else if (grepl("axis-", role)) if (dense) 5 else 6 else if (custom &&
          !is.null(g$gp$fontsize)) pmin(8.5, pmax(5, g$gp$fontsize * 0.46)) else if (dense) 5 else 6
        if (custom && grepl("Score change direction|Direction agreement", paste(label, collapse = " "))) size <- 8.5
        g$gp$fontsize <- size * SCALE
        g$gp$fontfamily <- FONT
      }
      if (length(g$grobs)) {
        for (i in seq_along(g$grobs)) {
          tag <- if (!is.null(g$layout$name)) g$layout$name[i] else ""
          g$grobs[[i]] <- normalize_grid(g$grobs[[i]], paste(role, tag), dense, custom)
        }
      }
      if (length(g$children)) for (i in seq_along(g$children)) g$children[[i]] <- normalize_grid(g$children[[i]],
        paste(role, name), dense, custom)
      g
    }
    styled <- function(p, dense = FALSE) {
      if (!inherits(p, "ggplot")) return(p)
      if (inherits(p, "patchwork")) p$patches$plots <- lapply(p$patches$plots, styled, dense = dense)
      resolved <- ggplot2::theme_get() + p$theme
      th <- theme_print()
      if (dense) th$axis.text$size <- 5 * SCALE
      th$axis.text.x <- element_text(size = th$axis.text$size)
      th$axis.text.y <- element_text(size = th$axis.text$size)
      th$axis.title.x <- element_text(size = 7 * SCALE)
      th$axis.title.y <- element_text(size = 7 * SCALE)
      for (key in names(th)) {
        if (inherits(tryCatch(ggplot2::calc_element(key, resolved), error = function(e) NULL),
          "element_blank")) th[[key]] <- NULL
      }
      p <- p + th
      for (i in seq_along(p$layers)) {
        layer <- p$layers[[i]]
        if (inherits(layer$geom, c("GeomText", "GeomLabel", "GeomTextRepel", "GeomLabelRepel")) &&
          is.null(layer$mapping$size)) {
          layer$aes_params$size <- (if (dense) 5 else 6) * SCALE/ggplot2::.pt
        }
      }
      p
    }
    make_grob <- function(p, dense = FALSE, custom = FALSE) {
      p <- styled(p, dense)
      g <- if (inherits(p, "patchwork")) patchworkGrob(p) else if (inherits(p, "ggplot")) ggplotGrob(p) else p
      apply_fonts(normalize_grid(translate_grob(g), dense = dense, custom = custom))
    }
    draw_part <- function(p, x, y, w, h, dense = FALSE, custom = FALSE) {
      pushViewport(viewport(x = cm(x), y = cm(y), width = cm(w), height = cm(h), just = c("left",
        "top")))
      grid.draw(make_grob(p, dense, custom))
      popViewport()
    }
    single <- function(i, n, w, h, p, dense = FALSE, custom = FALSE) plot_pdf(i, n, w, h, function() {
      grid.newpage()
      draw_part(p, 0, h, w, h, dense, custom)
    })
  })
  eval(init, envir = plot)
  old_devices <- as.integer(grDevices::dev.list())
  on.exit({
    created <- setdiff(as.integer(grDevices::dev.list()), old_devices)
    for (device in created) grDevices::dev.off(device)
  }, add = TRUE)
  eval(draw, envir = plot)
  invisible(plot$OUT)
}
