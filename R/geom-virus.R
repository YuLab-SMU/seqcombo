##' Virus glyph layer
##'
##' Draw a virus as a capsule whose bands are the gene segments. The layer
##' reads `x`, `y` and `segment_color` (a list-column, one colour vector per
##' virus) from the data, plus the optional `segment_name`, `virus_size`,
##' `label` and `label_position` columns. Because every virus is drawn by the
##' same layer, ordinary ggplot2 aesthetics, scales, legends and facets work as
##' they do for any other geom.
##'
##' The glyph is drawn in units of the shorter side of the panel, so a virus
##' keeps its shape when the figure is resized and stays the same in a flipped
##' or reversed coordinate system. Labels are drawn by [geom_virus_label()],
##' which [geom_virus()] adds for you; a composed plot such as [hybrid_plot()]
##' draws that layer last so links pass behind the text.
##'
##' The glyph metrics (`rx`, `ry`) and label anchors computed by
##' [virus_metrics()] are used when present; otherwise they are derived from
##' the panel range, so the layer also works on its own
##' (`ggplot(g) + geom_virus()`). `virus_metrics()` also records a screen
##' radius used by [geom_virus_edge()] and the other link geoms, which trim
##' links while the panel is drawn so they end on the capsule.
##'
##' @param mapping aesthetic mapping, default is `NULL`; the glyph columns are
##'   added automatically from the data
##' @param data data to plot, default is `NULL` (the plot data)
##' @param ... additional parameters passed to the layer
##' @param v_shape one of `ellipse` or `hexagon`
##' @param asp vertical stretch of the glyph; `asp > 1` gives a taller glyph,
##'   `asp < 1` a flatter one
##' @param g_height height of the gene-segment region relative to the glyph
##' @param g_width width of the gene-segment region relative to the glyph
##' @param band_height fill fraction of each band, leaving a gap between bands
##' @param show_segment_label whether to draw segment names inside the bands
##' @param segment_text_size,segment_text_color appearance of segment labels
##' @param segment_text_colour alias of `segment_text_color`
##' @param label_size,label_colour appearance of virus labels
##' @param label_color alias of `label_colour`
##' @param label_halo colour of the halo drawn around each label, so the text
##'   stays readable where it crosses a link or a band; `NA` for plain text
##' @param label_avoid whether labels may move to another side of the capsule
##'   to avoid the panel edge, other labels and other capsules; `FALSE` uses
##'   `label_position` as given
##' @param parse whether to parse virus labels as plotmath, or `"emoji"` to
##'   translate them with \pkg{emojifont}
##' @param draw_label whether to add the label layer; set to `FALSE` when the
##'   caller adds [geom_virus_label()] itself, after the edge layer
##' @param show.legend whether to show a legend for this layer
##' @param inherit.aes whether to inherit the plot aesthetics
##' @return a ggplot2 layer
##' @importFrom yulab.utils get_fun_from_pkg
##' @export
##' @examples
##' data <- example_seqcombo_data("genotype")
##' ggplot2::ggplot(data$virus_info, ggplot2::aes(x, y)) +
##'     geom_virus()
##' @author Guangchuang Yu
geom_virus <- function(mapping = NULL, data = NULL, ...,
                       v_shape = c("ellipse", "hexagon"), asp = 1,
                       g_height = 0.65, g_width = 0.65, band_height = 0.68,
                       show_segment_label = FALSE,
                       segment_text_size = 2.5,
                       segment_text_color = "black",
                       label_size = 3.88, label_colour = "black",
                       label_halo = "white", label_avoid = TRUE,
                       parse = FALSE, draw_label = TRUE,
                       show.legend = NA, inherit.aes = TRUE,
                       label_color = NULL, segment_text_colour = NULL) {
    v_shape <- match.arg(v_shape)
    label_colour <- resolve_colour_spelling(label_colour, label_color,
                                            "label_colour", "label_color", "black")
    segment_text_color <- resolve_colour_spelling(
        segment_text_colour, segment_text_color,
        "segment_text_colour", "segment_text_color", "black"
    )
    structure(
        list(
            mapping = mapping,
            data = data,
            params = list(
                v_shape = v_shape,
                asp = asp,
                g_height = g_height,
                g_width = g_width,
                band_height = band_height,
                show_segment_label = show_segment_label,
                segment_text_size = segment_text_size,
                segment_text_colour = segment_text_color,
                label_size = label_size,
                label_colour = label_colour,
                label_halo = label_halo,
                label_avoid = label_avoid,
                parse = parse,
                draw_label = draw_label,
                ...
            ),
            show.legend = show.legend,
            inherit.aes = inherit.aes
        ),
        class = "layer_virus"
    )
}


##' Virus labels
##'
##' The label half of [geom_virus()]: one text label per virus, placed just
##' outside the glyph. [geom_virus()] adds this layer itself; use it directly
##' when the labels must be drawn after another layer, for example on top of
##' reassortment links.
##'
##' @inheritParams geom_virus
##' @return a ggplot2 layer
##' @export
##' @examples
##' data <- example_seqcombo_data("basic")
##' g <- virus_metrics(as_seqcombo_graph(data))
##' ggplot2::ggplot(g, layout = ggtangle::layout_xy) +
##'     geom_virus(draw_label = FALSE) +
##'     geom_virus_label()
##' @author Guangchuang Yu
geom_virus_label <- function(mapping = NULL, data = NULL, ...,
                             v_shape = c("ellipse", "hexagon"), asp = 1,
                             label_size = 3.88, label_colour = "black",
                             label_halo = "white", label_avoid = TRUE,
                             parse = FALSE, show.legend = FALSE,
                             inherit.aes = FALSE, label_color = NULL) {
    v_shape <- match.arg(v_shape)
    label_colour <- resolve_colour_spelling(label_colour, label_color,
                                            "label_colour", "label_color", "black")
    mapping <- label_mapping(mapping,
                             if (is.null(data)) character() else colnames(data))
    if (!is.null(data) && "label" %in% colnames(data) &&
        !"label_position" %in% colnames(data)) {
        warning("'label' is present but 'label_position' is missing, so labels ",
                "are not drawn; add a 'label_position' column or build the data ",
                "with build_virus_info().", call. = FALSE)
    }
    if (isTRUE(parse) && !is.null(data) && "label" %in% colnames(data)) {
        check_plotmath(as.character(data$label))
    }
    ggplot2::layer(
        geom = GeomVirusLabel,
        stat = "identity",
        position = "identity",
        data = data,
        mapping = mapping,
        params = list(
            v_shape = v_shape,
            asp = asp,
            label_size = label_size,
            label_colour = label_colour,
            label_halo = label_halo,
            label_avoid = label_avoid,
            parse = parse,
            ...
        ),
        show.legend = show.legend,
        inherit.aes = inherit.aes
    )
}

## Fail when the layer is built, not when the figure is drawn: a plotmath
## syntax error otherwise surfaces as "<text>:1:10: unexpected symbol" from
## deep inside the grid drawing code.
check_plotmath <- function(labels) {
    labels <- labels[!is.na(labels)]
    for (label in labels) {
        ok <- tryCatch({parse(text = label); TRUE}, error = function(e) FALSE)
        if (!ok) {
            stop("label '", label, "' is not a valid plotmath expression; ",
                 "set `parse = FALSE` to draw it as text.", call. = FALSE)
        }
    }
    invisible(TRUE)
}

## ggplot2 only hands the draw functions the columns that are mapped to an
## aesthetic, so the label columns have to be mapped to be visible there.
label_mapping <- function(mapping, available) {
    out <- ggplot2::aes(x = .data$x, y = .data$y)
    for (column in c("label", "label_position", "label_hjust", "label_vjust",
                     "rx", "ry")) {
        if (column %in% available) {
            out <- utils::modifyList(out, glyph_aes(column, column))
        }
    }
    if (!is.null(mapping)) out <- utils::modifyList(out, mapping)
    out
}

glyph_aes <- function(aes_name, column) {
    expr <- rlang::expr(.data[[!!column]])
    args <- list(expr)
    names(args) <- aes_name
    do.call(ggplot2::aes, args)
}

#' @importFrom ggplot2 ggplot_add
#' @method ggplot_add layer_virus
#' @export
ggplot_add.layer_virus <- function(object, plot, object_name, ...) {
    plot_data <- if (!is.null(object$data)) object$data else plot$data
    if (is.null(plot_data) || nrow(plot_data) == 0L) {
        stop("geom_virus() requires data with `x`, `y` and `segment_color` columns.",
             call. = FALSE)
    }
    available <- colnames(plot_data)
    segment_column <- intersect(c("segment_color", "segment_colour"), available)
    if (length(segment_column) == 0L) {
        stop("geom_virus() requires a 'segment_color' column.", call. = FALSE)
    }
    if ("label" %in% available && !"label_position" %in% available) {
        warning("'label' is present but 'label_position' is missing, so labels ",
                "are not drawn; add a 'label_position' column or build the data ",
                "with build_virus_info().", call. = FALSE)
    }

    mapping <- ggplot2::aes()
    mapping <- utils::modifyList(mapping, ggplot2::aes(x = .data$x, y = .data$y))
    mapping <- utils::modifyList(
        mapping,
        glyph_aes("segment_colour", segment_column[1])
    )
    for (column in c("segment_name", "virus_size", "rx", "ry")) {
        if (column %in% available) {
            mapping <- utils::modifyList(mapping, glyph_aes(column, column))
        }
    }
    if (!is.null(object$mapping)) {
        mapping <- utils::modifyList(mapping, object$mapping)
    }

    ## The glyph is drawn in draw_panel(), so its extent is invisible to the
    ## scales. A blank layer trains the scales to include the glyph and label
    ## anchors; otherwise nodes at the panel edge are clipped.
    metrics <- add_glyph_metrics(
        plot_data,
        asp = object$params$asp,
        shape = object$params$v_shape
    )
    blank_x <- c(metrics$x - metrics$rx, metrics$x + metrics$rx)
    blank_y <- c(metrics$y - metrics$ry, metrics$y + metrics$ry)
    if (all(c("label_x", "label_y") %in% colnames(metrics))) {
        blank_x <- c(blank_x, metrics$label_x)
        blank_y <- c(blank_y, metrics$label_y)
    }
    x_pad <- diff(range(metrics$x)) * 0.02
    y_pad <- diff(range(metrics$y)) * 0.02
    if (!is.finite(x_pad) || x_pad == 0) x_pad <- 1
    if (!is.finite(y_pad) || y_pad == 0) y_pad <- 1
    blank_x <- c(blank_x, min(blank_x) - x_pad, max(blank_x) + x_pad)
    blank_y <- c(blank_y, min(blank_y) - y_pad, max(blank_y) + y_pad)
    plot <- plot + ggplot2::geom_blank(
        data = data.frame(x = blank_x, y = blank_y),
        mapping = ggplot2::aes(x = .data$x, y = .data$y),
        inherit.aes = FALSE
    )

    band_data <- build_band_data(
        metrics,
        g_height = object$params$g_height,
        g_width = object$params$g_width,
        band_height = object$params$band_height
    )

    ## The capsule is drawn first so the bands sit on top of it, as they did
    ## when one grob drew both. Keep this order: the capsule fill is
    ## semi-transparent and would otherwise tint every band.
    layer <- ggplot2::layer(
        geom = GeomVirus,
        stat = "identity",
        position = "identity",
        data = object$data,
        mapping = mapping,
        params = c(object$params, list(
            x_range = range(metrics$x), y_range = range(metrics$y)
        )),
        show.legend = object$show.legend,
        inherit.aes = object$inherit.aes
    )
    plot <- ggplot2::ggplot_add(layer, plot, object_name, ...)

    if (nrow(band_data) == 0L) {
        return(plot)
    }
    band_mapping <- ggplot2::aes(
        x = .data$x, y = .data$y,
        xmin = .data$xmin, xmax = .data$xmax,
        ymin = .data$ymin, ymax = .data$ymax,
        band_colour = .data$segment_colour,
        virus_rx = .data$rx, virus_ry = .data$ry,
        glyph_y = .data$.glyph_y
    )
    if ("segment_origin" %in% colnames(band_data)) {
        band_mapping <- utils::modifyList(
            band_mapping,
            glyph_aes("segment_fill", "segment_origin")
        )
    }
    band_layer <- ggplot2::layer(
        geom = GeomVirusBand,
        stat = "identity",
        position = "identity",
        data = band_data,
        mapping = band_mapping,
        params = list(
            asp = object$params$asp,
            x_range = range(metrics$x), y_range = range(metrics$y)
        ),
        ## opt-in: add_segment_origin_guide() turns this on when it adds the
        ## scale, so no key appears by accident
        show.legend = FALSE,
        inherit.aes = FALSE
    )
    plot <- plot + band_layer +
        ## `band_colour` carries literal colours, so the scale maps each value
        ## to itself; without it ggplot2 replaces the column with default_aes
        ## and draws transparent bands. A separate aesthetic is required
        ## because `segment_colour` is the per-virus list-column.
        ggplot2::scale_discrete_manual(
            aesthetics = "band_colour",
            values = identity_colours(band_data$segment_colour),
            guide = "none"
        )

    origins <- if ("segment_origin" %in% colnames(band_data)) {
        segment_legend_data(metrics)
    }
    if (!is.null(origins) && nrow(origins) > 0L) {
        ## the key and the bands are the same mapping; add_segment_origin_guide()
        ## only turns the key on
        plot <- plot + ggplot2::scale_discrete_manual(
            aesthetics = "segment_fill",
            values = stats::setNames(origins$colour, origins$label),
            breaks = origins$label,
            drop = FALSE,
            guide = "none"
        )
    }

    if (isTRUE(object$params$show_segment_label) &&
        "segment_label" %in% colnames(band_data)) {
        plot <- plot + ggplot2::geom_text(
            data = band_data,
            mapping = ggplot2::aes(x = .data$x, y = .data$y,
                                   label = .data$segment_label),
            inherit.aes = FALSE,
            size = object$params$segment_text_size,
            colour = object$params$segment_text_colour
        )
    }

    if (isTRUE(object$params$draw_label) &&
        all(c("label", "label_position") %in% available)) {
        plot <- plot + geom_virus_label(
            data = metrics,
            v_shape = object$params$v_shape,
            asp = object$params$asp,
            label_size = object$params$label_size,
            label_colour = object$params$label_colour,
            label_halo = object$params$label_halo,
            label_avoid = object$params$label_avoid,
            parse = object$params$parse,
            x_range = range(metrics$x), y_range = range(metrics$y),
            inherit.aes = FALSE
        )
    }
    plot
}

## Map each literal colour to itself, so a discrete scale can carry bands that
## are already coloured by the data.
identity_colours <- function(colours) {
    colours <- unique(as.character(colours))
    colours <- colours[!is.na(colours) & nzchar(colours)]
    stats::setNames(colours, colours)
}

## ---------------------------------------------------------------------------
## Screen geometry
## ---------------------------------------------------------------------------

## Where a glyph sits on the panel, and which way one glyph radius points.
##
## `ux`/`uy` are the npc displacements produced by moving one radius along x
## and along y. They are axis aligned, and they carry both the axis swap of
## `coord_flip()` and the sign of a reversed scale, so the drawing code never
## has to know which coordinate system it is in. A log scale only changes the
## length of these vectors, and the drawn radius is renormalised below, so
## non-linear scales work too.
glyph_frame <- function(coord, panel_params, x, y, rx, ry) {
    ref <- coord$transform(data.frame(x = x, y = y), panel_params)
    ## index by name: a flipped coord returns the columns in the order (y, x)
    ux <- coord$transform(data.frame(x = x + rx, y = y), panel_params)
    uy <- coord$transform(data.frame(x = x, y = y + ry), panel_params)
    list(
        x = ref[["x"]], y = ref[["y"]],
        ux = cbind(ux[["x"]] - ref[["x"]], ux[["y"]] - ref[["y"]]),
        uy = cbind(uy[["x"]] - ref[["x"]], uy[["y"]] - ref[["y"]])
    )
}

## Unit directions plus a radius expressed in `snpc`, the shorter side of the
## panel. Mixing a radius in snpc with directions keeps the glyph round
## whatever the figure size, which a radius in npc cannot do because npc is
## normalised per axis.
##
## The radius is computed from the data ranges, not from the panel ranges, so
## that the glyph and the links trimmed to it agree: the edge layer only knows
## the data ranges. [virus_metrics()] uses the same formula.
glyph_radii <- function(frame, rx, ry, asp = 1,
                        x_range = NULL, y_range = NULL) {
    if (!is.finite(asp) || asp <= 0) asp <- 1
    ux <- frame$ux
    uy <- frame$uy
    nx <- sqrt(ux[, 1]^2 + ux[, 2]^2)
    ny <- sqrt(uy[, 1]^2 + uy[, 2]^2)
    nx[!is.finite(nx) | nx <= 0] <- 1
    ny[!is.finite(ny) | ny <= 0] <- 1

    ## the radius in snpc is the geometric mean of the two npc fractions the
    ## data radii occupy; it is the same number virus_metrics() stores for the
    ## edge layer, so links end exactly on the capsule
    scale_x <- if (!is.null(x_range)) diff(x_range) else NULL
    scale_y <- if (!is.null(y_range)) diff(y_range) else NULL
    if (!is.null(scale_x) && is.finite(scale_x) && scale_x > 0) {
        nx_radius <- rx / scale_x
    } else {
        nx_radius <- nx
    }
    if (!is.null(scale_y) && is.finite(scale_y) && scale_y > 0) {
        ny_radius <- ry / scale_y
    } else {
        ny_radius <- ny
    }
    nx_radius[!is.finite(nx_radius) | nx_radius <= 0] <- 1
    ny_radius[!is.finite(ny_radius) | ny_radius <= 0] <- 1

    list(
        x = ux / nx,
        y = uy / ny,
        radius = sqrt(nx_radius * ny_radius / asp),
        asp = asp
    )
}

## Offset of `fx`, `fy` glyph radii from the glyph centre, as grid units.
glyph_units <- function(frame, radii, fx = 0, fy = 0, i = seq_along(frame$x)) {
    off_x <- fx * radii$radius[i] * radii$x[i, 1] +
        fy * radii$radius[i] * radii$asp * radii$y[i, 1]
    off_y <- fx * radii$radius[i] * radii$x[i, 2] +
        fy * radii$radius[i] * radii$asp * radii$y[i, 2]
    list(
        x = grid::unit(frame$x[i], "npc") + grid::unit(off_x, "snpc"),
        y = grid::unit(frame$y[i], "npc") + grid::unit(off_y, "snpc")
    )
}

##' @noRd
GeomVirus <- ggplot2::ggproto(
    "GeomVirus", ggplot2::Geom,
    required_aes = c("x", "y"),
    default_aes = ggplot2::aes(
        colour = "darkgreen",
        fill = "steelblue",
        linewidth = 1,
        alpha = 0.5,
        virus_size = 1,
        segment_colour = NULL,
        segment_name = NULL,
        rx = NULL,
        ry = NULL
    ),
    draw_key = function(data, params, size) {
        draw_key_virus(data, params, size)
    },
    draw_panel = function(data, panel_params, coord,
                          v_shape = "ellipse", asp = 1,
                          g_height = 0.65, g_width = 0.65,
                          band_height = 0.68,
                          show_segment_label = FALSE,
                          segment_text_size = 2.5,
                          segment_text_colour = "black",
                          label_size = 3.88, label_colour = "black",
                          label_halo = "white", label_avoid = TRUE,
                          parse = FALSE, draw_label = TRUE,
                          x_range = NULL, y_range = NULL) {
        if (nrow(data) == 0L) {
            return(grid::nullGrob())
        }
        if (!"segment_colour" %in% colnames(data)) {
            stop("'segment_color' is required by geom_virus()...", call. = FALSE)
        }

        data <- add_glyph_metrics(
            data,
            asp = asp,
            shape = v_shape,
            x_range = x_range,
            y_range = y_range
        )

        frame <- glyph_frame(coord, panel_params, data$x, data$y,
                             data$rx, data$ry)
        radii <- glyph_radii(frame, data$rx, data$ry, asp, x_range, y_range)

        n <- nrow(data)
        colours <- as.character(rep_len(data$colour, n))
        fills <- as.character(rep_len(data$fill, n))
        linewidth <- rep_len(data$linewidth, n)
        alpha <- rep_len(data$alpha, n)

        grobs <- lapply(seq_len(n), function(i) {
            polygon <- glyph_polygon(v_shape)
            where <- glyph_units(frame, radii, polygon$x, polygon$y, i)

            grid::gTree(children = grid::gList(
                grid::polygonGrob(
                    where$x, where$y,
                    gp = grid::gpar(
                        col = colours[i],
                        fill = fills[i],
                        lwd = linewidth[i] * ggplot2::.pt,
                        alpha = alpha[i]
                    )
                )
            ))
        })

        do.call(grid::grobTree, grobs)
    }
)

##' @noRd
GeomVirusBand <- ggplot2::ggproto(
    "GeomVirusBand", ggplot2::Geom,
    required_aes = c("xmin", "xmax", "ymin", "ymax"),
    optional_aes = c("segment_fill", "band_colour",
                     "virus_rx", "virus_ry", "glyph_y"),
    default_aes = ggplot2::aes(
        x = NULL, y = NULL,
        segment_fill = NA, band_colour = NA,
        virus_rx = NA_real_, virus_ry = NA_real_, glyph_y = NA_real_
    ),
    draw_key = function(data, params, size) {
        grid::rectGrob(
            width = grid::unit(0.8, "npc"),
            height = grid::unit(0.8, "npc"),
            gp = grid::gpar(
                fill = as.character(data$segment_fill %||% data$band_colour),
                col = NA
            )
        )
    },
    draw_panel = function(data, panel_params, coord, asp = 1,
                          x_range = NULL, y_range = NULL) {
        if (nrow(data) == 0L) return(grid::nullGrob())
        has_glyph <- all(c("virus_rx", "virus_ry", "glyph_y") %in%
                         colnames(data)) && !anyNA(data$virus_rx)
        if (has_glyph) {
            frame <- glyph_frame(coord, panel_params, data$x, data$glyph_y,
                                 data$virus_rx, data$virus_ry)
            radii <- glyph_radii(frame, data$virus_rx, data$virus_ry, asp,
                                 x_range, y_range)
        } else {
            frame <- list(x = NULL, y = NULL)
            radii <- NULL
        }

        ## one mapping for both the bands and the key: when the origin is
        ## known the band takes the colour that origin maps to, otherwise the
        ## literal colour carried by the segment
        fill <- as.character(data$band_colour)
        if ("segment_fill" %in% colnames(data) && !all(is.na(data$segment_fill))) {
            mapped <- as.character(data$segment_fill)
            fill[!is.na(mapped)] <- mapped[!is.na(mapped)]
        }
        if (!is.null(radii)) {
            ## Band extents are fractions of one glyph radius, so the bands
            ## follow the capsule instead of the data scale.
            half_w <- (data$xmax - data$xmin) / 2 / data$virus_rx
            half_h <- (data$ymax - data$ymin) / 2 / data$virus_ry
            ## vertical offset of the band inside the glyph, in radii
            fy <- (data$y - data$glyph_y) / data$virus_ry
            centre <- glyph_units(frame, radii, fy = fy)
            flips <- apply(radii$x, 1, function(d) abs(d[1]) < abs(d[2]))
            width <- ifelse(flips, 2 * half_h, 2 * half_w) * radii$radius
            height <- ifelse(flips, 2 * half_w, 2 * half_h) * radii$radius
            return(grid::rectGrob(
                x = centre$x, y = centre$y,
                width = grid::unit(width, "snpc"),
                height = grid::unit(height, "snpc"),
                gp = grid::gpar(fill = fill, col = NA)
            ))
        }

        coords <- coord$transform(data, panel_params)
        grid::rectGrob(
            x = (coords$xmin + coords$xmax) / 2,
            y = (coords$ymin + coords$ymax) / 2,
            width = abs(coords$xmax - coords$xmin),
            height = abs(coords$ymax - coords$ymin),
            default.units = "native",
            gp = grid::gpar(fill = fill, col = NA)
        )
    }
)

##' @noRd
GeomVirusLabel <- ggplot2::ggproto(
    "GeomVirusLabel", ggplot2::Geom,
    required_aes = c("x", "y"),
    default_aes = ggplot2::aes(
        label = NA_character_,
        label_position = "none",
        label_hjust = 0.5,
        label_vjust = 0.5,
        rx = NULL,
        ry = NULL
    ),
    draw_panel = function(data, panel_params, coord, v_shape = "ellipse",
                          asp = 1, label_size = 3.88,
                          label_colour = "black", label_halo = "white",
                          label_avoid = TRUE,
                          parse = FALSE,
                          x_range = NULL, y_range = NULL) {
        if (nrow(data) == 0L) return(grid::nullGrob())
        if (!all(c("label", "label_position") %in% colnames(data))) {
            return(grid::nullGrob())
        }
        keep <- !is.na(data$label_position) &
            tolower(data$label_position) != "none" & !is.na(data$label)
        if (!any(keep)) return(grid::nullGrob())
        data <- data[keep, , drop = FALSE]

        data <- add_glyph_metrics(
            data,
            asp = asp,
            shape = v_shape,
            x_range = x_range,
            y_range = y_range
        )
        frame <- glyph_frame(coord, panel_params, data$x, data$y,
                             data$rx, data$ry)
        radii <- glyph_radii(frame, data$rx, data$ry, asp, x_range, y_range)

        labels <- as.character(data$label)
        family <- rep("sans", length(labels))
        vjust <- rep_len(data$label_vjust, length(labels))
        if (identical(parse, "emoji")) {
            emoji <- get_fun_from_pkg("emojifont", "emoji")
            labels <- vapply(labels, emoji, character(1))
            vjust <- vjust - 0.25
            family <- rep("EmojiOne", length(labels))
        } else if (isTRUE(parse)) {
            check_plotmath(labels)
        }

        ## The label is placed while the panel is drawn: only then is the panel
        ## wide enough to tell whether the text fits, so a label that would run
        ## past the edge moves to the other side of the capsule instead of
        ## being clipped.
        grid::gTree(
            frame = frame,
            radii = radii,
            position = tolower(as.character(data$label_position)),
            labels = labels,
            hjust = rep_len(data$label_hjust, length(labels)),
            vjust = vjust,
            family = family,
            size = label_size,
            colour = label_colour,
            halo = label_halo,
            avoid = isTRUE(label_avoid),
            parse = parse,
            cl = "virus_label"
        )
    }
)

#' @importFrom grid makeContent
#' @exportS3Method grid::makeContent
makeContent.virus_label <- function(x) {
    size <- panel_inches()
    if (is.null(size)) return(grid::nullGrob())
    width <- size[1]
    height <- size[2]
    short <- min(width, height)
    labels <- x$labels
    n <- length(labels)
    if (n == 0L) return(grid::nullGrob())

    frame <- x$frame
    radii <- x$radii
    gp_for <- function(i) {
        grid::gpar(col = x$colour, fontsize = x$size * ggplot2::.pt,
                   fontfamily = x$family[i])
    }
    measure <- function(i) {
        g <- grid::textGrob(labels[i], gp = gp_for(i))
        c(
            grid::convertWidth(grid::grobWidth(g), "inches", valueOnly = TRUE) / width,
            grid::convertHeight(grid::grobHeight(g), "inches", valueOnly = TRUE) / height
        )
    }
    sizes <- vapply(seq_len(n), measure, numeric(2))

    ## offset of the label anchor, one glyph radius plus a bit, in npc
    offset <- function(fx, fy) {
        cbind(
            (fx * radii$radius * radii$x[, 1] +
                fy * radii$radius * radii$asp * radii$y[, 1]) * short / width,
            (fx * radii$radius * radii$x[, 2] +
                fy * radii$radius * radii$asp * radii$y[, 2]) * short / height
        )
    }

    pad <- 1.08
    side_offset <- list(
        left = offset(-pad, 0),
        right = offset(pad, 0),
        below = offset(0, -pad),
        upper = offset(0, pad)
    )
    side_just <- list(
        left = c(1, 0.5), right = c(0, 0.5),
        below = c(0.5, 1), upper = c(0.5, 0)
    )
    mirror <- c(left = "right", right = "left",
                below = "upper", upper = "below")

    position <- x$position
    sides <- c("left", "right", "below", "upper")
    preference <- lapply(position, function(side) {
        if (!isTRUE(x$avoid)) return(side)
        flipped <- unname(mirror[side])
        ## the requested side first, then its mirror, then whatever side is
        ## left: a label is better moved than drawn on top of another virus
        unique(c(side, flipped, setdiff(sides, c(side, flipped))))
    })

    ## every placement a label could take, best first
    candidates <- lapply(seq_len(n), function(i) {
        out <- list()
        for (rank in seq_along(preference[[i]])) {
            side <- preference[[i]][rank]
            along <- if (side %in% c("below", "upper")) c(0.5, 1, 0) else 0.5
            for (a in seq_along(along)) {
                just <- side_just[[side]]
                if (side %in% c("below", "upper")) just[1] <- along[a]
                at <- c(frame$x[i] + side_offset[[side]][i, 1],
                        frame$y[i] + side_offset[[side]][i, 2])
                out[[length(out) + 1L]] <- list(
                    side = side, just = just, at = at,
                    box = c(at[1] - just[1] * sizes[1, i],
                            at[1] + (1 - just[1]) * sizes[1, i],
                            at[2] - just[2] * sizes[2, i],
                            at[2] + (1 - just[2]) * sizes[2, i]),
                    ## prefer the requested side, then this alignment order
                    offset = 0.02 * (rank - 1L) + 0.01 * (a - 1L)
                )
            }
        }
        out
    })

    choices <- rep(1L, n)
    ## the capsules are obstacles too: a label pushed onto another virus is
    ## worse than a label that stays close to its own
    ## bounding box of each drawn capsule, accounting for the axis swap and
    ## for `asp` stretching the capsule in its own y direction
    half_x <- (abs(radii$radius * radii$x[, 1]) +
        abs(radii$radius * radii$asp * radii$y[, 1])) * short / width
    half_y <- (abs(radii$radius * radii$x[, 2]) +
        abs(radii$radius * radii$asp * radii$y[, 2])) * short / height
    glyph_boxes <- cbind(
        frame$x - half_x, frame$x + half_x,
        frame$y - half_y, frame$y + half_y
    )

    boxes <- matrix(NA_real_, n, 4L)

    ## longest labels are the hardest to place, so place them first
    order_i <- order(-sizes[1, ] - sizes[2, ])
    for (i in order_i) {
        best_score <- Inf
        for (k in seq_along(candidates[[i]])) {
            cand <- candidates[[i]][[k]]
            score <- label_penalty(
                cand$box,
                boxes[!is.na(boxes[, 1]), , drop = FALSE],
                glyph_boxes[-i, , drop = FALSE]
            ) + cand$offset
            if (score < best_score) {
                best_score <- score
                choices[i] <- k
            }
        }
        boxes[i, ] <- candidates[[i]][[choices[i]]]$box
    }

    ## a greedy pass can block a label that would fit once a neighbour moves,
    ## so relax the placement a few times
    for (pass in seq_len(6)) {
        improved <- FALSE
        for (i in order_i) {
            others <- boxes[-i, , drop = FALSE]
            others <- others[!is.na(others[, 1]), , drop = FALSE]
            glyphs <- glyph_boxes[-i, , drop = FALSE]
            current <- label_penalty(boxes[i, ], others, glyphs) +
                candidates[[i]][[choices[i]]]$offset
            best <- current
            best_k <- choices[i]
            for (k in seq_along(candidates[[i]])) {
                if (k == choices[i]) next
                cand <- candidates[[i]][[k]]
                score <- label_penalty(cand$box, others, glyphs) + cand$offset
                if (score < best - 1e-9) {
                    best <- score
                    best_k <- k
                }
            }
            if (best_k != choices[i]) {
                choices[i] <- best_k
                boxes[i, ] <- candidates[[i]][[best_k]]$box
                improved <- TRUE
            }
        }
        if (!improved) break
    }

    chosen_side <- vapply(seq_len(n), function(i) candidates[[i]][[choices[i]]]$side,
                          character(1))
    chosen_just <- t(vapply(seq_len(n), function(i)
        candidates[[i]][[choices[i]]]$just, numeric(2)))

    at_x <- grid::unit(vapply(seq_len(n), function(i)
        frame$x[i] + side_offset[[chosen_side[i]]][i, 1], numeric(1)), "npc")
    at_y <- grid::unit(vapply(seq_len(n), function(i)
        frame$y[i] + side_offset[[chosen_side[i]]][i, 2], numeric(1)), "npc")

    gp <- grid::gpar(col = x$colour, fontsize = x$size * ggplot2::.pt,
                     fontfamily = x$family)
    if (isTRUE(x$parse)) {
        ## plotmath is drawn one label at a time, so it keeps its expression
        grobs <- lapply(seq_len(n), function(i) {
            grid::textGrob(
                parse(text = labels[i])[[1]],
                x = at_x[i], y = at_y[i],
                hjust = chosen_just[i, 1], vjust = chosen_just[i, 2],
                gp = grid::gpar(col = x$colour, fontsize = x$size * ggplot2::.pt,
                                fontfamily = x$family[i])
            )
        })
        grob <- do.call(grid::grobTree, grobs)
    } else if (is.null(x$halo) || is.na(x$halo)) {
        grob <- grid::textGrob(labels, x = at_x, y = at_y,
                               hjust = chosen_just[, 1],
                               vjust = chosen_just[, 2], gp = gp)
    } else {
        ## a light halo keeps the text readable where it crosses a link
        grob <- shadowtext::shadowtextGrob(
            labels, x = at_x, y = at_y,
            hjust = chosen_just[, 1], vjust = chosen_just[, 2],
            gp = gp, bg.colour = x$halo, bg.r = 0.12
        )
    }
    ## the chosen placement, for tests and for anyone poking at the grob
    attr(grob, "placements") <- data.frame(
        label = labels,
        side = chosen_side,
        hjust = chosen_just[, 1],
        vjust = chosen_just[, 2],
        stringsAsFactors = FALSE
    )
    grob
}

## Penalty of a label box: anything outside the panel is bad, overlap with an
## already placed label is bad, but a little overflow is cheaper than an exact
## overlap.
label_penalty <- function(box, placed, glyphs = NULL, outside = 100,
                          overlap = 10, on_virus = 60) {
    out <- max(0, -box[1]) + max(0, box[2] - 1) +
        max(0, -box[3]) + max(0, box[4] - 1)
    penalty <- outside * out
    if (nrow(placed) > 0L) {
        for (j in seq_len(nrow(placed))) {
            ox <- min(box[2], placed[j, 2]) - max(box[1], placed[j, 1])
            oy <- min(box[4], placed[j, 4]) - max(box[3], placed[j, 3])
            if (ox > 0 && oy > 0) {
                penalty <- penalty + overlap + 50 * ox * oy
            }
        }
    }
    if (!is.null(glyphs) && nrow(glyphs) > 0L) {
        for (j in seq_len(nrow(glyphs))) {
            ox <- min(box[2], glyphs[j, 2]) - max(box[1], glyphs[j, 1])
            oy <- min(box[4], glyphs[j, 4]) - max(box[3], glyphs[j, 3])
            if (ox > 0 && oy > 0) {
                penalty <- penalty + on_virus + 50 * ox * oy
            }
        }
    }
    penalty
}

is_valid_colour <- function(x) {
    if (is.na(x) || !nzchar(x)) return(FALSE)
    tryCatch({
        grDevices::col2rgb(x)
        TRUE
    }, error = function(e) FALSE)
}

build_band_data <- function(data, g_height = 0.65, g_width = 0.65,
                            band_height = 0.68) {
    data <- add_glyph_metrics(data)
    rows <- list()
    keep <- setdiff(colnames(data), c("segment_colour", "segment_color",
                                      "segment_name", "segment_origin"))
    segment_col <- intersect(c("segment_colour", "segment_color"), colnames(data))
    for (i in seq_len(nrow(data))) {
        segment_colour <- data[[segment_col[1]]][[i]]
        if (is.null(segment_colour) || length(segment_colour) == 0L) next
        segment_colour <- as.character(segment_colour)
        n <- length(segment_colour)
        half_h <- data$ry[i] * g_height
        ys <- seq(-half_h, half_h, length.out = n + 1L)
        chord <- data$rx[i] * sqrt(max(0, 1 - g_height^2))
        half_w <- min(data$rx[i] * g_width, chord)
        height <- diff(ys) * band_height
        centres <- data$y[i] + (ys[-1] + ys[-(n + 1L)]) / 2
        row <- data[rep(i, n), keep, drop = FALSE]
        row$x <- data$x[i]
        row$y <- centres
        ## keep the glyph centre: the band geom needs it to place the band
        ## inside the capsule
        row$.glyph_y <- data$y[i]
        row$xmin <- data$x[i] - half_w
        row$xmax <- data$x[i] + half_w
        row$ymin <- centres - height / 2
        row$ymax <- centres + height / 2
        row$segment_colour <- rev(segment_colour)
        if ("segment_origin" %in% colnames(data) &&
            length(data$segment_origin[[i]]) == n) {
            row$segment_origin <- rev(as.character(data$segment_origin[[i]]))
        }
        if ("segment_name" %in% colnames(data) &&
            length(data$segment_name[[i]]) == n) {
            row$segment_label <- rev(as.character(data$segment_name[[i]]))
        }
        rows[[length(rows) + 1L]] <- row
    }
    if (length(rows) == 0L) {
        return(data.frame())
    }
    do.call(rbind, rows)
}

draw_key_virus <- function(data, params, size) {
    grid::roundrectGrob(
        r = grid::unit(0.5, "npc"),
        gp = grid::gpar(
            col = as.character(data$colour %||% "darkgreen"),
            fill = as.character(data$fill %||% "steelblue"),
            lwd = (data$linewidth %||% 1) * ggplot2::.pt,
            alpha = data$alpha %||% 1
        )
    )
}

`%||%` <- function(x, y) {
    if (is.null(x) || length(x) == 0L) y else x
}

## One element of a gpar that carries per-link values, for a grob that draws a
## single link. Without this every curve and elbow is drawn with the first
## link's colour, width and transparency.
gpar_at <- function(gp, i) {
    out <- gp
    for (nm in names(gp)) {
        if (length(gp[[nm]]) > 1L) out[[nm]] <- gp[[nm]][i]
    }
    out
}

## ---------------------------------------------------------------------------
## Link trimming at draw time
## ---------------------------------------------------------------------------

##' Reassortment links trimmed to the capsule
##'
##' A straight link that stops exactly on the capsule. The capsule is drawn in
##' units of the shorter side of the panel, which the edge layer cannot know
##' when the plot is built, so the trim happens while the panel is being drawn:
##' `trim_r0` and `trim_r1` hold the screen radius of the source and target
##' virus, as computed by [virus_metrics()]. [geom_virus_curve()] and
##' [geom_virus_path()] do the same for curved and elbow links.
##'
##' @param mapping aesthetic mapping
##' @param data link data with `trim_r0` and `trim_r1` columns
##' @param ... additional parameters passed to the layer
##' @param arrow arrow specification
##' @param show.legend whether to show a legend for this layer
##' @param inherit.aes whether to inherit the plot aesthetics
##' @return a ggplot2 layer
##' @export
##' @examples
##' data <- example_seqcombo_data("basic")
##' g <- virus_metrics(as_seqcombo_graph(data))
##' ggplot2::ggplot(g, layout = ggtangle::layout_xy) +
##'     geom_virus(draw_label = FALSE) +
##'     ggtangle::geom_edge(geom = geom_virus_edge, trim = "none")
##' @author Guangchuang Yu
geom_virus_edge <- function(mapping = NULL, data = NULL, ...,
                            arrow = NULL, show.legend = NA,
                            inherit.aes = FALSE) {
    if (!is.null(data) && all(c("trim_r0", "trim_r1") %in% colnames(data))) {
        mapping <- utils::modifyList(mapping %||% ggplot2::aes(),
                                     glyph_aes("trim_r0", "trim_r0"))
        mapping <- utils::modifyList(mapping, glyph_aes("trim_r1", "trim_r1"))
    }
    ggplot2::layer(
        geom = GeomVirusEdge,
        stat = "identity",
        position = "identity",
        data = data,
        mapping = mapping,
        params = list(arrow = arrow, ...),
        show.legend = show.legend,
        inherit.aes = inherit.aes
    )
}

##' @noRd
GeomVirusEdge <- ggplot2::ggproto(
    "GeomVirusEdge", ggplot2::Geom,
    default_aes = ggplot2::aes(
        colour = "black", linewidth = 0.5, linetype = 1, alpha = NA,
        trim_r0 = 0, trim_r1 = 0
    ),
    required_aes = c("x", "y", "xend", "yend"),
    draw_panel = function(data, panel_params, coord, arrow = NULL,
                          lineend = "butt", linejoin = "round",
                          na.rm = FALSE) {
        if (nrow(data) == 0L) return(grid::nullGrob())
        coords <- coord$transform(data, panel_params)
        alpha <- coords$alpha
        alpha[is.na(alpha)] <- 1
        grid::gTree(
            x0 = coords$x, y0 = coords$y,
            x1 = coords$xend, y1 = coords$yend,
            r0 = data$trim_r0 %||% 0,
            r1 = data$trim_r1 %||% 0,
            gp = grid::gpar(
                col = coords$colour,
                lwd = coords$linewidth * ggplot2::.pt,
                lty = coords$linetype,
                alpha = alpha,
                lineend = "butt"
            ),
            arrow = arrow,
            cl = "virus_edge"
        )
    }
)

#' @importFrom grid makeContent
#' @exportS3Method grid::makeContent
makeContent.virus_edge <- function(x) {
    width <- grid::convertWidth(grid::unit(1, "npc"), "inches", valueOnly = TRUE)
    height <- grid::convertHeight(grid::unit(1, "npc"), "inches", valueOnly = TRUE)
    if (!is.finite(width) || !is.finite(height) || width <= 0 || height <= 0) {
        return(grid::nullGrob())
    }
    short <- min(width, height)
    dx <- (x$x1 - x$x0) * width
    dy <- (x$y1 - x$y0) * height
    len <- sqrt(dx^2 + dy^2)
    keep <- is.finite(len) & len > 0
    len[!keep] <- 1
    ux <- dx / len
    uy <- dy / len
    start <- pmin(x$r0 * short, len / 2)
    end <- pmin(x$r1 * short, len / 2)
    start[!keep] <- 0
    end[!keep] <- 0
    ux[!keep] <- 0
    uy[!keep] <- 0

    ## return the drawn grob itself: a gTree would need childrenOrder, and the
    ## whole point of this class is the geometry computed here
    grid::segmentsGrob(
        x$x0 + start * ux / width,
        x$y0 + start * uy / height,
        x$x1 - end * ux / width,
        x$y1 - end * uy / height,
        default.units = "npc",
        gp = x$gp,
        arrow = x$arrow
    )
}

## ---------------------------------------------------------------------------
## Curves and elbows trimmed at draw time
## ---------------------------------------------------------------------------

##' Curved reassortment links trimmed to the capsule
##'
##' The curved counterpart of [geom_virus_edge()]: a quadratic Bezier link whose
##' end points stop on the drawn capsule. Use it through
##' `ggtangle::geom_edge(geom = geom_virus_curve, trim = "none")`.
##'
##' @inheritParams geom_virus_edge
##' @param edge_curvature curvature of the curve; positive values bend to one
##'   side, negative values to the other
##' @return a ggplot2 layer
##' @export
##' @examples
##' data <- example_seqcombo_data("basic")
##' g <- virus_metrics(as_seqcombo_graph(data))
##' ggplot2::ggplot(g, layout = ggtangle::layout_xy) +
##'     geom_virus(draw_label = FALSE) +
##'     ggtangle::geom_edge(geom = geom_virus_curve, trim = "none")
##' @author Guangchuang Yu
geom_virus_curve <- function(mapping = NULL, data = NULL, ...,
                             arrow = NULL, edge_curvature = 0.2,
                             show.legend = NA, inherit.aes = FALSE) {
    if (!is.null(data) && all(c("trim_r0", "trim_r1") %in% colnames(data))) {
        mapping <- utils::modifyList(mapping %||% ggplot2::aes(),
                                     glyph_aes("trim_r0", "trim_r0"))
        mapping <- utils::modifyList(mapping, glyph_aes("trim_r1", "trim_r1"))
    }
    ggplot2::layer(
        geom = GeomVirusCurve,
        stat = "identity",
        position = "identity",
        data = data,
        mapping = mapping,
        params = list(arrow = arrow, edge_curvature = edge_curvature, ...),
        show.legend = show.legend,
        inherit.aes = inherit.aes
    )
}

##' @noRd
GeomVirusCurve <- ggplot2::ggproto(
    "GeomVirusCurve", ggplot2::Geom,
    required_aes = c("x", "y", "xend", "yend"),
    default_aes = ggplot2::aes(
        colour = "black", linewidth = 0.5, linetype = 1, alpha = NA,
        trim_r0 = 0, trim_r1 = 0
    ),
    draw_panel = function(data, panel_params, coord, arrow = NULL,
                          edge_curvature = 0.2,
                          lineend = "butt", linejoin = "round",
                          na.rm = FALSE) {
        if (nrow(data) == 0L) return(grid::nullGrob())
        coords <- coord$transform(data, panel_params)
        alpha <- coords$alpha
        alpha[is.na(alpha)] <- 1
        grid::gTree(
            x0 = coords$x, y0 = coords$y,
            x1 = coords$xend, y1 = coords$yend,
            r0 = data$trim_r0 %||% 0,
            r1 = data$trim_r1 %||% 0,
            curvature = rep_len(edge_curvature, nrow(data)),
            gp = grid::gpar(
                col = coords$colour,
                lwd = coords$linewidth * ggplot2::.pt,
                lty = coords$linetype,
                alpha = alpha,
                lineend = lineend,
                linejoin = linejoin
            ),
            arrow = arrow,
            cl = "virus_curve"
        )
    }
)

#' @importFrom grid makeContent
#' @exportS3Method grid::makeContent
makeContent.virus_curve <- function(x) {
    size <- panel_inches()
    if (is.null(size)) return(grid::nullGrob())
    width <- size[1]
    height <- size[2]
    short <- min(width, height)
    dx <- (x$x1 - x$x0) * width
    dy <- (x$y1 - x$y0) * height
    len <- sqrt(dx^2 + dy^2)
    keep <- is.finite(len) & len > 0
    len[!keep] <- 1
    ux <- dx / len
    uy <- dy / len
    start <- pmin(ifelse(keep, x$r0 * short, 0), len / 2)
    end <- pmin(ifelse(keep, x$r1 * short, 0), len / 2)

    grobs <- lapply(seq_along(x$x0), function(i) {
        grid::curveGrob(
            x$x0[i] + start[i] * ux[i] / width,
            x$y0[i] + start[i] * uy[i] / height,
            x$x1[i] - end[i] * ux[i] / width,
            x$y1[i] - end[i] * uy[i] / height,
            default.units = "npc",
            curvature = x$curvature[i],
            gp = gpar_at(x$gp, i),
            arrow = x$arrow
        )
    })
    do.call(grid::grobTree, grobs)
}

##' Elbow reassortment links trimmed to the capsule
##'
##' The elbow counterpart of [geom_virus_edge()]: links bend at a horizontal
##' position and their first and last segment stop on the drawn capsule. Use it
##' through `ggtangle::geom_edge(geom = geom_virus_path, trim = "none")`.
##'
##' @inheritParams geom_virus_edge
##' @param elbow_bend horizontal position of the bend, between 0 and 1
##' @return a ggplot2 layer
##' @export
##' @examples
##' data <- example_seqcombo_data("basic")
##' g <- virus_metrics(as_seqcombo_graph(data))
##' ggplot2::ggplot(g, layout = ggtangle::layout_xy) +
##'     geom_virus(draw_label = FALSE) +
##'     ggtangle::geom_edge(geom = geom_virus_path, trim = "none")
##' @author Guangchuang Yu
geom_virus_path <- function(mapping = NULL, data = NULL, ...,
                            arrow = NULL, elbow_bend = 0.5,
                            show.legend = NA, inherit.aes = FALSE) {
    if (!is.null(data) && all(c("trim_r0", "trim_r1") %in% colnames(data))) {
        mapping <- utils::modifyList(mapping %||% ggplot2::aes(),
                                     glyph_aes("trim_r0", "trim_r0"))
        mapping <- utils::modifyList(mapping, glyph_aes("trim_r1", "trim_r1"))
    }
    ggplot2::layer(
        geom = GeomVirusPath,
        stat = "identity",
        position = "identity",
        data = data,
        mapping = mapping,
        params = list(arrow = arrow, elbow_bend = elbow_bend, ...),
        show.legend = show.legend,
        inherit.aes = inherit.aes
    )
}

##' @noRd
GeomVirusPath <- ggplot2::ggproto(
    "GeomVirusPath", ggplot2::Geom,
    required_aes = c("x", "y", "xend", "yend"),
    default_aes = ggplot2::aes(
        colour = "black", linewidth = 0.5, linetype = 1, alpha = NA,
        trim_r0 = 0, trim_r1 = 0
    ),
    draw_panel = function(data, panel_params, coord, arrow = NULL,
                          elbow_bend = 0.5,
                          lineend = "butt", linejoin = "round",
                          na.rm = FALSE) {
        if (nrow(data) == 0L) return(grid::nullGrob())
        ## only mapped columns reach a draw function, so x2/y2 have to come
        ## from the xend/yend aesthetics
        data$x2 <- data$xend
        data$y2 <- data$yend
        path <- expand_elbow(data, elbow_bend)
        coords <- coord$transform(path, panel_params)
        alpha <- coords$alpha
        alpha[is.na(alpha)] <- 1
        grid::gTree(
            xs = coords$x, ys = coords$y,
            ids = path$.edge_id,
            r0 = path$trim_r0, r1 = path$trim_r1,
            gp = grid::gpar(
                col = coords$colour,
                lwd = coords$linewidth * ggplot2::.pt,
                lty = coords$linetype,
                alpha = alpha,
                lineend = lineend,
                linejoin = linejoin
            ),
            arrow = arrow,
            cl = "virus_path"
        )
    }
)

#' @importFrom grid makeContent
#' @exportS3Method grid::makeContent
makeContent.virus_path <- function(x) {
    size <- panel_inches()
    if (is.null(size)) return(grid::nullGrob())
    width <- size[1]
    height <- size[2]
    short <- min(width, height)

    grobs <- lapply(split(seq_along(x$xs), x$ids), function(idx) {
        points <- cbind(x$xs[idx], x$ys[idx])
        n <- nrow(points)
        if (n >= 2L) {
            points[1, ] <- trim_points(points[1, ], points[2, ],
                                       x$r0[idx[1]] * short, width, height)
            points[n, ] <- trim_points(points[n, ], points[n - 1, ],
                                       x$r1[idx[n]] * short, width, height)
        }
        grid::linesGrob(points[, 1], points[, 2], default.units = "npc",
                        gp = gpar_at(x$gp, idx[1]), arrow = x$arrow)
    })
    do.call(grid::grobTree, grobs)
}

## Move `from` towards `to` by `amount` inches, in npc coordinates.
trim_points <- function(from, to, amount, width, height) {
    dx <- (to[1] - from[1]) * width
    dy <- (to[2] - from[2]) * height
    len <- sqrt(dx^2 + dy^2)
    if (!is.finite(len) || len <= 0) return(from)
    step <- min(amount, len) / len
    from + (to - from) * step
}

## Size of the panel in inches while it is being drawn.
panel_inches <- function() {
    width <- grid::convertWidth(grid::unit(1, "npc"), "inches", valueOnly = TRUE)
    height <- grid::convertHeight(grid::unit(1, "npc"), "inches", valueOnly = TRUE)
    if (!is.finite(width) || !is.finite(height) || width <= 0 || height <= 0) {
        return(NULL)
    }
    c(width, height)
}

## Unit glyph outline: x/y are fractions of one glyph radius.
glyph_polygon <- function(shape, n = 60) {
    if (shape == "hexagon") {
        return(list(
            x = c(-1, -1, 0, 1, 1, 0),
            y = c(0.5, -0.5, -1, -0.5, 0.5, 1)
        ))
    }
    theta <- seq(0, 2 * pi, length.out = n)
    list(x = cos(theta), y = sin(theta))
}
