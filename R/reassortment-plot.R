
## `colour` is the canonical spelling, as in ggplot2; the American `color`
## stays accepted for the older seqcombo arguments.
resolve_colour_spelling <- function(colour, color, colour_name, color_name,
                                    default = NULL) {
    if (!is.null(colour) && !is.null(color) && !identical(colour, color)) {
        warning("both '", colour_name, "' and '", color_name,
                "' were given; using '", colour_name, "'", call. = FALSE)
    }
    if (!is.null(colour)) return(colour)
    if (!is.null(color)) return(color)
    default
}

## Resolve a renamed argument: the new name wins, the retired one still works
## and warns.
resolve_deprecated_name <- function(new, old, new_name, old_name, default = NULL) {
    if (!is.null(new) && !is.null(old)) {
        warning("both '", new_name, "' and the deprecated '", old_name,
                "' were given; using '", new_name, "'", call. = FALSE)
    }
    if (!is.null(new)) return(new)
    if (!is.null(old)) {
        warning("'", old_name, "' is deprecated; use '", new_name, "' instead",
                call. = FALSE)
        return(old)
    }
    default
}

##' Visualize virus reassortment events
##'
##' `hybrid_plot()` composes a [geom_virus()] layer and a
##' `ggtangle::geom_edge()` layer on the graph returned by
##' [as_seqcombo_graph()]. The graph carries every column of `virus_info` and
##' `flow_info`, so metadata can be mapped with `aes()` (or with the older
##' `~variable` syntax) and any `igraph`/`ggtangle` layout can be used through
##' the lower-level interface.
##'
##' @title hybrid_plot
##' @param virus_info virus information
##' @param flow_info flow information, or `NULL` for a genotype-only plot
##' @param v_color,v_colour colour of the outer boundary of a virus; can use
##'   expression (e.g. `v_color = ~Host`) to colour a virus by a specific
##'   variable; `v_colour` is the ggplot2 spelling of the same argument
##' @param v_fill the colour to fill viruses; can use expression
##'   (e.g. `v_fill = ~Host`) to fill virus by specific variable
##' @param v_shape one of `hexagon` or `ellipse`
##' @param l_color,l_colour colour of the lines that indicate genetic flow;
##'   `l_colour` is the ggplot2 spelling
##' @param l_alpha transparency of reassortment links; can use expression
##' @param l_width line width of reassortment links; can use expression
##' @param l_linetype line type of reassortment links; can use expression
##' @param facet_by optional column in `virus_info` used to facet the plot;
##'   flows are drawn only inside the panel that contains both endpoints
##' @param asp vertical stretch of the glyph; `asp > 1` draws a taller
##'   capsule, `asp < 1` a flatter one
##' @param parse whether parse label, only works if `label` and
##'   `label_position` exist
##' @param g_height height of regions to plot gene segments relative to the virus
##' @param g_width width of gene segment relative to width of the virus
##' @param t_size,label_size size of the virus labels; `t_size` is deprecated
##' @param t_color,label_colour colour of the virus labels; `t_color` is
##'   deprecated
##' @param label_halo colour of the halo drawn around each label, or `NA`
##' @param label_avoid whether labels may move to another side of the capsule
##'   to avoid the panel edge, other labels and other capsules; `FALSE` keeps
##'   `label_position` as given
##' @param show_segment_label whether to draw segment names inside each virus
##' @param segment_text_size size of segment labels
##' @param segment_text_color,segment_text_colour colour of segment labels
##' @param link_style one of `segment`, `curve`, or `elbow`
##' @param link_curvature curvature used when `link_style = "curve"`
##' @param link_elbow_position horizontal bend position used when
##'   `link_style = "elbow"`
##' @param segment_legend whether to draw a segment-origin legend; requires a
##'   `segment_origin` column in `virus_info`
##' @param segment_legend_title title of the segment-origin legend
##' @param segment_legend_position one of `auto` (an empty corner, or the right
##'   side when the plot is faceted or no corner is empty), `bottomright`,
##'   `bottomleft`, `topright`, or `topleft`
##' @param theme theme added to the plot; defaults to [theme_seqcombo()], and
##'   `NULL` leaves the ggplot2 default in place
##' @return ggplot object
##' @importFrom ggplot2 ggplot aes
##' @importFrom grid unit arrow
##' @importFrom rlang .data
##' @export
##' @examples
##' n <- 8
##' virus_info <- build_virus_info(
##'     id = 1:7,
##'     x = c(rep(1990, 4), rep(2000, 2), 2009),
##'     y = c(1, 2, 3, 5, 1.5, 3, 4),
##'     segment_color = list(
##'         rep("purple", n),
##'         rep("red", n),
##'         rep("darkgreen", n),
##'         rep("lightgreen", n),
##'         c("darkgreen", "darkgreen", "red", "darkgreen", "red", "purple", "red", "purple"),
##'         c("darkgreen", "darkgreen", "red", "darkgreen", "darkgreen", "purple", "red", "purple"),
##'         c("darkgreen", "lightgreen", "lightgreen", "darkgreen",
##'           "darkgreen", "purple", "red", "purple")
##'     )
##' )
##' flow_info <- build_flow_info(
##'     from = c(1, 2, 3, 3, 4, 5, 6),
##'     to = c(5, 5, 5, 6, 7, 6, 7)
##' )
##' hybrid_plot(virus_info, flow_info, link_style = "elbow")
##' @author Guangchuang Yu
hybrid_plot <- function(virus_info, flow_info = NULL, v_color = NULL,
                        v_fill = "steelblue", v_shape = "ellipse",
                        l_color = NULL, l_alpha = 1, l_width = 0.5,
                        l_linetype = 1, facet_by = NULL, asp = 1, parse = FALSE,
                        g_height = 0.65, g_width = 0.65, t_size = NULL,
                        t_color = NULL, label_halo = "white",
                        label_avoid = TRUE,
                        show_segment_label = FALSE,
                        segment_text_size = 2.5,
                        segment_text_color = NULL,
                        link_style = "segment",
                        link_curvature = 0.15, link_elbow_position = 0.5,
                        segment_legend = FALSE,
                        segment_legend_title = "Segment origin",
                        segment_legend_position = "auto",
                        theme = theme_seqcombo(),
                        v_colour = NULL, l_colour = NULL, label_size = NULL,
                        label_colour = NULL, segment_text_colour = NULL) {
    v_color <- resolve_colour_spelling(v_colour, v_color, "v_colour", "v_color",
                                       "darkgreen")
    l_color <- resolve_colour_spelling(l_colour, l_color, "l_colour", "l_color",
                                       "black")
    segment_text_color <- resolve_colour_spelling(
        segment_text_colour, segment_text_color,
        "segment_text_colour", "segment_text_color", "black"
    )
    label_colour <- resolve_deprecated_name(label_colour, t_color,
                                            "label_colour", "t_color", "black")
    label_size <- resolve_deprecated_name(label_size, t_size,
                                          "label_size", "t_size", 3.88)
    reports <- attr(flow_info, "reports", exact = TRUE)
    if (!is.null(reports) && any(reports$level != "individual")) {
        stop("individual virus nodes cannot represent group-level or ",
             "unresolved conclusions; draw the report table with ",
             "plot_flow_reports() instead.", call. = FALSE)
    }
    link_style <- match.arg(link_style, c("segment", "curve", "elbow"))
    v_shape <- match.arg(v_shape, c("ellipse", "hexagon"))
    check_seqcombo_data(virus_info, flow_info, require_coordinates = TRUE)

    g <- as_seqcombo_graph(virus_info, flow_info)
    g <- virus_metrics(g, asp = asp, shape = v_shape)

    virus_map <- virus_aesthetics(v_color, v_fill, virus_info)
    p <- ggplot2::ggplot(g, layout = ggtangle::layout_xy)
    if (!is.null(theme)) p <- p + theme
    p <- p + do.call(geom_virus, c(
        list(
            mapping = empty_to_null(virus_map$mapping),
            v_shape = v_shape, asp = asp,
            g_height = g_height, g_width = g_width,
            show_segment_label = show_segment_label,
            segment_text_size = segment_text_size,
            segment_text_color = segment_text_color,
            label_size = label_size, label_colour = label_colour,
            label_halo = label_halo,
            label_avoid = label_avoid,
            parse = parse,
            ## the labels are added after the edges, so links pass behind
            ## the text instead of through it
            draw_label = FALSE
        ),
        drop_null(virus_map[c("colour", "fill")])
    ))

    node_data <- igraph::as_data_frame(g, what = "vertices")
    if (!is.null(flow_info) && nrow(flow_info) > 0L) {
        edge_map <- flow_aesthetics(l_color, l_alpha, l_width, l_linetype, flow_info)
        edge_args <- c(
            list(
                mapping = empty_to_null(edge_map$mapping),
                style = link_style,
                ## every style is trimmed to the drawn capsule, which only the
                ## panel knows the size of, so the trim moves to draw time
                trim = "none",
                arrow = grid::arrow(length = grid::unit(0.3, "cm"))
            ),
            drop_null(edge_map[c("colour", "alpha", "linewidth", "linetype")])
        )
        if (link_style == "segment") {
            edge_args$geom <- geom_virus_edge
        }
        if (link_style == "curve") {
            edge_args$geom <- geom_virus_curve
            edge_args$edge_curvature <- link_curvature
        }
        if (link_style == "elbow") {
            edge_args$geom <- geom_virus_path
            edge_args$elbow_bend <- link_elbow_position
        }
        p <- p + do.call(ggtangle::geom_edge, edge_args)
    }

    if (all(c("label", "label_position") %in% colnames(node_data))) {
        p <- p + geom_virus_label(
            data = node_data,
            mapping = ggplot2::aes(x = .data$x, y = .data$y),
            v_shape = v_shape, asp = asp,
            label_size = label_size, label_colour = label_colour,
            label_halo = label_halo, label_avoid = label_avoid,
            x_range = range(node_data$x), y_range = range(node_data$y),
            parse = parse, inherit.aes = FALSE
        )
    }

    if (!is.null(facet_by)) {
        if (!facet_by %in% colnames(virus_info)) {
            stop(sprintf("facet column '%s' not available in 'virus_info'...", facet_by),
                 call. = FALSE)
        }
        p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", facet_by)))
    }

    if (isTRUE(segment_legend)) {
        p <- add_segment_origin_guide(
            p, virus_info,
            title = segment_legend_title,
            position = segment_legend_position
        )
    }

    p
}

##' Geom layer of genotype
##'
##' A genotype-only plot (no reassortment flows). The layer is the same
##' [geom_virus()] used by [hybrid_plot()], so all aesthetics and the segment
##' legend work identically.
##'
##' @title geom_genotype
##' @param virus_info virus information
##' @param v_color,v_colour colour of the outer boundary of a virus; can use
##'   expression (e.g. `v_color = ~Host`) to colour a virus by a specific
##'   variable
##' @param v_fill the colour to fill viruses; can use expression
##'   (e.g. `v_fill = ~Host`) to fill virus by specific variable
##' @param v_shape one of `hexagon` or `ellipse`
##' @param l_color,l_colour unused, kept for backward compatibility
##' @param asp vertical stretch of the glyph; `asp > 1` draws a taller
##'   capsule, `asp < 1` a flatter one
##' @param g_height height of regions to plot gene segments relative to the virus
##' @param g_width width of gene segment relative to width of the virus
##' @param show_segment_label whether to draw segment names inside each virus
##' @param segment_text_size size of segment labels
##' @param segment_text_color,segment_text_colour colour of segment labels
##' @param parse whether to parse the labels as plotmath expressions
##' @param t_size,label_size size of the virus labels; `t_size` is deprecated
##' @param t_color,label_colour colour of the virus labels; `t_color` is
##'   deprecated
##' @param label_halo colour of the halo drawn around each label, or `NA`
##' @param label_avoid whether labels may move to another side of the capsule
##'   to avoid the panel edge, other labels and other capsules
##' @return geom layer
##' @export
##' @examples
##' data <- example_seqcombo_data("genotype")
##' ggplot2::ggplot(data$virus_info, ggplot2::aes(x, y)) +
##'     geom_genotype(data$virus_info)
##' @author Guangchuang Yu
geom_genotype <- function(virus_info, v_color = NULL,
                          v_fill = "steelblue", v_shape = "ellipse",
                          l_color = NULL, asp = 1, g_height = 0.65,
                          g_width = 0.65, show_segment_label = FALSE,
                          segment_text_size = 2.5,
                          segment_text_color = NULL, parse = FALSE,
                          t_size = NULL, t_color = NULL,
                          label_halo = "white", label_avoid = TRUE,
                          v_colour = NULL, l_colour = NULL, label_size = NULL,
                          label_colour = NULL, segment_text_colour = NULL) {
    v_color <- resolve_colour_spelling(v_colour, v_color, "v_colour", "v_color",
                                       "darkgreen")
    l_color <- resolve_colour_spelling(l_colour, l_color, "l_colour", "l_color",
                                       "black")
    segment_text_color <- resolve_colour_spelling(
        segment_text_colour, segment_text_color,
        "segment_text_colour", "segment_text_color", "black"
    )
    label_colour <- resolve_deprecated_name(label_colour, t_color,
                                            "label_colour", "t_color", "black")
    label_size <- resolve_deprecated_name(label_size, t_size,
                                          "label_size", "t_size", 3.88)
    validate_virus_info(virus_info, require_coordinates = TRUE)
    v_shape <- match.arg(v_shape, c("ellipse", "hexagon"))
    map <- virus_aesthetics(v_color, v_fill, virus_info)

    do.call(geom_virus, c(
        list(
            data = virus_info,
            mapping = add_position_mapping(map$mapping),
            v_shape = v_shape, asp = asp,
            g_height = g_height, g_width = g_width,
            show_segment_label = show_segment_label,
            segment_text_size = segment_text_size,
            segment_text_color = segment_text_color,
            parse = parse,
            label_size = label_size, label_colour = label_colour,
            label_halo = label_halo, label_avoid = label_avoid,
            inherit.aes = FALSE
        ),
        drop_null(map[c("colour", "fill")])
    ))
}

##' Geom layer for reassortment events
##'
##' This is the layer-based interface kept for backward compatibility. New
##' code should use [hybrid_plot()] or, for full control,
##' `ggplot(as_seqcombo_graph(virus_info, flow_info), layout = layout_xy) +
##' geom_virus() + geom_reassortment_edge()`. It remains self-contained
##' (`ggplot() + geom_hybrid(...)`) and supports the same styles; its links
##' are trimmed to the drawn capsule like those of [hybrid_plot()].
##'
##' @title geom_hybrid
##' @inheritParams hybrid_plot
##' @return a list of geom layers
##' @export
##' @examples
##' data <- example_seqcombo_data()
##' ggplot2::ggplot() +
##'     geom_hybrid(data$virus_info, data$flow_info)
##' @author Guangchuang Yu
geom_hybrid <- function(virus_info, flow_info = NULL, v_color = NULL,
                        v_fill = "steelblue", v_shape = "ellipse",
                        l_color = NULL, l_alpha = 1, l_width = 0.5,
                        l_linetype = 1, facet_by = NULL, asp = 1, parse = FALSE,
                        g_height = 0.65, g_width = 0.65, t_size = NULL,
                        t_color = NULL, label_halo = "white",
                        label_avoid = TRUE,
                        show_segment_label = FALSE,
                        segment_text_size = 2.5,
                        segment_text_color = NULL,
                        link_style = "segment",
                        link_curvature = 0.15, link_elbow_position = 0.5,
                        v_colour = NULL, l_colour = NULL, label_size = NULL,
                        label_colour = NULL, segment_text_colour = NULL) {
    v_color <- resolve_colour_spelling(v_colour, v_color, "v_colour", "v_color",
                                       "darkgreen")
    l_color <- resolve_colour_spelling(l_colour, l_color, "l_colour", "l_color",
                                       "black")
    segment_text_color <- resolve_colour_spelling(
        segment_text_colour, segment_text_color,
        "segment_text_colour", "segment_text_color", "black"
    )
    label_colour <- resolve_deprecated_name(label_colour, t_color,
                                            "label_colour", "t_color", "black")
    label_size <- resolve_deprecated_name(label_size, t_size,
                                          "label_size", "t_size", 3.88)
    validate_virus_info(virus_info, require_coordinates = TRUE)
    if (!is.null(flow_info)) validate_flow_info(flow_info, virus_info$id)
    v_shape <- match.arg(v_shape, c("ellipse", "hexagon"))
    link_style <- match.arg(link_style, c("segment", "curve", "elbow"))

    g <- as_seqcombo_graph(virus_info, flow_info)
    g <- virus_metrics(g, asp = asp, shape = v_shape)

    virus_info$rx <- igraph::vertex_attr(g, "rx")
    virus_info$ry <- igraph::vertex_attr(g, "ry")
    if (all(c("label_x", "label_y") %in% igraph::vertex_attr_names(g))) {
        virus_info$label_x <- igraph::vertex_attr(g, "label_x")
        virus_info$label_y <- igraph::vertex_attr(g, "label_y")
        virus_info$label_hjust <- igraph::vertex_attr(g, "label_hjust")
        virus_info$label_vjust <- igraph::vertex_attr(g, "label_vjust")
    }

    virus_map <- virus_aesthetics(v_color, v_fill, virus_info)
    virus_layer <- do.call(geom_virus, c(
        list(
            data = virus_info,
            mapping = add_position_mapping(virus_map$mapping),
            v_shape = v_shape, asp = asp,
            g_height = g_height, g_width = g_width,
            show_segment_label = show_segment_label,
            segment_text_size = segment_text_size,
            segment_text_color = segment_text_color,
            label_size = label_size, label_colour = label_colour,
            label_halo = label_halo, label_avoid = label_avoid,
            parse = parse, inherit.aes = FALSE, draw_label = FALSE
        ),
        drop_null(virus_map[c("colour", "fill")])
    ))

    edge_layer <- list()
    if (!is.null(flow_info) && nrow(flow_info) > 0L) {
        edge_map <- flow_aesthetics(l_color, l_alpha, l_width, l_linetype, flow_info)
        edge_layer <- seqcombo_edge_layer(
            g = g, flow_info = flow_info,
            mapping = edge_map$mapping,
            params = drop_null(edge_map[c("colour", "alpha", "linewidth", "linetype")]),
            style = link_style,
            curvature = link_curvature,
            bend = link_elbow_position,
            facet_by = facet_by
        )
    }

    label_layer <- if (all(c("label", "label_position") %in% colnames(virus_info))) {
        list(geom_virus_label(
            data = virus_info,
            mapping = ggplot2::aes(x = .data$x, y = .data$y),
            v_shape = v_shape, asp = asp,
            label_size = label_size, label_colour = label_colour,
            label_halo = label_halo, label_avoid = label_avoid,
            x_range = range(virus_info$x), y_range = range(virus_info$y),
            parse = parse, inherit.aes = FALSE
        ))
    }
    c(list(virus_layer), edge_layer, label_layer)
}

## Map a `~variable` (or `aes()`) argument to an aesthetic, or keep it as a
## fixed parameter. The `~` syntax is kept for compatibility; new code can
## pass a standard `aes()` object.
value_aesthetic <- function(value, aes_name, data, what) {
    if (is.null(value)) {
        return(list(mapping = NULL, param = NULL))
    }
    if (inherits(value, "uneval")) {
        return(list(mapping = value, param = NULL))
    }
    if (is.language(value) || rlang::is_formula(value)) {
        vars <- all.vars(value)
        if (length(vars) != 1L || !vars %in% colnames(data)) {
            stop(sprintf(
                "%s variable '%s' is not available in '%s'...",
                aes_name, paste(vars, collapse = ", "), what
            ), call. = FALSE)
        }
        expr <- rlang::expr(.data[[!!vars]])
        args <- list(expr)
        names(args) <- aes_name
        return(list(mapping = do.call(ggplot2::aes, args), param = NULL))
    }
    list(mapping = NULL, param = value)
}

virus_aesthetics <- function(v_color, v_fill, data) {
    colour <- value_aesthetic(v_color, "colour", data, "virus_info")
    fill <- value_aesthetic(v_fill, "fill", data, "virus_info")
    list(
        mapping = combine_mapping(colour$mapping, fill$mapping),
        colour = colour$param,
        fill = fill$param
    )
}

flow_aesthetics <- function(l_color, l_alpha, l_width, l_linetype, data) {
    colour <- value_aesthetic(l_color, "colour", data, "flow_info")
    alpha <- value_aesthetic(l_alpha, "alpha", data, "flow_info")
    linewidth <- value_aesthetic(l_width, "linewidth", data, "flow_info")
    linetype <- value_aesthetic(l_linetype, "linetype", data, "flow_info")
    list(
        mapping = combine_mapping(colour$mapping, alpha$mapping,
                                  linewidth$mapping, linetype$mapping),
        colour = colour$param,
        alpha = alpha$param,
        linewidth = linewidth$param,
        linetype = linetype$param
    )
}

combine_mapping <- function(...) {
    maps <- list(...)
    out <- ggplot2::aes()
    for (map in maps) {
        if (!is.null(map)) out <- utils::modifyList(out, map)
    }
    out
}

empty_to_null <- function(mapping) {
    if (is.null(mapping) || length(mapping) == 0L) NULL else mapping
}

drop_null <- function(x) {
    x[!vapply(x, is.null, logical(1))]
}

add_position_mapping <- function(mapping) {
    combine_mapping(ggplot2::aes(x = .data$x, y = .data$y), mapping)
}

## ---------------------------------------------------------------------------
## Layer-based edge drawing (used by geom_hybrid() for compatibility)
## ---------------------------------------------------------------------------

seqcombo_edge_layer <- function(g, flow_info, mapping = NULL, params = list(),
                                style = "segment", curvature = 0.15,
                                bend = 0.5, facet_by = NULL) {
    edge <- igraph::as_edgelist(g, names = FALSE)
    if (nrow(edge) == 0L) return(list())

    x <- igraph::vertex_attr(g, "x")
    y <- igraph::vertex_attr(g, "y")
    glyph_radius <- igraph::vertex_attr(g, "glyph_radius")
    if (is.null(glyph_radius)) glyph_radius <- rep(0, length(x))

    ## every style keeps the node centres and lets the geom trim while the
    ## panel is drawn, so the arrow lands on the capsule whatever the figure
    ## size
    data <- flow_info
    data$x <- x[edge[, 1]]
    data$y <- y[edge[, 1]]
    data$x2 <- x[edge[, 2]]
    data$y2 <- y[edge[, 2]]
    data$trim_r0 <- glyph_radius[edge[, 1]]
    data$trim_r1 <- glyph_radius[edge[, 2]]
    data$.edge_id <- seq_len(nrow(data))

    data <- keep_facet_rows(data, g, edge, facet_by)
    if (is.null(data)) return(list())

    arrow <- grid::arrow(length = grid::unit(0.3, "cm"))
    map <- combine_mapping(
        ggplot2::aes(x = .data$x, y = .data$y,
                     xend = .data$x2, yend = .data$y2),
        mapping
    )
    if (style == "elbow") {
        return(list(do.call(geom_virus_path, c(
            list(mapping = map, data = data, arrow = arrow, elbow_bend = bend),
            params
        ))))
    }
    if (style == "curve") {
        return(list(do.call(geom_virus_curve, c(
            list(mapping = map, data = data, arrow = arrow,
                 edge_curvature = curvature),
            params
        ))))
    }
    list(do.call(geom_virus_edge, c(
        list(mapping = map, data = data, arrow = arrow), params
    )))
}


expand_elbow <- function(data, bend = 0.5) {
    n <- nrow(data)
    if (n == 0L) return(data)
    if (length(bend) == 1L && n > 1L) {
        bend <- bend + 0.08 * seq(-(n - 1) / 2, (n - 1) / 2, length.out = n)
    }
    bend <- rep_len(bend, n)
    bend <- pmin(pmax(bend, .Machine$double.eps), 1 - .Machine$double.eps)
    xmid <- data$x + (data$x2 - data$x) * bend
    tol <- 1e-8
    straight <- abs(data$x2 - data$x) < tol | abs(data$y2 - data$y) < tol

    rows <- lapply(seq_len(n), function(i) {
        d <- if (straight[i]) {
            data[rep(i, 2L), , drop = FALSE]
        } else {
            data[rep(i, 4L), , drop = FALSE]
        }
        if (straight[i]) {
            d$x <- c(data$x[i], data$x2[i])
            d$y <- c(data$y[i], data$y2[i])
        } else {
            d$x <- c(data$x[i], xmid[i], xmid[i], data$x2[i])
            d$y <- c(data$y[i], data$y[i], data$y2[i], data$y2[i])
        }
        d$.edge_id <- i
        d
    })
    do.call(rbind, rows)
}

## Drop links whose endpoints sit in different facet panels; the same rule as
## ggtangle's panel filter, for the layers seqcombo draws itself.
keep_facet_rows <- function(data, g, edge, facet_by) {
    if (is.null(facet_by)) return(data)
    if (!facet_by %in% igraph::vertex_attr_names(g)) {
        stop(sprintf("facet column '%s' not available in 'virus_info'...", facet_by),
             call. = FALSE)
    }
    groups <- igraph::vertex_attr(g, facet_by)
    from_group <- groups[edge[, 1]]
    to_group <- groups[edge[, 2]]
    same <- (as.character(from_group) == as.character(to_group)) |
        (is.na(from_group) & is.na(to_group))
    same[is.na(same)] <- FALSE
    data <- data[same, , drop = FALSE]
    if (nrow(data) == 0L) return(NULL)
    data[[facet_by]] <- from_group[same]
    data
}

##' Reassortment links for the low-level interface
##'
##' A thin wrapper around [ggtangle::geom_edge()] that picks the seqcombo link
##' geom for the requested style and trims it while the panel is drawn, so
##' arrowheads end on the capsule. The graph must carry the metrics from
##' [virus_metrics()], which `as_seqcombo_graph()` data goes through in the
##' usual low-level workflow.
##'
##' @param mapping aesthetic mapping for the links, for example
##'   `ggplot2::aes(colour = support)`
##' @param style one of `segment`, `curve` or `elbow`
##' @param curvature curvature of curved links
##' @param bend horizontal bend position of elbow links, between 0 and 1
##' @param arrow arrow specification; defaults to a 0.3 cm arrowhead
##' @param ... further parameters passed to [ggtangle::geom_edge()]
##' @return a ggplot2 layer
##' @export
##' @examples
##' data <- example_seqcombo_data("basic")
##' g <- as_seqcombo_graph(data) |> virus_metrics()
##' ggplot2::ggplot(g, layout = ggtangle::layout_xy) +
##'     geom_virus() +
##'     geom_reassortment_edge(style = "curve")
##' @author Guangchuang Yu
geom_reassortment_edge <- function(mapping = NULL,
                                   style = c("segment", "curve", "elbow"),
                                   curvature = 0.15, bend = 0.5,
                                   arrow = grid::arrow(length = grid::unit(0.3, "cm")),
                                   ...) {
    style <- match.arg(style)
    args <- list(mapping = mapping, style = style, trim = "none",
                 arrow = arrow, ...)
    if (style == "segment") args$geom <- geom_virus_edge
    if (style == "curve") {
        args$geom <- geom_virus_curve
        args$edge_curvature <- curvature
    }
    if (style == "elbow") {
        args$geom <- geom_virus_path
        args$elbow_bend <- bend
    }
    do.call(ggtangle::geom_edge, args)
}
