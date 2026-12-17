##' Convert seqcombo data to an igraph object
##'
##' The graph is the single representation used by the plotting engine:
##' viruses become vertices and reassortment flows become directed edges.
##' Every per-virus or per-flow column is carried over as a vertex or edge
##' attribute, so metadata can be mapped to aesthetics and used by any
##' `igraph`/`ggtangle` layout.
##'
##' @param x a `seqcombo_data` object or a `virus_info` data frame
##' @param flow_info optional `flow_info` when `x` is a `virus_info` data frame
##' @return an igraph object; when the coordinates are present, the glyph
##'   metrics from [virus_metrics()] are attached so the graph can be plotted
##'   directly
##' @export
##' @examples
##' data <- example_seqcombo_data()
##' g <- as_seqcombo_graph(data)
##' igraph::vcount(g)
##' igraph::ecount(g)
##' @author Guangchuang Yu
as_seqcombo_graph <- function(x, flow_info = NULL) {
    data <- normalize_seqcombo_input(x, flow_info)
    virus_info <- data$virus_info
    flow_info <- data$flow_info

    validate_virus_info(virus_info, require_coordinates = FALSE)
    validate_segment_color(virus_info)
    validate_segment_name(virus_info)
    validate_segment_origin(virus_info)
    if (!is.null(flow_info)) {
        validate_flow_info(flow_info, virus_info$id)
    }

    ids <- as.character(virus_info$id)
    if (anyNA(ids) || any(!nzchar(ids))) {
        stop("'virus_info$id' must not contain missing or empty values...", call. = FALSE)
    }
    if (anyDuplicated(ids)) {
        stop("'virus_info$id' must be unique...", call. = FALSE)
    }

    vertices <- data.frame(name = ids, stringsAsFactors = FALSE)
    vertex_cols <- setdiff(
        colnames(virus_info),
        c("id", "segment_color", "segment_name", "segment_origin")
    )
    for (col in vertex_cols) {
        vertices[[col]] <- virus_info[[col]]
    }

    if (is.null(flow_info) || nrow(flow_info) == 0L) {
        edges <- data.frame(from = character(), to = character(),
                            stringsAsFactors = FALSE)
    } else {
        edges <- data.frame(
            from = as.character(flow_info$from),
            to = as.character(flow_info$to),
            stringsAsFactors = FALSE
        )
        for (col in setdiff(colnames(flow_info), c("from", "to"))) {
            edges[[col]] <- flow_info[[col]]
        }
    }

    g <- igraph::graph_from_data_frame(edges, directed = TRUE, vertices = vertices)

    idx <- match(igraph::V(g)$name, ids)
    for (col in intersect(c("segment_color", "segment_name", "segment_origin"),
                          colnames(virus_info))) {
        value <- virus_info[[col]][idx]
        if (is.list(value)) value <- as.list(unclass(value))
        g <- igraph::set_vertex_attr(g, col, value = value)
    }
    for (col in setdiff(colnames(flow_info), c("from", "to"))) {
        value <- flow_info[[col]]
        if (is.list(value)) value <- as.list(unclass(value))
        g <- igraph::set_edge_attr(g, col, value = value)
    }

    ## a graph with coordinates is ready to plot: attach the glyph metrics so
    ## geom_virus() and the link geoms agree without an extra call. Call
    ## virus_metrics(asp = ...) afterwards to change the stretch.
    if (all(c("x", "y") %in% igraph::vertex_attr_names(g))) {
        x_attr <- igraph::vertex_attr(g, "x")
        y_attr <- igraph::vertex_attr(g, "y")
        if (!anyNA(x_attr) && !anyNA(y_attr)) {
            g <- virus_metrics(g)
        }
    }

    g
}

##' Compute virus glyph metrics
##'
##' Glyph drawing and edge trimming need the same numbers: the radius of each
##' virus glyph in x and y data units, and the anchor of its label. This helper
##' computes them once and stores them as `rx`, `ry`, `glyph_radius` and
##' `label_*` vertex attributes (and `trim_r0`/`trim_r1` edge attributes), so
##' [geom_virus()] and the link geoms ([geom_virus_edge()] and friends) agree.
##'
##' @param graph an igraph object created by [as_seqcombo_graph()]
##' @param asp vertical stretch of the glyph; `asp > 1` gives taller glyphs
##'   and `asp < 1` gives flatter ones
##' @param shape one of `ellipse` or `hexagon`
##' @return the graph with `rx`/`ry` (and label anchor) vertex attributes
##' @export
##' @examples
##' g <- as_seqcombo_graph(example_seqcombo_data())
##' g <- virus_metrics(g)
##' igraph::vertex_attr(g, "rx")
##' @author Guangchuang Yu
virus_metrics <- function(graph, asp = 1, shape = c("ellipse", "hexagon")) {
    shape <- match.arg(shape)
    if (!inherits(graph, "igraph")) {
        stop("'graph' must be an igraph object...", call. = FALSE)
    }
    if (!all(c("x", "y") %in% igraph::vertex_attr_names(graph))) {
        stop("'x' and 'y' vertex attributes are required...", call. = FALSE)
    }

    x <- igraph::vertex_attr(graph, "x")
    y <- igraph::vertex_attr(graph, "y")
    if (anyNA(x) || anyNA(y)) {
        stop("vertex coordinates must not be missing...", call. = FALSE)
    }
    size <- igraph::vertex_attr(graph, "virus_size")
    if (is.null(size)) size <- rep(1, length(x))

    metrics <- glyph_metrics(
        x = x, y = y, size = size,
        asp = asp, shape = shape
    )
    igraph::V(graph)$rx <- metrics$rx
    igraph::V(graph)$ry <- metrics$ry

    ## Screen radius of the glyph, in units of the shorter side of the panel.
    ## The edge layer trims links to this radius at draw time, so the arrow
    ## ends exactly on the capsule whatever the figure size.
    xr <- diff(range(x))
    yr <- diff(range(y))
    if (!is.finite(xr) || xr <= 0) xr <- 1
    if (!is.finite(yr) || yr <= 0) yr <- 1
    asp_used <- asp
    if (!is.finite(asp_used) || asp_used <= 0) asp_used <- 1
    radius <- sqrt((metrics$rx / xr) * (metrics$ry / yr) / asp_used)
    igraph::V(graph)$glyph_radius <- radius

    ## links are trimmed to the same radius while the panel is drawn
    edges <- igraph::as_edgelist(graph, names = FALSE)
    if (nrow(edges) > 0L) {
        graph <- igraph::set_edge_attr(graph, "trim_r0", value = radius[edges[, 1]])
        graph <- igraph::set_edge_attr(graph, "trim_r1", value = radius[edges[, 2]])
    }

    if (all(c("label", "label_position") %in% igraph::vertex_attr_names(graph))) {
        anchors <- label_anchors(
            x = x, y = y,
            rx = metrics$rx, ry = metrics$ry,
            label_position = igraph::vertex_attr(graph, "label_position")
        )
        igraph::V(graph)$label_x <- anchors$x
        igraph::V(graph)$label_y <- anchors$y
        igraph::V(graph)$label_hjust <- anchors$hjust
        igraph::V(graph)$label_vjust <- anchors$vjust
    }

    graph
}

## Radius of a virus glyph in data units, used to trim links and to place the
## bands inside the capsule. The radius follows its own data axis, so the
## ellipse has the same proportion as the data ranges and looks round on a
## square panel; `asp` stretches it vertically. The formula is continuous in
## `asp`, which an earlier axis-switching version was not.
##
## The shape only changes the outline that is drawn, not the radius: an
## ellipse and a hexagon of the same size occupy the same space.
glyph_metrics <- function(x, y, size = NULL, asp = 1,
                          shape = c("ellipse", "hexagon")) {
    match.arg(shape)
    n <- length(x)
    if (is.null(size)) size <- rep(1, n)
    size <- rep_len(size, n)
    xr <- diff(range(x, na.rm = TRUE))
    yr <- diff(range(y, na.rm = TRUE))
    glyph_metrics_range(xr, yr, size = size, asp = asp)
}

## Half the diameter of a size-1 glyph as a fraction of its data range. The
## layout uses the same number to space viruses, so change it in one place.
glyph_radius_fraction <- function(size = 1) {
    sqrt(3) / 2 / 20 * size
}

glyph_metrics_range <- function(xr, yr, size = 1, asp = 1) {
    size <- as.numeric(size)
    size[is.na(size) | size <= 0] <- 1
    if (!is.finite(xr) || xr <= 0) xr <- 1
    if (!is.finite(yr) || yr <= 0) yr <- 1
    if (!is.finite(asp) || asp <= 0) asp <- 1

    list(
        rx = glyph_radius_fraction(size) * xr,
        ry = glyph_radius_fraction(size) * yr * asp,
        asp = asp
    )
}

## Label anchor just outside the glyph.
label_anchors <- function(x, y, rx, ry, label_position) {
    n <- length(x)
    position <- tolower(as.character(rep_len(label_position, n)))
    position[is.na(position)] <- "none"

    x_range <- diff(range(x, na.rm = TRUE))
    y_range <- diff(range(y, na.rm = TRUE))
    if (!is.finite(x_range) || x_range <= 0) x_range <- 1
    if (!is.finite(y_range) || y_range <= 0) y_range <- 1
    xadj <- x_range * 0.02
    yadj <- y_range * 0.02

    out_x <- x
    out_y <- y
    hjust <- rep(0.5, n)
    vjust <- rep(0.5, n)

    i <- position == "left"
    out_x[i] <- x[i] - rx[i] - xadj
    hjust[i] <- 1

    i <- position == "right"
    out_x[i] <- x[i] + rx[i] + xadj
    hjust[i] <- 0

    i <- position == "below"
    out_y[i] <- y[i] - ry[i] - yadj
    vjust[i] <- 1

    i <- position == "upper"
    out_y[i] <- y[i] + ry[i] + yadj
    vjust[i] <- 0

    data.frame(x = out_x, y = out_y, hjust = hjust, vjust = vjust)
}

## Add the metrics to a data frame (used by geom_virus() when the graph was
## not pre-processed with virus_metrics()). `x_range`/`y_range` let a layer
## share one size across facets; they are data ranges, never panel ranges,
## because a flipped or non-linear panel has a different panel range per axis.
add_glyph_metrics <- function(data, asp = 1, shape = "ellipse",
                              x_range = NULL, y_range = NULL, size = NULL) {
    if (all(c("rx", "ry") %in% colnames(data))) {
        if (all(c("label", "label_position") %in% colnames(data)) &&
            !all(c("label_x", "label_y") %in% colnames(data))) {
            anchors <- label_anchors(data$x, data$y, data$rx, data$ry,
                                     data$label_position)
            data$label_x <- anchors$x
            data$label_y <- anchors$y
            data$label_hjust <- anchors$hjust
            data$label_vjust <- anchors$vjust
        }
        return(data)
    }

    x <- data$x
    y <- data$y
    if (is.null(x_range)) x_range <- range(x, na.rm = TRUE)
    if (is.null(y_range)) y_range <- range(y, na.rm = TRUE)
    if (is.null(size)) {
        size <- if ("virus_size" %in% colnames(data)) data$virus_size else 1
    }
    size <- rep_len(size, nrow(data))

    ## Size from the ranges directly, so facets and flipped panels agree on one
    ## size instead of resizing from whatever subset a panel happens to hold.
    metrics <- glyph_metrics_range(diff(x_range), diff(y_range), size, asp)
    data$rx <- metrics$rx
    data$ry <- metrics$ry

    if (all(c("label", "label_position") %in% colnames(data))) {
        anchors <- label_anchors(data$x, data$y, data$rx, data$ry,
                                 data$label_position)
        data$label_x <- anchors$x
        data$label_y <- anchors$y
        data$label_hjust <- anchors$hjust
        data$label_vjust <- anchors$vjust
    }

    data
}
