##' Set layout for reassortment plot
##'
##' @title set_layout
##' @param virus_info virus information
##' @param flow_info flow information
##' @param layout a layout function or a layout name accepted by
##'   [ggtangle::graph_layout()] (`"nicely"`, `"with_fr"`, `"circular"`, ...)
##' @param preserve_x whether to preserve existing x coordinates and only update y
##' @param preserve_y whether to preserve existing y coordinates and only update x
##' @param spread whether to evenly spread viruses sharing the same preserved
##' coordinate along the other axis (useful when many viruses share the same
##' time point)
##' @return updated `virus_info`
##' @export
##' @author Guangchuang Yu
set_layout <- function(virus_info, flow_info, layout = "layout_nicely",
                       preserve_x = FALSE, preserve_y = FALSE,
                       spread = FALSE) {
    if (preserve_x && preserve_y) {
        stop("'preserve_x' and 'preserve_y' cannot both be TRUE...",
             call. = FALSE)
    }

    validate_virus_info(virus_info, require_coordinates = FALSE)
    validate_flow_info(flow_info, virus_info$id)

    if (preserve_x && !"x" %in% colnames(virus_info)) {
        stop("'x' column is required when 'preserve_x = TRUE'...",
             call. = FALSE)
    }
    if (preserve_y && !"y" %in% colnames(virus_info)) {
        stop("'y' column is required when 'preserve_y = TRUE'...",
             call. = FALSE)
    }

    g <- as_seqcombo_graph(virus_info, flow_info)
    ## `igraph::layout_nicely()` reuses stored `x`/`y` vertex attributes.
    ## set_layout() is asked to compute fresh coordinates, so drop them first.
    for (axis in c("x", "y")) {
        if (axis %in% igraph::vertex_attr_names(g)) {
            g <- igraph::delete_vertex_attr(g, axis)
        }
    }
    coord <- ggtangle::graph_layout(g, layout)
    i <- match(as.character(igraph::V(g)$name), as.character(virus_info$id))

    if (!"x" %in% colnames(virus_info)) {
        virus_info$x <- NA_real_
    }
    if (!"y" %in% colnames(virus_info)) {
        virus_info$y <- NA_real_
    }

    layout_x <- max(coord[, 1]) - coord[, 1]
    layout_y <- max(coord[, 2]) - coord[, 2]

    if (!preserve_x) {
        virus_info$x[i] <- layout_x
    }
    if (!preserve_y) {
        virus_info$y[i] <- layout_y
    }
    if (spread && preserve_x) {
        virus_info$y[i] <- spread_grouped_values(layout_y, virus_info$x[i])
    }
    if (spread && preserve_y) {
        virus_info$x[i] <- spread_grouped_values(layout_x, virus_info$y[i])
    }

    virus_info
}


##' Arrange values into compact local spreads, grouped by `groups`
##'
##' Each group gets one centre line; values inside the group are spread around
##' that centre, preserving their relative order. This keeps timeline layouts
##' tighter than global slotting while still separating viruses that share a
##' time point.
##'
##' @noRd
spread_grouped_values <- function(values, groups, step = 0.45) {
    n <- length(values)
    stopifnot(n == length(groups))

    groups_chr <- as.character(groups)
    groups_chr[is.na(groups_chr)] <- "__NA__"
    levels_sorted <- sort_unique_key(groups_chr)
    ord <- order(match(groups_chr, levels_sorted), values)

    breaks <- rle(groups_chr[ord])
    res <- numeric(n)
    centres <- rev(seq_along(breaks$lengths))
    start <- 1
    for (j in seq_along(breaks$lengths)) {
        k <- breaks$lengths[j]
        idx <- ord[start:(start + k - 1)]
        ## keep the whole group inside one gap, otherwise large groups collide
        local_step <- min(step, 0.9 / k)
        offset <- ((k - 1) / 2 - seq_len(k) + 1) * local_step
        res[idx] <- centres[j] + offset
        start <- start + k
    }
    res
}

sort_unique_key <- function(chr) {
    u <- unique(chr)
    num <- suppressWarnings(as.numeric(u))
    if (!anyNA(num)) {
        return(u[order(num)])
    }
    sort(u)
}


##' Layout reassortment plots on a timeline
##'
##' Keep temporal coordinates on one axis and automatically place viruses on the
##' other axis.
##'
##' @title layout_timeline
##' @param virus_info virus information
##' @param flow_info flow information
##' @param time_col column name in `virus_info` that contains temporal order
##' @param axis which axis should preserve time, one of `x` or `y`
##' @param decreasing whether to reverse the automatically computed axis
##' @param spread whether to spread viruses sharing the same time point along
##'   the other axis, leaving room for the capsules so they do not overlap
##' @param asp vertical stretch of the glyph, as passed to `hybrid_plot()`; the
##'   spread follows the capsule only when it knows the stretch
##' @return updated `virus_info`
##' @export
##' @author Guangchuang Yu
layout_timeline <- function(virus_info, flow_info, time_col = "x",
                            axis = c("x", "y"), decreasing = FALSE,
                            spread = TRUE, asp = 1) {
    axis <- match.arg(axis)
    if (!time_col %in% colnames(virus_info)) {
        stop(sprintf("'%s' column is required in 'virus_info'...", time_col))
    }

    preserve_x <- axis == "x"
    preserve_y <- axis == "y"
    virus_info <- set_layout(
        virus_info = virus_info,
        flow_info = flow_info,
        preserve_x = preserve_x,
        preserve_y = preserve_y,
        spread = FALSE
    )

    virus_info[[axis]] <- virus_info[[time_col]]
    other_axis <- if (axis == "x") "y" else "x"
    if (spread) {
        sizes <- if ("virus_size" %in% colnames(virus_info)) {
            virus_info$virus_size
        } else {
            1
        }
        ## the free axis is the glyph's y only when time is on x, and `asp`
        ## stretches the glyph along its own y
        virus_info[[other_axis]] <- spread_by_size(
            virus_info[[other_axis]], virus_info[[axis]], sizes,
            asp = if (axis == "x") asp else 1
        )
    }
    if (decreasing) {
        virus_info[[other_axis]] <- max(virus_info[[other_axis]], na.rm = TRUE) -
            virus_info[[other_axis]]
    }

    virus_info
}

##' Place viruses along the free axis so that they do not overlap
##'
##' The glyph radius is a fixed fraction of the range of this axis, so the
##' spacing has to be a fraction of the range too: laying the viruses out in
##' relative positions and normalising at the end keeps the gap proportional to
##' the capsule. Viruses that share a time point are pushed apart by their own
##' sizes; different time points get an extra gap between groups.
##'
##' @noRd
spread_by_size <- function(values, groups, sizes, gap = 1.15,
                           group_gap = 0.08, asp = 1) {
    n <- length(values)
    stopifnot(n == length(groups), n == length(sizes))
    sizes <- as.numeric(rep_len(sizes, n))
    sizes[is.na(sizes) | sizes <= 0] <- 1

    groups_chr <- as.character(groups)
    groups_chr[is.na(groups_chr)] <- "__NA__"
    levels_sorted <- sort_unique_key(groups_chr)
    ord <- order(match(groups_chr, levels_sorted), values)

    g <- groups_chr[ord]
    s <- sizes[ord]
    position <- numeric(n)
    ## half the diameter of a size-1 glyph, as a fraction of the range: two
    ## radii make one diameter, see glyph_metrics_range(). The spread assumes
    ## the panel is at least as wide as it is tall; a taller panel only makes
    ## the capsules smaller than the spacing here, never larger.
    radius <- glyph_radius_fraction(1) * asp
    position[1] <- s[1] * radius
    for (i in seq(2, n)) {
        step <- radius * gap * (s[i - 1] + s[i])
        if (g[i] != g[i - 1]) step <- step + group_gap
        position[i] <- position[i - 1] + step
    }
    position <- position / max(position)

    ## keep the free axis on a readable scale: one unit per time point, as the
    ## group layout used to be
    groups_n <- length(levels_sorted)
    out <- numeric(n)
    ## the earliest time point sits at the top, as it did before
    out[ord] <- (1 - position) * groups_n
    out
}
