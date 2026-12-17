##' Segment-origin legend
##'
##' Build a grob that maps a segment-origin label (host, lineage, ...) to the
##' colour used for that band. `autoplot(..., segment_legend = TRUE)` now uses a
##' ggplot2 legend; this grob is kept for manual annotation when needed.
##'
##' The input can be a named colour vector (`label = colour`) or a data frame
##' with `label` and `colour` columns.
##'
##' @param colours named character vector of colours, or a data frame with
##'   `label` and `colour` columns
##' @param labels labels; defaults to `names(colours)`
##' @param title legend title, or `NULL` for no title
##' @param text_size text size in ggplot2 units
##' @param key_width width of the colour key, in npc
##' @param background background colour of the legend, or `NULL`/`NA` for a
##'   transparent legend
##' @return a grob
##' @export
##' @examples
##' segment_legend(c(Avian = "#4DBBD5", Human = "#E64B35"))
##' @author Guangchuang Yu
segment_legend <- function(colours, labels = names(colours),
                           title = "Segment origin",
                           text_size = 3.88, key_width = 0.12,
                           background = "white") {
    if (is.data.frame(colours)) {
        labels <- as.character(colours$label)
        colours <- as.character(colours$colour)
    } else {
        if (is.null(labels)) labels <- names(colours)
        colours <- as.character(colours)
        labels <- as.character(labels)
    }

    n <- length(labels)
    if (n == 0L) {
        stop("'colours' must contain at least one entry...", call. = FALSE)
    }
    if (length(colours) != n) {
        stop("'colours' and 'labels' must have the same length...", call. = FALSE)
    }

    has_title <- !is.null(title) && nzchar(title)
    heights <- c(if (has_title) 1.4, rep(1, n))
    total <- sum(heights)
    cum <- cumsum(heights) / total
    upper <- c(0, cum[-length(cum)])
    centres <- 1 - (upper + cum) / 2

    key_y <- if (has_title) centres[-1] else centres
    key_height <- (1 / total) * 0.62

    children <- list(
        grid::rectGrob(
            x = 0.02, y = key_y,
            width = key_width, height = key_height,
            just = "left",
            default.units = "npc",
            gp = grid::gpar(fill = colours, col = NA)
        ),
        grid::textGrob(
            labels,
            x = 0.02 + key_width + 0.06, y = key_y,
            just = "left",
            default.units = "npc",
            gp = grid::gpar(fontsize = text_size * ggplot2::.pt)
        )
    )
    if (!is.null(background) && !is.na(background)) {
        children <- c(
            list(grid::rectGrob(
                x = 0, y = 0, width = 1, height = 1,
                just = c("left", "bottom"),
                default.units = "npc",
                gp = grid::gpar(fill = background, col = NA)
            )),
            children
        )
    }
    if (has_title) {
        children <- c(
            children,
            list(grid::textGrob(
                title,
                x = 0.02, y = centres[1],
                just = "left",
                default.units = "npc",
                gp = grid::gpar(
                    fontsize = text_size * ggplot2::.pt,
                    fontface = "bold"
                )
            ))
        )
    }

    do.call(grid::grobTree, children)
}

## Pair each segment colour with its origin label, across all viruses. Only
## one colour per label is kept; conflicting pairs are reported because the
## bands would then mean different things in different viruses.
segment_legend_data <- function(virus_info) {
    if (!"segment_origin" %in% colnames(virus_info)) return(NULL)
    if (!"segment_color" %in% colnames(virus_info)) return(NULL)

    pairs <- lapply(seq_len(nrow(virus_info)), function(i) {
        origin <- as.character(virus_info$segment_origin[[i]])
        colour <- as.character(virus_info$segment_color[[i]])
        n <- min(length(origin), length(colour))
        if (n == 0L) return(NULL)
        data.frame(
            label = origin[seq_len(n)],
            colour = colour[seq_len(n)],
            stringsAsFactors = FALSE
        )
    })
    pairs <- do.call(rbind, pairs)
    if (is.null(pairs) || nrow(pairs) == 0L) return(NULL)

    keep <- !is.na(pairs$label) & !is.na(pairs$colour) & nzchar(pairs$label)
    pairs <- unique(pairs[keep, , drop = FALSE])
    if (nrow(pairs) == 0L) return(NULL)

    conflict <- duplicated(pairs$label)
    if (any(conflict)) {
        warning("the same segment origin is drawn with more than one colour; ",
                "the first colour is used for the bands and the legend.",
                call. = FALSE)
        pairs <- pairs[!duplicated(pairs$label), , drop = FALSE]
    }
    pairs
}

add_segment_origin_guide <- function(plot, virus_info,
                                     title = "Segment origin",
                                     position = "auto") {
    position <- match.arg(
        position, c("auto", "bottomright", "bottomleft", "topright", "topleft")
    )
    pairs <- segment_legend_data(virus_info)
    if (is.null(pairs) || nrow(pairs) == 0L) {
        warning("`segment_legend = TRUE` requires a 'segment_origin' column in 'virus_info'.",
                call. = FALSE)
        return(plot)
    }

    is_band <- vapply(plot$layers, function(layer)
        any(class(layer$geom) == "GeomVirusBand"), logical(1))
    for (i in which(is_band)) plot$layers[[i]]$show.legend <- TRUE

    guide_index <- which(vapply(plot$scales$scales, function(scale)
        "segment_fill" %in% scale$aesthetics, logical(1)))
    if (length(guide_index) == 0L) {
        plot <- plot + ggplot2::scale_discrete_manual(
            aesthetics = "segment_fill",
            values = stats::setNames(pairs$colour, pairs$label),
            breaks = pairs$label, drop = FALSE, guide = "none"
        )
        guide_index <- which(vapply(plot$scales$scales, function(scale)
            "segment_fill" %in% scale$aesthetics, logical(1)))
    }
    plot$scales$scales[[guide_index[1]]]$guide <- ggplot2::guide_legend(
        order = 99, title = title
    )

    faceted <- inherits(plot$facet, "FacetWrap") ||
        inherits(plot$facet, "FacetGrid")
    if (position == "auto") {
        ## an inside key would be drawn in every panel, so keep it outside
        ## there; otherwise use a corner only when it is really empty
        corner <- if (faceted) NA_character_ else emptiest_corner(virus_info)
        position <- if (is.na(corner)) "right" else corner
    }

    if (position == "right") {
        return(plot + ggplot2::theme(
            legend.position = "right",
            legend.title = ggplot2::element_text(face = "bold")
        ))
    }

    corner <- switch(
        position,
        bottomright = c(0.99, 0.01),
        bottomleft = c(0.01, 0.01),
        topright = c(0.99, 0.99),
        topleft = c(0.01, 0.99)
    )
    justify <- c(
        bottomright = 1, bottomleft = 0, topright = 1, topleft = 0
    )[[position]]
    plot + ggplot2::theme(
        legend.position = "inside",
        legend.position.inside = corner,
        legend.justification.inside = c(justify, if (corner[2] > 0.5) 1 else 0),
        legend.title = ggplot2::element_text(face = "bold")
    )
}

## An empty corner of the panel, so an inside key covers no data. Viruses and
## their label anchors count as occupants. Returns NA when every corner is
## taken: the key then belongs outside the panel.
emptiest_corner <- function(virus_info) {
    x <- virus_info$x
    y <- virus_info$y
    if (anyNA(x) || anyNA(y) || diff(range(x)) == 0 || diff(range(y)) == 0) {
        return(NA_character_)
    }
    points <- data.frame(x = x, y = y)
    if (all(c("label", "label_position") %in% colnames(virus_info))) {
        size <- if ("virus_size" %in% colnames(virus_info)) {
            virus_info$virus_size
        } else {
            1
        }
        metrics <- glyph_metrics(x, y, size = size)
        anchors <- label_anchors(x, y, metrics$rx, metrics$ry,
                                 virus_info$label_position)
        shown <- !is.na(virus_info$label) &
            tolower(as.character(virus_info$label_position)) != "none"
        if (any(shown)) {
            points <- rbind(points,
                            data.frame(x = anchors$x[shown], y = anchors$y[shown]))
        }
    }
    counts <- vapply(
        c("bottomright", "bottomleft", "topright", "topleft"),
        function(corner) {
            right <- if (grepl("right$", corner)) {
                points$x > stats::median(points$x)
            } else {
                points$x <= stats::median(points$x)
            }
            top <- if (grepl("^top", corner)) {
                points$y > stats::median(points$y)
            } else {
                points$y <= stats::median(points$y)
            }
            sum(right & top)
        },
        integer(1)
    )
    best <- names(counts)[which.min(counts)]
    if (counts[[best]] > 0L) NA_character_ else best
}
