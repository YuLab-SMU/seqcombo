##' Build a seqcombo object from a table
##'
##' This is the recommended entry point. It accepts either a **long** table
##' (one row per virus-segment record) or a **wide** table (one row per virus,
##' one column per segment) and fills in the parts that can be inferred:
##' segment order, segment names, colours, coordinates, labels and the
##' optional segment-origin legend.
##'
##' @param data a long or wide data frame.
##' @param flows optional reassortment edge table with `from` and `to` columns.
##' @param virus column holding the virus identifier. When omitted, the first
##'   of `virus`, `id`, `strain`, `isolate` or `name` is used.
##' @param segment name of the segment column in a long table. A table without
##'   this column is treated as wide.
##' @param segments character vector of segment columns in a wide table.
##' @param origin column holding the per-segment origin/genotype label in a
##'   long table. When omitted, a `color` column is used if present, otherwise
##'   the segment names are used as labels.
##' @param time optional sampling-time column. It becomes the x axis and is
##'   used by [layout_timeline()]; without it, coordinates are computed with
##'   [set_layout()].
##' @param label `NULL` for no labels, `TRUE` to use the virus id, or a column
##'   name.
##' @param label_position label position; defaults to `"below"` when labels are
##'   requested and `"none"` otherwise.
##' @param segment_order optional segment order for a long table.
##' @param colors,colours optional named colour vector, a function, or a single
##'   fallback colour. By default the built-in host palette is used for labels
##'   and an HCL palette for unknown labels.
##' @param layout `NULL` to infer (timeline when `time` is given, otherwise a
##'   network layout), a layout name/function passed to [set_layout()],
##'   `"timeline"`, or `FALSE` to keep the supplied coordinates.
##' @param x,y optional coordinate columns. They are detected automatically
##'   when named `x`/`y`; `time` is used as x when no x is given.
##' @param keep additional per-virus columns to keep from a long table. By
##'   default, columns that are constant within each virus are kept.
##' @return a `seqcombo_data` object
##' @export
##' @examples
##' long <- data.frame(
##'     virus = rep(c("a", "b", "c"), each = 2),
##'     segment = rep(c("HA", "NA"), 3),
##'     origin = c("Avian", "Avian", "Human", "Human", "Swine", "Human"),
##'     year = rep(c(1990, 2000, 2009), each = 2)
##' )
##' flows <- data.frame(from = c("a", "b"), to = c("c", "c"))
##' seqcombo(long, flows, origin = "origin", time = "year")
##'
##' wide <- data.frame(
##'     virus = c("a", "b", "c"),
##'     year = c(1990, 2000, 2009),
##'     HA = c("Avian", "Human", "Swine"),
##'     NA_seg = c("Avian", "Human", "Human")
##' )
##' seqcombo(wide, flows, segments = c("HA", "NA_seg"), time = "year")
##' @author Guangchuang Yu
seqcombo <- function(data, flows = NULL, virus = NULL, segment = "segment",
                     segments = NULL, origin = NULL, time = NULL,
                     label = NULL, label_position = NULL,
                     segment_order = NULL, colors = NULL,
                     layout = NULL, x = NULL, y = NULL, keep = NULL,
                     colours = NULL) {
    if (!is.data.frame(data)) {
        stop("'data' must be a data frame...", call. = FALSE)
    }
    colors <- resolve_colour_spelling(colours, colors, "colours", "colors", NULL)
    virus <- seqcombo_column(data, virus,
                             c("virus", "id", "strain", "isolate", "name"),
                             "virus")
    is_long <- segment %in% names(data)

    if (is_long) {
        vi <- seqcombo_from_long(
            data, virus = virus, segment = segment, origin = origin,
            time = time, label = label, label_position = label_position,
            segment_order = segment_order, colors = colors,
            x = x, y = y, keep = keep
        )
    } else {
        if (is.null(segments)) {
            stop("a wide table requires 'segments' (the segment column names)...",
                 call. = FALSE)
        }
        if (!is.null(origin)) {
            warning("'origin' is only used for long tables; in a wide table ",
                    "each cell is already the origin label.", call. = FALSE)
        }
        vi <- seqcombo_from_wide(
            data, virus = virus, segments = segments,
            colors = colors, time = time, label = label,
            label_position = label_position, x = x, y = y, keep = keep
        )
    }

    fi <- flows
    if (!is.null(fi)) {
        if (!is.data.frame(fi)) {
            stop("'flows' must be a data frame with 'from' and 'to' columns...",
                 call. = FALSE)
        }
        if (!all(c("from", "to") %in% names(fi))) {
            stop("'flows' must contain 'from' and 'to' columns...", call. = FALSE)
        }
        fi$from <- as.character(fi$from)
        fi$to <- as.character(fi$to)
        validate_flow_info(fi, vi$id)
    }

    has_xy <- all(c("x", "y") %in% colnames(vi)) &&
        !anyNA(vi$x) && !anyNA(vi$y)

    if (identical(layout, FALSE)) {
        ## keep the coordinates in virus_info
    } else if (!is.null(layout) && !identical(layout, "timeline")) {
        vi <- set_layout(vi, fi %||% empty_flow_info(), layout = layout)
    } else if (identical(layout, "timeline") ||
               (!is.null(time) && !has_xy)) {
        if (is.null(time)) {
            stop("'layout = \"timeline\"' requires a 'time' column...",
                 call. = FALSE)
        }
        time_col <- if (time %in% colnames(vi)) time else "x"
        vi <- layout_timeline(vi, fi %||% empty_flow_info(),
                              time_col = time_col, axis = "x", spread = TRUE)
    } else if (!has_xy) {
        vi <- set_layout(vi, fi %||% empty_flow_info(), layout = "nicely")
    }

    as_seqcombo_data(vi, fi)
}

##' Build virus metadata from a wide genotype table
##'
##' One row per virus, one column per segment, and each cell is either an
##' origin/genotype label or a colour. This is the table shape used by most
##' genotype assignment tools.
##'
##' @param data a wide data frame.
##' @param id virus identifier column.
##' @param segments segment column names.
##' @param colors,colours optional colour vector/function; ignored when cells
##'   already contain colours. `colours` is accepted as an alias.
##' @param x,y optional coordinate columns.
##' @param label `NULL`, `TRUE`, or a column name.
##' @param label_position label position.
##' @param keep additional per-virus columns to keep. By default all columns
##'   that are not segment/id/coordinate/label columns are kept.
##' @return a `virus_info` data frame
##' @export
##' @author Guangchuang Yu
build_virus_info_from_wide <- function(data, id = NULL, segments,
                                       colors = NULL, x = NULL, y = NULL,
                                       label = NULL, label_position = NULL,
                                       keep = NULL, colours = NULL) {
    if (!is.data.frame(data)) {
        stop("'data' must be a data frame...", call. = FALSE)
    }
    colors <- resolve_colour_spelling(colours, colors, "colours", "colors", NULL)
    id <- seqcombo_column(data, id,
                          c("virus", "id", "strain", "isolate", "name"),
                          "virus")
    if (missing(segments) || is.null(segments) || length(segments) == 0L) {
        stop("'segments' must list the segment columns...", call. = FALSE)
    }
    if (!all(segments %in% colnames(data))) {
        missing <- setdiff(segments, colnames(data))
        stop(sprintf("segment columns not found: %s",
                     paste(missing, collapse = ", ")), call. = FALSE)
    }

    ids <- as.character(data[[id]])
    if (anyNA(ids) || any(!nzchar(ids))) {
        stop("virus ids must not be missing or empty...", call. = FALSE)
    }
    if (anyDuplicated(ids)) {
        stop("virus ids must be unique...", call. = FALSE)
    }

    cells <- lapply(seq_len(nrow(data)), function(i) {
        as.character(unlist(data[i, segments, drop = FALSE], use.names = FALSE))
    })
    bad <- vapply(cells, function(v) anyNA(v) || any(!nzchar(v)), logical(1))
    if (any(bad)) {
        stop("segment cells must not be missing or empty...", call. = FALSE)
    }

    if (is_color_vector(unlist(cells, use.names = FALSE))) {
        segment_color <- cells
        segment_origin <- NULL
    } else {
        labels <- unique(unlist(cells, use.names = FALSE))
        palette <- seqcombo_palette(labels, colors)
        segment_color <- lapply(cells, function(v) unname(palette[v]))
        segment_origin <- cells
    }

    label_info <- resolve_label(data, ids, label)
    label_name <- label_info$name
    label_values <- label_info$values
    lp <- resolve_label_position(label_values, label_position)

    meta <- colnames(data)
    meta <- setdiff(meta, c(id, segments))
    if (!is.null(label_name)) meta <- setdiff(meta, label_name)
    if (!is.null(keep)) {
        missing <- setdiff(keep, colnames(data))
        if (length(missing)) {
            stop(sprintf("columns not found: %s", paste(missing, collapse = ", ")),
                 call. = FALSE)
        }
        meta <- keep
    }

    args <- list(
        id = ids,
        segment_color = segment_color,
        segment_name = rep(list(as.character(segments)), length(ids)),
        segment_origin = segment_origin,
        label = label_values,
        label_position = lp
    )
    if (!is.null(x)) args$x <- data[[x]]
    if (!is.null(y)) args$y <- data[[y]]
    for (col in meta) args[[col]] <- data[[col]]

    do.call(build_virus_info, args)
}

## ---------------------------------------------------------------------------
## internal helpers
## ---------------------------------------------------------------------------

seqcombo_column <- function(data, column, candidates, what) {
    if (is.null(column)) {
        hit <- intersect(candidates, colnames(data))
        if (length(hit) == 0L) {
            stop(sprintf("could not find a %s column; supply it explicitly...",
                         what), call. = FALSE)
        }
        column <- hit[1]
    }
    if (!column %in% colnames(data)) {
        stop(sprintf("column '%s' not found in the data...", column),
             call. = FALSE)
    }
    column
}

seqcombo_palette <- function(labels, colors = NULL) {
    labels <- unique(as.character(labels))
    if (is.function(colors)) colors <- colors(labels)
    if (is.null(colors)) {
        return(seqcombo_host_palette(labels))
    }

    colors <- as.character(colors)
    if (is.null(names(colors))) {
        if (length(colors) == 1L) {
            colors <- rep(colors, length(labels))
        } else if (length(colors) < length(labels)) {
            stop("'colors' must have a colour for every label...", call. = FALSE)
        }
        names(colors) <- labels[seq_along(colors)]
    }

    missing <- setdiff(labels, names(colors))
    if (length(missing) > 0L) {
        colors <- c(colors, seqcombo_host_palette(missing))
    }
    colors[labels]
}

is_color_vector <- function(x) {
    x <- as.character(x)
    length(x) > 0L && all(!is.na(x) &
        (grepl("^#", x) | x %in% grDevices::colors()))
}

seqcombo_from_long <- function(data, virus, segment, origin, time, label,
                               label_position, segment_order, colors, x, y,
                               keep) {
    color_col <- intersect(c("color", "colour"), colnames(data))
    color_col <- if (length(color_col)) color_col[1] else NULL

    if (!is.null(origin) && !origin %in% colnames(data)) {
        stop(sprintf("origin column '%s' not found...", origin), call. = FALSE)
    }

    if (!is.null(color_col)) {
        data$.seqcombo_color <- as.character(data[[color_col]])
        origin_col <- origin
    } else {
        labels <- if (!is.null(origin)) data[[origin]] else data[[segment]]
        palette <- seqcombo_palette(labels, colors)
        data$.seqcombo_color <- unname(palette[as.character(labels)])
        data$.seqcombo_origin <- as.character(labels)
        origin_col <- ".seqcombo_origin"
    }
    if (!is.null(origin)) origin_col <- origin

    xcol <- x %||% if ("x" %in% colnames(data)) "x" else NULL
    ycol <- y %||% if ("y" %in% colnames(data)) "y" else NULL
    if (is.null(xcol) && !is.null(time)) xcol <- time

    label_info <- resolve_label(data, as.character(data[[virus]]), label)
    label_col <- label_info$name
    if (!is.null(label_col) && identical(label_col, ".seqcombo_label")) {
        data$.seqcombo_label <- label_info$values
    }
    lp <- resolve_label_position(label_info$values, label_position)

    auto_keep <- setdiff(
        colnames(data),
        c(virus, segment, color_col, origin, xcol, ycol,
          label_col, ".seqcombo_color", ".seqcombo_origin")
    )
    if (is.null(keep)) {
        keep <- auto_keep[vapply(auto_keep, function(col) {
            values <- data[[col]]
            all(tapply(values, data[[virus]], function(z) {
                length(unique(z[!is.na(z)])) <= 1L
            }))
        }, logical(1))]
    } else {
        missing <- setdiff(keep, colnames(data))
        if (length(missing)) {
            stop(sprintf("columns not found: %s", paste(missing, collapse = ", ")),
                 call. = FALSE)
        }
    }
    if (!is.null(time) && time %in% colnames(data)) keep <- union(keep, time)

    args <- list(
        data = data,
        id = virus,
        segment = segment,
        color = ".seqcombo_color",
        x = xcol,
        y = ycol,
        keep = keep,
        segment_order = segment_order,
        segment_origin = origin_col,
        label = label_col,
        label_position = lp
    )
    do.call(build_virus_info_from_long, args)
}

seqcombo_from_wide <- function(data, virus, segments, colors, time, label,
                               label_position, x, y, keep) {
    xcol <- x %||% if ("x" %in% colnames(data)) "x" else NULL
    ycol <- y %||% if ("y" %in% colnames(data)) "y" else NULL
    if (is.null(xcol) && !is.null(time)) xcol <- time

    args <- list(
        data = data,
        id = virus,
        segments = segments,
        colors = colors,
        x = xcol,
        y = ycol,
        label = label,
        label_position = label_position,
        keep = keep
    )
    do.call(build_virus_info_from_wide, args)
}

resolve_label <- function(data, ids, label) {
    if (is.null(label) || identical(label, FALSE)) {
        return(list(name = NULL, values = NULL))
    }
    if (isTRUE(label)) {
        return(list(name = ".seqcombo_label", values = ids))
    }
    if (!is.character(label) || length(label) != 1L) {
        stop("'label' must be NULL, TRUE, or a column name...", call. = FALSE)
    }
    if (!label %in% colnames(data)) {
        stop(sprintf("label column '%s' not found...", label), call. = FALSE)
    }
    list(name = label, values = data[[label]])
}

resolve_label_position <- function(label, label_position) {
    if (is.null(label)) return(NULL)
    if (is.null(label_position)) return("below")
    label_position
}

empty_flow_info <- function() {
    data.frame(from = character(), to = character(), stringsAsFactors = FALSE)
}
