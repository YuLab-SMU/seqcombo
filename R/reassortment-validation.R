validate_virus_info <- function(virus_info, require_coordinates = TRUE) {
    require_col <- c("id", "segment_color")
    missing_col <- setdiff(require_col, colnames(virus_info))
    if (length(missing_col) > 0) {
        stop("'id' and 'segment_color' columns are required in 'virus_info'...",
             call. = FALSE)
    }

    if (anyNA(virus_info$id) || any(!nzchar(as.character(virus_info$id)))) {
        stop("'virus_info$id' must not contain missing or empty values...",
             call. = FALSE)
    }

    if (require_coordinates) {
        coord_col <- c("x", "y")
        missing_coord <- setdiff(coord_col, colnames(virus_info))
        if (length(missing_coord) > 0) {
            stop("'x' and 'y' columns are required in 'virus_info'...",
                 call. = FALSE)
        }
        if (anyNA(virus_info$x) || anyNA(virus_info$y)) {
            stop("'virus_info$x' and 'virus_info$y' must not contain missing values...",
                 call. = FALSE)
        }
    }
}


validate_flow_info <- function(flow_info, virus_id = NULL) {
    if (!all(c("from", "to") %in% colnames(flow_info))) {
        stop("'from' and 'to' columns are required in 'flow_info'...",
             call. = FALSE)
    }

    if (anyNA(flow_info$from) || anyNA(flow_info$to)) {
        stop("'flow_info$from' and 'flow_info$to' must not contain missing values...",
             call. = FALSE)
    }

    if (is.null(virus_id)) {
        return(invisible(TRUE))
    }

    flow_id <- unique(c(flow_info$from, flow_info$to))
    missing_id <- setdiff(as.character(flow_id), as.character(virus_id))
    if (length(missing_id) > 0) {
        stop("all 'from' and 'to' ids in 'flow_info' must exist in 'virus_info$id'...",
             call. = FALSE)
    }
}


validate_segment_color <- function(virus_info) {
    segment_length <- lengths(virus_info$segment_color)
    if (any(segment_length == 0)) {
        stop("each 'segment_color' entry in 'virus_info' must contain at least one color...")
    }
    colours <- unlist(virus_info$segment_color, use.names = FALSE)
    colours <- as.character(colours)
    bad <- unique(colours[!is.na(colours) &
        !vapply(colours, is_valid_colour, logical(1))])
    if (length(bad) > 0) {
        stop("invalid colours in 'virus_info$segment_color': ",
             paste(utils::head(bad, 5), collapse = ", "),
             if (length(bad) > 5) ", ..." else "",
             call. = FALSE)
    }
    if (anyNA(colours)) {
        stop("'virus_info$segment_color' must not contain missing colours...",
             call. = FALSE)
    }
}


validate_segment_name <- function(virus_info) {
    if (!"segment_name" %in% colnames(virus_info)) {
        return(invisible(TRUE))
    }

    segment_length <- lengths(virus_info$segment_color)
    name_length <- lengths(virus_info$segment_name)
    if (any(name_length != segment_length)) {
        stop("each 'segment_name' entry must have the same length as its 'segment_color' entry...",
             call. = FALSE)
    }
}


validate_segment_origin <- function(virus_info) {
    if (!"segment_origin" %in% colnames(virus_info)) {
        return(invisible(TRUE))
    }

    segment_length <- lengths(virus_info$segment_color)
    origin_length <- lengths(virus_info$segment_origin)
    if (any(origin_length != segment_length)) {
        stop("each 'segment_origin' entry must have the same length as its 'segment_color' entry...",
             call. = FALSE)
    }
}
