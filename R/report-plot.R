#' Plot supplied flow reports
#'
#' Draws a table of conclusions at the resolution you can actually support: one
#' row per case, with an individual, a group, or no conclusion at all. Nothing
#' is inferred, so the figure never claims more detail than the input contains.
#'
#' Use it when a relationship is only known to a set of candidates, or when a
#' case has to stay undecided. A group is shown with its own label instead of a
#' representative member, and an unresolved case is drawn without a line.
#'
#' @param reports A nonempty data frame with character or factor columns
#'   `case`, `level` (`individual`, `group`, or `unresolved`), and `label`.
#'   Case names and resolved labels must not be blank or missing. Unresolved
#'   labels and additional columns are ignored.
#' @return A ggplot object.
#' @examples
#' reports <- data.frame(
#'     case = c("sample 1", "sample 2", "sample 3"),
#'     level = c("individual", "group", "unresolved"),
#'     label = c("reference A", "candidates B/C", NA_character_)
#' )
#' plot_flow_reports(reports)
#' @export
#' @author Guangchuang Yu
plot_flow_reports <- function(reports) {
    fields <- c("case", "level", "label")
    if (!is.data.frame(reports) || !nrow(reports))
        stop("reports must be a nonempty data frame", call. = FALSE)
    for (field in fields) {
        if (sum(names(reports) == field, na.rm = TRUE) != 1L)
            stop("reports must contain exactly one column named ", field, call. = FALSE)
        value <- reports[[field]]
        if (!is.null(dim(value)) || !(is.character(value) || is.factor(value)))
            stop(field, " must be a character or factor column", call. = FALSE)
    }
    case <- as.character(reports[["case"]])
    level <- as.character(reports[["level"]])
    label <- as.character(reports[["label"]])
    if (anyNA(case) || any(!nzchar(trimws(case))))
        stop("case must not be missing or blank", call. = FALSE)
    if (!all(level %in% c("individual", "group", "unresolved")))
        stop("level must be individual, group, or unresolved", call. = FALSE)
    resolved <- level != "unresolved"
    if (anyNA(label[resolved]) || any(!nzchar(trimws(label[resolved]))))
        stop("resolved reports require a nonblank label", call. = FALSE)

    row <- rev(seq_along(case))
    display <- rep("Unresolved", length(row))
    prefix <- c(individual = "Individual", group = "Group")
    display[resolved] <- paste0(prefix[level[resolved]], ": ", label[resolved])
    edges <- data.frame(row = row[resolved])
    ggplot2::ggplot(edges) +
        ggplot2::geom_segment(ggplot2::aes(y = .data$row, yend = .data$row),
                              x = 0, xend = 1) +
        ggplot2::scale_x_continuous(limits = c(0, 1), breaks = NULL) +
        ggplot2::scale_y_continuous("Case", limits = c(0.5, length(row) + 0.5),
            breaks = row, labels = case,
            sec.axis = ggplot2::dup_axis(name = "Report", breaks = row, labels = display)) +
        ggplot2::labs(x = NULL) +
        ggplot2::theme_minimal() +
        ggplot2::theme(panel.grid = ggplot2::element_blank())
}
