layer_index <- function(b, cls) {
    which(vapply(b$plot$layers, function(x) any(class(x$geom) == cls),
                 logical(1)))[1]
}

test_that("a single geom_virus layer adds one band layer and one glyph layer", {
    data <- example_seqcombo_data("basic")
    p <- ggplot2::ggplot(data$virus_info, ggplot2::aes(x, y)) + geom_virus()
    b <- ggplot2::ggplot_build(p)

    expect_equal(length(b$data), 4)
    bands <- b$data[[layer_index(b, "GeomVirusBand")]]
    virus <- b$data[[layer_index(b, "GeomVirus")]]
    expect_equal(nrow(bands), sum(lengths(data$virus_info$segment_color)))
    expect_true(all(c("xmin", "xmax", "ymin", "ymax", "band_colour") %in%
                    colnames(bands)))
    expect_equal(nrow(virus), nrow(data$virus_info))
    labels <- b$data[[layer_index(b, "GeomVirusLabel")]]
    expect_equal(nrow(labels), nrow(data$virus_info))
    expect_true(all(c("label", "label_position") %in% colnames(labels)))
})

test_that("glyph extents are included in the panel range", {
    data <- example_seqcombo_data("genotype")
    p <- ggplot2::ggplot(data$virus_info, ggplot2::aes(x, y)) + geom_virus()
    ranges <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]

    expect_gt(ranges$x.range[2], max(data$virus_info$x))
    expect_lt(ranges$x.range[1], min(data$virus_info$x))
    expect_gt(ranges$y.range[2], max(data$virus_info$y))
    expect_lt(ranges$y.range[1], min(data$virus_info$y))
})

test_that("hybrid_plot returns a ggplot with a glyph and an edge layer", {
    data <- example_seqcombo_data("basic")
    p <- hybrid_plot(data$virus_info, data$flow_info)
    b <- ggplot2::ggplot_build(p)

    expect_s3_class(p, "ggplot")
    expect_gte(length(b$data), 3)
    edge_index <- which(vapply(b$plot$layers, function(l)
        any(class(l$geom) %in% c("GeomVirusEdge", "GeomSegment", "GeomPath", "GeomCurve")),
        logical(1)))[1]
    expect_equal(nrow(b$data[[edge_index]]), nrow(data$flow_info))
    ## links are drawn before the labels, so they pass behind the text
    expect_lt(edge_index, layer_index(b, "GeomVirusLabel"))
})

test_that("aesthetics map to the glyph layer", {
    data <- example_seqcombo_data("basic")
    p <- hybrid_plot(data$virus_info, data$flow_info,
                     v_color = ~Host, v_fill = ~Host)
    virus_layer <- p$layers[[layer_index(ggplot2::ggplot_build(p), "GeomVirus")]]
    expect_true("colour" %in% names(virus_layer$mapping))
    expect_true("fill" %in% names(virus_layer$mapping))

    b <- ggplot2::ggplot_build(p)
    expect_true(length(unique(b$data[[layer_index(b, "GeomVirus")]]$colour)) > 1)
})

test_that("segment labels can be drawn inside the bands", {
    data <- example_seqcombo_data("basic")
    p <- hybrid_plot(data$virus_info, data$flow_info,
                     show_segment_label = TRUE)
    expect_silent(ggplot2::ggplot_build(p))
})
