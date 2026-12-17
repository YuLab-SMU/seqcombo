test_that("as_seqcombo_graph carries virus and flow metadata", {
    data <- example_seqcombo_data("basic")
    g <- as_seqcombo_graph(data)

    expect_equal(igraph::vcount(g), nrow(data$virus_info))
    expect_equal(igraph::ecount(g), nrow(data$flow_info))
    expect_equal(igraph::vertex_attr(g, "Host"), data$virus_info$Host)
    expect_equal(igraph::vertex_attr(g, "label"), data$virus_info$label)
    expect_equal(
        igraph::vertex_attr(g, "segment_color")[[1]],
        data$virus_info$segment_color[[1]]
    )
})

test_that("as_seqcombo_graph works without flows", {
    data <- example_seqcombo_data("genotype")
    g <- as_seqcombo_graph(data)
    expect_equal(igraph::ecount(g), 0)
    expect_equal(igraph::vcount(g), nrow(data$virus_info))
})

test_that("virus_metrics stores radii and label anchors", {
    g <- as_seqcombo_graph(example_seqcombo_data("basic"))
    g <- virus_metrics(g)

    expect_true(all(igraph::vertex_attr(g, "rx") > 0))
    expect_true(all(igraph::vertex_attr(g, "ry") > 0))
    expect_true(all(c("label_x", "label_y", "label_hjust", "label_vjust") %in%
                    igraph::vertex_attr_names(g)))
})

test_that("virus_metrics handles a single node", {
    virus_info <- build_virus_info(
        id = "a", x = 1, y = 1,
        segment_color = list(c("red", "blue"))
    )
    g <- as_seqcombo_graph(virus_info)
    g <- virus_metrics(g)
    expect_true(all(is.finite(igraph::vertex_attr(g, "rx"))))
    expect_true(all(is.finite(igraph::vertex_attr(g, "ry"))))
})

test_that("duplicate ids are rejected", {
    virus_info <- build_virus_info(
        id = c("a", "a"), x = 1:2, y = 1:2,
        segment_color = list("red", "blue")
    )
    expect_error(as_seqcombo_graph(virus_info), "must be unique")
})

test_that("scientific metadata can be mapped by aes()", {
    g <- as_seqcombo_graph(example_seqcombo_data("basic"))
    p <- ggplot2::ggplot(g, layout = ggtangle::layout_xy) +
        geom_virus(ggplot2::aes(colour = Host, fill = Host))
    b <- ggplot2::ggplot_build(p)
    glyph <- b$data[[which(vapply(b$plot$layers,
        function(x) any(class(x$geom) == "GeomVirus"), logical(1)))[1]]]
    expect_true(any(glyph$colour != "darkgreen"))
})

test_that("a graph with coordinates is ready to plot", {
    data <- example_seqcombo_data("basic")
    g <- as_seqcombo_graph(data)
    expect_true("glyph_radius" %in% igraph::vertex_attr_names(g))
    expect_true(all(c("trim_r0", "trim_r1") %in% igraph::edge_attr_names(g)))

    p <- ggplot2::ggplot(g, layout = ggtangle::layout_xy) +
        geom_virus() +
        geom_reassortment_edge()
    expect_silent(ggplot2::ggplot_build(p))
})
