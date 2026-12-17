test_that("expand_elbow keeps metadata and one path per edge", {
    data <- data.frame(
        x = c(0, 0), y = c(0, 5),
        x2 = c(10, 10), y2 = c(5, 0),
        support = c(0.2, 0.8),
        stringsAsFactors = FALSE
    )
    path <- seqcombo:::expand_elbow(data, bend = 0.5)

    expect_equal(nrow(path), 8)
    expect_equal(length(unique(path$.edge_id)), 2)
    expect_equal(path$support, rep(c(0.2, 0.8), each = 4))
    ## the middle points are inline and the final point is the target
    expect_equal(path$x[2], path$x[3])
    expect_equal(path$y[1], path$y[2])
    expect_equal(path$y[3], path$y[4])
    expect_equal(path$x2, rep(c(10, 10), each = 4))
})

test_that("expand_elbow staggers a shared bend position", {
    data <- data.frame(
        x = rep(0, 4), y = 1:4,
        x2 = rep(10, 4), y2 = 5:8
    )
    path <- seqcombo:::expand_elbow(data, bend = 0.5)
    xmid <- path$x[c(2, 6, 10, 14)]
    expect_equal(length(unique(xmid)), 4)
    expect_true(all(xmid > 0 & xmid < 10))
    expect_equal(mean(xmid), 5)
})

test_that("expand_elbow uses two points for axis-aligned edges", {
    vertical <- seqcombo:::expand_elbow(
        data.frame(x = 0, y = 1, x2 = 0, y2 = 0),
        bend = 0.5
    )
    expect_equal(nrow(vertical), 2)
    expect_equal(vertical$x[1], vertical$x[2])
    expect_lt(vertical$y[2], vertical$y[1])

    horizontal <- seqcombo:::expand_elbow(
        data.frame(x = 0, y = 0, x2 = 1, y2 = 0),
        bend = 0.5
    )
    expect_equal(nrow(horizontal), 2)
    expect_equal(horizontal$y[1], horizontal$y[2])
})

test_that("seqcombo_edge_layer trims and draws all styles", {
    data <- example_seqcombo_data("basic")
    g <- as_seqcombo_graph(data)
    g <- virus_metrics(g)

    for (style in c("segment", "curve", "elbow")) {
        layer <- seqcombo:::seqcombo_edge_layer(
            g, data$flow_info, style = style
        )
        expect_true(length(layer) >= 1L)
        p <- ggplot2::ggplot() + layer
        expect_true(inherits(p, "ggplot"))
    }
})
