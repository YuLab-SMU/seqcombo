## The glyph is drawn from transformed coordinates, so these tests check the
## screen frame instead of only the data frame: a flipped or non-linear panel
## used to draw the capsule at the wrong place or at the wrong size.

frame_of <- function(p, layer = "GeomVirus") {
    b <- ggplot2::ggplot_build(p)
    i <- which(vapply(b$plot$layers, function(l) any(class(l$geom) == layer),
                      logical(1)))[1]
    d <- b$data[[i]]
    frame <- seqcombo:::glyph_frame(
        b$plot$coordinates, b$layout$panel_params[[1]],
        d$x, d$y, d$rx, d$ry
    )
    list(data = d, frame = frame, radii = seqcombo:::glyph_radii(frame, 1))
}

test_that("the glyph follows a flipped coordinate system", {
    data <- example_seqcombo_data("basic")
    upright <- frame_of(autoplot(data))
    flipped <- frame_of(autoplot(data) + ggplot2::coord_flip())

    ## the data-x radius points along the panel x axis, unless the axes are
    ## swapped
    expect_gt(abs(upright$radii$x[1, 1]), abs(upright$radii$x[1, 2]))
    expect_gt(abs(flipped$radii$x[1, 2]), abs(flipped$radii$x[1, 1]))
    ## a virus at data x = 1990 sits at npc y = 0.127 once flipped
    expect_equal(flipped$frame$y[1], upright$frame$x[1], tolerance = 1e-6)
    ## the capsule keeps its size
    expect_equal(flipped$radii$radius[1], upright$radii$radius[1])
})

test_that("the glyph follows a non-linear scale", {
    data <- example_seqcombo_data("basic")
    p <- autoplot(data) + ggplot2::scale_x_log10()
    f <- frame_of(p)

    expect_true(all(is.finite(f$frame$x)))
    expect_gt(abs(f$radii$x[1, 1]), abs(f$radii$x[1, 2]))
    ## the centre is placed by the scale, not by a linear assumption
    expected <- p$coordinates$transform(
        data.frame(x = f$data$x, y = f$data$y),
        ggplot2::ggplot_build(p)$layout$panel_params[[1]]
    )
    expect_equal(f$frame$x, expected[["x"]])
})

test_that("asp stretches the glyph continuously", {
    g <- as_seqcombo_graph(example_seqcombo_data("basic"))
    below <- igraph::V(virus_metrics(g, asp = 4.75))$rx[1]
    above <- igraph::V(virus_metrics(g, asp = 4.8))$rx[1]
    expect_equal(below, above)
    expect_lt(
        igraph::V(virus_metrics(g, asp = 2))$ry[1],
        igraph::V(virus_metrics(g, asp = 4))$ry[1]
    )
})

test_that("long-table data keeps the order and the labels of the input", {
    ids <- c("zeta", "alpha")
    df <- data.frame(
        id = rep(ids, each = 2),
        segment = rep(c("A", "B"), 2),
        color = c("red", "red", "blue", "blue"),
        stringsAsFactors = FALSE
    )
    vi <- build_virus_info_from_long(df)
    expect_equal(vi$id, ids)

    demo <- example_seqcombo_data("long")
    expected <- c(
        avian_1996 = "Avian reservoir",
        swine_eurasian_2002 = "Eurasian swine H1N1",
        swine_triple_2008 = "Triple reassortant swine",
        pandemic_h1n1_2009 = "Pandemic H1N1"
    )
    expect_equal(demo$virus_info$label,
                 unname(expected[demo$virus_info$id]))
})

test_that("invalid segment colours are rejected before drawing", {
    expect_error(
        build_virus_info(
            id = 1, x = 0, y = 0,
            segment_color = list(c("red", "notacolour"))
        ),
        "invalid colours"
    )
})

test_that("gene segment labels are drawn last in a composed plot", {
    data <- example_seqcombo_data("basic")
    b <- ggplot2::ggplot_build(autoplot(data))
    geoms <- vapply(b$plot$layers, function(l) class(l$geom)[1], character(1))
    expect_equal(unname(tail(geoms, 1)), "GeomVirusLabel")
    expect_lt(max(which(geoms == "GeomVirus")), which(geoms == "GeomVirusLabel"))
})

test_that("the genotype path accepts the shared plot options", {
    data <- example_seqcombo_data("genotype")
    expect_silent(ggplot2::ggplot_build(autoplot(data, parse = FALSE,
                                                 label_size = 4)))
    expect_warning(
        ggplot2::ggplot_build(autoplot(data, segment_legend = TRUE)),
        "segment_origin"
    )
})

test_that("parse errors name the offending label", {
    data <- example_seqcombo_data("basic")
    expect_error(
        ggplot2::ggplot_build(autoplot(data, parse = TRUE)),
        "not a valid plotmath expression"
    )
})

test_that("every link style is trimmed while the panel is drawn", {
    data <- example_seqcombo_data("basic")
    for (style in c("segment", "curve", "elbow")) {
        b <- ggplot2::ggplot_build(autoplot(data, link_style = style))
        geoms <- vapply(b$plot$layers, function(l) class(l$geom)[1], character(1))
        expect_true(any(geoms %in% c("GeomVirusEdge", "GeomVirusCurve",
                                     "GeomVirusPath")),
                    info = style)
    }
})

test_that("a label at the panel edge moves to the other side of the capsule", {
    data <- example_seqcombo_data("long")
    p <- autoplot(data)
    b <- ggplot2::ggplot_build(p)
    i <- which(vapply(b$plot$layers, function(l)
        class(l$geom)[1] == "GeomVirusLabel", logical(1)))[1]

    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(width = grid::unit(6, "in"),
                                      height = grid::unit(4, "in")))
    grob <- b$plot$layers[[i]]$geom$draw_panel(
        b$data[[i]], b$layout$panel_params[[1]], b$plot$coordinates,
        label_size = 3.88
    )
    out <- grid::makeContent(grob)
    grid::popViewport()

    ## the leftmost virus asks for a label on its left; it is drawn on some
    ## other side instead, so the text stays inside the panel
    leftmost <- which.min(b$data[[i]]$x)
    placements <- attr(out, "placements")
    expect_false(placements$side[leftmost] == "left")
})

test_that("mapped link aesthetics reach every link style", {
    data <- example_seqcombo_data("long")
    flow <- data$flow_info
    flow$group <- c("a", "b", "c", "d")
    for (style in c("segment", "curve", "elbow")) {
        p <- hybrid_plot(data$virus_info, flow, l_color = ~group,
                         link_style = style)
        b <- ggplot2::ggplot_build(p)
        i <- which(vapply(b$plot$layers, function(l)
            class(l$geom)[1] %in% c("GeomVirusEdge", "GeomVirusCurve",
                                    "GeomVirusPath"), logical(1)))[1]
        grDevices::pdf(NULL)
        grob <- b$plot$layers[[i]]$geom$draw_panel(
            b$data[[i]], b$layout$panel_params[[1]], b$plot$coordinates,
            arrow = NULL
        )
        drawn <- grid::makeContent(grob)
        grDevices::dev.off()

        cols <- if (inherits(drawn, "gTree")) {
            vapply(drawn$children, function(ch)
                as.character(unique(ch$gp$col))[1], character(1))
        } else {
            as.character(unique(drawn$gp$col))
        }
        expect_equal(length(unique(cols)), nrow(flow), info = style)
    }
})

test_that("label_avoid = FALSE keeps the requested side", {
    data <- example_seqcombo_data("long")
    p <- autoplot(data, label_avoid = FALSE)
    b <- ggplot2::ggplot_build(p)
    i <- which(vapply(b$plot$layers, function(l)
        class(l$geom)[1] == "GeomVirusLabel", logical(1)))[1]

    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(width = grid::unit(6, "in"),
                                      height = grid::unit(4, "in")))
    grob <- b$plot$layers[[i]]$geom$draw_panel(
        b$data[[i]], b$layout$panel_params[[1]], b$plot$coordinates,
        label_size = 3.88, label_avoid = FALSE
    )
    out <- grid::makeContent(grob)
    grid::popViewport()

    placements <- attr(out, "placements")
    leftmost <- which.min(b$data[[i]]$x)
    expect_equal(placements$side[leftmost], "left")
})

test_that("geom_reassortment_edge picks the right link geom", {
    data <- example_seqcombo_data("basic")
    g <- virus_metrics(as_seqcombo_graph(data))
    for (style in c("segment", "curve", "elbow")) {
        p <- ggplot2::ggplot(g, layout = ggtangle::layout_xy) +
            geom_virus(draw_label = FALSE) +
            geom_reassortment_edge(style = style)
        b <- ggplot2::ggplot_build(p)
        geoms <- vapply(b$plot$layers, function(l) class(l$geom)[1], character(1))
        expect_true(any(geoms %in% c("GeomVirusEdge", "GeomVirusCurve",
                                     "GeomVirusPath")), info = style)
    }
})

test_that("a label without a position is shown below the capsule", {
    vi <- build_virus_info(
        id = 1:2, x = c(0, 1), y = c(0, 1),
        segment_color = list("red", "blue"),
        label = c("one", "two")
    )
    expect_equal(vi$label_position, c("below", "below"))
})

test_that("colour spellings and the old label names still work", {
    data <- example_seqcombo_data("basic")
    vi <- data$virus_info
    p1 <- hybrid_plot(vi, data$flow_info, v_color = "red")
    p2 <- hybrid_plot(vi, data$flow_info, v_colour = "red")
    expect_equal(
        ggplot2::ggplot_build(p1)$data[[2]]$colour,
        ggplot2::ggplot_build(p2)$data[[2]]$colour
    )

    ## old names warn but are honoured
    label_layer <- function(p) which(vapply(p$layers, function(l)
        class(l$geom)[1] == "GeomVirusLabel", logical(1)))[1]
    expect_warning(
        p3 <- hybrid_plot(vi, data$flow_info, t_size = 5),
        "t_size.*deprecated"
    )
    expect_equal(p3$layers[[label_layer(p3)]]$geom_params$label_size, 5)

    ## the new name works without a warning
    p4 <- hybrid_plot(vi, data$flow_info, label_size = 5, label_colour = "blue")
    expect_equal(p4$layers[[label_layer(p4)]]$geom_params$label_size, 5)
    expect_equal(p4$layers[[label_layer(p4)]]$geom_params$label_colour, "blue")
})

test_that("hybrid_plot uses theme_seqcombo by default", {
    data <- example_seqcombo_data("basic")
    p <- hybrid_plot(data$virus_info, data$flow_info)
    expect_true(inherits(p$theme$axis.text.y, "element_blank"))

    plain <- hybrid_plot(data$virus_info, data$flow_info, theme = NULL)
    expect_null(plain$theme$axis.text.y)

    grey <- hybrid_plot(data$virus_info, data$flow_info,
                        theme = ggplot2::theme_grey())
    expect_true(inherits(grey$theme$axis.text.y, "element_text"))
})

test_that("labels without a position warn instead of disappearing silently", {
    vi <- build_virus_info(
        id = 1:2, x = c(0, 1), y = c(0, 1),
        segment_color = list("red", "blue")
    )
    vi$label <- c("one", "two")
    vi$label_position <- NULL
    expect_warning(
        ggplot2::ggplot(vi, ggplot2::aes(x, y)) + geom_virus(),
        "label_position.*missing"
    )
})
