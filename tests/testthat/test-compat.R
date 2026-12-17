test_that("the ~variable syntax still maps to aesthetics", {
    data <- example_seqcombo_data("basic")
    p <- hybrid_plot(data$virus_info, data$flow_info,
                     v_color = ~Host, v_fill = ~Host)
    b <- ggplot2::ggplot_build(p)
    glyph <- b$data[[which(vapply(b$plot$layers,
        function(x) any(class(x$geom) == "GeomVirus"), logical(1)))[1]]]
    expect_true(length(unique(glyph$colour)) > 1)
    expect_true(length(unique(glyph$fill)) > 1)
})

test_that("aes() syntax and ~variable syntax agree", {
    data <- example_seqcombo_data("basic")
    p1 <- hybrid_plot(data$virus_info, data$flow_info, v_color = ~Host)
    p2 <- hybrid_plot(data$virus_info, data$flow_info,
                      v_color = ggplot2::aes(colour = Host))
    glyph_of <- function(p) {
        b <- ggplot2::ggplot_build(p)
        b$data[[which(vapply(b$plot$layers,
            function(x) any(class(x$geom) == "GeomVirus"), logical(1)))[1]]]
    }
    b1 <- glyph_of(p1)
    b2 <- glyph_of(p2)
    expect_equal(b1$colour, b2$colour)
})

test_that("flow aesthetics can be mapped", {
    data <- example_seqcombo_data("long")
    p <- hybrid_plot(data$virus_info, data$flow_info,
                     l_width = ~weight, l_alpha = ~weight)
    b <- ggplot2::ggplot_build(p)
    edge_index <- which(vapply(b$plot$layers, function(l)
        any(class(l$geom) %in% c("GeomVirusEdge", "GeomSegment", "GeomPath", "GeomCurve")),
        logical(1)))[1]
    edge <- b$data[[edge_index]]
    expect_true(length(unique(edge$linewidth)) > 1)
})

test_that("geom_hybrid still returns addable layers", {
    data <- example_seqcombo_data("basic")
    p <- ggplot2::ggplot() + geom_hybrid(data$virus_info, data$flow_info)
    expect_s3_class(p, "ggplot")
    expect_silent(ggplot2::ggplot_build(p))
})

test_that("geom_genotype still returns an addable layer", {
    data <- example_seqcombo_data("genotype")
    p <- ggplot2::ggplot() + geom_genotype(data$virus_info)
    expect_s3_class(p, "ggplot")
    expect_silent(ggplot2::ggplot_build(p))
})

test_that("seqcombo_data prints and summarises", {
    data <- example_seqcombo_data("basic")
    expect_output(print(data), "7 viruses")
    info <- summary(data)
    expect_equal(info$viruses, 7)
    expect_equal(info$flows, 7)
})

test_that("theme_seqcombo is the current theme and the old name is deprecated", {
    expect_s3_class(theme_seqcombo(), "theme")
    expect_warning(theme_seqcombo_pub(), "deprecated")
})
