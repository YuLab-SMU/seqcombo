test_that("build_band_data expands one virus row to one row per segment", {
    data <- example_seqcombo_data("long")$virus_info[1, , drop = FALSE]
    data <- seqcombo:::add_glyph_metrics(data)
    bands <- seqcombo:::build_band_data(data)

    expect_equal(nrow(bands), length(data$segment_color[[1]]))
    expect_true(all(c("xmin", "xmax", "ymin", "ymax", "segment_colour") %in%
                    colnames(bands)))
    expect_equal(bands$segment_colour, rev(as.character(data$segment_color[[1]])))
})

test_that("segment labels and origins follow the band order", {
    data <- example_seqcombo_data("long")$virus_info[1, , drop = FALSE]
    data <- seqcombo:::add_glyph_metrics(data)
    bands <- seqcombo:::build_band_data(data)

    expect_equal(bands$segment_origin,
                 rev(as.character(data$segment_origin[[1]])))
    expect_equal(bands$segment_label,
                 rev(as.character(data$segment_name[[1]])))
})

test_that("bands are drawn with the supplied colours and on top of the capsule", {
    for (variant in c("basic", "long")) {
        data <- example_seqcombo_data(variant)
        p <- autoplot(data)
        b <- ggplot2::ggplot_build(p)
        geoms <- vapply(b$plot$layers, function(x) class(x$geom)[1],
                        character(1))

        band <- which(geoms == "GeomVirusBand")
        glyph <- which(geoms == "GeomVirus")
        expect_lt(glyph, band)

        drawn <- seqcombo:::GeomVirusBand$draw_panel(
            b$data[[band]], b$layout$panel_params[[1]], p$coordinates
        )
        expect_false(anyNA(drawn$gp$fill))
        expect_true(all(vapply(drawn$gp$fill, seqcombo:::is_valid_colour,
                               logical(1))))
    }
})

test_that("the segment guide does not recolour the bands", {
    data <- example_seqcombo_data("long")
    plain <- ggplot2::ggplot_build(autoplot(data))
    with_legend <- ggplot2::ggplot_build(autoplot(data, segment_legend = TRUE))
    band_of <- function(b) b$data[[which(vapply(b$plot$layers,
        function(x) class(x$geom)[1] == "GeomVirusBand", logical(1)))[1]]]

    expect_identical(as.character(band_of(plain)$band_colour),
                     as.character(band_of(with_legend)$band_colour))
})
