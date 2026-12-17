test_that("segment_legend_data pairs origins with band colours", {
    data <- example_seqcombo_data("long")
    pairs <- seqcombo:::segment_legend_data(data$virus_info)

    expect_s3_class(pairs, "data.frame")
    expect_setequal(unique(pairs$label), c("Avian", "Human", "Swine"))
    expect_equal(anyDuplicated(pairs$label), 0L)
})

test_that("segment_legend builds a grob", {
    grob <- segment_legend(c(Avian = "#4DBBD5", Human = "#E64B35"))
    expect_true(inherits(grob, "grob"))
})

test_that("autoplot can place a segment legend through the band layer", {
    data <- example_seqcombo_data("long")
    p <- autoplot(data, v_color = ~sampling_host, v_fill = ~sampling_host,
                  segment_legend = TRUE)
    built <- ggplot2::ggplot_build(p)

    expect_s3_class(p, "ggplot")
    expect_silent(built)
    expect_gte(length(built$plot$guides$guides), 1L)
    expect_true(any(vapply(built$plot$layers, function(x)
        any(class(x$geom) == "GeomVirusBand"), logical(1))))
})

test_that("the legend needs segment_origin", {
    data <- example_seqcombo_data("basic")
    expect_warning(
        autoplot(data, segment_legend = TRUE),
        "segment_origin"
    )
})

test_that("segment legend also works on faceted plots", {
    data <- example_seqcombo_data("long")
    data$virus_info$facet <- c("A", "A", "B", "B")
    p <- autoplot(data, v_color = ~sampling_host, v_fill = ~sampling_host,
                  segment_legend = TRUE, facet_by = "facet")
    expect_silent(ggplot2::ggplot_build(p))
})

test_that("segment_legend_data returns NULL without origins", {
    expect_null(seqcombo:::segment_legend_data(
        example_seqcombo_data("basic")$virus_info
    ))
})
