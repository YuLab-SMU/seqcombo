test_that("set_layout preserves x coordinates for character ids", {
    timeline_segments <- data.frame(
        id = rep(c("avian_1990", "human_1990", "swine_2000", "human_2009"), each = 3),
        sample_time = rep(c(1990, 1990, 2000, 2009), each = 3),
        segment = rep(c("PB2", "HA", "NA"), 4),
        color = c(
            rep("purple", 3),
            rep("red", 3),
            c("darkgreen", "red", "purple"),
            c("darkgreen", "lightgreen", "purple")
        ),
        host = rep(c("Avian", "Human", "Swine", "Human"), each = 3),
        stringsAsFactors = FALSE
    )

    flow_info <- build_flow_info(
        from = c("avian_1990", "human_1990", "swine_2000"),
        to = c("swine_2000", "swine_2000", "human_2009")
    )
    virus_info <- build_virus_info_from_long(
        timeline_segments,
        x = "sample_time",
        keep = "host"
    )

    layouted <- set_layout(virus_info, flow_info, preserve_x = TRUE)

    expect_equal(layouted$x, virus_info$x)
    expect_false(anyNA(layouted$y))
    expect_setequal(layouted$id, virus_info$id)
})

test_that("layout_timeline keeps time on the chosen axis", {
    timeline_segments <- data.frame(
        id = rep(c("avian_1990", "swine_2000", "human_2009"), each = 3),
        sample_time = rep(c(1990, 2000, 2009), each = 3),
        segment = rep(c("PB2", "HA", "NA"), 3),
        color = c(rep("purple", 3), rep("darkgreen", 3), rep("red", 3)),
        stringsAsFactors = FALSE
    )

    flow_info <- build_flow_info(
        from = c("avian_1990", "swine_2000"),
        to = c("swine_2000", "human_2009")
    )

    virus_x <- build_virus_info_from_long(timeline_segments, x = "sample_time")
    layout_x <- layout_timeline(virus_x, flow_info, time_col = "x", axis = "x")

    expect_equal(layout_x$x, virus_x$x)
    expect_false(anyNA(layout_x$y))

    virus_y <- build_virus_info_from_long(timeline_segments, y = "sample_time")
    layout_y <- layout_timeline(virus_y, flow_info, time_col = "y", axis = "y")

    expect_equal(layout_y$y, virus_y$y)
    expect_false(anyNA(layout_y$x))
})

test_that("set_layout spreads viruses sharing the same preserved coordinate", {
    timeline_segments <- data.frame(
        id = rep(c("a_1990", "b_1990", "c_1990", "human_2009"), each = 3),
        sample_time = rep(c(1990, 1990, 1990, 2009), each = 3),
        segment = rep(c("PB2", "HA", "NA"), 4),
        color = c(
            rep("purple", 3),
            rep("red", 3),
            rep("darkgreen", 3),
            rep("blue", 3)
        ),
        stringsAsFactors = FALSE
    )

    flow_info <- build_flow_info(
        from = c("a_1990", "b_1990", "c_1990"),
        to = c("human_2009", "human_2009", "human_2009")
    )
    virus_info <- build_virus_info_from_long(timeline_segments, x = "sample_time")

    layouted <- set_layout(virus_info, flow_info, preserve_x = TRUE, spread = TRUE)

    expect_equal(layouted$x, virus_info$x)
    expect_equal(length(unique(layouted$y)), nrow(layouted))
    ## later time groups still sit below earlier ones, but the spread is local
    expect_equal(layouted$y[layouted$id == "human_2009"], 1)
    ## a 3-member group is capped to a span below the 1-unit group gap
    expect_equal(sort(layouted$y[layouted$id != "human_2009"]), c(1.7, 2, 2.3))
})

test_that("spread_grouped_values assigns compact local positions", {
    res <- seqcombo:::spread_grouped_values(c(10, 20, 30, 40), c("a", "a", "b", "c"))
    expect_equal(res, c(3.225, 2.775, 2, 1))

    ## large groups are squeezed so they never reach the next group
    big <- seqcombo:::spread_grouped_values(1:8, rep("a", 8))
    expect_lt(diff(range(big)), 1)

    ## missing groups are kept as their own block (placed on top)
    res2 <- seqcombo:::spread_grouped_values(c(1, 2), c(NA, "x"))
    expect_equal(res2, c(2, 1))
})

test_that("layout_timeline spreads shared time points by default", {
    timeline_segments <- data.frame(
        id = rep(c("a_1990", "b_1990", "human_2009"), each = 3),
        sample_time = rep(c(1990, 1990, 2009), each = 3),
        segment = rep(c("PB2", "HA", "NA"), 3),
        color = c(rep("purple", 3), rep("red", 3), rep("darkgreen", 3)),
        stringsAsFactors = FALSE
    )

    flow_info <- build_flow_info(
        from = c("a_1990", "b_1990"),
        to = c("human_2009", "human_2009")
    )
    virus_info <- build_virus_info_from_long(timeline_segments, x = "sample_time")

    layouted <- layout_timeline(virus_info, flow_info, time_col = "x", axis = "x")

    expect_equal(layouted$x, virus_info$x)
    expect_equal(length(unique(layouted$y)), nrow(layouted))
    ## the two viruses from 1990 stay near each other and away from 2009
    y1990 <- layouted$y[layouted$id != "human_2009"]
    expect_lt(abs(diff(sort(y1990))), abs(min(y1990) - layouted$y[layouted$id == "human_2009"]))
})

test_that("set_layout rejects preserving both axes", {
    data <- example_seqcombo_data("basic")

    expect_error(
        set_layout(
            data$virus_info,
            data$flow_info,
            preserve_x = TRUE,
            preserve_y = TRUE
        ),
        "'preserve_x' and 'preserve_y' cannot both be TRUE"
    )
})

test_that("spread_by_size keeps the gap proportional to the glyph", {
    res <- seqcombo:::spread_by_size(rep(0, 5), rep("a", 5), rep(1, 5))
    gaps <- diff(sort(res))
    expect_true(all(gaps > 0))
    expect_equal(length(unique(round(gaps, 8))), 1L)

    ## a larger virus takes more room
    sized <- seqcombo:::spread_by_size(c(0, 0), rep("a", 2), c(1, 2))
    small <- seqcombo:::spread_by_size(c(0, 0), rep("a", 2), c(1, 1))
    expect_gt(diff(sort(sized)), diff(sort(small)))

    ## groups keep an extra gap between them
    grouped <- seqcombo:::spread_by_size(c(0, 1), c("a", "b"), c(1, 1))
    same <- seqcombo:::spread_by_size(c(0, 0), c("a", "a"), c(1, 1))
    expect_gt(diff(sort(grouped)), diff(sort(same)))
})
