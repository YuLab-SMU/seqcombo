long_data <- function() {
    data.frame(
        virus = rep(c("a", "b", "c"), each = 2),
        segment = rep(c("HA", "NA"), 3),
        origin = c("Avian", "Avian", "Human", "Human", "Swine", "Human"),
        year = rep(c(1990, 2000, 2009), each = 2),
        host = rep(c("Avian", "Human", "Swine"), each = 2),
        stringsAsFactors = FALSE
    )
}

wide_data <- function() {
    data.frame(
        virus = c("a", "b", "c"),
        year = c(1990, 2000, 2009),
        host = c("Avian", "Human", "Swine"),
        HA = c("Avian", "Human", "Swine"),
        NA_seg = c("Avian", "Human", "Human"),
        stringsAsFactors = FALSE
    )
}

simple_flows <- function() {
    data.frame(from = c("a", "b"), to = c("c", "c"))
}

test_that("seqcombo accepts a long table and infers layout and colours", {
    data <- seqcombo(long_data(), simple_flows(),
                     origin = "origin", time = "year")

    expect_s3_class(data, "seqcombo_data")
    expect_equal(nrow(data$virus_info), 3)
    expect_equal(nrow(data$flow_info), 2)
    expect_equal(data$virus_info$x, c(1990, 2000, 2009))
    expect_false(anyNA(data$virus_info$y))
    expect_equal(data$virus_info$host, c("Avian", "Human", "Swine"))
    expect_equal(data$virus_info$segment_name[[1]], c("HA", "NA"))
    expect_equal(data$virus_info$segment_origin[[1]], c("Avian", "Avian"))
    expect_true(all(grepl("^#", data$virus_info$segment_color[[1]])))
})

test_that("seqcombo accepts a wide table and labels segments by column", {
    data <- seqcombo(wide_data(), simple_flows(),
                     segments = c("HA", "NA_seg"), time = "year",
                     label = TRUE)

    expect_s3_class(data, "seqcombo_data")
    expect_equal(data$virus_info$x, c(1990, 2000, 2009))
    expect_equal(data$virus_info$segment_name[[1]], c("HA", "NA_seg"))
    expect_equal(data$virus_info$segment_origin[[3]], c("Swine", "Human"))
    expect_equal(data$virus_info$label, c("a", "b", "c"))
    expect_equal(data$virus_info$label_position, rep("below", 3))
})

test_that("the constructor works without flows or time", {
    data <- seqcombo(wide_data(), segments = c("HA", "NA_seg"))
    expect_null(data$flow_info)
    expect_false(anyNA(data$virus_info$x))
    expect_false(anyNA(data$virus_info$y))
})

test_that("a color column is used as is", {
    long <- long_data()
    long$color <- rep(c("red", "blue"), 3)
    data <- seqcombo(long, segment = "segment", time = "year")

    expect_equal(data$virus_info$segment_color[[1]], c("red", "blue"))
    expect_null(data$virus_info$segment_origin)
})

test_that("wide cells can be colors", {
    wide <- data.frame(
        virus = c("a", "b"),
        HA = c("#FF0000", "#00FF00"),
        NA_seg = c("#0000FF", "#FFFF00"),
        stringsAsFactors = FALSE
    )
    data <- seqcombo(wide, segments = c("HA", "NA_seg"))
    expect_equal(data$virus_info$segment_color[[1]], c("#FF0000", "#0000FF"))
    expect_null(data$virus_info$segment_origin)
})

test_that("explicit coordinates are kept and layout can be disabled", {
    long <- long_data()
    long$x <- rep(c(1, 2, 3), each = 2)
    long$y <- rep(c(3, 2, 1), each = 2)
    data <- seqcombo(long, origin = "origin", layout = FALSE)

    expect_equal(data$virus_info$x, c(1, 2, 3))
    expect_equal(data$virus_info$y, c(3, 2, 1))
})

test_that("a named layout is applied", {
    data <- seqcombo(long_data(), simple_flows(),
                     origin = "origin", layout = "with_fr")
    expect_false(anyNA(data$virus_info$x))
    expect_false(anyNA(data$virus_info$y))
})

test_that("invalid input is rejected", {
    wide_dup <- wide_data()
    wide_dup$virus[2] <- "a"
    expect_error(seqcombo(wide_dup, segments = c("HA", "NA_seg")), "unique")

    wide <- wide_data()
    expect_error(seqcombo(wide, segments = "missing"), "not found")
    expect_error(seqcombo(wide), "requires 'segments'")
})

test_that("a long table works without flows or time", {
    data <- seqcombo(long_data(), origin = "origin")
    expect_null(data$flow_info)
    expect_false(anyNA(data$virus_info$x))
    expect_false(anyNA(data$virus_info$y))
})

test_that("origin is not silently ignored for a wide table", {
    expect_warning(
        seqcombo(wide_data(), segments = c("HA", "NA_seg"), origin = "HA"),
        "only used for long tables"
    )
})
