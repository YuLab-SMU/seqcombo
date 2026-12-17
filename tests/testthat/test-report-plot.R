test_that("only resolved rows have edges and each report names its level", {
    reports <- data.frame(case = c("B", "A", "B"),
                         level = factor(c("group", "unresolved", "individual")),
                         label = c("Team West", "not a target", "Alex"),
                         representative = "not a target")
    p <- plot_flow_reports(reports)
    expect_s3_class(p, "ggplot")
    b <- ggplot2::ggplot_build(p)
    axes <- b$layout$panel_params[[1]]
    expect_equal(axes$y$get_labels(), reports$case)
    expect_equal(axes$y.sec$get_labels(), c("Group: Team West", "Unresolved", "Individual: Alex"))
    expect_equal(b$data[[1]]$y, c(3, 1))
    expect_equal(b$data[[1]]$yend, c(3, 1))
})

test_that("an entirely unresolved report still displays the case and status", {
    reports <- data.frame(case = "A", level = "unresolved", label = NA_character_)
    b <- ggplot2::ggplot_build(plot_flow_reports(reports))
    expect_equal(nrow(b$data[[1]]), 0L)
    expect_equal(b$layout$panel_params[[1]]$y$get_labels(), "A")
    expect_equal(b$layout$panel_params[[1]]$y.sec$get_labels(), "Unresolved")
})

test_that("malformed report rows fail before plotting", {
    d <- data.frame(case = "A", level = "individual", label = "Alex")
    expect_error(plot_flow_reports(as.list(d)), "data frame")
    expect_error(plot_flow_reports(d[FALSE, ]), "nonempty")
    expect_error(plot_flow_reports(d[-3]), "label")
    expect_error(plot_flow_reports(cbind(d, d[1])), "exactly one")
    expect_error(plot_flow_reports(transform(d, case = " \t")), "case")
    expect_error(plot_flow_reports(transform(d, level = NA_character_)), "level")
    expect_error(plot_flow_reports(transform(d, level = "other")), "level")
    expect_error(plot_flow_reports(transform(d, label = 2L)), "character or factor")
    expect_error(plot_flow_reports(transform(d, label = NA_character_)), "nonblank label")
    expect_error(plot_flow_reports(transform(d, label = " ")), "nonblank label")
})
