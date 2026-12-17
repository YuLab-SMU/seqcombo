test_that("inferred display respects the declared group and unresolved cases", {
    vi <- data.frame(id = c('a','b','c','q'), year = c(1,1,1,2),
                     shelf = c('pair','pair','other','query'))
    sq <- data.frame(id = vi$id, segment = 'synthetic',
                     sequence = c('ACGTACGT', 'TTTTTTTT', 'CCCCCCCC', 'ACGTACGT'))
    fit <- infer_flows(vi, sq, k = 4, group = 'shelf')
    reports <- attr(fit, 'reports')
    expect_equal(reports$level, c(rep('unresolved', 3), 'group'))
    expect_equal(reports$label, c(rep(NA_character_, 3), 'pair'))
    expect_equal(fit$from, 'a') # compatibility id, not the reported object
    wide <- data.frame(id=vi$id, year=vi$year, synthetic='marker')
    obj <- seqcombo(wide, fit, segments='synthetic', time='year')
    p <- ggplot2::autoplot(obj)
    expect_equal(nrow(ggplot2::ggplot_build(p)$data[[1L]]), 1L)
    expect_error(hybrid_plot(obj$virus_info, fit), 'plot_flow_reports')
    vi$shelf <- 'whole panel'
    expect_equal(attr(infer_flows(vi, sq, k=4, group='shelf', targets='q'),
                      'reports')$level, 'unresolved')
})
