make_viruses <- function(years = c(1990, 1995, 2000)) {
    build_virus_info(
        id = c("a", "b", "c")[seq_along(years)],
        x = seq_along(years), y = 1,
        year = years,
        segment_color = list(
            c("red", "blue"), c("green", "orange"), c("red", "orange")
        )[seq_along(years)]
    )
}

make_sequences <- function(hao = "ACGTACGTACGTACGT",
                           naa = "TTTTGGGGCCCCAAAA",
                           hob = "GGGGCCCCAAAATTTT",
                           nab = "AAAACCCCGGGGTTTT",
                           hoc = hao, nac = nab) {
    data.frame(
        virus = rep(c("a", "b", "c"), each = 2),
        segment = rep(c("HA", "NA"), 3),
        sequence = c(hao, naa, hob, nab, hoc, nac),
        stringsAsFactors = FALSE
    )
}

test_that("infer_flows returns candidate edges from earlier donors", {
    out <- infer_flows(make_viruses(), make_sequences(), k = 4)

    expect_s3_class(out, "data.frame")
    expect_equal(nrow(out), 2)
    expect_equal(out$from[out$segment_name == "HA"], "a")
    expect_equal(out$from[out$segment_name == "NA"], "b")
    expect_equal(out$to, c("c", "c"))
    expect_true(all(out$support > 0.5))
    expect_false(any(out$ambiguous))
})

test_that("infer_flows flags a near tie as ambiguous", {
    out <- infer_flows(
        make_viruses(),
        make_sequences(hao = "ACGTACGTACGTACGT", hob = "ACGTACGTACGTACGT"),
        k = 4
    )
    expect_true(any(out$ambiguous))
    expect_true(any(out$margin < 0.005, na.rm = TRUE))
})

test_that("infer_flows aggregates segments per donor", {
    seqs <- make_sequences(nac = "AAAACCCCGGGGTTTT")
    out <- infer_flows(make_viruses(), seqs, k = 4)
    expect_equal(sum(out$n_segments), 2)
})

test_that("infer_flows requires a year and matching ids", {
    expect_error(infer_flows(make_viruses(), make_sequences(), year = "missing"),
                 "year column")
    seqs <- make_sequences()
    seqs$virus <- c("x", "x", "y", "y", "z", "z")
    expect_error(infer_flows(make_viruses(), seqs), "no sequence ids")
})

test_that("targets restricts the recipient viruses", {
    out <- infer_flows(make_viruses(), make_sequences(), k = 4,
                       targets = "c")
    expect_equal(unique(out$to), "c")

    expect_error(
        infer_flows(make_viruses(), make_sequences(), k = 4,
                    targets = "missing"),
        "target viruses"
    )
})

test_that("donor lineages collapse near-identical donors", {
    viruses <- build_virus_info(
        id = c("a", "b", "c"), x = 1:3, y = 1,
        year = c(1990, 1995, 2000),
        group = c("g1", "g1", "g2"),
        segment_color = list(
            c("red", "blue"), c("green", "orange"), c("red", "orange")
        )
    )
    out <- infer_flows(viruses, make_sequences(), k = 4, group = "group")

    expect_equal(nrow(out), 1)
    expect_equal(out$donor_group, "g1")
    expect_equal(out$n_donors, 2)
    expect_equal(out$n_segments, 2)
    expect_equal(out$from, "a")
})

test_that("a missing group column is rejected", {
    expect_error(
        infer_flows(make_viruses(), make_sequences(), k = 4, group = "missing"),
        "group column"
    )
})

test_that("infer_flows attaches a per-segment table", {
    out <- infer_flows(make_viruses(), make_sequences(), k = 4)
    seg <- attr(out, "segments")

    expect_s3_class(seg, "data.frame")
    expect_named(seg, c("to", "segment", "from", "score", "runner_up",
                        "runner_score", "margin", "clade", "p_value",
                        "boot_support", "n_candidates", "status"))
    expect_true(all(seg$status %in% c("separated", "close", "no_donor",
                                      "no_comparison")))
    ## every recipient segment with an earlier donor has a row
    expect_equal(sort(paste(seg$to, seg$segment)),
                 sort(c("b HA", "b NA", "c HA", "c NA")))
})

test_that("a score below min_identity is reported as no_donor and makes no edge", {
    out <- infer_flows(
        make_viruses(),
        make_sequences(nac = "CCCCCCCCCCCCCCCC"),   # unlike any earlier NA
        k = 4, min_identity = 0.5, targets = "c"
    )
    seg <- attr(out, "segments")

    expect_equal(nrow(out), 1)                 # only the identical HA edge
    expect_equal(out$from, "a")
    expect_equal(seg$status[seg$segment == "NA"], "no_donor")
    expect_false("no_donor" %in% seg$status[seg$segment == "HA"])
})

test_that("a lone candidate has nothing to compare with", {
    seqs <- make_sequences(hob = "ACGTACGTACGTACGT",
                           nab = "TTTTGGGGCCCCAAAA")[1:4, ]
    out <- infer_flows(make_viruses(c(1990, 1995)), seqs, k = 4)
    seg <- attr(out, "segments")
    expect_equal(unique(seg$status), "no_comparison")
})

test_that("the default method and edge columns are unchanged", {
    out <- infer_flows(make_viruses(), make_sequences(), k = 4)
    expect_named(out, c("from", "to", "donor_group", "segment_name",
                        "n_segments", "n_donors", "support", "margin",
                        "ambiguous"))
})

test_that("alignment method reports a test, bootstrap and clades", {
    skip_if_not_installed("pwalign")
    set.seed(10)
    base <- paste(sample(c("A", "C", "G", "T"), 300, replace = TRUE),
                  collapse = "")
    mutate <- function(x, n) {
        chars <- strsplit(x, "")[[1]]
        pos <- sample(length(chars), n)
        chars[pos] <- vapply(chars[pos], function(z) {
            sample(setdiff(c("A", "C", "G", "T"), z), 1)
        }, character(1))
        paste(chars, collapse = "")
    }
    other <- paste(sample(c("A", "C", "G", "T"), 300, replace = TRUE),
                   collapse = "")
    viruses <- build_virus_info(
        id = c("a", "b", "c"), x = 1:3, y = 1, year = c(1990, 1995, 2000),
        segment_color = list("red", "blue", "green")
    )
    seqs <- data.frame(
        virus = c("a", "b", "c"), segment = "HA",
        sequence = c(mutate(base, 30), other, mutate(base, 3)),
        stringsAsFactors = FALSE
    )
    out <- infer_flows(viruses, seqs, method = "alignment", targets = "c",
                       seed = 1)
    seg <- attr(out, "segments")

    expect_equal(seg$from, "a")
    expect_equal(seg$status, "separated")
    expect_lt(seg$p_value, 0.05)
    expect_gte(seg$boot_support, 0.95)
    expect_equal(seg$runner_up, "b")
    expect_equal(out$from, "a")

    ## the same call is reproducible and leaves the caller's RNG alone
    set.seed(5); before <- runif(1)
    set.seed(5)
    again <- infer_flows(viruses, seqs, method = "alignment", targets = "c",
                         seed = 1)
    expect_equal(runif(1), before)
    expect_equal(attr(again, "segments")$boot_support, seg$boot_support)
})

test_that("alignment method reports no_donor for a non-homologous panel", {
    skip_if_not_installed("pwalign")
    set.seed(11)
    rnd <- function() paste(sample(c("A", "C", "G", "T"), 300, replace = TRUE),
                            collapse = "")
    viruses <- build_virus_info(
        id = c("a", "b", "c"), x = 1:3, y = 1, year = c(1990, 1995, 2000),
        segment_color = list("red", "blue", "green")
    )
    seqs <- data.frame(virus = c("a", "b", "c"), segment = "HA",
                       sequence = c(rnd(), rnd(), rnd()),
                       stringsAsFactors = FALSE)
    out <- infer_flows(viruses, seqs, method = "alignment", targets = "c")
    seg <- attr(out, "segments")

    expect_equal(seg$status, "no_donor")
    expect_equal(nrow(out), 0)
})
