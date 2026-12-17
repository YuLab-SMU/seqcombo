# Internal research prototype; deliberately not part of the visualization API.
# This ranks earlier references separately for each segment. It does not test
# whether a single source explains the whole sample: even without reassortment,
# different segments may match different references. If the source is absent,
# even a clearly separated match may be wrong. Groups describe candidates,
# not verified parents. Scores and bootstrap support are not calibrated error
# probabilities; the false-positive rate for whole events is unknown.
# Keep for internal comparisons only. Public plots use supplied relationships.
infer_flows <- function(data, sequences, virus = NULL, segment = "segment",
                        sequence = "sequence", year = "year",
                        method = c("kmer", "alignment"), k = 8,
                        min_identity = NULL, min_margin = 0.005,
                        clade_cut = 0.05, alpha = 0.05, min_support = 0.95,
                        n_boot = 500L, seed = 1L,
                        targets = NULL, group = NULL, ...) {
    method <- match.arg(method)
    if (is.null(min_identity)) {
        min_identity <- if (method == "kmer") 0.2 else 0.8
    }
    if (method == "alignment" && !requireNamespace("pwalign", quietly = TRUE)) {
        stop("method = \"alignment\" requires the 'pwalign' package...",
             call. = FALSE)
    }
    vi <- if (inherits(data, "seqcombo_data")) data$virus_info else data
    if (!is.data.frame(vi)) {
        stop("'data' must be a seqcombo_data or a virus_info data frame...",
             call. = FALSE)
    }
    if (!is.data.frame(sequences)) {
        stop("'sequences' must be a data frame...", call. = FALSE)
    }
    virus <- seqcombo_column(vi, virus,
                             c("virus", "id", "strain", "isolate", "name"),
                             "virus")
    if (!year %in% colnames(vi)) {
        stop(sprintf("year column '%s' is required in 'data'...", year),
             call. = FALSE)
    }
    seq_virus <- if (!is.null(virus) && virus %in% colnames(sequences)) {
        virus
    } else {
        hit <- intersect(c("virus", "id", "strain", "isolate", "name"),
                         colnames(sequences))
        if (length(hit) == 0L) {
            stop("could not find a virus column in 'sequences'...", call. = FALSE)
        }
        hit[1]
    }
    if (!all(c(seq_virus, segment, sequence) %in% colnames(sequences))) {
        missing <- setdiff(c(seq_virus, segment, sequence), colnames(sequences))
        stop(sprintf("sequence columns not found: %s",
                     paste(missing, collapse = ", ")), call. = FALSE)
    }

    vi$..virus_id <- as.character(vi[[virus]])
    vi$..year <- suppressWarnings(as.numeric(vi[[year]]))
    if (anyNA(vi$..year)) {
        stop("sampling years must be numeric and non-missing...", call. = FALSE)
    }
    if (anyDuplicated(vi$..virus_id)) {
        stop("virus ids in 'data' must be unique...", call. = FALSE)
    }
    if (!is.null(group)) {
        if (!group %in% colnames(vi)) {
            stop(sprintf("group column '%s' not found in 'data'...", group),
                 call. = FALSE)
        }
        vi$..group <- as.character(vi[[group]])
        if (anyNA(vi$..group) || any(!nzchar(vi$..group))) {
            stop("donor group labels must not be missing or empty...",
                 call. = FALSE)
        }
    } else {
        vi$..group <- vi$..virus_id
    }

    sequences$..virus_id <- as.character(sequences[[seq_virus]])
    sequences$..segment <- as.character(sequences[[segment]])
    sequences$..sequence <- toupper(gsub("[^ACGTNacgtn]", "",
                                         sequences[[sequence]]))
    if (anyNA(sequences$..sequence) || any(!nzchar(sequences$..sequence))) {
        stop("sequences must not be missing or empty...", call. = FALSE)
    }
    if (anyDuplicated(paste(sequences$..virus_id, sequences$..segment))) {
        stop("each virus-segment pair must have exactly one sequence...",
             call. = FALSE)
    }
    sequences <- sequences[sequences$..virus_id %in% vi$..virus_id, , drop = FALSE]
    if (nrow(sequences) == 0L) {
        stop("no sequence ids match the virus ids in 'data'...", call. = FALSE)
    }

    sequences$..row <- seq_len(nrow(sequences))
    if (method == "kmer") {
        k <- as.integer(k)
        if (is.na(k) || k < 1L) {
            stop("'k' must be a positive integer...", call. = FALSE)
        }
        sequences$..kmers <- lapply(sequences$..sequence,
                                    function(x) canonical_kmers(x, k))
    }

    ## map each sequence row to its virus year
    sequences$..year <- vi$..year[match(sequences$..virus_id, vi$..virus_id)]
    sequences$..segment <- as.character(sequences$..segment)

    recipient_ids <- vi$..virus_id[vi$..virus_id %in% sequences$..virus_id]
    if (!is.null(targets)) {
        targets <- as.character(targets)
        missing <- setdiff(targets, recipient_ids)
        if (length(missing)) {
            stop(sprintf("target viruses not found: %s",
                         paste(missing, collapse = ", ")), call. = FALSE)
        }
        recipient_ids <- targets
    }
    detail_reports <- list()
    cache <- new.env(parent = emptyenv())
    rows <- with_seed(seed, {
        out <- list()
        for (recipient in recipient_ids) {
            rec_year <- vi$..year[match(recipient, vi$..virus_id)]
            rec_seqs <- sequences[sequences$..virus_id == recipient, ,
                                  drop = FALSE]
            for (i in seq_len(nrow(rec_seqs))) {
                seg <- rec_seqs$..segment[i]
                donors <- sequences[
                    sequences$..segment == seg &
                    sequences$..virus_id != recipient &
                    sequences$..year < rec_year,
                    , drop = FALSE
                ]
                if (!nrow(donors)) {
                    detail_reports[[length(detail_reports) + 1L]] <- display_report(
                        recipient, seg, NULL, NULL, NULL)
                    next
                }
                row <- if (method == "kmer") {
                    score_segment_kmer(rec_seqs[i, , drop = FALSE], donors,
                                       min_identity, min_margin)
                } else {
                    score_segment_alignment(
                        rec_seqs[i, , drop = FALSE], donors, cache,
                        min_identity, clade_cut, alpha, min_support, n_boot
                    )
                }
                ids <- donors$..virus_id
                labels <- if (!is.null(group)) vi$..group[match(ids, vi$..virus_id)]
                detail_reports[[length(detail_reports) + 1L]] <- display_report(
                    recipient, seg, row, ids, labels)
                row$to <- recipient
                row$segment <- seg
                out[[length(out) + 1L]] <- row
            }
        }
        out
    })

    detail <- finish_segment_table(rows)
    flows <- assemble_flows(detail, vi)
    attr(flows, "segments") <- detail
    reports <- if (length(detail_reports)) do.call(rbind, detail_reports) else
        display_report(character(), character(), NULL, NULL, NULL)
    attr(flows, "reports") <- reports
    flows
}

# Render the existing panel decision; never use the aggregated edge representative.
display_report <- function(to, segment, row, ids, labels) {
    level <- "unresolved"
    label <- NA_character_
    if (!is.null(row) && identical(row$status, "separated")) {
        multi <- !is.na(row$clade) && row$clade != row$from
        if (multi && is.null(labels)) {
            level <- "group"
            label <- row$clade
        } else if (!multi && is.null(labels)) {
            level <- "individual"
            label <- row$from
        } else if (!multi && length(unique(labels)) > 1L) {
            level <- "group"
            label <- labels[match(row$from, ids)]
        }
        # Do not reconcile supplied labels and a multi-member cluster by guessing.
    }
    n <- length(to)
    data.frame(case = if (n) paste(to, segment, sep = " / ") else character(),
               to = to, segment = segment, level = rep(level, n),
               label = rep(label, n), stringsAsFactors = FALSE)
}

finish_segment_table <- function(rows) {
    cols <- c("to", "segment", "from", "score", "runner_up", "runner_score",
              "margin", "clade", "p_value", "boot_support", "n_candidates",
              "status")
    if (length(rows) == 0L) {
        out <- data.frame(
            to = character(), segment = character(), from = character(),
            score = numeric(), runner_up = character(),
            runner_score = numeric(), margin = numeric(),
            clade = character(), p_value = numeric(),
            boot_support = numeric(), n_candidates = integer(),
            status = character(), stringsAsFactors = FALSE
        )
        return(out)
    }
    out <- do.call(rbind, rows)
    out <- out[order(out$to, out$segment), cols, drop = FALSE]
    rownames(out) <- NULL
    out
}

assemble_flows <- function(detail, vi) {
    keep <- detail[detail$status != "no_donor" & !is.na(detail$from), ,
                   drop = FALSE]
    if (nrow(keep) == 0L) {
        return(empty_inferred_flow_info())
    }
    raw <- data.frame(
        from = keep$from, to = keep$to, segment = keep$segment,
        support = keep$score, margin = keep$margin,
        ambiguous = keep$status == "close",
        stringsAsFactors = FALSE
    )
    raw$donor_group <- vi$..group[match(raw$from, vi$..virus_id)]
    raw <- raw[order(raw$to, raw$donor_group, raw$from, raw$segment), ,
               drop = FALSE]

    out <- lapply(split(raw, paste(raw$to, raw$donor_group, sep = "\r")),
                  function(d) {
        support_by_donor <- tapply(d$support, d$from, mean)
        representative <- names(sort(support_by_donor, decreasing = TRUE))[1]
        data.frame(
            from = representative,
            to = d$to[1],
            donor_group = d$donor_group[1],
            segment_name = I(list(unique(d$segment))),
            n_segments = nrow(d),
            n_donors = length(unique(d$from)),
            support = mean(d$support),
            margin = if (all(is.na(d$margin))) NA_real_
                     else min(d$margin, na.rm = TRUE),
            ambiguous = any(d$ambiguous),
            stringsAsFactors = FALSE
        )
    })
    out <- do.call(rbind, out)
    rownames(out) <- NULL
    out
}

segment_row <- function(from = NA_character_, score = NA_real_,
                        runner_up = NA_character_, runner_score = NA_real_,
                        clade = NA_character_, p_value = NA_real_,
                        boot_support = NA_real_, n_candidates = 0L,
                        status = "no_comparison") {
    data.frame(
        from = from, score = score, runner_up = runner_up,
        runner_score = runner_score,
        margin = if (is.na(score) || is.na(runner_score)) NA_real_
                 else score - runner_score,
        clade = clade, p_value = p_value, boot_support = boot_support,
        n_candidates = as.integer(n_candidates), status = status,
        stringsAsFactors = FALSE
    )
}

score_segment_kmer <- function(rec, donors, min_identity, min_margin) {
    scores <- vapply(seq_len(nrow(donors)), function(j) {
        jaccard(rec$..kmers[[1]], donors$..kmers[[j]])
    }, numeric(1))
    ord <- order(scores, decreasing = TRUE, na.last = TRUE)
    best <- ord[1]
    second <- if (length(ord) > 1L) ord[2] else NA_integer_
    sec_id <- if (is.na(second)) NA_character_ else donors$..virus_id[second]
    sec_score <- if (is.na(second)) NA_real_ else scores[second]

    status <- if (!is.finite(scores[best]) || scores[best] < min_identity) {
        "no_donor"
    } else if (is.na(second)) {
        "no_comparison"
    } else if (scores[best] - scores[second] < min_margin) {
        "close"
    } else {
        "separated"
    }
    segment_row(donors$..virus_id[best], scores[best], sec_id, sec_score,
                n_candidates = nrow(donors), status = status)
}

score_segment_alignment <- function(rec, donors, cache, min_identity,
                                    clade_cut, alpha, min_support, n_boot) {
    target <- rec$..sequence[1]
    M <- vapply(donors$..sequence, function(x) mismatch_vector(target, x),
                numeric(nchar(target)),
                USE.NAMES = FALSE)
    if (is.null(dim(M))) M <- matrix(M, ncol = nrow(donors))
    ident <- 1 - colMeans(M)
    ord <- order(ident, decreasing = TRUE)
    b <- ord[1]
    n <- nrow(donors)

    if (ident[b] < min_identity) {
        r <- if (n > 1L) ord[2] else NA_integer_
        return(segment_row(
            donors$..virus_id[b], ident[b],
            if (is.na(r)) NA_character_ else donors$..virus_id[r],
            if (is.na(r)) NA_real_ else ident[r],
            n_candidates = n, status = "no_donor"
        ))
    }
    if (n == 1L) {
        return(segment_row(donors$..virus_id[b], ident[b],
                           clade = donors$..virus_id[b], n_candidates = n,
                           status = "no_comparison"))
    }

    D <- matrix(0, n, n)
    for (i in seq_len(n - 1L)) {
        for (j in seq(i + 1L, n)) {
            D[i, j] <- D[j, i] <- 1 - pair_identity(
                donors, i, j, cache
            )
        }
    }
    cl <- stats::cutree(stats::hclust(stats::as.dist(D), "average"),
                        h = clade_cut)
    same <- cl == cl[b]
    clade <- paste(donors$..virus_id[same], collapse = "+")
    out <- which(!same)
    if (length(out) == 0L) {
        return(segment_row(donors$..virus_id[b], ident[b], clade = clade,
                           n_candidates = n, status = "no_comparison"))
    }

    r <- out[which.max(ident[out])]
    differ <- M[, b] != M[, r]
    nb <- sum(M[differ, b] == 0)
    n_diff <- sum(differ)
    p <- if (n_diff > 0L) stats::binom.test(nb, n_diff, 0.5)$p.value else 1

    L <- nrow(M)
    wins <- 0L
    for (i in seq_len(n_boot)) {
        sc <- colMeans(M[sample.int(L, L, replace = TRUE), , drop = FALSE])
        if (min(sc[same]) < min(sc[out])) wins <- wins + 1L
    }
    boot <- wins / n_boot

    status <- if (p < alpha && boot >= min_support) "separated" else "close"
    segment_row(donors$..virus_id[b], ident[b], donors$..virus_id[r],
                ident[r], clade = clade, p_value = p, boot_support = boot,
                n_candidates = n, status = status)
}

## 1 = the donor differs from the recipient (mismatch, or a gap in the donor),
## in the recipient's coordinates; donor insertions are ignored.
mismatch_vector <- function(target, donor) {
    al <- pwalign::pairwiseAlignment(donor, target, type = "global",
                                     substitutionMatrix = NULL)
    pat <- strsplit(as.character(pwalign::alignedPattern(al)), "")[[1]]
    sub <- strsplit(as.character(pwalign::alignedSubject(al)), "")[[1]]
    keep <- sub != "-"
    as.numeric(pat[keep] != sub[keep])
}

pair_identity <- function(donors, i, j, cache) {
    key <- paste(sort(c(donors$..row[i], donors$..row[j])), collapse = "-")
    if (!is.null(cache[[key]])) return(cache[[key]])
    al <- pwalign::pairwiseAlignment(donors$..sequence[i], donors$..sequence[j],
                                     type = "global", substitutionMatrix = NULL)
    value <- as.numeric(pwalign::pid(al)) / 100
    cache[[key]] <- value
    value
}

with_seed <- function(seed, expr) {
    if (is.null(seed)) return(expr)
    had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (had) old <- get(".Random.seed", envir = globalenv())
    on.exit({
        if (had) {
            assign(".Random.seed", old, envir = globalenv())
        } else if (exists(".Random.seed", envir = globalenv(),
                          inherits = FALSE)) {
            rm(".Random.seed", envir = globalenv())
        }
    })
    set.seed(seed)
    expr
}

empty_inferred_flow_info <- function() {
    out <- data.frame(
        from = character(), to = character(), donor_group = character(),
        n_segments = integer(), n_donors = integer(), support = numeric(),
        margin = numeric(), ambiguous = logical(),
        stringsAsFactors = FALSE
    )
    out$segment_name <- I(vector("list", 0L))
    out
}

canonical_kmers <- function(seq, k = 8) {
    seq <- toupper(gsub("[^ACGT]", "", seq))
    n <- nchar(seq) - k + 1L
    if (n < 1L) return(character())
    subs <- substring(seq, 1:n, k:(n + k - 1L))
    rc <- chartr("ACGT", "TGCA", subs)
    rc <- vapply(strsplit(rc, ""), function(x) paste(rev(x), collapse = ""),
                 character(1))
    unique(ifelse(subs <= rc, subs, rc))
}

jaccard <- function(a, b) {
    if (!length(a) || !length(b)) return(NA_real_)
    length(intersect(a, b)) / length(union(a, b))
}
