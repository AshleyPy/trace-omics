source("R/core.R")
source("R/data_contracts.R")
source("R/synthetic_data.R")

d <- trace_generate_synthetic()
d2 <- trace_generate_synthetic()

stopifnot(
    identical(d, d2),
    identical(dim(d$counts), c(500L, 240L)),
    nrow(d$metadata) == 240L,
    length(unique(d$metadata$study)) == 4L,
    sum(d$metadata$outcome == "case") == 120L,
    sum(d$metadata$outcome == "control") == 120L
)

cat("PASS: Deterministic synthetic data generation.\n")

tr <- which(d$metadata$study != "study_4")
te <- which(d$metadata$study == "study_4")

audit <- trace_validate_boundary(
    d$counts[, tr, drop = FALSE],
    d$counts[, te, drop = FALSE],
    d$metadata[tr, , drop = FALSE],
    d$metadata[te, , drop = FALSE],
    study_disjoint = TRUE
)

stopifnot(
    identical(audit$status, "PASS"),
    audit$source_n == 180,
    audit$target_n == 60,
    audit$shared_studies == 0
)

cat("PASS: Study-disjoint boundary validation.\n")

expect_error <- function(expr, pattern) {
    error <- tryCatch(
        {
            force(expr)
            NULL
        },
        error = function(e) conditionMessage(e)
    )

    stopifnot(
        !is.null(error),
        grepl(pattern, error, fixed = TRUE)
    )
}

train <- d$counts[, tr, drop = FALSE]
target <- d$counts[, te, drop = FALSE]

tm <- d$metadata[tr, , drop = FALSE]
vm <- d$metadata[te, , drop = FALSE]

# Reject negative counts.
bad <- target
bad[1, 1] <- -1

expect_error(
    trace_validate_boundary(train, bad, tm, vm),
    "Invalid raw counts"
)

cat("PASS: Invalid count rejection.\n")

# Reject duplicate participants.
bad_meta <- vm
bad_meta$participant_id[1] <- tm$participant_id[1]

expect_error(
    trace_validate_boundary(
        train, target, tm, bad_meta
    ),
    "Participant overlap"
)

cat("PASS: Participant leakage rejection.\n")

# Reject inconsistent gene ordering.
expect_error(
    trace_validate_boundary(
        train,
        target[rev(seq_len(nrow(target))), ],
        tm,
        vm
    ),
    "gene alignment failure"
)

cat("PASS: Feature alignment validation.\n")

# Reject shared studies in study-disjoint evaluation.
bad_meta <- vm
bad_meta$study[1] <- tm$study[1]

expect_error(
    trace_validate_boundary(
        train, target, tm, bad_meta,
        study_disjoint = TRUE
    ),
    "Study overlap"
)

cat("PASS: Study leakage rejection.\n")

# Reject duplicated expression profiles.
bad <- target
bad[, 1] <- train[, 1]

expect_error(
    trace_validate_boundary(
        train, bad, tm, vm
    ),
    "Exact expression-profile overlap"
)

cat("PASS: Exact-profile leakage rejection.\n")

# Verify existing participant-aware partitioning.
partition <- trace_make_partition(
    d$metadata,
    fraction = 0.8,
    seed = 7832L
)

stopifnot(
    sum(partition$partition == "development") == 192,
    sum(partition$partition == "holdout") == 48
)

cat("PASS: Participant-aware partitioning.\n")
cat("ALL DATA ENGINEERING TESTS PASSED.\n")
