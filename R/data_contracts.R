# TRACE-Omics source-target evaluation contracts.

trace_validate_boundary <- function(
    train,
    target,
    train_meta,
    target_meta,
    study_disjoint = FALSE,
    check_profiles = TRUE
) {
    validate_input <- function(x, meta) {

        if (!is.matrix(x) || !is.numeric(x)) {
            stop("Counts must be a numeric matrix.")
        }

        if (nrow(x) == 0L || ncol(x) == 0L) {
            stop("Empty count matrix.")
        }

        if (any(!is.finite(x)) ||
            any(x < 0) ||
            any(x != round(x))) {
            stop("Invalid raw counts.")
        }

        totals <- colSums(x)

        if (any(!is.finite(totals)) ||
            any(totals <= 0)) {
            stop("Invalid library totals.")
        }

        valid_ids <- function(ids) {
            !is.null(ids) &&
            !anyNA(ids) &&
            all(nzchar(trimws(as.character(ids)))) &&
            !anyDuplicated(ids)
        }

        if (!valid_ids(rownames(x))) {
            stop("Invalid gene identifiers.")
        }

        if (!valid_ids(colnames(x))) {
            stop("Invalid sample identifiers.")
        }

        required <- c(
            "sample_id",
            "participant_id",
            "study",
            "outcome"
        )

        if (!all(required %in% names(meta))) {
            stop("Missing required metadata.")
        }

        if (anyNA(meta[, required, drop = FALSE])) {
            stop("Missing metadata values.")
        }

        for (field in required) {
            if (any(!nzchar(trimws(
                as.character(meta[[field]])
            )))) {
                stop("Empty metadata field: ", field)
            }
        }

        if (!identical(
            colnames(x),
            as.character(meta$sample_id)
        )) {
            stop("Sample alignment failure.")
        }

        if (!all(meta$outcome %in%
            c("case", "control"))) {
            stop("Invalid outcome labels.")
        }

        invisible(TRUE)
    }

    validate_input(train, train_meta)
    validate_input(target, target_meta)

    if (!identical(
        rownames(train),
        rownames(target)
    )) {
        stop("Source-target gene alignment failure.")
    }

    if (length(intersect(
        train_meta$sample_id,
        target_meta$sample_id
    ))) {
        stop("Sample overlap detected.")
    }

    if (length(intersect(
        train_meta$participant_id,
        target_meta$participant_id
    ))) {
        stop("Participant overlap detected.")
    }

    if (length(unique(train_meta$outcome)) != 2L) {
        stop("Source training requires both classes.")
    }

    shared_studies <- intersect(
        as.character(train_meta$study),
        as.character(target_meta$study)
    )

    if (study_disjoint && length(shared_studies)) {
        stop("Study overlap detected.")
    }

    if (check_profiles) {

        if (!requireNamespace("digest", quietly = TRUE)) {
            stop("The digest package is required.")
        }

        profile_hash <- function(x) {
            vapply(
                seq_len(ncol(x)),
                function(i) {
                    digest::digest(
                        as.numeric(x[, i]),
                        algo = "sha256"
                    )
                },
                character(1)
            )
        }

        if (length(intersect(
            profile_hash(train),
            profile_hash(target)
        ))) {
            stop("Exact expression-profile overlap detected.")
        }
    }

    list(
        status = "PASS",
        source_n = ncol(train),
        target_n = ncol(target),
        genes = nrow(train),
        source_studies = length(unique(train_meta$study)),
        target_studies = length(unique(target_meta$study)),
        shared_studies = length(shared_studies),
        study_disjoint = study_disjoint,
        exact_profiles_checked = check_profiles
    )
}
