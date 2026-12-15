# TRACE-Omics experiment registry.
# Defines experimental configurations independently of execution.

trace_load_registry <- function(
    path = "config/experiments/registry.yml"
) {
    if (!requireNamespace("yaml", quietly = TRUE)) {
        stop("The yaml package is required.")
    }

    if (!file.exists(path)) {
        stop("Experiment registry not found: ", path)
    }

    registry <- yaml::read_yaml(path)

    if (!identical(registry$framework, "TRACE-Omics")) {
        stop("Invalid framework identifier.")
    }

    experiments <- registry$experiments
    ids <- names(experiments)
    expected <- sprintf("EXP%02d", 1:5)

    if (!identical(ids, expected)) {
        stop("Registry must define EXP01 through EXP05.")
    }

    required <- c(
        "name",
        "objective",
        "manipulated_component",
        "depends_on",
        "implementation_status"
    )

    for (id in ids) {
        spec <- experiments[[id]]

        if (!all(required %in% names(spec))) {
            stop("Incomplete experiment specification: ", id)
        }

        deps <- unlist(spec$depends_on, use.names = FALSE)

        if (length(deps)) {
            earlier <- ids[seq_len(match(id, ids) - 1L)]

            if (!all(deps %in% earlier)) {
                stop("Invalid experiment dependency: ", id)
            }
        }

        if (!spec$implementation_status %in%
            c("reconciliation_required", "implemented", "verified")) {
            stop("Invalid implementation status: ", id)
        }
    }

    registry
}

trace_list_experiments <- function(registry = trace_load_registry()) {
    experiments <- registry$experiments

    do.call(
        rbind,
        lapply(names(experiments), function(id) {
            spec <- experiments[[id]]

            data.frame(
                experiment_id = id,
                name = spec$name,
                component = spec$manipulated_component,
                status = spec$implementation_status,
                stringsAsFactors = FALSE
            )
        })
    )
}
