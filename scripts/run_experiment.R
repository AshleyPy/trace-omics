# TRACE-Omics experimental framework interface.

source("R/experiment_registry.R")

args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0L) {
    cat(
        "TRACE-Omics experiment interface\n",
        "Usage:\n",
        "  Rscript scripts/run_experiment.R --list\n",
        "  Rscript scripts/run_experiment.R --describe EXP01\n",
        sep = ""
    )

} else if (identical(args, "--list")) {

    print(trace_list_experiments(), row.names = FALSE)

} else if (
    length(args) == 2L &&
    identical(args[[1]], "--describe")
) {
    registry <- trace_load_registry()
    id <- args[[2]]

    if (!id %in% names(registry$experiments)) {
        stop("Unknown experiment: ", id)
    }

    cat(id, "\n")
    print(registry$experiments[[id]])

} else {
    stop("Invalid command. Run without arguments for usage.")
}
