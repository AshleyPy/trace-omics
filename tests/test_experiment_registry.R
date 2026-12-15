source("R/experiment_registry.R")

registry <- trace_load_registry()
experiments <- trace_list_experiments(registry)

stopifnot(
    nrow(experiments) == 5L,
    identical(
        experiments$experiment_id,
        sprintf("EXP%02d", 1:5)
    ),
    identical(
        unlist(registry$experiments$EXP05$depends_on),
        sprintf("EXP%02d", 1:4)
    )
)

# Verify rejection of invalid experiment dependencies.
bad_registry <- registry
bad_registry$experiments$EXP01$depends_on <- list("EXP05")

tmp <- tempfile(fileext = ".yml")
yaml::write_yaml(bad_registry, tmp)

invalid <- tryCatch(
    {
        trace_load_registry(tmp)
        FALSE
    },
    error = function(e) TRUE
)

unlink(tmp)
stopifnot(invalid)

cat("PASS: Five-experiment registry contract.\n")
cat("PASS: Methodological dependency validation.\n")
cat("PASS: Invalid dependency rejection.\n")
