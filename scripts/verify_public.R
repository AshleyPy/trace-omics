# TRACE-Omics public verification suite.
# No private datasets or research models are required.

tests <- c(
    "tests/parse_all.R",
    "tests/test_contract_base.R",
    "tests/test_core.R",
    "tests/test_scientific_compatibility.R",
    "tests/test_experiment_registry.R",
    "tests/test_experiment_specifications.R",
    "tests/test_data_engineering.R",
    "tests/test_synthetic_scenarios.R"
)

rscript <- file.path(R.home("bin"), "Rscript")

for (test in tests) {

    cat("\n=== Running:", test, "===\n")

    status <- system2(rscript, test)

    if (status != 0L) {
        stop("Verification failed: ", test)
    }

    cat("PASS:", test, "\n")
}

cat("\nALL PUBLIC VERIFICATION TESTS PASSED\n")
