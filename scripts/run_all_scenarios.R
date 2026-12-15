# Run all synthetic scenarios and generate evaluation reports.

source("R/evaluation_plots.R")

scenarios <- c("easy", "moderate", "shift")

root <- file.path(
    path.expand("~"),
    "TRACE_Omics_demo_outputs"
)

for (scenario in scenarios) {

    cat("\n=== Scenario:", scenario, "===\n")

    status <- system2(
        file.path(R.home("bin"), "Rscript"),
        c("scripts/run_synthetic_demo.R", scenario)
    )

    if (status != 0L) {
        stop("Scenario execution failed: ", scenario)
    }

    trace_plot_evaluation(
        file.path(root, scenario)
    )
}

summary <- do.call(
    rbind,
    lapply(scenarios, function(scenario) {
        read.csv(
            file.path(
                root,
                scenario,
                "summary.csv"
            )
        )
    })
)

write.csv(
    summary,
    file.path(root, "scenario_comparison.csv"),
    row.names = FALSE
)

print(summary, row.names = FALSE)

cat("\nALL SCENARIOS AND REPORTS PASSED\n")
cat("Output directory:", root, "\n")
