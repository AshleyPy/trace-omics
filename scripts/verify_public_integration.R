# Automated public synthetic API integration test.

stopifnot(
    requireNamespace("processx", quietly = TRUE),
    requireNamespace("httr", quietly = TRUE)
)

rscript <- file.path(R.home("bin"), "Rscript")

main <- function() {

    status <- system2(
        rscript,
        "scripts/train_synthetic_model.R"
    )

    if (status != 0L) {
        stop("Synthetic model training failed.")
    }

    server <- processx::process$new(
        command = rscript,
        args = "scripts/run_synthetic_api.R",
        stdout = "|",
        stderr = "|",
        cleanup = TRUE,
        cleanup_tree = TRUE
    )

    on.exit({
        if (server$is_alive()) {
            server$kill_tree()
        }
    }, add = TRUE)

    ready <- FALSE

    for (i in seq_len(60L)) {

        if (!server$is_alive()) {
            stop(
                "API terminated: ",
                paste(
                    server$read_all_error_lines(),
                    collapse = "\n"
                )
            )
        }

        ready <- tryCatch({

            response <- httr::GET(
                "http://127.0.0.1:8003/health",
                httr::timeout(2)
            )

            body <- httr::content(
                response,
                as = "parsed"
            )

            httr::status_code(response) == 200L &&
                identical(body$status, "ready") &&
                identical(
                    body$data_origin,
                    "fully_synthetic"
                )

        }, error = function(e) FALSE)

        if (isTRUE(ready)) break

        Sys.sleep(1)
    }

    if (!ready) {
        stop("Public API failed readiness verification.")
    }

    cat("PASS: Automated API readiness.\n")

    status <- system2(
        rscript,
        "tests/test_synthetic_api.R"
    )

    if (status != 0L) {
        stop("HTTP integration tests failed.")
    }

    cat("\nALL PUBLIC INTEGRATION TESTS PASSED\n")
}

main()
