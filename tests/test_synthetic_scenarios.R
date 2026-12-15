source("R/synthetic_data.R")

scenarios <- c("easy", "moderate", "shift")

datasets <- lapply(scenarios, function(s) {

    a <- trace_generate_synthetic(scenario = s)
    b <- trace_generate_synthetic(scenario = s)

    stopifnot(
        identical(a, b),
        identical(a$scenario, s),
        identical(dim(a$counts), c(500L, 240L)),
        all(is.finite(a$counts)),
        all(a$counts >= 0),
        all(colSums(a$counts) > 0)
    )

    cat("PASS: Reproducible scenario:", s, "\n")

    a
})

stopifnot(
    !identical(
        datasets[[1]]$counts,
        datasets[[2]]$counts
    ),
    !identical(
        datasets[[2]]$counts,
        datasets[[3]]$counts
    )
)

cat("PASS: Distinct data-generating scenarios.\n")
cat("ALL SCENARIO TESTS PASSED.\n")
