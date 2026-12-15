# Local verification of authorised frozen research models.
# Restricted model artefacts are not distributed.

source("R/predict_trace.R")

root <- "prototype/private"

if (!dir.exists(root)) {
    stop("Authorised local prototype archive is required.")
}

counts <- as.matrix(
    read.csv(
        file.path(
            root,
            "example/synthetic_counts.csv"
        ),
        row.names = 1,
        check.names = FALSE
    )
)

for (id in c("Model_A", "Model_B")) {

    model_path <- file.path(
        root,
        "models",
        paste0(id, "_RF.rds")
    )

    expected <- read.csv(
        file.path(
            root,
            "example",
            paste0(id, "_expected.csv")
        ),
        stringsAsFactors = FALSE
    )

    actual <- predict_trace(
        model_path,
        counts
    )

    stopifnot(
        identical(
            actual$sample_id,
            expected$sample_id
        ),
        max(abs(
            actual$case_score -
            expected$case_score
        )) <= 1e-10,
        identical(
            actual$research_class,
            expected$research_class
        )
    )

    reversed <- predict_trace(
        model_path,
        counts[rev(seq_len(nrow(counts))), ,
               drop = FALSE]
    )

    stopifnot(
        max(abs(
            actual$case_score -
            reversed$case_score
        )) <= 1e-10
    )

    singleton <- do.call(
        rbind,
        lapply(seq_len(ncol(counts)), function(i) {
            predict_trace(
                model_path,
                counts[, i, drop = FALSE]
            )
        })
    )

    stopifnot(
        max(abs(
            actual$case_score -
            singleton$case_score
        )) <= 1e-10
    )

    cat("PASS:", id, "archived predictions.\n")
    cat("PASS:", id, "gene-order invariance.\n")
    cat("PASS:", id, "batch-singleton invariance.\n")
}

cat("ALL FROZEN PROTOTYPE TESTS PASSED.\n")
