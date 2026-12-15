# TRACE-Omics HTTP inference regression tests.

base_url <- "http://127.0.0.1:8003"

stopifnot(
    requireNamespace("httr", quietly = TRUE),
    requireNamespace("jsonlite", quietly = TRUE)
)

root <- "artifacts/synthetic"

counts <- as.matrix(
    read.csv(
        file.path(root, "synthetic_counts.csv"),
        row.names = 1,
        check.names = FALSE
    )
)

make_payload <- function(x, model_id) {
    list(
        model_id = model_id,
        gene_ids = rownames(x),
        sample_ids = as.list(colnames(x)),
        counts = unname(x)
    )
}

request <- function(payload) {

    httr::POST(
        paste0(base_url, "/predict"),
        body = jsonlite::toJSON(
            payload,
            auto_unbox = TRUE,
            digits = 17
        ),
        httr::content_type_json(),
        httr::timeout(60)
    )
}

predict_http <- function(x, model_id) {

    response <- request(
        make_payload(x, model_id)
    )

    httr::stop_for_status(response)

    result <- jsonlite::fromJSON(
        httr::content(
            response,
            as = "text",
            encoding = "UTF-8"
        )
    )

    stopifnot(
        identical(result$model_id, model_id),
        identical(result$model_version, "0.1.0"),
        identical(result$intended_use, "software_demonstration")
    )

    result$predictions
}

tolerance <- 1e-10

for (id in c("Synthetic_RF")) {

    expected <- read.csv(
        file.path(
            root,
            "expected_predictions.csv"
        ),
        stringsAsFactors = FALSE
    )

    actual <- predict_http(counts, id)

    error <- max(abs(
        actual$case_score -
        expected$case_score
    ))

    cat(
        id,
        "maximum absolute probability difference:",
        format(error, scientific = TRUE),
        "\n"
    )

    stopifnot(
        identical(
            actual$sample_id,
            expected$sample_id
        ),
        error <= tolerance,
        identical(
            actual$research_class,
            expected$research_class
        )
    )

    cat("PASS:", id, "HTTP numerical equivalence.\n")

    reversed <- predict_http(
        counts[rev(seq_len(nrow(counts))), ,
               drop = FALSE],
        id
    )

    stopifnot(
        max(abs(
            actual$case_score -
            reversed$case_score
        )) <= tolerance
    )

    cat("PASS:", id, "HTTP gene-order invariance.\n")

    singleton <- do.call(
        rbind,
        lapply(seq_len(ncol(counts)), function(i) {
            predict_http(
                counts[, i, drop = FALSE],
                id
            )
        })
    )

    stopifnot(
        identical(
            actual$sample_id,
            singleton$sample_id
        ),
        max(abs(
            actual$case_score -
            singleton$case_score
        )) <= tolerance
    )

    cat("PASS:", id, "HTTP batch-singleton invariance.\n")
}

# Negative request tests.

expect_bad_request <- function(payload, label) {

    response <- request(payload)

    stopifnot(
        httr::status_code(response) == 400L
    )

    cat("PASS:", label, "\n")
}

# Unknown model.
payload <- make_payload(counts, "INVALID_MODEL")
expect_bad_request(payload, "Unknown model rejected.")

# Negative raw counts.
bad <- counts
bad[1, 1] <- -1
expect_bad_request(
    make_payload(bad, "Synthetic_RF"),
    "Negative counts rejected."
)

# Non-integer counts.
bad <- counts
bad[1, 1] <- 1.5
expect_bad_request(
    make_payload(bad, "Synthetic_RF"),
    "Non-integer counts rejected."
)

# Missing gene.
expect_bad_request(
    make_payload(
        counts[-1, , drop = FALSE],
        "Synthetic_RF"
    ),
    "Missing gene rejected."
)

# Duplicate gene identifier.
bad <- counts
rownames(bad)[2] <- rownames(bad)[1]

expect_bad_request(
    make_payload(bad, "Synthetic_RF"),
    "Duplicate gene rejected."
)

# Zero library size.
bad <- counts
bad[, 1] <- 0

expect_bad_request(
    make_payload(bad, "Synthetic_RF"),
    "Zero library rejected."
)

cat("\nALL HTTP INFERENCE TESTS PASSED.\n")

