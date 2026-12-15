# TRACE-Omics public synthetic ML demonstration.
# Not a numerical reproduction of the dissertation.

source("R/core.R")
source("R/study_models.R")
source("R/data_contracts.R")
source("R/synthetic_data.R")
source("R/evaluation_reporting.R")

trace_require(c(
    "ranger", "matrixStats",
    "pROC", "PRROC", "digest"
))

args <- commandArgs(trailingOnly = TRUE)

if (length(args) > 1L) {
    stop("Usage: Rscript scripts/run_synthetic_demo.R [easy|moderate|shift]")
}

scenario <- if (length(args)) args[[1L]] else "easy"

d <- trace_generate_synthetic(scenario = scenario)
prediction_records <- list()
x <- d$counts
m <- d$metadata

# Compatibility with the existing analytical functions.
m$disease <- m$outcome
m$cohort <- factor(m$study)
m$cohort_group <- factor(m$study)

partition <- trace_make_partition(
    m,
    fraction = 0.8,
    seed = d$seed
)

m$partition <- partition$partition[
    match(m$sample_id, partition$sample_id)
]

development <- which(m$partition == "development")
holdout <- which(m$partition == "holdout")

parameters <- list(
    prefilter = 250L,
    screening_trees = 100L,
    final_trees = 200L,
    min_node_size = 5L,
    threads = 1L
)

run_task <- function(
    tr, te, label,
    study_disjoint = FALSE,
    seed = 7832L
) {

    audit <- trace_validate_boundary(
        x[, tr, drop = FALSE],
        x[, te, drop = FALSE],
        m[tr, , drop = FALSE],
        m[te, , drop = FALSE],
        study_disjoint = study_disjoint
    )

    fit <- trace_rf(
        train = x[, tr, drop = FALSE],
        new = x[, te, drop = FALSE],
        meta = m[tr, , drop = FALSE],
        new_meta = m[te, , drop = FALSE],
        representation = "logCPM",
        genes = 25L,
        weighted = FALSE,
        seed = seed,
        parameters = parameters,
        project_root = getwd()
    )

    prediction_records[[label]] <<- data.frame(
        evaluation = label,
        sample_id = m$sample_id[te],
        study = m$study[te],
        outcome = as.character(m$outcome[te]),
        probability = fit$probability,
        stringsAsFactors = FALSE
    )

    metrics <- trace_metrics(
        m$outcome[te],
        fit$probability,
        threshold = 0.50
    )

    data.frame(
        evaluation = label,
        source_n = audit$source_n,
        target_n = audit$target_n,
        shared_studies = audit$shared_studies,
        as.list(metrics),
        check.names = FALSE
    )
}

results <- list()

# Study-exclusion evaluation within development.
studies <- unique(m$study[development])

for (i in seq_along(studies)) {

    s <- studies[i]

    tr <- development[m$study[development] != s]
    te <- development[m$study[development] == s]

    results[[i]] <- run_task(
        tr,
        te,
        paste0("LOSO_", s),
        study_disjoint = TRUE,
        seed = trace_seed(i, base = d$seed)
    )
}

# Final represented-study holdout.
results[[length(results) + 1L]] <- run_task(
    development,
    holdout,
    "represented_study_holdout",
    seed = trace_seed(100, base = d$seed)
)

results <- do.call(rbind, results)

cat("\nTRACE-Omics synthetic demonstration\n")
cat("Data origin: fully synthetic\n")
cat("Scenario:", scenario, "\n")
cat("Model: random forest\n")
cat("Selected genes: 25\n")
cat("Decision threshold: fixed 0.50\n\n")

print(results, row.names = FALSE, digits = 4)

loso <- results[grepl("^LOSO_", results$evaluation), ]

cat("\nLOSO mean AUROC:", mean(loso$AUROC), "\n")
cat("LOSO worst-study AUROC:", min(loso$AUROC), "\n")
cat("LOSO AUROC SD:", sd(loso$AUROC), "\n")

stopifnot(
    nrow(results) == 5L,
    all(is.finite(results$AUROC)),
    all(loso$shared_studies == 0),
    sum(loso$target_n) == length(development)
)

output_dir <- file.path(
    path.expand("~"),
    "TRACE_Omics_demo_outputs",
    scenario
)

report <- trace_write_evaluation(
    results = results,
    predictions = do.call(rbind, prediction_records),
    scenario = scenario,
    output_dir = output_dir,
    seed = d$seed,
    settings = d$settings
)

cat("\nEvaluation summary:\n")
print(report$summary, row.names = FALSE)

cat("\nIllustrative monitoring alerts:\n")
print(report$alerts, row.names = FALSE)

cat("\nReports saved to:", output_dir, "\n")
cat("\nEND-TO-END SYNTHETIC DEMONSTRATION PASS\n")


