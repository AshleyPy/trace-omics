source("R/experiment_registry.R")

r <- trace_load_registry()

e1 <- r$experiments$EXP01$predictive_benchmark
e2 <- r$experiments$EXP02$design
e3 <- r$experiments$EXP03$design
e4 <- r$experiments$EXP04$design
e5 <- r$experiments$EXP05$design

# Experiment 1: factorial design
stopifnot(
    length(e1$preprocessing) *
    length(e1$feature_selection) *
    length(e1$classifiers) == 105,
    e1$configurations_per_disease *
    length(e1$diseases) == 420,
    e1$outer_folds == 5,
    e1$inner_folds == 10,
    e1$tuning_evaluations == 20
)

cat("PASS EXP01: Factorial benchmarking contract.\n")

# Experiment 2: balanced sampling and partitioning
stopifnot(
    e2$cases + e2$controls == e2$total_n_per_disease,
    e2$development_n + e2$holdout_n ==
        e2$total_n_per_disease,
    e2$development_cases + e2$holdout_cases ==
        e2$cases,
    e2$development_controls + e2$holdout_controls ==
        e2$controls,
    e2$folds == 5,
    e2$repeats == 1
)

cat("PASS EXP02: Matched sampling contract.\n")

# Experiment 3: source-only analytical fitting
stopifnot(
    identical(e3$resampling, "LOSOCV"),
    isTRUE(e3$fit_preprocessing_on_source_only),
    isTRUE(e3$fit_feature_selection_on_source_only),
    !e3$independent_external_validation
)

cat("PASS EXP03: Study-disjoint design contract.\n")

# Experiment 4: matched classifier comparison
stopifnot(
    length(e4$classifiers) == 6,
    e4$evaluation_tasks * length(e4$classifiers) ==
        e4$classifier_evaluations,
    isTRUE(e4$matched_feature_identities),
    isTRUE(e4$matched_evaluation_assignments)
)

cat("PASS EXP04: Matched classifier contract.\n")

# Experiment 5: corrected population comparison
stopifnot(
    e5$model_A$development_n +
    e5$model_B$added_TB_observations ==
        e5$model_B$development_n,
    e5$matched_model_B$development_n ==
        e5$model_A$development_n,
    e5$common_holdout_n == 741,
    e5$common_gene_universe == 4450
)

n_classifiers <- length(e5$classifiers)
n_preprocessing <- length(e5$preprocessing$conditions)

stopifnot(
    2 * n_classifiers * n_preprocessing ==
        e5$fit_counts$pooled_comparison,
    e5$matched_model_B$repetitions * n_classifiers ==
        e5$fit_counts$matched_size,
    (e5$disease_exclusion$ordinary_tasks +
     e5$disease_exclusion$strict_tasks) *
        n_classifiers * n_preprocessing ==
        e5$fit_counts$disease_exclusion,
    sum(unlist(e5$fit_counts[
        c("pooled_comparison",
          "matched_size",
          "disease_exclusion")
    ])) == e5$fit_counts$total
)

cat("PASS EXP05: Population and fit-count contracts.\n")

# Frozen prototype specifications
stopifnot(
    e5$prototype$normalisation_gene_count == 4450,
    e5$prototype$selected_features == 100,
    e5$prototype$threshold == 0.50,
    as.numeric(e5$prototype$reproduction_tolerance) == 1e-10,
    identical(e5$prototype$intended_use, "research_only")
)

cat("PASS: Frozen prototype specification.\n")
cat("ALL SCIENTIFIC CONFIGURATION CONTRACTS PASSED.\n")
