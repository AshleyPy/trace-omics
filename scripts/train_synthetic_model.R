# Train a public, fully synthetic inference demonstration model.
# This is not a clinically validated model.

source("R/predict_trace.R")

stopifnot(
    requireNamespace("ranger", quietly = TRUE),
    requireNamespace("digest", quietly = TRUE)
)

RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(7832L)

p <- 4450L
n <- 240L

universe <- sprintf(
    "SYNTH_GENE_%05d",
    seq_len(p)
)

sample_ids <- sprintf(
    "synthetic_%04d",
    seq_len(n)
)

outcome <- rep(
    c(0L, 1L),
    each = n / 2L
)

baseline <- rnorm(p, log(40), 0.6)

eta <- matrix(
    baseline,
    nrow = p,
    ncol = n
)

effect <- numeric(p)
effect[1:25] <- 0.35
effect[26:50] <- -0.30

eta <- eta + outer(effect, outcome)

counts <- matrix(
    rnbinom(
        p * n,
        mu = as.vector(exp(eta)),
        size = 10
    ),
    nrow = p,
    dimnames = list(universe, sample_ids)
)

# Stratified development and evaluation partitions.
train <- sort(c(
    sample(which(outcome == 0L), 96L),
    sample(which(outcome == 1L), 96L)
))

test <- setdiff(seq_len(n), train)

# The normalisation denominator is the full fixed universe.
z <- t(log2(
    sweep(counts, 2, colSums(counts), "/") *
        1e6 + 1
))

# Feature screening is estimated exclusively from development data.
v <- apply(
    z[train, , drop = FALSE],
    2,
    var
)

prefilter <- names(
    sort(v, decreasing = TRUE)
)[1:1000]

y <- factor(
    outcome[train],
    levels = c(0, 1)
)

screen <- ranger::ranger(
    x = as.data.frame(
        z[train, prefilter, drop = FALSE]
    ),
    y = y,
    probability = TRUE,
    importance = "permutation",
    num.trees = 200L,
    min.node.size = 5L,
    num.threads = 1L,
    seed = 7832L
)

genes <- names(sort(
    screen$variable.importance,
    decreasing = TRUE
))[1:100]

model <- ranger::ranger(
    x = as.data.frame(
        z[train, genes, drop = FALSE]
    ),
    y = y,
    probability = TRUE,
    num.trees = 1000L,
    min.node.size = 5L,
    mtry = 10L,
    num.threads = 1L,
    seed = 7832L
)

bundle <- list(
    algorithm = "RF",
    BEC = "None",
    universe = universe,
    genes = genes,
    model = model,
    threshold = 0.50,
    model_id = "Synthetic_RF",
    model_version = "0.1.0",
    data_origin = "fully_synthetic",
    intended_use = "software_demonstration"
)

output <- "artifacts/synthetic"

dir.create(
    output,
    recursive = TRUE,
    showWarnings = FALSE
)

model_path <- file.path(
    output,
    "Synthetic_RF.rds"
)

saveRDS(bundle, model_path)

# Evaluate the synthetic model with the original prediction engine.
evaluation_counts <- counts[, test, drop = FALSE]

predictions <- predict_trace(
    model_path,
    evaluation_counts
)

stopifnot(
    nrow(predictions) == length(test),
    all(is.finite(predictions$case_score)),
    all(predictions$case_score >= 0),
    all(predictions$case_score <= 1)
)

# Save three synthetic examples for API regression testing.
example_counts <- evaluation_counts[, 1:3, drop = FALSE]

expected <- predict_trace(
    model_path,
    example_counts
)

write.csv(
    example_counts,
    file.path(output, "synthetic_counts.csv")
)

write.csv(
    expected,
    file.path(output, "expected_predictions.csv"),
    row.names = FALSE
)

write.csv(
    data.frame(
        sample_id = sample_ids[test],
        outcome = outcome[test],
        case_score = predictions$case_score
    ),
    file.path(output, "holdout_predictions.csv"),
    row.names = FALSE
)

manifest <- list(
    model_id = "Synthetic_RF",
    model_version = "0.1.0",
    seed = 7832L,
    source = "fully_synthetic",
    development_n = length(train),
    holdout_n = length(test),
    required_genes = length(universe),
    selected_genes = length(genes),
    sha256 = digest::digest(
        file = model_path,
        algo = "sha256"
    )
)

jsonlite::write_json(
    manifest,
    file.path(output, "model_manifest.json"),
    pretty = TRUE,
    auto_unbox = TRUE
)

print(expected)
print(manifest)

cat("\nPUBLIC SYNTHETIC MODEL GENERATION PASS\n")
