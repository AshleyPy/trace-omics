# TRACE-Omics frozen research inference service.

trace_root <- Sys.getenv(
    "TRACE_OMICS_ROOT",
    unset = getwd()
)

source(file.path(trace_root, "R/predict_trace.R"))

trace_create_service <- function(
    model_dir = "prototype/private/models"
) {

    if (!requireNamespace("ranger", quietly = TRUE)) {
        stop("Package ranger is required.")
    }

    if (!requireNamespace("digest", quietly = TRUE)) {
        stop("Package digest is required.")
    }

    model_ids <- c("Model_A", "Model_B")

    expected_hashes <- c(
        Model_A = "94E4C1B4BDA813B7F71C2CAEB66FC012E1E3C543BB820D69F4320277320CB8EE",
        Model_B = "8ADB599E6FFA3E486B217D988A80733A04E1957CAABF5B728623594A7E7E7299"
    )

    bundles <- list()
    metadata <- list()

    for (id in model_ids) {

        path <- file.path(
            model_dir,
            paste0(id, "_RF.rds")
        )

        if (!file.exists(path)) {
            stop("Required model unavailable: ", id)
        }

        hash <- digest::digest(
            file = path,
            algo = "sha256"
        )

        if (!identical(
            tolower(hash),
            tolower(expected_hashes[[id]])
        )) {
            stop("Model integrity failure: ", id)
        }

        bundle <- readRDS(path)

        stopifnot(
            identical(bundle$algorithm, "RF"),
            identical(bundle$BEC, "None"),
            length(bundle$universe) == 4450L,
            length(bundle$genes) == 100L,
            !anyDuplicated(bundle$universe),
            !anyDuplicated(bundle$genes),
            all(bundle$genes %in% bundle$universe),
            bundle$threshold == 0.50
        )

        bundles[[id]] <- bundle

        metadata[[id]] <- list(
            model_id = id,
            algorithm = "Random Forest",
            model_version = "0.1.0",
            required_genes = 4450L,
            selected_genes = 100L,
            threshold = 0.50,
            sha256 = hash
        )
    }

    stopifnot(
        setequal(
            bundles$Model_A$universe,
            bundles$Model_B$universe
        )
    )

    list(

        health = function() {
            list(
                status = "ready",
                loaded_models = length(bundles),
                intended_use = "research_only"
            )
        },

        models = function() {
            metadata
        },

        schema = function() {
            list(
                orientation = "genes_by_samples",
                required_gene_count = 4450L,
                required_gene_ids =
                    bundles$Model_B$universe,
                count_type = "non_negative_integer",
                normalisation = "log2(CPM+1)",
                normalisation_denominator =
                    "fixed_4450_gene_universe",
                maximum_samples = 32L,
                missing_genes_allowed = FALSE
            )
        },

        predict = function(
            counts,
            model_id = "Model_B"
        ) {

            if (!model_id %in% model_ids) {
                stop("Unknown model identifier.")
            }

            if (!is.matrix(counts) ||
                ncol(counts) > 32L) {
                stop("Supply a matrix with at most 32 samples.")
            }

            predict_trace(
                bundles[[model_id]],
                counts
            )
        }
    )
}

