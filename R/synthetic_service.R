# Public synthetic inference service.

trace_create_synthetic_service <- function(
    root = getwd()
) {

    source(file.path(root, "R/predict_trace.R"))

    model_dir <- file.path(
        root, "artifacts/synthetic"
    )

    model_path <- file.path(
        model_dir, "Synthetic_RF.rds"
    )

    manifest <- jsonlite::read_json(
        file.path(model_dir, "model_manifest.json")
    )

    hash <- digest::digest(
        file = model_path,
        algo = "sha256"
    )

    stopifnot(
        identical(hash, manifest$sha256),
        identical(manifest$source, "fully_synthetic")
    )

    bundle <- readRDS(model_path)

    stopifnot(
        identical(bundle$model_id, "Synthetic_RF"),
        identical(bundle$data_origin, "fully_synthetic"),
        identical(bundle$intended_use, "software_demonstration"),
        identical(bundle$algorithm, "RF"),
        identical(bundle$BEC, "None"),
        length(bundle$universe) == 4450L,
        length(bundle$genes) == 100L,
        !anyDuplicated(bundle$universe),
        !anyDuplicated(bundle$genes),
        all(bundle$genes %in% bundle$universe),
        all(startsWith(bundle$universe, "SYNTH_GENE_")),
        bundle$threshold == 0.50
    )

    list(

        health = function() {
            list(
                status = "ready",
                loaded_models = 1L,
                intended_use = "software_demonstration",
                data_origin = "fully_synthetic"
            )
        },

        models = function() {
            list(
                Synthetic_RF = manifest
            )
        },

        schema = function() {
            list(
                orientation = "genes_by_samples",
                required_gene_count = 4450L,
                required_gene_ids = bundle$universe,
                count_type = "non_negative_integer",
                normalisation = "log2(CPM+1)",
                normalisation_denominator =
                    "fixed_4450_gene_universe",
                maximum_samples = 32L,
                missing_genes_allowed = FALSE,
                data_origin = "fully_synthetic"
            )
        },

        predict = function(
            counts,
            model_id = "Synthetic_RF"
        ) {

            if (!identical(model_id, "Synthetic_RF")) {
                stop("Unknown synthetic model.")
            }

            if (!is.matrix(counts) ||
                ncol(counts) < 1L ||
                ncol(counts) > 32L) {
                stop("Invalid prediction dimensions.")
            }

            predict_trace(bundle, counts)
        }
    )
}
