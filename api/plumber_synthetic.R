# TRACE-Omics public synthetic REST API.

root <- Sys.getenv("TRACE_OMICS_ROOT")

if (!nzchar(root)) {
    stop("TRACE_OMICS_ROOT is not configured.")
}

source(file.path(root, "R/synthetic_service.R"))

service <- trace_create_synthetic_service(root)

#* Service health
#* @get /health
#* @serializer unboxedJSON list(digits = 17)
function() {
    service$health()
}

#* Software and prototype version
#* @get /version
#* @serializer unboxedJSON list(digits = 17)
function() {
    list(
        framework = "TRACE-Omics",
        api_version = "0.1.0",
        synthetic_model_version = "0.1.0",
        intended_use = "software_demonstration",
        clinical_validation = FALSE
    )
}

#* Required molecular input schema
#* @get /schema
#* @serializer unboxedJSON list(digits = 17)
function() {
    service$schema()
}

#* Available frozen models
#* @get /models
#* @serializer unboxedJSON list(digits = 17)
function() {
    service$models()
}

#* Generate frozen research predictions
#* @post /predict
#* @serializer unboxedJSON list(digits = 17)
function(req, res) {

    tryCatch({

        if (is.null(req$postBody) ||
            nchar(req$postBody, type = "bytes") >
                5000000) {

            res$status <- 413L

            return(list(
                error = "Invalid or oversized request."
            ))
        }

        payload <- jsonlite::fromJSON(
            req$postBody,
            simplifyVector = TRUE
        )

        required <- c(
            "model_id",
            "gene_ids",
            "sample_ids",
            "counts"
        )

        if (!all(required %in% names(payload))) {
            stop("Missing required request fields.")
        }

        if (!is.character(payload$model_id) ||
            length(payload$model_id) != 1L ||
            is.na(payload$model_id)) {
            stop("Invalid model identifier.")
        }

        counts <- as.matrix(payload$counts)

        if (!is.character(payload$gene_ids) ||
            !is.character(payload$sample_ids)) {
            stop("Identifiers must be strings.")
        }

        if (nrow(counts) != 4450L ||
            ncol(counts) < 1L ||
            ncol(counts) > 32L ||
            length(payload$gene_ids) != nrow(counts) ||
            length(payload$sample_ids) != ncol(counts)) {
            stop("Invalid input dimensions.")
        }

        rownames(counts) <- payload$gene_ids
        colnames(counts) <- payload$sample_ids

        prediction <- service$predict(
            counts,
            payload$model_id
        )

        list(
            model_id = payload$model_id,
            model_version = "0.1.0",
            intended_use = "software_demonstration",
            predictions = prediction,
            disclaimer =
                "Fully synthetic demonstration. Not for clinical use."
        )

    }, error = function(e) {

        res$status <- 400L

        list(
            error = "Prediction request failed validation."
        )
    })
}



