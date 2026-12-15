# Start the local TRACE-Omics inference API.

if (!requireNamespace("plumber", quietly = TRUE)) {
    stop("Install plumber before starting the API.")
}

root <- normalizePath(
    getwd(),
    winslash = "/",
    mustWork = TRUE
)

if (!file.exists(file.path(root, "R/model_service.R"))) {
    stop("Run this script from the TRACE-Omics repository root.")
}

Sys.setenv(TRACE_OMICS_ROOT = root)

api <- plumber::plumb(
    file.path(root, "api/plumber.R")
)

api$run(
    host = Sys.getenv("TRACE_API_HOST", unset = "127.0.0.1"),
    port = as.integer(Sys.getenv("TRACE_API_PORT", unset = "8002"))
)

