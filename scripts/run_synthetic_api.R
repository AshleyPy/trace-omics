# Start public TRACE-Omics synthetic inference.

root <- normalizePath(
    getwd(),
    winslash = "/",
    mustWork = TRUE
)

Sys.setenv(TRACE_OMICS_ROOT = root)

api <- plumber::plumb(
    file.path(root, "api/plumber_synthetic.R")
)

api$run(
    host = Sys.getenv(
        "TRACE_API_HOST",
        unset = "127.0.0.1"
    ),
    port = as.integer(
        Sys.getenv("TRACE_API_PORT", unset = "8003")
    )
)
