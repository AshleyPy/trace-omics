# Record exact installed Linux inference package versions.

stopifnot(
    requireNamespace("jsonlite", quietly = TRUE)
)

packages <- read.csv(
    "deployment/inference_packages_linux.csv",
    stringsAsFactors = FALSE
)

# Exclude base packages supplied by the R runtime.
packages <- packages[
    is.na(packages$Priority) |
    packages$Priority != "base", ,
    drop = FALSE
]

stopifnot(
    !anyDuplicated(packages$Package)
)

records <- setNames(
    lapply(seq_len(nrow(packages)), function(i) {

        list(
            Package = packages$Package[i],
            Version = packages$Version[i],
            Source = "Repository",
            Repository = "CRAN"
        )

    }),
    packages$Package
)

lock <- list(
    R = list(
        Version = "4.2.3",
        Repositories = list(
            list(
                Name = "CRAN",
                URL = "https://cloud.r-project.org"
            )
        )
    ),
    Packages = records
)

jsonlite::write_json(
    lock,
    "deployment/renv.inference.lock",
    pretty = TRUE,
    auto_unbox = TRUE
)

cat(
    "Recorded",
    length(records),
    "package versions.\n"
)

cat("INFERENCE LOCKFILE CREATED\n")
