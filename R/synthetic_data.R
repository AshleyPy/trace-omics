# Reproducible synthetic transcriptomic learning problems.

trace_generate_synthetic <- function(
    seed = 7832L,
    scenario = c("easy", "moderate", "shift")
) {

    scenario <- match.arg(scenario)

    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(seed)

    p <- 500L
    studies <- 4L
    per_study <- 60L
    n <- studies * per_study

    settings <- switch(
        scenario,
        easy = list(
            signal = 1.00,
            study_sd = 0.35,
            dispersion = 15,
            target_signal = 1.00
        ),
        moderate = list(
            signal = 0.35,
            study_sd = 0.55,
            dispersion = 8,
            target_signal = 1.00
        ),
        shift = list(
            signal = 0.35,
            study_sd = 0.70,
            dispersion = 8,
            target_signal = -0.25
        )
    )

    study <- rep(
        paste0("study_", seq_len(studies)),
        each = per_study
    )

    outcome <- rep(
        rep(c("control", "case"), each = 30L),
        studies
    )

    ids <- sprintf("synthetic_%04d", seq_len(n))
    genes <- sprintf("GENE_%04d", seq_len(p))

    baseline <- rnorm(p, log(50), 0.7)

    biological_effect <- numeric(p)

    biological_effect[1:25] <-
        0.65 * settings$signal

    biological_effect[26:50] <-
        -0.55 * settings$signal

    study_effect <- matrix(
        rnorm(
            p * studies,
            0,
            settings$study_sd
        ),
        nrow = p
    )

    library_effect <- rnorm(n, 0, 0.20)

    eta <- matrix(
        baseline,
        nrow = p,
        ncol = n
    )

    for (i in seq_len(n)) {

        s <- match(study[i], unique(study))

        effect_multiplier <- if (
            study[i] == "study_4"
        ) settings$target_signal else 1

        eta[, i] <- eta[, i] +
            study_effect[, s] +
            biological_effect *
                effect_multiplier *
                as.integer(outcome[i] == "case") +
            library_effect[i]
    }

    eta[51:75, study == "study_4" &
        outcome == "case"] <-
        eta[51:75, study == "study_4" &
            outcome == "case"] + 0.9

    counts <- matrix(
        rnbinom(
            p * n,
            mu = as.vector(exp(eta)),
            size = settings$dispersion
        ),
        nrow = p,
        dimnames = list(genes, ids)
    )

    metadata <- data.frame(
        sample_id = ids,
        participant_id = ids,
        study = study,
        outcome = factor(
            outcome,
            levels = c("control", "case")
        ),
        stringsAsFactors = FALSE
    )

    list(
        counts = counts,
        metadata = metadata,
        seed = seed,
        scenario = scenario,
        settings = settings,
        data_origin = "fully_synthetic"
    )
}
