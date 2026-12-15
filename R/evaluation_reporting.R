# TRACE-Omics automated synthetic evaluation reporting.

trace_write_evaluation <- function(
    results,
    predictions,
    scenario,
    output_dir,
    seed,
    settings = list()
) {

    dir.create(
        output_dir,
        recursive = TRUE,
        showWarnings = FALSE
    )

    loso <- results[
        grepl("^LOSO_", results$evaluation), ]

    holdout <- results[
        results$evaluation ==
            "represented_study_holdout", ]

    stopifnot(
        nrow(holdout) == 1L,
        nrow(loso) > 1L
    )

    summary <- data.frame(
        scenario = scenario,
        holdout_AUROC = holdout$AUROC,
        mean_LOSO_AUROC = mean(loso$AUROC),
        worst_LOSO_AUROC = min(loso$AUROC),
        LOSO_AUROC_SD = sd(loso$AUROC),
        AUROC_gap = holdout$AUROC -
            mean(loso$AUROC),
        holdout_Brier = holdout$Brier,
        mean_LOSO_Brier = mean(loso$Brier),
        holdout_BACC = holdout$bACC,
        mean_LOSO_BACC = mean(loso$bACC)
    )

    write.csv(
        results,
        file.path(output_dir, "metrics.csv"),
        row.names = FALSE
    )

    write.csv(
        summary,
        file.path(output_dir, "summary.csv"),
        row.names = FALSE
    )

    write.csv(
        predictions,
        file.path(output_dir, "synthetic_predictions.csv"),
        row.names = FALSE
    )

    # Calibration diagnostics.
    calibration <- do.call(
        rbind,
        lapply(
            split(predictions, predictions$evaluation),
            function(z) {

                cal <- trace_calibration(
                    z$outcome,
                    z$probability,
                    bins = 5L
                )

                cal$evaluation <- z$evaluation[1]

                cal
            }
        )
    )

    write.csv(
        calibration,
        file.path(output_dir, "calibration.csv"),
        row.names = FALSE
    )

    # Illustrative monitoring rules, not clinical limits.
    alerts <- data.frame(
        rule = c(
            "AUROC_gap",
            "Worst_study_AUROC",
            "Mean_LOSO_Brier"
        ),
        value = c(
            summary$AUROC_gap,
            summary$worst_LOSO_AUROC,
            summary$mean_LOSO_Brier
        ),
        threshold = c(0.10, 0.60, 0.25),
        operator = c(">", "<", ">"),
        triggered = c(
            summary$AUROC_gap > 0.10,
            summary$worst_LOSO_AUROC < 0.60,
            summary$mean_LOSO_Brier > 0.25
        )
    )

    write.csv(
        alerts,
        file.path(output_dir, "monitoring_alerts.csv"),
        row.names = FALSE
    )

    # Execution metadata.
    manifest <- list(
        framework = "TRACE-Omics",
        scenario = scenario,
        seed = seed,
        simulation_settings = settings,
        data_origin = "fully_synthetic",
        intended_use = "software_demonstration",
        timestamp_utc = format(
            Sys.time(),
            tz = "UTC",
            usetz = TRUE
        ),
        R_version = R.version.string,
        ranger_version = as.character(
            packageVersion("ranger")
        ),
        clinical_validation = FALSE
    )

    jsonlite::write_json(
        manifest,
        file.path(output_dir, "run_manifest.json"),
        pretty = TRUE,
        auto_unbox = TRUE
    )

    writeLines(
        capture.output(sessionInfo()),
        file.path(output_dir, "sessionInfo.txt")
    )

    invisible(list(
        summary = summary,
        alerts = alerts,
        calibration = calibration
    ))
}
