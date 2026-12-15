# TRACE-Omics synthetic evaluation visualisations.

trace_plot_evaluation <- function(output_dir) {

    metrics <- read.csv(
        file.path(output_dir, "metrics.csv")
    )

    calibration <- read.csv(
        file.path(output_dir, "calibration.csv")
    )

    cols <- c(
        "#377EB8",
        "#4DAF4A",
        "#984EA3",
        "#FF7F00",
        "#E41A1C"
    )

    labels <- gsub(
        "LOSO_study_",
        "LOSO Study ",
        metrics$evaluation
    )

    labels[labels ==
        "represented_study_holdout"] <- "Holdout"

    # Figure 1: AUROC.
    png(
        file.path(output_dir, "AUROC.png"),
        width = 2400,
        height = 1600,
        res = 300
    )

    par(mar = c(5, 9, 3, 2))

    ord <- order(metrics$AUROC)

    b <- barplot(
        metrics$AUROC[ord],
        names.arg = labels[ord],
        horiz = TRUE,
        las = 1,
        xlim = c(0, 1.10),
        col = cols[ord],
        border = NA,
        xlab = "AUROC",
        main = "Predictive discrimination"
    )

    abline(v = 0.5, lty = 2, col = "grey40")

    text(
        metrics$AUROC[ord],
        b,
        labels = sprintf(
            "%.3f", metrics$AUROC[ord]
        ),
        pos = 4,
        cex = 0.85
    )

    dev.off()

    # Figure 2: Calibration.
    png(
        file.path(output_dir, "Calibration.png"),
        width = 2000,
        height = 2000,
        res = 300
    )

    par(mar = c(5, 5, 3, 2))

    plot(
        NA,
        xlim = c(0, 1),
        ylim = c(0, 1),
        xlab = "Mean predicted probability",
        ylab = "Observed case proportion",
        main = "Synthetic probability calibration",
        asp = 1
    )

    abline(0, 1, lty = 2, col = "grey50")

    for (i in seq_len(nrow(metrics))) {

        z <- calibration[
            calibration$evaluation ==
                metrics$evaluation[i], ]

        z <- z[order(z$predicted), ]

        lines(
            z$predicted,
            z$observed,
            type = "b",
            pch = 19,
            col = cols[i],
            lwd = 2
        )

        segments(
            z$predicted,
            z$lower,
            z$predicted,
            z$upper,
            col = cols[i]
        )
    }

    legend(
        "topleft",
        legend = labels,
        col = cols,
        lty = 1,
        pch = 19,
        bty = "n",
        cex = 0.8
    )

    dev.off()

    invisible(TRUE)
}
