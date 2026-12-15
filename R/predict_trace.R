# Research-only frozen prediction interface.
predict_trace <-
function (bundle_path, counts) 
{
    if (!requireNamespace("ranger", quietly = TRUE)) 
        stop("Install ranger first.")
    b <- if (is.list(bundle_path)) 
        bundle_path
    else readRDS(bundle_path)
    stopifnot(identical(b$algorithm, "RF"), identical(b$BEC, "None"), length(b$universe) == 4450L, length(b$genes) == 
        100L, !anyDuplicated(b$universe), !anyDuplicated(b$genes), all(b$genes %in% b$universe))
    x <- as.matrix(counts)
    if (!is.numeric(x) || is.null(rownames(x)) || anyNA(rownames(x)) || anyDuplicated(rownames(x)) || 
        !setequal(rownames(x), b$universe)) 
        stop("Input must contain exactly the 4,450 archived gene IDs, once each; rows=genes, columns=samples.")
    if (!ncol(x) || any(!is.finite(x)) || any(x < 0) || any(x != round(x)) || any(!is.finite(colSums(x))) || 
        any(colSums(x) <= 0)) 
        stop("Supply finite non-negative integer raw counts and positive library totals.")
    ids <- colnames(x)
    if (is.null(ids)) 
        ids <- paste0("sample_", seq_len(ncol(x)))
    if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) 
        stop("Sample column names must be unique and nonempty.")
    x <- x[b$universe, , drop = FALSE]
    z <- t(log2(sweep(x, 2, colSums(x), "/") * 1e+06 + 1))[, b$genes, drop = FALSE]
    pred <- predict(b$model, data = as.data.frame(z), num.threads = 1)$predictions
    if (!is.matrix(pred) || !("1" %in% colnames(pred))) 
        stop("Case probability column missing.")
    p <- as.numeric(pred[, "1"])
    stopifnot(length(p) == ncol(x), all(is.finite(p)), all(p >= 0 & p <= 1))
    data.frame(sample_id = ids, case_score = p, research_class = ifelse(p >= b$threshold, "case", "control"), 
        stringsAsFactors = FALSE)
}
