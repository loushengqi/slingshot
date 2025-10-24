context("Diagnostics helpers")

test_that("curveResiduals returns tidy diagnostics", {
    data("slingshotExample")
    rd <- slingshotExample$rd
    cl <- slingshotExample$cl
    set.seed(42)
    pto <- slingshot(rd, cl)

    diag_full <- curveResiduals(pto)
    expect_s3_class(diag_full, "data.frame")
    expect_equal(colnames(diag_full),
        c("cell_id", "lineage", "distance", "pseudotime", "weight"))
    expect_true(all(diag_full$distance >= 0, na.rm = TRUE))

    lineage_id <- names(slingCurves(pto))[1]
    diag_trim <- curveResiduals(pto, lineage = lineage_id, na.rm = TRUE,
        normalize = TRUE)
    expect_true(!any(is.na(diag_trim$distance)))
    expect_equal(unique(diag_trim$lineage), lineage_id)
    expect_true(all(diag_trim$cell_id %in% rownames(rd)))

    expect_warning(
        diag_warn <- curveResiduals(pto,
            lineage = c(lineage_id, "missing_lineage")),
        "Ignoring unavailable lineages")
    expect_equal(unique(diag_warn$lineage), lineage_id)
  })

test_that("plotCurveResiduals invisibly returns data", {
    data("slingshotExample")
    rd <- slingshotExample$rd
    cl <- slingshotExample$cl
    set.seed(42)
    pto <- slingshot(rd, cl)

    lineage_id <- names(slingCurves(pto))[1]
    diag_plot <- plotCurveResiduals(pto, lineage = lineage_id, na.rm = TRUE)
    expect_s3_class(diag_plot, "data.frame")
    expect_true(all(diag_plot$lineage == lineage_id))
})

test_that("lineage ordering is preserved", {
    data("slingshotExample")
    rd <- slingshotExample$rd
    cl <- slingshotExample$cl
    set.seed(42)
    pto <- slingshot(rd, cl)

    curves <- slingCurves(pto)
    skip_if(length(curves) < 2, "example data only contains a single lineage")

    requested <- rev(rep(names(curves)[seq_len(2)], each = 2))
    diag_ordered <- curveResiduals(pto, lineage = requested)
    expect_identical(levels(diag_ordered$lineage), unique(requested))

    diag_plot <- plotCurveResiduals(pto, lineage = requested)
    expect_identical(levels(diag_plot$lineage), unique(requested))
})
