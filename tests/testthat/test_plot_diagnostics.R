context("Diagnostic plotting utilities")

test_that("plotSlingshotDiagnostics produces diagnostic panels", {
    data("slingshotExample")
    rd <- slingshotExample$rd
    cl <- slingshotExample$cl
    sds <- SlingshotDataSet(slingshot(rd, cl, start.clus = "1"))
    tmp <- tempfile(fileext = ".pdf")
    grDevices::pdf(file = tmp)
    on.exit({
        grDevices::dev.off()
        unlink(tmp)
    }, add = TRUE)
    expect_silent(plot(sds, type = "residuals"))
    expect_silent(plot(sds, type = "weights", probabilities = TRUE))
    expect_silent(plot(sds, type = "confidence", bins = 10,
                       conf.levels = c(0.5, 0.9)))
    expect_silent(plotSlingshotDiagnostics(sds, type = "residuals",
                                           smoothing = FALSE))
})
