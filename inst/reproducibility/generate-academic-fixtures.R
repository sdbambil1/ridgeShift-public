# ridgeShift deterministic graphical test fixtures.
# Independently constructed statistical summaries.
# Distributed under the package MIT license.
# No external data or random numbers are used.

make_academic_cases <- function () 
{
    fit <- structure(list(decisions = list(F = list(selected = "B", validation_mse = c(A = 1.25, B = 0.875, C = 1.25, D = 1.125, E = 1.0625)), G = list(selected = "A"))), class = "ridge_shift")
    allocations <- c(0.35, 0.5, 0.65, 0.8)
    decisions <- data.frame(allocation = rep(allocations, each = 2L), rule = rep(c("F", "G"), 4L), selected = c("E", "E", "B", "B", "B", "B", "B", "B"), stringsAsFactors = FALSE)
    sensitivity <- structure(list(decisions = decisions), class = "ridge_sensitivity")
    comparison <- structure(list(summary = data.frame(scenario = rep("synthetic_shift", 2L), budget = rep(80L, 2L), rule = c("F", "G"), n_pairs = rep(12L, 2L), selected_risk_difference = c(-0.015625, -0.0078125), simultaneous_lower = c(-0.0625, -0.046875), simultaneous_upper = c(0.03125, 0.03125), stringsAsFactors = FALSE), allocations = c(0.5, 0.8), conf_level = 0.95, method = "normal"), class = "ridge_risk_comparison")
    risk <- sensitivity
    risk$decisions$selected <- c("B", "A", "B", "A", "B", "A", "B", "B")
    risk$decisions$oracle_risk <- 0.375
    risk$decisions$selection_regret <- c(0.125, 0.875, 0.0625, 0.375, 0, 0.125, 0, 0)
    risk$decisions$selected_risk <- risk$decisions$oracle_risk + risk$decisions$selection_regret
    boundary <- comparison
    boundary$summary <- data.frame(scenario = rep(c("synthetic_A", "synthetic_B"), each = 2L), budget = rep(c(80L, 200L), each = 2L), rule = rep(c("F", "G"), 2L), n_pairs = rep(12L, 4L), selected_risk_difference = c(-0.03125, 0.0625, 0.09375, 0), simultaneous_lower = c(-0.0625, 0.03125, -0.015625, 0), simultaneous_upper = c(-0.015625, 0.09375, 0.03125, 0), stringsAsFactors = FALSE)
    boundary$method <- "bootstrap_t"
    single <- risk
    single$decisions <- subset(risk$decisions, allocation == 0.5)
    single$decisions$selected <- "B"
    single$decisions$oracle_risk <- 0.375
    single$decisions$selected_risk <- 0.375
    single$decisions$selection_regret <- 0
    list(fixture = list(fit, sensitivity, comparison), risk = risk, boundary = boundary, single = single)
}

write_academic_fixture <- function (path) 
{
    saveRDS(make_academic_cases()$fixture, path, version = 2L)
    invisible(path)
}

if (sys.nframe() == 0L) {
    args <- commandArgs(trailingOnly = TRUE)
    stopifnot(length(args) == 1L)
    write_academic_fixture(args[1L])
}
