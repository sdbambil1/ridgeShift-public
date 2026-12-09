verify_ames <-
function(folder = ".") {
            
            sha <- function(p) {
                digest::digest(
                    file = p,
                    algo = "sha256",
                    serialize = FALSE
                )
            }
            
            manifest <- read.csv(
                file.path(folder, "evidence_manifest.csv"),
                stringsAsFactors = FALSE
            )
            
            files <- file.path(folder, manifest$file)
            
            stopifnot(
                !anyDuplicated(manifest$file),
                all(file.exists(files)),
                all(file.info(files)$size == manifest$bytes),
                all(
                    unname(vapply(files, sha, character(1))) ==
                        manifest$sha256
                )
            )
            
            cat("PASS: Evidence integrity verified.\n")
            
            read <- function(name) {
                read.csv(
                    file.path(folder, name),
                    stringsAsFactors = FALSE
                )
            }
            
            data <- read("ames_analysis_data.csv")
            split <- read("ames_split_manifest.csv")
            held <- read("ames_held_out_predictions.csv")
            validation <- read("ames_candidate_validation.csv")
            
            fit <- readRDS(file.path(
                folder, "ames_ridgeShift_0.4.2_fit.rds"
            ))
            
            normalize <- function(x) {
                gsub(
                    "[^a-z0-9]", "",
                    tolower(as.character(x))
                )
            }
            
            stopifnot(
                nrow(data) == 2930L,
                nrow(split) == 710L,
                !anyDuplicated(data$dataset_row),
                !anyDuplicated(split$dataset_row),
                all(split$dataset_row %in% data$dataset_row)
            )
            
            role <- normalize(split$role)
            
            role[role %in% c(
                "heldout", "heldouttest", "assessment"
            )] <- "test"
            
            ids <- function(r) {
                as.integer(split$dataset_row[role == r])
            }
            
            source <- ids("source")
            adapt <- ids("adaptation")
            valid <- ids("validation")
            test <- ids("test")
            
            stopifnot(
                length(source) == 443L,
                length(adapt) == 40L,
                length(valid) == 40L,
                length(test) == 187L
            )
            
            target <- as.integer(data$dataset_row[
                normalize(data$neighborhood) == "collegecreek"
            ])
            
            # Exact original target partition and ordering.
            
            set.seed(
                2001,
                kind = "L'Ecuyer-CMRG",
                normal.kind = "Inversion",
                sample.kind = "Rejection"
            )
            
            permutation <- target[
                sample.int(length(target))
            ]
            
            stopifnot(
                identical(adapt, permutation[1:40]),
                identical(valid, permutation[41:80]),
                identical(test, permutation[81:267]),
                setequal(
                    source,
                    data$dataset_row[
                        normalize(data$neighborhood) == "northames"
                    ]
                )
            )
            
            cat("PASS: Original target split and order reproduced.\n")
            
            # Independently recover the original data variables
            # when the recorded reference package is available.
            
            if (requireNamespace("AmesHousing", quietly = TRUE) &&
                as.character(packageVersion("AmesHousing")) == "0.0.4") {
                
                ref <- as.data.frame(AmesHousing::make_ames())
                
                quality_levels <- c(
                    "Very_Poor", "Poor", "Fair",
                    "Below_Average", "Average",
                    "Above_Average", "Good", "Very_Good",
                    "Excellent", "Very_Excellent"
                )
                
                ref <- ref[data$dataset_row, , drop = FALSE]
                
                comparisons <- list(
                    living_area = ref$Gr_Liv_Area,
                    quality = match(
                        normalize(ref$Overall_Qual),
                        normalize(quality_levels)
                    ),
                    year_built = ref$Year_Built,
                    garage_capacity = ref$Garage_Cars,
                    basement_area = ref$Total_Bsmt_SF,
                    sale_price_1000_usd = ref$Sale_Price / 1000
                )
                
                for (v in names(comparisons)) {
                    
                    stopifnot(isTRUE(all.equal(
                        as.numeric(data[[v]]),
                        as.numeric(comparisons[[v]]),
                        tolerance = 0,
                        check.attributes = FALSE
                    )))
                }
                
                stopifnot(identical(
                    normalize(data$neighborhood),
                    normalize(ref$Neighborhood)
                ))
                
                cat("PASS: Raw dataset lineage verified.\n")
                
            } else {
                
                cat(
                    "NOTE: Install AmesHousing 0.0.4 to replay",
                    "the previously completed raw-data lineage check.\n"
                )
            }
            
            # Recover all five validation losses.
            
            candidates <- LETTERS[1:5]
            
            validation_loss <- colMeans(
                fit$validation_losses[, candidates, drop = FALSE]
            )
            
            validation <- validation[
                match(candidates, validation$candidate),
                ,
                drop = FALSE
            ]
            
            stopifnot(
                max(abs(
                    validation_loss -
                        validation$validation_MSE_1000_USD2
                )) < 1e-4
            )
            
            cat("PASS: All five saved validation losses reconciled.\n")
            
            # Source-only predictor standardization.
            
            predictors <- c(
                "living_area", "quality", "year_built",
                "garage_capacity", "basement_area"
            )
            
            rows <- function(i) {
                data[match(i, data$dataset_row), , drop = FALSE]
            }
            
            xs <- as.matrix(rows(source)[, predictors])
            
            center <- colMeans(xs)
            scaling <- apply(xs, 2, sd)
            
            stopifnot(all(is.finite(scaling) & scaling > 0))
            
            design <- function(i) {
                
                x <- as.matrix(rows(i)[, predictors])
                
                cbind(
                    intercept = 1,
                    scale(
                        x,
                        center = center,
                        scale = scaling
                    )
                )
            }
            
            coefficients <- as.matrix(
                fit$coefficients[, candidates, drop = FALSE]
            )
            
            # Identify coefficient rows without assuming
            # their ordering in the saved object.
            
            aliases <- list(
                c("intercept", "beta0", "constant"),
                c("livingarea", "grlivarea"),
                c("quality", "overallqual"),
                c("yearbuilt"),
                c("garagecapacity", "garage", "garagecars"),
                c("basementarea", "basement", "totalbsmtsf")
            )
            
            rn <- normalize(rownames(coefficients))
            
            positions <- vapply(
                aliases,
                function(a) {
                    
                    i <- which(rn %in% a)
                    
                    if (length(i) != 1L) {
                        stop(
                            "Unresolved coefficient name: ",
                            paste(a, collapse = ", ")
                        )
                    }
                    
                    as.integer(i)
                },
                integer(1)
            )
            
            stopifnot(!anyDuplicated(positions))
            
            coefficients <- coefficients[
                positions, ,
                drop = FALSE
            ]
            
            # Confirm validation predictions independently.
            
            vp <- design(valid) %*% coefficients
            
            stopifnot(
                max(abs(
                    vp - fit$validation_predictions[
                        , candidates, drop = FALSE
                    ]
                )) < 1e-5
            )
            
            vy <- rows(valid)$sale_price_1000_usd
            
            stopifnot(
                max(abs(
                    colMeans((vp - vy)^2) -
                        validation_loss
                )) < 1e-5
            )
            
            cat("PASS: Validation predictions reconstructed.\n")
            
            # Independent assessment of all five candidates.
            
            prediction <- 1000 * (
                design(test) %*% coefficients
            )
            
            observed <- 1000 *
                rows(test)$sale_price_1000_usd
            
            stopifnot(
                nrow(held) == 187L,
                !anyDuplicated(held$dataset_row),
                setequal(held$dataset_row, test)
            )
            
            held <- held[
                match(test, held$dataset_row),
                ,
                drop = FALSE
            ]
            
            stopifnot(
                max(abs(
                    observed - held$observed_sale_price_USD
                )) < 0.02,
                max(abs(
                    prediction[, "E"] - held$predicted_F_USD
                )) < 0.02,
                max(abs(
                    prediction[, "E"] - held$predicted_G_USD
                )) < 0.02
            )
            
            rmse <- sqrt(colMeans(
                (prediction - observed)^2
            ))
            
            mae <- colMeans(abs(
                prediction - observed
            ))
            
            expected_rmse <- c(
                30783.06, 28361.96, 30199.42,
                27577.97, 25612.34
            )
            
            expected_mae <- c(
                17888.19, 17621.14, 17492.55,
                16100.81, 18317.37
            )
            
            stopifnot(
                max(abs(rmse - expected_rmse)) < 0.011,
                max(abs(mae - expected_mae)) < 0.011
            )
            
            result <- data.frame(
                Candidate = candidates,
                Validation_MSE = validation_loss,
                RMSE_USD = rmse,
                MAE_USD = mae,
                row.names = NULL
            )
            
            print(result, digits = 10, row.names = FALSE)
            
            cat("PASS: All manuscript Ames assessment errors reproduced.\n")
            cat("PASS: No model fitting required.\n")
            
            invisible(result)
        }

args <- commandArgs(trailingOnly = TRUE)
verify_ames(if (length(args)) args[1] else ".")
