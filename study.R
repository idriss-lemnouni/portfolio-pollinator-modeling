library(mgcv)
library(ggplot2)

source_url <- "https://data-package.ceh.ac.uk/data/699f2172-88c1-44b7-a8f5-a22296a9e2cb.zip"
source_sha <- "0058ba98a43b8e1b46475992453e31fb4c91f3dba817a3faae73967022c6ef2d"

verify_source <- function(path) {
  if (!file.exists(path) || file.size(path) > 3000000) stop("Survey ZIP missing or too large.")
  content <- readBin(path, "raw", n = file.size(path))
  stopifnot(digest::digest(content, algo = "sha256", serialize = FALSE) == source_sha)
}

osgb <- function(grids) {
  stopifnot(all(grepl("^[A-HJ-Z]{2}[0-9]{4}$", grids)))
  alphabet <- setdiff(LETTERS, "I")
  a <- match(substr(grids, 1, 1), alphabet) - 1
  b <- match(substr(grids, 2, 2), alphabet) - 1
  x <- ((a - 2) %% 5 * 5 + b %% 5) * 100 + as.integer(substr(grids, 3, 4)) + .5
  y <- (19 - a %/% 5 * 5 - b %/% 5) * 100 + as.integer(substr(grids, 5, 6)) + .5
  stopifnot(all(x > 0 & x < 700 & y > 0 & y < 1400))
  data.frame(x = x, y = y, block = paste(x %/% 100, y %/% 100, sep = ":"))
}

survey <- function() {
  bundle <- "data/raw/fit-count.zip"
  if (!file.exists(bundle)) {
    dir.create(dirname(bundle), recursive = TRUE, showWarnings = FALSE)
    part <- paste0(bundle, ".part")
    download.file(source_url, part, mode = "wb", quiet = TRUE)
    verify_source(part)
    stopifnot(file.rename(part, bundle))
  }
  verify_source(bundle)
  stream <- unz(bundle, "data/ukpoms_1kmfitcountdata_2017-2022.csv", open = "rt")
  on.exit(close(stream))
  raw <- read.csv(stream, stringsAsFactors = FALSE)
  raw$date <- as.Date(raw$date, "%d/%m/%Y")
  keep <- with(raw, sample_projection == "OSGB" & !is.na(date) & !is.na(bumblebees) &
    flower_structure %in% c("open", "closed") & wind_speed != "Not recorded" &
    sunshine != "Not recorded")
  x <- raw[keep, ]
  stopifnot(!anyDuplicated(x$sample_id), all(x$bumblebees >= 0))
  data.frame(
    osgb(x$x1km_square), observed = as.integer(x$bumblebees > 0),
    day = as.integer(format(x$date, "%j")), year = x$year,
    open = as.integer(x$flower_structure == "open"),
    sunshine = as.integer(x$sunshine == "Entirely in sunshine"),
    wind = match(x$wind_speed, c("Leaves still/moving occasionally",
      "Leaves moving gently all the time", "Leaves moving strongly")) - 1,
    agricultural = as.integer(x$habitat_type == "agricultural")
  )
}

assign_folds <- function(blocks) {
  set.seed(619)
  unique_blocks <- sort(unique(blocks))
  lookup <- setNames(sample(rep(1:5, length.out = length(unique_blocks))), unique_blocks)
  unname(lookup[blocks])
}

within_buffer <- function(train, test, distance_km = 20) {
  distinct <- unique(test[c("x", "y")])
  distance <- outer(train$x, distinct$x, "-")^2 + outer(train$y, distinct$y, "-")^2
  rowSums(distance < distance_km^2) > 0
}

auc <- function(y, p) {
  positives <- sum(y == 1)
  negatives <- sum(y == 0)
  (sum(rank(p)[y == 1]) - positives * (positives + 1) / 2) / (positives * negatives)
}

fit_models <- function(train) {
  linear <- observed ~ day + I((day - 180)^2) + open + sunshine + wind + agricultural
  smooth <- observed ~ s(day, k = 7) + open + sunshine + wind + agricultural
  list(
    Prevalence = glm(observed ~ 1, data = train, family = binomial()),
    GLM = glm(linear, data = train, family = binomial()),
    GAM = gam(smooth, data = train, family = binomial(), method = "REML"),
    "Spatial GAM" = gam(update(smooth, . ~ . + s(x, y, k = 14)), data = train,
      family = binomial(), method = "REML")
  )
}

probability_metrics <- function(y, p) {
  p <- pmin(pmax(p, 1e-6), 1 - 1e-6)
  c(brier = mean((y - p)^2), logloss = -mean(y * log(p) + (1 - y) * log1p(-p)), auc = auc(y, p))
}

fit_and_score <- function(d) {
  d$fold <- assign_folds(d$block)
  scores <- list()
  for (fold in 1:5) {
    test <- d[d$fold == fold, ]
    train <- d[d$fold != fold, ]
    train <- train[!within_buffer(train, test), ]
    stopifnot(length(unique(train$observed)) == 2L, nrow(test) >= 20)
    models <- fit_models(train)
    for (label in names(models)) {
      prediction <- predict(models[[label]], test, type = "response")
      scores[[length(scores) + 1]] <- data.frame(test, label = label, prediction = unname(prediction))
    }
  }
  predictions <- do.call(rbind, scores)
  report <- do.call(rbind, lapply(split(predictions, predictions$label), function(rows) {
    metrics <- probability_metrics(rows$observed, rows$prediction)
    folds <- split(rows, rows$fold)
    metrics[["auc"]] <- weighted.mean(vapply(folds, function(part) auc(part$observed, part$prediction),
      numeric(1)), vapply(folds, nrow, integer(1)))
    as.data.frame(as.list(metrics))
  }))
  report$model <- rownames(report)
  rownames(report) <- NULL
  list(predictions = predictions, score = report, all_models = fit_models(d))
}

figure <- function(name, panel) {
  panel <- panel + theme_minimal(base_size = 13) +
    theme(plot.title = element_text(face = "bold"), plot.caption = element_text(hjust = 0)) +
    labs(caption = "UK PoMS 1 km FIT Counts 2017-2022 | Ten-minute flower visits")
  ggsave(file.path("reports", "figures", paste0(name, ".png")), panel,
    width = 8, height = 5.7, dpi = 165, bg = "#f9fbf9")
}

study <- function() {
  d <- survey()
  result <- fit_and_score(d)
  pooled <- result$predictions[result$predictions$label == "GAM", ]
  pooled$block_x <- pooled$x %/% 100 * 100 + 50
  pooled$block_y <- pooled$y %/% 100 * 100 + 50
  pooled$n <- 1
  spatial <- aggregate(cbind(observed, prediction, n) ~ block_x + block_y, pooled,
    function(v) sum(v))
  spatial$observed <- spatial$observed / spatial$n
  spatial$prediction <- spatial$prediction / spatial$n
  # Rounded block centers communicate spatial support at the scale of validation.
  locations <- sf::st_as_sf(transform(spatial, block_x = block_x * 1000, block_y = block_y * 1000),
    coords = c("block_x", "block_y"), crs = 27700)
  dir.create("reports/figures", recursive = TRUE, showWarnings = FALSE)
  axes <- labs(x = "British National Grid easting (m)", y = "British National Grid northing (m)")
  figure("observed-detection", ggplot(locations) + geom_sf(aes(color = observed, size = n)) +
    coord_sf(datum = sf::st_crs(27700)) + scale_color_viridis_c(limits = c(0, 1)) + axes +
    labs(title = "Recorded bumblebee visits by survey block", color = "Detection share", size = "Counts"))
  figure("spatial-holdout-detection", ggplot(locations) + geom_sf(aes(color = prediction, size = n)) +
    coord_sf(datum = sf::st_crs(27700)) + scale_color_viridis_c(limits = c(0, 1)) + axes +
    labs(title = "Predicted detection at held-out survey blocks", color = "Probability", size = "Counts"))

  season <- data.frame(day = seq(min(d$day), max(d$day)), open = 1, sunshine = 1, wind = 1, agricultural = 0)
  effect <- predict(result$all_models$GAM, season, type = "link", se.fit = TRUE)
  season$probability <- plogis(effect$fit)
  season$low <- plogis(effect$fit - 1.96 * effect$se.fit)
  season$high <- plogis(effect$fit + 1.96 * effect$se.fit)
  figure("conditional-season", ggplot(season, aes(day, probability)) +
    geom_ribbon(aes(ymin = low, ymax = high), fill = "#87c9ad", alpha = .6) +
    geom_line(color = "#1b725e", linewidth = 1) +
    labs(title = "Seasonal association under a fixed survey context", x = "Day of year", y = "Detection probability"))

  pooled$bin <- cut(pooled$prediction, breaks = seq(0, 1, .1), include.lowest = TRUE)
  reliability <- aggregate(cbind(observed, prediction) ~ bin, pooled, mean)
  figure("spatial-calibration", ggplot(reliability, aes(prediction, observed)) +
    geom_abline(color = "grey45", linetype = 2) + geom_point(color = "#1b725e", size = 3) +
    coord_equal(xlim = c(0, .8), ylim = c(0, .8)) +
    labs(title = "Held-out calibration over spatial blocks", x = "Mean predicted probability", y = "Observed detection share"))

  pooled$residual <- pooled$observed - pooled$prediction
  figure("residual-season", ggplot(pooled, aes(factor(day %/% 30 + 1), residual)) +
    geom_boxplot(outlier.alpha = .3, fill = "#b7dfcc") + geom_hline(yintercept = 0, color = "#444444") +
    labs(title = "Held-out residuals by 30-day season window", x = "30-day window from January", y = "Detection minus probability"))
  figure("spatial-model-benchmark", ggplot(result$score, aes(reorder(model, brier), brier)) +
    geom_col(fill = "#1b725e") + coord_flip() +
    labs(title = "Predictive error with a 20 km spatial buffer", x = NULL, y = "Out-of-fold Brier score"))

  report <- list(
    sha256 = source_sha, surveys = nrow(d), survey_squares = nrow(unique(d[c("x", "y")])),
    blocks = length(unique(d$block)), observed_detections = sum(d$observed), spatial_buffer_km = 20,
    scores = result$score
  )
  jsonlite::write_json(report, "reports/metrics.json", auto_unbox = TRUE, pretty = TRUE, digits = 12)
  write.csv(season, "reports/season-response.csv", row.names = FALSE)
  write.csv(spatial, "reports/block-detection.csv", row.names = FALSE)
  print(report)
}

if (sys.nframe() == 0L) study()
