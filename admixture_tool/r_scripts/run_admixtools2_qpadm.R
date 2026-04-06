request_path <- file.path(getwd(), "qpadm_request.json")
local_app_data <- normalizePath(Sys.getenv("LOCALAPPDATA"), winslash = "/", mustWork = FALSE)
user_library <- file.path(
  local_app_data,
  "R",
  "win-library",
  paste0(
    R.version$major,
    ".",
    strsplit(R.version$minor, ".", fixed = TRUE)[[1]][[1]]
  )
)

if (nzchar(local_app_data) && dir.exists(user_library)) {
  .libPaths(unique(c(user_library, .libPaths())))
}

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  stop("R package 'jsonlite' is not installed. Install it with: install.packages('jsonlite')")
}
if (!requireNamespace("admixtools", quietly = TRUE)) {
  stop(
    "R package 'admixtools' is not installed. ",
    "Install Admixtools2 first, then rerun this analysis."
  )
}

if (!file.exists(request_path)) {
  stop(paste0("Missing request file: ", request_path))
}

request <- jsonlite::fromJSON(request_path)

if (is.null(request$geno_prefix) || !nzchar(request$geno_prefix)) {
  stop("qpadm_request.json does not contain 'geno_prefix'.")
}

print("progress: computing qpAdm model with Admixtools2")

fit <- admixtools::qpadm(
  request$geno_prefix,
  left = as.character(request$sources),
  right = as.character(request$outgroups),
  target = as.character(request$target),
  allsnps = isTRUE(request$allsnps)
)

weights_df <- as.data.frame(fit$weights)
rankdrop_df <- as.data.frame(fit$rankdrop)
weight_names <- tolower(names(weights_df))
rankdrop_names <- tolower(names(rankdrop_df))

left_col <- names(weights_df)[match("left", weight_names)]
weight_col <- names(weights_df)[match("weight", weight_names)]
stderr_col <- names(weights_df)[match("se", weight_names)]
rank_col <- names(rankdrop_df)[match("f4rank", rankdrop_names)]
p_col <- names(rankdrop_df)[match("p", rankdrop_names)]

if (is.na(left_col) || is.na(weight_col) || is.na(stderr_col)) {
  stop(
    "Unexpected Admixtools2 qpadm weights schema: ",
    paste(names(weights_df), collapse = ",")
  )
}
if (is.na(rank_col) || is.na(p_col)) {
  stop(
    "Unexpected Admixtools2 qpadm rankdrop schema: ",
    paste(names(rankdrop_df), collapse = ",")
  )
}

expected_rank <- max(length(request$sources) - 1L, 0L)
selected_row <- which(rankdrop_df[[rank_col]] == expected_rank)
if (length(selected_row) == 0L) {
  selected_row <- 1L
} else {
  selected_row <- selected_row[[1L]]
}

snp_path <- paste0(request$geno_prefix, ".snp")
snp_count <- length(readLines(snp_path, warn = FALSE))

weights <- stats::setNames(
  as.numeric(weights_df[[weight_col]]),
  as.character(weights_df[[left_col]])
)
stderr <- stats::setNames(
  as.numeric(weights_df[[stderr_col]]),
  as.character(weights_df[[left_col]])
)

result <- list(
  target = as.character(request$target),
  sources = as.character(request$sources),
  outgroups = as.character(request$outgroups),
  p_value = as.numeric(rankdrop_df[[p_col]][[selected_row]]),
  rank = as.integer(rankdrop_df[[rank_col]][[selected_row]]),
  snp_count = as.integer(snp_count),
  weights = as.list(weights),
  stderr = as.list(stderr)
)

cat(jsonlite::toJSON(result, auto_unbox = TRUE, digits = 10), "\n")
