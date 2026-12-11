# Rebuild deleted outputs from current code, without arguments.
#
# Delete any output files you want remade, then run:
#   docker compose run --rm sa_nfds_paper Rscript projects/sa_nfds_paper/scratch/make_missing_targets_only.R
#
# What gets rebuilt:
#   1. file targets whose file(s) no longer exist
#   2. targets that were never built or that errored
#   3. everything upstream of 1 and 2 (plot objects, filters, scorings, ...),
#      so cached plot objects are redrawn from current code
# The upstream walk stops at EXPENSIVE targets: they are never invalidated or
# run, and nothing upstream of them is touched.

library(targets)

EXPENSIVE <- c(
  "seq_fit",
  "fit_selection",
  "landscape_screen",
  "fit_profiles",
  "sensitivity",
  "sd_floor_results",
  "no_nfds_fit",
  "designed_vaccines_all",
  "xt_grouped_uncertainty"
)

manifest <- tar_manifest(fields = "name")$name
meta <- tar_meta(fields = c("name", "parent", "format", "path", "error"))
meta$target <- ifelse(is.na(meta$parent), meta$name, meta$parent)

# 1. file targets with a deleted file (branches mapped back to their pattern)
is_file <- meta$format %in% "file"
gone <- vapply(
  meta$path,
  function(p) any(!is.na(p) & !file.exists(p)),
  logical(1)
)
gone_files <- unique(meta$target[is_file & gone])

# 2. never built or errored
never_built <- setdiff(manifest, meta$target)
errored <- unique(meta$target[!is.na(meta$error)])

seeds <- intersect(unique(c(gone_files, never_built, errored)), manifest)

# 3. walk upstream, stopping at expensive targets
edges <- tar_network(targets_only = TRUE)$edges
to_build <- setdiff(seeds, EXPENSIVE)
frontier <- to_build
while (length(frontier)) {
  up <- unique(edges$from[edges$to %in% frontier])
  up <- setdiff(up, c(to_build, EXPENSIVE))
  to_build <- c(to_build, up)
  frontier <- up
}

skipped <- intersect(seeds, EXPENSIVE)
if (length(skipped)) {
  message(
    "Not building expensive targets (run these explicitly): ",
    paste(skipped, collapse = ", ")
  )
}

if (!length(to_build)) {
  message("Nothing to rebuild.")
} else {
  message("Rebuilding: ", paste(to_build, collapse = ", "))
  eval(bquote(tar_invalidate(names = tidyselect::any_of(.(to_build)))))
  eval(bquote(tar_make(
    names = tidyselect::any_of(.(to_build)),
    shortcut = TRUE
  )))
}
