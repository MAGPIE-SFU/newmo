meta <- targets::tar_meta(fields = c(name, type, format, path, parent))

# file targets (and file branches) whose recorded output no longer exists
files <- meta[meta$format == "file" & meta$type %in% c("stem", "branch"), ]
gone <- !vapply(files$path, function(p) all(file.exists(p)), logical(1))
gone_out <- unique(ifelse(
  files$type[gone] == "branch",
  files$parent[gone],
  files$name[gone]
))

# plus targets that were never built at all
never <- setdiff(targets::tar_manifest()$name, meta$name)

to_build <- union(gone_out, never)
print(to_build)

eval(bquote(targets::tar_make(
  names = tidyselect::all_of(.(to_build)),
  shortcut = TRUE
)))
