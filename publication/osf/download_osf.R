# Download all files from the OSF registration (https://osf.io/vjqhp) into publication/osf/files/,
# keeping the OSF folder structure. Files that are already downloaded (same size) are skipped.
#
# Uses the OSF API v2 directly (httr + jsonlite), so the osfr package is not needed.
# The registration is public; for a private project set the environment variable OSF_PAT
# to a personal access token (https://osf.io/settings/tokens).

library(httr)
library(jsonlite)

node = "vjqhp"                                    # OSF id of the registration
api_root = paste0("https://api.osf.io/v2/registrations/", node, "/files/osfstorage/")
out_dir = here::here("publication", "osf", "files")

auth = if (nzchar(Sys.getenv("OSF_PAT"))) add_headers(Authorization = paste("Bearer", Sys.getenv("OSF_PAT"))) else NULL

get_json = function(url) {
  r = GET(url, auth)
  stop_for_status(r)
  fromJSON(content(r, as = "text", encoding = "UTF-8"))
}

# list every file below a folder (recursively, following the API's pagination)
list_files = function(url) {
  files = list()
  while (!is.null(url)) {
    j = get_json(url)
    d = j$data
    for (i in seq_len(NROW(d))) {
      if (d$attributes$kind[i] == "folder") {
        files = c(files, list_files(d$relationships$files$links$related$href[i]))
      } else {
        files = c(files, list(data.frame(path = d$attributes$materialized_path[i],
                                         size = d$attributes$size[i],
                                         download = d$links$download[i])))
      }
    }
    url = j$links$`next`
  }
  files
}

files = do.call(rbind, list_files(api_root))
cat(nrow(files), "files on OSF,", round(sum(files$size) / 1e6, 1), "MB in total\n")

for (i in seq_len(nrow(files))) {
  dest = file.path(out_dir, sub("^/", "", files$path[i]))
  if (file.exists(dest) && file.size(dest) == files$size[i]) {
    cat("skip (already here):", files$path[i], "\n")
    next
  }
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  cat("download:", files$path[i], "\n")
  r = GET(files$download[i], auth, write_disk(dest, overwrite = TRUE))
  stop_for_status(r)
}

# Registration updates are not files: OSF stores them as revisions of the registration form
# ("schema responses"). Write each revision's justification and summary text to one markdown file.
sr = get_json(paste0("https://api.osf.io/v2/registrations/", node, "/schema_responses/"))$data
sr = sr[order(sr$attributes$date_created), ]

txt = c("# Registration updates (OSF schema responses)", "",
        paste0("Source: https://osf.io/", node, " (downloaded ", Sys.Date(), ")"), "")
for (i in seq_len(nrow(sr))) {
  a = sr$attributes[i, ]
  just = a$revision_justification
  txt = c(txt,
          paste0("## ", if (i == 1) "Original registration" else paste("Update", i - 1),
                 " (created ", substr(a$date_created, 1, 10), ", ", a$reviews_state, ")"), "",
          "### Justification", "", if (is.null(just) || !nzchar(just)) "(none)" else just, "",
          "### Summary field", "", a$revision_responses$summary, "")
}
txt = gsub("&gt;", ">", gsub("&lt;", "<", gsub("&amp;", "&", txt)))
writeLines(txt, file.path(out_dir, "registration_updates.md"), useBytes = TRUE)
cat("wrote registration_updates.md with", nrow(sr), "versions\n")
