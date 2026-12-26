# Edits the version in DESCRIPTION, NEWS.md and the "What has changed" vignette.
#
# Usage, from the root of the repo:
#   Rscript .github/scripts/release.R bump patch|minor|major
#     Sets the release version and names the development sections after it.
#   Rscript .github/scripts/release.R check
#     Checks that the current commit can be on main, i.e. that it has a release
#     version, and a new one if package files changed since the last release.
#   Rscript .github/scripts/release.R notes
#     Prints the NEWS.md entries of the version in DESCRIPTION.
#   Rscript .github/scripts/release.R start-dev REF
#     Sets the next development version on develop, while REF (a released state
#     of main) is being merged. Resolves conflicts between the version sections.
#
# Only needs base R and git, so that it can also be used locally.

vignette_file <- "vignettes/what-has-changed.Rmd"
news_dev <- "# EpiSewer (development version)"
vignette_dev <- "## Development version"
# every change in these files needs a new version
package_files <- c("DESCRIPTION", "NAMESPACE", "R", "data", "inst")

# Helpers ----

run_git <- function(...) {
  out <- suppressWarnings(system2("git", shQuote(c(...)), stdout = TRUE))
  if (!is.null(attr(out, "status"))) {
    stop("Command failed: git ", paste(c(...), collapse = " "), call. = FALSE)
  }
  out
}

read_text <- function(file) readLines(file, encoding = "UTF-8")

write_text <- function(lines, file) writeLines(lines, file, useBytes = TRUE)

# empty if the file does not exist at this ref
read_at <- function(ref, file) {
  if (length(run_git("ls-tree", "--name-only", ref, "--", file)) == 0) {
    return(character(0))
  }
  out <- run_git("show", paste0(ref, ":", file))
  Encoding(out) <- "UTF-8"
  out
}

get_version <- function(description) {
  sub("^Version:\\s*", "", grep("^Version:", description, value = TRUE))
}

set_version <- function(description, version) {
  sub("^Version:.*", paste("Version:", version), description)
}

is_release <- function(version) grepl("^[0-9]+\\.[0-9]+\\.[0-9]+$", version)

bump_version <- function(version, type) {
  parts <- as.integer(strsplit(version, ".", fixed = TRUE)[[1]])[1:3]
  stopifnot("Unexpected version in DESCRIPTION" = !anyNA(parts))
  position <- match(type, c("major", "minor", "patch"))
  parts[position] <- parts[position] + 1L
  parts[seq_along(parts) > position] <- 0L
  paste(parts, collapse = ".")
}

trim_blank <- function(lines) {
  filled <- which(nzchar(trimws(lines)))
  if (length(filled) == 0) character(0) else lines[min(filled):max(filled)]
}

# Splits the lines of a file into the section with the given heading and the
# rest. The section ends at the next line that starts with `next_heading`.
split_section <- function(lines, heading, next_heading) {
  start <- which(trimws(lines) == heading)
  if (length(start) == 0) {
    return(list(section = character(0), rest = lines))
  }
  ends <- which(startsWith(lines, next_heading))
  end <- min(ends[ends > start[1]], length(lines) + 1) - 1
  index <- seq(start[1], end)
  list(section = trim_blank(lines[index[-1]]), rest = lines[-index])
}

# Splits lines into entries. In NEWS.md, an entry is a heading, a bullet or a
# paragraph. In the vignette, it is a ### heading with the text below it.
split_entries <- function(lines, by_heading) {
  if (length(lines) == 0) {
    return(list())
  }
  is_start <- if (by_heading) {
    grepl("^##+ ", lines)
  } else {
    blank <- !nzchar(trimws(lines))
    after_break <- c(TRUE, blank[-length(blank)] | grepl("^#", lines[-length(lines)]))
    blank | after_break | grepl("^(\\s*[-*] |#)", lines)
  }
  entries <- lapply(unname(split(lines, cumsum(is_start))), trim_blank)
  entries[lengths(entries) > 0]
}

# identifies an entry irrespective of line breaks and PR numbers
entry_key <- function(entry) {
  text <- gsub("\\s+", " ", trimws(paste(entry, collapse = " ")))
  sub("( \\(#[0-9]+(, #[0-9]+)*\\))?\\.?$", "", text)
}

# Lines of all sections in `lines` whose heading does not exist in `base`
new_sections <- function(lines, base, heading_start) {
  is_heading <- startsWith(lines, heading_start)
  is_new <- is_heading & !lines %in% base
  # lines before the first heading have index 0 and are left out
  lines[c(FALSE, is_new[is_heading])[cumsum(is_heading) + 1]]
}

# Entries of a development section that are not part of the release. `prepared`
# is the development section when the release was prepared (empty for a hotfix),
# and `released` contains the new version sections on main.
unreleased_entries <- function(section, prepared, released, by_heading) {
  entries <- split_entries(section, by_heading)
  released_entries <- c(
    split_entries(prepared, by_heading), split_entries(released, by_heading)
  )
  is_new <- !vapply(entries, entry_key, "") %in% vapply(released_entries, entry_key, "")
  if (by_heading) {
    return(entries[is_new])
  }
  # heading level, 0 for bullets and paragraphs
  level <- vapply(entries, function(x) nchar(sub("^(#*).*", "\\1", x[1])), 0L)
  is_bullet <- vapply(entries, function(x) grepl("^\\s*[-*] ", x[1]), NA)
  keep <- is_new & level == 0
  # the headings above a new entry are kept, including all parent headings
  for (i in which(keep)) {
    above <- which(level > 0 & seq_along(level) < i)
    while (length(above) > 0) {
      heading <- max(above)
      keep[heading] <- TRUE
      above <- above[level[above] < level[heading]]
    }
  }
  # recurring paragraphs, e.g. links to the vignette, are kept if their heading
  # is kept
  section_kept <- c(FALSE, keep[level > 0])[cumsum(level > 0) + 1]
  entries[keep | (level == 0 & !is_bullet & section_kept)]
}

format_entries <- function(entries) {
  is_bullet <- vapply(entries, function(x) grepl("^\\s*[-*] ", x[1]), NA)
  lines <- character(0)
  for (i in seq_along(entries)) {
    consecutive_bullets <- i > 1 && is_bullet[i] && is_bullet[i - 1]
    lines <- c(lines, if (!consecutive_bullets) "", entries[[i]])
  }
  lines
}

# Three-way merge as in git. If there are conflicts, the result contains
# conflict markers and has the attribute "conflict".
merge_lines <- function(ours, base, theirs) {
  paths <- replicate(3, tempfile())
  on.exit(unlink(paths))
  Map(write_text, list(ours, base, theirs), paths)
  labels <- c("-L", "develop", "-L", "base", "-L", "main")
  out <- suppressWarnings(
    system2("git", shQuote(c("merge-file", "-p", labels, paths)), stdout = TRUE)
  )
  # the status is the number of conflicts, or higher if the command failed
  status <- attr(out, "status")
  if (!is.null(status) && status > 127) stop("git merge-file failed", call. = FALSE)
  attributes(out) <- NULL
  Encoding(out) <- "UTF-8"
  structure(out, conflict = !is.null(status))
}

# Commands ----

bump <- function(type) {
  description <- read_text("DESCRIPTION")
  version <- bump_version(get_version(description), type)

  news <- read_text("NEWS.md")
  section <- split_section(news, news_dev, "# ")$section
  if (!any(grepl("^\\s*[-*] ", section))) {
    stop("NEWS.md has no entries under '", news_dev, "'", call. = FALSE)
  }
  if (type == "patch" && any(grepl("^## Breaking changes", section))) {
    # ::warning:: is shown as an annotation on GitHub
    message("::warning::This patch release has breaking changes in NEWS.md")
  }

  write_text(set_version(description, version), "DESCRIPTION")
  news[trimws(news) == news_dev] <- paste("# EpiSewer", version)
  write_text(news, "NEWS.md")
  if (file.exists(vignette_file)) {
    vignette <- read_text(vignette_file)
    vignette[trimws(vignette) == vignette_dev] <- paste("## Version", version)
    write_text(vignette, vignette_file)
  }
  cat(version, "\n", sep = "")
}

check <- function() {
  version <- get_version(read_text("DESCRIPTION"))
  if (!is_release(version)) {
    stop(version, " in DESCRIPTION is not a release version", call. = FALSE)
  }
  tag <- paste0("v", version)
  if (length(run_git("tag", "--list", tag)) > 0) {
    changed <- run_git("diff", "--name-only", tag, "HEAD", "--", package_files)
    if (length(changed) > 0) {
      stop(
        "A new version is needed, because these files have changed since ", tag,
        " was released: ", paste(changed, collapse = ", "),
        call. = FALSE
      )
    }
  }
  headings <- c(NEWS.md = news_dev, setNames(vignette_dev, vignette_file))
  for (file in names(headings)[file.exists(names(headings))]) {
    if (headings[[file]] %in% trimws(read_text(file))) {
      stop(
        "The section '", headings[[file]], "' in ", file,
        " must be named after version ", version,
        call. = FALSE
      )
    }
  }
  message("Version ", version, " is valid")
}

notes <- function() {
  version <- get_version(read_text("DESCRIPTION"))
  heading <- paste("# EpiSewer", version)
  section <- split_section(read_text("NEWS.md"), heading, "# ")$section
  if (length(section) == 0) {
    stop("NEWS.md has no entries under '", heading, "'", call. = FALSE)
  }
  writeLines(section, useBytes = TRUE)
}

start_dev <- function(ref) {
  base <- run_git("merge-base", "HEAD", ref)
  read_versions <- function(file) {
    lapply(c(ours = "HEAD", base = base, theirs = ref), read_at, file = file)
  }

  description <- read_versions("DESCRIPTION")
  released <- get_version(description$theirs)
  if (!is_release(released)) {
    stop(released, " at ", ref, " is not a release version", call. = FALSE)
  }
  version <- paste0(released, ".9000")
  description <- lapply(description, set_version, version = version)
  description <- merge_lines(description$ours, description$base, description$theirs)
  write_text(description, "DESCRIPTION")

  # The development sections are left out of the merge, because git would add
  # entries that are new on develop to the released section. The entries that
  # were not part of the release are added back afterwards.
  merge_sections <- function(file, heading, next_heading, by_heading) {
    texts <- read_versions(file)
    parts <- lapply(texts, split_section, heading, next_heading)
    rest <- lapply(parts, `[[`, "rest")
    merged <- merge_lines(rest$ours, rest$base, rest$theirs)
    released <- new_sections(texts$theirs, texts$base, next_heading)
    prepared <- parts$base$section
    # main should not have a development section, but its entries must not be lost
    from_main <- unreleased_entries(
      parts$theirs$section, prepared, c(released, "", parts$ours$section), by_heading
    )
    list(
      rest = merged,
      conflict = attr(merged, "conflict"),
      entries = c(
        from_main,
        unreleased_entries(parts$ours$section, prepared, released, by_heading)
      )
    )
  }

  news <- merge_sections("NEWS.md", news_dev, "# ", by_heading = FALSE)
  write_text(
    c(news_dev, format_entries(news$entries), "", trim_blank(news$rest)), "NEWS.md"
  )

  vignette <- merge_sections(vignette_file, vignette_dev, "## ", by_heading = TRUE)
  lines <- vignette$rest
  if (length(vignette$entries) > 0) {
    first <- min(grep("^## ", lines), length(lines) + 1)
    lines <- c(
      lines[seq_len(first - 1)],
      vignette_dev, format_entries(vignette$entries), "",
      lines[seq_along(lines) >= first]
    )
  }
  if (length(lines) > 0) write_text(lines, vignette_file)

  conflicts <- c("DESCRIPTION", "NEWS.md", vignette_file)[
    c(attr(description, "conflict"), news$conflict, vignette$conflict)
  ]
  if (length(conflicts) > 0) {
    stop(
      "The version was set to ", version, ", but there are conflicts in ",
      paste(conflicts, collapse = ", "), ". Resolve them in these files by hand.",
      call. = FALSE
    )
  }
  cat(version, "\n", sep = "")
}

args <- commandArgs(trailingOnly = TRUE)
command <- if (length(args) > 0) args[1] else ""
if (command == "bump" && length(args) == 2 && args[2] %in% c("patch", "minor", "major")) {
  bump(args[2])
} else if (command == "check" && length(args) == 1) {
  check()
} else if (command == "notes" && length(args) == 1) {
  notes()
} else if (command == "start-dev" && length(args) == 2) {
  start_dev(args[2])
} else {
  stop("Usage: release.R bump patch|minor|major, check, notes, or start-dev REF", call. = FALSE)
}
