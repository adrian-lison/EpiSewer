# Adds missing PR numbers to the bullets in NEWS.md.
#
# Usage: Rscript .github/scripts/add_news_pr_numbers.R [FILE]
# Requires the full git history, the GitHub CLI (gh) and GITHUB_REPOSITORY.
#
# For each bullet without a number, git blame finds the commit that added it,
# and GitHub returns the PRs that contain this commit. Bullets without a unique
# PR are left unchanged and reported.

args <- commandArgs(trailingOnly = TRUE)
file <- if (length(args) > 0) args[1] else "NEWS.md"
repo <- Sys.getenv("GITHUB_REPOSITORY")
stopifnot("GITHUB_REPOSITORY is not set" = nzchar(repo))

run <- function(command, args) {
  out <- suppressWarnings(system2(command, shQuote(args), stdout = TRUE))
  if (!is.null(attr(out, "status"))) {
    stop("Command failed: ", command, " ", paste(args, collapse = " "))
  }
  out
}

# PRs merged into develop or main that contain the commit. PRs that merge develop
# and main into each other only sync the branches, so they are never the source
# of an entry. A release PR contains the commits of all PRs in the release, so it
# is only the source if there is no other PR, i.e. for commits on its own branch.
find_prs <- function(commit) {
  jq <- paste(
    ".[] | select(.merged_at != null)",
    '| select(.base.ref == "develop" or .base.ref == "main")',
    "| select((.head.repo.full_name != .base.repo.full_name)",
    'or (.head.ref != "develop" and .head.ref != "main"))',
    '| select(.head.ref | startswith("start-dev/v") | not)',
    '| "\\(.number) \\(.base.ref) \\(.head.ref)"'
  )
  out <- run("gh", c(
    "api", "--paginate", paste0("repos/", repo, "/commits/", commit, "/pulls"),
    "--jq", jq
  ))
  is_release <- grepl("^[0-9]+ main release/v", out)
  if (!all(is_release)) out <- out[!is_release]
  prs <- sub(" .*", "", out)
  into_develop <- grepl("^[0-9]+ develop ", out)
  # a hotfix can be merged into both branches via separate PRs
  if (any(into_develop)) prs[into_develop] else prs
}

lines <- readLines(file, encoding = "UTF-8")
starts <- grep("^\\s*[-*] ", lines)
unresolved <- character(0)
n_added <- 0

for (start in starts) {
  # a bullet ends before the next bullet, heading or empty line
  end <- start
  while (end < length(lines) && !grepl("^\\s*([-*] |#|$)", lines[end + 1])) {
    end <- end + 1
  }
  if (grepl("\\(#[0-9]+(, #[0-9]+)*\\)\\.?\\s*$", lines[end])) next

  blame <- run("git", c(
    "blame", "--porcelain", "-L", paste0(start, ",", start), "--", file
  ))
  prs <- unique(find_prs(sub(" .*", "", blame[1])))
  if (length(prs) == 1) {
    text <- sub("\\.?\\s*$", "", lines[end])
    lines[end] <- paste0(text, " (#", prs, ").")
    n_added <- n_added + 1
  } else {
    reason <- if (length(prs) == 0) {
      "no PR found"
    } else {
      paste0("several PRs: ", paste0("#", prs, collapse = ", "))
    }
    unresolved <- c(unresolved, paste0(lines[start], " **[", reason, "]**"))
  }
}

if (n_added > 0) writeLines(lines, file, useBytes = TRUE)

report <- paste("Added PR numbers to", n_added, "entries in", file)
if (length(unresolved) > 0) {
  report <- c(
    report, "", "No unique PR was found for these entries:", "", unresolved
  )
}
writeLines(report)

# make the report available to the following workflow steps
output <- Sys.getenv("GITHUB_OUTPUT")
if (nzchar(output)) {
  cat("report<<END_OF_REPORT", report, "END_OF_REPORT", sep = "\n", file = output, append = TRUE)
}
