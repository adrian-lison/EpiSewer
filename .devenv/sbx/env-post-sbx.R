# Post-install bootstrap for the sbx sandbox env (counterpart of ../env-post.R).
# Runs at image build time. Use it for packages that are excluded from the
# conda solve (see env-sbx-exclude.txt) but still needed, and for non-conda deps.
options(repos = c(CRAN = "https://cloud.r-project.org"))

install_if_missing <- function(pkgs, ...) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    message("Installing: ", paste(missing, collapse = ", "))
    install.packages(missing, ...)
  }
}

# CRAN packages not taken from conda-forge
install_if_missing(c("extraDistr"))

# Excluded from the conda solve because conda-forge has no linux-aarch64 build
# for current R (see env-sbx-exclude.txt). Its dependencies come from conda.
install_if_missing(c("ggdist"))

# install.packages() only warns on failure: fail the image build instead.
for (pkg in c("extraDistr", "ggdist")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Failed to install ", pkg)
}

# vscDebugger is deliberately omitted (no VS Code inside the sandbox).

message("sbx post-installation completed.")
