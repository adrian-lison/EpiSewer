#!/usr/bin/env bash
# Compares the files that are built into the docker image with the published
# image that the package uses (inst/docker_digest.txt).
#
# Usage, from the root of the repo:
#   .github/scripts/docker_inputs.sh hash
#     Prints a hash of these files.
#   .github/scripts/docker_inputs.sh label
#     Prints the label with this hash that is added to the image.
#   .github/scripts/docker_inputs.sh check
#     Fails if the image was built from other files. Requires docker and jq.
set -euo pipefail

label="io.github.adrian-lison.episewer.inputs"
image="ghcr.io/adrian-lison/episewer"

# must cover everything that is copied in the Dockerfile
inputs=(
  Dockerfile
  docker/fit_EpiSewer.R
  docker/make/local
  inst/stan/EpiSewer_main.stan
  inst/stan/functions
  inst/stan/scalar_data_vars.txt
  inst/stan/scalar_param_vars.txt
  inst/stan/stan_digest.txt
  R/utils_stan.R
  R/utils_warnings.R
)

# uses the working tree, because prepare_docker.R updates files before the build
hash_inputs() {
  local files
  files="$(git ls-files -- "${inputs[@]}" | LC_ALL=C sort)"
  xargs -d '\n' sha256sum <<< "$files" | sha256sum | cut -d ' ' -f 1
}

check_image() {
  local digest expected actual
  digest="$(tr -d '[:space:]' < inst/docker_digest.txt)"
  expected="$(hash_inputs)"
  # one entry per platform. Images built before this label was added have none.
  actual="$(docker buildx imagetools inspect "$image@$digest" --format '{{json .Image}}' |
    jq -r --arg label "$label" \
      '[.. | objects | .Labels? // empty | .[$label] // "none"] | unique | join(", ")')"
  if [ "$actual" != "$expected" ]; then
    echo "The docker image $digest does not match the current files"
    echo "Hash of the files: $expected"
    echo "Hash in the image: $actual"
    return 1
  fi
  echo "The docker image is up to date"
}

case "${1:-}" in
  hash) hash_inputs ;;
  label) echo "$label=$(hash_inputs)" ;;
  check) check_image ;;
  *)
    echo "Usage: docker_inputs.sh hash|label|check" >&2
    exit 2
    ;;
esac
