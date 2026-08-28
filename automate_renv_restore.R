# Automate renv::restore when gcc/R-version mismatches block old package versions.
#
# Problem: renv::restore() with multiple packages aborts on the FIRST compilation
# failure, installing nothing else. This script iterates package-by-package so
# one failure doesn't block the rest.
#
# For each missing package:
#   1. Try renv::restore() for that single package (uses lockfile version)
#   2. If it fails, install the latest CRAN version with renv::install()
#   3. Record ALL changed packages (including upgraded deps) in the lockfile
#      via renv::record() — renv::install() does NOT update the lockfile itself.
#
# Recommended/base packages that ship with R are skipped (they're always available).

library(renv)

# jsonlite is used below to read the lockfile, but a clean renv library does
# not have it yet -- without this the script aborts before installing anything.
if (!requireNamespace("jsonlite", quietly = TRUE)) {
  renv::install("jsonlite", prompt = FALSE)
}

# ---- Helpers ----

lib_path <- renv::paths$library()

get_lockfile_pkgs <- function() {
  lock <- jsonlite::fromJSON("renv.lock")
  names(lock$Packages)
}

get_installed_pkgs <- function() {
  list.files(lib_path)
}

get_system_pkgs <- function() {
  base <- rownames(installed.packages(priority = "base"))
  rec  <- rownames(installed.packages(priority = "recommended"))
  union(base, rec)
}

get_missing_pkgs <- function() {
  setdiff(get_lockfile_pkgs(), union(get_installed_pkgs(), get_system_pkgs()))
}

# Snapshot installed package versions (named vector: pkg -> version)
get_installed_versions <- function() {
  pkgs <- get_installed_pkgs()
  versions <- sapply(pkgs, function(pkg) {
    desc_path <- file.path(lib_path, pkg, "DESCRIPTION")
    if (file.exists(desc_path)) {
      as.character(read.dcf(desc_path)[, "Version"])
    } else NA
  })
  versions
}

# Build a renv record for an installed package
build_record <- function(pkg) {
  desc_path <- file.path(lib_path, pkg, "DESCRIPTION")
  desc <- read.dcf(desc_path)

  record <- list(
    Package    = pkg,
    Version    = as.character(desc[, "Version"]),
    Source     = "Repository",
    Repository = "CRAN"
  )

  # Capture Requirements (Imports/Depends/LinkingTo) if present
  req_fields <- c("Imports", "Depends", "LinkingTo")
  reqs <- character()
  for (f in req_fields) {
    # desc[, f] errors with 'subscript out of bounds' when the field is absent,
    # which aborts build_record() and silently skips the lockfile entry
    if (!(f %in% colnames(desc))) next
    val <- desc[, f]
    if (!is.na(val) && val != "") {
      deps <- trimws(strsplit(val, ",")[[1]])
      deps <- sub("\\s*\\(.*\\)", "", deps)
      deps <- trimws(deps)
      deps <- deps[deps != "" & deps != "R"]
      reqs <- c(reqs, deps)
    }
  }
  if (length(reqs) > 0) {
    record$Requirements <- unique(reqs)
  }

  record
}

# Record all packages that changed (new or version mismatch) into the lockfile
record_changed <- function(before_versions) {
  after_versions <- get_installed_versions()

  # New packages
  new_pkgs <- setdiff(names(after_versions), names(before_versions))
  # Changed versions
  common <- intersect(names(before_versions), names(after_versions))
  changed_pkgs <- common[before_versions[common] != after_versions[common]]

  to_record <- union(new_pkgs, changed_pkgs)

  if (length(to_record) == 0) return(character(0))

  records <- lapply(to_record, build_record)
  names(records) <- to_record

  renv::record(records)
  cat(sprintf("  [recorded: %s]\n", paste(to_record, collapse = ", ")))
  to_record
}

# ---- Main loop ----

cat("=== Starting automated renv restore ===\n")
cat("R version:", R.version.string, "\n")
cat("renv version:", as.character(packageVersion("renv")), "\n\n")

upgraded <- character()
failed   <- character()
restored <- character()

missing <- get_missing_pkgs()
cat("Packages to process:", length(missing), "\n")
cat(paste(sort(missing), collapse = ", "), "\n\n")

for (i in seq_along(missing)) {
  pkg <- missing[i]
  cat(sprintf("[%d/%d] %s ... ", i, length(missing), pkg))

  # Skip if already installed (e.g. as a dependency of an earlier package)
  if (pkg %in% get_installed_pkgs()) {
    cat("already installed\n")
    restored <- c(restored, pkg)
    next
  }

  # Step 1: Try restoring from lockfile (single package)
  result <- try(
    renv::restore(packages = pkg, prompt = FALSE, clean = FALSE),
    silent = TRUE
  )

  if (!inherits(result, "try-error") && pkg %in% get_installed_pkgs()) {
    cat("OK (lockfile)\n")
    restored <- c(restored, pkg)
    next
  }

  # Step 2: Lockfile version failed — try latest CRAN version
  cat("lockfile failed, trying latest ... ")

  # Snapshot versions before install so we can record what changed
  before_versions <- get_installed_versions()

  install_ok <- try(
    renv::install(pkg, prompt = FALSE),
    silent = TRUE
  )

  if (!inherits(install_ok, "try-error") && pkg %in% get_installed_pkgs()) {
    cat("OK\n")
    # Step 3: Record ALL changed packages in the lockfile
    changed <- try(record_changed(before_versions), silent = TRUE)
    upgraded <- union(upgraded, changed)
  } else {
    cat("FAILED\n")
    failed <- c(failed, pkg)
  }
}

# ---- Summary ----

cat("\n\n=== SUMMARY ===\n")
cat("Restored from lockfile:", length(restored), "\n")
cat("Upgraded to latest:   ", length(upgraded), "\n")
if (length(upgraded) > 0) cat("  ", paste(sort(upgraded), collapse = ", "), "\n")
cat("Failed:               ", length(failed), "\n")
if (length(failed) > 0) cat("  ", paste(failed, collapse = ", "), "\n")

remaining <- get_missing_pkgs()
cat("Still missing:        ", length(remaining), "\n")
if (length(remaining) > 0) cat("  ", paste(remaining, collapse = ", "), "\n")
