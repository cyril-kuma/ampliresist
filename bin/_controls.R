# ============================================================================
# _controls.R  —  control sample ids, from the single list in
# assets/resources/control_ids.txt (also read by tests/validate_cohort.py).
# No dependencies, so tests can source it on its own.
# ============================================================================

nr_read_control_ids <- function(path) {
  x <- trimws(readLines(path, warn = FALSE))
  x[nzchar(x) & !startsWith(x, "#")]
}

# Base id: drop the "__<run>" suffix added to repeated ids, and surrounding
# whitespace (a sheet cell "PC " must still be the positive control).
nr_base_sample_id <- function(x) trimws(sub("__.*$", "", as.character(x)))

# Needs NR_CONTROL_IDS (set by _setup.R from the resource directory).
nr_is_control <- function(x) nr_base_sample_id(x) %in% NR_CONTROL_IDS
