#!/usr/bin/env Rscript
# Control-ID contract for bin/_controls.R. Run from the repo root:
#   Rscript tests/test_controls.R
source("bin/_controls.R")
fails <- 0
check <- function(ok, msg) { cat(if (ok) "  PASS  " else "  FAIL  ", msg, "\n", sep = ""); if (!ok) fails <<- fails + 1 }

NR_CONTROL_IDS <- nr_read_control_ids("assets/resources/control_ids.txt")
check(all(c("PC", "NC", "KH2", "Control_HB3", "Control_Dd2") %in% NR_CONTROL_IDS),
      "list read from control_ids.txt holds PC, NC, KH2, HB3, Dd2")
check(!any(startsWith(NR_CONTROL_IDS, "#")) && !any(NR_CONTROL_IDS == ""), "comments/blank lines dropped")
check(nr_base_sample_id("PC ") == "PC", "base id trims trailing space")
check(nr_base_sample_id("KH2__RUN_A") == "KH2", "base id strips __<run>")
check(all(nr_is_control(c("PC ", "NC__R1", "Control_HB3__R2"))), "controls recognised (trim, suffix, HB3)")
check(!nr_is_control("S001"), "field sample is not a control")

# One list: no stage keeps its own copy.
stage_src <- paste(unlist(lapply(list.files("bin", "\\.R$", full.names = TRUE), readLines)), collapse = "\n")
check(!grepl('"Control_KH2"', stage_src, fixed = TRUE), "no hard-coded control list left in bin/*.R")
quit(status = if (fails) 1 else 0)
