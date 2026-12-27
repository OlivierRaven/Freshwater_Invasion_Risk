# Runs an SDM refit (analysis.qmd Section 5b, or 5c with SDM_RUN=v3) outside the render. It holds no model code:
# it reads the chunks "setup", "sdm-v2-functions" and "sdm-v2-batch" from analysis.qmd and
# runs them, so the two cannot drift apart. Started by scripts/run_sdm_batch_v2_driver.sh.
setwd("/Users/olivierraven/Documents/Education_work/Freshwater_Invasion_Risk")
lines <- readLines("analysis.qmd")
starts <- grep("^```\\{r", lines)
ends <- grep("^```\\s*$", lines)
chunk <- function(label) {
  s <- starts[vapply(starts, function(i) any(grepl(paste0("^#\\| label: ", label, "\\s*$"), lines[i + 1:3])), TRUE)]
  if (length(s) != 1) stop("chunk not found once: ", label)
  lines[(s + 1):(min(ends[ends > s]) - 1)]
}
# SDM_RUN=v2 (default, Section 5b), v3 (Section 5c), v4 (Section 5e, pre-2015 records) or fut (5f, future projections); v3/v4 build on the v2 helpers
run <- Sys.getenv("SDM_RUN", "v2")
fun_chunks <- switch(run, v2 = c("setup", "sdm-v2-functions"),
                     v3 = c("setup", "sdm-v2-functions", "sdm-v3-functions"),
                     v4 = c("setup", "sdm-v2-functions", "sdm-v4-functions"),
                     fut = c("setup", "sdm-v2-functions", "sdm-fut-functions"),
                     stop("unknown SDM_RUN: ", run))
suppressMessages(for (l in fun_chunks) eval(parse(text = chunk(l)), globalenv()))
eval(parse(text = chunk(paste0("sdm-", run, "-batch"))), globalenv())
