# Runs the SDM refit (analysis.qmd Section 5b) outside the render. It holds no model code:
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
suppressMessages(for (l in c("setup", "sdm-v2-functions")) eval(parse(text = chunk(l)), globalenv()))
eval(parse(text = chunk("sdm-v2-batch")), globalenv())
