# Report the reference bank's task status and, once no task is waiting or running, collect the
# finished runs into bank.rds and list any failed tasks. Run from the hrp2march repo root with the
# Malaria share mounted. `Rscript validation/02_pull_bank.R partial` collects what has finished so far.

library(hipercow)

here <- normalizePath("validation")
root <- "/mnt/dide/Malaria/nas5_malaria/OJ/hrp2march_bank"
tasks <- read.csv(file.path(here, "bank_tasks.csv"))
setwd(root)

tasks$status <- task_status(tasks$task_id)
print(table(tasks$status))

failed <- tasks[tasks$status %in% c("failure", "cancelled"), ]
if (nrow(failed) > 0) {
  message(nrow(failed), " failed tasks (see task_log_show(task_id)):")
  print(failed, row.names = FALSE)
}

partial <- "partial" %in% commandArgs(trailingOnly = TRUE)
if (partial || all(tasks$status %in% c("success", "failure", "cancelled"))) {
  ok <- tasks$task_id[tasks$status == "success"]
  bank <- do.call(rbind, lapply(ok, task_result))
  rownames(bank) <- NULL

  # 6 significant figures is far below the replicate noise and keeps the file small
  res_cols <- setdiff(names(bank), c("id", "seed", "set", "eir", "ft", "rdt_det", "microscopy_use",
                                     "rdt_nonadherence", "fitness", "nmf", "switch_threshold",
                                     "switch_delay", "years_after", "season", "step_input",
                                     "step_year", "step_to"))
  bank[res_cols] <- lapply(bank[res_cols], signif, digits = 6)

  saveRDS(bank, file.path(here, "bank.rds"), compress = "xz")
  message(length(ok), " runs, ", nrow(bank), " rows; bank.rds ",
          round(file.size(file.path(here, "bank.rds")) / 1e6, 1), " MB")
}
