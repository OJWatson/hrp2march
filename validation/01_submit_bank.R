# Build the reference bank settings, set up hipercow on the Malaria share and submit one task per
# setting and seed. Task ids go to bank_tasks.csv; running again submits only the setting x seed
# pairs not recorded there. Run from the hrp2march repo root with the Malaria share mounted.

library(hipercow)

here <- normalizePath("validation")
root <- "/mnt/dide/Malaria/nas5_malaria/OJ/hrp2march_bank"
sha <- "ee87a9f2ecf9604bf5e17236287aaef4a9dd950b"  # hrp2malaRia 0.2.3
seeds <- 1:5

# `Rscript validation/01_submit_bank.R test` submits one seed of an old setting and of each new kind
# at N 1000 with a 2 year burn-in through the same path, waits for them and saves the results to
# smoke_test.rds in the bank root, without recording them
test <- "test" %in% commandArgs(TRUE)
size <- if (test) list(N = 1000, burn_years = 2) else list(N = 1e5, burn_years = 40)

## settings ----
eirs <- c(1, 2, 5, 10, 20, 50, 100, 200)
fts <- c(0.2, 0.4, 0.6)
selection <- data.frame(
  selection = c("strong", "central", "weak"),
  rdt_det = c(0, 0.25, 0.5),
  microscopy_use = c(0, 0.3, 0.5),
  rdt_nonadherence = c(0, 0.1, 0.2)
)
core <- merge(expand.grid(eir = eirs, ft = fts, selection = selection$selection, fitness = c(1, 0.9),
                          stringsAsFactors = FALSE), selection)
core <- cbind(set = "core", core, nmf = FALSE, switch_threshold = NA, switch_delay = NA)
nmf <- merge(expand.grid(eir = eirs, ft = fts, selection = "central", fitness = 1,
                         stringsAsFactors = FALSE), selection)
nmf <- cbind(set = "nmf", nmf, nmf = TRUE, switch_threshold = NA, switch_delay = NA)
switch <- merge(expand.grid(eir = c(5, 20, 100), ft = 0.4, selection = "strong", fitness = 1,
                            switch_delay = c(0, 2, 5), stringsAsFactors = FALSE), selection)
switch <- cbind(set = "switch", switch, nmf = FALSE, switch_threshold = 0.05)

cols <- c("set", "eir", "ft", "selection", "rdt_det", "microscopy_use", "rdt_nonadherence", "fitness",
          "nmf", "switch_threshold", "switch_delay")
settings <- rbind(core[cols], nmf[cols], switch[cols])
settings <- settings[order(match(settings$set, c("core", "nmf", "switch")),
                           match(settings$selection, selection$selection), -settings$fitness,
                           settings$ft, settings$eir, settings$switch_delay), ]
settings <- cbind(id = seq_len(nrow(settings)), settings)
stopifnot(nrow(settings) == 177)

# added settings, ids 178 on: seasonal transmission, 40 years after seeding (with and without the
# switch) and a step in ft or rdt.nonadherence 5 years after seeding
sel <- function(...) merge(expand.grid(..., stringsAsFactors = FALSE), selection)
season <- cbind(set = "season", sel(season = c("Haut-Katanga", "Equateur"), selection = c("strong", "central"),
                                    eir = c(5, 20, 100)), ft = 0.4, years_after = 20)
long <- cbind(set = "long", rbind(cbind(sel(selection = "strong", eir = c(1, 2, 5)), ft = 0.6),
                                  cbind(sel(selection = "strong", eir = c(2, 5)), ft = 0.9)), years_after = 40)
long_switch <- cbind(set = "long_switch", sel(selection = "strong", eir = c(2, 5)), ft = 0.6,
                     switch_threshold = 0.5, switch_delay = 2, years_after = 40)
step <- cbind(set = "step", sel(step_input = c("ft", "rdt_nonadherence"), selection = "central", eir = c(5, 50)),
              ft = 0.4, years_after = 20, step_year = 5)
step$step_to <- ifelse(step$step_input == "ft", 0.8, 0.5)

new_cols <- c("years_after", "season", "step_input", "step_year", "step_to")
added <- lapply(list(season, long, long_switch, step), function(d) {
  d <- cbind(d, fitness = 1, nmf = FALSE)
  d[setdiff(c(cols, new_cols), names(d))] <- NA
  d[order(match(d$season, c("Haut-Katanga", "Equateur")), match(d$selection, selection$selection),
          d$step_input, d$ft, d$eir), c(cols, new_cols)]
})
added <- do.call(rbind, added)
settings <- rbind(cbind(settings, years_after = 20, season = NA, step_input = NA, step_year = NA, step_to = NA),
                  cbind(id = 177 + seq_len(nrow(added)), added))
rownames(settings) <- NULL
stopifnot(nrow(settings) == 200)
write.csv(settings, file.path(here, "bank_settings.csv"), row.names = FALSE)

## hipercow root on the share ----
dir.create(root, showWarnings = FALSE)
file.copy(file.path(here, "functions.R"), root, overwrite = TRUE)
writeLines(paste0("OJWatson/hrp2malaRia@", sha), file.path(root, "pkgdepends.txt"))
setwd(root)
hipercow_init(driver = "dide-windows", r_version = "4.5.3")
hipercow_environment_create(sources = "functions.R", packages = "hrp2malaRia")

# provision only when the share library lacks the pinned build (never while tasks run)
desc <- file.path(root, "hipercow/lib/windows/4.5.3/hrp2malaRia/DESCRIPTION")
if (!file.exists(desc) || !identical(unname(read.dcf(desc)[1, "RemoteSha"]), sha)) {
  hipercow_provision()
}

## submit ----
expr <- quote(run_bank(id, set, eir, ft, rdt_det, microscopy_use, rdt_nonadherence, fitness, nmf,
                       switch_threshold, switch_delay, seed,
                       N = N, burn_years = burn_years, years = years_after, season = season,
                       step_input = step_input, step_year = step_year, step_to = step_to))
resources <- hipercow_resources(cores = 1)
runs <- merge(settings, data.frame(seed = seeds))
runs <- data.frame(runs[order(runs$id, runs$seed), ], size)

if (test) {
  pick <- c(169, with(settings, c(id[set == "season"][1], id[set %in% c("long", "long_switch", "step") & eir == 5])))
  b <- task_create_bulk_expr(expr, runs[runs$id %in% pick & runs$seed == 1, ], resources = resources)
  hipercow_bundle_wait(b, timeout = 3600, fail_early = FALSE)
  status <- task_status(b$ids)
  print(table(status))
  for (id in b$ids[status != "success"]) task_log_show(id)
  x <- do.call(rbind, lapply(b$ids[status == "success"], task_result))
  saveRDS(x, file.path(root, "smoke_test.rds"))
  print(dim(x))
} else {
  tasks_file <- file.path(here, "bank_tasks.csv")
  done <- if (file.exists(tasks_file)) read.csv(tasks_file) else
    data.frame(task_id = character(), id = integer(), seed = integer())
  todo <- runs[!paste(runs$id, runs$seed) %in% paste(done$id, done$seed), ]
  message(nrow(done), " tasks recorded, ", nrow(todo), " to submit")

  # submit in chunks and record each chunk straight away
  for (rows in split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / 100))) {
    b <- task_create_bulk_expr(expr, todo[rows, ], resources = resources)
    done <- rbind(done, data.frame(task_id = b$ids, id = todo$id[rows], seed = todo$seed[rows]))
    write.csv(done, tasks_file, row.names = FALSE)
  }
  print(table(task_status(done$task_id)))
}
