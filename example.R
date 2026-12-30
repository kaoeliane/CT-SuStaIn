# Run this entire script with Rscript or Source in RStudio.
CT_ROOT <- local({
    files <- Filter(Negate(is.null), lapply(sys.frames(), function(frame) frame$ofile))
    main <- if (length(files)) tail(files, 1L)[[1L]] else {
        arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]
        path <- sub("^--file=", "", arg)
        # Rscript can encode spaces in the --file argument as ~+~.
        if (file.exists(path)) path else gsub("~+~", " ", path, fixed = TRUE)
    }
    if (is.na(main)) getwd() else dirname(normalizePath(main))
})
source(file.path(CT_ROOT, "ct_sustain.R"), local = TRUE)

# Fit the three-step model with two subtypes.
visits <- read_ct_visits(file.path(CT_ROOT, "visits.csv"))
fit <- ct_search(visits, subtypes = 2L, seed = 41827L)

# Assign one subtype per participant and one stage per visit.
assignments <- ct_posteriors(visits, fit)
people <- assignments[!duplicated(assignments$id), ]

# Each rate describes the transition out of a stage, starting at S0.
# The time from entry into S2 to entry into S5 spans S2, S3 and S4.
durations <- 1 / fit$rates
colnames(durations) <- paste0("S", 0:8)
subtypes <- data.frame(
    subtype = seq_along(fit$orders),
    event_order = vapply(fit$orders, function(o) paste(events[o], collapse = " "), ""),
    proportion = fit$fractions,
    assigned_n = tabulate(people$subtype, nbins = length(fit$orders)),
    years_S2_to_S5 = rowSums(durations[, c("S2", "S3", "S4")]),
    years_S1_to_S9 = rowSums(durations[, paste0("S", 1:8)])
)

# Entering S1 marks the first event. S9 has no further transition.
timeline <- do.call(rbind, lapply(seq_along(fit$orders), function(k) {
    duration <- durations[k, ]
    data.frame(
        subtype = k, stage = 0:9,
        event_on_entry = c(NA, events[fit$orders[[k]]]),
        rate_per_year = c(fit$rates[k, ], NA),
        mean_years_in_stage = c(duration, NA),
        years_from_S1 = c(NA, 0, cumsum(duration[-1L])),
        row.names = NULL
    )
}))

cat("\nEstimated subtypes and mean progression times in years\n")
print(subtypes, digits=4, row.names=FALSE, width=100)
cat("\nVisit assignments for ", people$id[1], "\n", sep="")
print(assignments[assignments$id == people$id[1], 1:7], digits=4, row.names=FALSE, width=100)
cat("\nProgression timeline for subtype ", people$subtype[1], "\n", sep="")
print(timeline[timeline$subtype == people$subtype[1], ], digits=4, row.names=FALSE)

out <- file.path(CT_ROOT, "results")
dir.create(out, showWarnings=FALSE)
saveRDS(fit, file.path(out, "fit.rds"), version = 2)
write.csv(subtypes, file.path(out, "subtypes.csv"), row.names=FALSE)
write.csv(assignments, file.path(out, "assignments.csv"), row.names=FALSE)
write.csv(timeline, file.path(out, "timeline.csv"), row.names=FALSE)
plot_timelines(timeline, subtypes, file.path(out, "timelines.png"))
message("Results saved in ", out)
