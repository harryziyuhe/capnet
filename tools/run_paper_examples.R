# Execute the displayed Section 4 code and regenerate its output and figures.
# Run from the repository root with the paper version of capnet installed.
library("capnet")

options(width = 70, digits = 7)
lines <- readLines("manuscript/main.tex")
first <- grep("^\\\\section.*sec:software\\}", lines)
last <- grep("^\\\\section.*sec:examples\\}", lines)
stopifnot(length(first) == 1L, length(last) == 1L, first < last)
section <- lines[seq.int(first, last)]
starts <- which(section %in% c("\\begin{Code}", "\\begin{CodeInput}"))
ends <- which(section %in% c("\\end{Code}", "\\end{CodeInput}"))
stopifnot(length(starts) == length(ends), all(starts < ends))

dir.create("manuscript/examples", showWarnings = FALSE)
dir.create("manuscript/figs", showWarnings = FALSE)
examples <- new.env()
grDevices::pdf(NULL)
for (i in seq_along(starts)) {
  block <- trimws(section[seq.int(starts[i] + 1L, ends[i] - 1L)])
  block <- block[nzchar(block) & block != 'R> install.packages("capnet")']
  stopifnot(all(grepl("^(R>|[+]) ", block)))
  commands <- sub("^(R>|[+]) ", "", block)
  output <- capture.output({
    for (command in parse(text = commands)) {
      result <- withVisible(eval(command, envir = examples))
      if (result$visible) print(result$value)
    }
  })
  next_line <- section[ends[i] + 1L]
  if (startsWith(next_line, "\\VerbatimInput{examples/")) {
    file <- sub("^\\\\VerbatimInput\\{(examples/[^}]+)\\}$", "\\1", next_line)
    writeLines(paste0("    ", output), file.path("manuscript", file))
  }
}

plots <- with(examples, {
  redistribution <- plot_redistribution(fit1, fit2, plot = "raw")
  list(
    lambda_path = plot(path_l), alpha_path = plot(path_a),
    lambda_cv = plot(cv_fit1, alpha = 1), beta_redistribute = redistribution$beta,
    contrib_redistribute = redistribution$contribution
  )
})
invisible(grDevices::dev.off())

for (file in names(plots)) {
  ggplot2::ggsave(file.path("manuscript/figs", paste0(file, ".png")),
    plots[[file]], width = 6, height = 4, dpi = 180, bg = "white")
}
