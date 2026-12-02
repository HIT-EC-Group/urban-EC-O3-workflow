# Parse every workflow script without executing scientific calculations.
root <- normalizePath(if (basename(getwd()) == "tests") ".." else getwd(), winslash = "/", mustWork = TRUE)
setwd(root)
files <- list.files(c("scripts", "tests"), pattern = "\\.R$", recursive = TRUE, full.names = TRUE)
for (f in files) parse(file = f, encoding = "UTF-8")
cat("syntax test passed for", length(files), "R files\n")
