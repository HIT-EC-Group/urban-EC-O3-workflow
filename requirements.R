# Install workflow dependencies explicitly; this file is never called automatically.
core <- c("dplyr", "tidyr", "lubridate", "ggplot2", "zoo", "terra",
          "REddyProc", "mgcv", "car", "boot", "patchwork", "scales")
optional <- c("lavaan", "dlnm", "gratia")
install.packages(core, repos = "https://cloud.r-project.org")
# Optional diagnostics:
# install.packages(optional, repos = "https://cloud.r-project.org")
