# Run from the extracted project root. Only load local sources.
if (!file.exists("R/lrs.R")) stop("Open lrsclust.Rproj or set the working directory to the project folder.")
for (.lrs_source in sort(list.files("R", pattern = "[.]R$", full.names = TRUE)))
  sys.source(.lrs_source, envir = environment())
rm(.lrs_source)
