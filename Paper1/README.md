# Revised paper

Use LRS_Paper_1_revised.tex or its PDF. Upload the single .tex file to Overleaf and compile with pdfLaTeX. The bibliography and figures are inside the file. The previous folder retains the earlier draft and the original benchmark instructions.

From lrsclust.Rproj in a fresh R session run

    source("PAPER_VARIANTS.R")

This verifies the seven predictor counts and regenerates revised/dimensions.csv (Table 3, means and Monte Carlo standard errors), geometry.csv (Table 2b), bootstrap.csv (Table 4b), and example.csv (Section 3.7). It reads the 240 new records from additional_fits.csv. The main R functions and earlier benchmarks are unchanged.

To refit the 240 additional records, install e1071 if necessary and use a separate copy. This overwrites the saved extension and session.txt. We used R 4.5.0 and e1071 1.7-16.

    source("REPLAY_DIMENSIONS.R")
    source("PAPER_VARIANTS.R")

Use source("RUN_PAPER_1.R") for the original supporting evidence and Iris application. See previous/README.md for the original output map. The earlier script uses the original coverage, so use revised/dimensions.csv for the extended Table 3. To regenerate Figure 2 coordinates, run source("Paper1/revised/bands.R"). All manuscript tables and graphics are static within the TeX file. Update them if changing the analysis.

At p=200 and 500, four methods now supplement the original results. Do not count these fits as extra independent datasets. Parallel and automatic LRS have their own experimental panels. The nonlinear extensions are proposals.
