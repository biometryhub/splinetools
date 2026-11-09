## Precompile the splinetools vignettes.
##
## The vignettes fit models with asreml, which is licensed and so is not
## available wherever the package is built (e.g. CRAN).  The analyses are
## therefore run here, once, and the results (text, output and figures)
## are saved as Markdown.  The HTML and PDF vignettes both include that
## Markdown, so they build without asreml.
##
## To update a vignette:
##   1. edit vignettes/<name>/<name>.Rmd.orig
##   2. from the package root, with splinetools installed and asreml licensed:
##        source("vignettes/precompile.R")
##   3. rebuild the package as usual.

precompile <- function(name, vignette.dir = "vignettes") {
    old <- setwd(vignette.dir)
    on.exit(setwd(old))
    src <- file.path(name, paste0(name, ".Rmd.orig"))
    out <- file.path(name, paste0(name, ".md"))
    unlink(file.path(name, "figures"), recursive = TRUE)
    ## Write each saved figure back out as a small chunk that includes the
    ## image.  When the HTML or PDF vignette is built, knitr and bookdown then
    ## number and caption it, and \@ref(fig:<chunk label>) links to it.
    knitr::render_markdown()
    on.exit(knitr::knit_hooks$restore(), add = TRUE)
    knitr::knit_hooks$set(plot = function(x, options) {
        label <- options$label
        if (isTRUE(options$fig.num > 1)) label <- paste0(label, "-", options$fig.cur)
        cap <- if (is.null(options$fig.cap)) "" else
            paste0(", fig.cap = ", paste(deparse(options$fig.cap), collapse = ""))
        paste0("\n```{r ", label, ", echo = FALSE, purl = FALSE, out.width = \"85%\"", cap, "}\n",
               "knitr::include_graphics(\"", x, "\")\n```\n")
    })
    ## asreml looks up the mbf data frames and own() arguments by name,
    ## so knit in the global environment
    knitr::knit(src, output = out, envir = globalenv(), quiet = TRUE)
    message("Wrote ", file.path(vignette.dir, out))
    ## Also save the analysis code as a script that ships with the package:
    ##   system.file("scripts", "<name>.R", package = "splinetools")
    dir.create(file.path("..", "inst", "scripts"), recursive = TRUE, showWarnings = FALSE)
    script <- file.path("..", "inst", "scripts", paste0(name, ".R"))
    knitr::purl(src, output = script, documentation = 0, quiet = TRUE)
    message("Wrote ", file.path("inst", "scripts", paste0(name, ".R")))
    invisible(out)
}

## Which vignettes to precompile.  All of them by default; to redo only
## some, set this before sourcing, e.g.
##   vignettes.to.build <- "rrsplines"; source("vignettes/precompile.R")
## (the random regression vignette takes about 15 minutes).
if (!exists("vignettes.to.build"))
    vignettes.to.build <- c("basics", "adaptive", "rrsplines")

## Each vignette starts from a clean workspace, so one cannot depend on
## objects (such as Bs or Penalty) left behind by another.
for (.vignette in vignettes.to.build) {
    rm(list = setdiff(ls(globalenv()), c("precompile", "vignettes.to.build", ".vignette")),
       envir = globalenv())
    precompile(.vignette)
}
rm(.vignette, vignettes.to.build)
