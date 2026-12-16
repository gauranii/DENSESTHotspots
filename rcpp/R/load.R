# -----------------------------------------------------------------------------
# File:    rcpp/R/load.R
# Paper:   Gauran, Park, Lim, Park, Zylstra, Peterson, Kann, Spouge (2018).
#          Biometrics 74:458-471. Tables 1 to 3, Web Tables S2 to S16.
# Purpose: Loader of the Rcpp version: compiles the C++ files of rcpp/src/
#          and puts each C++ function in place of the R function of the same
#          name (em_fit() of R/em.R). Everything else stays as R/setup.R
#          loaded it and calls the C++ function.
# Inputs:  rcpp/src/*.cpp. The environment variable ZINULL_RCPP_CACHE names
#          the folder of the compiled files; without it they are kept next to
#          the temporary folder of the machine, so they are compiled once.
# Outputs: None.
# Usage:   source("R/setup.R")
#          source("rcpp/R/load.R")
#          select_null_fits(x)   # now with the EM fits in C++
# Source:  R/setup.R (the loader of the R version); the rcpp/ of R011.
# -----------------------------------------------------------------------------

# The C++ files, one per R file with a function in C++.
RCPP_SOURCES <- c("em.cpp")

#' Folder of the compiled C++ files.
#'
#' @return Path: `ZINULL_RCPP_CACHE`, or a folder next to R's temporary
#'   folder named after the R installation.
rcpp_cache_dir <- function() {
  installation <- gsub("[^A-Za-z0-9.]+", "-", sub("/lib/R$", "", R.home()))
  default <- file.path(dirname(tempdir()), paste0("zinull-rcpp", installation))
  Sys.getenv("ZINULL_RCPP_CACHE", default)
}

#' Compile the C++ files and return their functions.
#'
#' The files are compiled with `-ffp-contract=off`, so that the compiler
#' rounds after every multiplication and addition as R does.
#'
#' @param root Repository root.
#' @param cache Folder of the compiled files.
#' @return Environment with the C++ functions, named as the R functions.
compile_rcpp <- function(root, cache = rcpp_cache_dir()) {
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  old <- Sys.getenv("PKG_CXXFLAGS")
  Sys.setenv(PKG_CXXFLAGS = "-ffp-contract=off")
  on.exit(Sys.setenv(PKG_CXXFLAGS = old))
  compiled <- new.env()
  for (file in RCPP_SOURCES) {
    Rcpp::sourceCpp(file.path(root, "rcpp", "src", file), env = compiled, cacheDir = cache)
  }
  compiled
}

#' Put the C++ functions in place of the R functions of the same names.
#'
#' @param compiled Output of `compile_rcpp()`.
#' @param envir Environment of the R functions.
#' @return Names of the functions replaced, invisibly.
replace_with_rcpp <- function(compiled, envir = globalenv()) {
  force(compiled)
  for (name in ls(compiled)) {
    cpp <- compiled[[name]]
    r <- get(name, envir = envir, mode = "function")
    stopifnot(identical(names(formals(cpp)), names(formals(r))))
    formals(cpp) <- formals(r)
    environment(cpp) <- envir
    assign(name, cpp, envir = envir)
  }
  invisible(ls(compiled))
}

RCPP_FUNCTIONS <- replace_with_rcpp(compile_rcpp(REPO_ROOT))
