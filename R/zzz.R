.onLoad <- function(libname, pkgname) {
 # Nothing required at load time
 invisible()
}

.onAttach <- function(libname, pkgname) {
 packageStartupMessage("bivarhr: Bivariate Hurdle Regression")
 packageStartupMessage("Requires CmdStan. Install 'cmdstanr' from: https://stan-dev.r-universe.dev")
}
