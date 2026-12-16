#' @details
#' [hrp2march_parameters()] builds the inputs of a run, including the start state, and [hrp2march_run()] runs them and
#' returns the daily outputs. [seasonality_profile()] turns Fourier terms of rainfall into a seasonal profile of mosquito
#' emergence. The compiled model is [hrp2march_generator]. `vignette("hrp2march")` shows how to get started.
#'
#' The package version follows the `hrp2malaRia` version the twin mirrors, 0.2.3.
#' @keywords internal
"_PACKAGE"

#' @useDynLib hrp2march, .registration = TRUE
#' @importFrom stats dnbinom
NULL
