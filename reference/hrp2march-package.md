# hrp2march: Deterministic Twin of the hrp2malaRia Malaria Model

A deterministic, mean-field version of 'hrp2malaRia', the
individual-based model of the spread of pfhrp2/3 deleted malaria
parasites under selection by histidine-rich protein 2 based rapid
diagnostic tests. The model is written in 'odin2' as a daily
discrete-time update, compiled with 'dust2', and runs a 20 year scenario
in well under a minute. It simulates clinical, severe and fatal malaria
together with the deleted share of parasites, and supports time-varying
diagnostics, a threshold switch of diagnostic test, non-malarial fevers,
and seasonality. It is validated against a bank of 'hrp2malaRia' runs.

## Details

[`hrp2march_parameters()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_parameters.md)
builds the inputs of a run, including the start state, and
[`hrp2march_run()`](https://ojwatson.github.io/hrp2march/reference/hrp2march_run.md)
runs them and returns the daily outputs.
[`seasonality_profile()`](https://ojwatson.github.io/hrp2march/reference/seasonality_profile.md)
turns Fourier terms of rainfall into a seasonal profile of mosquito
emergence. The compiled model is
[hrp2march_generator](https://ojwatson.github.io/hrp2march/reference/hrp2march_generator.md).
[`vignette("hrp2march")`](https://ojwatson.github.io/hrp2march/articles/hrp2march.md)
shows how to get started.

The package version follows the hrp2malaRia version the twin mirrors by
default, 0.2.2.

## See also

Useful links:

- <https://github.com/OJWatson/hrp2march>

- <https://ojwatson.github.io/hrp2march/>

- Report bugs at <https://github.com/OJWatson/hrp2march/issues>

## Author

**Maintainer**: OJ Watson <o.watson15@imperial.ac.uk>

Authors:

- OJ Watson <o.watson15@imperial.ac.uk>
