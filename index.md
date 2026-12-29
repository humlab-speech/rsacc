# rsacc

Pitch tracking for speech, also in noise. rsacc is a C++ port of the
SAcC pitch tracker of Lee and Ellis (2012) as used by the Voxit toolbox,
tested for output equal to that of the MATLAB code.

## Installation

``` r

# install.packages("remotes")
remotes::install_github("humlab-speech/rsacc")
```

This needs a C++17 compiler (Rtools on Windows, the Xcode command line
tools on macOS).

## Use

`x` holds the samples of one channel and `fs` is the sampling frequency
in Hz.

``` r

library(rsacc)
p <- sacc(x, fs)
plot(p$temporal_positions, p$f0)   # F0 in Hz, 0 when unvoiced
```

[`vignette("rsacc")`](https://humlab-speech.github.io/rsacc/articles/rsacc.md)
shows how to read the result and how to adjust the tracker to noisy
recordings. It is there if you install with `build_vignettes = TRUE`,
and on the [website](https://humlab-speech.github.io/rsacc/).

60 s of speech at 8 kHz takes 0.33 s, against 2.0 s in MATLAB (Apple M1
Pro).

## Related packages

- [voxitr](https://github.com/humlab-speech/voxitr): Voxit’s measures of
  pitch, intensity, pauses and rhythm.
- [worldr](https://github.com/humlab-speech/worldr): the WORLD vocoder,
  with the pitch trackers Harvest and DIO.

## For developers

`QUIRKS.md` lists what differs from the MATLAB code and which oddities
are kept.

The tests compare with stored MATLAB output. `tools/matlab/run.sh` makes
it anew; it needs MATLAB with the Signal Processing and Statistics
toolboxes, and a checkout of Voxit.
