# Noise-robust pitch tracking with SAcC

Finds the pitch contour of a speech recording: F0 every 10 ms, and which
frames are voiced. Use it when recordings are noisy, or when you need
the pitch that the Voxit toolbox computes.

## Usage

``` r
sacc(x, fs, hmm_vp = 0.1)
```

## Arguments

- x:

  Numeric vector with the samples of one channel.

- fs:

  Sampling frequency in Hz, a whole number.

- hmm_vp:

  Prior weight of "no pitch" relative to a pitch value. Lower values
  give more voiced frames.

## Value

A list with one element or column per frame:

- `temporal_positions`:

  Start time of the frame, in seconds.

- `f0`:

  F0 in Hz, 0 in unvoiced frames.

- `p_voiced`:

  Probability that the frame is voiced, from 0 to 1, before the search
  for the best contour. It does not depend on `hmm_vp`.

- `log_posteriors`:

  Matrix with 68 rows: the log probability of "no pitch", then of each
  pitch value from low to high.

## Details

Pass one channel at its original sampling frequency; the signal is
resampled to 8 kHz internally. The level of the recording does not
matter.

F0 is one of 67 values from 60 to about 404 Hz, `60 * 2^((0:66) / 24)`,
that is in steps of half a semitone. Voices outside that range are not
tracked correctly. To plot F0 against the signal, add 0.0125 s to
`temporal_positions`: they are the start of each 25 ms frame.

If voiced speech is missed, as may happen in strong noise, lower
`hmm_vp`. If noise or pauses get an F0, raise it. Steps of a factor of
10 are reasonable to start with.

## Method

A neural network classifies the subband autocorrelation of each frame as
one of the pitch values or "no pitch" (Lee and Ellis 2012) , and a
Viterbi search finds the best contour. The filters are those of Slaney
(1993) and Glasberg and Moore (1990) . As in the original, very weak
noise is added to the signal. It is always the same, so results are
reproducible, and R's random number state is untouched.

## References

Glasberg BR, Moore BCJ (1990). “Derivation of Auditory Filter Shapes
from Notched-Noise Data.” *Hearing Research*, **47**(1-2), 103–138.
[doi:10.1016/0378-5955(90)90170-T](https://doi.org/10.1016/0378-5955%2890%2990170-T)
.  
  
Lee BS, Ellis DPW (2012). “Noise Robust Pitch Tracking by Subband
Autocorrelation Classification.” In *Interspeech 2012*, 707–710.
[doi:10.21437/Interspeech.2012-221](https://doi.org/10.21437/Interspeech.2012-221)
.  
  
Slaney M (1993). “An Efficient Implementation of the
Patterson-Holdsworth Auditory Filter Bank.” Technical Report 35, Apple
Computer, Perception Group, Advanced Technology Group.

## See also

[`vignette("rsacc")`](https://humlab-speech.github.io/rsacc/articles/rsacc.md).
The packages [worldr](https://humlab-speech.github.io/worldr/), with
other pitch trackers and a vocoder, and
[voxitr](https://humlab-speech.github.io/voxitr/), which measures pitch,
pauses and rhythm from this contour.

## Examples

``` r
# A tone complex at 120 Hz, silent after 0.5 s
fs <- 16000
t <- seq(0, 1, by = 1 / fs)
x <- rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h)) * (t < 0.5)
p <- sacc(x, fs)
plot(p$temporal_positions + 0.0125, ifelse(p$f0 > 0, p$f0, NA),
     xlab = "Time (s)", ylab = "F0 (Hz)")


median(p$f0[p$f0 > 0])
#> [1] 120
mean(p$f0 > 0)  # share of voiced frames
#> [1] 0.5408163
```
