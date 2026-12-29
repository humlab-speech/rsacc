# Tracking pitch with rsacc

[`sacc()`](https://humlab-speech.github.io/rsacc/reference/sacc.md)
gives F0 and the probability of voicing every 10 ms. This page tracks a
signal whose pitch is known, shows how to read the result, and then
adjusts the tracker to more noise.

## A signal to track

To compare with a known pitch, we make a signal: two stretches of a
harmonic tone with a gliding F0, separated by a pause, in white noise.

``` r

library(rsacc)

fs <- 16000
t <- seq(0, 2, by = 1 / fs)
true_f0 <- 120 + 40 * sin(2 * pi * 0.8 * t)
voiced <- (t > 0.2 & t < 0.9) | (t > 1.2 & t < 1.8)

phase <- 2 * pi * cumsum(true_f0) / fs
voice <- rowSums(sapply(1:20, function(h) sin(h * phase) / h)) * voiced
set.seed(1)
noise <- rnorm(length(t))
x <- voice + 0.3 * noise
```

With a recording of your own, `x` is one channel of it and `fs` its
sampling frequency. For instance, with the package av:

``` r

wav <- av::read_audio_bin("speech.wav", channels = 1)
x <- as.numeric(wav)
fs <- attr(wav, "sample_rate")
```

## Pitch and voicing

``` r

p <- sacc(x, fs)
str(p)
#> List of 4
#>  $ temporal_positions: num [1:198] 0 0.01 0.02 0.03 0.04 0.05 0.06 0.07 0.08 0.09 ...
#>  $ f0                : num [1:198] 0 0 0 0 0 0 0 0 0 0 ...
#>  $ p_voiced          : num [1:198] 0.061 0.0623 0.0297 0.0432 0.134 ...
#>  $ log_posteriors    : num [1:68, 1:198] -0.0629 -9.3501 -9.3071 -9.4268 -9.2548 ...
```

`f0` is 0 in unvoiced frames. Leave those out before you average or
plot, and use the centre of the frames, 12.5 ms after their start, as
time.

``` r

time <- p$temporal_positions + 0.0125
f0 <- ifelse(p$f0 > 0, p$f0, NA)

par(mfrow = c(2, 1), mar = c(4, 4, 1, 1))
plot(t, ifelse(voiced, true_f0, NA), type = "l", col = "grey60", lwd = 4,
     xlab = "", ylab = "F0 (Hz)", ylim = c(70, 170))
points(time, f0, pch = 16, cex = 0.6)
legend("bottomleft", c("true", "sacc()"), col = c("grey60", "black"), lwd = c(4, NA), pch = c(NA, 16), bty = "n")
plot(time, p$p_voiced, type = "l", xlab = "Time (s)", ylab = "p_voiced", xlim = range(t), ylim = 0:1)
```

![Two panels. Above, estimated F0 follows the known F0 in both voiced
stretches. Below, the probability of voicing is high in the same
stretches and low between them.](rsacc_files/figure-html/plot-1.png)

The steps in the contour are those of the tracker: F0 is one of 67
values, half a semitone apart, from 60 to 404 Hz.

``` r

is_voiced <- p$f0 > 0
mean(is_voiced)                                      # share of voiced frames
#> [1] 0.6515152
median(p$f0[is_voiced])                              # Hz
#> [1] 146.89
12 * log2(max(p$f0[is_voiced]) / min(p$f0[is_voiced]))  # range in semitones
#> [1] 10.99988
```

`p_voiced` is the opinion of the network about each frame on its own.
The voicing in `f0` also takes the neighbouring frames into account, so
the two can disagree.

## Adjusting voicing to the recording

`hmm_vp` is the weight of “no pitch” against a pitch value. Lower it if
voiced speech is missed, raise it if pauses get an F0. Here is the share
of voiced frames at three noise levels. The true share is 0.65.

``` r

levels <- c(low = 0.3, medium = 1, high = 2)
weights <- c(0.001, 0.01, 0.03, 0.1, 1)
share <- sapply(levels, function(l) {
  sapply(weights, function(w) mean(sacc(voice + l * noise, fs, hmm_vp = w)$f0 > 0))
})
rownames(share) <- weights
round(share, 2)
#>        low medium high
#> 0.001 1.00   1.00 1.00
#> 0.01  0.92   0.92 0.92
#> 0.03  0.69   0.68 0.68
#> 0.1   0.65   0.65 0.00
#> 1     0.47   0.00 0.00
```

The default of 0.1 is right for the first two. In the strongest noise it
finds no voicing at all, although the pitch can still be found with a
lower weight:

``` r

q <- sacc(voice + 2 * noise, fs, hmm_vp = 0.03)

par(mar = c(4, 4, 1, 1))
plot(t, ifelse(voiced, true_f0, NA), type = "l", col = "grey60", lwd = 4,
     xlab = "Time (s)", ylab = "F0 (Hz)", ylim = c(70, 170))
points(q$temporal_positions + 0.0125, ifelse(q$f0 > 0, q$f0, NA), pch = 16, cex = 0.6)
legend("bottomleft", c("true", "sacc(hmm_vp = 0.03)"), col = c("grey60", "black"), lwd = c(4, NA), pch = c(NA, 16), bty = "n")
```

![Estimated F0 in strong noise with a lower weight of no pitch. It
follows the known F0 where there is voice, and a few unvoiced frames
near the end get an F0 too.](rsacc_files/figure-html/noisy-1.png)

The few points outside the voiced stretches are the price of the lower
weight. Choose it on a few recordings whose voicing you have checked by
eye, and then use the same one for all recordings in a study. `p_voiced`
does not depend on it.

## Next steps

- [voxitr](https://humlab-speech.github.io/voxitr/) computes measures of
  pitch, pauses and rhythm from this contour.
- [worldr](https://humlab-speech.github.io/worldr/) has the pitch
  trackers Harvest and DIO, whose F0 is continuous rather than in steps,
  and can resynthesise speech with another pitch.
