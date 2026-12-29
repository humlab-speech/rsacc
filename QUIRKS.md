# Differences from the MATLAB code, and oddities kept

## Kept, because the output must be the same

- A dither of 1e-6 standard deviations is added to the signal, always
  from the same seed. In digital silence it is all there is, so there
  even the last bit of `std(x)` matters. `src/sacc.cpp` therefore adds
  in the order in which [`sum()`](https://rdrr.io/r/base/sum.html) adds
  in MATLAB R2025b on one thread. With more threads MATLAB’s last bits
  depend on the number of cores.
- Long signals are processed in blocks of 5 s, and the filters start
  afresh in each.
- The autocorrelation is a running total, whose rounding residue shows
  in quiet frames.
- In the Viterbi search the prior counts twice in the first frame,
  transitions between candidates are normalised over the state they come
  from, and probabilities are standardised in each frame.
- The `times` of a frame are those of its start, not of its centre.

## Precision

Each gammatone filter has four coinciding pole pairs near the unit
circle, multiplied out to one 8th-order polynomial. That form is
ill-conditioned: a change in the last bit of a coefficient or of the
signal gives 1e-6 or more in the probabilities, and up to 1e-1 in
digital silence. An equal result therefore needs equal bits all the way
to the filters:

- The filter coefficients are those that MATLAB computes, stored in
  `R/sysdata.rda`.
- So are the low-pass filters of `resample()`, because the last bits of
  [`sin()`](https://rdrr.io/r/base/Trig.html) and `besseli()` differ
  between libraries. They depend on the ratio to 8 kHz only. All ratios
  p/q up to 64 are there, and those of 7350, 11025, 14700, 18900, 22050,
  37800, 44100, 88200 and 176400 Hz. With them the resampled signal
  equals MATLAB’s bit by bit.
- Probabilities then agree with MATLAB to about 1e-15, in the tests at
  14 sampling frequencies from 7350 to 96000 Hz.
- At other rates, such as 44056 Hz, the resampling filter is computed
  here. Probabilities then agree to about 1e-5, or 1e-3 when the rate is
  below 8 kHz. F0 and voicing were still identical in the tests.

MATLAB itself is not that reproducible. From 89 000 samples at 8 kHz (11
s) [`sum()`](https://rdrr.io/r/base/sum.html) uses several threads, and
the last bit of `std(x)` depends on the number of cores. In a recording
of 60 s this changed one frame of digital silence by 8e-4 and nothing
else. The reference is MATLAB R2025b on Apple silicon with one thread.
Compiling `autocorr.c` with or without fused multiply-add gave the same
results.

## Not ported

Training, the SRI and Babel file formats, and other configurations than
the one of Voxit.
