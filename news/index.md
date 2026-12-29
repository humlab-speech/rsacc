# Changelog

## rsacc 0.1.0

First version.

- [`sacc()`](https://humlab-speech.github.io/rsacc/reference/sacc.md)
  tracks pitch with the subband autocorrelation classifier of Lee and
  Ellis (2012). Its output is tested for equality with the MATLAB code
  that the Voxit toolbox uses; `QUIRKS.md` lists the exceptions.
- The guide
  [`vignette("rsacc")`](https://humlab-speech.github.io/rsacc/articles/rsacc.md)
  tracks a signal with known pitch and adjusts the tracker to noise.
- 60 s of speech take about 0.33 s on an Apple M1 Pro.
- Long recordings need less memory. 10 minutes at 48 kHz now add about
  0.12 GB to the size of the signal instead of 0.46 GB.
