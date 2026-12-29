# rsacc: the SAcC pitch tracker with MATLAB-equivalent output

Tracks the pitch of speech, also in noisy recordings.
[`sacc()`](https://humlab-speech.github.io/rsacc/reference/sacc.md)
takes the samples of a recording and returns F0 and the probability of
voicing every 10 ms.
[`vignette("rsacc")`](https://humlab-speech.github.io/rsacc/articles/rsacc.md)
shows how to use it.

## Details

The package is a C++ port of the MATLAB version of SAcC (Lee and Ellis
2012) with the trained network that the Voxit toolbox uses.

## References

Lee BS, Ellis DPW (2012). “Noise Robust Pitch Tracking by Subband
Autocorrelation Classification.” In *Interspeech 2012*, 707–710.
[doi:10.21437/Interspeech.2012-221](https://doi.org/10.21437/Interspeech.2012-221)
.

## See also

Useful links:

- <https://humlab-speech.github.io/rsacc/>

- <https://github.com/humlab-speech/rsacc>

- Report bugs at <https://github.com/humlab-speech/rsacc/issues>

## Author

**Maintainer**: Fredrik Nylén <fredrik.nylen@umu.se>
([ORCID](https://orcid.org/0000-0003-3373-0934))

Authors:

- Fredrik Nylén <fredrik.nylen@umu.se>
  ([ORCID](https://orcid.org/0000-0003-3373-0934))

Other contributors:

- Byung Suk Lee (Author of the MATLAB implementation of SAcC that this
  package ports) \[contributor, copyright holder\]

- Daniel P. W. Ellis (Author of the MATLAB implementation of SAcC that
  this package ports) \[contributor, copyright holder\]
