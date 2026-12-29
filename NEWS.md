# rsacc 0.1.0

First version.

* `sacc()` tracks pitch with the subband autocorrelation classifier of Lee and Ellis (2012). Its output is tested for
  equality with the MATLAB code that the Voxit toolbox uses; `QUIRKS.md` lists the exceptions.
* 60 s of speech take about 0.33 s on an Apple M1 Pro.
