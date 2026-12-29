# rsacc

A C++ port of the SAcC pitch tracker as used by Voxit, tested for equal output.

```r
library(rsacc)
p <- sacc(x, fs)
plot(p$temporal_positions, p$f0)
```

60 s of speech at 8 kHz takes 1.0 s, against 2.0 s in MATLAB (Apple silicon Mac).

`QUIRKS.md` lists what differs from the MATLAB code and which oddities are kept.

The tests compare with stored MATLAB output. `tools/matlab/run.sh` makes it anew; it needs MATLAB with the Signal
Processing and Statistics toolboxes, and a checkout of Voxit.
