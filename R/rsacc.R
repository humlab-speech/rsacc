#' rsacc: the SAcC pitch tracker with MATLAB-equivalent output
#'
#' Tracks the pitch of speech, also in noisy recordings. [sacc()] takes the
#' samples of a recording and returns F0 and the probability of voicing every 10
#' ms. `vignette("rsacc")` shows how to use it.
#'
#' The package is a C++ port of the MATLAB version of SAcC
#' \insertCite{Lee2012}{rsacc} with the trained network that the Voxit toolbox
#' uses.
#'
#' @references \insertAllCited{}
#' @useDynLib rsacc, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom Rdpack reprompt
#' @keywords internal
"_PACKAGE"

#' Noise-robust pitch tracking with SAcC
#'
#' Finds the pitch contour of a speech recording: F0 every 10 ms, and which frames
#' are voiced. Use it when recordings are noisy, or when you need the pitch that the
#' Voxit toolbox computes.
#'
#' Pass one channel at its original sampling frequency; the signal is resampled to
#' 8 kHz internally. The level of the recording does not matter.
#'
#' F0 is one of 67 values from 60 to about 404 Hz, `60 * 2^((0:66) / 24)`, that is
#' in steps of half a semitone. Voices outside that range are not tracked
#' correctly. To plot F0 against the signal, add 0.0125 s to `temporal_positions`: they
#' are the start of each 25 ms frame.
#'
#' If voiced speech is missed, as may happen in strong noise, lower `hmm_vp`. If noise or
#' pauses get an F0, raise it. Steps of a factor of 10 are reasonable to start with.
#'
#' @section Method:
#' A neural network classifies the subband autocorrelation of each frame as one of the
#' pitch values or "no pitch" \insertCite{Lee2012}{rsacc}, and a Viterbi search finds the
#' best contour. The filters are those of
#' \insertCite{Slaney1993;textual}{rsacc} and \insertCite{Glasberg1990;textual}{rsacc}. As
#' in the original, very weak noise is added to the signal. It is always the same,
#' so results are reproducible, and R's random number state is untouched.
#'
#' @param x Numeric vector with the samples of one channel.
#' @param fs Sampling frequency in Hz, a whole number.
#' @param hmm_vp Prior weight of "no pitch" relative to a pitch value. Lower values
#'   give more voiced frames.
#'
#' @returns A list with one element or column per frame:
#'   \describe{
#'     \item{`temporal_positions`}{Start time of the frame, in seconds.}
#'     \item{`f0`}{F0 in Hz, 0 in unvoiced frames.}
#'     \item{`p_voiced`}{Probability that the frame is voiced, from 0 to 1, before the search
#'       for the best contour. It does not depend on `hmm_vp`.}
#'     \item{`log_posteriors`}{Matrix with 68 rows: the log probability of "no pitch", then of
#'       each pitch value from low to high.}
#'   }
#' @seealso `vignette("rsacc")`. The packages
#'   [worldr](https://humlab-speech.github.io/worldr/), with other pitch trackers and a
#'   vocoder, and [voxitr](https://humlab-speech.github.io/voxitr/), which measures pitch,
#'   pauses and rhythm from this contour.
#' @references \insertAllCited{}
#' @examples
#' # A tone complex at 120 Hz, silent after 0.5 s
#' fs <- 16000
#' t <- seq(0, 1, by = 1 / fs)
#' x <- rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h)) * (t < 0.5)
#' p <- sacc(x, fs)
#' plot(p$temporal_positions + 0.0125, ifelse(p$f0 > 0, p$f0, NA),
#'      xlab = "Time (s)", ylab = "F0 (Hz)")
#'
#' median(p$f0[p$f0 > 0])
#' mean(p$f0 > 0)  # share of voiced frames
#' @export
sacc <- function(x, fs, hmm_vp = 0.1) {
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) < 1L || !is.finite(min(x)) || !is.finite(max(x)))
    stop("`x` must be a numeric vector of finite samples (one channel).", call. = FALSE)
  if (!is.numeric(fs) || length(fs) != 1L || !is.finite(fs) || fs < 1 || fs != round(fs))
    stop("`fs` must be a single whole number above 0.", call. = FALSE)
  if (!is.numeric(hmm_vp) || length(hmm_vp) != 1L || !is.finite(hmm_vp) || hmm_vp <= 0)
    stop("`hmm_vp` must be a single number above 0.", call. = FALSE)
  sacc_cpp(x, fs, model, hmm_vp)
}
