#' rsacc: the SAcC pitch tracker with MATLAB-equivalent output
#'
#' A C++ port of the MATLAB version of SAcC, the subband autocorrelation
#' classification pitch tracker \insertCite{Lee2012}{rsacc}, with the trained
#' network that Voxit uses. See [sacc()].
#'
#' @references \insertAllCited{}
#' @useDynLib rsacc, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @importFrom Rdpack reprompt
#' @keywords internal
"_PACKAGE"

#' Noise-robust pitch tracking with SAcC
#'
#' Estimates F0 by subband autocorrelation classification
#' \insertCite{Lee2012}{rsacc}. The signal is resampled to 8 kHz and split by a
#' bank of 24 gammatone-like filters \insertCite{Slaney1993}{rsacc} with
#' bandwidths after \insertCite{Glasberg1990;textual}{rsacc}. The normalised
#' autocorrelation of each band is reduced to 10 principal components, a neural
#' network turns the components into probabilities of 67 pitch candidates and
#' of "no pitch", and a Viterbi search finds the best pitch contour.
#'
#' F0 takes one of 67 values from 60 to about 404 Hz, 24 to the octave. Frames
#' are 10 ms apart and cover 25 ms of signal.
#'
#' As in the original, a very weak dither is added to the signal. It comes from
#' a generator with a fixed seed, so results are reproducible and R's random
#' number state is untouched.
#'
#' @param x Numeric vector with the samples of one channel.
#' @param fs Sampling frequency in Hz, a whole number.
#' @param hmm_vp Prior weight of the "no pitch" state relative to a pitch
#'   candidate. Lower values give more voiced frames.
#'
#' @returns A list:
#'   \describe{
#'     \item{`temporal_positions`}{Start time of each frame, in seconds.}
#'     \item{`f0`}{F0 in Hz, 0 in unvoiced frames.}
#'     \item{`p_voiced`}{Probability of voicing according to the network.}
#'     \item{`log_posteriors`}{Matrix of the log probability of each state (rows;
#'       "no pitch" first, then the candidates in rising order) in each frame
#'       (columns).}
#'   }
#' @references \insertAllCited{}
#' @examples
#' fs <- 16000
#' t <- seq(0, 0.5, by = 1 / fs)
#' x <- rowSums(sapply(1:10, function(h) sin(2 * pi * 120 * h * t) / h))
#' p <- sacc(x, fs)
#' median(p$f0[p$f0 > 0])
#' @export
sacc <- function(x, fs, hmm_vp = 0.1) {
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) < 1L || !all(is.finite(x)))
    stop("`x` must be a numeric vector of finite samples (one channel).", call. = FALSE)
  if (!is.numeric(fs) || length(fs) != 1L || !is.finite(fs) || fs < 1 || fs != round(fs))
    stop("`fs` must be a single whole number above 0.", call. = FALSE)
  if (!is.numeric(hmm_vp) || length(hmm_vp) != 1L || !is.finite(hmm_vp) || hmm_vp <= 0)
    stop("`hmm_vp` must be a single number above 0.", call. = FALSE)
  sacc_cpp(x, fs, model, hmm_vp)
}
