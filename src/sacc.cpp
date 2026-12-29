// Port of the SAcC pitch tracker (subband autocorrelation classification), B. S. Lee and D. P. W. Ellis:
// SAcC_main.m, SAcC_pitchtrack.m, cal_ac.m, dithering.m, filterbank.m, autocorrelogram.m, autocorr.c,
// mlp_fwd.m, normalise.m, tracking_pitch_candidates.m and pitch2freq.m

// No fused multiply-add: the 8th-order filters are ill-conditioned, and fusing changes their output.
// Pragmas because CRAN rejects -ffp-contract=off in Makevars.
#if defined(__clang__)
#pragma clang fp contract(off)
#elif defined(__GNUC__)
#pragma GCC optimize("O3", "fp-contract=off")
#endif
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <string>
#include <vector>

namespace {
using Vec = std::vector<double>;
const double kPi = 3.141592653589793;

const int kWin = 200, kHop = 80, kMargin = 320;   // 25 ms, 10 ms and 40 ms at 8 kHz
const int kBlock = 40000, kBuffer = 800;          // 5 s blocks with 100 ms on either side
const int kBlockFrames = 500;

double bessel_i0(double x) {
  double term = 1, sum = 1;
  for (int k = 1; k < 200 && term > sum * 1e-18; ++k) {
    term *= (x / (2 * k)) * (x / (2 * k));
    sum += term;
  }
  return sum;
}

// MATLAB's sum() on one thread: four interleaved accumulators, in blocks of 4096 from 89000 values. The order
// matters because the last bit of std(x) scales the dither, which is all there is in digital silence.
template <class F> double sum4(size_t n, F value) {
  const size_t block = n < 89000 ? n : 4096;
  double total = 0;
  for (size_t from = 0; from < n; from += block) {
    double a[4] = {};
    for (size_t i = from; i < std::min(n, from + block); ++i) a[(i - from) % 4] += value(i);
    total += a[0] + a[1] + a[2] + a[3];
  }
  return total;
}

// MATLAB's resample(x, p, q): Kaiser-windowed ideal low-pass filter, n = 10, beta = 5. The filter depends on
// m = max(p, q). `stored` holds MATLAB's own for common m, the sum and then from the centre outwards, because the last bits of
// sin() and besseli() differ between libraries and SAcC amplifies them. Others are computed here.
Vec resample(const Rcpp::NumericVector& signal, long p, long q, const Rcpp::List& stored) {
  const long g = std::gcd(p, q);
  p /= g;
  q /= g;
  const double* x = signal.begin();   // recordings are long, so they are not copied
  const long n = long(signal.size());
  if (p == 1 && q == 1) return Vec(x, x + n);
  const long m = std::max(p, q), half = 10 * m, len = 2 * half + 1;
  const double cut = 0.5 / m;
  Vec h(len);
  const std::string name = "filter" + std::to_string(m);
  const bool found = stored.containsElementNamed(name.c_str());
  const Rcpp::NumericVector f = found ? Rcpp::as<Rcpp::NumericVector>(stored[name]) : Rcpp::NumericVector(0);
  for (long k = 0; k <= half; ++k) {
    if (found) {
      h[half - k] = h[half + k] = f[k + 1];
      continue;
    }
    const double w = bessel_i0(5 * std::sqrt(1 - 4.0 * k * k / (double(len - 1) * (len - 1)))) / bessel_i0(5);
    const double arg = kPi * (2.0 * k * cut);
    h[half - k] = h[half + k] = w * (k ? 4 * (cut * (std::sin(arg) / arg)) / 2 : 2 * cut);
  }
  const double sum = found ? f[0] : sum4(h.size(), [&](size_t i) { return h[i]; });
  for (double& v : h) v = double(p) * v / sum;

  const long lead = q - half % q, delay = (half + lead) / q, taps = lead + len;
  Vec y((n * p + q - 1) / q);
  for (long i = 0; i < long(y.size()); ++i) {
    const long t = (i + delay) * q;   // position in the upsampled signal
    const long first = t - taps + 1 > 0 ? (t - taps + p) / p : 0, last = std::min(t / p, n - 1);
    double s = 0;
    for (long k = last; k >= first; --k) {   // newest first, as MATLAB's upfirdn
      const long j = t - k * p - lead;
      if (j >= 0) s += h[j] * x[k];
    }
    y[i] = s;
  }
  return y;
}

// x + 1e-6 * std(x) * (rand + rand - 1), with rand as after rng('default')
void dither(Vec& x) {
  std::mt19937 g(5489u);
  auto uniform = [&g]() {
    for (;;) {
      const double a = double(g() >> 5), b = double(g() >> 6), u = (a * 67108864.0 + b) / 9007199254740992.0;
      if (u > 0) return u;
    }
  };
  const size_t n = x.size();
  Vec d(n);
  for (double& v : d) v = uniform();
  for (double& v : d) v = v + uniform() - 1;
  const double mean = sum4(n, [&](size_t i) { return x[i]; }) / n;
  const double ss = sum4(n, [&](size_t i) { return (x[i] - mean) * (x[i] - mean); });
  const double sd = n > 1 ? std::sqrt(ss / (n - 1)) : 0;
  for (size_t i = 0; i < n; ++i) x[i] += 1e-6 * sd * d[i];
}

// y[o] = sum of x[i] * w[i, o] over i. The sums of W outputs advance together, each in the order of i, so the
// result has the bits of one loop per output, but the loop vectorises.
template <int W> struct Dense {
  int in, out;
  Vec w;   // panels of W outputs, the last one padded with zeros
  Dense(const double* m, int in_, int out_) : in(in_), out(out_), w(size_t(in_) * ((out_ + W - 1) / W * W), 0.0) {
    for (int o = 0; o < out; ++o)
      for (int i = 0; i < in; ++i) w[size_t(o / W) * W * in + size_t(i) * W + o % W] = m[size_t(o) * in + i];
  }
  void operator()(const double* x, double* y) const {
    for (int o = 0; o < out; o += W) {
      const double* p = &w[size_t(o) * in];
      double s[W] = {};
      for (int i = 0; i < in; ++i, p += W)
        for (int k = 0; k < W; ++k) s[k] += x[i] * p[k];
      std::copy(s, s + std::min(W, out - o), y + o);
    }
  }
};

const int kLags = 200, kDims = 10;

struct Model {
  Rcpp::NumericMatrix b, a, mapping, ih, ho;
  Rcpp::NumericVector delay, hb, ob, ofs, sca, freqs;
  int channels, inputs, hidden, states;
  std::vector<Dense<kDims>> pca;   // one for each channel
  Dense<20> to_hidden, to_states;
  explicit Model(const Rcpp::List& m)
      : b(Rcpp::as<Rcpp::NumericMatrix>(m["b"])), a(Rcpp::as<Rcpp::NumericMatrix>(m["a"])),
        mapping(Rcpp::as<Rcpp::NumericMatrix>(m["mapping"])), ih(Rcpp::as<Rcpp::NumericMatrix>(m["ih"])),
        ho(Rcpp::as<Rcpp::NumericMatrix>(m["ho"])), delay(m["delay"]), hb(m["hb"]), ob(m["ob"]), ofs(m["ofs"]),
        sca(m["sca"]), freqs(m["freqs"]), channels(b.nrow()), inputs(ih.nrow()), hidden(ih.ncol()),
        states(ho.ncol()), to_hidden(ih.begin(), inputs, hidden), to_states(ho.begin(), hidden, states) {
    if (mapping.nrow() != kLags || mapping.ncol() != channels * kDims) Rcpp::stop("unexpected model");
    for (int ch = 0; ch < channels; ++ch) pca.emplace_back(&mapping(0, ch * kDims), kLags, kDims);
  }
};

int frame_count(long n) { return 1 + int(std::max(0L, n >= kWin ? (n - kWin) / kHop : 0L)); }

// One channel of the filterbank: 8th-order filter (direct form II transposed), delay removed, rectified
void filter_channel(const Model& m, int ch, const double* x, long n, Vec& out) {
  const int shift = int(std::round(m.delay[ch]));
  double b[9] = {}, a[9] = {}, z[9] = {};
  for (int k = 0; k < 9; ++k) {
    b[k] = k < m.b.ncol() ? m.b(ch, k) : 0.0;
    a[k] = m.a(ch, k);
  }
  out.assign(n + kMargin, 0.0);
  for (long i = 0; i < n + kMargin + shift; ++i) {
    const double in = i < n ? x[i] : 0.0, y = b[0] * in + z[0];
    for (int k = 1; k < 9; ++k) z[k - 1] = b[k] * in + z[k] - a[k] * y;   // z[8] stays 0
    if (i >= shift) out[i - shift] = y > 0 ? y : 0.0;
  }
}

// s[e] = sum of x[j] * x[j + e] over j < len, for all lags e. x is rectified: the terms of its zeros are 0.
void lag_products(const double* x, int len, double* s) {
  const int W = 20;
  int at[kHop], n = 0;
  for (int j = 0; j < len; ++j) {
    at[n] = j;
    n += x[j] != 0;
  }
  for (int e = 0; e < kLags; e += W) {
    double sum[W] = {};
    for (int i = 0; i < n; ++i) {
      const double v = x[at[i]], *q = x + at[i] + e;
      for (int k = 0; k < W; ++k) sum[k] += q[k] * v;
    }
    std::copy(sum, sum + W, s + e);
  }
}

// s[e] = sum of sq[j + e] over j < len, for the lags from `from`
void lag_energies(const double* sq, int len, int from, double* s) {
  const int W = 20;
  for (int e = from; e < kLags; e += W) {
    double sum[W] = {};
    for (int j = 0; j < len; ++j)
      for (int k = 0; k < W; ++k) sum[k] += sq[j + e + k];
    std::copy(sum, sum + W, s + e);
  }
}

// Normalised autocorrelation of each frame, projected on the principal components of the channel.
// Sums run in the order of autocorr.c (blocks of 40 samples, running totals), because the residue that
// running totals leave behind in quiet frames is part of the output. All lags are advanced together.
void autocorr_pca(const Model& m, int ch, const Vec& x, Vec& sq, int frames, double* features, int stride) {
  const int hist = 3, half = kHop / 2;   // 200 = 80 + 80 + 40
  double s1[kLags], s2[kLags], z1[kLags] = {}, z2[kLags] = {}, h1[hist][kLags], h2[hist][kLags], c[kLags];
  sq.resize(x.size());
  for (size_t i = 0; i < x.size(); ++i) sq[i] = x[i] * x[i];
  long at = 0;
  auto sums = [&](int len, bool first) {
    lag_products(&x[at], len, s1);
    // the energy of a block at lag e is that of the previous block at lag e + 40
    if (!first) std::copy(s2 + half, s2 + kLags, s2);
    lag_energies(&sq[at], len, first ? 0 : kLags - half, s2);
    at += len;
  };
  auto store = [&](int slot, bool add) {
    double *a = h1[slot], *b = h2[slot];
    for (int e = 0; e < kLags; ++e) {
      a[e] = add ? a[e] + s1[e] : s1[e];
      b[e] = add ? b[e] + s2[e] : s2[e];
      z1[e] += s1[e];
      z2[e] += s2[e];
    }
  };
  int slot = hist - 1;
  for (int f = 0; f < frames; ++f) {
    if (f == 0) {
      for (int b = 0; b < hist - 1; ++b) {
        sums(kHop, true);
        store(b, false);
      }
      sums(half, true);
      store(slot, false);
    } else {
      sums(half, false);
      store(slot, true);
      slot = (slot + 1) % hist;
      sums(half, false);
      double *a = h1[slot], *b = h2[slot];
      for (int e = 0; e < kLags; ++e) {
        z1[e] += s1[e] - a[e];
        z2[e] += s2[e] - b[e];
        a[e] = s1[e];
        b[e] = s2[e];
      }
    }
    for (int e = 0; e < kLags; ++e) {
      const double scale = std::sqrt(z1[0] * z2[e]);
      c[e] = z1[e] / (scale == 0 ? 1.0 : scale);
    }
    if (std::any_of(c, c + kLags, [](double v) { return std::isnan(v); })) std::fill(c, c + kLags, 0.0);
    double p[kDims];
    m.pca[ch](c, p);
    for (int k = 0; k < kDims; ++k) features[size_t(f) * stride + ch + size_t(k) * m.channels] = p[k];
  }
}

// Class probabilities of one frame: one hidden sigmoid layer and a softmax
void classify(const Model& m, const double* in, Vec& input, Vec& hidden, double* p) {
  for (int i = 0; i < m.inputs; ++i) input[i] = (in[i] - m.ofs[i]) * m.sca[i];
  m.to_hidden(input.data(), hidden.data());
  for (int h = 0; h < m.hidden; ++h) hidden[h] = 1 / (1 + std::exp(-(hidden[h] + m.hb[h])));
  m.to_states(hidden.data(), p);
  double total = 0;
  for (int o = 0; o < m.states; ++o) total += p[o] = std::exp(p[o] + m.ob[o]);
  for (int o = 0; o < m.states; ++o) p[o] /= total;
}

// Class probabilities, states x frames
void probabilities(const Model& m, const Vec& x, Rcpp::NumericMatrix& p) {
  const long n = long(x.size());
  const int frames = p.ncol();
  Vec input(m.inputs), hidden(m.hidden), part, y, sq;
  if (n < kWin) {
    part.assign(m.inputs, 0.0);
    for (int f = 0; f < frames; ++f) classify(m, part.data(), input, hidden, &p(0, f));
    return;
  }
  const int blocks = int(std::max(1L, (n + kBlock - 1) / kBlock - 1));
  for (int b = 0; b < blocks; ++b) {
    Rcpp::checkUserInterrupt();
    const long from = long(b) * kBlock - (b ? kBuffer : 0);
    const long to = b == blocks - 1 ? n : std::min(n, long(b + 1) * kBlock + kBuffer);
    const int count = frame_count(to - from);
    part.resize(size_t(count) * m.inputs);
    for (int ch = 0; ch < m.channels; ++ch) {
      filter_channel(m, ch, &x[from], to - from, y);
      autocorr_pca(m, ch, y, sq, count, part.data(), m.inputs);
    }
    const int skip = b ? 10 : 0, keep = b == blocks - 1 ? count - skip : count - skip - 8;
    const long at = long(b) * kBlockFrames;
    const int fit = int(std::min<long>(keep, frames - at));
    for (int f = 0; f < fit; ++f) classify(m, &part[size_t(skip + f) * m.inputs], input, hidden, &p(0, at + f));
  }
}

// Best state sequence. State 0 is "no pitch". `lp` holds log probabilities, states x frames.
std::vector<int> viterbi(const Rcpp::NumericMatrix& lp, double vp) {
  const int Q = lp.nrow(), T = lp.ncol(), n = Q - 1;
  const double uv = 0.1, vu = 0.1 * 0.1;
  std::vector<Vec> trans(Q, Vec(Q));        // trans[to][from]
  for (int from = 0; from < Q; ++from) trans[0][from] = from ? std::log(vu) : std::log(1 - uv);
  for (int to = 1; to < Q; ++to) {
    trans[to][0] = std::log(uv);
    double sum = 0;                         // normalised over `from`, as in the original
    for (int j = 1; j < Q; ++j) sum += std::exp(-std::abs(double(j - to)) / 3) + std::exp(-10.0);
    for (int j = 1; j < Q; ++j)
      trans[to][j] = std::log(1 - vu) / n + std::log((std::exp(-std::abs(double(j - to)) / 3) + std::exp(-10.0)) / sum);
  }
  Vec delta(Q), next(Q);
  std::vector<int> psi(size_t(Q) * T, 0), path(T);
  auto first_max = [](const Vec& v) { return int(std::max_element(v.begin(), v.end()) - v.begin()); };
  for (int t = 0; t < T; ++t) {
    double mean = 0, ss = 0;                // zero mean and unit variance per frame
    for (int q = 0; q < Q; ++q) mean += lp(q, t);
    mean /= Q;
    for (int q = 0; q < Q; ++q) ss += (lp(q, t) - mean) * (lp(q, t) - mean);
    double sd = std::sqrt(ss / (Q - 1));
    if (sd == 0) sd = 1;
    double level = 0;
    for (int q = 0; q < Q; ++q) {
      const double prior = q ? 0.0 : std::log(vp), obs = (lp(q, t) - mean) / sd + prior;
      double best = prior;                  // the prior also enters twice at the first frame
      if (t) {
        best = -INFINITY;
        for (int k = 0; k < Q; ++k) {
          const double v = delta[k] + trans[q][k];
          if (v > best) { best = v; psi[size_t(t) * Q + q] = k; }
        }
      }
      next[q] = best + obs;
      level += next[q];
    }
    level /= Q;
    for (int q = 0; q < Q; ++q) delta[q] = next[q] - level;
  }
  path[T - 1] = first_max(delta);
  for (int t = T - 1; t > 0; --t) path[t - 1] = psi[size_t(t) * Q + path[t]];
  return path;
}
}  // namespace

// [[Rcpp::export]]
std::vector<double> resample_cpp(const Rcpp::NumericVector& x, int p, int q, const Rcpp::List& model) {
  return resample(x, p, q, model);
}

// [[Rcpp::export]]
Rcpp::List sacc_cpp(const Rcpp::NumericVector& signal, int fs, const Rcpp::List& model, double hmm_vp) {
  const Model m(model);
  Vec x = resample(signal, 8000, fs, model);
  dither(x);
  const int frames = frame_count(long(x.size()));
  Rcpp::NumericMatrix lp(m.states, frames);
  probabilities(m, x, lp);
  Rcpp::NumericVector t(frames), f0(frames), voiced(frames);
  for (int f = 0; f < frames; ++f) {
    double* p = &lp(0, f);
    voiced[f] = 1 - p[0];
    for (int o = 0; o < m.states; ++o) p[o] = std::log(p[o]);
    t[f] = f * 0.01;
  }
  const std::vector<int> path = viterbi(lp, hmm_vp);
  for (int f = 0; f < frames; ++f) f0[f] = path[f] ? m.freqs[path[f] - 1] : 0.0;
  return Rcpp::List::create(Rcpp::Named("temporal_positions") = t, Rcpp::Named("f0") = f0,
                            Rcpp::Named("p_voiced") = voiced, Rcpp::Named("log_posteriors") = lp);
}
