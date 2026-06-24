/**
 * Window functions for reducing spectral leakage in FFT analysis.
 * Each function returns a Float64Array of length n.
 */

const TWO_PI = 2 * Math.PI;
const FOUR_PI = 4 * Math.PI;
const SIX_PI = 6 * Math.PI;

/** No windowing — equivalent to a boxcar window. */
export function rectangularWindow(n: number): Float64Array {
  return new Float64Array(n).fill(1);
}

/** Hann (raised-cosine) window. Good general-purpose spectral analysis. */
export function hannWindow(n: number): Float64Array {
  const w = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    w[i] = 0.5 * (1 - Math.cos((TWO_PI * i) / (n - 1)));
  }
  return w;
}

/** Hamming window. Similar to Hann but with slightly different coefficients. */
export function hammingWindow(n: number): Float64Array {
  const w = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    w[i] = 0.54 - 0.46 * Math.cos((TWO_PI * i) / (n - 1));
  }
  return w;
}

/** Blackman window. Excellent sidelobe attenuation (-74 dB). */
export function blackmanWindow(n: number): Float64Array {
  const w = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    w[i] =
      0.42 -
      0.5 * Math.cos((TWO_PI * i) / (n - 1)) +
      0.08 * Math.cos((FOUR_PI * i) / (n - 1));
  }
  return w;
}

/** Bartlett (triangular) window. Linear roll-off. */
export function bartlettWindow(n: number): Float64Array {
  const w = new Float64Array(n);
  const half = (n - 1) / 2;
  for (let i = 0; i < n; i++) {
    w[i] = 1 - Math.abs((i - half) / half);
  }
  return w;
}

/** Nuttall window. -93 dB sidelobes. */
export function nuttallWindow(n: number): Float64Array {
  const w = new Float64Array(n);
  const a0 = 0.355768, a1 = 0.487396, a2 = 0.144232, a3 = 0.012604;
  for (let i = 0; i < n; i++) {
    const t = (TWO_PI * i) / (n - 1);
    w[i] = a0 - a1 * Math.cos(t) + a2 * Math.cos(2 * t) - a3 * Math.cos(3 * t);
  }
  return w;
}

/** Blackman-Harris window. -92 dB sidelobes. */
export function blackmanHarrisWindow(n: number): Float64Array {
  const w = new Float64Array(n);
  const a0 = 0.35875, a1 = 0.48829, a2 = 0.14128, a3 = 0.01168;
  for (let i = 0; i < n; i++) {
    const t = (TWO_PI * i) / (n - 1);
    w[i] = a0 - a1 * Math.cos(t) + a2 * Math.cos(2 * t) - a3 * Math.cos(3 * t);
  }
  return w;
}

/** Flat-top window. Best for amplitude accuracy (gain measurement). */
export function flatTopWindow(n: number): Float64Array {
  const w = new Float64Array(n);
  const a0 = 0.21557895, a1 = 0.41663158, a2 = 0.277263158, a3 = 0.083578947, a4 = 0.006947368;
  for (let i = 0; i < n; i++) {
    const t = (TWO_PI * i) / (n - 1);
    w[i] =
      a0 -
      a1 * Math.cos(t) +
      a2 * Math.cos(2 * t) -
      a3 * Math.cos(3 * t) +
      a4 * Math.cos(4 * t);
  }
  return w;
}

/** Apply a window function to a signal (element-wise multiply). */
export function applyWindow(signal: ArrayLike<number>, window: Float64Array): Float64Array {
  if (signal.length !== window.length) {
    throw new Error(`Signal length (${signal.length}) must equal window length (${window.length})`);
  }
  const out = new Float64Array(signal.length);
  for (let i = 0; i < signal.length; i++) out[i] = signal[i] * window[i];
  return out;
}

/** Coherent gain of a window (mean of coefficients). Used to correct amplitude. */
export function coherentGain(window: Float64Array): number {
  let sum = 0;
  for (const v of window) sum += v;
  return sum / window.length;
}

export type WindowName =
  | "rectangular" | "hann" | "hamming" | "blackman"
  | "bartlett" | "nuttall" | "blackman-harris" | "flat-top";

/** Get a window by name. */
export function getWindow(name: WindowName, n: number): Float64Array {
  switch (name) {
    case "rectangular":    return rectangularWindow(n);
    case "hann":           return hannWindow(n);
    case "hamming":        return hammingWindow(n);
    case "blackman":       return blackmanWindow(n);
    case "bartlett":       return bartlettWindow(n);
    case "nuttall":        return nuttallWindow(n);
    case "blackman-harris":return blackmanHarrisWindow(n);
    case "flat-top":       return flatTopWindow(n);
  }
}
