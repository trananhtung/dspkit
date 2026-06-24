import { ComplexArray } from "./fft.js";

/** Magnitude (amplitude) spectrum: |X[k]| = sqrt(re² + im²). */
export function magnitude(c: ComplexArray): Float64Array {
  const out = new Float64Array(c.length);
  for (let i = 0; i < c.length; i++) {
    out[i] = Math.sqrt(c.re[i] * c.re[i] + c.im[i] * c.im[i]);
  }
  return out;
}

/** Power spectrum: |X[k]|². */
export function powerSpectrum(c: ComplexArray): Float64Array {
  const out = new Float64Array(c.length);
  for (let i = 0; i < c.length; i++) {
    out[i] = c.re[i] * c.re[i] + c.im[i] * c.im[i];
  }
  return out;
}

/** Phase spectrum: atan2(im, re), in radians. */
export function phase(c: ComplexArray): Float64Array {
  const out = new Float64Array(c.length);
  for (let i = 0; i < c.length; i++) {
    out[i] = Math.atan2(c.im[i], c.re[i]);
  }
  return out;
}

/**
 * One-sided magnitude spectrum for a real-valued input signal.
 * Returns the first n/2 + 1 bins, with all but DC and Nyquist doubled.
 * Bins map to frequencies: bin k → k * sampleRate / n.
 */
export function magnitudeSpectrum(c: ComplexArray, sampleRate?: number): { magnitude: Float64Array; frequencies: Float64Array } {
  const n = c.length;
  const half = Math.floor(n / 2) + 1;
  const mag = new Float64Array(half);
  const freqs = new Float64Array(half);

  const scale = 2 / n;
  for (let k = 0; k < half; k++) {
    const m = Math.sqrt(c.re[k] * c.re[k] + c.im[k] * c.im[k]);
    // DC and Nyquist are not doubled
    mag[k] = (k === 0 || k === n / 2) ? m / n : m * scale;
    freqs[k] = sampleRate != null ? (k * sampleRate) / n : k;
  }

  return { magnitude: mag, frequencies: freqs };
}

/**
 * Find the dominant frequency in the spectrum.
 * @param mag  One-sided magnitude array (from magnitudeSpectrum)
 * @param freqs Frequency array (from magnitudeSpectrum)
 */
export function dominantFrequency(mag: Float64Array, freqs: Float64Array): number {
  let maxIdx = 0;
  for (let i = 1; i < mag.length; i++) {
    if (mag[i] > mag[maxIdx]) maxIdx = i;
  }
  return freqs[maxIdx];
}

/** Root-mean-square energy of a signal. */
export function rms(signal: ArrayLike<number>): number {
  let sum = 0;
  for (let i = 0; i < signal.length; i++) sum += signal[i] * signal[i];
  return Math.sqrt(sum / signal.length);
}

/** Peak (maximum absolute value) of a signal. */
export function peak(signal: ArrayLike<number>): number {
  let max = 0;
  for (let i = 0; i < signal.length; i++) {
    const a = Math.abs(signal[i]);
    if (a > max) max = a;
  }
  return max;
}

/** Peak-to-RMS ratio (crest factor). */
export function crestFactor(signal: ArrayLike<number>): number {
  const r = rms(signal);
  return r === 0 ? 0 : peak(signal) / r;
}
