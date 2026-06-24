import { hannWindow } from "./windows.js";

/**
 * Normalized sinc function: sinc(x) = sin(πx) / (πx).
 * sinc(0) = 1 by L'Hôpital.
 */
function sinc(x: number): number {
  if (x === 0) return 1;
  const px = Math.PI * x;
  return Math.sin(px) / px;
}

/**
 * Design a lowpass FIR filter using the windowed-sinc method.
 *
 * @param cutoff Normalized cutoff frequency in (0, 0.5). e.g. cutoff=0.1 means fc = 0.1 * sampleRate.
 * @param order  Filter order (must be even for linear phase). Higher = sharper roll-off.
 * @param window Window coefficients of length order+1. Defaults to Hann.
 * @returns FIR filter coefficients of length order+1.
 */
export function lowpassFilter(
  cutoff: number,
  order: number,
  window?: Float64Array,
): Float64Array {
  if (cutoff <= 0 || cutoff >= 0.5) throw new Error("cutoff must be in (0, 0.5)");
  if (order < 1 || order % 2 !== 0) throw new Error("order must be a positive even integer");
  const n = order + 1;
  const w = window ?? hannWindow(n);
  const h = new Float64Array(n);
  const mid = order / 2;
  for (let i = 0; i < n; i++) {
    h[i] = 2 * cutoff * sinc(2 * cutoff * (i - mid)) * w[i];
  }
  return h;
}

/**
 * Design a highpass FIR filter using spectral inversion of a lowpass.
 * @param cutoff Normalized cutoff frequency in (0, 0.5).
 * @param order  Filter order (must be even).
 */
export function highpassFilter(
  cutoff: number,
  order: number,
  window?: Float64Array,
): Float64Array {
  const lp = lowpassFilter(cutoff, order, window);
  const hp = lp.map((v) => -v);
  hp[order / 2] += 1; // spectral inversion: h_hp = delta - h_lp
  return hp;
}

/**
 * Design a bandpass FIR filter.
 * @param lo Lower normalized cutoff (0, 0.5).
 * @param hi Upper normalized cutoff (lo, 0.5).
 * @param order Filter order (must be even).
 */
export function bandpassFilter(
  lo: number,
  hi: number,
  order: number,
  window?: Float64Array,
): Float64Array {
  if (lo >= hi) throw new Error("lo must be less than hi");
  const w = window ?? hannWindow(order + 1);
  const lpHi = lowpassFilter(hi, order, w);
  const lpLo = lowpassFilter(lo, order, w);
  const bp = new Float64Array(order + 1);
  for (let i = 0; i <= order; i++) bp[i] = lpHi[i] - lpLo[i];
  return bp;
}

/**
 * Design a bandstop (notch) FIR filter.
 * @param lo Lower normalized cutoff (0, 0.5).
 * @param hi Upper normalized cutoff (lo, 0.5).
 * @param order Filter order (must be even).
 */
export function bandstopFilter(
  lo: number,
  hi: number,
  order: number,
  window?: Float64Array,
): Float64Array {
  const bp = bandpassFilter(lo, hi, order, window);
  const bs = bp.map((v) => -v);
  bs[order / 2] += 1; // spectral inversion
  return bs;
}

/**
 * Apply a FIR filter to a signal (direct-form convolution).
 * Output length = signal.length (causal, zero-padded input).
 */
export function applyFilter(
  signal: ArrayLike<number>,
  coeffs: ArrayLike<number>,
): Float64Array {
  const out = new Float64Array(signal.length);
  const m = coeffs.length;
  for (let i = 0; i < signal.length; i++) {
    let sum = 0;
    for (let j = 0; j < m; j++) {
      const si = i - j;
      if (si >= 0) sum += signal[si] * coeffs[j];
    }
    out[i] = sum;
  }
  return out;
}

/**
 * Direct linear convolution of two arrays.
 * Output length = a.length + b.length - 1.
 */
export function convolve(a: ArrayLike<number>, b: ArrayLike<number>): Float64Array {
  const outLen = a.length + b.length - 1;
  const out = new Float64Array(outLen);
  for (let i = 0; i < a.length; i++) {
    for (let j = 0; j < b.length; j++) {
      out[i + j] += a[i] * b[j];
    }
  }
  return out;
}
