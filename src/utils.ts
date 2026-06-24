/** Zero-pad a signal to a given length (new length must be ≥ signal.length). */
export function zeroPad(signal: ArrayLike<number>, length: number): Float64Array {
  if (length < signal.length) throw new Error("length must be >= signal.length");
  const out = new Float64Array(length);
  for (let i = 0; i < signal.length; i++) out[i] = signal[i];
  return out;
}

/** Generate n evenly-spaced values from start to end (inclusive). */
export function linspace(start: number, end: number, n: number): Float64Array {
  if (n < 2) return new Float64Array([start]);
  const out = new Float64Array(n);
  const step = (end - start) / (n - 1);
  for (let i = 0; i < n; i++) out[i] = start + i * step;
  return out;
}

/**
 * Generate a sine wave.
 * @param freq       Frequency in Hz.
 * @param amplitude  Peak amplitude.
 * @param sampleRate Samples per second.
 * @param numSamples Number of samples to generate.
 * @param phaseRad   Initial phase in radians (default 0).
 */
export function generateSine(
  freq: number,
  amplitude: number,
  sampleRate: number,
  numSamples: number,
  phaseRad = 0,
): Float64Array {
  const out = new Float64Array(numSamples);
  const angularFreq = (2 * Math.PI * freq) / sampleRate;
  for (let i = 0; i < numSamples; i++) {
    out[i] = amplitude * Math.sin(angularFreq * i + phaseRad);
  }
  return out;
}

/**
 * Generate a cosine wave.
 * @param freq       Frequency in Hz.
 * @param amplitude  Peak amplitude.
 * @param sampleRate Samples per second.
 * @param numSamples Number of samples to generate.
 * @param phaseRad   Initial phase in radians (default 0).
 */
export function generateCosine(
  freq: number,
  amplitude: number,
  sampleRate: number,
  numSamples: number,
  phaseRad = 0,
): Float64Array {
  const out = new Float64Array(numSamples);
  const angularFreq = (2 * Math.PI * freq) / sampleRate;
  for (let i = 0; i < numSamples; i++) {
    out[i] = amplitude * Math.cos(angularFreq * i + phaseRad);
  }
  return out;
}

/** Generate a square wave (fundamental + odd harmonics up to order). */
export function generateSquare(
  freq: number,
  amplitude: number,
  sampleRate: number,
  numSamples: number,
  harmonics = 10,
): Float64Array {
  const out = new Float64Array(numSamples);
  const scale = (4 * amplitude) / Math.PI;
  for (let h = 1; h <= harmonics * 2; h += 2) {
    const angularFreq = (2 * Math.PI * freq * h) / sampleRate;
    for (let i = 0; i < numSamples; i++) {
      out[i] += (scale / h) * Math.sin(angularFreq * i);
    }
  }
  return out;
}

/** Generate white noise (uniform in [-amplitude, amplitude]). */
export function generateNoise(amplitude: number, numSamples: number): Float64Array {
  const out = new Float64Array(numSamples);
  for (let i = 0; i < numSamples; i++) {
    out[i] = amplitude * (2 * Math.random() - 1);
  }
  return out;
}

/** Compute the mean of a signal. */
export function mean(signal: ArrayLike<number>): number {
  let sum = 0;
  for (let i = 0; i < signal.length; i++) sum += signal[i];
  return sum / signal.length;
}

/** Remove the DC component (mean) from a signal. */
export function removeDC(signal: ArrayLike<number>): Float64Array {
  const m = mean(signal);
  const out = new Float64Array(signal.length);
  for (let i = 0; i < signal.length; i++) out[i] = signal[i] - m;
  return out;
}

/** Normalize a signal so its peak absolute value equals 1. */
export function normalize(signal: ArrayLike<number>): Float64Array {
  let max = 0;
  for (let i = 0; i < signal.length; i++) {
    const a = Math.abs(signal[i]);
    if (a > max) max = a;
  }
  if (max === 0) return new Float64Array(signal.length);
  const out = new Float64Array(signal.length);
  for (let i = 0; i < signal.length; i++) out[i] = signal[i] / max;
  return out;
}

/** Convert linear amplitude to decibels. */
export function toDb(linear: number): number {
  return 20 * Math.log10(Math.max(linear, 1e-20));
}

/** Convert decibels to linear amplitude. */
export function fromDb(db: number): number {
  return Math.pow(10, db / 20);
}
