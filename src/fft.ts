/** Complex number array — re and im are the same length (a power of 2). */
export interface ComplexArray {
  re: Float64Array;
  im: Float64Array;
  readonly length: number;
}

function makeComplex(n: number): ComplexArray {
  const re = new Float64Array(n);
  const im = new Float64Array(n);
  return { re, im, get length() { return re.length; } };
}

/** In-place Cooley-Tukey radix-2 DIT FFT. Length must be a power of 2. */
function fftInPlace(re: Float64Array, im: Float64Array): void {
  const n = re.length;

  // Bit-reversal permutation
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) {
      let t = re[i]; re[i] = re[j]; re[j] = t;
      t = im[i]; im[i] = im[j]; im[j] = t;
    }
  }

  // Butterfly passes
  for (let len = 2; len <= n; len <<= 1) {
    const ang = (-2 * Math.PI) / len;
    const wRe = Math.cos(ang);
    const wIm = Math.sin(ang);
    for (let i = 0; i < n; i += len) {
      let curRe = 1.0;
      let curIm = 0.0;
      const half = len >> 1;
      for (let k = 0; k < half; k++) {
        const p = i + k;
        const q = i + k + half;
        const vRe = re[q] * curRe - im[q] * curIm;
        const vIm = re[q] * curIm + im[q] * curRe;
        re[q] = re[p] - vRe;
        im[q] = im[p] - vIm;
        re[p] += vRe;
        im[p] += vIm;
        const tmpRe = curRe * wRe - curIm * wIm;
        curIm = curRe * wIm + curIm * wRe;
        curRe = tmpRe;
      }
    }
  }
}

/**
 * Compute the DFT of a real-valued signal using the Cooley-Tukey FFT algorithm.
 * The input is zero-padded to the next power of 2 if its length is not already one.
 * Returns a ComplexArray of length N (the padded length).
 */
export function fft(signal: ArrayLike<number>): ComplexArray {
  const n = nextPow2(signal.length);
  const c = makeComplex(n);
  for (let i = 0; i < signal.length; i++) c.re[i] = signal[i];
  fftInPlace(c.re, c.im);
  return c;
}

/**
 * Compute the inverse DFT.
 * Conjugates the input, runs FFT, conjugates the output, and divides by N.
 */
export function ifft(c: ComplexArray): ComplexArray {
  const n = c.length;
  const out = makeComplex(n);
  // Conjugate input
  for (let i = 0; i < n; i++) {
    out.re[i] = c.re[i];
    out.im[i] = -c.im[i];
  }
  fftInPlace(out.re, out.im);
  // Conjugate output and divide by n
  const scale = 1 / n;
  for (let i = 0; i < n; i++) {
    out.re[i] *= scale;
    out.im[i] = -out.im[i] * scale;
  }
  return out;
}

/**
 * FFT-based linear convolution of two real-valued signals.
 * Faster than direct convolution for large inputs: O(N log N) vs O(N*M).
 */
export function fftConvolve(a: ArrayLike<number>, b: ArrayLike<number>): Float64Array {
  const outLen = a.length + b.length - 1;
  const n = nextPow2(outLen);

  const ca = makeComplex(n);
  const cb = makeComplex(n);
  for (let i = 0; i < a.length; i++) ca.re[i] = a[i];
  for (let i = 0; i < b.length; i++) cb.re[i] = b[i];
  fftInPlace(ca.re, ca.im);
  fftInPlace(cb.re, cb.im);

  // Pointwise multiply
  const cm = makeComplex(n);
  for (let i = 0; i < n; i++) {
    cm.re[i] = ca.re[i] * cb.re[i] - ca.im[i] * cb.im[i];
    cm.im[i] = ca.re[i] * cb.im[i] + ca.im[i] * cb.re[i];
  }

  const out = ifft(cm);
  return out.re.slice(0, outLen);
}

/** Return the smallest power of 2 ≥ n. */
export function nextPow2(n: number): number {
  if (n <= 1) return 1;
  let p = 1;
  while (p < n) p <<= 1;
  return p;
}
