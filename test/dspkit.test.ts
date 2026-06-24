import {
  fft, ifft, fftConvolve, nextPow2,
  magnitude, powerSpectrum, phase, magnitudeSpectrum, dominantFrequency, rms, peak, crestFactor,
  rectangularWindow, hannWindow, hammingWindow, blackmanWindow, bartlettWindow,
  nuttallWindow, blackmanHarrisWindow, flatTopWindow, applyWindow, coherentGain, getWindow,
  lowpassFilter, highpassFilter, bandpassFilter, bandstopFilter, applyFilter, convolve,
  zeroPad, linspace, generateSine, generateCosine, generateNoise, mean, removeDC, normalize, toDb, fromDb,
} from "../src/index.js";

const EPSILON = 1e-9;
const LOOSE = 1e-6;

function almostEqual(a: number, b: number, tol = EPSILON): boolean {
  return Math.abs(a - b) < tol;
}
function arrayAlmostEqual(a: ArrayLike<number>, b: ArrayLike<number>, tol = EPSILON): boolean {
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i++) if (!almostEqual(a[i], b[i], tol)) return false;
  return true;
}

// ────────────────────────────────────────────────────────────────
// nextPow2
// ────────────────────────────────────────────────────────────────
describe("nextPow2", () => {
  test("powers of 2 unchanged", () => {
    expect(nextPow2(1)).toBe(1);
    expect(nextPow2(2)).toBe(2);
    expect(nextPow2(4)).toBe(4);
    expect(nextPow2(1024)).toBe(1024);
  });
  test("non-powers rounded up", () => {
    expect(nextPow2(3)).toBe(4);
    expect(nextPow2(5)).toBe(8);
    expect(nextPow2(100)).toBe(128);
    expect(nextPow2(500)).toBe(512);
  });
});

// ────────────────────────────────────────────────────────────────
// FFT
// ────────────────────────────────────────────────────────────────
describe("fft", () => {
  test("DC signal: all energy in bin 0", () => {
    const n = 8;
    const dc = new Array(n).fill(1.0);
    const c = fft(dc);
    expect(almostEqual(c.re[0], n)).toBe(true);
    expect(almostEqual(c.im[0], 0)).toBe(true);
    // all other bins should be ~0
    for (let k = 1; k < n; k++) {
      expect(almostEqual(c.re[k], 0, LOOSE)).toBe(true);
      expect(almostEqual(c.im[k], 0, LOOSE)).toBe(true);
    }
  });

  test("impulse at n=0 has flat spectrum", () => {
    const n = 16;
    const signal = new Array(n).fill(0);
    signal[0] = 1;
    const c = fft(signal);
    // All bins should have magnitude = 1
    for (let k = 0; k < n; k++) {
      const mag = Math.sqrt(c.re[k] ** 2 + c.im[k] ** 2);
      expect(almostEqual(mag, 1, LOOSE)).toBe(true);
    }
  });

  test("pure sine produces peaks at correct bins", () => {
    const n = 64;
    const freqBin = 4; // 4 complete cycles in 64 samples
    const signal = Array.from({ length: n }, (_, i) =>
      Math.sin((2 * Math.PI * freqBin * i) / n)
    );
    const c = fft(signal);
    const mag = magnitude(c);
    // Peaks at bins 4 and n-4 (conjugate)
    const maxBin = mag.slice(1, n / 2).reduce((best, v, i) => (v > mag[best + 1] ? i : best), 0) + 1;
    expect(maxBin).toBe(freqBin);
  });

  test("zero-pads to next power of 2 automatically", () => {
    const signal = new Array(5).fill(1);
    const c = fft(signal); // should pad to 8
    expect(c.length).toBe(8);
  });

  test("linearity: fft(a + b) ≈ fft(a) + fft(b)", () => {
    const n = 8;
    const a = [1, 2, 3, 4, 5, 6, 7, 8];
    const b = [8, 7, 6, 5, 4, 3, 2, 1];
    const ab = a.map((v, i) => v + b[i]);
    const ca = fft(a), cb = fft(b), cab = fft(ab);
    for (let k = 0; k < n; k++) {
      expect(almostEqual(ca.re[k] + cb.re[k], cab.re[k], LOOSE)).toBe(true);
      expect(almostEqual(ca.im[k] + cb.im[k], cab.im[k], LOOSE)).toBe(true);
    }
  });

  test("Parseval's theorem: sum|x|² = (1/N) sum|X|²", () => {
    const signal = [1, 2, 3, 4, 5, 6, 7, 8];
    const c = fft(signal);
    const timePower = signal.reduce((s, v) => s + v * v, 0);
    const freqPower = Array.from({ length: c.length }, (_, k) =>
      c.re[k] ** 2 + c.im[k] ** 2
    ).reduce((s, v) => s + v, 0) / c.length;
    expect(almostEqual(timePower, freqPower, LOOSE)).toBe(true);
  });
});

// ────────────────────────────────────────────────────────────────
// IFFT
// ────────────────────────────────────────────────────────────────
describe("ifft", () => {
  test("round-trip: ifft(fft(x)) ≈ x", () => {
    const signal = [1, 2, 3, 4, 5, 6, 7, 8];
    const c = fft(signal);
    const back = ifft(c);
    for (let i = 0; i < signal.length; i++) {
      expect(almostEqual(back.re[i], signal[i], LOOSE)).toBe(true);
      expect(almostEqual(back.im[i], 0, LOOSE)).toBe(true);
    }
  });

  test("ifft of DC bin produces constant signal", () => {
    const n = 8;
    const c = { re: new Float64Array(n), im: new Float64Array(n), length: n };
    c.re[0] = n; // DC = n
    const back = ifft(c);
    for (let i = 0; i < n; i++) {
      expect(almostEqual(back.re[i], 1.0, LOOSE)).toBe(true);
    }
  });
});

// ────────────────────────────────────────────────────────────────
// fftConvolve
// ────────────────────────────────────────────────────────────────
describe("fftConvolve", () => {
  test("matches direct convolution", () => {
    const a = [1, 2, 3];
    const b = [4, 5, 6];
    const direct = convolve(a, b);
    const fftResult = fftConvolve(a, b);
    expect(arrayAlmostEqual(direct, fftResult, LOOSE)).toBe(true);
  });

  test("output length is a.length + b.length - 1", () => {
    expect(fftConvolve([1, 2, 3], [4, 5]).length).toBe(4);
    expect(fftConvolve([1], [1, 2, 3, 4]).length).toBe(4);
  });
});

// ────────────────────────────────────────────────────────────────
// Spectrum
// ────────────────────────────────────────────────────────────────
describe("spectrum", () => {
  test("magnitude of DC bin equals N", () => {
    const signal = new Array(8).fill(1.0);
    const c = fft(signal);
    const mag = magnitude(c);
    expect(almostEqual(mag[0], 8, LOOSE)).toBe(true);
  });

  test("powerSpectrum = magnitude squared", () => {
    const signal = [1, 2, 3, 4, 5, 6, 7, 8];
    const c = fft(signal);
    const mag = magnitude(c);
    const pwr = powerSpectrum(c);
    for (let k = 0; k < c.length; k++) {
      expect(almostEqual(pwr[k], mag[k] ** 2, LOOSE)).toBe(true);
    }
  });

  test("magnitudeSpectrum returns correct frequency bins", () => {
    const sr = 44100;
    const n = 1024;
    const freqBin = 10;
    const signalFreq = (freqBin * sr) / n;
    const signal = generateSine(signalFreq, 1.0, sr, n);
    const c = fft(signal);
    const { magnitude: mag, frequencies } = magnitudeSpectrum(c, sr);
    const dominant = dominantFrequency(mag, frequencies);
    expect(almostEqual(dominant, signalFreq, 1)).toBe(true);
  });

  test("dominantFrequency finds correct bin", () => {
    const sr = 1000;
    const n = 512;
    const signal = generateSine(100, 1.0, sr, n);
    const c = fft(signal);
    const { magnitude: mag, frequencies } = magnitudeSpectrum(c, sr);
    const dom = dominantFrequency(mag, frequencies);
    expect(almostEqual(dom, 100, sr / n + 1)).toBe(true);
  });
});

// ────────────────────────────────────────────────────────────────
// RMS / peak
// ────────────────────────────────────────────────────────────────
describe("rms / peak / crestFactor", () => {
  test("RMS of a unit sine wave = 1/sqrt(2)", () => {
    const n = 1024;
    const sr = 1000;
    const signal = generateSine(10, 1.0, sr, n);
    expect(almostEqual(rms(signal), 1 / Math.sqrt(2), 0.01)).toBe(true);
  });

  test("peak returns max absolute value", () => {
    expect(peak([1, -3, 2])).toBe(3);
    expect(peak([-1, -1, -1])).toBe(1);
  });

  test("crestFactor of a sine is sqrt(2)", () => {
    const signal = generateSine(10, 1.0, 1000, 1024);
    expect(almostEqual(crestFactor(signal), Math.sqrt(2), 0.01)).toBe(true);
  });
});

// ────────────────────────────────────────────────────────────────
// Window functions
// ────────────────────────────────────────────────────────────────
describe("window functions", () => {
  const N = 64;

  test("rectangular window is all ones", () => {
    const w = rectangularWindow(N);
    for (const v of w) expect(v).toBe(1);
  });

  test("hann window is zero at endpoints", () => {
    const w = hannWindow(N);
    expect(almostEqual(w[0], 0, LOOSE)).toBe(true);
    expect(almostEqual(w[N - 1], 0, LOOSE)).toBe(true);
  });

  test("hamming window is 0.08 at endpoints", () => {
    const w = hammingWindow(N);
    expect(almostEqual(w[0], 0.08, LOOSE)).toBe(true);
    expect(almostEqual(w[N - 1], 0.08, LOOSE)).toBe(true);
  });

  test("blackman window centre is max", () => {
    const w = blackmanWindow(N);
    const mid = Math.round((N - 1) / 2);
    const maxVal = Math.max(...Array.from(w));
    expect(almostEqual(w[mid], maxVal, LOOSE)).toBe(true);
  });

  test("bartlett window reaches maximum near centre", () => {
    const w = bartlettWindow(N);
    const maxVal = Math.max(...Array.from(w));
    expect(maxVal).toBeGreaterThan(0.95); // for even N centre falls between samples
    expect(maxVal).toBeLessThanOrEqual(1.0 + EPSILON);
    expect(almostEqual(w[0], 0, LOOSE)).toBe(true); // zero at endpoints
  });

  test("all windows have length N", () => {
    for (const fn of [hannWindow, hammingWindow, blackmanWindow, bartlettWindow, nuttallWindow, blackmanHarrisWindow, flatTopWindow, rectangularWindow]) {
      expect(fn(N).length).toBe(N);
    }
  });

  test("all windows have values in [-1, 1]", () => {
    for (const fn of [hannWindow, hammingWindow, blackmanWindow, bartlettWindow, nuttallWindow, blackmanHarrisWindow, flatTopWindow, rectangularWindow]) {
      for (const v of fn(N)) {
        expect(v).toBeGreaterThanOrEqual(-1);
        expect(v).toBeLessThanOrEqual(1);
      }
    }
  });

  test("applyWindow multiplies element-wise", () => {
    const signal = new Array(N).fill(2.0);
    const w = hannWindow(N);
    const out = applyWindow(signal, w);
    for (let i = 0; i < N; i++) {
      expect(almostEqual(out[i], 2 * w[i], EPSILON)).toBe(true);
    }
  });

  test("applyWindow throws on length mismatch", () => {
    expect(() => applyWindow([1, 2], hannWindow(4))).toThrow();
  });

  test("coherentGain of rectangular window is 1", () => {
    expect(almostEqual(coherentGain(rectangularWindow(N)), 1.0, EPSILON)).toBe(true);
  });

  test("coherentGain of hann window is 0.5", () => {
    expect(almostEqual(coherentGain(hannWindow(N)), 0.5, 0.01)).toBe(true);
  });

  test("getWindow returns correct window by name", () => {
    expect(arrayAlmostEqual(getWindow("hann", N), hannWindow(N))).toBe(true);
    expect(arrayAlmostEqual(getWindow("hamming", N), hammingWindow(N))).toBe(true);
    expect(arrayAlmostEqual(getWindow("blackman", N), blackmanWindow(N))).toBe(true);
  });
});

// ────────────────────────────────────────────────────────────────
// FIR filter design
// ────────────────────────────────────────────────────────────────
describe("filter design", () => {
  test("lowpassFilter has correct length", () => {
    const h = lowpassFilter(0.2, 64);
    expect(h.length).toBe(65);
  });

  test("lowpassFilter is symmetric (linear phase)", () => {
    const h = lowpassFilter(0.2, 64);
    const n = h.length;
    for (let i = 0; i < n / 2; i++) {
      expect(almostEqual(h[i], h[n - 1 - i], LOOSE)).toBe(true);
    }
  });

  test("highpassFilter sums to ~0 (no DC pass)", () => {
    const h = highpassFilter(0.2, 64);
    const sum = Array.from(h).reduce((s, v) => s + v, 0);
    expect(Math.abs(sum)).toBeLessThan(0.01); // DC gain near 0
  });

  test("lowpassFilter passes DC (sum ≈ 1)", () => {
    const h = lowpassFilter(0.3, 64);
    const sum = Array.from(h).reduce((s, v) => s + v, 0);
    expect(almostEqual(sum, 1.0, 0.02)).toBe(true);
  });

  test("lowpassFilter throws on bad cutoff", () => {
    expect(() => lowpassFilter(0, 64)).toThrow();
    expect(() => lowpassFilter(0.5, 64)).toThrow();
    expect(() => lowpassFilter(1, 64)).toThrow();
  });

  test("lowpassFilter throws on odd order", () => {
    expect(() => lowpassFilter(0.2, 65)).toThrow();
  });

  test("bandpassFilter has length order+1", () => {
    const h = bandpassFilter(0.1, 0.3, 64);
    expect(h.length).toBe(65);
  });

  test("bandpassFilter throws when lo >= hi", () => {
    expect(() => bandpassFilter(0.3, 0.1, 64)).toThrow();
  });
});

// ────────────────────────────────────────────────────────────────
// Filter application (frequency response)
// ────────────────────────────────────────────────────────────────
describe("applyFilter / filter response", () => {
  test("lowpass attenuates high frequencies", () => {
    const sr = 1000;
    const n = 2048;
    const cutoff = 0.1; // 100 Hz
    const h = lowpassFilter(cutoff, 128);
    const delay = 64; // group delay = order/2

    // Low frequency (50 Hz) should pass
    const loSig = generateSine(50, 1.0, sr, n);
    const loOut = applyFilter(loSig, h);
    const loRms = rms(loOut.slice(delay + 200)); // skip transient
    expect(loRms).toBeGreaterThan(0.3); // substantially passed

    // High frequency (400 Hz) should be attenuated
    const hiSig = generateSine(400, 1.0, sr, n);
    const hiOut = applyFilter(hiSig, h);
    const hiRms = rms(hiOut.slice(delay + 200));
    expect(hiRms).toBeLessThan(0.1); // substantially attenuated
  });

  test("highpass attenuates low frequencies", () => {
    const sr = 1000;
    const n = 2048;
    const cutoff = 0.3; // 300 Hz
    const h = highpassFilter(cutoff, 128);
    const delay = 64;

    const loSig = generateSine(50, 1.0, sr, n);
    const loOut = applyFilter(loSig, h);
    expect(rms(loOut.slice(delay + 200))).toBeLessThan(0.1);

    const hiSig = generateSine(450, 1.0, sr, n);
    const hiOut = applyFilter(hiSig, h);
    expect(rms(hiOut.slice(delay + 200))).toBeGreaterThan(0.3);
  });
});

// ────────────────────────────────────────────────────────────────
// Direct convolution
// ────────────────────────────────────────────────────────────────
describe("convolve", () => {
  test("known values", () => {
    // [1,2,3] * [4,5] = [4, 13, 22, 15]
    const result = convolve([1, 2, 3], [4, 5]);
    expect(arrayAlmostEqual(result, new Float64Array([4, 13, 22, 15]))).toBe(true);
  });

  test("output length = a.length + b.length - 1", () => {
    expect(convolve([1, 2, 3], [4, 5, 6]).length).toBe(5);
    expect(convolve([1], [2]).length).toBe(1);
  });

  test("convolution with delta (identity)", () => {
    const a = [1, 2, 3, 4, 5];
    const delta = [1];
    const result = convolve(a, delta);
    expect(arrayAlmostEqual(result, new Float64Array(a))).toBe(true);
  });

  test("commutative: convolve(a,b) = convolve(b,a)", () => {
    const a = [1, 2, 3];
    const b = [4, 5, 6, 7];
    const r1 = convolve(a, b);
    const r2 = convolve(b, a);
    expect(arrayAlmostEqual(r1, r2)).toBe(true);
  });
});

// ────────────────────────────────────────────────────────────────
// Signal generation utilities
// ────────────────────────────────────────────────────────────────
describe("signal generation", () => {
  test("generateSine has correct length", () => {
    expect(generateSine(100, 1.0, 1000, 512).length).toBe(512);
  });

  test("generateSine starts near 0 with zero phase", () => {
    const signal = generateSine(100, 1.0, 1000, 512);
    expect(almostEqual(signal[0], 0, LOOSE)).toBe(true);
  });

  test("generateCosine starts at amplitude", () => {
    const signal = generateCosine(100, 2.0, 1000, 512);
    expect(almostEqual(signal[0], 2.0, LOOSE)).toBe(true);
  });

  test("generateSine amplitude respected", () => {
    const signal = generateSine(10, 3.5, 1000, 512);
    expect(almostEqual(peak(signal), 3.5, 0.01)).toBe(true);
  });

  test("zeroPad adds zeros", () => {
    const out = zeroPad([1, 2, 3], 6);
    expect(Array.from(out)).toEqual([1, 2, 3, 0, 0, 0]);
  });

  test("zeroPad throws when length < signal.length", () => {
    expect(() => zeroPad([1, 2, 3], 2)).toThrow();
  });

  test("linspace produces correct endpoints and count", () => {
    const arr = linspace(0, 1, 5);
    expect(almostEqual(arr[0], 0)).toBe(true);
    expect(almostEqual(arr[4], 1)).toBe(true);
    expect(arr.length).toBe(5);
    expect(almostEqual(arr[2], 0.5, LOOSE)).toBe(true);
  });

  test("mean of centered signal is ~0", () => {
    const signal = generateSine(10, 1.0, 1000, 1000);
    expect(almostEqual(mean(signal), 0, 0.01)).toBe(true);
  });

  test("removeDC removes constant offset", () => {
    const signal = [1.5, 2.5, 3.5, 2.5, 1.5]; // mean=2.3
    const centered = removeDC(signal);
    expect(almostEqual(mean(centered), 0, LOOSE)).toBe(true);
  });

  test("normalize scales to peak=1", () => {
    const signal = [2, -4, 6, -3];
    const n = normalize(signal);
    expect(almostEqual(peak(n), 1.0, EPSILON)).toBe(true);
    expect(almostEqual(n[2], 1.0, EPSILON)).toBe(true);
  });
});

// ────────────────────────────────────────────────────────────────
// dB conversion
// ────────────────────────────────────────────────────────────────
describe("dB conversion", () => {
  test("toDb(1) = 0 dB", () => {
    expect(almostEqual(toDb(1), 0, EPSILON)).toBe(true);
  });
  test("toDb(10) = 20 dB", () => {
    expect(almostEqual(toDb(10), 20, LOOSE)).toBe(true);
  });
  test("fromDb(0) = 1", () => {
    expect(almostEqual(fromDb(0), 1, EPSILON)).toBe(true);
  });
  test("fromDb(20) = 10", () => {
    expect(almostEqual(fromDb(20), 10, LOOSE)).toBe(true);
  });
  test("round-trip: fromDb(toDb(x)) ≈ x", () => {
    for (const x of [0.5, 1.0, 2.0, 100.0]) {
      expect(almostEqual(fromDb(toDb(x)), x, LOOSE)).toBe(true);
    }
  });
});
