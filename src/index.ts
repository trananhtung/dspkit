// FFT
export { fft, ifft, fftConvolve, nextPow2 } from "./fft.js";
export type { ComplexArray } from "./fft.js";

// Spectrum analysis
export {
  magnitude,
  powerSpectrum,
  phase,
  magnitudeSpectrum,
  dominantFrequency,
  rms,
  peak,
  crestFactor,
} from "./spectrum.js";

// Window functions
export {
  rectangularWindow,
  hannWindow,
  hammingWindow,
  blackmanWindow,
  bartlettWindow,
  nuttallWindow,
  blackmanHarrisWindow,
  flatTopWindow,
  applyWindow,
  coherentGain,
  getWindow,
} from "./windows.js";
export type { WindowName } from "./windows.js";

// FIR filter design and application
export {
  lowpassFilter,
  highpassFilter,
  bandpassFilter,
  bandstopFilter,
  applyFilter,
  convolve,
} from "./filter.js";

// Signal utilities
export {
  zeroPad,
  linspace,
  generateSine,
  generateCosine,
  generateSquare,
  generateNoise,
  mean,
  removeDC,
  normalize,
  toDb,
  fromDb,
} from "./utils.js";
