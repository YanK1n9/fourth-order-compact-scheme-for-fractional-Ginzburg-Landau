# cpu_threads1

10 time steps, tau = 1/10, alpha = beta = 1.5, 1 thread(s) for BLAS and FFT. direct = non-split compact scheme solved by ADI-preconditioned GMRES; adi-lu = multistep compact ADI with dense LU and dense matrix products, O(M^3) per step; adi-pcg = the same ADI scheme, FFT Toeplitz products, 1D systems by tau(DST)-preconditioned COCG (tolerance 1e-12, warm start); adi-fft = FFT Toeplitz products, 1D systems solved directly by the Gohberg-Semencul formula (Levinson once, 6 FFTs per solve), O(M^2 log M) per step. Timings include setup. Absolute times are machine dependent.

| h | M (unknowns per direction) | method | time / step (s) | total (s) | COCG iterations (x, y) | ‖U − U_LU‖ |
|---|---|---|---|---|---|---|
| 1/64 | 63 | direct | 0.0444 | 0.444 |  |  |
| 1/64 | 63 | adi-lu | 0.00113 | 0.0113 |  |  |
| 1/64 | 63 | adi-pcg | 0.00466 | 0.0466 | 5.2, 5.5 | 2.7e-15 |
| 1/64 | 63 | adi-fft | 0.00151 | 0.0151 |  | 1.6e-15 |
| 1/128 | 127 | direct | 0.376 | 3.76 |  |  |
| 1/128 | 127 | adi-lu | 0.00571 | 0.0571 |  |  |
| 1/128 | 127 | adi-pcg | 0.0174 | 0.174 | 6.0, 6.0 | 9.5e-15 |
| 1/128 | 127 | adi-fft | 0.00555 | 0.0555 |  | 7.6e-15 |
| 1/256 | 255 | direct | 3.27 | 32.7 |  |  |
| 1/256 | 255 | adi-lu | 0.0343 | 0.343 |  |  |
| 1/256 | 255 | adi-pcg | 0.0783 | 0.783 | 6.0, 6.0 | 1.5e-14 |
| 1/256 | 255 | adi-fft | 0.0261 | 0.261 |  | 1.5e-14 |
| 1/512 | 511 | adi-lu | 0.226 | 2.26 |  |  |
| 1/512 | 511 | adi-pcg | 0.456 | 4.56 | 6.6, 7.0 | 9.5e-14 |
| 1/512 | 511 | adi-fft | 0.138 | 1.38 |  | 1.0e-13 |
| 1/1024 | 1023 | adi-lu | 1.75 | 17.5 |  |  |
| 1/1024 | 1023 | adi-pcg | 2.42 | 24.2 | 7.0, 7.0 | 4.9e-13 |
| 1/1024 | 1023 | adi-fft | 0.842 | 8.42 |  | 5.3e-13 |
| 1/2048 | 2047 | adi-lu | 14.6 | 146 |  |  |
| 1/2048 | 2047 | adi-pcg | 39 | 390 | 7.1, 7.2 | 2.6e-12 |
| 1/2048 | 2047 | adi-fft | 13.4 | 134 |  | 2.8e-12 |
| 1/4096 | 4095 | adi-lu | 103 | 1.03e+03 |  |  |
| 1/4096 | 4095 | adi-fft | 40.4 | 404 |  | 4.6e-12 |
