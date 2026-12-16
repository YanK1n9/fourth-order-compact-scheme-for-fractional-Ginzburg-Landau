# cpu_threads16

10 time steps, tau = 1/10, alpha = beta = 1.5, 16 thread(s) for BLAS and FFT. direct = non-split compact scheme solved by ADI-preconditioned GMRES; adi-lu = multistep compact ADI with dense LU and dense matrix products, O(M^3) per step; adi-pcg = the same ADI scheme, FFT Toeplitz products, 1D systems by tau(DST)-preconditioned COCG (tolerance 1e-12, warm start); adi-fft = FFT Toeplitz products, 1D systems solved directly by the Gohberg-Semencul formula (Levinson once, 6 FFTs per solve), O(M^2 log M) per step. Timings include setup. Absolute times are machine dependent.

| h | M (unknowns per direction) | method | time / step (s) | total (s) | COCG iterations (x, y) | ‖U − U_LU‖ |
|---|---|---|---|---|---|---|
| 1/64 | 63 | direct | 1.46 | 14.6 |  |  |
| 1/64 | 63 | adi-lu | 0.0249 | 0.249 |  |  |
| 1/64 | 63 | adi-pcg | 0.00903 | 0.0903 | 5.2, 5.5 | 2.7e-15 |
| 1/64 | 63 | adi-fft | 0.00237 | 0.0237 |  | 1.6e-15 |
| 1/128 | 127 | direct | 13 | 130 |  |  |
| 1/128 | 127 | adi-lu | 0.138 | 1.38 |  |  |
| 1/128 | 127 | adi-pcg | 0.0251 | 0.251 | 6.0, 6.0 | 9.6e-15 |
| 1/128 | 127 | adi-fft | 0.00553 | 0.0553 |  | 7.7e-15 |
| 1/256 | 255 | direct | 18.9 | 189 |  |  |
| 1/256 | 255 | adi-lu | 0.19 | 1.9 |  |  |
| 1/256 | 255 | adi-pcg | 0.102 | 1.02 | 6.0, 6.0 | 1.6e-14 |
| 1/256 | 255 | adi-fft | 0.0281 | 0.281 |  | 1.5e-14 |
| 1/512 | 511 | adi-lu | 0.223 | 2.23 |  |  |
| 1/512 | 511 | adi-pcg | 0.424 | 4.24 | 6.6, 7.0 | 9.7e-14 |
| 1/512 | 511 | adi-fft | 0.171 | 1.71 |  | 1.0e-13 |
| 1/1024 | 1023 | adi-lu | 0.447 | 4.47 |  |  |
| 1/1024 | 1023 | adi-pcg | 1.61 | 16.1 | 7.0, 7.0 | 5.0e-13 |
| 1/1024 | 1023 | adi-fft | 0.561 | 5.61 |  | 5.4e-13 |
| 1/2048 | 2047 | adi-lu | 2.05 | 20.5 |  |  |
| 1/2048 | 2047 | adi-pcg | 12.3 | 123 | 7.1, 7.2 | 2.6e-12 |
| 1/2048 | 2047 | adi-fft | 3.07 | 30.7 |  | 2.8e-12 |
| 1/4096 | 4095 | adi-lu | 12.8 | 128 |  |  |
| 1/4096 | 4095 | adi-fft | 13.3 | 133 |  | 4.6e-12 |
