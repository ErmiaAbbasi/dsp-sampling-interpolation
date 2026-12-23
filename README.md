# DSP Computer Assignment 1: Sampling, Interpolation and Spectral Analysis

MATLAB implementations of core discrete-time signal processing tools, from the DTFT to bicubic image resizing.

**Author:** Ermia Abbasi  
**Course:** Digital Signal Processing, University of Tehran  
**Instructor:** Prof. Badiei

## Contents

| # | Topic | What it covers |
|---|-------|----------------|
| 1 | Fourier transform | A DTFT function, with magnitude and phase of four signals |
| 2 | Compressor and expander | Downsampling and upsampling, aliasing and imaging |
| 3 | Interpolation | Truncated ideal filter, linear, and a from-scratch natural cubic spline |
| 4 | Bandpass sampling | Alias-free rates below 2f_H, with a proof of the condition |
| 5 | Spectral leakage | 256-point FFT of complex exponentials |
| 6 | Image interpolation | Bilinear and bicubic resizing, scored with RMSE, PSNR and SSIM |

## Results

### Compression and expansion

Compressing by M stretches the spectrum and causes aliasing once it spreads past ±π. Expanding by L squeezes the spectrum and creates images, without losing information.

| Compressor (M = 2, 6, 12) | Expander (L = 2, 4) |
|---|---|
| ![Compressor spectra](images/compressor.png) | ![Expander spectra](images/expander.png) |

### Reconstruction error

The signal is compressed by 2, expanded by 2 and then interpolated. Values are RMSE (lower is better).

| f_s (Hz) | Ideal (truncated) | Linear | Cubic spline |
|---------:|------------------:|-------:|-------------:|
| 15 | 0.0944 | 0.1803 | **0.0319** |
| 21 | 0.1086 | 0.0966 | **0.0140** |
| 33 | 0.0721 | 0.0406 | **0.0050** |
| 45 | 0.0544 | 0.0221 | **0.0024** |

![RMSE against sampling frequency](images/rmse.png)

The ideal filter suffers from truncation and the short one-second record.

### Bandpass sampling

A real signal occupying f_L ≤ |f| ≤ f_H can be sampled without aliasing when, for some integer 1 ≤ k ≤ ⌊f_H / (f_H − f_L)⌋:

```
2·f_H / k  ≤  f_s  ≤  2·f_L / (k − 1)
```

| Band (Hz) | Nyquist rate | Minimum alias-free rate | Aliased test rates |
|-----------|-------------:|------------------------:|--------------------|
| 9 to 11 | 22 Hz | 4.4 Hz | 10 Hz, 7 Hz |
| 14.25 to 15.75 | 31.5 Hz | 3.15 Hz | 10 Hz |

![Spectra of the first bandpass signal at several sampling rates](images/bandpass.png)

### Spectral leakage

With f_s = 250 MHz and N = 256, there is no leakage when f0 is an integer multiple of f_s/N. Otherwise, the energy spreads over all bins.

![FFT with and without leakage](images/leakage.png)

### Image reconstruction

A 615×410 grayscale image is shrunk by 0.8 and enlarged back to its original size.

| Method | RMSE | PSNR (dB) | SSIM |
|--------|-----:|----------:|-----:|
| Bilinear | 3.28 | 37.80 | 0.9854 |
| Bicubic | **1.92** | **42.43** | **0.9928** |

## Repository structure

| File | Contents |
|------|----------|
| `part1.m` | DTFT of four signals |
| `part2_1.m`, `part2_2.m` | Compressor, expander |
| `part3_1.m`, `part3_2.m` | Interpolation methods, RMSE against sampling rate |
| `part4_1.m`, `part4_2.m` | Bandpass sampling, cases 1 and 2 |
| `part5.m` | Spectral leakage |
| `part6_1.m`, `part6_2.m` | Image resizing, reconstruction metrics |
| `Flower.jpg` | Test image |
| `images/` | Figures used in this README |
| `main.pdf` | Full report |

## Running the code

You need MATLAB. The Signal Processing Toolbox provides `sinc`, and the Image Processing Toolbox provides `imshow`, `psnr` and `ssim`.

Run each script from the folder that holds it. The image scripts expect `Flower.jpg` in the working directory. `part1.m` and `part2_1.m` define functions before the script code, so they need MATLAB R2024a or newer.

## Known limitations

- The compressor has no anti-aliasing filter, so aliasing is visible by design.
- Image resizing treats pixels outside the border as zero. This can darken edge pixels and slightly worsen the error metrics.

## Acknowledgements

Claude was used to help with the interpolation code.

The full derivations, code listings and figures are in the [report](main.pdf).
