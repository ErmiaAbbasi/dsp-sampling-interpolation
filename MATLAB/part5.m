clc; clear; close all;

fs = 250e6; N = 256; n = 0:N-1;
f  = (-N/2:N/2-1) * fs/N / 1e6;               % frequency axis in MHz

% log-power spectrum of exp(j*2*pi*f0*n/fs) with N-point FFT
spec = @(f0) 10*log10(abs(fftshift(fft(exp(1j*2*pi*f0*n/fs)))).^2 + 1e-30);

%% Given frequencies
f01 = 250*51/256   * 1e6;                     % integer number of periods
f02 = 250*51.5/256 * 1e6;                     % non-integer number of periods

figure;
plot(f, spec(f01), f, spec(f02), 'LineWidth', 1.1); grid on;
xlabel('Frequency [MHz]'); ylabel('|X(f)|^2 [dB]');
legend('f_0 = 250\cdot51/256 MHz', 'f_0 = 250\cdot51.5/256 MHz');
title('Spectral leakage'); ylim([-300 50]);

%% Two other examples
f03 = 250*100/256   * 1e6;                    % no leakage
f04 = 250*20.3/256  * 1e6;                    % leakage

figure;
plot(f, spec(f03), f, spec(f04), 'LineWidth', 1.1); grid on;
xlabel('Frequency [MHz]'); ylabel('|X(f)|^2 [dB]');
legend('No Leakage (f_0 = 250\cdot100/256 MHz)', 'Leakage (f_0 = 250\cdot20.3/256 MHz)');
title('Leakage examples'); ylim([-300 50]);