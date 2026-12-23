clc; clear; close all;

f0 = 10; B1 = 1; B2 = 1;
sinc_ = @(t) sin(pi*t + (t==0)*eps) ./ (pi*t + (t==0)*eps);   % sin(pi t)/(pi t)
x_t   = @(t) 2*sinc_(B1*t).*sinc_(B2*t).*cos(2*pi*f0*t);

%% Hand-computed spectrum: X(f) = tri(f-10) + tri(f+10), support 9..11 Hz
f  = linspace(-15, 15, 3001);
tri = @(f) max(1 - abs(f), 0);
Xf = tri(f - f0) + tri(f + f0);
figure; plot(f, Xf, 'LineWidth', 1.2); grid on;
xlabel('f (Hz)'); ylabel('X(f)'); title('Fourier transform of x(t)');

fH = 11; fL = 9; B = fH - fL;
fprintf('Nyquist rate (lowpass view) = %g Hz\n', 2*fH);

%% Sampling on [-5,5] s and DTFT on [-5pi, 5pi]
fsList = [22 12 10 8 7];
w = linspace(-5*pi, 5*pi, 4001);

figure;
for i = 1:numel(fsList)
    fs = fsList(i);
    n  = ceil(-5*fs):floor(5*fs);
    xd = x_t(n/fs);
    Xd = DTFT(xd, n, w) / fs;          % scaled so replicas match X(f)
    subplot(numel(fsList), 1, i);
    plot(w/pi, abs(Xd), 'LineWidth', 1.1); grid on;
    ylabel('|X_d|'); title(sprintf('f_s = %g Hz', fs));
    if i == numel(fsList), xlabel('\omega / \pi'); end
end

%% Aliasing check with the bandpass sampling condition
for fs = fsList
    ok = false;
    for k = 1:floor(fH/B)
        lo = 2*fH/k;
        if k == 1, hi = inf; else, hi = 2*fL/(k-1); end
        if fs >= lo && fs <= hi, ok = true; break; end
    end
    fprintf('fs = %5.2f Hz -> %s\n', fs, ternary(ok, 'no aliasing', 'ALIASING'));
end

%% Functions
function X = DTFT(x, n, w)
    x = x(:).'; n = n(:); w = w(:).';
    X = x * exp(-1j * n * w);
end

function s = ternary(c, a, b)
    if c, s = a; else, s = b; end
end