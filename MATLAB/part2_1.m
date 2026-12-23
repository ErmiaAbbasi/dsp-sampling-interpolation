function X = DTFT(x, n, w)
% DTFT of x[n] (index vector n) at frequencies w (rad/sample)
    x = x(:).';                  % row vector
    n = n(:);                    % column vector
    w = w(:).';                  % row vector
    X = x * exp(-1j * n * w);    % X(w) = sum x[n] e^{-jwn}
end
function [y, ny] = compressor(x, nx, M)
% M-fold compressor (downsampler): y[n] = x[Mn]
% x  : input signal
% nx : time indices of x (optional, default 0:length(x)-1)
% M  : compression factor (positive integer)
% y  : compressed signal
% ny : time indices of y

    if nargin < 2 || isempty(nx)
        nx = 0:length(x)-1;
    end
    if M < 1 || M ~= round(M)
        error('M must be a positive integer.');
    end

    idx = find(mod(nx, M) == 0);   % samples where n is a multiple of M
    y   = x(idx);                  % keep every M-th sample
    ny  = nx(idx) / M;             % new time axis
end

clc; clear; close all;

%% Sampling x_c(t) at 10 Hz over [-5, 5] s
Fs = 10;
n  = -50:50;                 % t = n/Fs from -5 to 5 s
t  = n/Fs;
xd = 0.2.^abs(t) .* (sin(2.4*pi*t) + cos(3.8*pi*t));

w  = linspace(-pi, pi, 2001);
Xd = DTFT(xd, n, w);         % spectrum of the original x_d[n]

Ms = [2 6 12];
Y  = cell(1,3);
for i = 1:3
    [y, ny] = compressor(xd, n, Ms(i));
    Y{i}    = DTFT(y, ny, w);
end

%% 1) Magnitude: x_d[n] and compressed signal in one plot (per M)
figure('Name','Magnitude');
for i = 1:3
    subplot(3,1,i);
    plot(w/pi, abs(Xd), 'b', 'LineWidth', 1.2); hold on;
    plot(w/pi, abs(Y{i}), 'r', 'LineWidth', 1.2); grid on;
    xlabel('\omega / \pi'); ylabel('Magnitude');
    title(sprintf('M = %d', Ms(i)));
    legend('x_d[n]', 'y[n] = x_d[Mn]');
end

%% 2) Phase of the compressed signals
figure('Name','Phase');
for i = 1:3
    subplot(3,1,i);
    plot(w/pi, angle(Y{i}), 'r', 'LineWidth', 1.2); grid on;
    xlabel('\omega / \pi'); ylabel('Phase (rad)');
    title(sprintf('Phase of Y(e^{j\\omega}), M = %d', Ms(i)));
end

%% 3) Overlay of all M values
figure('Name','Overlay');
subplot(2,1,1);
plot(w/pi, abs(Y{1}), w/pi, abs(Y{2}), w/pi, abs(Y{3}), 'LineWidth', 1.2); grid on;
xlabel('\omega / \pi'); ylabel('Magnitude');
title('Magnitude for different M'); legend('M=2', 'M=6', 'M=12');
subplot(2,1,2);
plot(w/pi, angle(Y{1}), w/pi, angle(Y{2}), w/pi, angle(Y{3}), 'LineWidth', 1.2); grid on;
xlabel('\omega / \pi'); ylabel('Phase (rad)');
title('Phase for different M'); legend('M=2', 'M=6', 'M=12');