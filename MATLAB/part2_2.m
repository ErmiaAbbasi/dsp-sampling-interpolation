clc; clear; close all;

%% Signal x_d[n] (same as previous part)
Fs = 10;
n  = -50:50;
t  = n/Fs;
xd = 0.2.^abs(t) .* (sin(2.4*pi*t) + cos(3.8*pi*t));

w  = linspace(-pi, pi, 2001);
Xd = DTFT(xd, n, w);

Ls = [2 4];
Y  = cell(1,2);
for i = 1:2
    [y, ny] = expander(xd, n, Ls(i));
    Y{i}    = DTFT(y, ny, w);
end

%% 1) Magnitude: x_d[n] and expanded signal in one plot (per L)
figure('Name','Magnitude');
for i = 1:2
    subplot(2,1,i);
    plot(w/pi, abs(Xd), 'b', 'LineWidth', 1.2); hold on;
    plot(w/pi, abs(Y{i}), 'r', 'LineWidth', 1.2); grid on;
    xlabel('\omega / \pi'); ylabel('Magnitude');
    title(sprintf('L = %d', Ls(i)));
    legend('x_d[n]', 'y[n] (expanded)');
end

%% 2) Phase of the expanded signals
figure('Name','Phase');
for i = 1:2
    subplot(2,1,i);
    plot(w/pi, angle(Y{i}), 'r', 'LineWidth', 1.2); grid on;
    xlabel('\omega / \pi'); ylabel('Phase (rad)');
    title(sprintf('Phase of Y(e^{j\\omega}), L = %d', Ls(i)));
end

%% 3) Overlay of different L
figure('Name','Overlay');
subplot(2,1,1);
plot(w/pi, abs(Y{1}), w/pi, abs(Y{2}), 'LineWidth', 1.2); grid on;
xlabel('\omega / \pi'); ylabel('Magnitude');
title('Magnitude for different L'); legend('L=2', 'L=4');
subplot(2,1,2);
plot(w/pi, angle(Y{1}), w/pi, angle(Y{2}), 'LineWidth', 1.2); grid on;
xlabel('\omega / \pi'); ylabel('Phase (rad)');
title('Phase for different L'); legend('L=2', 'L=4');

%% Functions
function X = DTFT(x, n, w)
% DTFT of x[n] (index vector n) at frequencies w (rad/sample)
    x = x(:).'; n = n(:); w = w(:).';
    X = x * exp(-1j * n * w);
end

function [y, ny] = expander(x, nx, L)
% L-fold expander: y[n] = x[n/L] if L divides n, else 0
    if L < 1 || L ~= round(L)
        error('L must be a positive integer.');
    end
    ny = nx(1)*L : nx(end)*L;        % new time axis
    y  = zeros(size(ny));
    y(mod(ny, L) == 0) = x;          % place x[k] at n = Lk
end