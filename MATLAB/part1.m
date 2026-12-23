function X = DTFT(x, n, w)
% DTFT of x[n] (index vector n) at frequencies w (rad/sample)
    x = x(:).';                  % row vector
    n = n(:);                    % column vector
    w = w(:).';                  % row vector
    X = x * exp(-1j * n * w);    % X(w) = sum x[n] e^{-jwn}
end
clc; clear; close all;
w = linspace(-2*pi, 2*pi, 2001);   % frequency axis [-2pi, 2pi]

% x1: finite length
n1 = 0:49;
x1 = 1 + exp(1j*3.5*(n1-1.2));

% x2: two-sided, truncated to |n| <= 200
n2 = -200:200;
x2 = (0.8j).^abs(n2);

% x3: u[n+2] starts at n = -2, truncated at 200
n3 = -2:200;
x3 = n3.^2 .* 0.67.^n3;

% x4: right-sided, truncated at 200
n4 = 0:200;
x4 = 0.8.^n4 .* (sin(0.67*pi*n4) + cos(0.1*pi*n4));

N  = {n1, n2, n3, n4};
Xs = {x1, x2, x3, x4};

% Compute and plot magnitude and phase
for k = 1:4
    X = DTFT(Xs{k}, N{k}, w);
    figure('Name', sprintf('x_%d[n]', k));

    subplot(2,1,1);                          % magnitude
    plot(w/pi, abs(X), 'LineWidth', 1.2); grid on;
    xlabel('\omega / \pi'); ylabel('|X(e^{j\omega})|');
    title(sprintf('Magnitude of X_%d', k));

    subplot(2,1,2);                          % phase
    plot(w/pi, angle(X), 'LineWidth', 1.2); grid on;
    xlabel('\omega / \pi'); ylabel('\angle X(e^{j\omega}) (rad)');
    title(sprintf('Phase of X_%d', k));
end