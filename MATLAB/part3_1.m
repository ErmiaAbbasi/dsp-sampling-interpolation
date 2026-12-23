clc; clear; close all;

%% Signal x_d[n] and its expanded version
Fs = 10; n = -50:50; t = n/Fs;
xd = 0.2.^abs(t) .* (sin(2.4*pi*t) + cos(3.8*pi*t));
L  = 4;
[xe, ne] = expander(xd, n, L);

%% Interpolate with the three modes
y1 = interpolate(xe, 1, L);   % ideal
y2 = interpolate(xe, 2, L);   % linear
y3 = interpolate(xe, 3, L);   % cubic spline (own function)

% Reference: true x_c(t) at the new sampling instants
tn   = ne/(Fs*L);
xref = 0.2.^abs(tn) .* (sin(2.4*pi*tn) + cos(3.8*pi*tn));

figure;
plot(tn, xref, 'k', tn, y1, 'b--', tn, y2, 'r--', tn, y3, 'g--', 'LineWidth', 1.1);
grid on; xlim([-2 2]); xlabel('t (s)');
legend('x_c(t)', 'Ideal', 'Linear', 'Cubic spline');
title(sprintf('Interpolation, L = %d', L));

%% Own cubicSpline vs MATLAB spline
xk = 1:L:length(xe);                 % positions of the original samples
y3m = spline(xk, xe(xk), 1:length(xe));
figure;
subplot(2,1,1);
plot(tn, y3, 'g', tn, y3m, 'm--', 'LineWidth', 1.1); grid on;
legend('cubicSpline (mine)', 'MATLAB spline'); xlim([-2 2]);
subplot(2,1,2);
plot(tn, abs(y3 - y3m), 'LineWidth', 1.1); grid on;
title('|difference|'); xlabel('t (s)');

fprintf('Max error vs x_c(t):  ideal %.4f | linear %.4f | spline %.4f\n', ...
    max(abs(y1-xref)), max(abs(y2-xref)), max(abs(y3-xref)));

%% Functions
function y = interpolate(xe, mode, L)
% Interpolation of the expanded signal xe by factor L
% mode 1: ideal (sinc), 2: linear, 3: cubic spline
    xe = xe(:).';
    switch mode
        case 1   % h[n] = sinc(n/L), gain L, truncated to |n| <= 20L
            m = -20*L:20*L;
            h = sinc(m/L);
            y = conv(xe, h, 'same');
        case 2   % h[n] = 1 - |n|/L for |n| <= L
            m = -L:L;
            h = 1 - abs(m)/L;
            y = conv(xe, h, 'same');
        case 3   % cubic spline through the original samples
            xk = 1:L:length(xe);
            y  = cubicSpline(xk, xe(xk), 1:length(xe));
        otherwise
            error('mode must be 1, 2 or 3.');
    end
end

function yq = cubicSpline(x, y, xq)
% Natural cubic spline through points (x, y), evaluated at xq
    x = x(:); y = y(:); xq = xq(:);
    N = numel(x); h = diff(x);
    A = zeros(N); r = zeros(N,1);
    A(1,1) = 1; A(N,N) = 1;                  % natural: M(1) = M(N) = 0
    for i = 2:N-1
        A(i,i-1) = h(i-1);
        A(i,i)   = 2*(h(i-1) + h(i));
        A(i,i+1) = h(i);
        r(i) = 6*((y(i+1)-y(i))/h(i) - (y(i)-y(i-1))/h(i-1));
    end
    M = A \ r;                               % second derivatives
    k = min(max(sum(xq >= x.', 2), 1), N-1); % interval of each query point
    hk = h(k); a = x(k+1) - xq; b = xq - x(k);
    yq = M(k).*a.^3./(6*hk) + M(k+1).*b.^3./(6*hk) ...
       + (y(k)./hk - M(k).*hk/6).*a + (y(k+1)./hk - M(k+1).*hk/6).*b;
    yq = yq.';
end

function [y, ny] = expander(x, nx, L)
    ny = nx(1)*L : nx(end)*L;
    y  = zeros(size(ny));
    y(mod(ny, L) == 0) = x;
end