clc; clear; close all;

fsList = [15 21 33 45];
Ms = 2; L = 2;
names = {'Ideal','Linear','Cubic spline'};
RMSE = zeros(numel(fsList), 3);

for k = 1:numel(fsList)
    fs = fsList(k);
    n  = 0:fs-1;                          % t = n/fs in [0,1)
    ud = 0.99.^(n/fs) .* (sin(4.4*pi*n/fs) - cos(1.4*pi*n/fs));

    [uc, nc] = compressor(ud, n, Ms);     % compress by 2
    [ue, ~]  = expander(uc, nc, L);       % expand by 2 (same length as ud)

    uh = cell(1,3);
    for m = 1:3
        uh{m} = interpolate(ue, m, L);
        RMSE(k,m) = sqrt(mean((ud - uh{m}).^2));
    end

    if fs == 15
        % u(t) and its samples
        tt = linspace(0, 1, 1000);
        ut = 0.99.^tt .* (sin(4.4*pi*tt) - cos(1.4*pi*tt));
        figure; plot(tt, ut, 'b'); hold on;
        stem(n/fs, ud, 'r', 'filled'); grid on;
        xlabel('t (s)'); legend('u(t)', 'u_d[n]'); title('u(t) and samples, f_s = 15 Hz');

        % DTFT magnitude of u_d
        w  = linspace(-pi, pi, 2001);
        Ud = DTFT(ud, n, w);
        figure; plot(w/pi, abs(Ud), 'LineWidth', 1.2); grid on;
        xlabel('\omega / \pi'); ylabel('|U_d(e^{j\omega})|');
        title('Magnitude of DTFT of u_d[n]');

        % Reconstructions vs original
        figure; plot(n, ud, 'k-o', 'LineWidth', 1.2); hold on;
        plot(n, uh{1}, 'b--', n, uh{2}, 'r--', n, uh{3}, 'g--', 'LineWidth', 1.1);
        grid on; xlabel('n');
        legend('u_d[n]', names{:}); title('Reconstruction from u_c[n], f_s = 15 Hz');
    end
end

% RMSE table
T = array2table(RMSE, 'VariableNames', {'Ideal','Linear','Spline'}, ...
    'RowNames', strcat('fs=', string(fsList)));
disp(T);

figure; plot(fsList, RMSE, '-o', 'LineWidth', 1.2); grid on;
xlabel('f_s (Hz)'); ylabel('RMSE'); legend(names{:});
title('RMSE vs sampling frequency');

%% Functions
function X = DTFT(x, n, w)
    x = x(:).'; n = n(:); w = w(:).';
    X = x * exp(-1j * n * w);
end

function [y, ny] = compressor(x, nx, M)
    idx = find(mod(nx, M) == 0);
    y = x(idx); ny = nx(idx)/M;
end

function [y, ny] = expander(x, nx, L)
    ny = nx(1)*L : nx(end)*L;
    y = zeros(size(ny));
    y(mod(ny, L) == 0) = x;
end

function y = interpolate(xe, mode, L)
    xe = xe(:).';
    switch mode
        case 1
            m = -20*L:20*L; h = sinc(m/L); y = conv(xe, h, 'same');
        case 2
            m = -L:L; h = 1 - abs(m)/L; y = conv(xe, h, 'same');
        case 3
            xk = 1:L:length(xe);
            y = cubicSpline(xk, xe(xk), 1:length(xe));
    end
end

function yq = cubicSpline(x, y, xq)
    x = x(:); y = y(:); xq = xq(:);
    N = numel(x); h = diff(x);
    A = zeros(N); r = zeros(N,1);
    A(1,1) = 1; A(N,N) = 1;
    for i = 2:N-1
        A(i,i-1) = h(i-1); A(i,i) = 2*(h(i-1)+h(i)); A(i,i+1) = h(i);
        r(i) = 6*((y(i+1)-y(i))/h(i) - (y(i)-y(i-1))/h(i-1));
    end
    M = A \ r;
    k = min(max(sum(xq >= x.', 2), 1), N-1);
    hk = h(k); a = x(k+1)-xq; b = xq-x(k);
    yq = M(k).*a.^3./(6*hk) + M(k+1).*b.^3./(6*hk) ...
       + (y(k)./hk - M(k).*hk/6).*a + (y(k+1)./hk - M(k+1).*hk/6).*b;
    yq = yq.';
end