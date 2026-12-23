clc; clear; close all;

I = imread('Flower.jpg');
if size(I,3) == 3, I = rgb2gray(I); end        % grayscale
I = double(I);

scales = [0.8 0.3; 1.1 1.8];                   % [sx sy]

figure; imshow(uint8(I)); title('Original (grayscale)');

for k = 1:size(scales,1)
    sx = scales(k,1); sy = scales(k,2);
    Ib = resizeImage(I, sx, sy, 'bilinear');
    Ic = resizeImage(I, sx, sy, 'bicubic');

    figure; imshow(uint8(Ib));
    title(sprintf('Bilinear, s_x=%.1f, s_y=%.1f, size %dx%d', sx, sy, size(Ib,2), size(Ib,1)));
    figure; imshow(uint8(Ic));
    title(sprintf('Bicubic, s_x=%.1f, s_y=%.1f, size %dx%d', sx, sy, size(Ic,2), size(Ic,1)));
end

%% Functions
function out = resizeImage(I, sx, sy, method)
% Resize grayscale image I by (sx, sy) using bilinear or bicubic interpolation
    [H, W] = size(I);
    Wn = round(W*sx); Hn = round(H*sy);
    [xp, yp] = meshgrid(1:Wn, 1:Hn);           % pixel coordinates in I'
    x = xp/sx; y = yp/sy;                      % corresponding coordinates in I
    x0 = floor(x); y0 = floor(y);

    switch method
        case 'bilinear'
            dx = x - x0; dy = y - y0;
            fb = (1-dx).*getPix(I,x0,y0)   + dx.*getPix(I,x0+1,y0);
            ft = (1-dx).*getPix(I,x0,y0+1) + dx.*getPix(I,x0+1,y0+1);
            out = (1-dy).*fb + dy.*ft;
        case 'bicubic'
            out = zeros(Hn, Wn);
            for i = -1:2
                for j = -1:2
                    out = out + getPix(I, x0+i, y0+j) .* R(x-(x0+i)) .* R(y-(y0+j));
                end
            end
    end
end

function v = getPix(I, xi, yi)
% I(xi, yi) with x = column, y = row; zero outside the image
    [H, W] = size(I);
    v  = zeros(size(xi));
    ok = xi>=1 & xi<=W & yi>=1 & yi<=H;
    v(ok) = I(sub2ind([H W], yi(ok), xi(ok)));
end

function r = R(t)
% Cubic kernel of Eq. (5)
    a = abs(t);
    r = (a<=1).*(1.5*a.^3 - 2.5*a.^2 + 1) ...
      + (a>1 & a<2).*(-0.5*a.^3 + 2.5*a.^2 - 4*a + 2);
end