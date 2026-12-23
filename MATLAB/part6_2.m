clc; clear; close all;

I = imread('Flower.jpg');
if size(I,3) == 3, I = rgb2gray(I); end
I = double(I);
s = 0.8;

%% Downsize and reconstruct with each method
resizedImage_bilinear = resizeImage(I, s, s, 'bilinear');
resizedImage_bicubic  = resizeImage(I, s, s, 'bicubic');
reconBilinear = resizeImage(resizedImage_bilinear, 1/s, 1/s, 'bilinear');
reconBicubic  = resizeImage(resizedImage_bicubic,  1/s, 1/s, 'bicubic');

fprintf('sizes: original %s, resized %s, reconstructed %s\n', ...
    mat2str(size(I)), mat2str(size(resizedImage_bilinear)), mat2str(size(reconBilinear)));

%% Metrics
rmse = @(a,b) sqrt(mean((a(:)-b(:)).^2));
A  = uint8(I);
Bl = uint8(max(min(round(reconBilinear),255),0));
Bc = uint8(max(min(round(reconBicubic ),255),0));

fprintf('Bilinear: RMSE = %.4f | PSNR = %.2f dB | SSIM = %.4f\n', ...
    rmse(I, reconBilinear), psnr(Bl, A), ssim(Bl, A));
fprintf('Bicubic : RMSE = %.4f | PSNR = %.2f dB | SSIM = %.4f\n', ...
    rmse(I, reconBicubic),  psnr(Bc, A), ssim(Bc, A));

%% Figures
figure; imshow(A); title('Original (grayscale)');
figure; imshow(uint8(resizedImage_bilinear)); title('Resized, bilinear, s = 0.8');
figure; imshow(uint8(resizedImage_bicubic));  title('Resized, bicubic, s = 0.8');
figure; imshow(Bl); title('Reconstructed, bilinear');
figure; imshow(Bc); title('Reconstructed, bicubic');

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