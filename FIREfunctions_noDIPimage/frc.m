%FRC   Compute FRC curve from 2 images (DIPimage-free version)
%
% First a Tukey window is applied to the 2 images, and subsequently the FRC
% curve is computed from the Fourier Transforms of the two images. The
% maximum frequency for which the FRC is computed is sqrt(1/2).
%
% SYNOPSIS:
%   frc_out = frc(in1,in2)
%
%   in1, in2  2D numeric arrays of the same size (rows = y, columns = x)
%   frc_out   row vector, FRC per ring of width 1 frequency pixel
%
% NOTES:
%   Non-square images are zero padded to make them square.
%   Same algorithm as FIREfunctions/frc.m, with plain MATLAB in place of the DIPimage
%   calls (xx/yy, ft, radialsum, extend): window coordinates and the frequency origin at
%   floor(N/2), rings as in DIPimage radialsum (fire_radialsum.m). The DIPimage ft is
%   unitary and centered; its normalization and the position of the spatial origin cancel
%   in the FRC (they scale, or multiply by the same phase, both transforms), so
%   fftshift(fft2(.)) gives the same curve.

% Original: (C) Copyright 2012 Quantitative Imaging Group, Delft University of Technology,
% Robert Nieuwenhuizen, Oct 2012. DIPimage-free port for the Mean Shift Drift Correction repository.

function frc_out = frc(in1, in2)
in1 = double(in1); in2 = double(in2);
[nr, nc] = size(in1);
if ~isequal(size(in2), [nr nc])
    error('Image 1 and image 2 have different image sizes.');
end

if ~any(in1(:)) || ~any(in2(:))
    frc_out = fire_radialsum(zeros(nr, nc));
    return;
end

% Compute mask in x-direction (DIPimage: x_im = xx(sz(1),sz(2))/sz(1), x along columns)
nfac = 8;                                                   % Image width / Width of edge region
x_im = repmat(((1:nc) - (floor(nc/2) + 1))/nc, nr, 1);
mask = 0.5 - 0.5*cos(pi*nfac*x_im);
mask(abs(x_im) < ((nfac-2)/(nfac*2))) = 1;

if nr == nc
    mask = mask.*rot90(mask);
    in1 = mask.*in1;
    in2 = mask.*in2;
else
    warning('frc:nonsquare', 'Images are not square.');
    % Compute mask in y-direction
    y_im = repmat((((1:nr) - (floor(nr/2) + 1))/nr)', 1, nc);
    mask_y = 0.5 - 0.5*cos(pi*nfac*y_im);
    mask_y(abs(y_im) < ((nfac-2)/(nfac*2))) = 1;
    mask = mask.*mask_y;
    in1 = mask.*in1;
    in2 = mask.*in2;
    % Make images square through zero padding, centers aligned as DIPimage extend does
    N = max(nr, nc);
    in1 = padsquare(in1, N);
    in2 = padsquare(in2, N);
end

% Fourier transform input images, zero frequency at floor(N/2)+1
in1 = fftshift(fft2(in1));
in2 = fftshift(fft2(in2));

% Compute fourier ring correlation curve
frc_num = real(fire_radialsum(in1.*conj(in2)));                              % Numerator
frc_denom = sqrt(abs(fire_radialsum(abs(in1).^2).*fire_radialsum(abs(in2).^2)));  % Denominator
frc_out = frc_num./frc_denom;                                                % FRC
frc_out(isnan(frc_out)) = 0;                                                 % Remove NaNs
end

function out = padsquare(in, N)
[nr, nc] = size(in);
out = zeros(N);
r0 = floor(N/2) - floor(nr/2); c0 = floor(N/2) - floor(nc/2);
out(r0 + (1:nr), c0 + (1:nc)) = in;
end
