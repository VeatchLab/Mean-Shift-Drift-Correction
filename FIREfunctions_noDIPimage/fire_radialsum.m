%FIRE_RADIALSUM   Radial sum of a 2D array, as DIPimage 2.x radialsum (default options)
%
% SYNOPSIS:
%   rs = fire_radialsum(in)
%
%   Sums the values of IN (real or complex) in rings of width 1 pixel around the center
%   pixel (floor(N/2)+1 in each dimension, the DIPimage origin, which is also where fftshift
%   puts the zero frequency). A pixel at distance r from the center goes into bin
%   floor(r)+1. The output is a row vector with floor(hypot(ceil(nrows/2), ceil(ncols/2)))+1
%   bins (for a square N x N image: floor(sqrt(2)*ceil(N/2))+1), as DIPimage returns.
%   Part of the DIPimage-free FIRE functions (FIREfunctions_noDIPimage); conventions checked
%   against DIPimage 2.5.

function rs = fire_radialsum(in)
[nr, nc] = size(in);
[c, r] = meshgrid((1:nc) - (floor(nc/2) + 1), (1:nr) - (floor(nr/2) + 1));
bin = floor(sqrt(r.^2 + c.^2)) + 1;
nbin = floor(hypot(ceil(nr/2), ceil(nc/2))) + 1;
if isreal(in)
    rs = accumarray(bin(:), double(in(:)), [nbin 1]).';
else
    rs = complex(accumarray(bin(:), double(real(in(:))), [nbin 1]), ...
                 accumarray(bin(:), double(imag(in(:))), [nbin 1])).';
end
