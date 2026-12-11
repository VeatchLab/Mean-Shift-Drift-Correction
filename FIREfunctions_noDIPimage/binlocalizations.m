%BINLOCALIZATIONS   Bin localizations into an image (DIPimage-free version)
%
% SYNOPSIS:
%   out = binlocalizations(positions, xsize, ysize, zm)
%
%   positions   N x 2 [x y] (more columns are ignored), in pixels
%   xsize, ysize  output size in super-resolution pixels ([] = from the data)
%   zm          zoom factor (default 1)
%
%   As FIREfunctions/binlocalizations.m: positions are shifted by +0.5, multiplied by zm
%   (in single precision, as there), kept if 0 <= x <= xsize and 0 <= y <= ysize, and counted
%   in pixel floor(x)+1, floor(y)+1 (points exactly on the upper edge go into the last pixel),
%   which is what the cHistRecon mex does. The output is a double array of size
%   ysize x xsize (rows = y, columns = x), like the dip_image returned by the original;
%   unlike cHistRecon (uint16) the counts do not saturate at 65535. No mex file is needed.

% Original: (C) Copyright 2012 Quantitative Imaging Group, Delft University of Technology,
% Robert Nieuwenhuizen. DIPimage-free port for the Mean Shift Drift Correction repository.

function out = binlocalizations(positions, xsize, ysize, zm)
if nargin < 2, xsize = []; end
if nargin < 3, ysize = []; end
if nargin < 4 || isempty(zm), zm = 1; end

if isempty(positions)
    if isempty(xsize) || isempty(ysize)
        error('No output image size can be defined.')
    else
        out = zeros(ysize, xsize);
        return
    end
end

positions = single(positions(:, 1:2));
positions = positions + 0.5;
positions = positions*zm;

if isempty(xsize)
    xsize = ceil(max(positions(:,1)));
end
if isempty(ysize)
    ysize = ceil(max(positions(:,2)));
end

keep = positions(:,1) >= 0 & positions(:,2) >= 0 & positions(:,1) <= xsize & positions(:,2) <= ysize;
positions = positions(keep, :);

ix = min(floor(double(positions(:,1))) + 1, xsize);
iy = min(floor(double(positions(:,2))) + 1, ysize);
out = accumarray([iy ix], 1, [ysize xsize]);
