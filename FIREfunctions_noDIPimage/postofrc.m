%POSTOFRC   Calculate the FRC curve from localization data (DIPimage-free version)
%
% SYNOPSIS:
%   frc_out = postofrc(positions, sz, zm, nblocks)
%
% PARAMETERS:
%   positions   localizations, N x 2 [x y] or N x 3 [x y t], x and y in pixels
%   sz          size of the (square) super-resolution image, in super-resolution pixels
%               ([] = from the data)
%   zm          zoom factor: number of super-resolution pixels per pixel (default 1)
%   nblocks     number of time blocks the data are split into (default 50); each half data
%               set gets a random half of the blocks. For N x 2 input the blocks are
%               consecutive groups of localizations (in input order).
%
% OUTPUT:
%   frc_out     FRC curve (row vector)
%
%   Same as FIREfunctions/postofrc.m, without DIPimage (positional inputs only).

% Original: (C) Copyright 2012 Quantitative Imaging Group, Delft University of Technology,
% Robert Nieuwenhuizen. DIPimage-free port for the Mean Shift Drift Correction repository.

function frc_out = postofrc(positions, sz, zm, nblocks)
if nargin < 2, sz = []; end
if nargin < 3 || isempty(zm), zm = 1; end
if nargin < 4 || isempty(nblocks), nblocks = 50; end

if isempty(positions)
    if isempty(sz)
        error('No output image size can be defined.')
    else
        frc_out = zeros(1, ceil(sz/sqrt(2)));
        return
    end
end

if isempty(sz)
   sz = ceil(zm*max(max(positions(:,1:2))));
end

if nblocks < 2
    nblocks = 2;
    warning('postofrc:toofewblocks', 'Time series is split into 2 blocks.')
end

if size(positions, 2) == 2
    if nblocks > size(positions, 1)
        nblocks = size(positions, 1);
        warning('postofrc:toomanyblocks', 'Number of time blocks is larger than the number of localizations.')
    end
    blocksel = randperm(nblocks);
    blocksel = blocksel(1:ceil(nblocks/2));                             % Block numbers in the first half data set
    s = ceil((1:size(positions,1))/size(positions,1)*nblocks);          % Block numbers of the localizations
    s = ismember(s, blocksel);                                          % Localizations in the first half data set
else
    maxt = max(positions(:,3));
    positions(:,3) = ceil(positions(:,3)/maxt*nblocks);                 % Go from time stamps to block numbers of the localizations
    blocksel = randperm(nblocks);                                       % Shuffle block numbers
    blocksel = blocksel(1:ceil(nblocks/2));                             % Block numbers in the first half data set
    s = ismember(positions(:,3), blocksel);                             % Localizations in the first half data set
end

in1 = binlocalizations(positions(s, 1:2), sz, sz, zm);
in2 = binlocalizations(positions(~s, 1:2), sz, sz, zm);
frc_out = frc(in1, in2);
