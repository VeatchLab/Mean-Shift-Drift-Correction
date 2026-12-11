%POSTORESOLUTION   Compute resolution from a list of localizations (DIPimage-free version)
%
% The resolution is computed by taking blocks of localizations and assigning
% them randomly to half data sets. The localizations in these sets are
% binned into 2 images from which the FRC curve and subsequently the
% resolution are computed.
%
% SYNOPSIS:
%   [resolution frc_out resolution_high resolution_low resolution_t] = postoresolution(positions,size,zoomfactor,blocks,timefractions,reps)
%
%   size
%      Size of the binned images
%   zoom
%      Pixels per unit distance in the positions list in the binned images
%   blocks
%      Number of time blocks into which the dataset is split.
%   timefractions
%      scalar: The acquisition time is split into timefractions blocks and
%              the resolution is computed for 1,2,...,timefractions blocks.
%      vector: The resolution is computed for each fraction of the
%              acquisition time specified in the vector.
%   reps
%      Number of times the FRC curve is computed for averaging
%
% DEFAULTS:
%   size : image edge corresponds to maximum coordinate
%   zoomfactor  = 1
%   blocks = 50
%   timefractions = 1
%   reps = 1 (no averaging)
%
% NOTES:
%   The third column of positions is assumed to contain time stamps of the
%   localizations. If positions only has 2 columns then the localizations
%   are assumed to be time-ordered.
%   The minimum number of time blocks is 2.
%   The FRC curve is random (random assignment of blocks to the two halves): use rng(...)
%   before the call for reproducible numbers.
%
% Same computation as FIREfunctions/postoresolution.m, without DIPimage (inputs are
% positional; empty [] gives the default). Differences, all in the resolution-vs-time
% output (5th output) only:
%   - with time stamps (3 columns), the time fractions now select by time stamp, as the
%     help text says (the original tested ndims(positions)==2, which is always true for a
%     matrix, so it always selected by input order);
%   - a plain for loop is used (the original used matlabpool, removed from MATLAB in R2015a).

% Original: (C) Copyright 2012 Quantitative Imaging Group, Delft University of Technology,
% Robert Nieuwenhuizen & Bernd Rieger, Oct 2012. DIPimage-free port for the Mean Shift Drift
% Correction repository.

function varargout = postoresolution(positions, sz, zm, nblocks, timefractions, reps)
if nargin < 2, sz = []; end
if nargin < 3 || isempty(zm), zm = 1; end
if nargin < 4 || isempty(nblocks), nblocks = 50; end
if nargin < 5, timefractions = []; end
if nargin < 6 || isempty(reps), reps = 1; end

if isempty(sz)
   % Use a square bounding box as output size
   sz = ceil(zm*max(max(positions(:,1:2))));
end

if reps > 1
    frc_out = 0;
    res_tmp = zeros(reps,1);
    for ii = 1:reps
        % Calculate the FRC curve
        frc_out_tmp = postofrc(positions,sz,zm,nblocks);
        % Calculate the resolution from the FRC curve
        res_tmp(ii) = frctoresolution(frc_out_tmp,sz);
        frc_out = frc_out + frc_out_tmp;
    end
    resolution = mean(res_tmp(res_tmp>0));
    frc_out  = frc_out./reps;
    % we do not divide by sqrt(reps) here as the repeats are correlated,
    % we keep it on the safe side this way (larger bounds).
    resolution_high = resolution-std(res_tmp);
    resolution_low = resolution+std(res_tmp);
else
    % Calculate the FRC curve
    frc_out = postofrc(positions,sz,zm,nblocks);
    % Calculate the resolution from the FRC curve
    [resolution, resolution_high, resolution_low] = frctoresolution(frc_out,sz);
end

varargout{1} = resolution;
varargout{2} = frc_out;
if nargout > 2
    varargout{3} = resolution_high;
end
if nargout > 3
    varargout{4} = resolution_low;
end

% Check if resolution vs time needs to be calculated
if nargout < 5
    if ~isempty(timefractions), fprintf('timefractions given, but not requested as output.\n'); end
    return;
end

%% Check that the variable timefractions is not trivial
if isempty(timefractions) || isequal(timefractions, 1)
    varargout{5} = resolution;
    return
end
if isempty(positions)
    fprintf(' -- Could not find the resolution --\n')
    varargout{5} = -ones(numel(timefractions), 1);
    return
end

% Prepare calculation of resolution vs time
if isscalar(timefractions)
    if timefractions > 1
        timefractions = (1:timefractions)/timefractions;
    end
else
    timefractions(timefractions > 1) = 1;
end
hastime = size(positions, 2) >= 3;
N = size(positions, 1);
if hastime, T = max(positions(:,3)); end
resolution_t = zeros(length(timefractions),1);

fprintf(' Computing FIRE versus time ...\n')
for nn = 1:length(timefractions)
    % Select positions up to given fractions of time
    if hastime
        positions_tmp = positions(positions(:,3) < timefractions(nn)*T, :);
    else
        positions_tmp = positions(1:ceil(timefractions(nn)*N), :);
    end
    if isempty(positions_tmp)
        resolution_t(nn) = -1;
        continue
    end
    res_tmp = zeros(reps,1);
    for ii = 1:reps
        frc_out = postofrc(positions_tmp,sz,zm,nblocks);
        res_tmp(ii) = frctoresolution(frc_out,sz);
    end
    resolution_t(nn) = mean(res_tmp(res_tmp>0));
end
varargout{5} = resolution_t;
