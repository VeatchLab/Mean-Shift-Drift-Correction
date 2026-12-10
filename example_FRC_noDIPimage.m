% example_FRC_noDIPimage.m -- FRC / FIRE resolution without DIPimage
% Computes the FIRE resolution of the NPC example data (Data/NPCdata.csv, before drift
% correction, lower-nucleus mask as in example_NPC.m) with the DIPimage-free functions in
% FIREfunctions_noDIPimage. No toolbox install and no mex files are needed (the Curve
% Fitting Toolbox is used for smoothing when available, as in the original).
% Also a check of the installation: with rng(1) the result should be
%   FIRE 16.5043 px = 82.52 nm, bounds 80.02 - 85.15 nm
% (identical to FIREfunctions with DIPimage 2.5 on the same input and seed).
% Do not put FIREfunctions and FIREfunctions_noDIPimage on the path at the same time:
% the functions have the same names.
repo = fileparts(mfilename('fullpath'));
addpath(fullfile(repo, 'FIREfunctions_noDIPimage'));
addpath(repo);   % frcplot.m

data = csvread(fullfile(repo, 'Data', 'NPCdata.csv'));   % x (nm), y (nm), frame
maskx = [34072 32489 32825 37526 41268 42659 43715 41652 38582 34360 34072];
masky = [38703 41390 44556 46331 45036 43597 40430 38607 37936 38607 38703];
d = data(inpolygon(data(:,1), data(:,2), maskx, masky), :);

pixelsize = 100;                      % nm per (camera) pixel unit used for the coordinates
coords = [d(:,1)/pixelsize - 300, d(:,2)/pixelsize - 300, d(:,3)];   % x, y in pixels; frame
superzoom = 20;                       % super-resolution pixels per pixel (5 nm)
szx = superzoom*200;                  % image size in super-resolution pixels
nblocks = 31;                         % time blocks for the random half-split
nreps = 1;                            % more repeats average over the random half-split

rng(1);
tic
[fire_value_px, frc_curve, fireH, fireL] = postoresolution(coords, szx, superzoom, nblocks, [], nreps);
fprintf('FIRE %.4f px = %.2f nm (bounds %.2f - %.2f nm), %d localizations, %.1f s\n', ...
    fire_value_px, fire_value_px*pixelsize/superzoom, fireH*pixelsize/superzoom, fireL*pixelsize/superzoom, size(coords,1), toc);
if usejava('desktop') || feature('ShowFigureWindows')
    frcplot(fire_value_px, fireL, fireH, pixelsize, superzoom, frc_curve)
end
