function [track, mitoCoM, extra, info] = trackMitometer3d(bw, intensity, calibration, params)
%TRACKMITOMETER3D  3D(+time) mitochondrial tracking via Mitometer's own
%published algorithm (Lefebvre et al. 2021, Nature Methods 18:1091),
%wrapped for AnalyzER's [nY nX nC nZ nT] anisotropic-voxel data.
%
%   [track, mitoCoM, extra, info] = trackMitometer3d(bw, intensity, calibration, params)
%
% Calls the UNMODIFIED vendored third-party function trackMitochondria3d
% (third party/Mitometer-main/Source Code/3D/) -- verified byte-identical
% to the original upstream package 2026-09-29 -- rather than editing it.
% Two corrections are applied around it, both external to the vendored code:
%
%   1. ISOTROPIC RESAMPLE (mask only). trackMitochondria3d's shape stats
%      (Volume/SurfaceArea/Solidity/PrincipalAxisLength) come from
%      regionprops3, which has no voxel-spacing input and assumes cubic
%      voxels. With real anisotropic data (e.g. 0.067x0.067x0.356 um) these
%      would be measurably distorted. This wrapper nearest-neighbour
%      upsamples the BINARY mask along Z to an isotropic grid before
%      connected-component analysis -- cheap, since it's a logical array.
%      Distance/dynamics calculations inside trackMitochondria3d/
%      getDynamics3d already correct for anisotropy via their own zRatio
%      factor and need no such treatment.
%   2. MEAN INTENSITY. trackMitochondria3d accepts an "ImOG" (original
%      intensity) argument but never references it anywhere in its body --
%      confirmed by reading the vendored file in full, present identically
%      in the pristine upstream package, not something introduced by this
%      integration. MeanIntensity/WeightedCentroid as Mitometer computes
%      them are against the binary mask itself (~1 for every object), not
%      real fluorescence. This wrapper recomputes a real MeanIntensityReal
%      per object from the actual intensity volume, using the exact
%      nearest-neighbour index map from step 1 to map each object's voxels
%      back to the native (non-resampled) grid -- so intensity data itself
%      is never resampled/interpolated.
%
% INPUTS
%   bw          - [nY nX nC nZ nT] logical. nC must be 1 (single
%                 already-selected organelle channel) and nZ must be > 1
%                 (genuine 3D) -- both checked explicitly, not assumed via
%                 squeeze. Native (anisotropic) voxel grid, e.g.
%                 app.images.organelleSegmented.
%   intensity   - [nY nX nC nZ nT] numeric, same size as bw. Real
%                 fluorescence intensity (e.g. app.images.organelleEnhanced),
%                 used only for the MeanIntensityReal correction -- never
%                 resampled, never passed into trackMitochondria3d itself.
%   calibration - struct:
%                   .micronPerPixelXY  (required)
%                   .micronPerPixelZ   (required)
%                   .resampleFactor    (default 1; any XY resample already
%                                       applied upstream, e.g.
%                                       app.parameters.process.main.resample.factor)
%                   .secondsPerFrame   (default 1; only meaningful when nT>1)
%   params      - struct, all fields optional:
%                   .distanceThreshMicrons (default 4)
%                   .frameThreshSeconds    (default 1)
%                   .stdRange              (default 1)
%                   .weights               (default [] -> uniform 1/7 each;
%                                           only used directly when nT==1.
%                                           When nT>1 this wrapper mirrors
%                                           AnalyzER's own 2D integration's
%                                           2-pass pattern: a preliminary
%                                           uniform-weight run, then
%                                           getTrackingWeights3d on that
%                                           result, then the real run --
%                                           since trackMitochondria3d's
%                                           weight vector is 7 elements
%                                           [Volume MajAx MinAx Sol Surf Int
%                                           ZAx], not the 2D version's 6.)
%
% OUTPUTS
%   track   - Mitometer's own track struct array, straight from
%             trackMitochondria3d, plus a per-observation .MeanIntensityReal
%             field (cell array, one numeric row per track matching
%             .frame's length). The original .MeanIntensity field is left
%             untouched (Mitometer's own ~1-per-object value) so output can
%             still be diffed against the unmodified algorithm's behaviour.
%   mitoCoM - per-frame centre-of-mass, as returned by trackMitochondria3d.
%   extra   - full diagnostic struct, as returned by trackMitochondria3d.
%   info    - struct: numFrames, zRatio, nZOriginal, nZIsotropic, zIndexMap
%             (the nearest-neighbour isotropic-Z -> native-Z map used for
%             both the mask resample and the intensity correction).
%
% WHY numFrames==1 (today's static 3D data) IS SAFE, NOT A HACK
%   Traced through trackMitochondria3d/getDynamics3d directly (not assumed):
%   with one frame, the gap-closing while-loop's newList/lostList never
%   populate, fission/fusion's candidate-track lists come out empty, and
%   getDynamics3d's per-track loop range is empty for a length-1 track
%   (defaults to nan speed / 0 distance at index 1). Passing skipDyn=true
%   in that case additionally skips the (otherwise-empty-anyway)
%   fission/fusion block. The exact same code path becomes genuine 3D+time
%   tracking automatically once nT>1 data exists -- no rewiring needed.
%
% DEPENDENCIES (must be on the MATLAB path)
%   third party/Mitometer-main/Source Code/3D/  -- trackMitochondria3d,
%     getTrackingWeights3d (both unmodified vendored third-party code)
%
% See also: trackCompute (AnalyzER's own generic LAP tracker, 2D),
%   funcMitometerTracking (AnalyzER's 2D Mitometer integration, mlapp)

if nargin < 4, params = struct(); end
params = setDefault(params, 'distanceThreshMicrons', 4);
params = setDefault(params, 'frameThreshSeconds', 1);
params = setDefault(params, 'stdRange', 1);
params = setDefault(params, 'weights', []);

calibration = setDefault(calibration, 'resampleFactor', 1);
calibration = setDefault(calibration, 'secondsPerFrame', 1);

% --- input validation: explicit, not squeeze-inferred ----------------------
[nY, nX, nC, nZ, nT] = size(bw);
if nC ~= 1
    error('trackMitometer3d:multiChannel', ...
        'trackMitometer3d expects a single already-selected organelle channel (nC==1); got nC=%d.', nC);
end
if nZ <= 1
    error('trackMitometer3d:not3D', ...
        'trackMitometer3d requires genuine 3D input (nZ>1); got nZ=%d. Use the 2D Mitometer path instead.', nZ);
end
if ~isequal(size(intensity), size(bw))
    error('trackMitometer3d:sizeMismatch', ...
        'intensity must be the same size as bw; got %s vs %s.', ...
        mat2str(size(intensity)), mat2str(size(bw)));
end

bw        = reshape(bw,        nY, nX, nZ, nT);
intensity = reshape(intensity, nY, nX, nZ, nT);

micronPerPixelXY = calibration.micronPerPixelXY * calibration.resampleFactor;
micronPerPixelZ  = calibration.micronPerPixelZ;
zRatio = micronPerPixelZ / micronPerPixelXY;

% --- isotropic resample of the BINARY mask only, along Z --------------------
% Nearest-neighbour upsample via direct fancy-indexing: exact, invertible,
% no dependency on imresize3's internal geometric-transform convention.
nZiso = max(1, round(nZ * zRatio));
zIdx  = nnResampleIndex(nZ, nZiso);      % 1 x nZiso, each entry in 1..nZ

bwIso = bw(:, :, zIdx, :);               % [nY nX nZiso nT]

% Mitometer3D's own convention is [Y X T Z] (frame before Z) -- confirmed by
% reading trackMitochondria3d.m directly (frameIm(:,:,:) = Im(:,:,frameNum,:),
% frameIm sized from size(Im,4)), NOT AnalyzER's [Y X Z T].
ImIso = permute(bwIso, [1 2 4 3]);       % [nY nX nT nZiso]
ImOG  = permute(bwIso, [1 2 4 3]);       % trackMitochondria3d never reads ImOG
                                          % (verified) -- pass the same array
                                          % rather than the real intensity so
                                          % a future upstream fix that DOES
                                          % start reading it fails loudly on
                                          % a shape mismatch, not silently.

if nT == 1
    weights = params.weights;
    if isempty(weights), weights = ones(1, 7) / 7; end
    [track, mitoCoM, extra] = trackMitochondria3d(ImIso, ImOG, weights, ...
        micronPerPixelXY, calibration.secondsPerFrame, ...
        params.distanceThreshMicrons, params.frameThreshSeconds, ...
        micronPerPixelZ, params.stdRange, true);   % skipDyn=true: nothing to
                                                    % detect fission/fusion
                                                    % against with one frame
else
    % Mirror AnalyzER's own 2D integration's 2-pass pattern (see
    % funcMitometerTracking in the mlapp): preliminary uniform weights,
    % re-derive real weights from that run's own confident-assignment
    % costs, then the real run. 7 weights here (3D), not the 2D path's 6.
    weightsPrelim = ones(1, 7) / 7;
    [trackPrelim, ~, ~] = trackMitochondria3d(ImIso, ImOG, weightsPrelim, ...
        micronPerPixelXY, calibration.secondsPerFrame, ...
        params.distanceThreshMicrons, params.frameThreshSeconds, ...
        micronPerPixelZ, params.stdRange, true);

    weights = params.weights;
    if isempty(weights)
        [weights, ~] = getTrackingWeights3d(trackPrelim);
        if any(isnan(weights)), weights = weightsPrelim; end
    end

    [track, mitoCoM, extra] = trackMitochondria3d(ImIso, ImOG, weights, ...
        micronPerPixelXY, calibration.secondsPerFrame, ...
        params.distanceThreshMicrons, params.frameThreshSeconds, ...
        micronPerPixelZ, params.stdRange);   % skipDyn omitted (nargin==9):
                                              % fission/fusion runs for real
end

% --- MeanIntensityReal correction -------------------------------------------
% Map each object's voxels from the isotropic grid back to the native grid
% via zIdx (exact, since zIdx is the same forward map used to build bwIso),
% then gather real fluorescence from the untouched intensity volume.
for iTrk = 1:numel(track)
    nObs = numel(track(iTrk).frame);
    realMean = zeros(1, nObs);
    for iObs = 1:nObs
        idxIso = track(iTrk).VoxelIdxList{iObs};
        [yv, xv, zvIso] = ind2sub([nY, nX, nZiso], idxIso);
        % zIdx is a row vector, so MATLAB's "index shape follows the
        % vector being indexed" rule would silently return zvOrig as a row
        % even when zvIso (and yv/xv) are columns -- reshape explicitly so
        % sub2ind below always sees matching shapes regardless of orientation.
        zvOrig = reshape(zIdx(zvIso), size(zvIso));
        frameNum = track(iTrk).frame(iObs);
        origIdx = sub2ind([nY, nX, nZ], yv, xv, zvOrig);
        frameIntensity = intensity(:, :, :, frameNum);
        realMean(iObs) = mean(frameIntensity(origIdx));
    end
    track(iTrk).MeanIntensityReal = realMean;
end

info = struct('numFrames', nT, 'zRatio', zRatio, 'nZOriginal', nZ, ...
              'nZIsotropic', nZiso, 'zIndexMap', zIdx);
end

% =============================================================================
function idx = nnResampleIndex(nSrc, nDst)
%NNRESAMPLEINDEX  Pixel-centre-aligned nearest-neighbour index map.
% idx(i) is the source index (1..nSrc) nearest the centre of destination
% pixel i (1..nDst). Used both to build the isotropic mask (forward) and to
% map isotropic-grid voxels back to the native grid (the same idx, read as
% a lookup: zvOrig = idx(zvIso)).
srcPos = ((1:nDst) - 0.5) * (nSrc / nDst) + 0.5;
idx = min(max(round(srcPos), 1), nSrc);
end

function s = setDefault(s, field, value)
if ~isfield(s, field) || isempty(s.(field))
    s.(field) = value;
end
end
