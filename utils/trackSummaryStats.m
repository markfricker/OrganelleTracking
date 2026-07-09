function summaryOut = trackSummaryStats(tracks, pixelSize, frameInterval, code)
%TRACKSUMMARYSTATS  Per-track summary statistics characterising each
% track's motion, computed from the full continuous kinematic history
% (including gap-interpolated frames) produced by trackCompute.
%
%   summaryOut = trackSummaryStats(tracks, pixelSize, frameInterval, code)
%
%   Complements organelleTrackMetricsJoin (which produces one row per
%   track-frame observation, letting you look at the distribution of
%   instantaneous speed etc. across every frame of every track). This
%   instead reduces each track to ONE row describing its overall
%   behaviour -- duration, path length, net displacement, straightness/
%   confinement, radius of gyration, speed range, and fraction of time
%   spent streaming/confirmed/interpolated -- the standard battery used
%   to characterise organelle motility (stationary vs oscillating vs
%   directed/processive).
%
%   INPUTS
%     tracks         - struct array from trackCompute. Required fields:
%                      id, frames, x, y, speed, speedUm, streaming,
%                      labelID, area, aspectRatio, eccentricity.
%                      Optional: confirmed.
%     pixelSize      - um per pixel (same convention as trackParamsDefault).
%     frameInterval  - seconds per frame.
%     code           - filename string, stamped into each row (matches the
%                      "filename" convention used throughout the other
%                      analyzer*/track* stats tables).
%
%   OUTPUT  summaryOut - table, one row per track. Columns:
%     filename, frame        - track's first frame (lets this table plug
%                               into the app's generic frame/section/
%                               channel/cellID grouping machinery).
%     cellID                  - placeholder, always 1 (tracks aren't
%                               currently resolved per-cell); present only
%                               so grouping by cellID doesn't error when
%                               requested for this object.
%     trackID                 - t.id.
%     nFrames                 - track span in frames, including any
%                               gap-interpolated frames.
%     nFramesReal             - frames with a real detection (labelID>0).
%     duration                - nFrames-1 frames worth of time, seconds.
%     pathLengthPix/pathLength         - total distance travelled (px / um).
%     netDisplacementPix/netDisplacement - straight-line start-to-end
%                                          distance (px / um).
%     straightness            - netDisplacement / pathLength. 1 = perfectly
%                               directed motion, ~0 = confined/meandering.
%                               NaN if pathLength is 0 (track never moved).
%     radiusOfGyrationPix/radiusOfGyration - RMS distance from the track's
%                               own centroid; an alternative confinement
%                               measure that doesn't depend on start/end
%                               position (catches a track that wanders far
%                               but returns near its start).
%     meanSpeed/maxSpeed (px/frame), meanSpeedUm/maxSpeedUm (um/s).
%     fractionStreaming        - fraction of frames flagged streaming.
%     fractionConfirmed        - fraction of frames confirmed by both
%                               forward+backward linking passes; NaN if
%                               the track has no 'confirmed' field
%                               (p.useFwdBwd was off).
%     meanArea/meanAreaUm2, meanAspectRatio, meanEccentricity - average
%                               object shape while being tracked.
%
%   Not computed here: MSD-based diffusion coefficient / anomalous
%   diffusion exponent. That needs a proper log-log regression across
%   multiple lag times per track and is a bigger, separate piece of work
%   -- left for a future pass if wanted.

if isempty(tracks)
    summaryOut = table();
    return
end

n = numel(tracks);

filename = repmat({code}, n, 1);
frame    = arrayfun(@(t) t.frames(1), tracks)';
cellID   = ones(n, 1);
trackID  = arrayfun(@(t) t.id, tracks)';

nFrames     = arrayfun(@(t) numel(t.frames), tracks)';
nFramesReal = arrayfun(@(t) sum(t.labelID > 0), tracks)';
duration    = (nFrames - 1) * frameInterval;

pathLengthPix      = arrayfun(@(t) sum(hypot(diff(t.x), diff(t.y))), tracks)';
netDisplacementPix = arrayfun(@(t) hypot(t.x(end)-t.x(1), t.y(end)-t.y(1)), tracks)';
straightness = netDisplacementPix ./ pathLengthPix;
straightness(pathLengthPix == 0) = NaN;

radiusOfGyrationPix = arrayfun(@(t) sqrt(mean((t.x-mean(t.x)).^2 + (t.y-mean(t.y)).^2)), tracks)';

meanSpeed   = arrayfun(@(t) meanOrNaN(t.speed),   tracks)';
maxSpeed    = arrayfun(@(t) maxOrNaN(t.speed),    tracks)';
meanSpeedUm = arrayfun(@(t) meanOrNaN(t.speedUm), tracks)';
maxSpeedUm  = arrayfun(@(t) maxOrNaN(t.speedUm),  tracks)';

fractionStreaming = arrayfun(@(t) mean(t.streaming), tracks)';

fractionConfirmed = nan(n, 1);
for i = 1:n
    if isfield(tracks(i), 'confirmed') && ~isempty(tracks(i).confirmed)
        fractionConfirmed(i) = mean(tracks(i).confirmed);
    end
end

meanArea        = arrayfun(@(t) meanOrNaN(t.area),         tracks)';
meanAspectRatio = arrayfun(@(t) meanOrNaN(t.aspectRatio),  tracks)';
meanEccentricity = arrayfun(@(t) meanOrNaN(t.eccentricity), tracks)';

pathLength       = pathLengthPix * pixelSize;
netDisplacement  = netDisplacementPix * pixelSize;
radiusOfGyration = radiusOfGyrationPix * pixelSize;
meanAreaUm2      = meanArea * pixelSize^2;

summaryOut = table(filename, frame, cellID, trackID, nFrames, nFramesReal, duration, ...
    pathLengthPix, pathLength, netDisplacementPix, netDisplacement, straightness, ...
    radiusOfGyrationPix, radiusOfGyration, ...
    meanSpeed, maxSpeed, meanSpeedUm, maxSpeedUm, ...
    fractionStreaming, fractionConfirmed, ...
    meanArea, meanAreaUm2, meanAspectRatio, meanEccentricity);

end % trackSummaryStats


% =========================================================================
function m = meanOrNaN(x)
x = x(~isnan(x));
if isempty(x), m = NaN; else, m = mean(x); end
end

function m = maxOrNaN(x)
x = x(~isnan(x));
if isempty(x), m = NaN; else, m = max(x); end
end
