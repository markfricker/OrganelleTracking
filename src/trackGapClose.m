function tracks = trackGapClose(tracks, detections, p)
%TRACKGAPCLOSE  Second-pass LAP gap closing over track segment endpoints.
%
%   tracks = trackGapClose(tracks, detections, p)
%
%   After frame-to-frame linking, track segments can be fragmented at
%   frames where a mitochondrion is temporarily invisible (bleaching, brief
%   out-of-focus movement, occlusion).  This function does a global second
%   pass: it pairs each track-segment *end* with compatible segment *starts*
%   within p.gapMax frames, solves a second LAP, and merges matched pairs.
%
%   Cost model
%     Displacement   - Euclidean distance between end position and the
%                      position linearly extrapolated from the track's
%                      terminal velocity, evaluated at the start frame of the
%                      candidate.  Scaled by gap length x p.gapCostScale.
%     Orientation    - Same angular metric as trackLinkLAP.
%
%   Any gap that would require displacement > p.maxDisplacement x gap x 1.5
%   is forbidden (Inf cost).
%
%   Candidate search is bucketed by frame (see below) rather than comparing
%   every end against every start -- for large track counts, building the
%   full nTracks x nTracks matrix (mostly Inf, since only nearby-frame pairs
%   are ever valid) makes assignDetectionsToTracks's Hungarian solver the
%   real bottleneck: it doesn't exploit sparsity, so a huge mostly-Inf
%   matrix is solved as if it were dense. Restricting the search to a
%   gapMax-wide frame window per end, then solving the LAP only over the
%   reduced set of tracks that actually have >=1 candidate, keeps the solve
%   proportional to the real gap-closing problem size.
%
%   INPUTS
%     tracks     : struct array from trackLinkLAP.
%     detections : [nT x 1] cell from trackDetectionsExtract (reserved for
%                  future per-frame orientation look-up at boundaries).
%     p          : parameter struct (see trackParamsDefault).
%
%   OUTPUT
%     tracks : struct array with merged segments and short tracks filtered
%              by p.minTrackLength.
%
%   Note: merged tracks inherit the *earlier* segment's id.  The later
%   segment is removed from the array.  Observations from the gap frames
%   are interpolated linearly and flagged with labelID = 0.

    if isempty(tracks)
        return
    end

    % detections reserved for future per-frame orientation look-up
    nTracks = numel(tracks);
    gapMax  = p.gapMax;
    maxDisp = p.maxDisplacement;
    scale   = p.gapCostScale;

    % Build index: endFrame and startFrame for each track segment.
    endFrames   = arrayfun(@(t) t.frames(end),  tracks);
    startFrames = arrayfun(@(t) t.frames(1),    tracks);

    % Bucket track starts by frame so each end only scans a gapMax-wide
    % window of frames, not every other track.
    maxFrame = max(startFrames);
    startsByFrame = cell(maxFrame, 1);
    for s = 1:nTracks
        f = startFrames(s);
        startsByFrame{f} = [startsByFrame{f}, s];
    end

    % Collect valid (end, start) candidate pairs and their costs.
    candE    = zeros(0, 1);
    candS    = zeros(0, 1);
    candCost = zeros(0, 1);

    for e = 1:nTracks
        vx = tracks(e).vx(end);
        vy = tracks(e).vy(end);
        if isnan(vx), vx = 0; end
        if isnan(vy), vy = 0; end

        for gap = 1:(gapMax + 1)
            f = endFrames(e) + gap;
            if f > maxFrame, break; end
            candidates = startsByFrame{f};
            if isempty(candidates), continue; end

            predX = tracks(e).x(end) + vx * gap;
            predY = tracks(e).y(end) + vy * gap;
            maxAllowed = maxDisp * gap * 1.5;

            for s = candidates
                if s == e, continue, end

                dx = tracks(s).x(1) - predX;
                dy = tracks(s).y(1) - predY;
                dist = hypot(dx, dy);
                if dist > maxAllowed
                    continue
                end

                cDisp   = (dist / maxDisp)^2;
                dTheta  = mod(abs(tracks(s).orientation(1) - tracks(e).orientation(end)), 180);
                dTheta  = min(dTheta, 180 - dTheta);
                cOrient = (dTheta / 90)^2;
                c = (p.wDisp * cDisp + p.wOrient * cOrient) * (scale ^ (gap - 1));
                if isnan(c), continue, end

                candE(end+1, 1)    = e;    %#ok<AGROW>
                candS(end+1, 1)    = s;    %#ok<AGROW>
                candCost(end+1, 1) = c;    %#ok<AGROW>
            end
        end
    end

    % Solve the LAP only over tracks that actually have >=1 candidate.
    if isempty(candE)
        assignments = zeros(0, 2);
    else
        activeE = unique(candE);
        activeS = unique(candS);
        eIdx = zeros(nTracks, 1); eIdx(activeE) = 1:numel(activeE);
        sIdx = zeros(nTracks, 1); sIdx(activeS) = 1:numel(activeS);

        cost = inf(numel(activeE), numel(activeS));
        linIdx = sub2ind(size(cost), eIdx(candE), sIdx(candS));
        cost(linIdx) = candCost;

        [assignSub, ~, ~] = assignDetectionsToTracks(cost, p.costNonAssignment);
        assignments = [activeE(assignSub(:,1)), activeS(assignSub(:,2))];
    end

    % Merge matched pairs (earlier segment absorbs later segment).
    toDelete = false(nTracks, 1);
    for r = 1:size(assignments, 1)
        e = assignments(r, 1);   % end track (earlier)
        s = assignments(r, 2);   % start track (later)
        if toDelete(e) || toDelete(s), continue, end

        gap = startFrames(s) - endFrames(e);

        % Interpolate gap frames.
        [gapFrames, gapX, gapY, gapVx, gapVy] = interpolateGap( ...
            tracks(e), tracks(s), gap);

        % Append gap + start-track observations to end track.
        tracks(e) = appendSegment(tracks(e), gapFrames, gapX, gapY, ...
            gapVx, gapVy, tracks(s));

        toDelete(s) = true;
    end

    tracks(toDelete) = [];

    % Filter by minimum track length.
    lengths = arrayfun(@(t) numel(t.frames), tracks);
    tracks(lengths < p.minTrackLength) = [];
end

% -------------------------------------------------------------------------

function [gf, gx, gy, gvx, gvy] = interpolateGap(tEnd, tStart, gap)
    % Linear interpolation of position across the gap.
    nGap = gap - 1;
    if nGap == 0
        gf = []; gx = []; gy = []; gvx = []; gvy = [];
        return
    end
    frac  = (1:nGap) / gap;
    gf    = tEnd.frames(end)  + (1:nGap);
    gx    = tEnd.x(end)   + frac * (tStart.x(1)   - tEnd.x(end));
    gy    = tEnd.y(end)   + frac * (tStart.y(1)    - tEnd.y(end));
    gvx   = repmat(tEnd.vx(end), 1, nGap);
    gvy   = repmat(tEnd.vy(end), 1, nGap);
end

function tEnd = appendSegment(tEnd, gf, gx, gy, gvx, gvy, tStart)
    % Gap frames (labelID = 0 = interpolated).
    nGap = numel(gf);
    if nGap > 0
        tEnd.frames      = [tEnd.frames,      gf];
        tEnd.x           = [tEnd.x,           gx];
        tEnd.y           = [tEnd.y,            gy];
        tEnd.vx          = [tEnd.vx,           gvx];
        tEnd.vy          = [tEnd.vy,           gvy];
        tEnd.speed       = [tEnd.speed,        hypot(gvx, gvy)];
        tEnd.area        = [tEnd.area,         repmat(mean(tEnd.area),      1, nGap)];
        tEnd.majorAxis   = [tEnd.majorAxis,    repmat(mean(tEnd.majorAxis), 1, nGap)];
        tEnd.minorAxis   = [tEnd.minorAxis,    repmat(mean(tEnd.minorAxis), 1, nGap)];
        tEnd.aspectRatio = [tEnd.aspectRatio,  repmat(mean(tEnd.aspectRatio),1,nGap)];
        tEnd.orientation = [tEnd.orientation,  repmat(tEnd.orientation(end),1, nGap)];
        tEnd.eccentricity= [tEnd.eccentricity, repmat(mean(tEnd.eccentricity),1,nGap)];
        tEnd.labelID     = [tEnd.labelID,      zeros(1, nGap, 'uint16')];
    end

    % tStart's own first observation carries vx=vy=NaN (createTrack sets
    % this for "no prior point yet" -- true while it was its own
    % independent track segment, but false now: this frame is about to
    % become an INTERIOR point of the merged track, with a perfectly good
    % preceding point available (the last gap-interpolated frame, or
    % tEnd's own last real point if there was no gap to interpolate).
    % Recompute it here so a merged track doesn't carry a stale mid-track
    % NaN -- otherwise any plot drawn against speed/velocity shows the
    % track as two disconnected segments even though frames/position are
    % perfectly continuous.
    if isnan(tStart.vx(1)) || isnan(tStart.vy(1))
        if nGap > 0
            prevX = gx(end); prevY = gy(end);
        else
            prevX = tEnd.x(end); prevY = tEnd.y(end);
        end
        tStart.vx(1)    = tStart.x(1) - prevX;
        tStart.vy(1)    = tStart.y(1) - prevY;
        tStart.speed(1) = hypot(tStart.vx(1), tStart.vy(1));
    end

    % Append start-segment observations.
    tEnd.frames      = [tEnd.frames,      tStart.frames];
    tEnd.x           = [tEnd.x,           tStart.x];
    tEnd.y           = [tEnd.y,            tStart.y];
    tEnd.vx          = [tEnd.vx,           tStart.vx];
    tEnd.vy          = [tEnd.vy,           tStart.vy];
    tEnd.speed       = [tEnd.speed,        tStart.speed];
    tEnd.area        = [tEnd.area,         tStart.area];
    tEnd.majorAxis   = [tEnd.majorAxis,    tStart.majorAxis];
    tEnd.minorAxis   = [tEnd.minorAxis,    tStart.minorAxis];
    tEnd.aspectRatio = [tEnd.aspectRatio,  tStart.aspectRatio];
    tEnd.orientation = [tEnd.orientation,  tStart.orientation];
    tEnd.eccentricity= [tEnd.eccentricity, tStart.eccentricity];
    tEnd.labelID     = [tEnd.labelID,      tStart.labelID];
end
