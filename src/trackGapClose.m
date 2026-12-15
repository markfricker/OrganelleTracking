function [tracks, events] = trackGapClose(tracks, detections, p)
%TRACKGAPCLOSE  Second-pass LAP gap closing over track segment endpoints.
%
%   tracks = trackGapClose(tracks, detections, p)
%   [tracks, events] = trackGapClose(tracks, detections, p)
%
%   With p.useMergeSplit = true the same LAP also offers u-track-style
%   merge and split candidates (Jaqaman et al. 2008, Nat Methods 5:695): a
%   segment END may join the MIDDLE of another track one frame later (the
%   two objects fused), and a segment START may come from the MIDDLE of
%   another track one frame earlier (a fragment budded off). Candidates are
%   gated on distance to the partner object and on area conservation
%   (p.mergeSplitAreaRange). Tracks are NOT joined by these events -- the
%   ending/starting track keeps its own id -- they are reported in events:
%     type         'merge' | 'split'
%     frame        merge: first frame of the fused object;
%                  split: first frame of the separate fragments
%     track        id of the track that ends (merge) / starts (split)
%     partner      id of the track that continues through the event
%     x, y         partner centroid at the fused frame (merge) / the
%                  parent frame (split), px
%     areaRatio    merged / summed parts (merge), summed parts / parent (split)
%     cost         LAP cost of the event
%     trackLabel   label of the ending object at frame-1 (merge) / the
%                  starting object at frame (split)
%     partnerLabel label of the partner at the fused / parent frame
%   Events whose track or partner is removed by p.minTrackLength are
%   dropped. events is empty when p.useMergeSplit is false.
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

    events = struct('type', {}, 'frame', {}, 'track', {}, 'partner', {}, ...
        'x', {}, 'y', {}, 'areaRatio', {}, 'cost', {}, ...
        'trackLabel', {}, 'partnerLabel', {});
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

    % Merge / split candidates (u-track style, p.useMergeSplit). They join
    % the same LAP as the gap closures, so an end competes between "the
    % object continues as that later start" and "the object fused into
    % that neighbouring track", and a start between "a reappearance" and
    % "a fragment budded off that track".
    %   merge: track e ends at frame f; track m has real observations at f
    %          and f+1. Column = middle point (m, f+1).
    %   split: track s starts at frame f; track m has real observations at
    %          f-1 and f. Row = middle point (m, f-1).
    % Gate: distance from e's predicted position (or s's first position)
    % to m's centroid, minus half m's major axis (so landing anywhere on
    % the fused/parent object costs ~0), must be <= maxDisplacement.
    % Area conservation: r = merged area / summed parts (merge) or summed
    % parts / parent area (split) must lie in p.mergeSplitAreaRange.
    % Cost = wDisp*(dEff/maxDisp)^2 * (r if r>1, else 1/r^2) -- the
    % u-track intensity-ratio penalty, applied to area.
    mrgE = zeros(0,1); mrgM = zeros(0,1); mrgObs = zeros(0,1); mrgCost = zeros(0,1); mrgR = zeros(0,1);
    splS = zeros(0,1); splM = zeros(0,1); splObs = zeros(0,1); splCost = zeros(0,1); splR = zeros(0,1);
    if getf(p, 'useMergeSplit', false)
        [mrgE, mrgM, mrgObs, mrgCost, mrgR, splS, splM, splObs, splCost, splR] = ...
            mergeSplitCandidates(tracks, p);
    end

    % Solve the LAP only over tracks that actually have >=1 candidate.
    % Rows: [active ends; split-source middle points]
    % Cols: [active starts; merge-target middle points]
    % Middle-point rows/cols are keyed (track, obs) and may receive at most
    % one event each, as in u-track.
    assignments = zeros(0, 2);
    pendingEv = zeros(0, 6);   % [isMerge, trackIdx, partnerIdx, obsIdxInPartner, cost, ratio]
    if ~isempty(candE) || ~isempty(mrgE) || ~isempty(splS)
        activeE = unique([candE; mrgE]);
        activeS = unique([candS; splS]);
        eIdx = zeros(nTracks, 1); eIdx(activeE) = 1:numel(activeE);
        sIdx = zeros(nTracks, 1); sIdx(activeS) = 1:numel(activeS);

        [mKey, ~, mCol] = unique([mrgM, mrgObs], 'rows');   % merge-target middle points
        [sKey, ~, sRow] = unique([splM, splObs], 'rows');   % split-source middle points
        nE = numel(activeE); nS = numel(activeS);
        nMk = size(mKey, 1); nSk = size(sKey, 1);

        cost = inf(nE + nSk, nS + nMk);
        if ~isempty(candE)
            cost(sub2ind(size(cost), eIdx(candE), sIdx(candS))) = candCost;
        end
        if ~isempty(mrgE)
            cost(sub2ind(size(cost), eIdx(mrgE), nS + mCol(:))) = mrgCost;
        end
        if ~isempty(splS)
            cost(sub2ind(size(cost), nE + sRow(:), sIdx(splS))) = splCost;
        end

        assignSub = solveByBlocks(cost, p.costNonAssignment);
        for r = 1:size(assignSub, 1)
            i = assignSub(r, 1); j = assignSub(r, 2);
            if i <= nE && j <= nS
                assignments(end+1, :) = [activeE(i), activeS(j)]; %#ok<AGROW>
            elseif i <= nE                       % end -> middle point: merge
                k = find(mrgE == activeE(i) & mCol(:) == j - nS, 1);
                pendingEv(end+1, :) = [1, mrgE(k), mrgM(k), mrgObs(k), mrgCost(k), mrgR(k)]; %#ok<AGROW>
            else                                 % middle point -> start: split
                k = find(splS == activeS(j) & sRow(:) == i - nE, 1);
                pendingEv(end+1, :) = [0, splS(k), splM(k), splObs(k), splCost(k), splR(k)]; %#ok<AGROW>
            end
        end
    end

    % Record events against the segments as they are now (positions and
    % labels), resolved to final track ids after the gap-closing merges.
    for r = 1:size(pendingEv, 1)
        a = pendingEv(r, 2); m = pendingEv(r, 3); o = pendingEv(r, 4);
        if pendingEv(r, 1)
            typ = 'merge';
            fr  = tracks(m).frames(o);                  % first frame of the fused object
            lab = tracks(a).labelID(end);               % at frame-1
        else
            typ = 'split';
            fr  = tracks(m).frames(o) + 1;              % first frame of the fragments
            lab = tracks(a).labelID(1);                 % at frame
        end
        % track / partner hold segment indices until resolved to ids below
        events(end+1) = struct('type', typ, 'frame', fr, 'track', a, 'partner', m, ...
            'x', tracks(m).x(o), 'y', tracks(m).y(o), ...
            'areaRatio', pendingEv(r, 6), 'cost', pendingEv(r, 5), ...
            'trackLabel', double(lab), 'partnerLabel', double(tracks(m).labelID(o))); %#ok<AGROW>
    end

    % Merge matched pairs (earlier segment absorbs later segment).
    % Process the latest links first so a chain e1 -> e2 -> e3 resolves
    % fully: e2 absorbs e3 before e1 absorbs e2. (In arbitrary order the
    % (e2, e3) link was skipped once e2 had been absorbed.)
    if ~isempty(assignments)
        [~, ord] = sort(endFrames(assignments(:, 1)), 'descend');
        assignments = assignments(ord, :);
    end
    owner = (1:nTracks)';      % segment index -> segment that absorbed it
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
        owner(s) = e;
    end

    % Resolve event segment indices to the final track ids (follow the
    % absorption chain to its root).
    for r = 1:numel(events)
        events(r).track   = tracks(rootOf(owner, events(r).track)).id;
        events(r).partner = tracks(rootOf(owner, events(r).partner)).id;
    end

    tracks(toDelete) = [];

    % Filter by minimum track length. Events whose track or partner is
    % filtered out are dropped with it.
    lengths = arrayfun(@(t) numel(t.frames), tracks);
    tracks(lengths < p.minTrackLength) = [];
    if ~isempty(events)
        keepIds = [tracks.id];
        events = events(ismember([events.track], keepIds) & ismember([events.partner], keepIds));
        [~, ord] = sort([events.frame]);
        events = events(ord);
    end
end

% -------------------------------------------------------------------------

function assignSub = solveByBlocks(cost, costNonAssignment)
    % Solve the LAP separately on each connected block of finite costs.
    % Rows/cols in different blocks never compete, so this gives the same
    % assignment as one solve, while the Hungarian solver (cubic in the
    % padded matrix size, and blind to sparsity) only sees small blocks.
    [nR, nC] = size(cost);
    [ri, ci] = find(isfinite(cost));
    if isempty(ri)
        assignSub = zeros(0, 2);
        return
    end
    G = graph(ri, nR + ci, [], nR + nC);
    comp = conncomp(G);
    blocks = unique(comp(unique([ri; nR + ci])));
    assignSub = zeros(0, 2);
    for b = blocks
        rr = find(comp(1:nR) == b);
        cc = find(comp(nR+1:end) == b);
        if isempty(rr) || isempty(cc), continue, end
        a = assignDetectionsToTracks(cost(rr, cc), costNonAssignment);
        assignSub = [assignSub; rr(a(:,1))', cc(a(:,2))']; %#ok<AGROW>
    end
end

function i = rootOf(owner, i)
    while owner(i) ~= i
        i = owner(i);
    end
end

function v = getf(s, field, default)
    if isfield(s, field) && ~isempty(s.(field)), v = s.(field); else, v = default; end
end

function [mrgE, mrgM, mrgObs, mrgCost, mrgR, splS, splM, splObs, splCost, splR] = ...
        mergeSplitCandidates(tracks, p)
    % Candidate merge (end -> middle point) and split (middle point ->
    % start) pairs; see the comment at the call site.
    maxDisp = p.maxDisplacement;
    rng     = getf(p, 'mergeSplitAreaRange', [0.6 1.6]);
    nTracks = numel(tracks);

    % Index real (non-interpolated) observations by frame: [track obs].
    nObs = arrayfun(@(t) numel(t.frames), tracks);
    obsTrack = repelem((1:nTracks)', nObs(:));
    obsIdx   = cell2mat(arrayfun(@(n) (1:n)', nObs(:), 'UniformOutput', false));
    obsFrame = [tracks.frames]';
    obsLabel = double([tracks.labelID]');
    isReal   = obsLabel > 0;
    maxFrame = max(obsFrame);
    byFrame  = accumarray(obsFrame(isReal), find(isReal), [maxFrame 1], @(v) {v}, {zeros(0,1)});
    obsX = [tracks.x]'; obsY = [tracks.y]';
    obsA = [tracks.area]'; obsMaj = [tracks.majorAxis]';

    mrgE = zeros(0,1); mrgM = mrgE; mrgObs = mrgE; mrgCost = mrgE; mrgR = mrgE;
    splS = mrgE; splM = mrgE; splObs = mrgE; splCost = mrgE; splR = mrgE;

    for a = 1:nTracks
        t = tracks(a);
        % ---- merge: a ends at f, fuses into m at f+1 ----
        f = t.frames(end);
        if f < maxFrame && t.labelID(end) > 0
            vx = t.vx(end); vy = t.vy(end);
            if isnan(vx), vx = 0; end
            if isnan(vy), vy = 0; end
            for g = byFrame{f + 1}'
                m = obsTrack(g); o = obsIdx(g);
                if m == a || o < 2 || tracks(m).frames(o-1) ~= f || tracks(m).labelID(o-1) == 0
                    continue
                end
                dEff = max(0, hypot(obsX(g) - (t.x(end) + vx), obsY(g) - (t.y(end) + vy)) - obsMaj(g)/2);
                if dEff > maxDisp, continue, end
                r = obsA(g) / (tracks(m).area(o-1) + t.area(end));
                if r < rng(1) || r > rng(2), continue, end
                mrgE(end+1,1) = a; mrgM(end+1,1) = m; mrgObs(end+1,1) = o; %#ok<AGROW>
                mrgCost(end+1,1) = costOf(p, dEff, maxDisp, r);                 %#ok<AGROW>
                mrgR(end+1,1) = r;                                              %#ok<AGROW>
            end
        end
        % ---- split: a starts at f, budded off m (present at f-1 and f) ----
        f = t.frames(1);
        if f > 1 && t.labelID(1) > 0
            for g = byFrame{f - 1}'
                m = obsTrack(g); o = obsIdx(g);
                if m == a || o == nObs(m) || tracks(m).frames(o+1) ~= f || tracks(m).labelID(o+1) == 0
                    continue
                end
                dEff = max(0, hypot(t.x(1) - obsX(g), t.y(1) - obsY(g)) - obsMaj(g)/2);
                if dEff > maxDisp, continue, end
                r = (tracks(m).area(o+1) + t.area(1)) / obsA(g);
                if r < rng(1) || r > rng(2), continue, end
                splS(end+1,1) = a; splM(end+1,1) = m; splObs(end+1,1) = o; %#ok<AGROW>
                splCost(end+1,1) = costOf(p, dEff, maxDisp, r);                 %#ok<AGROW>
                splR(end+1,1) = r;                                              %#ok<AGROW>
            end
        end
    end
end

function c = costOf(p, dEff, maxDisp, r)
    if r >= 1, pen = r; else, pen = 1 / r^2; end
    c = max(p.wDisp, eps) * (dEff / maxDisp)^2 * pen + eps;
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
