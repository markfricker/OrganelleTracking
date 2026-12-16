function [tracks, summary] = trackLinkConfidence(tracks, labelStack, p)
%TRACKLINKCONFIDENCE  Score every frame-to-frame link of a track set.
%
%   [tracks, summary] = trackLinkConfidence(tracks, labelStack, p)
%
%   Scores links AFTER tracking, from the tracks and the label stack they
%   were built on, so it works the same on LAP, forward-backward,
%   gap-closed, re-tracked or hand-edited tracks.  A link joins
%   observation j-1 (object A, frame t0) to observation j (object B,
%   frame t1 > t0) of one track.
%
%   Evidence per link
%     touching   A and B touch or overlap (8-connected); consecutive
%                frames only: the object is continuous in space-time
%     overlap    |A n B| / min(|A|,|B|), 0..1
%     predError  distance (px) from A's predicted position to B. The
%                prediction is A + the track's smoothed velocity at A
%                (vx, vy: the predictor the LAP linker itself uses) x
%                (t1 - t0); A itself when there is no velocity yet
%     effective distance of a candidate C for A:
%                |C - prediction| x (1 - overlap(A, C)) -- an object
%                overlapping A completely scores 0, one not touching A
%                keeps its full distance. Touching is therefore strong
%                evidence for a candidate, but not a requirement.
%     altDist    effective distance (px) of the nearest COMPETITOR:
%                another object at t1 judged against A and its prediction,
%                or another object at t0 judged against B and its
%                back-prediction (B - the same velocity x (t1 - t0)),
%                whichever is closer; Inf when there is none
%     margin     1 - chosen effective distance / altDist, clipped 0..1:
%                1 = no competition, 0 = a competitor at least as good
%
%   Scores
%     linkConfidence  margin x (1 if touching, else p.linkNoTouchWeight)
%     linkTier        1 certain   : touching and altDist >= ratio x chosen
%                     2 moving    : not touching, altDist >= ratio x chosen
%                     3 ambiguous : a competitor within ratio x chosen
%                     4 gap       : gap-closed link (t1 - t0 > 1), or an
%                                   end that is a gap-interpolated position
%                                   (labelID 0); scored on margin only
%     (ratio = p.linkAmbiguityRatio, default 2; chosen = the chosen
%     object's effective distance, floored at 1 px so that exact
%     predictions are not judged on sub-pixel differences)
%
%   Two passes (p.linkExcludeLocked, default true): certain links are
%   settled first. Pass 1 scores every link against every other object;
%   pass 2 rescores with objects that are the destination (or source) of
%   ANOTHER track's tier-1 link removed from the competitors -- e.g. a
%   stationary mitochondrion that clearly continues itself no longer makes
%   a passing fast one ambiguous. Removing competitors never lowers a tier.
%
%   INPUTS
%     tracks     - trackCompute struct array (frames, x, y, labelID; vx,
%                  vy used when present)
%     labelStack - [nY nX nT] label stack the tracks were built on
%     p          - parameter struct; uses linkAmbiguityRatio (default 2),
%                  linkNoTouchWeight (default 0.75) and linkExcludeLocked
%                  (default true) when present
%
%   OUTPUT
%     tracks - the same tracks with row-vector fields aligned with frames
%              (first observation NaN / 0): linkConfidence, linkTier,
%              linkTouching, linkOverlap, linkPredError, linkAltDist,
%              linkMargin
%     summary - struct: nLinks, nTier (1x4 counts), meanConfidence,
%               nTierFirstPass (tier counts before locked objects were
%               removed from the competitors)

if nargin < 3 || isempty(p), p = struct(); end
summary = struct('nLinks', 0, 'nTier', zeros(1,4), 'meanConfidence', NaN, 'nTierFirstPass', zeros(1,4));
if isempty(tracks)
    return
end
% Pass 1: every other object is a potential competitor
[tracks, summary] = scoreLinks(tracks, labelStack, p, {}, {});
summary.nTierFirstPass = summary.nTier;
if getf(p, 'linkExcludeLocked', true)
    % Pass 2: settle the certain links first -- an object that is the
    % destination (or source) of ANOTHER track's tier-1 link is spoken for
    % and no longer competes. Exclusion only removes competitors, so no
    % tier gets worse.
    nT = size(labelStack, 3);
    lockedDst = repmat({zeros(0,2)}, nT, 1);   % [label trackIndex] at t1
    lockedSrc = repmat({zeros(0,2)}, nT, 1);   % [label trackIndex] at t0
    for i = 1:numel(tracks)
        for j = find(tracks(i).linkTier == 1)
            t1 = tracks(i).frames(j); t0 = tracks(i).frames(j-1);
            lockedDst{t1}(end+1,:) = [tracks(i).labelID(j) i];
            lockedSrc{t0}(end+1,:) = [tracks(i).labelID(j-1) i];
        end
    end
    [tracks, s2] = scoreLinks(tracks, labelStack, p, lockedDst, lockedSrc);
    s2.nTierFirstPass = summary.nTierFirstPass;
    summary = s2;
end
end

function [tracks, summary] = scoreLinks(tracks, labelStack, p, lockedDst, lockedSrc)
ratio = getf(p, 'linkAmbiguityRatio', 2);
wNoTouch = getf(p, 'linkNoTouchWeight', 0.75);
summary = struct('nLinks', 0, 'nTier', zeros(1,4), 'meanConfidence', NaN);
useLocks = ~isempty(lockedDst);

[nY, nX, nT] = size(labelStack);
% per-frame object centroids and pixel lists
props = cell(nT, 1);
cents = cell(nT, 1);
for t = 1:nT
    props{t} = regionprops(double(labelStack(:,:,t)), 'Centroid', 'PixelIdxList');
    if isempty(props{t})
        cents{t} = zeros(0,2);
    else
        cents{t} = vertcat(props{t}.Centroid);
        empty = cellfun(@isempty, {props{t}.PixelIdxList});
        cents{t}(empty,:) = Inf;   % label numbers with no object
    end
end
offs = [-nY-1, -nY, -nY+1, -1, 0, 1, nY-1, nY, nY+1];   % 8-neighbourhood, linear
hasV = isfield(tracks, 'vx') && isfield(tracks, 'vy');

allConf = [];
for i = 1:numel(tracks)
    tr = tracks(i);
    n = numel(tr.frames);
    conf = nan(1,n); tier = zeros(1,n); touch = false(1,n); ovl = nan(1,n);
    pe = nan(1,n); alt = nan(1,n); mg = nan(1,n);
    for j = 2:n
        t0 = tr.frames(j-1); t1 = tr.frames(j);
        dt = t1 - t0;
        A = [tr.x(j-1) tr.y(j-1)];
        B = [tr.x(j) tr.y(j)];
        vel = [0 0];
        if hasV && ~any(isnan([tr.vx(j-1) tr.vy(j-1)]))
            vel = [tr.vx(j-1) tr.vy(j-1)];
        end
        pred = A + vel * dt;
        pe(j) = norm(B - pred);
        la = tr.labelID(j-1); lb = tr.labelID(j);
        isGap = dt > 1 || la <= 0 || lb <= 0 || t1 > nT;
        pa = objPix(props, t0, la);
        pb = objPix(props, t1, lb);
        if ~isGap && ~isempty(pa) && ~isempty(pb)
            ovl(j) = overlapFrac(pa, pb);
            touch(j) = ovl(j) > 0 || adjacent(pa, pb, offs, nY*nX);
        end
        ovlAB = ovl(j); if isnan(ovlAB), ovlAB = 0; end
        chosen = max(pe(j) * (1 - ovlAB), 1);
        % competitors: other objects at t1 against A / prediction, and
        % other objects at t0 against B / back-prediction
        exclF = lb; exclB = la;
        if useLocks && t1 <= nT
            exclF = [exclF; lockedDst{t1}(lockedDst{t1}(:,2) ~= i, 1)]; %#ok<AGROW> rebuilt per link
            exclB = [exclB; lockedSrc{t0}(lockedSrc{t0}(:,2) ~= i, 1)]; %#ok<AGROW>
        end
        dF = competitor(props, cents, t1, exclF, pred, pa, nT);
        dB = competitor(props, cents, t0, exclB, B - vel * dt, pb, nT);
        alt(j) = min(dF, dB);
        if isinf(alt(j))
            mg(j) = 1;
        else
            mg(j) = min(max(1 - chosen / max(alt(j), eps), 0), 1);
        end
        clear0 = alt(j) >= ratio * chosen;
        if isGap
            tier(j) = 4;
            conf(j) = mg(j) * wNoTouch;
        elseif ~clear0
            tier(j) = 3;
            conf(j) = mg(j) * (touch(j) + ~touch(j) * wNoTouch);
        elseif touch(j)
            tier(j) = 1;
            conf(j) = mg(j);
        else
            tier(j) = 2;
            conf(j) = mg(j) * wNoTouch;
        end
    end
    tracks(i).linkConfidence = conf;
    tracks(i).linkTier = tier;
    tracks(i).linkTouching = touch;
    tracks(i).linkOverlap = ovl;
    tracks(i).linkPredError = pe;
    tracks(i).linkAltDist = alt;
    tracks(i).linkMargin = mg;
    allConf = [allConf, conf(2:end)]; %#ok<AGROW>
    for k = 1:4
        summary.nTier(k) = summary.nTier(k) + nnz(tier == k);
    end
end
summary.nLinks = sum(summary.nTier);
summary.meanConfidence = mean(allConf, 'omitnan');
end

function d = competitor(props, cents, t, excluded, xy, ownPix, nT)
% smallest effective distance |C - xy| x (1 - overlap(ownPix, C)) over the
% objects C present at frame t, other than the excluded labels (the
% link's own object, and in pass 2 objects locked by other tracks)
d = Inf;
if t < 1 || t > nT || isempty(cents{t})
    return
end
dist = sqrt(sum((cents{t} - xy).^2, 2));
cand = find(isfinite(dist));   % objects present in the frame
cand(ismember(cand, excluded)) = [];
for c = cand(:)'
    if isempty(ownPix)
        e = dist(c);
    else
        o = overlapFrac(ownPix, props{t}(c).PixelIdxList);
        e = dist(c) * (1 - o);
    end
    d = min(d, e);
end
end

function px = objPix(props, t, lab)
px = [];
if t >= 1 && t <= numel(props) && lab >= 1 && lab <= numel(props{t})
    px = props{t}(lab).PixelIdxList;
end
end

function f = overlapFrac(pa, pb)
f = numel(intersect(pa, pb)) / min(numel(pa), numel(pb));
end

function tf = adjacent(pa, pb, offs, nPix)
nb = pa(:) + offs;
nb = nb(nb >= 1 & nb <= nPix);
tf = any(ismember(pb, nb));
end

function v = getf(s, field, default)
if isfield(s, field) && ~isempty(s.(field)), v = s.(field); else, v = default; end
end
