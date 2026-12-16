function [tracks, info] = trackRelinkTiered(tracks, labelStack, p)
%TRACKRELINKTIERED  Re-decide ambiguous links with evidence from both sides.
%
%   [tracks, info] = trackRelinkTiered(tracks, labelStack, p)
%
%   Tiered linking: the certain links are settled first, the ambiguous ones
%   are decided afterwards with more information than the frame-by-frame
%   linker had. Runs on the frame-to-frame tracks (trackLinkLAP or
%   trackLinkFwdBwd), before gap closing.
%
%   Why not simply pin the certain links and link again: the frame-by-frame
%   LAP already chose those links jointly with the rest, so fixing them
%   reproduces exactly the same optimum. What the linker lacked when it
%   made an ambiguous choice is (a) the FUTURE of each candidate -- where
%   it goes next, hence where it came from -- and (b) velocities not
%   polluted by the doubtful link itself.
%
%   Each round
%     1. Score every link (trackLinkConfidence).
%     2. Cut the tracks at their tier-3 (ambiguous) links -- never at a
%        link forced by p.pins (manual edits). The pieces between cuts are
%        made of clear (tier 1/2) links, so their velocities are clean.
%     3. At each frame transition t -> t+1 that had a cut, solve one LAP
%        between the pieces ENDING at t and the pieces STARTING at t+1
%        (cut ends and natural ends/starts alike). An object inside a
%        piece is spoken for: a fast stream can no longer take a static
%        neighbour that clearly continues itself. Cost of joining end E to
%        start S:
%          forward  error |S - (E + vE)|, vE = E's piece velocity (mean of
%                   its last <= 3 steps)
%          backward error |E - (S - vS)|, vS = S's piece velocity (mean of
%                   its first <= 3 steps)
%          d    = mean of the available errors (|S - E| when neither piece
%                 has a velocity)
%          deff = d x (1 - overlap(E, S)): touching is evidence for the
%                 join, never a requirement (as trackLinkConfidence)
%          cost = wDisp (deff/maxDisplacement)^2 + wOrient (axis angle)^2;
%                 deff > maxDisplacement is not a candidate
%     4. Repeat while the links change (p.relinkIterations rounds at most).
%
%   Pieces left unjoined become tracks of their own (gap closing may still
%   join them across missing frames). Track ids are renumbered by start
%   frame when anything changed.
%
%   INPUTS
%     tracks     - frame-to-frame tracks (frames, x, y, labelID, vx, vy,
%                  orientation, ...), all fields row vectors
%     labelStack - [nY nX nT] labels the tracks were built on
%     p          - trackParamsDefault fields; uses maxDisplacement, wDisp,
%                  wOrient, costNonAssignment, relinkIterations (default 3),
%                  pins, and trackLinkConfidence's linkAmbiguityRatio,
%                  linkNoTouchWeight, linkExcludeLocked
%
%   OUTPUT
%     tracks - re-linked tracks, same fields (no link scores)
%     info   - iterations, nCut (per round), nChanged (links that differ
%              from the input), nTierBefore / nTierAfter (1x4 tier counts)

info = struct('iterations', 0, 'nCut', zeros(1,0), 'nChanged', 0, ...
    'nTierBefore', zeros(1,4), 'nTierAfter', zeros(1,4));
if isempty(tracks)
    return
end
maxIt = getf(p, 'relinkIterations', 3);
pins = getf(p, 'pins', []);
linkFields = {'linkConfidence','linkTier','linkTouching','linkOverlap', ...
    'linkPredError','linkAltDist','linkMargin'};
tracks = rmfield(tracks, intersect(fieldnames(tracks), linkFields));
startLinks = linkSet(tracks);
nStart = numel(tracks);
props = cell(size(labelStack, 3), 1);   % regionprops per frame, on demand

for it = 1:maxIt
    [scored, s] = trackLinkConfidence(tracks, labelStack, p);
    if it == 1
        info.nTierBefore = s.nTier;
    end
    [pieces, cutFrames] = cutAmbiguous(tracks, scored, pins);
    info.nCut(end+1) = numel(pieces) - numel(tracks);
    if isempty(cutFrames)
        break
    end
    info.iterations = it;
    [pieces, props] = rejoin(pieces, cutFrames, labelStack, props, p);
    before = linkSet(tracks);
    tracks = pieces;
    if isequal(linkSet(tracks), before)
        break
    end
end

finalLinks = linkSet(tracks);
info.nChanged = size(setdiff(finalLinks, startLinks, 'rows'), 1);
if info.nChanged > 0 || numel(tracks) ~= nStart
    [~, ord] = sort(arrayfun(@(t) t.frames(1), tracks));
    tracks = tracks(ord);
    for i = 1:numel(tracks)
        tracks(i).id = i;
    end
end
[~, s] = trackLinkConfidence(tracks, labelStack, p);
info.nTierAfter = s.nTier;
end

% -------------------------------------------------------------------------
function [pieces, cutFrames] = cutAmbiguous(tracks, scored, pins)
% Split every track at its tier-3 links (pinned links excepted)
pieces = tracks([]);
cutFrames = zeros(0,1);
for i = 1:numel(tracks)
    tr = tracks(i);
    n = numel(tr.frames);
    cut = find(scored(i).linkTier == 3);
    keep = false(size(cut));
    for k = 1:numel(cut)
        j = cut(k);
        keep(k) = isPinned(pins, tr.frames(j-1), tr.labelID(j-1), tr.labelID(j)) || ...
            tr.frames(j) - tr.frames(j-1) ~= 1;
    end
    cut = cut(~keep);
    bounds = [1, cut; cut - 1, n];
    for b = 1:size(bounds, 2)
        piece = slice(tr, bounds(1,b):bounds(2,b), n);
        if b > 1 && isfield(piece, 'vx')   % a new start has no velocity yet, as createTrack
            piece.vx(1) = NaN; piece.vy(1) = NaN;
            if isfield(piece, 'speed'), piece.speed(1) = NaN; end
        end
        pieces(end+1) = piece; %#ok<AGROW>
    end
    cutFrames = [cutFrames; tr.frames(cut - 1)']; %#ok<AGROW>
end
cutFrames = unique(cutFrames);
end

function tf = isPinned(pins, frame, la, lb)
tf = false;
for k = 1:numel(pins)
    if pins(k).frame == frame && pins(k).labelID == la && pins(k).labelID2 == lb
        tf = true;
        return
    end
end
end

function t = slice(t, idx, n)
f = fieldnames(t);
for k = 1:numel(f)
    v = t.(f{k});
    if ~strcmp(f{k}, 'id') && numel(v) == n && n > 1
        t.(f{k}) = v(idx);
    end
end
end

% -------------------------------------------------------------------------
function [pieces, props] = rejoin(pieces, cutFrames, labelStack, props, p)
maxDisp = p.maxDisplacement;
nT = size(labelStack, 3);
firstF = arrayfun(@(t) t.frames(1), pieces);
lastF  = arrayfun(@(t) t.frames(end), pieces);
nextOf = zeros(numel(pieces), 1);   % piece -> piece it continues into
for t = cutFrames(:)'
    if t >= nT, continue, end
    E = find(lastF == t);
    S = find(firstF == t + 1);
    if isempty(E) || isempty(S), continue, end
    props = ensureProps(props, labelStack, [t t+1]);
    cost = inf(numel(E), numel(S));
    for a = 1:numel(E)
        e = pieces(E(a));
        pe = [e.x(end) e.y(end)];
        vE = endVelocity(e);
        pixE = objPix(props, t, e.labelID(end));
        for b = 1:numel(S)
            s = pieces(S(b));
            ps = [s.x(1) s.y(1)];
            vS = startVelocity(s);
            errs = [];
            if all(isfinite(vE)), errs(end+1) = norm(ps - (pe + vE)); end %#ok<AGROW>
            if all(isfinite(vS)), errs(end+1) = norm(pe - (ps - vS)); end %#ok<AGROW>
            if isempty(errs), errs = norm(ps - pe); end
            pixS = objPix(props, t+1, s.labelID(1));
            o = 0;
            if ~isempty(pixE) && ~isempty(pixS)
                o = numel(intersect(pixE, pixS)) / min(numel(pixE), numel(pixS));
            end
            deff = mean(errs) * (1 - o);
            if deff > maxDisp, continue, end
            % the frame-to-frame linker's other terms, so that only the
            % prediction (both sides) and the locks differ from it
            cOrient = 0; cShape = 0; cArea = 0;
            if isfield(e, 'orientation') && isfield(s, 'orientation')
                dTh = mod(abs(s.orientation(1) - e.orientation(end)), 180);
                dTh = min(dTh, 180 - dTh);
                cOrient = (dTh / 90)^2;
            end
            if isfield(e, 'aspectRatio') && isfield(s, 'aspectRatio')
                cShape = min(abs(s.aspectRatio(1) - e.aspectRatio(end)) / 10, 1)^2;
            end
            if getf(p, 'useAreaCost', true) && isfield(e, 'area') && isfield(s, 'area') && e.area(end) > 0
                cArea = min(abs(s.area(1) - e.area(end)) / e.area(end), 1)^2;
            end
            c = p.wDisp * (deff / maxDisp)^2 + p.wOrient * cOrient + ...
                getf(p, 'wShape', 0) * cShape + getf(p, 'wArea', 0) * cArea + eps;
            if isfinite(c), cost(a, b) = c; end
        end
    end
    if ~any(isfinite(cost(:))), continue, end
    asg = assignDetectionsToTracks(cost, p.costNonAssignment);
    for r = 1:size(asg, 1)
        nextOf(E(asg(r,1))) = S(asg(r,2));
    end
end
% chain the joins: every piece that nothing continues into heads a track
isTarget = false(numel(pieces), 1);
isTarget(nextOf(nextOf > 0)) = true;
out = pieces([]);
for h = find(~isTarget)'
    tr = pieces(h);
    k = nextOf(h);
    while k > 0
        tr = appendPiece(tr, pieces(k));
        k = nextOf(k);
    end
    % velocities along the track as it now is (the linker's EMA, so an
    % uncut track keeps exactly the values it had)
    out(end+1) = smoothVelocity(tr, getf(p, 'velocityAlpha', 0.7)); %#ok<AGROW>
end
pieces = out;
end

function t = smoothVelocity(t, alpha)
% EMA velocity along the track, as trackLinkLAP: first observation NaN,
% second = the first step, then alpha x previous + (1-alpha) x step
if ~isfield(t, 'vx'), return, end
n = numel(t.frames);
vx = nan(1, n); vy = nan(1, n);
for j = 2:n
    sx = t.x(j) - t.x(j-1); sy = t.y(j) - t.y(j-1);
    if isnan(vx(j-1))
        vx(j) = sx; vy(j) = sy;
    else
        vx(j) = alpha * vx(j-1) + (1-alpha) * sx;
        vy(j) = alpha * vy(j-1) + (1-alpha) * sy;
    end
end
t.vx = vx; t.vy = vy;
if isfield(t, 'speed'), t.speed = hypot(vx, vy); end
end

function v = endVelocity(t)
n = numel(t.frames);
if n < 2, v = [NaN NaN]; return, end
k = min(3, n - 1);
v = [t.x(n) - t.x(n-k), t.y(n) - t.y(n-k)] / (t.frames(n) - t.frames(n-k));
end

function v = startVelocity(t)
n = numel(t.frames);
if n < 2, v = [NaN NaN]; return, end
k = min(3, n - 1);
v = [t.x(1+k) - t.x(1), t.y(1+k) - t.y(1)] / (t.frames(1+k) - t.frames(1));
end

function a = appendPiece(a, b)
% b follows a in the next frame: concatenate every per-observation field;
% b's first velocity is now the step from a's last position
if isfield(b, 'vx')
    b.vx(1) = b.x(1) - a.x(end);
    b.vy(1) = b.y(1) - a.y(end);
    if isfield(b, 'speed'), b.speed(1) = hypot(b.vx(1), b.vy(1)); end
end
na = numel(a.frames); nb = numel(b.frames);
f = fieldnames(a);
for k = 1:numel(f)
    if strcmp(f{k}, 'id'), continue, end
    va = a.(f{k}); vb = b.(f{k});
    if numel(va) == na && numel(vb) == nb
        a.(f{k}) = [reshape(va, 1, []), reshape(vb, 1, [])];
    end
end
end

function links = linkSet(tracks)
% [t0 la t1 lb] of every consecutive-observation link
links = zeros(0, 4);
for i = 1:numel(tracks)
    t = tracks(i);
    if numel(t.frames) < 2, continue, end
    links = [links; t.frames(1:end-1)' double(t.labelID(1:end-1))' ...
        t.frames(2:end)' double(t.labelID(2:end))']; %#ok<AGROW>
end
links = sortrows(links);
end

function props = ensureProps(props, labelStack, frames)
for t = frames
    if isempty(props{t})
        props{t} = regionprops(double(labelStack(:,:,t)), 'PixelIdxList');
        if isempty(props{t}), props{t} = struct('PixelIdxList', {}); end
    end
end
end

function px = objPix(props, t, lab)
px = [];
if lab >= 1 && lab <= numel(props{t})
    px = props{t}(lab).PixelIdxList;
end
end

function v = getf(s, field, default)
if isfield(s, field) && ~isempty(s.(field)), v = s.(field); else, v = default; end
end
