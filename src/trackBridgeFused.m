function [tracks, events, info] = trackBridgeFused(tracks, labelStack, p)
%TRACKBRIDGEFUSED  Carry a stream across frames where it fused with a static object.
%
%   [tracks, events, info] = trackBridgeFused(tracks, labelStack, p)
%
%   A fast organelle passing over a static one is often segmented as ONE
%   object for a frame or two. Frame-to-frame linking then gets one of two
%   wrong shapes:
%     (a) the stream's track runs THROUGH the fused object (a "flip": fast,
%         one or two frames parked on the static object's spot, fast again)
%         while the static object's track ends just before and restarts
%         just after;
%     (b) the static object's track keeps the fused object while the
%         stream's track ends just before and a new one starts just after.
%   Either way the fix is the same: the fused frames belong to the static
%   object's track, the stream is carried across them at interpolated
%   positions (labelID 0, as gap closing does), and a merge event (stream
%   into static object, first fused frame) plus a split event (stream out,
%   first frame after) are reported.
%
%   Evidence required for a run of m fused frames t0+1..t3-1
%   (1 <= m <= p.bridgeMaxFrames):
%     stream  observed at t0 and t3 (not in the run), net speed
%             |P(t3) - P(t0)| / (t3 - t0) >= p.bridgeMinSpeedFraction x
%             p.maxDisplacement, and its straight path at every run frame
%             falls on (or within 2 px of) that frame's run object;
%     static  observed at t0 and t3 as objects that overlap the first and
%             last run objects -- the run sits on its spot.
%   Runs on frame-to-frame tracks (consecutive frames, no gap-closed
%   positions), before gap closing; repeated until nothing changes.
%
%   INPUTS
%     tracks     - trackLinkLAP / trackLinkFwdBwd / trackRelinkTiered tracks
%     labelStack - [nY nX nT] labels the tracks were built on
%     p          - uses maxDisplacement, bridgeMaxFrames (default 2),
%                  bridgeMinSpeedFraction (default 0.15), velocityAlpha
%
%   OUTPUT
%     tracks - re-assigned tracks (velocities recomputed along changed ones)
%     events - trackGapClose event fields (type, frame, track, partner, x,
%              y, areaRatio, cost NaN, trackLabel, partnerLabel) plus
%              trackKey / partnerKey = [frame label] of an observation of
%              each track, so the ids can be resolved after gap closing
%              renumbers or filters tracks (trackCompute does this)
%     info   - nThrough (shape a fixed), nAround (shape b fixed)

events = emptyEvents();
info = struct('nThrough', 0, 'nAround', 0);
if isempty(tracks)
    return
end
maxRun = getf(p, 'bridgeMaxFrames', 2);
vMin = getf(p, 'bridgeMinSpeedFraction', 0.15) * p.maxDisplacement;
alpha = getf(p, 'velocityAlpha', 0.7);
nT = size(labelStack, 3);
props = cell(nT, 1);

for pass = 1:5
    changed = false;
    T = num2cell(tracks(:));
    alive = true(numel(T), 1);
    used = false(numel(T), 1);
    [endAt, startAt] = endpointIndex(T, nT);

    % ---- shape (a): the stream's track runs through the fused objects ----
    for i = 1:numel(T)
        if used(i), continue, end
        tr = T{i};
        n = numel(tr.frames);
        for k1 = 2:n-1
            done = false;
            for m = 1:maxRun
                k2 = k1 + m - 1;
                if k2 + 1 > n, break, end
                t0 = tr.frames(k1-1); t3 = tr.frames(k2+1);
                if t3 - t0 ~= m + 1 || any(tr.labelID(k1-1:k2+1) <= 0), continue, end
                P0 = [tr.x(k1-1) tr.y(k1-1)]; P3 = [tr.x(k2+1) tr.y(k2+1)];
                if norm(P3 - P0) / (t3 - t0) < vMin, continue, end
                run = double(tr.labelID(k1:k2));
                props = ensureProps(props, labelStack, t0:t3);
                if ~pathThrough(labelStack, props, P0, P3, t0, run), continue, end
                % static partner: a track END at t0 and a track START at
                % t3 whose objects overlap the first / last run object
                e = partnerAt(endAt{t0}, T, props, t0, @(t) t.labelID(end), t0+1, run(1), i, used);
                s = partnerAt(startAt{t3}, T, props, t3, @(t) t.labelID(1), t3-1, run(end), i, used);
                if isempty(e) || isempty(s) || e == s, continue, end
                % static: e's end + run objects + s's start, as one track
                runObs = sliceObs(tr, k1:k2);
                T{e} = smoothVelocity(catObs(catObs(T{e}, runObs), T{s}), alpha);
                alive(s) = false;
                % stream: carried across at interpolated positions
                stream = catObs(catObs(sliceObs(tr, 1:k1-1), interpObs(tr, k1-1, k2+1, m)), ...
                    sliceObs(tr, k2+1:n));
                T{i} = smoothVelocity(stream, alpha);
                events = [events, eventPair(tr, k1-1, k2+1, runObs, T{e}, props)]; %#ok<AGROW>
                used([i e s]) = true;
                info.nThrough = info.nThrough + 1;
                changed = true; done = true;
                break
            end
            if done, break, end
        end
    end

    % ---- shape (b): the stream's track stops and restarts around them ----
    for a = 1:numel(T)
        if used(a) || ~alive(a), continue, end
        A = T{a};
        if A.labelID(end) <= 0, continue, end
        t0 = A.frames(end);
        for m = 1:maxRun
            t3 = t0 + m + 1;
            if t3 > nT, break, end
            P0 = [A.x(end) A.y(end)];
            best = []; bestErr = Inf;
            for b = startAt{t3}(:)'
                if b == a || used(b) || ~alive(b), continue, end
                B = T{b};
                P3 = [B.x(1) B.y(1)];
                if norm(P3 - P0) / (t3 - t0) < vMin, continue, end
                props = ensureProps(props, labelStack, t0:t3);
                % the run objects under the stream's path, all owned by one
                % static track present at t0 and t3
                [ok, owner] = ownerThrough(T, alive, labelStack, props, P0, P3, t0, t3, [a b]);
                if ~ok || used(owner), continue, end
                % prefer the restart whose speed best matches A's
                vA = 0;
                if isfield(A, 'vx') && ~isnan(A.vx(end)), vA = hypot(A.vx(end), A.vy(end)); end
                err = abs(norm(P3 - P0) / (t3 - t0) - vA);
                if err < bestErr, best = [b owner]; bestErr = err; end
            end
            if isempty(best), continue, end
            b = best(1); owner = best(2);
            B = T{b};
            O = T{owner};
            k1 = find(O.frames == t0 + 1, 1); k2 = find(O.frames == t3 - 1, 1);
            runObs = sliceObs(O, k1:k2);
            joined = catObs(A, B);   % temporary, to interpolate between them
            nA = numel(A.frames);
            stream = catObs(catObs(A, interpObs(joined, nA, nA+1, m)), B);
            T{a} = smoothVelocity(stream, alpha);
            alive(b) = false;
            events = [events, eventPair(joined, nA, nA+1, runObs, O, props)]; %#ok<AGROW>
            used([a b owner]) = true;
            info.nAround = info.nAround + 1;
            changed = true;
            break
        end
    end

    tracks = [T{alive}];
    if ~changed
        break
    end
end
end

% =========================================================================
function [endAt, startAt] = endpointIndex(T, nT)
endAt = repmat({zeros(0,1)}, nT, 1);
startAt = repmat({zeros(0,1)}, nT, 1);
for i = 1:numel(T)
    endAt{T{i}.frames(end)}(end+1,1) = i;
    startAt{T{i}.frames(1)}(end+1,1) = i;
end
end

function j = partnerAt(cands, T, props, t, labelOf, tRun, runLabel, self, used)
% the candidate track whose endpoint object at t overlaps run object
% runLabel at tRun (the static object sits under the fused one)
j = [];
best = 0;
for c = cands(:)'
    if c == self || used(c), continue, end
    lab = labelOf(T{c});
    if lab <= 0, continue, end
    o = overlapPix(objPix(props, t, lab), objPix(props, tRun, runLabel));
    if o > best
        best = o; j = c;
    end
end
end

function tf = pathThrough(labelStack, props, P0, P3, t0, run)
% the straight path P0 -> P3 lies on (or within 2 px of) each run object
tf = true;
t3 = t0 + numel(run) + 1;
for q = 1:numel(run)
    t = t0 + q;
    P = P0 + (P3 - P0) * (t - t0) / (t3 - t0);
    if ~nearObject(labelStack, props, P, t, run(q))
        tf = false;
        return
    end
end
end

function [ok, owner] = ownerThrough(T, alive, labelStack, props, P0, P3, t0, t3, exclude)
% the objects under the path at t0+1..t3-1 all belong to one track that is
% also present at t0 and t3 and overlaps the first / last of them
ok = false; owner = [];
[nY, nX, ~] = size(labelStack);
labs = zeros(1, t3 - t0 - 1);
for q = 1:numel(labs)
    t = t0 + q;
    P = P0 + (P3 - P0) * (t - t0) / (t3 - t0);
    r = min(max(round(P(2)), 1), nY); c = min(max(round(P(1)), 1), nX);
    labs(q) = double(labelStack(r, c, t));
    if labs(q) == 0, return, end
end
for i = 1:numel(T)
    if ~alive(i) || any(i == exclude), continue, end
    O = T{i};
    k = find(O.frames == t0, 1);
    if isempty(k) || k + numel(labs) + 1 > numel(O.frames), continue, end
    if O.frames(k + numel(labs) + 1) ~= t3, continue, end
    if ~isequal(double(O.labelID(k+1:k+numel(labs))), labs), continue, end
    if O.labelID(k) <= 0 || O.labelID(k + numel(labs) + 1) <= 0, continue, end
    if overlapPix(objPix(props, t0, O.labelID(k)), objPix(props, t0+1, labs(1))) > 0 && ...
            overlapPix(objPix(props, t3, O.labelID(k+numel(labs)+1)), objPix(props, t3-1, labs(end))) > 0
        ok = true; owner = i;
        return
    end
end
end

function tf = nearObject(labelStack, props, P, t, lab)
[nY, nX, ~] = size(labelStack);
r = min(max(round(P(2)), 1), nY); c = min(max(round(P(1)), 1), nX);
tf = labelStack(r, c, t) == lab;
if ~tf
    px = objPix(props, t, lab);
    if isempty(px), return, end
    [yy, xx] = ind2sub([nY nX], px);
    tf = min(hypot(xx - P(1), yy - P(2))) <= 2;
end
end

% =========================================================================
function ev = eventPair(stream, k0, k3, runObs, partner, props)
% merge (stream into the static object, first fused frame) and split
% (stream out, the frame after the last fused one); ids resolved later
ev = emptyEvents();
n = numel(runObs.frames);
aRun1 = objArea(props, runObs.frames(1), runObs.labelID(1));
aRunN = objArea(props, runObs.frames(n), runObs.labelID(n));
aS0 = stream.area(k0); aS3 = stream.area(k3);
kp0 = find(partner.frames == runObs.frames(1) - 1, 1);
kp3 = find(partner.frames == runObs.frames(n) + 1, 1);
aP0 = NaN; aP3 = NaN;
if ~isempty(kp0), aP0 = partner.area(kp0); end
if ~isempty(kp3), aP3 = partner.area(kp3); end
ev(1).type = 'merge';
ev(1).frame = runObs.frames(1);
ev(1).track = NaN; ev(1).partner = NaN;
ev(1).x = runObs.x(1); ev(1).y = runObs.y(1);
ev(1).areaRatio = aRun1 / (aS0 + aP0);
ev(1).cost = NaN;
ev(1).trackLabel = double(stream.labelID(k0));
ev(1).partnerLabel = double(runObs.labelID(1));
ev(1).trackKey = [stream.frames(k0) double(stream.labelID(k0))];
ev(1).partnerKey = [runObs.frames(1) double(runObs.labelID(1))];
ev(2).type = 'split';
ev(2).frame = runObs.frames(n) + 1;
ev(2).track = NaN; ev(2).partner = NaN;
ev(2).x = runObs.x(n); ev(2).y = runObs.y(n);
ev(2).areaRatio = (aS3 + aP3) / aRunN;
ev(2).cost = NaN;
ev(2).trackLabel = double(stream.labelID(k3));
ev(2).partnerLabel = double(runObs.labelID(n));
ev(2).trackKey = [stream.frames(k3) double(stream.labelID(k3))];
ev(2).partnerKey = [runObs.frames(n) double(runObs.labelID(n))];
end

function ev = emptyEvents()
ev = struct('type', {}, 'frame', {}, 'track', {}, 'partner', {}, ...
    'x', {}, 'y', {}, 'areaRatio', {}, 'cost', {}, ...
    'trackLabel', {}, 'partnerLabel', {}, 'trackKey', {}, 'partnerKey', {});
end

% =========================================================================
function t = sliceObs(t, idx)
n = numel(t.frames);
f = fieldnames(t);
for k = 1:numel(f)
    if strcmp(f{k}, 'id'), continue, end
    v = t.(f{k});
    if numel(v) == n
        t.(f{k}) = v(idx);
    end
end
end

function a = catObs(a, b)
na = numel(a.frames); nb = numel(b.frames);
f = fieldnames(a);
for k = 1:numel(f)
    if strcmp(f{k}, 'id'), continue, end
    va = a.(f{k}); vb = b.(f{k});
    if numel(va) == na && numel(vb) == nb
        a.(f{k}) = [reshape(va, 1, []), reshape(cast(vb, 'like', va), 1, [])];
    end
end
end

function g = interpObs(t, k0, k3, m)
% m interpolated observations between t's observations k0 and k3, as
% trackGapClose fills gaps: positions linear, labelID 0, the rest the mean
% of the two ends (orientation and logical flags: the first end)
n = numel(t.frames);
g = sliceObs(t, repmat(k0, 1, m));
frac = (1:m) / (m + 1);
f = fieldnames(t);
for k = 1:numel(f)
    if strcmp(f{k}, 'id'), continue, end
    v = t.(f{k});
    if numel(v) ~= n, continue, end
    switch f{k}
        case 'frames'
            g.frames = t.frames(k0) + (1:m);
        case {'x', 'y'}
            g.(f{k}) = v(k0) + frac * (v(k3) - v(k0));
        case 'labelID'
            g.labelID = zeros(1, m, 'like', v);
        case 'orientation'
        otherwise
            if isnumeric(v) && isfloat(v)
                g.(f{k}) = repmat((v(k0) + v(k3)) / 2, 1, m);
            end
    end
end
end

function t = smoothVelocity(t, alpha)
% the linker's EMA velocity along the track (first observation NaN)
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

% =========================================================================
function props = ensureProps(props, labelStack, frames)
for t = frames
    if t >= 1 && t <= numel(props) && isempty(props{t})
        pr = regionprops(double(labelStack(:,:,t)), 'PixelIdxList');
        if isempty(pr), pr = struct('PixelIdxList', {{}}); end
        props{t} = pr;
    end
end
end

function px = objPix(props, t, lab)
px = [];
if t >= 1 && t <= numel(props) && lab >= 1 && lab <= numel(props{t})
    px = props{t}(lab).PixelIdxList;
end
end

function a = objArea(props, t, lab)
a = numel(objPix(props, t, lab));
end

function o = overlapPix(pa, pb)
o = 0;
if ~isempty(pa) && ~isempty(pb)
    o = numel(intersect(pa, pb)) / min(numel(pa), numel(pb));
end
end

function v = getf(s, field, default)
if isfield(s, field) && ~isempty(s.(field)), v = s.(field); else, v = default; end
end
