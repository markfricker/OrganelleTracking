function [tracks, mergeInfo, labelStack, events] = trackCompute(labelStack, p)
%TRACKCOMPUTE  Top-level organelle tracking from a segmented label stack.
%   Third output labelStack is the (possibly merge-resolved) label stack —
%   identical to the input unless p.resolveMerges split fused blobs.
%   Fourth output events lists merge (fusion) and split (fission) events
%   found by the gap-closing LAP when p.useMergeSplit is true (see
%   trackGapClose for the fields); empty otherwise.
%
%   tracks = trackCompute(labelStack, p)
%
%   Pipeline (with progress waitbar):
%     1. trackDetectionsExtract  - regionprops features per frame  (0-40%)
%     2. trackLinkLAP            - frame-to-frame LAP linking       (40-90%)
%     2b. trackRelinkTiered      - default on (p.useTieredRelink): ambiguous
%                                  links cut and re-decided from both sides
%     2c. trackBridgeFused       - optional (p.useFusedBridge): a stream
%                                  fused with a static object for a frame
%                                  or two is carried across (merge + split
%                                  events); fused objects go to the static
%     3. trackGapClose           - second-pass global gap closing   (90-100%)
%
%   A waitbar with a Cancel button is shown for the duration.  Cancelling
%   at any stage returns an empty tracks array without throwing an error.
%
%   INPUTS
%     labelStack : [nY nX nT] uint16 label matrix.
%                 Each frame contains objects labelled 1..N (0 = background).
%                 Single channel, single Z assumed -- extract the desired
%                 C/Z plane before calling.
%     p          : parameter struct (see trackParamsDefault for defaults).
%                  Missing fields are filled from trackParamsDefault.
%                  Optional p.pins: struct array of manually-corrected
%                  (frame, labelID) -> (frame+1, labelID2) assignments to
%                  force during LAP linking (see trackLinkLAP). Supported on
%                  both the plain LAP path and the p.useFwdBwd path (see
%                  trackLinkFwdBwd, which also transforms pins into
%                  backward-frame coordinates for its confirmation pass).
%
%   OUTPUT
%     tracks : struct array, one element per track (sorted by start frame).
%              Fields per track (all row vectors):
%
%       id            Unique integer.
%       frames        Frame indices (1-based).
%       x, y          Centroid (px).
%       vx, vy        Smoothed velocity (px/frame); NaN first observation.
%       speed         ||v|| in px/frame; NaN first observation.
%       speedUm       speed x pixelSize / frameInterval  (um/s).
%       area          Object area (px^2).
%       majorAxis     Major axis (px).
%       minorAxis     Minor axis (px).
%       aspectRatio   majorAxis / minorAxis.
%       orientation   Major-axis angle (deg, -90..90).
%       eccentricity  0 = circle, 1 = line.
%       labelID       Label value in labelStack (0 = gap-interpolated frame).
%       streaming     Logical flag: true at frames where speed > p.streamingThreshold.
%
%   Notes
%     Requires MATLAB Computer Vision Toolbox (assignDetectionsToTracks).

    p = mergeDefaults(p);

    nT = size(labelStack, 3);

    %% Create waitbar.
    wb = waitbar(0, sprintf('Tracking: extracting features (0 / %d frames)...', nT), ...
        'Name', 'Organelle Tracking', ...
        'CreateCancelBtn', 'setappdata(gcbf,''cancel'',true)');
    setappdata(wb, 'cancel', false);
    cleanupWb = onCleanup(@() closeWaitbar(wb));
    drawnow;       % force render before the computation loop
    figure(wb);    % bring waitbar to front (App Designer uifigure otherwise covers it)

    tracks = struct([]);
    events = struct('type', {}, 'frame', {}, 'track', {}, 'partner', {}, ...
        'x', {}, 'y', {}, 'areaRatio', {}, 'cost', {}, ...
        'trackLabel', {}, 'partnerLabel', {});
    mergeInfo = struct('nSplit', 0, 'frames', [], ...
        'splits', struct('frame', {}, 'hostLabel', {}, 'newLabel', {}, ...
                         'pHidden', {}, 'pHost', {}));

    try
        %% 1. Extract features (0 -> 0.40).
        detections = trackDetectionsExtract(labelStack, p, wb, 0.00, 0.40);

        %% 2. Frame-to-frame linking (0.40 -> 0.88).
        confirmedKeys = [];
        pins = getf(p, 'pins', []);
        if getf(p, 'useFwdBwd', false)
            waitbar(0.40, wb, 'Linking detections (forward + backward)...');
            [tracks, confirmedKeys] = trackLinkFwdBwd(detections, p, wb, 0.40, 0.88, pins);
        else
            waitbar(0.40, wb, 'Linking detections...');
            tracks = trackLinkLAP(detections, p, wb, 0.40, 0.88, pins);
        end

        if isempty(tracks)
            waitbar(1, wb, 'Done -- no tracks found.');
            return
        end

        %% 2b. Tiered re-linking (default on): ambiguous links re-decided
        %% with both sides' clean velocities (trackRelinkTiered).
        if getf(p, 'useTieredRelink', true)
            waitbar(0.86, wb, 'Re-deciding ambiguous links...');
            tracks = trackRelinkTiered(tracks, labelStack, p);
        end

        %% 2c. Fused-frame bridge (optional): a stream that fused with a
        %% static object for a frame or two is carried across, the fused
        %% objects go to the static track (trackBridgeFused).
        bridgeEvents = [];
        if getf(p, 'useFusedBridge', false)
            waitbar(0.87, wb, 'Bridging streams across fused frames...');
            [tracks, bridgeEvents] = trackBridgeFused(tracks, labelStack, p);
        end

        %% 3. Gap closing (0.88 -> 0.96).
        waitbar(0.88, wb, sprintf('Closing gaps across %d segments...', numel(tracks)));
        [tracks, events] = trackGapClose(tracks, detections, p);
        events = addBridgeEvents(events, bridgeEvents, tracks);

        if isempty(tracks)
            waitbar(1, wb, 'Done -- no tracks survived filtering.');
            return
        end

        %% 4. Apply confirmed field from fwd-bwd pass (if used).
        if ~isempty(confirmedKeys)
            waitbar(0.96, wb, 'Applying confirmation flags...');
            tracks = applyConfirmedField(tracks, confirmedKeys);
        end

        %% 4b. Resolve transient merges (optional): split fused blobs using
        %% temporally-interpolated seeds, then re-track on the updated stack.
        if p.resolveMerges
            waitbar(0.96, wb, 'Resolving transient merges...');
            [labelStack, mInfo] = trackResolveMerges(labelStack, tracks, p);
            mergeInfo = mInfo;
            if mInfo.nSplit > 0
                detections = trackDetectionsExtract(labelStack, p, wb, 0.96, 0.97);
                if p.useFwdBwd
                    [tracks, confirmedKeys] = trackLinkFwdBwd(detections, p, wb, 0.97, 0.985);
                else
                    tracks = trackLinkLAP(detections, p, wb, 0.97, 0.985);
                    confirmedKeys = [];
                end
                if getf(p, 'useTieredRelink', true)
                    tracks = trackRelinkTiered(tracks, labelStack, p);
                end
                bridgeEvents = [];
                if getf(p, 'useFusedBridge', false)
                    [tracks, bridgeEvents] = trackBridgeFused(tracks, labelStack, p);
                end
                [tracks, events] = trackGapClose(tracks, detections, p);
                events = addBridgeEvents(events, bridgeEvents, tracks);
                if ~isempty(confirmedKeys)
                    tracks = applyConfirmedField(tracks, confirmedKeys);
                end
            end
        end

        %% 5. Derived quantities (0.96 -> 1.00).
        waitbar(0.96, wb, 'Computing velocities and streaming flags...');
        umPerPxPerFrame = p.pixelSize / p.frameInterval;
        for i = 1:numel(tracks)
            tracks(i).speedUm   = tracks(i).speed * umPerPxPerFrame;
            tracks(i).streaming = tracks(i).speed > p.streamingThreshold;
        end

        %% 6. Sort by start frame.
        [~, ord] = sort(arrayfun(@(t) t.frames(1), tracks));
        tracks = tracks(ord);

        waitbar(1, wb, sprintf('Done -- %d tracks found.', numel(tracks)));
        pause(0.3);   % brief pause so user sees the final message

    catch ME
        if strcmp(ME.identifier, 'trackCompute:cancelled')
            % User pressed Cancel -- return empty silently.
            tracks = struct([]);
        else
            rethrow(ME);
        end
    end
end

% -------------------------------------------------------------------------

function closeWaitbar(wb)
    try
        if ishandle(wb)
            delete(wb);
        end
    catch
    end
end

function v = getf(s, field, default)
    if isfield(s, field) && ~isempty(s.(field)), v = s.(field); else, v = default; end
end

function events = addBridgeEvents(events, bEv, tracks)
    % Fused-frame bridge events name their tracks by one observation each
    % ([frame label]); after gap closing has merged and filtered tracks,
    % give them the final track ids. Events whose track or partner was
    % filtered out are dropped, as trackGapClose drops its own.
    if isempty(bEv) || isempty(tracks)
        return
    end
    obs = zeros(0, 3);   % [frame label trackId]
    for i = 1:numel(tracks)
        k = tracks(i).labelID > 0;
        obs = [obs; tracks(i).frames(k)', double(tracks(i).labelID(k))', ...
            repmat(tracks(i).id, nnz(k), 1)]; %#ok<AGROW>
    end
    idOf = @(key) obs(obs(:,1) == key(1) & obs(:,2) == key(2), 3);
    keep = false(1, numel(bEv));
    for r = 1:numel(bEv)
        a = idOf(bEv(r).trackKey); b = idOf(bEv(r).partnerKey);
        if isscalar(a) && isscalar(b) && a ~= b
            bEv(r).track = a; bEv(r).partner = b;
            keep(r) = true;
        end
    end
    bEv = rmfield(bEv(keep), {'trackKey', 'partnerKey'});
    if isempty(bEv)
        return
    end
    if isempty(events)
        events = bEv;
    else
        events = [events(:)', bEv(:)'];
    end
    [~, ord] = sort([events.frame]);
    events = events(ord);
end

function p = mergeDefaults(p)
    d = trackParamsDefault();
    fns = fieldnames(d);
    for k = 1:numel(fns)
        if ~isfield(p, fns{k})
            p.(fns{k}) = d.(fns{k});
        end
    end
    if ~isfield(p, 'streamingThreshold')
        p.streamingThreshold = 11;   % px/frame (~1 um/s at 90 nm/px, 0.4 s/frame)
    end
end
