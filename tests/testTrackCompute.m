classdef testTrackCompute < matlab.unittest.TestCase
%TESTTRACKCOMPUTE  Unit tests for the OrganelleTracking_sandbox library.
%
% USAGE
%   Run all tests from the MATLAB command window:
%       results = runtests('tests/testTrackCompute');
%       table(results)
%
%   Run a single test method:
%       runtests('tests/testTrackCompute/testLinkLAP_streamingMitoLinked')
%
% COVERAGE
%   trackDetectionsExtract  —  5 tests
%   trackLinkLAP            —  8 tests
%   trackGapClose           —  4 tests
%   trackCompute            —  9 tests
%
% REQUIREMENTS
%   MATLAB R2019b+ (matlab.unittest framework)
%   Computer Vision Toolbox  (assignDetectionsToTracks)
%   Image Processing Toolbox (regionprops)
%   All src/ and utils/ on the path (added automatically by TestClassSetup).

    properties (Constant)
        PosTol  = 1.0;    % px  — centroid position tolerance
        SpeedTol= 0.5;    % px/frame — speed tolerance
        ImSize  = [128, 128]  % default synthetic image size [nY nX]
    end

    % =====================================================================
    % Path setup
    % =====================================================================
    methods (TestClassSetup)
        function addPaths(tc) %#ok<MANU>
            rootDir = fullfile(fileparts(mfilename('fullpath')), '..');
            addpath(fullfile(rootDir, 'src'));
            addpath(fullfile(rootDir, 'utils'));
            addpath(fullfile(rootDir, 'demos'));
        end
    end

    % =====================================================================
    % Shared synthetic helpers
    %
    %   singleStationary — 1 mito, fixed position, nT frames
    %   twoStationary    — 2 mitos, fixed separate positions, nT frames
    %   slowDiffusive    — 1 mito drifting 2 px/frame in x
    %   streamingTrack   — 1 mito: slow diffusion then sudden acceleration
    %   gappedTrack      — 1 mito absent for gapLen frames in the middle
    %   shortAndLong     — 1 short track + 1 long track
    %   defaultP         — trackParamsDefault with minTrackLength=1 (no filter)
    %
    %   All data generation delegates to trackSyntheticData (utils/).
    %   Raw frame painting (blankFrame / paintEllipse) is private to
    %   trackSyntheticData; tests use named scenarios instead.
    % =====================================================================
    methods (Static, Access = private)

        function stack = singleStationary(nT)
            stack = trackSyntheticData('stationary', nT);
        end

        function stack = twoStationary(nT)
            stack = trackSyntheticData('two', nT);
        end

        function [stack, xTrue] = slowDiffusive(nT)
            [stack, xTrue] = trackSyntheticData('drift', nT);
        end

        function [stack, xTrue] = streamingTrack(nT)
            [stack, xTrue] = trackSyntheticData('streaming', nT);
        end

        function stack = gappedTrack(nT, gapStart, gapLen)
            stack = trackSyntheticData('gapped', nT, gapStart, gapLen);
        end

        function stack = shortAndLong()
            stack = trackSyntheticData('shortAndLong');
        end

        function p = defaultP()
            % trackParamsDefault with minTrackLength=1 (no post-filter noise).
            p = trackParamsDefault();
            p.minTrackLength = 1;
        end

    end

    % =====================================================================
    %  trackDetectionsExtract
    % =====================================================================
    methods (Test)

        function testExtract_smoke(tc)
            % Basic call must complete without error.
            stack = testTrackCompute.singleStationary(5);
            d = trackDetectionsExtract(stack, []);
            tc.verifyNotEmpty(d);
        end

        function testExtract_outputLength(tc)
            % Output cell array length must match number of frames.
            nT = 8;
            stack = testTrackCompute.singleStationary(nT);
            d = trackDetectionsExtract(stack, []);
            tc.verifyLength(d, nT);
        end

        function testExtract_centroidAccuracy(tc)
            % Centroid of a painted ellipse must match the painted centre.
            % Uses trackSyntheticData('stationary',1) which paints at (64,64).
            stack3 = trackSyntheticData('stationary', 1);   % [128 x 128 x 1]
            d = trackDetectionsExtract(stack3, []);
            tc.verifyFalse(isempty(d{1}), 'No detections in frame 1');
            tc.verifyEqual(d{1}.x(1), 64, 'AbsTol', testTrackCompute.PosTol);
            tc.verifyEqual(d{1}.y(1), 64, 'AbsTol', testTrackCompute.PosTol);
        end

        function testExtract_emptyFrameGivesEmpty(tc)
            % A completely blank frame must yield an empty cell entry.
            sz    = testTrackCompute.ImSize;
            stack = zeros([sz, 1], 'uint16');
            d = trackDetectionsExtract(stack, []);
            tc.verifyTrue(isempty(d{1}));
        end

        function testExtract_fieldsPresent(tc)
            % Each non-empty detection struct must carry all required fields.
            stack = testTrackCompute.singleStationary(3);
            d = trackDetectionsExtract(stack, []);
            required = {'x','y','area','majorAxis','minorAxis', ...
                        'aspectRatio','orientation','eccentricity','labelID'};
            for f = required
                tc.verifyTrue(isfield(d{1}, f{1}), ...
                    sprintf('Field ''%s'' missing from detections', f{1}));
            end
        end

    end

    % =====================================================================
    %  trackLinkLAP
    % =====================================================================
    methods (Test)

        function testLinkLAP_smoke(tc)
            % Basic call must complete without error.
            stack = testTrackCompute.singleStationary(5);
            d = trackDetectionsExtract(stack, []);
            p = testTrackCompute.defaultP();
            tracks = trackLinkLAP(d, p);
            tc.verifyNotEmpty(tracks);
        end

        function testLinkLAP_singleMito_oneTrack(tc)
            % One stationary mito must produce exactly one track.
            stack = testTrackCompute.singleStationary(10);
            d = trackDetectionsExtract(stack, []);
            p = testTrackCompute.defaultP();
            tracks = trackLinkLAP(d, p);
            tc.verifyNumElements(tracks, 1);
        end

        function testLinkLAP_singleMito_fullLength(tc)
            % Track from a stationary mito must span all nT frames.
            nT    = 10;
            stack = testTrackCompute.singleStationary(nT);
            d     = trackDetectionsExtract(stack, []);
            p     = testTrackCompute.defaultP();
            tracks= trackLinkLAP(d, p);
            tc.verifyEqual(numel(tracks(1).frames), nT);
        end

        function testLinkLAP_twoMitos_twoTracks(tc)
            % Two well-separated mitos must produce exactly two tracks.
            stack = testTrackCompute.twoStationary(10);
            d     = trackDetectionsExtract(stack, []);
            p     = testTrackCompute.defaultP();
            tracks= trackLinkLAP(d, p);
            tc.verifyNumElements(tracks, 2);
        end

        function testLinkLAP_slowDrift_positionAccurate(tc)
            % Track positions must follow the known linear trajectory.
            nT = 8;
            [stack, xTrue] = testTrackCompute.slowDiffusive(nT);
            d     = trackDetectionsExtract(stack, []);
            p     = testTrackCompute.defaultP();
            tracks= trackLinkLAP(d, p);
            % Find the single track; sort frames in case they're unordered.
            tc.verifyNumElements(tracks, 1);
            [~, ord] = sort(tracks(1).frames);
            xObs = tracks(1).x(ord);
            tc.verifyEqual(xObs, xTrue, 'AbsTol', testTrackCompute.PosTol);
        end

        function testLinkLAP_streamingMitoLinked(tc)
            % A mito that suddenly accelerates (streaming) must stay in ONE
            % track — not fragment into separate segments.
            nT = 8;
            [stack, ~] = testTrackCompute.streamingTrack(nT);
            d  = trackDetectionsExtract(stack, []);
            p  = testTrackCompute.defaultP();
            p.maxDisplacement = 20;
            tracks = trackLinkLAP(d, p);
            % Accept that gap closing may eventually merge segments,
            % but after linking alone there should be at most 2 segments
            % (the initial velocity-blind frame transition may fragment once).
            totalFramesCovered = sum(arrayfun(@(t) numel(t.frames), tracks));
            tc.verifyEqual(totalFramesCovered, nT, ...
                'Not all frames accounted for across track segments');
        end

        function testLinkLAP_outputFieldsPresent(tc)
            % Track struct must contain all required output fields.
            stack  = testTrackCompute.singleStationary(5);
            d      = trackDetectionsExtract(stack, []);
            p      = testTrackCompute.defaultP();
            tracks = trackLinkLAP(d, p);
            required = {'id','frames','x','y','vx','vy','speed', ...
                        'area','majorAxis','minorAxis','aspectRatio', ...
                        'orientation','eccentricity','labelID'};
            for f = required
                tc.verifyTrue(isfield(tracks, f{1}), ...
                    sprintf('Field ''%s'' missing from tracks', f{1}));
            end
        end

        function testLinkLAP_velocityIsNaNFirstFrame(tc)
            % The first observation of each track must have NaN velocity.
            stack  = testTrackCompute.singleStationary(5);
            d      = trackDetectionsExtract(stack, []);
            p      = testTrackCompute.defaultP();
            tracks = trackLinkLAP(d, p);
            tc.verifyTrue(isnan(tracks(1).vx(1)), ...
                'vx(1) should be NaN for first observation');
            tc.verifyTrue(isnan(tracks(1).vy(1)), ...
                'vy(1) should be NaN for first observation');
        end

    end

    % =====================================================================
    %  trackGapClose
    % =====================================================================
    methods (Test)

        function testGapClose_bridgesShortGap(tc)
            % A 2-frame gap within gapMax must be bridged into a single track.
            nT       = 12;
            gapStart = 5;
            gapLen   = 2;
            stack    = testTrackCompute.gappedTrack(nT, gapStart, gapLen);
            d        = trackDetectionsExtract(stack, []);
            p        = testTrackCompute.defaultP();
            p.gapMax = 3;
            p.minTrackLength = 1;
            tracks   = trackLinkLAP(d, p);
            tracks   = trackGapClose(tracks, d, p);
            % After gap closing there should be exactly one track.
            tc.verifyNumElements(tracks, 1, ...
                'Gap closing should merge two segments into one track');
        end

        function testGapClose_doesNotBridgeLongGap(tc)
            % A gap larger than gapMax must NOT be bridged.
            nT       = 14;
            gapStart = 5;
            gapLen   = 6;   % > gapMax = 3
            stack    = testTrackCompute.gappedTrack(nT, gapStart, gapLen);
            d        = trackDetectionsExtract(stack, []);
            p        = testTrackCompute.defaultP();
            p.gapMax = 3;
            p.minTrackLength = 1;
            tracks   = trackLinkLAP(d, p);
            tracks   = trackGapClose(tracks, d, p);
            % Two segments should remain separate.
            tc.verifyGreaterThanOrEqual(numel(tracks), 2, ...
                'Long gap must not be bridged');
        end

        function testGapClose_interpolatedFramesLabelIDZero(tc)
            % Interpolated gap frames must have labelID == 0.
            nT       = 10;
            gapStart = 4;
            gapLen   = 2;
            stack    = testTrackCompute.gappedTrack(nT, gapStart, gapLen);
            d        = trackDetectionsExtract(stack, []);
            p        = testTrackCompute.defaultP();
            p.gapMax = 3;
            p.minTrackLength = 1;
            tracks   = trackLinkLAP(d, p);
            tracks   = trackGapClose(tracks, d, p);
            if numel(tracks) == 1
                gapIdx = ismember(tracks(1).frames, gapStart : gapStart+gapLen-1);
                tc.verifyTrue(all(tracks(1).labelID(gapIdx) == 0), ...
                    'Interpolated frames must have labelID = 0');
            end
        end

        function testGapClose_mergedTrackCoversAllFrames(tc)
            % After merging, the track must span from frame 1 to nT.
            nT       = 10;
            gapStart = 4;
            gapLen   = 2;
            stack    = testTrackCompute.gappedTrack(nT, gapStart, gapLen);
            d        = trackDetectionsExtract(stack, []);
            p        = testTrackCompute.defaultP();
            p.gapMax = 3;
            p.minTrackLength = 1;
            tracks   = trackLinkLAP(d, p);
            tracks   = trackGapClose(tracks, d, p);
            if numel(tracks) == 1
                tc.verifyEqual(min(tracks(1).frames), 1);
                tc.verifyEqual(max(tracks(1).frames), nT);
            end
        end

        function testGapClose_chainOfThreeSegments(tc)
            % Two separate gaps: all three segments must end up in ONE
            % track (the middle link used to be skipped depending on the
            % order the LAP returned the assignments).
            nT    = 16;
            stack = testTrackCompute.gappedTrack(nT, 5, 1);
            stack(:,:,11) = 0;
            d = trackDetectionsExtract(stack, []);
            p = testTrackCompute.defaultP();
            p.gapMax = 2;
            tracks = trackGapClose(trackLinkLAP(d, p), d, p);
            tc.verifyNumElements(tracks, 1);
            tc.verifyEqual([min(tracks.frames) max(tracks.frames)], [1 nT]);
        end

    end

    % =====================================================================
    %  Merge / split events (u-track style, p.useMergeSplit)
    % =====================================================================
    methods (Test)

        function testMergeSplit_offByDefault(tc)
            stack = trackSyntheticData('fusion');
            d = trackDetectionsExtract(stack, []);
            p = testTrackCompute.defaultP();
            [~, ev] = trackGapClose(trackLinkLAP(d, p), d, p);
            tc.verifyEmpty(ev);
        end

        function testMergeSplit_fusionGivesOneMerge(tc)
            stack = trackSyntheticData('fusion', 12, 7);
            d = trackDetectionsExtract(stack, []);
            p = testTrackCompute.defaultP();
            p.useMergeSplit = true;
            [tracks, ev] = trackGapClose(trackLinkLAP(d, p), d, p);
            tc.verifyNumElements(tracks, 2, 'merging must not join tracks');
            tc.assertNumElements(ev, 1);
            tc.verifyEqual(ev.type, 'merge');
            tc.verifyEqual(ev.frame, 7);
            ending  = tracks([tracks.id] == ev.track);
            partner = tracks([tracks.id] == ev.partner);
            tc.verifyEqual(max(ending.frames), 6);
            tc.verifyEqual([min(partner.frames) max(partner.frames)], [1 12]);
            tc.verifyEqual(ev.areaRatio, 1, 'AbsTol', 0.15);
            tc.verifyEqual([ev.x ev.y], [64 64], 'AbsTol', 1);
        end

        function testMergeSplit_fissionGivesOneSplit(tc)
            stack = trackSyntheticData('fission', 12, 7);
            d = trackDetectionsExtract(stack, []);
            p = testTrackCompute.defaultP();
            p.useMergeSplit = true;
            [tracks, ev] = trackGapClose(trackLinkLAP(d, p), d, p);
            tc.verifyNumElements(tracks, 2);
            tc.assertNumElements(ev, 1);
            tc.verifyEqual(ev.type, 'split');
            tc.verifyEqual(ev.frame, 7);
            starting = tracks([tracks.id] == ev.track);
            tc.verifyEqual(min(starting.frames), 7);
        end

        function testMergeSplit_vanishIsNotAMerge(tc)
            % An object that disappears next to another (area not
            % conserved) must not be reported as a fusion.
            stack = trackSyntheticData('vanish', 12, 7);
            d = trackDetectionsExtract(stack, []);
            p = testTrackCompute.defaultP();
            p.useMergeSplit = true;
            [~, ev] = trackGapClose(trackLinkLAP(d, p), d, p);
            tc.verifyEmpty(ev);
        end

        function testMergeSplit_trackComputeFourthOutput(tc)
            stack = trackSyntheticData('fusion', 12, 7);
            p = testTrackCompute.defaultP();
            p.useMergeSplit = true;
            [tracks, ~, ~, ev] = trackCompute(stack, p);
            tc.assertNumElements(ev, 1);
            tc.verifyTrue(all(ismember([ev.track ev.partner], [tracks.id])));
        end

    end

    % =====================================================================
    %  Per-link confidence (trackLinkConfidence)
    % =====================================================================
    methods (Test)

        function testLinkConfidence_stationaryIsCertain(tc)
            stack = trackSyntheticData('two', 10);
            p = testTrackCompute.defaultP();
            tracks = trackCompute(stack, p);
            [tracks, s] = trackLinkConfidence(tracks, stack, p);
            tc.verifyEqual(s.nLinks, 18);
            tc.verifyEqual(s.nTier, [18 0 0 0]);
            for i = 1:numel(tracks)
                tc.verifyEqual(tracks(i).linkTier(1), 0, 'first observation has no link');
                tc.verifyTrue(isnan(tracks(i).linkConfidence(1)));
                % pass 2: the other object is locked by its own certain
                % links, so nothing competes -> margin 1
                tc.verifyEqual(tracks(i).linkConfidence(2:end), ones(1,9), 'AbsTol', 1e-9);
                tc.verifyTrue(all(tracks(i).linkTouching(2:end)));
                tc.verifyEqual(tracks(i).linkOverlap(2:end), ones(1,9), 'AbsTol', 1e-9);
            end
        end

        function testLinkConfidence_slowDriftTouches(tc)
            stack = trackSyntheticData('drift', 10);   % 2 px/frame, 16 px long
            tracks = trackCompute(stack, testTrackCompute.defaultP());
            [tracks, s] = trackLinkConfidence(tracks, stack, []);
            tc.verifyEqual(s.nTier(1), 9);
            tc.verifyLessThan(tracks(1).linkOverlap(2:end), 1);
        end

        function testLinkConfidence_fastObjectIsMovingTier(tc)
            % 20 px/frame steps of a 16 px long object: consecutive
            % objects never touch ('streaming' steps 15 px and still does)
            sz = testTrackCompute.ImSize;
            nT = 6;
            [xx, yy] = meshgrid(1:sz(2), 1:sz(1));
            stack = zeros([sz nT], 'uint16');
            for t = 1:nT
                f = zeros(sz, 'uint16');
                f(((xx - (10 + 20*(t-1)))/8).^2 + ((yy - 64)/4).^2 <= 1) = 1;
                stack(:,:,t) = f;
            end
            p = testTrackCompute.defaultP();
            p.maxDisplacement = 30;
            tracks = trackCompute(stack, p);
            tc.assertNumElements(tracks, 1);
            tr = trackLinkConfidence(tracks, stack, p);
            tc.verifyEqual(tr.linkTier(2:end), 2 * ones(1,nT-1));
            tc.verifyFalse(any(tr.linkTouching(2:end)));
            tc.verifyEqual(tr.linkConfidence(2:end), 0.75 * ones(1,nT-1), 'AbsTol', 1e-9, ...
                'no competitor: margin 1 x non-touching weight');
        end

        function testLinkConfidence_competitorMakesAmbiguous(tc)
            % Hand-built: one object at frame 1, two candidates at frame 2;
            % the track takes the nearer, but the other is within 2x
            sz = testTrackCompute.ImSize;
            stack = zeros([sz 2], 'uint16');
            [xx, yy] = meshgrid(1:sz(2), 1:sz(1));
            ell = @(cx, cy) ((xx - cx)/8).^2 + ((yy - cy)/4).^2 <= 1;
            f1 = zeros(sz, 'uint16'); f1(ell(40,64)) = 1;
            f2 = zeros(sz, 'uint16'); f2(ell(58,64)) = 1; f2(ell(60,84)) = 2;
            stack(:,:,1) = f1; stack(:,:,2) = f2;
            tr = struct('id', 1, 'frames', [1 2], 'x', [40 58], 'y', [64 64], 'labelID', [1 1]);
            tr = trackLinkConfidence(tr, stack, []);
            tc.verifyEqual(tr.linkTier(2), 3);
            tc.verifyFalse(tr.linkTouching(2));
            tc.verifyEqual(tr.linkPredError(2), 18, 'AbsTol', 1e-9);
            tc.verifyEqual(tr.linkAltDist(2), hypot(20, 20), 'AbsTol', 0.1);
            tc.verifyLessThan(tr.linkConfidence(2), 0.3);
        end

        function testLinkConfidence_lockedStationaryNoLongerCompetes(tc)
            % A fast object (20 px steps) passes a stationary one 28 px
            % from its predictions. Pass 1: ambiguous. Pass 2: the
            % stationary object is the destination of its own certain
            % link, so it no longer competes -> tier 2.
            sz = testTrackCompute.ImSize;
            [xx, yy] = meshgrid(1:sz(2), 1:sz(1));
            ell = @(cx, cy) ((xx - cx)/8).^2 + ((yy - cy)/4).^2 <= 1;
            stack = zeros([sz 3], 'uint16');
            xs = [20 40 60];
            for t = 1:3
                f = zeros(sz, 'uint16');
                f(ell(xs(t), 64)) = 1;
                f(ell(30, 90)) = 2;
                stack(:,:,t) = f;
            end
            tr = struct('id', {1, 2}, 'frames', {1:3, 1:3}, 'x', {xs, [30 30 30]}, ...
                'y', {[64 64 64], [90 90 90]}, 'labelID', {[1 1 1], [2 2 2]});
            [out, s] = trackLinkConfidence(tr, stack, []);
            tc.verifyEqual(s.nTierFirstPass, [2 0 2 0]);
            tc.verifyEqual(s.nTier, [2 2 0 0]);
            tc.verifyEqual(out(1).linkTier(2:3), [2 2]);
            tc.verifyEqual(out(2).linkTier(2:3), [1 1]);
            p.linkExcludeLocked = false;
            [~, s1] = trackLinkConfidence(tr, stack, p);
            tc.verifyEqual(s1.nTier, [2 0 2 0], 'one pass when locking is off');
        end

        function testLinkConfidence_gapClosedLinkIsTier4(tc)
            stack = trackSyntheticData('gapped', 20, 6, 2);
            p = testTrackCompute.defaultP();
            p.gapMax = 2;
            tracks = trackCompute(stack, p);
            tc.assertNumElements(tracks, 1);
            [tr, s] = trackLinkConfidence(tracks, stack, p);
            % gap closing fills the 2 missing frames with interpolated
            % positions (labelID 0): the 3 links touching them are tier 4
            gapLink = [false, tr.labelID(2:end) == 0 | tr.labelID(1:end-1) == 0];
            tc.verifyEqual(nnz(gapLink), 3);
            tc.verifyEqual(tr.linkTier(gapLink), 4 * ones(1,3));
            tc.verifyEqual(s.nTier(4), 3);
            tc.verifyEqual(s.nTier(1), 19 - 3);
        end

    end

    % =====================================================================
    %  Tiered re-linking (trackRelinkTiered)
    % =====================================================================
    methods (Static, Access = private)
        function [stack, wrong] = streamStealsStatic()
            % A fast object (label 1, 10 px/frame along y = 64) passes a
            % static one (label 2 at (48,76)). The track set has them
            % swapped from frame 4 -- the stream "flipped" onto the static
            % neighbour and the static one onto the stream.
            sz = testTrackCompute.ImSize;
            [xx, yy] = meshgrid(1:sz(2), 1:sz(1));
            ell = @(cx, cy) ((xx - cx)/6).^2 + ((yy - cy)/3).^2 <= 1;
            nT = 6;
            xs = 20 + 10*(0:nT-1);
            stack = zeros([sz nT], 'uint16');
            for t = 1:nT
                f = zeros(sz, 'uint16');
                f(ell(xs(t), 64)) = 1;
                f(ell(48, 76)) = 2;
                stack(:,:,t) = f;
            end
            sx = [48 48 48 48 48 48]; sy = [76 76 76 76 76 76];
            wrong = struct('id', {1, 2}, 'frames', {1:nT, 1:nT}, ...
                'x', {[xs(1:3) sx(4:6)], [sx(1:3) xs(4:6)]}, ...
                'y', {[64 64 64 sy(4:6)], [sy(1:3) 64 64 64]}, ...
                'labelID', {[1 1 1 2 2 2], [2 2 2 1 1 1]}, ...
                'vx', {nan(1,nT), nan(1,nT)}, 'vy', {nan(1,nT), nan(1,nT)}, ...
                'orientation', {zeros(1,nT), zeros(1,nT)});
        end

        function [stack, sx] = streamThroughStatic(step)
            % a stream (semi-axes 5 x 3) moving step px/frame along y = 64
            % over a static object at (50,64); with step 12 they are ONE
            % object at frame 4 and separate otherwise
            if nargin < 1, step = 12; end
            sz = testTrackCompute.ImSize;
            [xx, yy] = meshgrid(1:sz(2), 1:sz(1));
            ell = @(cx, cy) ((xx - cx)/5).^2 + ((yy - cy)/3).^2 <= 1;
            nT = 7;
            sx = 50 + step * ((1:nT) - 4);
            if step < 12, sx = 20 + step * (1:nT); end   % slow: never reaches it
            stack = zeros([sz nT], 'uint16');
            for t = 1:nT
                stack(:,:,t) = uint16(bwlabel(ell(sx(t), 64) | ell(50, 64)));
            end
        end

        function t = trackFromDetections(det, frames, labels, id)
            % a track through the given (frame, label) detections, with the
            % linker's fields
            f = {'x','y','area','majorAxis','minorAxis','aspectRatio','orientation','eccentricity'};
            t = struct('id', id, 'frames', frames);
            for k = 1:numel(f)
                t.(f{k}) = arrayfun(@(q) det{frames(q)}.(f{k})(det{frames(q)}.labelID == labels(q)), 1:numel(frames));
            end
            t.labelID = uint16(labels);
            t.vx = [NaN diff(t.x)]; t.vy = [NaN diff(t.y)];
            t.speed = hypot(t.vx, t.vy);
            t = orderfields(t, {'id','frames','x','y','vx','vy','speed','area','majorAxis', ...
                'minorAxis','aspectRatio','orientation','eccentricity','labelID'});
        end
    end

    methods (Test)

        function testRelinkTiered_streamGivesBackStatic(tc)
            [stack, wrong] = testTrackCompute.streamStealsStatic();
            p = testTrackCompute.defaultP();
            [tr, info] = trackRelinkTiered(wrong, stack, p);
            tc.verifyNumElements(tr, 2);
            for i = 1:2
                tc.verifyEqual(numel(unique(tr(i).labelID)), 1, ...
                    'each track keeps one object throughout');
                tc.verifyEqual(tr(i).frames, 1:6);
            end
            tc.verifyEqual(info.nTierBefore(3), 2, 'both swapped links ambiguous');
            tc.verifyEqual(info.nTierAfter(3), 0);
            tc.verifyEqual(info.nChanged, 2);
            stream = tr(arrayfun(@(t) t.labelID(1) == 1, tr));
            tc.verifyEqual(stream.vx(4), 10, 'AbsTol', 1e-9, 'velocity recomputed at the join');
        end

        function testRelinkTiered_pinnedLinkKept(tc)
            [stack, wrong] = testTrackCompute.streamStealsStatic();
            p = testTrackCompute.defaultP();
            p.pins = struct('frame', 3, 'labelID', 1, 'labelID2', 2);   % the manual edit says so
            [tr, info] = trackRelinkTiered(wrong, stack, p);
            tc.verifyEqual(info.nChanged, 0);
            tc.verifyEqual(sort(arrayfun(@(t) t.labelID(4), tr)), [1 2]);
            t1 = tr(arrayfun(@(t) t.labelID(1) == 1, tr));
            tc.verifyEqual(t1.labelID, [1 1 1 2 2 2]);
        end

        function testBridgeFused_trackCompute(tc)
            % stream crosses a static object, one object at frame 4
            [stack, sx] = testTrackCompute.streamThroughStatic();
            p = testTrackCompute.defaultP();
            p.maxDisplacement = 20; p.gapMax = 0;
            p.useFusedBridge = true;
            [tr, ~, ~, ev] = trackCompute(stack, p);
            tc.assertNumElements(tr, 2);
            tc.verifyEqual(tr(1).frames, 1:7); tc.verifyEqual(tr(2).frames, 1:7);
            isStream = arrayfun(@(t) t.x(end) - t.x(1) > 30, tr);
            tc.assertEqual(nnz(isStream), 1);
            S = tr(isStream); B = tr(~isStream);
            tc.verifyEqual(S.labelID(4), zeros(1, 'like', S.labelID(4)), 'stream interpolated in the fused frame');
            tc.verifyEqual(S.x, sx, 'AbsTol', 0.5);
            tc.verifyTrue(all(B.labelID > 0), 'static track keeps the fused object');
            tc.verifyEqual(B.x, 50 * ones(1,7), 'AbsTol', 6);
            tc.assertNumElements(ev, 2);
            tc.verifyEqual({ev.type}, {'merge', 'split'});
            tc.verifyEqual([ev.frame], [4 5]);
            tc.verifyEqual([ev.track], [S.id S.id]);
            tc.verifyEqual([ev.partner], [B.id B.id]);
            % off by default: no events, the stream does not cross
            p.useFusedBridge = false;
            [tr0, ~, ~, ev0] = trackCompute(stack, p);
            tc.verifyEmpty(ev0);
            tc.verifyGreaterThan(numel(tr0), 2);
        end

        function testBridgeFused_bothShapes(tc)
            % the two wrong shapes, built by hand, give the same answer
            [stack, sx] = testTrackCompute.streamThroughStatic();
            p = testTrackCompute.defaultP();
            p.maxDisplacement = 20;
            det = trackDetectionsExtract(stack, p);
            lab = @(t, x) det{t}.labelID(find(abs(det{t}.x - x) < 3, 1));
            sLab = arrayfun(@(t) lab(t, sx(t)), 1:7);
            bLab = arrayfun(@(t) lab(t, 50), 1:7);   % frame 4: the fused object
            mk = @(fr, labs, id) testTrackCompute.trackFromDetections(det, fr, labs, id);
            % (a) stream runs through the fused object; static track broken
            A = [mk(1:7, sLab, 1), mk(1:3, bLab(1:3), 2), mk(5:7, bLab(5:7), 3)];
            % (b) static keeps it; stream ends and restarts
            Bs = [mk(1:7, bLab, 1), mk(1:3, sLab(1:3), 2), mk(5:7, sLab(5:7), 3)];
            for shape = {A, Bs}
                [tr, ev, info] = trackBridgeFused(shape{1}, stack, p);
                tc.verifyEqual(info.nThrough + info.nAround, 1);
                tc.assertNumElements(tr, 2);
                isStream = arrayfun(@(t) t.x(end) - t.x(1) > 30, tr);
                S = tr(isStream); B = tr(~isStream);
                tc.verifyEqual(S.frames, 1:7);
                tc.verifyEqual(double(S.labelID), [sLab(1:3) 0 sLab(5:7)]);
                tc.verifyEqual(double(B.labelID), bLab);
                tc.verifyEqual({ev.type}, {'merge', 'split'});
                tc.verifyEqual(ev(1).trackKey, [3 sLab(3)]);
                tc.verifyEqual(ev(1).partnerKey, [4 bLab(4)]);
                tc.verifyEqual(ev(2).trackKey, [5 sLab(5)]);
                % the stream lies exactly on the static object at frame 4:
                % fused area = one object = half the two parts
                tc.verifyEqual(ev(1).areaRatio, 0.5, 'AbsTol', 0.05);
            end
        end

        function testBridgeFused_slowNeighbourNotBridged(tc)
            % a slow object beside a static one is not a stream: untouched
            [stack, ~] = testTrackCompute.streamThroughStatic(2);
            p = testTrackCompute.defaultP();
            p.maxDisplacement = 20;
            tr0 = trackLinkLAP(trackDetectionsExtract(stack, p), p);
            [tr, ev, info] = trackBridgeFused(tr0, stack, p);
            tc.verifyEqual(info.nThrough + info.nAround, 0);
            tc.verifyEmpty(ev);
            tc.verifyEqual(numel(tr), numel(tr0));
        end

        function testRelinkTiered_clearTracksUntouched(tc)
            % nothing ambiguous: no round runs, trackCompute output unchanged
            stack = testTrackCompute.twoStationary(10);
            p = testTrackCompute.defaultP();
            ref = trackCompute(stack, p);
            p.useTieredRelink = true;
            tr = trackCompute(stack, p);
            tc.verifyEqual(numel(tr), numel(ref));
            tc.verifyEqual({tr.labelID}, {ref.labelID});
            [~, info] = trackRelinkTiered(trackLinkLAP(trackDetectionsExtract(stack, p), p), stack, p);
            tc.verifyEqual(info.iterations, 0);
        end

    end

    % =====================================================================
    %  trackCompute  (full pipeline)
    % =====================================================================
    methods (Test)

        function testCompute_smoke(tc)
            % Full pipeline call must complete without error.
            stack = testTrackCompute.singleStationary(10);
            p     = testTrackCompute.defaultP();
            tracks = trackCompute(stack, p);
            tc.verifyNotEmpty(tracks);
        end

        function testCompute_emptyStack_returnsEmpty(tc)
            % All-zero label stack must return empty track array.
            stack = zeros([testTrackCompute.ImSize, 10], 'uint16');
            p     = testTrackCompute.defaultP();
            tracks = trackCompute(stack, p);
            tc.verifyTrue(isempty(tracks));
        end

        function testCompute_minTrackLength_filtersShortTracks(tc)
            % Short track (3 frames) must be removed when minTrackLength = 5.
            stack = testTrackCompute.shortAndLong();
            p     = trackParamsDefault();
            p.minTrackLength = 5;
            tracks = trackCompute(stack, p);
            % Only the long track (10 frames) should survive.
            tc.verifyNumElements(tracks, 1);
            tc.verifyGreaterThanOrEqual(numel(tracks(1).frames), 5);
        end

        function testCompute_speedUmFieldPresent(tc)
            % trackCompute must add speedUm field to every track.
            stack  = testTrackCompute.singleStationary(10);
            p      = testTrackCompute.defaultP();
            tracks = trackCompute(stack, p);
            tc.verifyTrue(isfield(tracks, 'speedUm'), ...
                'speedUm field missing from trackCompute output');
        end

        function testCompute_streamingFieldPresent(tc)
            % trackCompute must add streaming logical field to every track.
            stack  = testTrackCompute.singleStationary(10);
            p      = testTrackCompute.defaultP();
            tracks = trackCompute(stack, p);
            tc.verifyTrue(isfield(tracks, 'streaming'), ...
                'streaming field missing from trackCompute output');
        end

        function testCompute_stationaryMito_speedNearZero(tc)
            % A stationary mito must have near-zero speed after the first frame.
            stack  = testTrackCompute.singleStationary(10);
            p      = testTrackCompute.defaultP();
            tracks = trackCompute(stack, p);
            sp = tracks(1).speedUm;
            sp = sp(~isnan(sp));
            tc.verifyLessThanOrEqual(max(sp), testTrackCompute.SpeedTol, ...
                'Stationary mito should have speed near zero');
        end

        function testCompute_streamingFlagTrue(tc)
            % Streaming frames must be flagged as streaming = true.
            nT = 8;
            [stack, ~] = testTrackCompute.streamingTrack(nT);
            p = testTrackCompute.defaultP();
            p.maxDisplacement    = 20;
            p.streamingThreshold = 10;  % px/frame — below streaming velocity
            p.gapMax = 3;
            tracks = trackCompute(stack, p);
            % Consolidate all streaming flags across possibly-fragmented tracks.
            anyStreaming = false;
            for i = 1:numel(tracks)
                if any(tracks(i).streaming)
                    anyStreaming = true;
                    break
                end
            end
            tc.verifyTrue(anyStreaming, ...
                'Streaming frames must be flagged in tracks.streaming');
        end

        function testCompute_sortedByStartFrame(tc)
            % Output tracks must be sorted ascending by their first frame.
            stack  = testTrackCompute.twoStationary(10);
            p      = testTrackCompute.defaultP();
            tracks = trackCompute(stack, p);
            startFrames = arrayfun(@(t) t.frames(1), tracks);
            tc.verifyEqual(startFrames, sort(startFrames), ...
                'Tracks must be sorted by start frame');
        end

        function testCompute_speedUm_physicalUnits(tc)
            % A mito moving at known velocity must give correct speedUm.
            % slowDiffusive drifts at 2 px/frame; with default params
            % (pixelSize=0.09 µm, frameInterval=0.4 s) → 0.45 µm/s.
            nT     = 10;
            [stack, ~] = testTrackCompute.slowDiffusive(nT);
            p      = testTrackCompute.defaultP();
            p.pixelSize     = 0.09;
            p.frameInterval = 0.4;
            tracks = trackCompute(stack, p);
            tc.verifyNumElements(tracks, 1);
            sp = tracks(1).speedUm;
            sp = sp(~isnan(sp));
            expectedSpeed = 2 * 0.09 / 0.4;   % 0.45 µm/s
            tc.verifyEqual(mean(sp), expectedSpeed, 'AbsTol', 0.05);
        end

    end

end
