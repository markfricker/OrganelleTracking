classdef testTrackMitometer3d < matlab.unittest.TestCase
%TESTTRACKMITOMETER3D  Unit tests for trackMitometer3d (3D Mitometer wrapper).
%
% USAGE
%   results = runtests('tests/testTrackMitometer3d');
%
% REQUIREMENTS
%   Image Processing Toolbox (regionprops3, bwconncomp)
%   Statistics and Machine Learning Toolbox (zscore, used inside the
%     vendored trackMitochondria3d)
%   third party/Mitometer-main/Source Code/3D/ (vendored, unmodified —
%     added to the path by TestClassSetup via a relative path; adjust
%     MitometerDir below if the sibling-repo layout ever changes)

    properties (Constant)
        MitometerDir = fullfile(fileparts(mfilename('fullpath')), ...
            '..', '..', 'third party', 'Mitometer-main', 'Source Code', '3D')
    end

    methods (TestClassSetup)
        function addPaths(tc)
            rootDir = fullfile(fileparts(mfilename('fullpath')), '..');
            addpath(fullfile(rootDir, 'src'));
            tc.assertTrue(isfolder(tc.MitometerDir), ...
                sprintf('Mitometer 3D folder not found at %s', tc.MitometerDir));
            addpath(tc.MitometerDir);
            tc.assertTrue(exist('trackMitochondria3d', 'file') > 0, ...
                'trackMitochondria3d not resolvable after path setup.');
        end
    end

    % =========================================================================
    % nnResampleIndex (private helper) — exercised indirectly via a small
    % known-anisotropy case, since it is a local function inside
    % trackMitometer3d.m and not exported. Correctness is checked here via
    % the info.zIndexMap output instead of calling it directly.
    % =========================================================================
    methods (Test)

        function testZIndexMap_coversAllSourceSlices_monotonic(tc)
            % Anisotropy ratio matching the real dataset this wrapper was
            % built for: 0.356/0.067 ~= 5.31.
            nZ = 4;
            [bw, intensity] = tc.singleBlob3d(nZ, 1.0);
            calib = struct('micronPerPixelXY', 0.067, 'micronPerPixelZ', 0.356);
            [~, ~, ~, info] = trackMitometer3d(bw, intensity, calib, struct());

            tc.verifyEqual(info.nZOriginal, nZ);
            tc.verifyEqual(info.nZIsotropic, round(nZ * info.zRatio));
            tc.verifyGreaterThan(info.nZIsotropic, nZ); % upsampling, not down
            tc.verifyEqual(numel(info.zIndexMap), info.nZIsotropic);
            % every mapped index must be a valid source slice
            tc.verifyTrue(all(info.zIndexMap >= 1 & info.zIndexMap <= nZ));
            % map must be monotonically non-decreasing (nearest-neighbour on
            % an ordered axis should never re-order slices)
            tc.verifyTrue(all(diff(info.zIndexMap) >= 0));
            % every source slice must be referenced at least once (pure
            % upsampling must not silently drop a real optical section)
            tc.verifyEqual(unique(info.zIndexMap), 1:nZ);
        end

        function testIsotropicResample_noAnisotropy_isIdentity(tc)
            % dz == dxy -> no resampling should occur at all.
            nZ = 5;
            [bw, intensity] = tc.singleBlob3d(nZ, 1.0);
            calib = struct('micronPerPixelXY', 0.1, 'micronPerPixelZ', 0.1);
            [~, ~, ~, info] = trackMitometer3d(bw, intensity, calib, struct());
            tc.verifyEqual(info.nZIsotropic, nZ);
            tc.verifyEqual(info.zIndexMap, 1:nZ);
        end

        function testSingleFrame_oneObjectPerBlob_noError(tc)
            nZ = 4;
            [bw, intensity, nBlobs] = tc.twoBlobs3d(nZ);
            calib = struct('micronPerPixelXY', 0.067, 'micronPerPixelZ', 0.356);
            [track, mitoCoM, extra, info] = trackMitometer3d(bw, intensity, calib, struct()); %#ok<ASGLU>

            tc.verifyEqual(numel(track), nBlobs);
            tc.verifyEqual(info.numFrames, 1);
            for iTrk = 1:numel(track)
                tc.verifyEqual(numel(track(iTrk).frame), 1);
                tc.verifyEqual(track(iTrk).frame, 1);
            end
        end

        function testMeanIntensityReal_recoversPlantedIntensity_notDegenerate(tc)
            % Two blobs planted at very different real intensities. Mitometer's
            % own .MeanIntensity (computed against the binary mask, per the
            % confirmed upstream defect) should be ~1 for both -- i.e.
            % degenerate / uninformative. .MeanIntensityReal must actually
            % distinguish them and land close to the planted values.
            nZ = 4;
            loInt = 0.2; hiInt = 0.9;
            [bw, intensity] = tc.twoBlobsAtIntensities3d(nZ, loInt, hiInt);
            calib = struct('micronPerPixelXY', 0.067, 'micronPerPixelZ', 0.356);
            [track, ~, ~, ~] = trackMitometer3d(bw, intensity, calib, struct());

            tc.verifyEqual(numel(track), 2);
            realMeans = arrayfun(@(t) t.MeanIntensityReal(1), track);
            % Mitometer's own MeanIntensity should NOT already distinguish
            % the two blobs (confirms the defect this wrapper works around
            % is real, not a strawman).
            mitoMeans = arrayfun(@(t) t.MeanIntensity(1), track);
            tc.verifyLessThan(abs(diff(mitoMeans)), 0.05, ...
                'Mitometer''s own MeanIntensity unexpectedly distinguished the blobs -- has the upstream package changed?');
            % The corrected value must actually separate them, and each must
            % land close to its own planted level.
            tc.verifyGreaterThan(abs(diff(sort(realMeans))), 0.3);
            tc.verifyEqual(sort(realMeans), sort([loInt, hiInt]), 'AbsTol', 0.05);
        end

        function testRejects_multiChannel_input(tc)
            [bw, intensity] = tc.singleBlob3d(4, 1.0);
            bw2c        = cat(3, bw, bw);               % nC = 2
            intensity2c = cat(3, intensity, intensity);
            calib = struct('micronPerPixelXY', 0.067, 'micronPerPixelZ', 0.356);
            tc.verifyError(@() trackMitometer3d(bw2c, intensity2c, calib, struct()), ...
                'trackMitometer3d:multiChannel');
        end

        function testRejects_2D_input(tc)
            [bw, intensity] = tc.singleBlob3d(1, 1.0);  % nZ == 1
            calib = struct('micronPerPixelXY', 0.067, 'micronPerPixelZ', 0.356);
            tc.verifyError(@() trackMitometer3d(bw, intensity, calib, struct()), ...
                'trackMitometer3d:not3D');
        end

        function testRejects_sizeMismatch(tc)
            [bw, intensity] = tc.singleBlob3d(4, 1.0);
            calib = struct('micronPerPixelXY', 0.067, 'micronPerPixelZ', 0.356);
            tc.verifyError(@() trackMitometer3d(bw, intensity(:,:,:,1:end-1,:), calib, struct()), ...
                'trackMitometer3d:sizeMismatch');
        end

    end

    % =========================================================================
    % Synthetic data helpers
    % =========================================================================
    methods (Access = private)

        function [bw, intensity] = singleBlob3d(~, nZ, intensityLevel)
            nY = 30; nX = 30;
            bw = false(nY, nX, 1, nZ, 1);
            bw(10:14, 10:14, 1, max(1,floor(nZ/2)), 1) = true;
            intensity = zeros(nY, nX, 1, nZ, 1, 'single');
            intensity(bw) = intensityLevel;
        end

        function [bw, intensity, nBlobs] = twoBlobs3d(~, nZ)
            nY = 30; nX = 30;
            bw = false(nY, nX, 1, nZ, 1);
            zMid = max(1, floor(nZ/2));
            bw(4:7,   4:7,   1, zMid, 1) = true;
            bw(20:23, 20:23, 1, zMid, 1) = true;
            intensity = zeros(nY, nX, 1, nZ, 1, 'single');
            intensity(bw) = 0.5;
            nBlobs = 2;
        end

        function [bw, intensity] = twoBlobsAtIntensities3d(~, nZ, loInt, hiInt)
            nY = 30; nX = 30;
            bw = false(nY, nX, 1, nZ, 1);
            zMid = max(1, floor(nZ/2));
            reg1 = false(nY, nX); reg1(4:7,   4:7)   = true;
            reg2 = false(nY, nX); reg2(20:23, 20:23) = true;
            bw(:, :, 1, zMid, 1) = reg1 | reg2;
            intensity = zeros(nY, nX, 1, nZ, 1, 'single');
            frame = zeros(nY, nX, 'single');
            frame(reg1) = loInt;
            frame(reg2) = hiInt;
            intensity(:, :, 1, zMid, 1) = frame;
        end

    end
end
