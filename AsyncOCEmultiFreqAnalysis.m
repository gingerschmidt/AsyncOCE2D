%% ----------------------------------------------------------------------
% To process your own data, you should provide a variable tom (supplied
% here by tom.mat) that contains a complex-valued tomogram with dimensions 
% [Z, X, Bscans, Polarization Channels] AND update other parameters.

load tom.mat
addpath(genpath('SupportFunctions'));

%% ---------------------------------------------------------------------
% Define data parameters
% MODIFY THIS SECTION FOR YOUR OWN DATA
% ----------------------------------------------------------------------

% Define scanning parameters
nAlinesPerBscan = 2048;   % *BEFORE* any cropping, from original data (important for demodulation)
flyback = 128;            % Number of A-lines to cropped out, such as for the galvo flyback region
nBscansRaw = 150;         % Total number of B-scans
nBscanStepSize = 2;       % Number of B-scans per y-location
scanWidthX = 12;          % In mm; fast-axis galvo scan range
scanWidthY = 12;          % In mm; slow-axis galvo scan range
noiseFloorROI =...
  {24:32, 500:700};       % Define a region {z0:zEnd, x0:xEnd} in air to calculate the noise floor for intensity masking

% Define elastography parameters
rho = 1000;               % In kg/m^3; 
excitationFreqArray= [500,800,1200,1845,2570];
nFreqs = length(excitationFreqArray);

% Define generally constant OCT system parameters
alineRate = 100084;       % In Hz; May need to be calibrated for individual systems.
                          % Precision is critical for out-of-plane correction!
wavelengthOCT = 1.3;      % In µm; wavelength of the OCT source
refractiveIdx = 1.4;      % Refractive index
logLim = [70, 120];       % In dB; limits for tomogram intensity plotting, adjust for your tomogram dynamic range

% Surface detection, flattening, and tissue mask parameters
surfaceInterfaceDb = 92;  % In dB; tune this value if surface detection is failing
bigRegionFactor = 11;     % >= 3 for uniformly strong surfaces, lower for surfaces with breaks
maxSurfaceGradient = 60;  % In px/px; used to detect artifactual abrupt changes in tissue height
dcMask = [];              % In your tomogram has a strong DC artifact, provide range so it is removed during surface detection
filterKernel = ...
  ones([31, 15, 1]);      % In px; kernel used for filtering the detected surface. Tune this value if surface detection is failing
filterSizeSurface = ...
  [9 5];                  % In px; kernel used for filtering the detected surface. Tune this value if surface detection is failing
flatSufaceDepth = 100;    % In px; the depth of the flattened tissue surface

% Displacement calculation and visualization parameters
displacementLimArray = ...% In µm; for displacement visualizations
  [-0.05 0.05; -0.03 0.03; -0.1 0.1; -0.04 0.04; -0.12 0.12] ;
dispFilterRadii = [4, 0]; % In px; size of Gaussian kernel radii for spatially filtering displacement B-scans
dispMaskFiltSize = ...
  [21, 21, 3];            % In px; size of filter used for masking the displacement

% Demodulation parameters
useHanningWindow = true; 
demodFiltHalfWidthArray = [2 2 2.5 3 3.5];
Rhann  = 1;               % Normalized outer radius for 2D Hanning window
R0hann = 0.6;             % Normalized flat radius for 2D Hanning window
showBscanDisplacementVideo = true;
showEnFaceDisplacementVideo = true;
nPeriods = 0.5;           % Number of periods to generate
nTimeStepsPerPeriod = 15; % Number of time steps to generate, per period
generateThisY = 50;       % Generate displacements for this y location (< nY)

% Directional Phase Gradient Analysis (DPGA) parameters
gradientDeltaXYDeltaPixel...
  = 1;                    % In px; number of pixels from center over which we compute the phase gradient
zAvgROI = flatSufaceDepth ...
  + (1:50);               % In px; the first few pixels in depth from the surface are limited to Rayleigh surface waves 
airROI =...
  (flatSufaceDepth - 70):...
  (flatSufaceDepth - 50); % In px; air is defined here as the region of the tomogram above the tissue surface after flattening
                          % Used to compute SNR
nBinsForDirFilt = 20;     % Number of directions for directional filtering
corrWindowSizeDeltaXY = ...
  [2, 2];                 % In px; window size for 2D autocorrelation
dims2DAC = [2 3];         % Dimensions over which we will compute the 2D autocorreltion
aveDims2DAC = 1;          % Other dimensions, over which we will be averaging

% Visualization & graphing settings 
currFig = 0;
LATEX_DEF = {'Interpreter', 'latex'};
set(groot,'defaulttextinterpreter','latex');
set(groot, 'defaultAxesTickLabelInterpreter','latex');
diffCMap = colorcet('C3');
cMapDisp = colorcet('D6');
cMapDispMag = viridis;

% Compute size of cropped tomogram
[nZ, nX, nBscans, nChannels] = size(tom);
nY = nBscans / nBscanStepSize;
bscanROI = 1:nBscans;

% Calculate noise floor
noiseFloorDb = 10 * log10(mean(abs(tom(noiseFloorROI{:}, :, :)) .^ 2, [1 2 3]));
demodulationShiftPx = excitationFreqArray .* nX / alineRate;

%% ---------------------------------------------------------------------
% Surface detection & flattening
% ----------------------------------------------------------------------
% Tissue flattening includes surface detection. It also enables us to
% conveniently average across depth to visualize en face surface shear waves. 
tissueFlatteningOptions = struct('surfaceInterfaceDb', surfaceInterfaceDb,...
  'bigRegionFactor', bigRegionFactor, 'dcMask', dcMask,...
  'nBscanStepSize', nBscanStepSize, 'filterKernel', filterKernel,...
  'filterSizeSurface', filterSizeSurface, 'maxSurfaceGradient', maxSurfaceGradient,...
  'desiredTissueSurfaceDepth', flatSufaceDepth, 'figNum', currFig+1);
fprintf('Surface detection...\n');
[tomFlatX, targetSurfaceZPerY, ~, ~] = ...
  DetectTissueSurfaceAndFlatten(tom, tissueFlatteningOptions);
fprintf('done.\n');

%% ---------------------------------------------------------------------
% Compute displacement, unwrap, & surface wave correction
% ----------------------------------------------------------------------
% Compute displacement from tomogram (in um) with Doppler OCT. 
% We assume tissue all has the same refractive index.
dopplerFactor = wavelengthOCT / (4 * pi * refractiveIdx); % To convert from phase to µm
[displacementRaw, displacementPhasorRaw] = ...
  CalcDisplacementFromTom(tomFlatX, dopplerFactor,...
  'bscanGroupSize', nBscanStepSize, 'doSpatialFiltering', true, ...
  'filterRadii', dispFilterRadii);

% Unwrap phase, following Ghiglia DC and Romero LA, Optica Publishing Group (1994)
fprintf('Unwrapping %d Bscans...', size(displacementRaw, 3));
displacementUnwrappedX = (Perform2DDCTPhaseUnwrapping(displacementRaw / dopplerFactor) * dopplerFactor);
fprintf('done.\n');

% Surface wave correction, following Song et. al., J. Biomed. Opt 18, 121505 (2013).
% To avoid propagating displacement to the noise, we only add this corrections
% to regions with sufficient tomogram signal: 6 dB above noise floor and 
% below the tissue surface.
fprintf('Applying surface wave correction...\n');
displacementBscanStepSize = nBscanStepSize - 1;
displacementSurfWaveCorr = displacementUnwrappedX;
displacementMask = 10 * log10(abs(displacementPhasorRaw)) > 10 * log10(mean(10 .^ (noiseFloorDb(:) / 10)));
displacementMask = imclose(displacementMask, strel('cuboid', dispMaskFiltSize));
for thisY = 1:nY
  thisTissueSurface = targetSurfaceZPerY(1, thisY);
  surfaceWaveOffset = (refractiveIdx - 1) *...
    displacementUnwrappedX(thisTissueSurface + 10, :, thisY);
  displacementSurfWaveCorr(thisTissueSurface:end, :, thisY) =...
    displacementUnwrappedX(thisTissueSurface:end, :, thisY) +...
    displacementMask(thisTissueSurface:end, :, thisY) .* surfaceWaveOffset;
end
% Unwrap phase again after surface wave correction
fprintf('Unwrapping %d Bscans after surface wave correction...', size(displacementRaw, 3));
displacementSurfWaveCorr = (Perform2DDCTPhaseUnwrapping(displacementSurfWaveCorr / dopplerFactor) * dopplerFactor);
fprintf('done.\n');

%% ---------------------------------------------------------------------
% 2D demodulation
% ----------------------------------------------------------------------
fprintf('Demodulating shear wave displacent field... \n');

% Create and apply 2D hanning window 
[xMesh, yMesh] = meshgrid(linspace(-1, 1, nX), linspace(-1, 1, nY));
rMesh = sqrt(xMesh.^2 + yMesh.^2);  
hanning2D = zeros(size(rMesh));
hanning2D(rMesh <= R0hann) = 1;                  % Flat center
mask = (rMesh > R0hann) & (rMesh <= Rhann);      % Hann taper region
t = (rMesh(mask) - R0hann) / (Rhann - R0hann);   % Normalized 0 to 1
hanning2D(mask) = 0.5 * (1 + cos(pi * t));
hanningFilter = repmat(hanning2D, [1, 1, nZ]);   % Replicate along Z (uniform in Z)
hanningFilter = permute(hanningFilter, [3 2 1]); % Match original dimension order
if useHanningWindow
  displacementWin = hanningFilter .* displacementSurfWaveCorr;
else
  displacementWin = displacementSurfWaveCorr;
end
% Compute 2D fourier transform along x and y to visualize 2D power spectrum
disp2DFFT = fftshift(fftshift(fft(fft(ifftshift(ifftshift(displacementWin, 2), 3), [], 2), [], 3), 2), 3);
figure(currFig+2)
xlim2DFFT = ceil(demodulationShiftPx(end)*2);
imagesc(-xlim2DFFT:xlim2DFFT, -floor(nY/2):floor(nY/2), ...
  10*log10(abs(squeeze(mean(disp2DFFT(:,floor(nX/2)+(-xlim2DFFT:xlim2DFFT),:),1))).^2).',[15 55]), ...
  colormap(cmap('L20')), colorbar
axis equal tight;
title('2D FT (depth averaged) displacement prior to demodulation');
xlabel('kx')
ylabel('ky')

% Create empty variables to save displacement data
displacementDemodX = zeros([size(displacementWin) nFreqs]);
displacementDemodXY = zeros([size(displacementWin) nFreqs]);
displacementDemod = zeros([size(displacementWin) nFreqs]);

% Create vectors for applying phase ramps and lowpass filter
xVectPhase = -fix(nX/2):ceil(nX/2) - 1;
yVectPhase = 0:nY-1;
yVectPhase = permute(yVectPhase, [1 3 2]);
xVectLPF = -nX/2:nX/2-1;
yVectLPF = -(nY-1)/2:(nY-1)/2;

% Perform demodulation
figure(currFig+3); clf;
for thisFreqIdx =  1:nFreqs
  thisFreq = excitationFreqArray(thisFreqIdx);
  fprintf('Demodulating %d Hz \n', thisFreq);
  % Shift in x
  xDemodSlope = thisFreq/alineRate;
  displacementDemodX(:,:,:,thisFreqIdx) = displacementWin...
    .* exp(2i * pi * xDemodSlope * xVectPhase);
  % Shift in y
  yDemodSlope = nBscanStepSize * nAlinesPerBscan / alineRate * thisFreq;
  displacementDemodXY(:,:,:,thisFreqIdx) = displacementDemodX(:,:,:,thisFreqIdx)...
    .* exp(2i * pi * yDemodSlope * yVectPhase);
 
  % Apply lowpass filter in 2D
  thisDemodFiltHalfWidth = demodFiltHalfWidthArray(thisFreqIdx);
  demodLPF = exp(-(xVectLPF'.^2 + yVectLPF.^2) / (2*thisDemodFiltHalfWidth^2));
  demodLPF = permute(demodLPF, [3 1 2]);
  displacementDemod2DFFT = fftshift(fftshift(fft(fft(...
    ifftshift(ifftshift(displacementDemodXY(:, :, :, thisFreqIdx), 2), 3), [], 2), [], 3), 2), 3);
  displacementDemod2DFFT = displacementDemod2DFFT .* demodLPF;
  displacementDemod(:,:,:,thisFreqIdx) = fftshift(fftshift(ifft(ifft(...
    ifftshift(ifftshift(displacementDemod2DFFT, 2), 3), [], 2), [], 3), 2), 3);
  
  figure(currFig+3)
  plotLim2DFFT = demodFiltHalfWidthArray + 4;
  nexttile, imagesc(-plotLim2DFFT:plotLim2DFFT,-plotLim2DFFT:plotLim2DFFT, ...
    10*log10(abs(squeeze(mean(displacementDemod2DFFT(:,floor(nX/2)+(-plotLim2DFFT:plotLim2DFFT)+1,...
    (nY+1)/2+(-plotLim2DFFT:plotLim2DFFT)),1))).^2), [25 60]), ...
    colormap(cmap('L20')), colorbar
  axis equal tight;
  title([num2str(thisFreq) ' Hz']);
  drawnow
end
% Done with downshifting and filtering
fprintf('done.\n');

% ---------------------------------------------------------------------
% Generate displacement at *any* time step from just 2 Bscans at each y
% ----------------------------------------------------------------------
% Compute phase array
thisPhaseVec = linspace(0, 2 * pi * nPeriods, nPeriods * nTimeStepsPerPeriod);
for thisFreqIdx = 1:nFreqs
  thisFreq = excitationFreqArray(thisFreqIdx);
  % Plot B-scan (XZ plane) displacement video
  if showBscanDisplacementVideo
    figure(currFig+4); subplot(ceil(nFreqs/2),2,thisFreqIdx);
    for thisPhase = thisPhaseVec
      imagesc(squeeze(real(displacementDemod(:, :, generateThisY, thisFreqIdx)...
        .* exp(-1i .* thisPhase))), displacementLimArray(thisFreqIdx,:))
      colorbar, colorbarlbl('[\mum]'), colormap(cMapDisp)
      title(sprintf('Demodulated displacement\n B-scan (XZ Plane) %d Hz', thisFreq)), xlabel('x'), ylabel('z')
      drawnow
    end
  end
  % Plot en face (XY plane) displacement video
  if showEnFaceDisplacementVideo
    figure(currFig+5); subplot(ceil(nFreqs/2),2,thisFreqIdx);
    for thisPhase = thisPhaseVec
      imagescnan(squeeze(real(squeeze(mean(displacementDemod(zAvgROI,:,:, thisFreqIdx),1)).' .*...
        exp(-1i .* thisPhase))), displacementLimArray(thisFreqIdx,:))
      colorbar, colorbarlbl('[\mum]'), colormap(cMapDisp)
      title(sprintf('Demodulated displacement\n En-face (XY Plane) %d Hz', thisFreq)), xlabel('x'), ylabel('z')
      drawnow
    end
  end
end

%% -------------------------------------------------------------
% Directional filtering
% -------------------------------------------------------------
% First, downscale in X to match Y where both have an even length.
nYDS = nY;
nXDS = nYDS;
nZDS = numel(zAvgROI);
displacementDSDirFilt = zeros([nZDS, nXDS, nYDS, nBinsForDirFilt, nFreqs]);
displacementNoiseFloor = zeros(1, nFreqs);
for thisFreqIdx = 1:nFreqs
  fprintf('Directional filtering for %d Hz \n', excitationFreqArray(thisFreqIdx));
  % Downsample
  displacementDS = ipermute(imresize(permute(displacementDemod(:,:,:,thisFreqIdx), ...
    [2 3 1]), [nXDS nYDS]), [2 3 1]);
  % Calculate NoiseFloor
  displacementNoiseFloor(thisFreqIdx) = mean(abs(displacementDS(airROI, :, :)), [1 2 3]);
  % Compute 2D FFT across x and y dimensions, which should also be the same length now.
  displacementDSFTXY = fftshift(fftshift(fft(fft(...
    ifftshift(ifftshift(displacementDS(zAvgROI, :, :), 2), 3), [], 2), [], 3), 2), 3);
  % Create directional filters
  [dirFiltBank] = CreateDirectionalFilters(nBinsForDirFilt, nXDS, nYDS);
  % Move directions to 4th index to match displacement tomogram
  dirFiltBank = permute(dirFiltBank, [4 2 1 3]);
  % Apply directional filters to entire displacement field
  displacementDSFTDirFilt = displacementDSFTXY .* dirFiltBank;
  displacementDSDirFilt(:,:,:,:,thisFreqIdx) = fftshift(fftshift(ifft(ifft(...
    ifftshift(ifftshift(displacementDSFTDirFilt, 2), 3), [], 2), [], 3), 2), 3);
end
fprintf('done.\n');

%% -------------------------------------------------------------
% AC phase gradient
% ------------------------------------------------------------
xAxisSpacing = scanWidthX / nXDS; % in mm/px
yAxisSpacing = scanWidthY / nYDS; % in mm/px
nWindows2DX = floor(nXDS / corrWindowSizeDeltaXY(1));
nWindows2DY = floor(nYDS / corrWindowSizeDeltaXY(2));
% Calculate autocorrelation
acDeltaXYPhaseChangeArray = zeros([nWindows2DX, nWindows2DY, nBinsForDirFilt, nFreqs], 'single');
acDeltaXYMeanMagArray = zeros([nWindows2DX, nWindows2DY, nBinsForDirFilt, nFreqs], 'single');

for thisFreqIdx = 1:nFreqs
  fprintf('DPGA for %d Hz \n', excitationFreqArray(thisFreqIdx));
  % Loop through each directionally filtered displacement field
  for thisDir = 1:nBinsForDirFilt
    thisDisplacementDS = displacementDSDirFilt(:, :, :, thisDir, thisFreqIdx);
    acDeltaXYPhaseChange = zeros([nWindows2DX, nWindows2DY], 'single');
    [acDeltaXY, array, acDeltaXYMeanMag] = CalcWindowed2DXYAutocorrelation(...
      thisDisplacementDS, corrWindowSizeDeltaXY, dims2DAC, aveDims2DAC);
    % Normalize ACs
    acDeltaXY = acDeltaXY ./ acDeltaXY(:, corrWindowSizeDeltaXY(1), corrWindowSizeDeltaXY(2), :, :);
    % Compute phase gradient within each window
    for thisXWin = 1:nWindows2DX
      for thisYWin = 1:nWindows2DY
        thisAC = shiftdim(acDeltaXY(1, :, :, thisXWin, thisYWin), 1);
        thisACPhase = angle(thisAC);
        thisACPhase = Perform2DDCTPhaseUnwrapping(thisACPhase);
        % All Xs and Ys here will be flipped from the expected order because the
        % 1st index is X and second index is Y which is the opposite of how gradient works.
        [acPhaseGradY, acPhaseGradX] = gradient(thisACPhase, yAxisSpacing, xAxisSpacing);
        deltaXAxis = -corrWindowSizeDeltaXY(1) + 1:corrWindowSizeDeltaXY(1) - 1;
        deltaYAxis = -corrWindowSizeDeltaXY(2) + 1:corrWindowSizeDeltaXY(2) - 1;
        acPhaseGradMag = sqrt(acPhaseGradX(corrWindowSizeDeltaXY(1), corrWindowSizeDeltaXY(2)) .^ 2 +...
          acPhaseGradY(corrWindowSizeDeltaXY(1), corrWindowSizeDeltaXY(2)) .^ 2);
        acDeltaXYPhaseChange(thisXWin, thisYWin) = acPhaseGradMag;
        acDeltaXYPhaseChangeArray(:, :, thisDir, thisFreqIdx) = acDeltaXYPhaseChange;
        acDeltaXYMeanMagArray(:, :, thisDir, thisFreqIdx) = acDeltaXYMeanMag;
      end
    end
  end
end
fprintf('done.\n');
%% ---------------------------------------------------------------------
% AsyncOCE and DPGA RESULTS
% ----------------------------------------------------------------------
% Mask by magnitude relative to displacement noise floor SNR.
acDeltaXYPhaseChangeArrayMasked = acDeltaXYPhaseChangeArray;
for thisFreqIdx = 1:nFreqs
  tempMasked = acDeltaXYPhaseChangeArrayMasked(:,:,:,thisFreqIdx);
  tempMasked(acDeltaXYMeanMagArray(:,:,:,thisFreqIdx) <  displacementNoiseFloor(thisFreqIdx)) = nan;
  acDeltaXYPhaseChangeArrayMasked(:,:,:,thisFreqIdx) = tempMasked;
end
% Average across all directions, assuming a laterally isotropic sample
kWavenumber = mean(acDeltaXYPhaseChangeArrayMasked, 3, 'omitnan');
% Compute wavespeed [m/s] from wavenumber [1/mm]
cWavespeed = zeros([nWindows2DX, nWindows2DY, nFreqs]);
for thisFreqIdx = 1:nFreqs
  cWavespeed(:,:,thisFreqIdx) = 2 * pi ./ kWavenumber(:,:,:,thisFreqIdx) / 1000 * excitationFreqArray(thisFreqIdx);
end
% Mask results by Hanning window 
if useHanningWindow
  hanningMask = resize(squeeze(hanningFilter(1,:,:)),[nWindows2DY nWindows2DX]);
  hanningMask(hanningMask<0.1) = nan;
  hanningMask(hanningMask>=0.1) = 1;
  kWavenumber = hanningMask .* kWavenumber;
  cWavespeed = hanningMask .* cWavespeed; 
end

% Plot results
figure(currFig+6); clf;
tiledlayout(nFreqs,2,'Padding', 'none', 'TileSpacing', 'compact');
for thisFreqIdx = 1:nFreqs
    % Wavenumber 
    wavenumber = nexttile;
    imagescnan(kWavenumber(:,:,:,thisFreqIdx),[0 2]); 
    colormap(wavenumber, viridis);
    colorbar; colorbarlbl('[1/mm]'); 
    title('wavenumber k'); xlabel('x'); ylabel('y');
    % Wavespeed
    wavespeed = nexttile; 
    imagescnan(cWavespeed(:,:,thisFreqIdx),[2 18]); 
    colormap(wavespeed,colorcet('L20'));
    colorbar; colorbarlbl('[m/s]'); 
    title('Wavespeed c'); xlabel('x'); ylabel('y');
end    