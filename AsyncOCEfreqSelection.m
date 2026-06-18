% This script generates optimal frequencies for AsyncOCE.
% Users should modify the first section to accurately reflect their OCT
% imaging system, desired acquisition parameters, and approximate sample
% wavespeeds. Theoretical k-space locations and bandwidths for each of the 
% optimized frequencies are plotted. 
% Works for single AND multi-frequency imaging. 

% Authors:  Ginger Schmidt (1,2), Néstor Uribe-Patarroyo (1,2) 
% 1. Wellman Center for Photomedicine, Harvard Medical School, Massachusetts
% General Hospital, 40 Blossom Street, Boston, MA, USA
% 2. Institute for Medical Engineering and Science, Massachusetts Institute 
% of Technology, 77 Massachusetts Avenue, Cambridge,, MA, USA
% <uribepatarroyo.nestor@mgh.harvard.edu>

% ----------------------------------------------------------------------
% MODIFY THIS SECTION FOR YOUR OWN SYSTEM
% ----------------------------------------------------------------------
% OCT imaging parameters 
alineRate = 100084;      % In [Hz]; May need to be calibrated for individual systems. 
                         % Precision to nearest 1 Hz is critical! 
nAlinesPerBscan = 2048;  % RAW number of A-lines per B-scan acquired during imaging.
nAlinesCropped = 128;    % Number of A-lines cropped out, such as due to flyback. 
Nfy = 75;                % Number of out-of-plane y-locations sampled.
nBscansPerY = 2;         % Number of repeat B-scans per y-location. 
scanWidthX = 12;         % In [mm]; For approximating k-space ring radius.
scanWidthY = 12;         % In [mm]; For approximating k-space ring radius.

% Shear wave excitation frequency selection parameters
% Set nFreqsPerVol = 1 and nVols = 1 for single frequency imaging. 
% Or generate many frequencies and just pick 1 to use! 
minFreq = 500;           % In [Hz]; Minimum desired frequency. 
maxFreq = 3000;          % In [Hz]; Maximum desired frequency. 
nFreqsPerVol = 5;        % Number of frequencies per volume.
nVols = 3;               % Number of volumes. 
freqBiasAmplitude = 2;   % Tune this value to move frequencies closer or further away from ky = 0; 

% Shear wave speed approximation, for visualizing k-space ring radius. 
% Assumes linear visoelasticity between lowest and highest frequency. 
minWavespeed = 5;        % In [m/s]; 
maxWavespeed = 12;       % In [m/s]; 

% ----------------------------------------------------------------------
% COMPUTE ADDITIONAL PARAMETERS AND EXCITATION FREQS
% ----------------------------------------------------------------------
% These are defined by the parameters above. Change those to modify these!
Nfx = nAlinesPerBscan...
    -nAlinesCropped;     % Number of A-lines AFTER cropping, going into the FFT for analysis. 
dT = nAlinesPerBscan...
    /alineRate;          % In [seconds]; Time between measurements of displacement at the same location. 
nFreqs = nFreqsPerVol ...
    * nVols;             % Total number of frequencies.
wavespeedAll = 1000 * linspace(minWavespeed, maxWavespeed, nFreqs);
                         % In [mm/s]; 
                         
% Construct frequency array
excitationFreqAll = linspace(minFreq, maxFreq, nFreqs);
% Add 0.5 so frequencies are a whole number + one half between measurements. 
% If frame rate (dT) is a perfect multiple of shear wave period, 
% the measured displacement will be zero! Leads to no or poor SNR! 
excitationFreqAll = 1/dT * (floor(excitationFreqAll*dT)+0.5);

% Spread frequencies and wavespeeds across volumes. 
% This keeps excitation frequencies as far apart as possible in k-space.
excitationFreqPerVol = zeros(nFreqsPerVol, nVols);
wavespeedPerVol =  zeros(nFreqsPerVol, nVols);
for thisVol = 1:nVols
    excitationFreqPerVol(:,thisVol) = excitationFreqAll(thisVol:nVols:end);
    wavespeedPerVol(:,thisVol) = wavespeedAll(thisVol:nVols:end);
end

% The frequencies are currently all aligned along ky = 0. 
% Apply an alternating bias to spread them further apart. 
freqBias = ones(nFreqsPerVol,nVols);
freqBias(2:2:end,:) = -1;
freqBias = freqBiasAmplitude*freqBias;
excitationFreqPerVol = excitationFreqPerVol + freqBias;
excitationFreqPerVol = round(excitationFreqPerVol);

% ----------------------------------------------------------------------
% Plot frequencies in k-space to confirm sufficient seperation. 
% ----------------------------------------------------------------------
figure(1);
clf; 
for thisVol = 1:nVols
  % Compute center of carrier frequency along x and y. 
  Kcx = excitationFreqPerVol(:,thisVol)/alineRate * Nfx;
  Kcy = excitationFreqPerVol(:,thisVol)/alineRate * Nfy * nBscansPerY * nAlinesPerBscan;
  Kcy = mod(Kcy,Nfy); % Kcy aliases up to hundreds of times. 
  Kcy(Kcy>(Nfy-1)/2) = Kcy(Kcy>(Nfy-1)/2) - Nfy;
  % Compute shear wave ring radius in k-space. 
  % ASSUMES THAT scanWidthX and scanWidthY ARE EQUAL. 
  Kb = 2*excitationFreqPerVol(:,thisVol)./wavespeedPerVol(:,thisVol) * scanWidthX;

  % Plot carrier frequiences in k-space. 
  nexttile, viscircles([Kcx, Kcy],Kb);
  axis image
  ylim([-(Nfy-1)/2 (Nfy-1)/2])
  xlim([0 Kcx(end)*1.5])
  title(['Volume ' num2str(thisVol)])
  xlabel('k_x [px]')
  ylabel('k_y [px]')
  % Label excitation frequencies in [Hz]
  for i = 1:nFreqsPerVol
    text(Kcx(i), Kcy(i), sprintf('%g', excitationFreqPerVol(i, thisVol)), ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle');
  end
end

% Print excitation frequencies
for v = 1:size(excitationFreqPerVol,2)
    fprintf('Volume %d: [', v);
    fprintf('%g, ', excitationFreqPerVol(1:end-1,v));
    fprintf('%g] Hz\n', excitationFreqPerVol(end,v));
end

if scanWidthX ~= scanWidthY
    warning('scanWidthX (%.1f mm) and scanWidthY (%.1f mm) are not equal, so k-space plots may not be accurate.', ...
            scanWidthX, scanWidthY);
end