function [dirFiltBank] = CreateDirectionalFilters(nBins, nX, nY)

  % Create directional filters for DPGA
  % nBins:   Number of directions or "pie slices"
  % nX:      Dimension for filter 
  % nY:      Dimension for filter 
  % 
  % EXAMPLE
  % [dirFiltBank] = CreateDirectionalFilters(nBinsForDirFilt, nXDS, nYDS);
  % dirFiltBank has dimensions of [nBins nY nX] 
  %
  % Authors:  Ginger Schmidt (1,2), Néstor Uribe-Patarroyo (1,2) 
  % 1. Wellman Center for Photomedicine, Harvard Medical School, Massachusetts
  % General Hospital, 40 Blossom Street, Boston, MA, USA
  % 2. Institute for Medical Engineering and Science, Massachusetts Institute 
  % of Technology, 77 Massachusetts Avenue, Cambridge,, MA, USA
  % <uribepatarroyo.nestor@mgh.harvard.edu>
  
  % Make pie slice filters based on arctan angle. 
  dirFiltAngles = linspace(0, 2 * pi - 2 * pi / nBins, nBins) - pi;
  [dirFiltX, dirFiltY] = meshgrid(-fix(nX / 2):ceil(nX / 2) - 1, -fix(nY / 2):ceil(nY / 2) - 1);
  [dirFiltTheta, ~] = cart2pol(dirFiltX, dirFiltY);
  dirFiltTheta = angle(exp(1i * (dirFiltTheta + pi)));
  dirFiltBank = zeros(nX, nY, nBins, 'single');
  
  for thisBin = 1:nBins
    dirFiltAngleHalfWidth = 2 * pi / (nBins);
    if thisBin < floor(nBins / 2)
      dirFiltBank(:, :, thisBin) = exp(-(angle(exp(1i * (dirFiltTheta + pi))) - (dirFiltAngles(thisBin) + pi)) .^ 2 / dirFiltAngleHalfWidth .^ 2);
    else
      dirFiltBank(:, :, thisBin) = exp(-(dirFiltTheta - dirFiltAngles(thisBin)) .^ 2 / dirFiltAngleHalfWidth .^ 2);
    end
  end
  
  % Delete DC component
  dirFiltBank(fix(nY / 2) + 1, fix(nX / 2) + 1, :) = 0;

end