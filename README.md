# AsyncOCE2D
Asynchronous Optical Coherence Elastography (AsyncOCE) with 2D direct demodulation and multi-frequency imaging capability.

## Instructions
* **Running the code on sample data:** Download <code>tom.mat</code> (1.50 GB) from Figshare [1] and place in the same folder as <code>AsyncOCEmultiFreqAnalysis.m</code>.
* **Running the code on your own data:** To process your own data, you should provide a variable <code>tom</code> that contains a complex-valued tomogram with dimensions [Z, X, Bscans, Polarization Channels] AND update other parameters.
* To select optimal frequencies for AsyncOCE and multi-frequency imaging, run <code>AsyncOCEfreqSelection.m</code>. Make sure to update all relevant OCT system, aquisition, and sample parameters. 

## Contact
Ginger Schmidt, Wellman Center for Photomedicine, Harvard Medical School, Boston, MA. gingers@mit.edu

## Version
**1.0** - Release version

[1] [https://doi.org/10.6084/m9.figshare.32572722](https://doi.org/10.6084/m9.figshare.32572722)
