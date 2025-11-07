SHAnalogueCalc.m is a MATLAB function to calculate the Spherical Harmonic Analogues and associated parameters outlined in:

Biggin, A.J., (2025). Spherical Harmonic Analogues: robust measures of
palaeomagnetic field behaviour obtained using an ensemble of geodynamo
simulations. Submitted to Geophysical Journal International

Input format is in the header comments of the function and appended to end of this file
GGF100k_GaussCoeffs.mat contains a matrix of the correct format to use as a test. 

To run in MATLAB:
1. ensure GaussCoeffs is in your workspace (e.g. by opening GGF100k_GaussCoeffs.mat)
2. Type in command line: SHAnalogues = SHAnalogueCalc(GaussCoeffs)

If you don't have a MATLAB license, a free alternatives is: https://octave-online.net/
You will need to sign up but not download anything.

Then follow these steps:
1. Click upload symbol under files and choose SHAnalogueCalc.m and an appropriate .mat file
2. Type: load('GGF100k_GaussCoeffs.mat') or similar to get GaussCoeffs in workspace
3. Type: pkg load tablicious - this allows Octave to use tables
4. Type: SHAnalogues = SHAnalogueCalc(GaussCoeffs)
5. Type: table2struct(SHAnalogues(1,:)) to display the output on the screen



%Function to calculate Spherical Harmonic Analalogues and associated
%parameters from a time series of Gauss coefficients output from a 
% geomagnetic field model or geodynamo simulation. Based on:

% Biggin, A.J., (2025). Spherical Harmonic Analogues: robust measures of
% palaeomagnetic field behaviour obtained using an ensemble of geodynamo
% simulations. Submitted to Geophysical Journal International

% Input = GaussCoeffs
%   - a matrix containing:
%       - Gauss coeffs in 120 rows where:
%            row1 = g10, row2 =g11, row3=h11, row4 = g20,... row120 = h1010
%            units of nT
%       - any number of timesteps as columns
%
% Output = SHAnalogues
%   - a table with headers
% 
% Andy Biggin, 7th Nov 2025