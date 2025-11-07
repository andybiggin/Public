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

function SHAnalogues = SHAnalogueCalc(GaussCoeffs)

% Check the number of terms and timesteps in GaussCoeffs 
[numTerms, numTimesteps] = size(GaussCoeffs);

if numTerms < 120
    error('GaussCoeffs must have at least 120 rows.');
elseif numTerms > 120
    GaussCoeffs = GaussCoeffs(1:120, :);
    warning('GaussCoeffs has been truncated to degree and order 10.');
end

% Calculate field components at each timestep
[ADF, NADF, TF] = NADFCalc(GaussCoeffs, 10);
ADF = ADF ./ 1000; % Convert to uT
NADF = NADF ./ 1000; % Convert to uT
TF = TF ./ 1000; % Convert to uT

% Calculate SHAnalogues and associated parameters
ADFmed = median(ADF);
ADFiqr = iqr(ADF);
NADFmed = median(NADF);
NADFiqr = iqr(NADF);
TFmed = median(TF);
TFiqr = iqr(TF);
Roughness = sqrt(NADFmed/ADFmed);
Volatility = sqrt(TFiqr/ADFmed);

% Create output table
SHAnalogues = table(numTimesteps, ADFmed, ADFiqr, NADFmed, NADFiqr, ...
    TFmed, TFiqr, Roughness, Volatility, ...
    'VariableNames', {'Timesteps','ADFmed (microT)', ...
    'ADFiqr (microT)', 'NADFmed (microT)', ...
    'NADFiqr (microT)', 'TFmed (microT)', ...
    'TFiqr (microT)', 'Roughness', 'Volatility'});
end


function [ADF,NADF,Total_Field] = NADFCalc(gh_full,maxdegree)

%Preallocate memory
MeanSqField_surface = zeros(maxdegree,size(gh_full,2)); MeanSqField_surface=[];
MeanSqField_surface_NADF = zeros(maxdegree,size(gh_full,2)); MeanSqField_surface_NADF=[];
MeanField_surface = zeros(maxdegree,size(gh_full,2)); MeanField_surface=[];
MeanField_surface_NADF = zeros(maxdegree,size(gh_full,2)); MeanField_surface_NADF=[];

%Define field without the axial dipole term
gh_full_NADF = gh_full;
gh_full_NADF(1,:) = zeros(1,size(gh_full,2));

%For each timestep
%Calculate mean square surface field due to all terms of degree l using
%equation 24.21 of Stacey 1992

for degree = 1:maxdegree
    startrow = (degree+1)*(degree-1) + 1;
    endrow = (degree+2)*degree;

    for timestep = 1:size(gh_full,2)

        MeanSqField_surface = (degree+1)*sum((gh_full(startrow:endrow,timestep)).^2);
        MeanSqField_surface_NADF = (degree+1)*sum((gh_full_NADF(startrow:endrow,timestep)).^2);
        
        %Take sqrt to get mean field strength
        MeanField_surface(degree,timestep) = sqrt(MeanSqField_surface);
        MeanField_surface_NADF(degree,timestep) = sqrt(MeanSqField_surface_NADF);

    end
end

% Derive total field and components by summing across degrees 
Total_Field = sqrt(sum(MeanField_surface.^2));
ADF = abs(sqrt(2).* gh_full(1,:));
NADF = sqrt(sum(MeanField_surface_NADF.^2));

end