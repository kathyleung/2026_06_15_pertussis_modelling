function [yearlyIAR, yearlyIAR_prctile] = calcAgeGroupIAR(ageX, ageY, yearlyAgeSpecificIARRev, ageGroupLower, ageGroupUpper, totalPopulation)
% CALCAGEGROUPIAR Calculate yearly infection attack rates for a custom age group
%
% Inputs:
%   ageX - Lower bound of the age group (in years)
%   ageY - Upper bound of the age group (in years)
%   yearlyAgeSpecificIARRev - 3D matrix of yearly age-specific infection counts
%       Dimension 1: years (2014-2024, 11 years)
%       Dimension 2: age groups (25 groups)
%       Dimension 3: MCMC simulations
%   ageGroupLower - Vector of lower bounds for each age group (in years)
%   ageGroupUpper - Vector of upper bounds for each age group (in years)
%   totalPopulation - Vector of population sizes for each age group (25 values)
%
% Outputs:
%   yearlyIAR - Matrix of yearly infection attack rates for age group X-Y
%       Dimension 1: years (11)
%       Dimension 2: MCMC simulations
%   yearlyIAR_prctile - Matrix with median and 95% CrI
%       Column 1: median (50th percentile)
%       Column 2: lower bound (2.5th percentile)
%       Column 3: upper bound (97.5th percentile)
%       Rows: years (11)

% Find age groups that fall within the range [ageX, ageY)
% An age group is included if it overlaps with [ageX, ageY)
ageGroupIdx = find(ageGroupLower < ageY & ageGroupUpper > ageX);

if isempty(ageGroupIdx)
    error('No age groups found within the specified range [%g, %g)', ageX, ageY);
end

% Get dimensions
numYears = size(yearlyAgeSpecificIARRev, 1);
numSimulations = size(yearlyAgeSpecificIARRev, 3);

% Calculate total population for the selected age groups
totalPopAgeGroup = sum(totalPopulation(ageGroupIdx));

% Calculate population-weighted average of age-specific IARs
% Since yearlyAgeSpecificIARRev already contains IAR percentages for each age group,
% we need to compute: IAR(X-Y) = sum(IAR_i * Pop_i) / sum(Pop_i)
yearlyIAR = zeros(numYears, numSimulations);
for iYear = 1:numYears
    for iSim = 1:numSimulations
        % Population-weighted sum of IARs
        weightedIARSum = sum(yearlyAgeSpecificIARRev(iYear, ageGroupIdx, iSim) .* totalPopulation(ageGroupIdx));
        % Divide by total population to get weighted average IAR
        yearlyIAR(iYear, iSim) = weightedIARSum / totalPopAgeGroup;
    end
end

% Calculate percentiles (median and 95% CrI) across simulations
yearlyIAR_prctile = prctile(yearlyIAR, [50, 2.5, 97.5], 2);

% % Display results
% fprintf('\nYearly Infection Attack Rates for age group %.2f-%.2f years:\n', ageX, ageY);
% fprintf('Age groups included: ');
% for i = 1:length(ageGroupIdx)
%     if ageGroupLower(ageGroupIdx(i)) < 1
%         fprintf('%.0f-%.0f months', ageGroupLower(ageGroupIdx(i))*12, ageGroupUpper(ageGroupIdx(i))*12);
%     else
%         fprintf('%.1f-%.1f years', ageGroupLower(ageGroupIdx(i)), ageGroupUpper(ageGroupIdx(i)));
%     end
%     if i < length(ageGroupIdx)
%         fprintf(', ');
%     end
% end
% fprintf('\n\n');
% 
% years = 2014:2024;
% fprintf('Year\t\tMedian\t\t2.5%%\t\t97.5%%\n');
% fprintf('----\t\t------\t\t----\t\t-----\n');
% for iYear = 1:numYears
%     fprintf('%d\t\t%.4f\t\t%.4f\t\t%.4f\n', years(iYear), ...
%         yearlyIAR_prctile(iYear, 1), yearlyIAR_prctile(iYear, 2), yearlyIAR_prctile(iYear, 3));
% end

end
