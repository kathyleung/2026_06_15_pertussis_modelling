function out = fig_MRBP(dateZero,allObsTest, prcMonthlyAvgRho, prcDataAvgRhoMRBP, prcDataAvgRhoMRBPCI, prcDataAvgRhoMT28, prcDataAvgRhoMT28CI)
% FIG_MRBP Plots monthly proportion of MRBP and MRBP-MT28 strains
%
% Inputs:
%   allObsTest - Matrix with column 1 = mid day of each month, column 2 = total tests
%   prcMonthlyAvgRho - 3D matrix with model estimates
%       (:,:,1) - 50th percentile (median), cols 1-3 = MSBP, MRBP, MRBP-MT28
%       (:,:,2) - 2.5th percentile (lower 95% CrI)
%       (:,:,3) - 97.5th percentile (upper 95% CrI)
%   prcDataAvgRhoMRBP - Binomial estimate of MRBP proportion from data
%   prcDataAvgRhoMRBPCI - 95% CI for MRBP proportion (columns: lower, upper)
%   prcDataAvgRhoMT28 - Binomial estimate of MRBP-MT28 proportion from data
%   prcDataAvgRhoMT28CI - 95% CI for MRBP-MT28 proportion (columns: lower, upper)
%
% Output:
%   out - Figure handle

% Define colors following the project conventions
modelColorMRBP = [0, 0.4470, 0.7410];      % Blue for MRBP model
modelColorMT28 = [0, 0.2, 0.5];            % Dark blue for MRBP-MT28 model
dataColorMRBP = [0.8500, 0.3250, 0.0980];  % Orange for MRBP data
dataColorMT28 = [0.6350, 0.0780, 0.1840];  % Dark red for MRBP-MT28 data

% Create figure
fig_handle = figure(8);
clf; % Clear figure before plotting
hold on;

% Get time points (mid day of each month)
timePoints = allObsTest(:,1);
numTests = allObsTest(:,2);

% Define cutoff date for 2021 (April 1, 2021)
cutoff2021 = days(datetime('2021-04-01','Format','yyyy-MM-dd') - dateZero);

% Find indices for before and after 2021
idxBefore2021 = timePoints < cutoff2021;
idxAfter2021 = timePoints >= cutoff2021;

% Find indices where tests were performed (exclude months with no tests)
validDataIdx = numTests > 0;
validDataIdxBefore2021 = validDataIdx & idxBefore2021;
validDataIdxAfter2021 = validDataIdx & idxAfter2021;

% Extract model estimates
% Column 2 = MRBP, Column 3 = MRBP-MT28
modelMRBP_median = prcMonthlyAvgRho(:,2,1);
modelMRBP_lower = prcMonthlyAvgRho(:,2,2);
modelMRBP_upper = prcMonthlyAvgRho(:,2,3);

modelMT28_median = prcMonthlyAvgRho(:,3,1);
modelMT28_lower = prcMonthlyAvgRho(:,3,2);
modelMT28_upper = prcMonthlyAvgRho(:,3,3);

% --- Plot MRBP (before 2021 only) ---
% Get time points before 2021
timePointsBefore2021 = timePoints(idxBefore2021);
modelMRBP_median_before = modelMRBP_median(idxBefore2021);
modelMRBP_lower_before = modelMRBP_lower(idxBefore2021);
modelMRBP_upper_before = modelMRBP_upper(idxBefore2021);

% Model estimates with shaded 95% CrI (blue)
x_coords_MRBP = [timePointsBefore2021; flipud(timePointsBefore2021)];
y_coords_MRBP = [modelMRBP_lower_before; flipud(modelMRBP_upper_before)];
fill(x_coords_MRBP(:)', y_coords_MRBP(:)', modelColorMRBP, 'FaceAlpha', 0.2, 'EdgeColor', 'none');

% Model median line (blue)
h_model_MRBP = plot(timePointsBefore2021, modelMRBP_median_before, '-', 'Color', modelColorMRBP, 'LineWidth', 1.5);

% Data points with error bars (orange) - only for valid data before 2021
validTimePointsBefore2021 = timePoints(validDataIdxBefore2021);
validMRBP = prcDataAvgRhoMRBP(validDataIdxBefore2021);
validMRBP_lowerCI = prcDataAvgRhoMRBPCI(validDataIdxBefore2021, 1);
validMRBP_upperCI = prcDataAvgRhoMRBPCI(validDataIdxBefore2021, 2);

h_data_MRBP = errorbar(validTimePointsBefore2021, validMRBP, ...
    validMRBP - validMRBP_lowerCI, ...
    validMRBP_upperCI - validMRBP, ...
    'o', 'Color', dataColorMRBP, 'LineWidth', 1, 'MarkerSize', 5, ...
    'MarkerFaceColor', dataColorMRBP, 'CapSize', 3);

% --- Plot MRBP-MT28 (after 2021 only) ---
% Get time points after 2021
timePointsAfter2021 = timePoints(idxAfter2021);
modelMT28_median_after = modelMT28_median(idxAfter2021);
modelMT28_lower_after = modelMT28_lower(idxAfter2021);
modelMT28_upper_after = modelMT28_upper(idxAfter2021);

% Model estimates with shaded 95% CrI (green)
x_coords_MT28 = [timePointsAfter2021; flipud(timePointsAfter2021)];
y_coords_MT28 = [modelMT28_lower_after; flipud(modelMT28_upper_after)];
fill(x_coords_MT28(:)', y_coords_MT28(:)', modelColorMT28, 'FaceAlpha', 0.2, 'EdgeColor', 'none');

% Model median line (green)
h_model_MT28 = plot(timePointsAfter2021, modelMT28_median_after, '-', 'Color', modelColorMT28, 'LineWidth', 1.5);

% Data points with error bars (dark red) - only for valid data after 2021
validTimePointsAfter2021 = timePoints(validDataIdxAfter2021);
validMT28 = prcDataAvgRhoMT28(validDataIdxAfter2021);
validMT28_lowerCI = prcDataAvgRhoMT28CI(validDataIdxAfter2021, 1);
validMT28_upperCI = prcDataAvgRhoMT28CI(validDataIdxAfter2021, 2);

h_data_MT28 = errorbar(validTimePointsAfter2021, validMT28, ...
    validMT28 - validMT28_lowerCI, ...
    validMT28_upperCI - validMT28, ...
    's', 'Color', dataColorMT28, 'LineWidth', 1, 'MarkerSize', 5, ...
    'MarkerFaceColor', dataColorMT28, 'CapSize', 3);

% --- Format axes ---
xlabel('Year', 'FontSize', 12);
ylabel('Proportion', 'FontSize', 12);
title('Monthly proportion of MRBP and MRBP-MT28 strains', 'FontSize', 14);

% Set y-axis limits
ylim([0, 1]);

% Format x-axis as dates
ax = gca;
set(ax, 'FontSize', 11, 'LineWidth', 1);

% Turn off box and grid
ax.Box = 'off';
grid off;

% Create date-based tick marks for January of each year
% Determine the date range from the data
start_date = dateZero + min(timePoints);
end_date = dateZero + max(timePoints);

% Create a vector of all years in the range
start_year = year(start_date);
end_year = year(end_date);
years = start_year:end_year;

% Generate tick positions for January 1st of each year
tick_positions = zeros(1, length(years));
tick_labels = cell(1, length(years));

for ii = 1:length(years)
    tick_date = datetime(years(ii), 1, 1);
    tick_positions(ii) = days(tick_date - dateZero);
    tick_labels{ii} = num2str(years(ii));
end

% Apply tick marks
xticks(tick_positions);
xticklabels(tick_labels);

% Set x-axis limits to fit the data nicely
xlim([min(timePoints) - 30, max(timePoints) + 30]);

% Rotate x-axis labels for better readability
xtickangle(45);

% --- Create legend ---
lgd = legend([h_model_MRBP, h_data_MRBP, h_model_MT28, h_data_MT28], ...
    {'MRBP (Model)', 'MRBP (Data)', 'MRBP-MT28 (Model)', 'MRBP-MT28 (Data)'}, ...
    'Location', 'northwest', 'FontSize', 10);
lgd.Box = 'off';

hold off;

% Return figure handle
out = fig_handle;

end
