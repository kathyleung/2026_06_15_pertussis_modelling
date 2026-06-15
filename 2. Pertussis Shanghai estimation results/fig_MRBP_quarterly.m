function out = fig_MRBP_quarterly(dateZero, allObsTest, allObsMutant, prcMonthlyAvgRho)
% FIG_MRBP_QUARTERLY Plots proportion of MRBP and MRBP-MT28 strains
%   with data aggregated every 3 months and model estimates shown monthly
%
% Inputs:
%   dateZero - Reference date for time calculations
%   allObsTest - Matrix with column 1 = mid day of each month, column 2 = total tests
%   allObsMutant - Matrix with mutant counts (col 1 = MRBP, col 2 = MT28)
%   prcMonthlyAvgRho - 3D matrix with model estimates
%       (:,:,1) - 50th percentile (median), cols 1-3 = MSBP, MRBP, MRBP-MT28
%       (:,:,2) - 2.5th percentile (lower 95% CrI)
%       (:,:,3) - 97.5th percentile (upper 95% CrI)
%
% Output:
%   out - Figure handle

% Define colors following the project conventions
modelColorMRBP = [0, 0.4470, 0.7410];      % Blue for MRBP model
modelColorMT28 = [0, 0.2, 0.5];            % Dark blue for MRBP-MT28 model
dataColorMRBP = [0.8500, 0.3250, 0.0980];  % Orange for MRBP data
dataColorMT28 = [0.6350, 0.0780, 0.1840];  % Dark red for MRBP-MT28 data

% Create figure
fig_handle = figure(9);
clf; % Clear figure before plotting
hold on;

% Get time points (mid day of each month)
timePoints = allObsTest(:,1);
numTests = allObsTest(:,2);
numMonths = length(timePoints);

% Aggregate data every 3 months
numQuarters = floor(numMonths / 3);
quarterlyTimePoints = zeros(numQuarters, 1);
quarterlyNumTests = zeros(numQuarters, 1);
quarterlyMRBP = zeros(numQuarters, 1);
quarterlyMT28 = zeros(numQuarters, 1);

for q = 1:numQuarters
    startIdx = (q-1)*3 + 1;
    endIdx = min(q*3, numMonths);
    
    % Use middle time point of the quarter
    quarterlyTimePoints(q) = mean(timePoints(startIdx:endIdx));
    
    % Sum tests and mutant counts over the quarter
    quarterlyNumTests(q) = sum(numTests(startIdx:endIdx));
    quarterlyMRBP(q) = sum(allObsMutant(startIdx:endIdx, 1));
    quarterlyMT28(q) = sum(allObsMutant(startIdx:endIdx, 2));
end

% Calculate binomial estimates for quarterly data
[prcDataAvgRhoMRBP_quarterly, prcDataAvgRhoMRBPCI_quarterly] = binofit(quarterlyMRBP, quarterlyNumTests);
[prcDataAvgRhoMT28_quarterly, prcDataAvgRhoMT28CI_quarterly] = binofit(quarterlyMT28, quarterlyNumTests);

% Define cutoff dates
cutoff2020 = days(datetime('2020-04-01','Format','yyyy-MM-dd') - dateZero);  % For MRBP model
cutoff2021 = days(datetime('2021-04-01','Format','yyyy-MM-dd') - dateZero);  % For MT28 model and data

% Find indices for MRBP model (before Jan 2020)
idxBefore2020 = timePoints < cutoff2020;

% Find indices for MT28 model (after April 2021)
idxAfter2021 = timePoints >= cutoff2021;

% Find indices for before and after 2021 (for quarterly data)
idxBefore2021_quarterly = quarterlyTimePoints < cutoff2021;
idxAfter2021_quarterly = quarterlyTimePoints >= cutoff2021;

% Find indices where tests were performed (exclude quarters with no tests)
validDataIdx_quarterly = quarterlyNumTests > 0;
validDataIdxBefore2021_quarterly = validDataIdx_quarterly & idxBefore2021_quarterly;
validDataIdxAfter2021_quarterly = validDataIdx_quarterly & idxAfter2021_quarterly;

% Extract model estimates (monthly)
% Column 2 = MRBP, Column 3 = MRBP-MT28
modelMRBP_median = prcMonthlyAvgRho(:,2,1);
modelMRBP_lower = prcMonthlyAvgRho(:,2,2);
modelMRBP_upper = prcMonthlyAvgRho(:,2,3);

modelMT28_median = prcMonthlyAvgRho(:,3,1);
modelMT28_lower = prcMonthlyAvgRho(:,3,2);
modelMT28_upper = prcMonthlyAvgRho(:,3,3);

% --- Plot MRBP (model before Jan 2020 only) ---
% Get time points before 2020 (monthly for model)
timePointsBefore2020 = timePoints(idxBefore2020);
modelMRBP_median_before = modelMRBP_median(idxBefore2020);
modelMRBP_lower_before = modelMRBP_lower(idxBefore2020);
modelMRBP_upper_before = modelMRBP_upper(idxBefore2020);

% Model estimates with shaded 95% CrI (blue) - monthly
x_coords_MRBP = [timePointsBefore2020; flipud(timePointsBefore2020)];
y_coords_MRBP = [modelMRBP_lower_before; flipud(modelMRBP_upper_before)];
fill(x_coords_MRBP(:)', y_coords_MRBP(:)', modelColorMRBP, 'FaceAlpha', 0.2, 'EdgeColor', 'none');

% Model median line (blue) - monthly
h_model_MRBP = plot(timePointsBefore2020, modelMRBP_median_before, '-', 'Color', modelColorMRBP, 'LineWidth', 1.5);

% Data points with error bars (orange) - quarterly, only for valid data before 2021
validTimePointsBefore2021_quarterly = quarterlyTimePoints(validDataIdxBefore2021_quarterly);
validMRBP_quarterly = prcDataAvgRhoMRBP_quarterly(validDataIdxBefore2021_quarterly);
validMRBP_lowerCI_quarterly = prcDataAvgRhoMRBPCI_quarterly(validDataIdxBefore2021_quarterly, 1);
validMRBP_upperCI_quarterly = prcDataAvgRhoMRBPCI_quarterly(validDataIdxBefore2021_quarterly, 2);

h_data_MRBP = errorbar(validTimePointsBefore2021_quarterly, validMRBP_quarterly, ...
    validMRBP_quarterly - validMRBP_lowerCI_quarterly, ...
    validMRBP_upperCI_quarterly - validMRBP_quarterly, ...
    'o', 'Color', dataColorMRBP, 'LineWidth', 1, 'MarkerSize', 6, ...
    'MarkerFaceColor', dataColorMRBP, 'CapSize', 4);

% --- Plot MRBP-MT28 (after 2021 only) ---
% Get time points after 2021 (monthly for model)
timePointsAfter2021 = timePoints(idxAfter2021);
modelMT28_median_after = modelMT28_median(idxAfter2021);
modelMT28_lower_after = modelMT28_lower(idxAfter2021);
modelMT28_upper_after = modelMT28_upper(idxAfter2021);

% Model estimates with shaded 95% CrI (dark blue) - monthly
x_coords_MT28 = [timePointsAfter2021; flipud(timePointsAfter2021)];
y_coords_MT28 = [modelMT28_lower_after; flipud(modelMT28_upper_after)];
fill(x_coords_MT28(:)', y_coords_MT28(:)', modelColorMT28, 'FaceAlpha', 0.2, 'EdgeColor', 'none');

% Model median line (dark blue) - monthly
h_model_MT28 = plot(timePointsAfter2021, modelMT28_median_after, '-', 'Color', modelColorMT28, 'LineWidth', 1.5);

% Data points with error bars (dark red) - quarterly, only for valid data after 2021
validTimePointsAfter2021_quarterly = quarterlyTimePoints(validDataIdxAfter2021_quarterly);
validMT28_quarterly = prcDataAvgRhoMT28_quarterly(validDataIdxAfter2021_quarterly);
validMT28_lowerCI_quarterly = prcDataAvgRhoMT28CI_quarterly(validDataIdxAfter2021_quarterly, 1);
validMT28_upperCI_quarterly = prcDataAvgRhoMT28CI_quarterly(validDataIdxAfter2021_quarterly, 2);

h_data_MT28 = errorbar(validTimePointsAfter2021_quarterly, validMT28_quarterly, ...
    validMT28_quarterly - validMT28_lowerCI_quarterly, ...
    validMT28_upperCI_quarterly - validMT28_quarterly, ...
    's', 'Color', dataColorMT28, 'LineWidth', 1, 'MarkerSize', 6, ...
    'MarkerFaceColor', dataColorMT28, 'CapSize', 4);

% --- Format axes ---
xlabel('Year', 'FontSize', 12);
ylabel('Proportion', 'FontSize', 12);
title('Proportion of MRBP and MRBP-MT28 strains (quarterly data)', 'FontSize', 14);

% Set y-axis limits
ylim([0, 1]);

% Format x-axis as dates
ax = gca;
set(ax, 'FontSize', 11, 'LineWidth', 1);

% Turn off box and grid
ax.Box = 'off';
grid off;

% Create date-based tick marks for June and December of each year
% Determine the date range from the data
start_date = dateZero + min(timePoints);
end_date = dateZero + max(timePoints);

% Create a vector of all years in the range
start_year = year(start_date);
end_year = year(end_date);
years = start_year:end_year;

% Generate tick positions for June and December of each year
tick_months = [6, 12];  % June and December
month_names = {'Jun', 'Dec'};
num_ticks = length(years) * length(tick_months);
tick_positions = zeros(1, num_ticks);
tick_labels = cell(1, num_ticks);

tick_count = 0;
for ii = 1:length(years)
    for jj = 1:length(tick_months)
        tick_date = datetime(years(ii), tick_months(jj), 1);
        if tick_date >= start_date && tick_date <= end_date
            tick_count = tick_count + 1;
            tick_positions(tick_count) = days(tick_date - dateZero);
            tick_labels{tick_count} = [month_names{jj}, ' ', num2str(years(ii))];
        end
    end
end

% Trim to actual number of ticks
tick_positions = tick_positions(1:tick_count);
tick_labels = tick_labels(1:tick_count);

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
