function out = plotFigure1Combined(dateZero, relIARPrctile1, relIARPrctile2, varargin)
% PLOTFIGURE1COMBINED Create combined figure with epidemic curves and relative IAR change
%
% This function creates a combined figure with three panels:
%   Panel A: Daily epidemic curves for No intervention vs Booster vaccination only
%   Panel B: Relative IAR change by age group for 2026-2030
%   Panel C: Relative IAR change by age group for 2031-2035
%
% Inputs:
%   dateZero - Reference date (datetime) for day indexing
%   relIARPrctile1 - Relative IAR percentiles for period 1 (2026-2030)
%   relIARPrctile2 - Relative IAR percentiles for period 2 (2031-2035)
%
% Optional Name-Value pairs:
%   'Smoothing' - Window size for moving average smoothing (default: 7 days)
%   'StartYear' - Start year for epidemic curve (default: 2015)
%   'EndYear' - End year for epidemic curve (default: 2035)
%   'DataPath' - Path to the .mat files (default: current directory)
%
% Output:
%   out - Figure handle

% Parse optional inputs
p = inputParser;
addParameter(p, 'Smoothing', 7, @isnumeric);
addParameter(p, 'StartYear', 2015, @isnumeric);
addParameter(p, 'EndYear', 2035, @isnumeric);
addParameter(p, 'DataPath', '', @ischar);
parse(p, varargin{:});
smoothingWindow = p.Results.Smoothing;
startYear = p.Results.StartYear;
endYear = p.Results.EndYear;
dataPath = p.Results.DataPath;

% =====================================================
% PANEL A: EPIDEMIC CURVES (No intervention vs Booster)
% =====================================================

% Scenarios to plot: 1 = No intervention, 3 = Booster only
scenariosToPlot = [1, 3];
scenarioLabelsEpi = {'No intervention', 'Booster vaccination only'};

% Colors for epidemic curves
colorsEpi = [
    0.5020    0.5020    0.5020;   % Gray - No intervention
    0.8392    0.3725    0.3020;   % Red - Booster only
];

% Calculate day indices for the plotting period
dateStart = days(datetime(startYear, 1, 1, 'Format', 'yyyy-MM-dd') - dateZero);
dateEnd = days(datetime(endYear, 12, 31, 'Format', 'yyyy-MM-dd') - dateZero);
dayIndices = dateStart:dateEnd;
numDays = length(dayIndices);

% Create date vector for x-axis
dates = dateZero + days(dayIndices);
datesNum = datenum(dates);
datesNum = datesNum(:);

% Load data for scenarios 1 and 3
dailyIncidenceEpi = cell(1, 2);
for ii = 1:length(scenariosToPlot)
    iiScn = scenariosToPlot(ii);
    if isempty(dataPath)
        filename = strcat('pertussis_simulation_raw_results_', num2str(iiScn), '.mat');
    else
        filename = fullfile(dataPath, strcat('pertussis_simulation_raw_results_', num2str(iiScn), '.mat'));
    end
    
    data = load(filename, 'dailyIncIntervention');
    dailyIncidenceEpi{ii} = data.dailyIncIntervention(dayIndices, :);
end

% Calculate percentiles for epidemic curves
medianEpi = zeros(numDays, 2);
lowerEpi = zeros(numDays, 2);
upperEpi = zeros(numDays, 2);

for ii = 1:2
    dailyData = dailyIncidenceEpi{ii};
    if smoothingWindow > 1
        smoothedData = movmean(dailyData, smoothingWindow, 1);
    else
        smoothedData = dailyData;
    end
    medianEpi(:, ii) = prctile(smoothedData, 50, 2);
    lowerEpi(:, ii) = prctile(smoothedData, 2.5, 2);
    upperEpi(:, ii) = prctile(smoothedData, 97.5, 2);
end

% =====================================================
% PANELS B & C: RELATIVE IAR CHANGE
% =====================================================

% Age group labels
ageLabels = {'0-11 mths', '12-23 mths', '2-4 yrs', '5-11 yrs', ...
             '12-18 yrs', '19-39 yrs', '40-59 yrs', '≥60 yrs'};

% Scenario labels for IAR panels
scenarioLabelsIAR = {'Booster vaccination only', 'Maternal vaccination only', 'Both maternal & booster'};
scenarioOrder = [3, 2, 4];

% Colors for IAR panels
colorsIAR = [
    0.8392    0.3725    0.3020;   % Red - Booster only
    0.2039    0.5412    0.7412;   % Blue - Maternal vax only
    0.4588    0.6824    0.4392;   % Green - Both
];

% Process IAR data
relIARPrctile1 = squeeze(relIARPrctile1);
relIARPrctile2 = squeeze(relIARPrctile2);
numAgeGroups = size(relIARPrctile1, 2);

% Convert to percent change
medianChange1 = squeeze((relIARPrctile1(1, :, :) - 1) * 100);
lowerChange1 = squeeze((relIARPrctile1(2, :, :) - 1) * 100);
upperChange1 = squeeze((relIARPrctile1(3, :, :) - 1) * 100);

medianChange2 = squeeze((relIARPrctile2(1, :, :) - 1) * 100);
lowerChange2 = squeeze((relIARPrctile2(2, :, :) - 1) * 100);
upperChange2 = squeeze((relIARPrctile2(3, :, :) - 1) * 100);

% =====================================================
% CREATE FIGURE
% =====================================================

fig = figure('Position', [50, 50, 800, 550]);
fig.Units = 'centimeters';
fig.PaperUnits = 'centimeters';
fig.PaperSize = [fig.Position(3), fig.Position(4)];
fig.PaperPosition = [0, 0, fig.Position(3), fig.Position(4)];

% ============ Panel A: Epidemic Curves ============
subplot(2, 2, [1 2]);
hold on;

yMaxEpi = max(upperEpi(:)) * 1.1;

% Plot each scenario
hEpi = gobjects(1, 2);
for ii = 1:2
    % Shaded CI
    yLower = lowerEpi(:, ii);
    yUpper = upperEpi(:, ii);
    xPoly = [datesNum; flipud(datesNum)];
    yPoly = [yLower; flipud(yUpper)];
    fill(xPoly, yPoly, colorsEpi(ii, :), 'FaceAlpha', 0.2, ...
         'EdgeColor', 'none', 'HandleVisibility', 'off');
    
    % Median line
    hEpi(ii) = plot(datesNum, medianEpi(:, ii), '-', ...
        'Color', colorsEpi(ii, :), 'LineWidth', 1.5);
end

% Add vertical lines for years
for yr = (startYear+1):endYear
    xline(datenum(datetime(yr, 1, 1)), '--', 'Color', [0.85 0.85 0.85], ...
          'LineWidth', 0.5, 'HandleVisibility', 'off');
end

% Add vertical line for intervention start (2026)
if startYear < 2026 && endYear >= 2026
    xline(datenum(datetime(2026, 1, 1)), '-', 'Color', [0.3 0.3 0.3], ...
          'LineWidth', 1.5, 'HandleVisibility', 'off');
end

hold off;

% Customize Panel A
ax = gca;
ax.FontSize = 8;
ax.FontName = 'Arial';
ax.Box = 'off';
ax.TickDir = 'out';
ax.YGrid = 'on';
ax.GridAlpha = 0.15;

xlim([datesNum(1), datesNum(end)]);
datetick('x', 'yyyy', 'keeplimits');
ylim([0, yMaxEpi]);

xlabel('Date', 'FontSize', 9, 'FontWeight', 'bold');
ylabel('Daily number of infections', 'FontSize', 9, 'FontWeight', 'bold');

if smoothingWindow > 1
    titleA = sprintf('A. Daily pertussis incidence (%d-day moving average)', smoothingWindow);
else
    titleA = 'A. Daily pertussis incidence';
end
title(titleA, 'FontSize', 10, 'FontWeight', 'bold', 'HorizontalAlignment', 'left');

legend(hEpi, scenarioLabelsEpi, 'Location', 'northwest', 'FontSize', 8, 'Box', 'off');

% ============ Panel B: IAR Change 2026-2030 ============
subplot(2, 2, 3);

plotData1 = medianChange1(:, scenarioOrder);
errorLower1 = plotData1 - lowerChange1(:, scenarioOrder);
errorUpper1 = upperChange1(:, scenarioOrder) - plotData1;

hold on;
ngroups = numAgeGroups;
nbars = length(scenarioOrder);
groupwidth = min(0.8, nbars/(nbars + 1.5));

for i = 1:nbars
    x = (1:ngroups) - groupwidth/2 + (2*i-1) * groupwidth / (2*nbars);
    errorbar(x, plotData1(:, i), errorLower1(:, i), errorUpper1(:, i), ...
        'Color', colorsIAR(i, :), 'linestyle', 'none', 'LineWidth', 1.5, 'CapSize', 4, 'HandleVisibility', 'off');
    plot(x, plotData1(:, i), 'o', 'MarkerSize', 5, 'MarkerFaceColor', colorsIAR(i, :), ...
        'MarkerEdgeColor', colorsIAR(i, :), 'LineWidth', 0.5, 'HandleVisibility', 'off');
end

yline(0, 'k-', 'LineWidth', 1, 'HandleVisibility', 'off');
hold off;

ax1 = gca;
ax1.FontSize = 8;
ax1.FontName = 'Arial';
ax1.Box = 'off';
ax1.TickDir = 'out';

ylabel('Average change in IAR (%)', 'FontSize', 9, 'FontWeight', 'bold');
title('B. Relative IAR change (2026-2030)', 'FontSize', 10, 'FontWeight', 'bold', 'HorizontalAlignment', 'left');

xticks(1:numAgeGroups);
xticklabels(ageLabels);
xtickangle(30);
ylim([-100, 40]);
xlim([0, 9]);

% ============ Panel C: IAR Change 2031-2035 ============
subplot(2, 2, 4);

plotData2 = medianChange2(:, scenarioOrder);
errorLower2 = plotData2 - lowerChange2(:, scenarioOrder);
errorUpper2 = upperChange2(:, scenarioOrder) - plotData2;

hold on;

hIAR = gobjects(1, nbars);
for i = 1:nbars
    x = (1:ngroups) - groupwidth/2 + (2*i-1) * groupwidth / (2*nbars);
    errorbar(x, plotData2(:, i), errorLower2(:, i), errorUpper2(:, i), ...
        'Color', colorsIAR(i, :), 'linestyle', 'none', 'LineWidth', 1.5, 'CapSize', 4, 'HandleVisibility', 'off');
    hIAR(i) = plot(x, plotData2(:, i), 'o', 'MarkerSize', 5, 'MarkerFaceColor', colorsIAR(i, :), ...
        'MarkerEdgeColor', colorsIAR(i, :), 'LineWidth', 0.5);
end

yline(0, 'k-', 'LineWidth', 1, 'HandleVisibility', 'off');
hold off;

ax2 = gca;
ax2.FontSize = 8;
ax2.FontName = 'Arial';
ax2.Box = 'off';
ax2.TickDir = 'out';

ylabel('Average change in IAR (%)', 'FontSize', 9, 'FontWeight', 'bold');
title('C. Relative IAR change (2031-2035)', 'FontSize', 10, 'FontWeight', 'bold', 'HorizontalAlignment', 'left');

xticks(1:numAgeGroups);
xticklabels(ageLabels);
xtickangle(30);
ylim([-100, 40]);
xlim([0, 9]);

legend(hIAR, scenarioLabelsIAR, 'Location', 'southeast', 'FontSize', 7, 'Box', 'off');

out = fig;

end
