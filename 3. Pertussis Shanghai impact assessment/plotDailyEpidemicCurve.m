function out = plotDailyEpidemicCurve(dateZero, varargin)
% PLOTDAILYEPIDEMICURVE Plot daily epidemic curves for pertussis intervention scenarios (2015-2035)
%
% This function creates a plot showing the projected daily pertussis 
% incidence for 2015-2035 under four intervention scenarios:
%   1: No intervention (baseline)
%   2: Maternal vaccination only
%   3: Booster vaccination only
%   4: Both maternal and booster vaccination
%
% The function loads data from the saved .mat files automatically.
%
% Inputs:
%   dateZero - Reference date (datetime) for day indexing (e.g., datetime('2000-12-31'))
%
% Optional Name-Value pairs:
%   'Smoothing' - Window size for moving average smoothing (default: 7 days)
%   'PlotType' - 'incidence' (default) or 'incidenceRate' (per 100,000)
%   'TotalPopulation' - Total population for rate calculation (default: 24.87e6)
%   'ShowCI' - true (default) or false to show 95% credible intervals
%   'DataPath' - Path to the .mat files (default: current directory)
%   'StartYear' - Start year for plotting (default: 2015)
%   'EndYear' - End year for plotting (default: 2035)
%
% Output:
%   out - Figure handle
%
% Example:
%   dateZero = datetime('2000-12-31','Format','yyyy-MM-dd');
%   plotDailyEpidemicCurve(dateZero);
%   plotDailyEpidemicCurve(dateZero, 'Smoothing', 14);
%   plotDailyEpidemicCurve(dateZero, 'StartYear', 2020, 'EndYear', 2035);

% Parse optional inputs
p = inputParser;
addParameter(p, 'Smoothing', 7, @isnumeric);
addParameter(p, 'PlotType', 'incidence', @ischar);
addParameter(p, 'TotalPopulation', 24.87e6, @isnumeric);
addParameter(p, 'ShowCI', true, @islogical);
addParameter(p, 'DataPath', '', @ischar);
addParameter(p, 'StartYear', 2015, @isnumeric);
addParameter(p, 'EndYear', 2035, @isnumeric);
parse(p, varargin{:});
smoothingWindow = p.Results.Smoothing;
plotType = p.Results.PlotType;
totalPop = p.Results.TotalPopulation;
showCI = p.Results.ShowCI;
dataPath = p.Results.DataPath;
startYear = p.Results.StartYear;
endYear = p.Results.EndYear;

% Number of scenarios
numScenarios = 4;

% Scenario labels
scenarioLabels = {'No intervention', 'Maternal vaccination only', ...
                  'Booster vaccination only', 'Both maternal & booster'};

% Define colors for each scenario
colors = [
    0.5020    0.5020    0.5020;   % Gray - No intervention (baseline)
    0.2039    0.5412    0.7412;   % Blue - Maternal vax only
    0.8392    0.3725    0.3020;   % Red - Booster only
    0.4588    0.6824    0.4392;   % Green - Both
];

% Calculate day indices for the plotting period
dateStart = days(datetime(startYear, 1, 1, 'Format', 'yyyy-MM-dd') - dateZero);
dateEnd = days(datetime(endYear, 12, 31, 'Format', 'yyyy-MM-dd') - dateZero);
dayIndices = dateStart:dateEnd;
numDays = length(dayIndices);

% Create date vector for x-axis
dates = dateZero + days(dayIndices);

% Load data from all 4 scenarios
dailyIncidenceAll = cell(1, numScenarios);
for iiScn = 1:numScenarios
    if isempty(dataPath)
        filename = strcat('pertussis_simulation_raw_results_', num2str(iiScn), '.mat');
    else
        filename = fullfile(dataPath, strcat('pertussis_simulation_raw_results_', num2str(iiScn), '.mat'));
    end
    
    if ~exist(filename, 'file')
        error('Data file not found: %s\nPlease run the simulation first or specify the correct DataPath.', filename);
    end
    
    data = load(filename, 'dailyIncIntervention');
    
    if ~isfield(data, 'dailyIncIntervention')
        error('Daily incidence data not found in %s.\nPlease re-run the simulation.', filename);
    end
    
    % Extract the relevant time period
    dailyIncidenceAll{iiScn} = data.dailyIncIntervention(dayIndices, :);
end

% Calculate percentiles for each scenario
medianIncidence = zeros(numDays, numScenarios);
lowerIncidence = zeros(numDays, numScenarios);
upperIncidence = zeros(numDays, numScenarios);

for iiScn = 1:numScenarios
    dailyData = dailyIncidenceAll{iiScn};
    
    % Apply smoothing if requested
    if smoothingWindow > 1
        smoothedData = movmean(dailyData, smoothingWindow, 1);
    else
        smoothedData = dailyData;
    end
    
    medianIncidence(:, iiScn) = prctile(smoothedData, 50, 2);
    lowerIncidence(:, iiScn) = prctile(smoothedData, 2.5, 2);
    upperIncidence(:, iiScn) = prctile(smoothedData, 97.5, 2);
end

% Convert to incidence rate per 100,000 if requested
if strcmp(plotType, 'incidenceRate')
    medianIncidence = medianIncidence / totalPop * 100000;
    lowerIncidence = lowerIncidence / totalPop * 100000;
    upperIncidence = upperIncidence / totalPop * 100000;
    yLabelText = 'Daily incidence rate (per 100,000)';
else
    yLabelText = 'Daily number of infections';
end

% Create figure with 4 subplots (2x2)
fig = figure('Position', [100, 100, 1000, 600]);

% Convert dates to datenum for consistent plotting
datesNum = datenum(dates);
% Ensure datesNum is a column vector for consistency
datesNum = datesNum(:);

% Common y-axis limit for all subplots
yMax = max(upperIncidence(:)) * 1.1;

% Plot each scenario in a separate subplot
for iiScn = 1:numScenarios
    subplot(2, 2, iiScn);
    hold on;
    
    if showCI
        % Create shaded area for 95% CrI
        % Use column vectors for fill (not row vectors)
        yLower = lowerIncidence(:, iiScn);
        yUpper = upperIncidence(:, iiScn);
        
        % Create polygon coordinates (column vectors)
        xPoly = [datesNum; flipud(datesNum)];
        yPoly = [yLower; flipud(yUpper)];
        
        % Handle any NaN values that would break the polygon
        validIdx = ~isnan(yPoly);
        if all(validIdx)
            fill(xPoly, yPoly, colors(iiScn, :), 'FaceAlpha', 0.25, ...
                 'EdgeColor', 'none', 'HandleVisibility', 'off');
        else
            % Plot only valid segments
            patch(xPoly(validIdx), yPoly(validIdx), colors(iiScn, :), ...
                  'FaceAlpha', 0.25, 'EdgeColor', 'none', 'HandleVisibility', 'off');
        end
    end
    
    % Plot median line
    plot(datesNum, medianIncidence(:, iiScn), '-', ...
        'Color', colors(iiScn, :), 'LineWidth', 1.5);
    
    % Add vertical lines for each year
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
    
    % Customize appearance
    ax = gca;
    ax.FontSize = 10;
    ax.FontName = 'Arial';
    ax.Box = 'off';
    ax.TickDir = 'out';
    ax.XGrid = 'off';
    ax.YGrid = 'on';
    ax.GridAlpha = 0.15;
    
    % Set x-axis limits and format
    xlim([datesNum(1), datesNum(end)]);
    datetick('x', 'yyyy', 'keeplimits');
    
    % Set y-axis to common limit
    ylim([0, yMax]);
    
    % Set labels and title
    if iiScn >= 3
        xlabel('Date', 'FontSize', 11, 'FontWeight', 'bold');
    end
    if mod(iiScn, 2) == 1
        ylabel(yLabelText, 'FontSize', 11, 'FontWeight', 'bold');
    end
    
    % Add scenario title
    title(scenarioLabels{iiScn}, 'FontSize', 12, 'FontWeight', 'bold', 'Color', colors(iiScn, :));
end

% Add overall title
if smoothingWindow > 1
    titleText = sprintf('Projected daily pertussis incidence (%d-day moving average)', smoothingWindow);
else
    titleText = 'Projected daily pertussis incidence';
end
sgtitle(titleText, 'FontSize', 14, 'FontWeight', 'bold');

% Print summary statistics to command window
fprintf('\n=== Summary Statistics for Daily Incidence (%d-%d) ===\n\n', startYear, endYear);

for iiScn = 1:numScenarios
    fprintf('Scenario: %s\n', scenarioLabels{iiScn});
    fprintf('%s\n', repmat('-', 1, 50));
    
    dailyData = dailyIncidenceAll{iiScn};
    
    fprintf('Overall median daily incidence: %.1f\n', median(medianIncidence(:, iiScn)));
    fprintf('Peak median daily incidence: %.1f\n', max(medianIncidence(:, iiScn)));
    fprintf('Total median infections (%d-%d): %.0f\n', startYear, endYear, sum(prctile(dailyData, 50, 2)));
    fprintf('\n');
end

% Calculate cumulative reduction for post-intervention period (2026-2035)
if endYear >= 2026
    fprintf('=== Cumulative Infection Reduction vs No Intervention (2026-%d) ===\n\n', endYear);
    
    % Get indices for 2026 onwards
    date2026Start = days(datetime(2026, 1, 1, 'Format', 'yyyy-MM-dd') - dateZero);
    idx2026 = find(dayIndices >= date2026Start);
    
    if ~isempty(idx2026)
        baselineTotal = sum(prctile(dailyIncidenceAll{1}(idx2026,:), 50, 2));
        for iiScn = 2:numScenarios
            scnTotal = sum(prctile(dailyIncidenceAll{iiScn}(idx2026,:), 50, 2));
            reduction = (baselineTotal - scnTotal) / baselineTotal * 100;
            fprintf('%s: %.1f%% reduction (%.0f fewer infections)\n', ...
                scenarioLabels{iiScn}, reduction, baselineTotal - scnTotal);
        end
    end
end

out = fig;

end
