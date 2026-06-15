function out = plotRelativeIARChange(relIARPrctile1, relIARPrctile2)
% PLOTRELATIVEIARCHANGE Plot average relative IAR change (increase or reduction) by scenario and age group
%
% This function creates a plot showing the average percent change in 
% infection attack rates (IAR) after introducing maternal and/or booster 
% vaccination, compared to the baseline scenario.
% Positive values indicate increase, negative values indicate reduction.
% Results are shown for two time periods: 2026-2030 and 2031-2035.
%
% Inputs:
%   relIARPrctile1 - 3x8x4 matrix of relative IAR percentiles for period 1 (2026-2030)
%       Dimension 1: 3 percentiles (50th, 2.5th, 97.5th)
%       Dimension 2: 8 age groups
%       Dimension 3: 4 scenarios
%           1: No booster, no maternal vaccination (reference)
%           2: Maternal vaccination only
%           3: Booster vaccination only
%           4: Both maternal and booster vaccination
%   relIARPrctile2 - 3x8x4 matrix of relative IAR percentiles for period 2 (2031-2035)
%       Same structure as relIARPrctile1
%
% Output:
%   Figure showing the average relative IAR change across scenarios and age groups
%   for two periods: 2026-2030 and 2031-2035

% Define age group labels (as specified)
ageLabels = {'0-11 mths', '12-23 mths', '2-4 yrs', '5-11 yrs', ...
             '12-18 yrs', '19-39 yrs', '40-59 yrs', '≥60 yrs'};

% Scenario labels in desired order: Booster, Maternal, Both
% Original scenario indices: 2=Maternal, 3=Booster, 4=Both
% New display order: Booster (3), Maternal (2), Both (4)
scenarioLabels = {'Booster vaccination only', 'Maternal vaccination only', 'Both maternal & booster'};
scenarioOrder = [3, 2, 4];  % Map to original scenario indices

% Define colors for each scenario in new order
colors = [
    0.8392    0.3725    0.3020;   % Red - Booster only
    0.2039    0.5412    0.7412;   % Blue - Maternal vax only
    0.4588    0.6824    0.4392;   % Green - Both
];

% Squeeze input data to remove singleton dimensions
% Input may be 1x3x8x4 from prctile, squeeze to 3x8x4
relIARPrctile1 = squeeze(relIARPrctile1);
relIARPrctile2 = squeeze(relIARPrctile2);

% Get number of age groups after squeeze (dimension 2 of 3x8x4)
numAgeGroups = size(relIARPrctile1, 2);

% Convert to percent change: (relative IAR - 1) * 100
% Positive = increase, Negative = reduction
% Period 1 (2026-2030)
medianChange1 = squeeze((relIARPrctile1(1, :, :) - 1) * 100); % 8 x 4
lowerChange1 = squeeze((relIARPrctile1(2, :, :) - 1) * 100);  % 8 x 4 (2.5th percentile -> lower bound)
upperChange1 = squeeze((relIARPrctile1(3, :, :) - 1) * 100);  % 8 x 4 (97.5th percentile -> upper bound)

% Period 2 (2031-2035)
medianChange2 = squeeze((relIARPrctile2(1, :, :) - 1) * 100); % 8 x 4
lowerChange2 = squeeze((relIARPrctile2(2, :, :) - 1) * 100);  % 8 x 4
upperChange2 = squeeze((relIARPrctile2(3, :, :) - 1) * 100);  % 8 x 4

% Create figure with two subplots
fig = figure;

% ============ Subplot 1: Period 2026-2030 ============
subplot(2, 1, 1);

% Reorder scenarios: Booster (3), Maternal (2), Both (4)
plotData1 = medianChange1(:, scenarioOrder); % 8 x 3 in new order
errorLower1 = plotData1 - lowerChange1(:, scenarioOrder);
errorUpper1 = upperChange1(:, scenarioOrder) - plotData1;

hold on;
ngroups = numAgeGroups;
nbars = length(scenarioOrder);
groupwidth = min(0.8, nbars/(nbars + 1.5));

% Plot colored error bars with markers for posterior mean
for i = 1:nbars
    x = (1:ngroups) - groupwidth/2 + (2*i-1) * groupwidth / (2*nbars);
    % Error bars (hidden from legend)
    errorbar(x, plotData1(:, i), errorLower1(:, i), errorUpper1(:, i), ...
        'Color', colors(i, :), 'linestyle', 'none', 'LineWidth', 2, 'CapSize', 5, 'HandleVisibility', 'off');
    % Markers for posterior mean (hidden from legend for subplot 1)
    plot(x, plotData1(:, i), 'o', 'MarkerSize', 7, 'MarkerFaceColor', colors(i, :), ...
        'MarkerEdgeColor', colors(i, :), 'LineWidth', 0.5, 'HandleVisibility', 'off');
end

% Customize appearance
ax1 = gca;
ax1.FontSize = 10;
ax1.FontName = 'Arial';
ax1.Box = 'off';
ax1.TickDir = 'out';
ax1.XGrid = 'off';
ax1.YGrid = 'off';
ax1.GridAlpha = 0.15;

% xlabel('Age group', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('Average change in IAR (%)', 'FontSize', 11, 'FontWeight', 'bold');
% title('2026-2030', 'FontSize', 13, 'FontWeight', 'bold');

xticks(1:numAgeGroups);
xticklabels(ageLabels);
xtickangle(30);

% Set y-axis limits based on both periods (symmetric around zero if needed)
allData = [medianChange1(:, scenarioOrder); medianChange2(:, scenarioOrder); ...
           upperChange1(:, scenarioOrder); upperChange2(:, scenarioOrder); ...
           lowerChange1(:, scenarioOrder); lowerChange2(:, scenarioOrder)];

maxY = max(allData(:)) * 1.15;
minY = min(allData(:)) * 1.15;

% Ensure y-axis includes zero
if minY > 0
    minY = 0;
end
if maxY < 0
    maxY = 0;
end

ylim([-100,20]);
xlim([0,9]);

% Add reference line at y=0
yline(0, 'k-', 'LineWidth', 1, 'HandleVisibility', 'off');
hold off;

% ============ Subplot 2: Period 2031-2035 ============
subplot(2, 1, 2);

% Reorder scenarios: Booster (3), Maternal (2), Both (4)
plotData2 = medianChange2(:, scenarioOrder); % 8 x 3 in new order
errorLower2 = plotData2 - lowerChange2(:, scenarioOrder);
errorUpper2 = upperChange2(:, scenarioOrder) - plotData2;

hold on;

% Plot colored error bars with markers for posterior mean
h2 = gobjects(1, nbars);
for i = 1:nbars
    x = (1:ngroups) - groupwidth/2 + (2*i-1) * groupwidth / (2*nbars);
    % Error bars (hidden from legend)
    errorbar(x, plotData2(:, i), errorLower2(:, i), errorUpper2(:, i), ...
        'Color', colors(i, :), 'linestyle', 'none', 'LineWidth', 2, 'CapSize', 5, 'HandleVisibility', 'off');
    % Markers for posterior mean (these will be used for legend)
    h2(i) = plot(x, plotData2(:, i), 'o', 'MarkerSize', 7, 'MarkerFaceColor', colors(i, :), ...
        'MarkerEdgeColor', colors(i, :), 'LineWidth', 0.5);
end

% Add legend (now using dot markers)
legend(h2, scenarioLabels, 'Location', 'southeast', 'FontSize', 9, 'Box', 'off');

% Customize appearance
ax2 = gca;
ax2.FontSize = 10;
ax2.FontName = 'Arial';
ax2.Box = 'off';
ax2.TickDir = 'out';
ax2.XGrid = 'off';
ax2.YGrid = 'off';
ax2.GridAlpha = 0.15;

% xlabel('Age group', 'FontSize', 11, 'FontWeight', 'bold');
ylabel('Average change in IAR (%)', 'FontSize', 11, 'FontWeight', 'bold');
% title('2031-2035', 'FontSize', 13, 'FontWeight', 'bold');

xticks(1:numAgeGroups);
xticklabels(ageLabels);
xtickangle(30);

ylim([-100,20]);
xlim([0,9]);

% Add reference line at y=0
yline(0, 'k-', 'LineWidth', 1, 'HandleVisibility', 'off');
hold off;

% Print summary statistics to command window
fprintf('\n--- Period: 2026-2030 ---\n');
fprintf('%-15s', 'Age Group');
for s = 1:length(scenarioLabels)
    fprintf('%-35s', scenarioLabels{s});
end
fprintf('\n');
fprintf('%s\n', repmat('-', 1, 15 + 35 * length(scenarioLabels)));

for a = 1:numAgeGroups
    fprintf('%-15s', ageLabels{a});
    for s = 1:length(scenarioOrder)
        scnIdx = scenarioOrder(s);
        fprintf('%+.1f%% (%+.1f%%, %+.1f%%)        ', ...
            medianChange1(a, scnIdx), lowerChange1(a, scnIdx), upperChange1(a, scnIdx));
    end
    fprintf('\n');
end

fprintf('\n--- Period: 2031-2035 ---\n');
fprintf('%-15s', 'Age Group');
for s = 1:length(scenarioLabels)
    fprintf('%-35s', scenarioLabels{s});
end
fprintf('\n');
fprintf('%s\n', repmat('-', 1, 15 + 35 * length(scenarioLabels)));

for a = 1:numAgeGroups
    fprintf('%-15s', ageLabels{a});
    for s = 1:length(scenarioOrder)
        scnIdx = scenarioOrder(s);
        fprintf('%+.1f%% (%+.1f%%, %+.1f%%)        ', ...
            medianChange2(a, scnIdx), lowerChange2(a, scnIdx), upperChange2(a, scnIdx));
    end
    fprintf('\n');
end

fprintf('\n');

out = fig;

end
