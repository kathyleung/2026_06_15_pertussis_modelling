function out = fig_period_rsv_by_age_groups(periodCasePertussisUse)

index = [
    1,   7;
    8,  15;
    16, 36];

studyYear = [2017,2019,2024];

ageLabels{1} = {'0-3 mths', '4 mths','5 mths', '6-17 mths','1.5-14 yrs','15-19 yrs','\geq 20 yrs'};
ageLabels{2} = {'0-3 mths', '4 mths','5 mths', '6-17 mths','1.5-14 yrs','15-19 yrs','20-59 yrs','\geq 60 yrs'};
ageLabels{3} = {...
    '<1 mths', '1-3 mths','4-5 mths', '6-12 mths',...
    '2 yrs','3 yrs','4 yrs','5 yrs','6 yrs',...
    '7 yrs','8 yrs','9 yrs','10 yrs','11 yrs',...
    '12 yrs','13 yrs','14 yrs','15 yrs','16 yrs',...
    '17 yrs','18 yrs'};

% Define colors
modelColor = [0, 0.4470, 0.7410]; % Blue
observedColor = [0.8500, 0.3250, 0.0980]; % Red

% Create a large figure
fig_handle = figure(6);
clf; % Clear figure before plotting

for ii = 1:length(index(:,1))
    ax = subplot(3,1,ii);
    box(ax, 'off');
    grid(ax, 'off');
    hold(ax, 'on');

    yearly_mean_observed = periodCasePertussisUse.shanghai_perc(index(ii,1):index(ii,2));
    yearly_mean_model_median = periodCasePertussisUse.shanghai_perc_model_mid(index(ii,1):index(ii,2));
    yearly_mean_model_lowerCI = periodCasePertussisUse.shanghai_perc_model_lb(index(ii,1):index(ii,2));
    yearly_mean_model_upperCI = periodCasePertussisUse.shanghai_perc_model_ub(index(ii,1):index(ii,2));

    % Combine data for grouped bar chart (Observed first, then Model)
    groupedBarData = [yearly_mean_observed, yearly_mean_model_median];

    % Plot grouped bars
    b = bar(ax, 1:length(index(ii,1):index(ii,2)), groupedBarData, 'grouped');
    % Style Observed Data bars (first series)
    b(1).FaceColor = observedColor;
    b(1).EdgeColor = 'none';
    b(1).FaceAlpha = 0.7;
    % Style Model Estimate bars (second series)
    b(2).FaceColor = modelColor;
    b(2).EdgeColor = 'none';
    b(2).FaceAlpha = 0.7;

    set(ax, 'XTick', 1:length(index(ii,1):index(ii,2)));
    xticklabels(ax,ageLabels{ii});

    % Calculate error bar lengths for the model estimate bars (now the second group)
    err_lower = yearly_mean_model_median - yearly_mean_model_lowerCI;
    err_upper = yearly_mean_model_upperCI - yearly_mean_model_median;

    % --- Corrected Error Bar Positioning ---
    % Get the exact x-coordinates of the centers of the second bar series (blue bars - model)
    % This is the key fix - we need to use the XEndPoints property which gives the exact center of each bar
    xCenters = b(2).XEndPoints;
    
    % Filter out NaN values for error bars
    valid_err_idx = ~isnan(yearly_mean_model_median) & ~isnan(err_lower) & ~isnan(err_upper);

    % Add error bars centered on the blue bars (model estimates) using the calculated xCenters
    errorbar(ax, xCenters(valid_err_idx), yearly_mean_model_median(valid_err_idx), ...
             err_lower(valid_err_idx), err_upper(valid_err_idx), ...
             'k', 'linestyle', 'none', 'LineWidth', 0.5, 'CapSize', 3);

    % Add legend to the first subplot instead of at the bottom
    if ii == 1 
        lgd = legend([b(1),b(2)],{'Observed Data', 'Model Estimate'}, 'FontSize', 8);
        lgd.Box = 'off';
        % Position the legend in the top-right corner of the subplot
        lgd.Location = 'northwest';
    end


    title(studyYear(ii))

    hold(ax, 'off');
end

out = fig_handle;

end