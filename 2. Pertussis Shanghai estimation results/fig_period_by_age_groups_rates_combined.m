function [out,rec] = fig_period_by_age_groups_rates_combined(...
    mcRecMonthlyByAgePrctile, monthlyPertussisCasesAll, ageDistrPertussis,populationAgeGroup, cutoffCOVID)
    % Create a single figure with 6 subplots, one for each age group
    % Each subplot shows grouped bars for yearly average model estimates (with error bars) 
    % and observed data (simple bars) for the years present in the data (assumed 2015-2019).

    % Cut off data at COVID (if cutoffCOVID is within the 2015-2019 range)
    ageDistrPertussis = ageDistrPertussis(ageDistrPertussis.year_end_rev < cutoffCOVID,:);
    monthlyPertussisCases = monthlyPertussisCasesAll(monthlyPertussisCasesAll.month_start<cutoffCOVID,:);

    % Define age group labels and number of age groups for each year
    age_labels{1} = {'0-3 months', '4 months', '5-18 months', '1.5-14 years', '15-19 years','\geq 20 years'};
    age_labels{2} = {'0-3 months', '4 months', '5-18 months', '1.5-14 years', '15-19 years','20-59 years' , '\geq 60 years'};
    n_age_groups = [6, 7]; % 2017: 6, 2019: 7

    % Define colors
    modelColor = [0, 0.4470, 0.7410]; % Blue
    observedColor = [0.8500, 0.3250, 0.0980]; % Red

    % Find indices for 2017 and 2019
    years_to_plot = [2017, 2019];
    out = cell(1,2); rec = cell(1,2);

    % Create a single figure with two subplots (one for each year)
    fig_handle = figure(7); 
    clf;

    for iYear = 1:2
        year_val = years_to_plot(iYear);
        age_label = age_labels{iYear};
        nGroups = n_age_groups(iYear);

        % Filter data for this year
        ageDistrPertussisYear = ageDistrPertussis(ageDistrPertussis.year_start == year_val, :);
        if isempty(ageDistrPertussisYear)
            warning(['No data for year ', num2str(year_val)]);
            continue;
        end
        targetYears = unique(ageDistrPertussisYear.year_start);
        populationAgeGroupMean = mean(populationAgeGroup,1);

        % Create subplot for this year
        ax = subplot(2, 1, iYear); 
        hold(ax, 'on');
        
        % Initialize arrays to store data for all age groups
        observed_all_ages = zeros(1,length(age_label));
        model_median_all_ages = zeros(1,length(age_label));
        model_lowerCI_all_ages = zeros(1,length(age_label));
        model_upperCI_all_ages = zeros(1,length(age_label));
        rec{iYear} = nan(1,3,nGroups);

        for ageGroup = 1:nGroups
            currentMonthIdx = find(monthlyPertussisCases.year == targetYears);
            if isempty(currentMonthIdx)
                observed_all_ages(ageGroup) = 0;
                model_median_all_ages(ageGroup) = 0;
                model_lowerCI_all_ages(ageGroup) = 0;
                model_upperCI_all_ages(ageGroup) = 0;
                continue;
            end

            model_median_ageGroup = mcRecMonthlyByAgePrctile(currentMonthIdx, ageGroup, 1);
            model_lowerCI_ageGroup = mcRecMonthlyByAgePrctile(currentMonthIdx, ageGroup, 2);
            model_upperCI_ageGroup = mcRecMonthlyByAgePrctile(currentMonthIdx, ageGroup, 3);
            observed_data_ageGroup = ageDistrPertussisYear.shanghai(ageGroup);

            yearly_mean_model_median = sum(model_median_ageGroup);
            yearly_mean_model_lowerCI = sum(model_lowerCI_ageGroup);
            yearly_mean_model_upperCI = sum(model_upperCI_ageGroup);
            yearly_mean_observed = sum(observed_data_ageGroup);

            % Convert to rates per 100,000
            observed_all_ages(ageGroup) = yearly_mean_observed/populationAgeGroupMean(ageGroup)*100000;
            model_median_all_ages(ageGroup) = yearly_mean_model_median/populationAgeGroupMean(ageGroup)*100000;
            model_lowerCI_all_ages(ageGroup) = yearly_mean_model_lowerCI/populationAgeGroupMean(ageGroup)*100000;
            model_upperCI_all_ages(ageGroup) = yearly_mean_model_upperCI/populationAgeGroupMean(ageGroup)*100000;
            
            rec{iYear}(1,:,ageGroup) = [model_median_all_ages(ageGroup), model_lowerCI_all_ages(ageGroup), model_upperCI_all_ages(ageGroup)];
        end

        % Create grouped bar chart for all age groups
        x_positions = 1:nGroups;
        groupedBarData = [observed_all_ages', model_median_all_ages'];
        
        b = bar(ax, x_positions, groupedBarData, 'grouped');
        b(1).FaceColor = observedColor; b(1).EdgeColor = 'none'; b(1).FaceAlpha = 0.7;
        b(2).FaceColor = modelColor; b(2).EdgeColor = 'none'; b(2).FaceAlpha = 0.7;

        % Add error bars for model estimates
        err_lower = model_median_all_ages - model_lowerCI_all_ages;
        err_upper = model_upperCI_all_ages - model_median_all_ages;
        xCenters = b(2).XEndPoints;
        valid_err_idx = ~isnan(model_median_all_ages) & ~isnan(err_lower) & ~isnan(err_upper);
        errorbar(ax, xCenters(valid_err_idx), model_median_all_ages(valid_err_idx), ...
                 err_lower(valid_err_idx), err_upper(valid_err_idx), ...
                 'k', 'linestyle', 'none', 'LineWidth', 0.5, 'CapSize', 3);

        % Format the subplot
        title(ax, sprintf('Pertussis cases by age group (%d)', year_val), 'FontSize', 12, 'FontWeight', 'bold');
        set(ax, 'XTick', x_positions);
        xticklabels(ax, age_label);
        xtickangle(ax, 45);
        xlim(ax, [0.5, nGroups+0.5]);
        ylabel(ax, 'Cases per 100,000', 'FontSize', 10);
        box(ax, 'off'); 
        grid(ax, 'off'); 
        ax.TickDir = 'out';
        
        % Add legend to the first subplot
        if iYear == 1
            lgd = legend({'Observed Data', 'Model Estimate'}, 'FontSize', 10);
            lgd.Box = 'off'; 
            lgd.Location = 'northeast';
        end
        
        hold(ax, 'off');
    end
    
    % Set overall figure title
    sgtitle('Yearly pertussis cases by age group (2017 vs 2019)', 'FontSize', 14, 'FontWeight', 'bold');
    out{1} = fig_handle;
end
