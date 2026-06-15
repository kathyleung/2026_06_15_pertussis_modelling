function [out,rec] = fig_period_by_age_groups_rates(...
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
    ylimArrs = {[200,200,150,20,1,0.5], [200,200,150,20,1,0.5,0.5]}; % Example ylims for each year

    for iYear = 1:2
        year_val = years_to_plot(iYear);
        age_label = age_labels{iYear};
        nGroups = n_age_groups(iYear);
        ylimArr = ylimArrs{iYear};

        % Filter data for this year
        ageDistrPertussisYear = ageDistrPertussis(ageDistrPertussis.year_start == year_val, :);
        if isempty(ageDistrPertussisYear)
            warning(['No data for year ', num2str(year_val)]);
            continue;
        end
        targetYears = unique(ageDistrPertussisYear.year_start);
        minYear = min(targetYears); 
        maxYear = max(targetYears); 
        numYears = length(targetYears);
        populationAgeGroupMean = mean(populationAgeGroup,1);

        fig_handle = figure(100+iYear); 
        clf;
        rec{iYear} = nan(numYears,3,nGroups);

        for ageGroup = 1:nGroups
            ax = subplot(ceil(nGroups/2),2,ageGroup); hold(ax, 'on');
            currentMonthIdx = find(monthlyPertussisCases.year == targetYears);
            if isempty(currentMonthIdx)
                title(ax, age_label{ageGroup}, 'FontSize', 10);
                xticks(ax, targetYears);
                xticklabels(ax, cellstr(num2str(targetYears(:))));
                xlim(ax, [minYear-0.5, maxYear+0.5]);
                ylim(ax, [0, 1]); box(ax, 'off'); grid(ax, 'off');
                if ageGroup > nGroups-2
                    xlabel(ax, 'Year', 'FontSize', 10);
                end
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

            yearly_mean_model_median = yearly_mean_model_median/populationAgeGroupMean(ageGroup)*100000;
            yearly_mean_model_lowerCI = yearly_mean_model_lowerCI/populationAgeGroupMean(ageGroup)*100000;
            yearly_mean_model_upperCI = yearly_mean_model_upperCI/populationAgeGroupMean(ageGroup)*100000;
            yearly_mean_observed = yearly_mean_observed/populationAgeGroupMean(ageGroup)*100000;

            groupedBarData = [yearly_mean_observed, yearly_mean_model_median];
            rec{iYear}(:,:,ageGroup) = [yearly_mean_model_median,yearly_mean_model_lowerCI,yearly_mean_model_upperCI];

            b = bar(ax, targetYears, groupedBarData, 'grouped');
            b(1).FaceColor = observedColor; b(1).EdgeColor = 'none'; b(1).FaceAlpha = 0.7;
            b(2).FaceColor = modelColor; b(2).EdgeColor = 'none'; b(2).FaceAlpha = 0.7;

            err_lower = yearly_mean_model_median - yearly_mean_model_lowerCI;
            err_upper = yearly_mean_model_upperCI - yearly_mean_model_median;
            xCenters = b(2).XEndPoints;
            valid_err_idx = ~isnan(yearly_mean_model_median) & ~isnan(err_lower) & ~isnan(err_upper);
            errorbar(ax, xCenters(valid_err_idx), yearly_mean_model_median(valid_err_idx), ...
                     err_lower(valid_err_idx), err_upper(valid_err_idx), ...
                     'k', 'linestyle', 'none', 'LineWidth', 0.5, 'CapSize', 3);

            title(ax, age_label{ageGroup}, 'FontSize', 10);
            set(ax, 'XTick', targetYears);
            xticklabels(ax, cellstr(num2str(targetYears(:))));
            xlim(ax, [minYear-0.5, maxYear+0.5]);
            box(ax, 'off'); grid(ax, 'off'); ax.TickDir = 'out';
            currentMaxY = ylimArr(ageGroup);
            if isnan(currentMaxY) || currentMaxY <= 0
                 ylim(ax, [0, 1]);
            else
                 ylim(ax, [0, currentMaxY]);
            end
            if ageGroup == 1
                lgd = legend({'Observed Data', 'Model Estimate'}, 'FontSize', 8);
                lgd.Box = 'off'; lgd.Location = 'northeast';
            end
            if ageGroup > nGroups-2
                xlabel(ax, 'Year', 'FontSize', 10);
            else
                xticklabels(ax, {});
            end
            if mod(ageGroup,2)==1
                ylabel(ax, 'Cases per 100,000', 'FontSize', 10);
            end
            hold(ax, 'off');
        end
        sgtitle(sprintf('Yearly pertussis cases by age group (%d)', year_val), 'FontSize', 12, 'FontWeight', 'bold');
        out{iYear} = fig_handle;
    end
end
