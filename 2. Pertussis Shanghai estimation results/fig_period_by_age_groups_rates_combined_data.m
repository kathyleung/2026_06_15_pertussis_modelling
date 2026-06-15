function [out,rec] = fig_period_by_age_groups_rates_combined_data(...
    ~, ~, ageDistrPertussis,populationAgeGroup, cutoffCOVID)
    % Create a single figure showing 2017 and 2019 data side by side
    % Each year's data is shown with different colors for observed pertussis cases by age group

    % Cut off data at COVID (if cutoffCOVID is within the 2015-2019 range)
    ageDistrPertussis = ageDistrPertussis(ageDistrPertussis.year_end_rev < cutoffCOVID,:);

    % Define age group labels - use 2019 labels (7 groups) as the base
    age_labels = {'0-3 months', '4 months', '5-18 months', '1.5-14 years', '15-19 years','20-59 years' , '\geq 60 years'};

    % Define colors for each year
    color_2017 = [0.8500, 0.3250, 0.0980]; % Red
    color_2019 = [0, 0.4470, 0.7410]; % Blue

    out = cell(1,1); rec = cell(1,2);

    % Create a single figure
    fig_handle = figure(8); 
    clf;
    
    % Initialize data arrays for both years (using 7 age groups structure)
    observed_2017 = zeros(1, 7);
    observed_2019 = zeros(1, 7);
    
    % Process 2017 data (6 age groups)
    ageDistrPertussis2017 = ageDistrPertussis(ageDistrPertussis.year_start == 2017, :);
    if ~isempty(ageDistrPertussis2017)
        populationAgeGroupMean = mean(populationAgeGroup,1);
        for ageGroup = 1:6
            observed_data_ageGroup = ageDistrPertussis2017.shanghai(ageGroup);
            yearly_mean_observed = sum(observed_data_ageGroup);
            observed_2017(ageGroup) = yearly_mean_observed/populationAgeGroupMean(ageGroup)*100000;
        end
        % For 2017, combine the last age group (\geq 20 years) into age group 6 (\geq 60 years in 2019 structure)
        % Keep age group 6 as is, and leave age group 7 as zero
        rec{1} = observed_2017;
    end
    
    % Process 2019 data (7 age groups)
    ageDistrPertussis2019 = ageDistrPertussis(ageDistrPertussis.year_start == 2019, :);
    if ~isempty(ageDistrPertussis2019)
        populationAgeGroupMean = mean(populationAgeGroup,1);
        for ageGroup = 1:7
            observed_data_ageGroup = ageDistrPertussis2019.shanghai(ageGroup);
            yearly_mean_observed = sum(observed_data_ageGroup);
            observed_2019(ageGroup) = yearly_mean_observed/populationAgeGroupMean(ageGroup)*100000;
        end
        rec{2} = observed_2019;
    end
    
    % Create grouped bar chart
    x_positions = 1:7;
    groupedBarData = [observed_2017', observed_2019'];
    
    b = bar(x_positions, groupedBarData, 'grouped');
    b(1).FaceColor = color_2017; b(1).EdgeColor = 'none'; b(1).FaceAlpha = 0.7;
    b(2).FaceColor = color_2019; b(2).EdgeColor = 'none'; b(2).FaceAlpha = 0.7;

    % Format the figure
    title('Observed pertussis cases by age group (2017 vs 2019)', 'FontSize', 14, 'FontWeight', 'bold');
    set(gca, 'XTick', x_positions);
    xticklabels(age_labels);
    xtickangle(45);
    xlim([0.5, 7.5]);
    ylabel('Cases per 100,000', 'FontSize', 12);
    box('off'); 
    grid('off'); 
    set(gca, 'TickDir', 'out');
    
    % Add legend
    lgd = legend({'2017', '2019'}, 'FontSize', 12);
    lgd.Box = 'off'; 
    lgd.Location = 'northeast';

    % Set overall figure title
    out{1} = fig_handle;
end
