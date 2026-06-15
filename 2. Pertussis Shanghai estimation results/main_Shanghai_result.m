% 2025-07-23
% 2026-05-12 updated with no reinfection
% Pertussis transmission model
clearvars;
rng("shuffle")

% Initial condition
dateZero = datetime('2000-12-31','Format','yyyy-MM-dd');
dateStart =  days(datetime('2001-01-01','Format','yyyy-MM-dd')-dateZero);
covidStart = days(datetime('2020-01-23','Format','yyyy-MM-dd')-dateZero);
covidEnd = [
    days(datetime('2022-03-31','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2023-03-31','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2024-01-15','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2024-06-15','Format','yyyy-MM-dd')-dateZero)];
% Select data till Jan 23 2020
cutoffDTwP = days(datetime('2012-12-31','Format','uuuu-MM-dd')-dateZero);
cutoffCOVID = days(datetime('2025-06-30','Format','uuuu-MM-dd')-dateZero);
% cutoffCOVID = days(datetime('2020-01-23','Format','uuuu-MM-dd')-dateZero);

% 0. Shanghai data 
% Shanghai reported case number
monthlyPertussisCases = readtable('../0. Data/Shanghai/shanghai_pertussis.xlsx');
ageDistrPertussis = readtable('../0. Data/Shanghai/shanghai_and_other_prov_age_distr_jan_sep_2024.xlsx');

% Seroprevalence data 2011
% https://pubmed.ncbi.nlm.nih.gov/24018405/
% age_start, age_end, number of samples tested, 0-30 IU/mL, 30-80, >=80
seroprevData2011 = [
     0, 1, 167, 155, 12, 0;
     2, 3,  63,  58,  4, 1;
     4, 6, 105, 101,  4, 0;
     7,10,  97,  92,  4, 1;
    11,20, 146, 141,  3, 2;
    21,30, 130, 121,  9, 0;
    31,40,  93,  80, 12, 1;
    41,60, 159, 141, 12, 6;
    61,100,120, 118,  1, 1];
seroprevData2011 = array2table(seroprevData2011,...
    "VariableNames",{'age_start','age_end','num_samples',...
    'sero_lower_30','sero_30_80','sero_higher_80'});

% Seroprevalence data 2018-2020
% https://pmc.ncbi.nlm.nih.gov/articles/PMC9227865/
% age_start, age_end, number of samples tested, 0-40 IU/mL, 40-100, >=100
seroprevData2018 = [
    20, 29, 252, 252-5, 5-1, 1
    30, 39, 251, 251-4, 4-1, 1];
seroprevData2019 = [
    20, 29, 327, 327-8, 8-1, 1
    30, 39, 408, 408-7, 7-0, 0];
seroprevData2020 = [
    20, 29, 347, 347-5, 5-1, 1
    30, 39, 436, 436-8, 8-0, 0];
seroprevData2018 = array2table(seroprevData2018,...
    "VariableNames",{'age_start','age_end','num_samples',...
    'sero_lower_40','sero_40_100','sero_higher_100'});
seroprevData2019 = array2table(seroprevData2019,...
    "VariableNames",{'age_start','age_end','num_samples',...
    'sero_lower_40','sero_40_100','sero_higher_100'});
seroprevData2020 = array2table(seroprevData2020,...
    "VariableNames",{'age_start','age_end','num_samples',...
    'sero_lower_40','sero_40_100','sero_higher_100'});

% Seroprevalence data 2017-2018
% https://pmc.ncbi.nlm.nih.gov/articles/PMC11572084/
% age_start, age_end, number of samples tested, 0-40 IU/mL, >=40
seroprevData2017 = [
    0,     2/12,  103,   103-10,  10;
    3/12,  5/12,   60,     60-5,   5;
    6/12, 17/12,  329,   329-23,  23;
    18/12,    6, 1329, 1329-108, 108;
    7,       19, 1752, 1752-168, 168;
    20,      59, 2294, 2294-186, 186;
    60,     100, 193,  193-26,   26];
seroprevData2017 = array2table(seroprevData2017,...
    "VariableNames",{'age_start','age_end','num_samples',...
    'sero_lower_40','sero_higher_40'});

% Genomic data for estimating fitness
countryList = {'Shanghai'};
% phylo methods
phyloMethodsArr = {'not_applicable'};
% sensitivity analysis for subclade size
subCladeSizeArr = {'not_applicable'};
% start fitness estimate
startMonthInf = 1;
for iiPhylo = 1:length(phyloMethodsArr)
    iiPhyloMethods = phyloMethodsArr{iiPhylo};
    for iiSubSize = 1:length(subCladeSizeArr)
        iiSubCladeSize = subCladeSizeArr{iiSubSize};
        allObsIncidence = [];
        allObsTest = [];
        allObsMutant = [];

        for iiCountry = 1:length(countryList)
            % Country string
            countryStr = {'Shanghai'};
            allData = readtable('../0. Data/Shanghai_fitness/shanghai_ageshift_preprint-monthly_incidence_rev_kleung.xlsx');
            allData.date_rev = round(daysact(dateZero,allData.date));
            % Data
            obsMonthlyIncidence = allData(:,'reported_pertuss_shanghai_cdc');
            obsMonthlyIncidence.month_num = (1:length(allData.reported_pertuss_shanghai_cdc))';

            % MSBP, ptxp1-MRBP, ptxp3-MRBP data
            obsLabData = allData(:,{'MSBP','ptxp1_MRBP','ptxp3_MRBP'});
            % MSBP, ptxp1-MRBP, ptxp3-MRBP
            obsLabDataMSBP = obsLabData.MSBP;
            obsLabDataPTXP1_MRBP = obsLabData.ptxp1_MRBP;
            obsLabDataPTXP3_MRBP = obsLabData.ptxp3_MRBP;
            
            obsMonthlyLabData = [obsMonthlyIncidence.month_num,obsLabDataMSBP,obsLabDataPTXP1_MRBP,obsLabDataPTXP3_MRBP];
            obsMonthlyLabData = array2table(obsMonthlyLabData,...
                'VariableNames',{'month_num','num_MSBP','num_ptxp1_MRBP','num_ptxp3_MRBP'});
            
            % Start month
            startMonth  = startMonthInf(iiCountry);
            numDays = ceil((length(obsMonthlyIncidence.month_num)-1)/12*365.25);
            obsIncidence = obsMonthlyIncidence.reported_pertuss_shanghai_cdc(obsMonthlyIncidence.month_num>=startMonth);
            obsIncidence(obsIncidence==0) = 1e-6;
            obsMutant = obsMonthlyLabData{obsMonthlyLabData.month_num>=startMonth,{'num_MSBP','num_ptxp1_MRBP','num_ptxp3_MRBP'}};
            obsMutant(:,1) = sum(obsMutant,2);

            obsDailyIncidence = interp1([1;allData.date_rev-15],[0;allData.reported_pertuss_shanghai_cdc/30],1:numDays);
            obsDailyIncidence(obsDailyIncidence==0) = 1e-6;
            allObsIncidence(1:length(obsDailyIncidence),iiCountry) = obsDailyIncidence';

            allObsTest(1:(length(obsMutant(:,1))),iiCountry) = obsMutant(1:(length(obsMutant(:,1))),1);
            allObsTest = [allData.date_rev,allObsTest];
            allObsMutant(1:(length(obsMutant(:,2))),(iiCountry-1)*2+(1:2)) = obsMutant(1:(length(obsMutant(:,2))),2:3);
        end
    end
end

% Start date array
dateCocirculation = round([
    days(datetime('2016-06-01','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2021-04-01','Format','yyyy-MM-dd')-dateZero)]);


% 1. Model states
% Subscripts: age, time, number of previous infections
% Number of age groups: 25 age groups were considered, allowing for the dynamics of RSV incidence in infants to be closely monitored
% (age groups: <1, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11 months, and 1, 2, 3, 4, 5, 5-9, 10-14, 15-24, 25-34, 35-44, 45-54, 55-64, 65-74, 75+ years).
ageGroupLower = [...
    0, 1/12, 2/12, 3/12, 4/12, 5/12, 6/12, 7/12, 8/12, 9/12, 10/12, 11/12,...
    1, 1.5, 2, 4, 5, 10, 15, 20, 30, 40, 50, 60, 70];
ageGroupUpper = [...
    1/12, 2/12, 3/12, 4/12, 5/12, 6/12, 7/12, 8/12, 9/12, 10/12, 11/12, 1, ...
    1.5, 2, 4, 5, 10, 15, 20, 30, 40, 50, 60, 70, 100];
numAgeGroups = length(ageGroupLower);

% State variables
numDays = cutoffCOVID+15;
dt = 0.1;
numTimeSteps = numDays/dt;
% Number of individuals at time t who are completely protected due to maternally derived Ab
stateM = zeros(numTimeSteps,numAgeGroups,2);
% Number of individuals at time t who are susceptible to acquiring infections, who have experienced i previous infections. 
stateS0 = zeros(numTimeSteps,numAgeGroups,2);
% Number of individuals at time t who are exposed to RSV, who have experienced i previous infections. 
stateE0 = zeros(numTimeSteps,numAgeGroups,2);
% Number of individuals at time t who are infected with RSV but with no symptoms, who have experienced i previous infections. 
stateA0 = zeros(numTimeSteps,numAgeGroups,2);
% Number of individuals at time t who are infected with RSV but with symptoms, who have experienced i previous infections. 
stateI0 = zeros(numTimeSteps,numAgeGroups,2);
% Number of individuals at time t who are completely protected due to immunity acquired from natural infection
stateR0 = zeros(numTimeSteps,numAgeGroups,2);
% Cumulative number of new RSV infections at time t
stateZ = zeros(numTimeSteps,numAgeGroups,2);

% Interventions
% Monoclonal antibodies
stateVmab1 = zeros(numTimeSteps,numAgeGroups,2);
stateVmab2 = zeros(numTimeSteps,numAgeGroups,2);
% Maternal vaccination
stateVmvax1 = zeros(numTimeSteps,numAgeGroups,2);
stateVmvax2 = zeros(numTimeSteps,numAgeGroups,2);
% Individual vaccination
stateVpvax01DTwp = zeros(numTimeSteps,numAgeGroups,2);
stateVpvax02DTwp = zeros(numTimeSteps,numAgeGroups,2);
stateVpvax01DTap = zeros(numTimeSteps,numAgeGroups,2);
stateVpvax02DTap = zeros(numTimeSteps,numAgeGroups,2);

% Interventions
% 1. (Fixed parameters) that are not included in Table 1
% Load contact matrix data
% Contact matrix countries
SKINCONTACT = 1;
CONVERSATIONCONTACT = 2;
% 1. Demographics
% Shanghai population
populationSizeTable = readtable('../0. data/Shanghai/2025_03_28_age_distr_Shanghai.csv');
populationSize = populationSizeTable(:,[1,2,3,4]);
countryText = 'Shanghai';
refCountryText = 'Hong Kong';
% Define age groups
ageGroupDefRangeAll = [ageGroupLower,ageGroupUpper(end)];
ageGroupDefRangeUse = unique(round(ageGroupDefRangeAll));
numUnderAge1 = length(ageGroupDefRangeAll)-length(ageGroupDefRangeUse);
if strcmp(refCountryText,'Hong Kong')
    % Define age groups
    ageGroupDefRange = ageGroupDefRangeUse;
    totalPop = sum(populationSize.population_count);
    ageDistributionFiveyear =  loadAgeDistrCensus(refCountryText);
    [refContactMatrSkin,~] = polymodHKcontactMatrix(ageGroupDefRange,ageDistributionFiveyear,totalPop,SKINCONTACT);
    [refContactMatrConversation,~] = polymodHKcontactMatrix(ageGroupDefRange,ageDistributionFiveyear,totalPop,CONVERSATIONCONTACT);
end
refContactMatrSkin(refContactMatrSkin==0) = 1e-7;
refContactMatrConversation(refContactMatrConversation==0) = 1e-7;
if strcmp(countryText,'Shanghai')
    dataDir = '../0. data/Shanghai/Shanghai_social_contact_matrix/';
    countryText = 'China_subnational_Shanghai';
    totalPopulation = sum(populationSize.population_count);
    ageGroupDefRange = ageGroupDefRangeUse;
    % Age distribution
    ageDistrTemp = readmatrix([dataDir,'age_distributions/',countryText,'_age_distribution_85.csv']);
    totalPop = totalPopulation;
    ageDistributionOneyear =  ageDistrTemp(:,2)/sum(ageDistrTemp(:,2));
    % Contact matrix by setting
    overallMatr = readmatrix([dataDir,'contact_matrices/',countryText,'_M_overall_contact_matrix_85.csv']);
    [overallMatr,ageDistribution] = polymodContactMatrix(ageGroupDefRange,overallMatr,ageDistributionOneyear,totalPop);
    contactMatrSkin = overallMatr*(refContactMatrSkin./(refContactMatrSkin+refContactMatrConversation));
    contactMatrConversation = overallMatr*(refContactMatrConversation./(refContactMatrSkin+refContactMatrConversation));
    ageDistribution = ageDistribution/sum(ageDistribution);
    totalPopulation = totalPop*ageDistribution;
    totalPopulationAgeBand = totalPopulation;  
end

% Adjust for under 1
% Skin
contactMatrSkinAll = zeros(length(ageGroupDefRangeAll)-1);
contactMatrSkinAll((numUnderAge1+2):end,(numUnderAge1+2):end) = contactMatrSkin(2:end,2:end);
contactMatrSkinAll(1:(numUnderAge1+1),1:(numUnderAge1+1)) = contactMatrSkin(1)/((numUnderAge1+1)*(numUnderAge1+1));
contactMatrSkinAll(1:(numUnderAge1+1),(numUnderAge1+2):end) = repmat(contactMatrSkin(1,2:end)/(numUnderAge1+1),numUnderAge1+1,1);
contactMatrSkinAll((numUnderAge1+2):end,1:(numUnderAge1+1)) = repmat(contactMatrSkin(2:end,1)/(numUnderAge1+1),1,numUnderAge1+1);
% Conversation
contactMatrConversationAll = zeros(length(ageGroupDefRangeAll)-1);
contactMatrConversationAll((numUnderAge1+2):end,(numUnderAge1+2):end) = contactMatrConversation(2:end,2:end);
contactMatrConversationAll(1:(numUnderAge1+1),1:(numUnderAge1+1)) = contactMatrConversation(1)/((numUnderAge1+1)*(numUnderAge1+1));
contactMatrConversationAll(1:(numUnderAge1+1),(numUnderAge1+2):end) = repmat(contactMatrConversation(1,2:end)/(numUnderAge1+1),numUnderAge1+1,1);
contactMatrConversationAll((numUnderAge1+2):end,1:(numUnderAge1+1)) = repmat(contactMatrConversation(2:end,1)/(numUnderAge1+1),1,numUnderAge1+1);
% Population
totalPopulation = [repmat(totalPopulation(1)/(numUnderAge1+1),1,(numUnderAge1+1)),totalPopulation(2:end)];

% Aging rate from age group a to age group a+1
% Census: https://www.censtatd.gov.hk/en/EIndexbySubject.html?scode=160&pcode=FA100094
% etaMortalityRate = 1/85/365.25*(ageGroupDefRangeAll(2:end)-ageGroupDefRangeAll(1:(end-1)));
populationSizeTableRev= [];
populationSizeTableRev(:,1) = ageGroupDefRangeAll(1:(end-1));
populationSizeTableRev(:,2) = ageGroupDefRangeAll(2:end);
populationSizeTableRev(:,3) = totalPopulation;
populationSizeTableRev = array2table(populationSizeTableRev,"VariableNames",{'age_group_start','age_group_end','population_count'});

% Daily number of live births
% mu1 = round(totalPopulation(1)/365.25);
% mu2 = round(sum(totalPopulation)/85/365.25);
% muBirthRate = round((mu1+mu2)/2);
% Census: https://www.censtatd.gov.hk/en/scode160.html
muBirthRate(1) = populationSize.population_count(1)/4/365.25; 
% muBirthRate(1) = 205; % UK level
muBirthRate(2) = 0;

% Total number of daily physical contacts made by age group a with age group b
phyContactMatr = contactMatrSkinAll;
% Total number of daily conversational contacts made by age group a with age group b
conversationContactMatr = contactMatrConversationAll;

% Reformat dates in the data
monthlyPertussisCases.month_start = days(datetime(monthlyPertussisCases.year, monthlyPertussisCases.month, 15*ones(size(monthlyPertussisCases.year)))-dateZero);
monthlyPertussisCases.month_end = monthlyPertussisCases.month_start+30;
ageDistrPertussis.year_start_rev = days(datetime(ageDistrPertussis.year_start, 1, ones(size(ageDistrPertussis.year_start)))-dateZero);
ageDistrPertussis.year_end_rev = days(datetime(ageDistrPertussis.year_end, 12, 31*ones(size(ageDistrPertussis.year_end)))-dateZero);
% Find indices for ageDistrPertussis
indicesPertussisAgeDistrAge = zeros(length(ageDistrPertussis.age_start),length(ageGroupDefRangeAll)-1);
for iiSero = 1:length(ageDistrPertussis.age_start)
    temp = find(ageGroupDefRangeAll>=ageDistrPertussis.age_start(iiSero)&ageGroupDefRangeAll<ageDistrPertussis.age_end(iiSero));
    if isempty(temp)
        temp = find(ageDistrPertussis.age_start(iiSero)>=ageGroupDefRangeAll, 1, 'last' );
    end
    indicesPertussisAgeDistrAge(iiSero,1:length(temp)) = temp;
end

% Find indices for seroprevalence data
seroprevData2011.Properties.VariableNames(4:5) = ...
    {'sero_lower_40','sero_40_80'};
seroprevData2011.year_study = repmat(2011,length(seroprevData2011.age_start),1);
seroprevData2017.year_study = repmat(2017,length(seroprevData2017.age_start),1);
seroprevData2018.year_study = repmat(2018,length(seroprevData2018.age_start),1);
seroprevData2019.year_study = repmat(2019,length(seroprevData2019.age_start),1);
seroprevData2020.year_study = repmat(2020,length(seroprevData2020.age_start),1);
seroprevData = [
    seroprevData2011(:,{'year_study','age_start','age_end','num_samples','sero_lower_40'});
    seroprevData2017(:,{'year_study','age_start','age_end','num_samples','sero_lower_40'});
    seroprevData2018(:,{'year_study','age_start','age_end','num_samples','sero_lower_40'});
    seroprevData2019(:,{'year_study','age_start','age_end','num_samples','sero_lower_40'});
    seroprevData2020(:,{'year_study','age_start','age_end','num_samples','sero_lower_40'})
    ];
seroprevData.sero_pos = seroprevData.num_samples - seroprevData.sero_lower_40;
seroprevData.sero_pos_perc = seroprevData.sero_pos./seroprevData.num_samples;
seroprevData.year_start_rev = days(datetime(seroprevData.year_study, 1, ones(size(seroprevData.year_study)))-dateZero);
seroprevData.year_end_rev = days(datetime(seroprevData.year_study, 12, 31*ones(size(seroprevData.year_study)))-dateZero);

% Pregnant women age groups
[~, indicesSeroPreg] = ismember([20,40],ageGroupDefRangeAll);
% Find indices for seroprevalence data meta
indicesSeroAge = zeros(length(seroprevData.age_start),length(ageGroupDefRangeAll)-1);
for iiSero = 1:length(seroprevData.age_start)
    temp = find(ageGroupDefRangeAll>=seroprevData.age_start(iiSero)&ageGroupDefRangeAll<seroprevData.age_end(iiSero));
    if isempty(temp)
        temp = find(seroprevData.age_start(iiSero)>=ageGroupDefRangeAll, 1, 'last' );
    end
    indicesSeroAge(iiSero,1:length(temp)) = temp;
end

% 2. MCMC parameters
maxIter = 1000;
mcmcRes = readmatrix('../1. Pertussis Shanghai model/mcmc_result/China_subnational_Shanghai_mcmc_res.csv');

mcmcRes = mcmcRes(mcmcRes(:,1)~=0,:);
mcmcRes = mcmcRes(length(mcmcRes(:,1))*0.2:end,:);

% Posterior
for iiParms = 1:length(mcmcRes(1,:))
    figure(1)
    subplot(7,4,iiParms)
    plot(mcmcRes(:,iiParms))

    figure(2)
    subplot(7,4,iiParms)
    histogram(mcmcRes(:,iiParms))
end

% Parameter estimates
parmPosterior = prctile(mcmcRes,[50,2.5,97.5])';

% 2. Parameters
% Parameters in Table 1 (to be estimated)
% Average duration of maternally derived immunity (days)
xiMaternalImmunity = 1/60;
% Average duration of exposure (days)
sigmaExposure = 1/8;
% Average duration of primary infection (days)
gammaZeroPrimaryInfection = 1/14;

% 3. Impact of interventions
numAgeGroup = length(totalPopulation);
% mAb
% mAbCoverage = 0.01*normrnd(25,(37-16)/2/1.96,numRnd);
mAbCoverage = zeros(1,numAgeGroup);
mAbEffectiveness = 0;
mAbDuration = 180;
% maternal vaccination
mVaxCoverage = zeros(1,numAgeGroup);
mVaxEffectiveness = 0;
mVaxDuration = 270;
% childhood and adult vaccination
% https://pmc.ncbi.nlm.nih.gov/articles/PMC5088088/
% childhood schedule in China:
% Before 2025: 3m, 4m, 5m, 18m
% After 2025: 2m, 4m, 6m, 18m, 6 yrs
oVaxCoverage = [0, 0, ...
    0.95/4*1, 0.95/4*2, 0.95/4*3, ...
    repmat(0.95/4*3,1,8), 0.95*ones(1,12)];
oVaxEffectiveness = 0.90;

% Disease burden
dateStartArr = [
    days(datetime('2014-01-01','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2015-01-01','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2016-01-01','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2017-01-01','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2018-01-01','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2019-01-01','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2020-01-01','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2021-01-01','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2022-01-01','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2023-01-01','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2024-01-01','Format','yyyy-MM-dd')-dateZero)];
dateEndArr = [
    days(datetime('2014-12-31','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2015-12-31','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2016-12-31','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2017-12-31','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2018-12-31','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2019-12-31','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2020-12-31','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2021-12-31','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2022-12-31','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2023-12-31','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2024-12-31','Format','yyyy-MM-dd')-dateZero)];

% Pre-allocate arrays for storing results before the loop
numIterations = size(mcmcRes(mcmcRes(:,1)~=0,1), 1);
% Determine dimensions for pre-allocation from first iteration
x0_test = mcmcRes(1,:);
test_output = mcmcRes_pertussis(x0_test, ... 
    monthlyPertussisCases,ageDistrPertussis,indicesPertussisAgeDistrAge,...
    seroprevData,indicesSeroPreg,indicesSeroAge,...
    dateCocirculation,allObsIncidence,allObsTest,allObsMutant,...
    stateM,...
    stateS0,...
    stateE0,...
    stateI0,...
    stateA0,...
    stateR0,...
    stateZ,...
    stateVmab1,stateVmab2,stateVmvax1,stateVmvax2,...
    stateVpvax01DTwp,stateVpvax02DTwp,...
    stateVpvax01DTap,stateVpvax02DTap,...
    mAbCoverage,mAbEffectiveness,mAbDuration,...
    mVaxCoverage,mVaxEffectiveness,mVaxDuration,...
    oVaxEffectiveness,oVaxCoverage,...
    xiMaternalImmunity, sigmaExposure, gammaZeroPrimaryInfection,...
    totalPopulation, ageGroupDefRangeAll, muBirthRate,populationSizeTable,populationSizeTableRev,...
    phyContactMatr, conversationContactMatr,...
    dateZero,dateStart,cutoffDTwP,cutoffCOVID, numDays, numTimeSteps, dt,...
    covidStart);

% Use parfor for parallel processing if Parallel Computing Toolbox is available
if numIterations <= maxIter
    rndSample = mcmcRes;
else
    rndSample = mcmcRes(randperm(numIterations, maxIter),:);
end
revNumIterations = size(rndSample, 1);

% Use parfor for parallel processing if Parallel Computing Toolbox is available
% Limit the number of workers to prevent memory exhaustion ("bad allocation" error)
% Each worker requires ~1 GB of memory for the state matrices
numWorkers = 4;  % Start with 2 workers; increase to 4 if memory allows
currentPool = gcp('nocreate');
if isempty(currentPool)
    parpool('local', numWorkers);
elseif currentPool.NumWorkers > numWorkers
    delete(currentPool);
    parpool('local', numWorkers);
end

% Pre-allocate arrays based on first run dimensions
mcRecMonthly = zeros(size(test_output.monthlyReport, 1), revNumIterations);
mcRecMonthlyByAge = zeros(size(test_output.monthlyReportByAge, 1), size(test_output.monthlyReportByAge, 2), revNumIterations);
mcRecSerologyMeta = zeros(size(test_output.allStateRMetaUse, 1), revNumIterations);
mcEpsilonByAge = zeros(revNumIterations,length(totalPopulation));
yearlyAgeSpecificIAR = zeros(length(dateStartArr),length(totalPopulation),revNumIterations);
yearlyAgeSpecificIARRev = zeros(length(dateStartArr),length(totalPopulation),revNumIterations);
periodCaseModelByAge = zeros(length(test_output.periodCaseModelByAge),revNumIterations);
monthlyAvgRho = zeros(size(test_output.monthlyAvgRho, 1), size(test_output.monthlyAvgRho, 2), revNumIterations);
parfor iiIter = 1:revNumIterations
    x0 = mcmcRes(iiIter,:);
    yearlyAgeSpecificIARIter = zeros(length(dateStartArr),length(totalPopulation),1);
    yearlyAgeSpecificIARIterRev = zeros(length(dateStartArr),length(totalPopulation),1);
    disp(iiIter)
    iterOutput = mcmcRes_pertussis(x0,...
        monthlyPertussisCases,ageDistrPertussis,indicesPertussisAgeDistrAge,...
        seroprevData,indicesSeroPreg,indicesSeroAge,...
        dateCocirculation,allObsIncidence,allObsTest,allObsMutant,...
        stateM,...
        stateS0,...
        stateE0,...
        stateI0,...
        stateA0,...
        stateR0,...
        stateZ,...
        stateVmab1,stateVmab2,stateVmvax1,stateVmvax2,...
        stateVpvax01DTwp,stateVpvax02DTwp,...
        stateVpvax01DTap,stateVpvax02DTap,...
        mAbCoverage,mAbEffectiveness,mAbDuration,...
        mVaxCoverage,mVaxEffectiveness,mVaxDuration,...
        oVaxEffectiveness,oVaxCoverage,...
        xiMaternalImmunity, sigmaExposure, gammaZeroPrimaryInfection,...
        totalPopulation, ageGroupDefRangeAll, muBirthRate,populationSizeTable,populationSizeTableRev,...
        phyContactMatr, conversationContactMatr,...
        dateZero,dateStart,cutoffDTwP,cutoffCOVID, numDays, numTimeSteps, dt,...
        covidStart);

    mcRecMonthly(:,iiIter) = iterOutput.monthlyReport;
    mcRecMonthlyByAge(:,:,iiIter) = iterOutput.monthlyReportByAge;
    mcRecSerologyMeta(:,iiIter) = iterOutput.allStateRMetaUse;
    mcEpsilonByAge(iiIter,:) = iterOutput.epsilonByAge;
    populationAgeGroup(iiIter,:) = iterOutput.populationAgeGroup;
    periodCaseModelByAge(:,iiIter) = iterOutput.periodCaseModelByAge;
    monthlyAvgRho(:,:,iiIter) = iterOutput.monthlyAvgRho;

    for jjYear = 1:length(dateStartArr)
        % Get date range indices for current year
        dateRange = dateStartArr(jjYear):dateEndArr(jjYear);
        % Calculate yearly age-specific IAR
        % Convert dateRange to row vector of positive integers
        dateRangeRow = reshape(dateRange, 1, []);
        % Calculate sum over date range and normalize by population
        yearlyAgeSpecificIARIter(jjYear,:) = sum(sum(iterOutput.dailyAgeSpecificIncidence_intervention(dateRangeRow,:,:),1),3)./totalPopulation;
        yearlyAgeSpecificIARIterRev(jjYear,:) = sum(sum(iterOutput.dailyAgeSpecificIncidence_intervention_population(dateRangeRow,:,:),1),3);
    end
    yearlyAgeSpecificIAR(:,:,iiIter) = yearlyAgeSpecificIARIter;
    yearlyAgeSpecificIARRev(:,:,iiIter) = yearlyAgeSpecificIARIterRev;
end

% Save the key simulation result variables
save('pertussis_simulation_raw_results.mat', ...
    'mcRecMonthly','mcRecMonthlyByAge',...
    'mcRecSerologyMeta',...
    'mcEpsilonByAge','yearlyAgeSpecificIAR','yearlyAgeSpecificIARRev',...
    'populationAgeGroup',...
    'periodCaseModelByAge',...
    'monthlyAvgRho');

% Plot figures
% Load data
numRnd = 1000;
load('pertussis_simulation_raw_results.mat');

% Serology from meta analysis
mcRecSerologyMetaRnd = zeros(length(mcRecSerologyMeta(:,1)),numRnd);
for iiSero = 1:length(mcRecSerologyMeta(:,1))
    mcRecSerologyMetaRnd(iiSero,:) = binornd(seroprevData.num_samples(iiSero)*ones(1,numRnd),randsample(mcRecSerologyMeta(iiSero,:),numRnd,true))/seroprevData.num_samples(iiSero);
end
mcRecSerologyMetaPrctile = prctile(mcRecSerologyMetaRnd,[50,2.5,97.5],2);
[dataSerologyMetaMean,dataSerologyMetaCI] = binofit(seroprevData.sero_pos,seroprevData.num_samples); 
figure3 = fig_serology_meta(mcRecSerologyMetaPrctile,seroprevData,dataSerologyMetaMean,dataSerologyMetaCI);

% 2. Monthly record 
mcRecMonthlyRnd = zeros(length(mcRecMonthly(:,1)),numRnd);
for iiWeek = 1:length(mcRecMonthly(:,1))
    mcRecMonthlyRnd(iiWeek,:) = poissrnd(randsample(mcRecMonthly(iiWeek,:),numRnd,true));
end
mcRecMonthlyPrctile = prctile(mcRecMonthlyRnd,[50,2.5,97.5],2);
figure4 = fig_monthly_count_rev(mcRecMonthlyPrctile, monthlyPertussisCases,populationAgeGroup,dateZero,cutoffCOVID,true);
figure5 = fig_monthly_count(mcRecMonthlyPrctile, monthlyPertussisCases,populationAgeGroup,dateZero,cutoffCOVID,false);

% 3. Age distribution
periodCaseModelByAgePrctile = prctile(periodCaseModelByAge,[50,2.5,97.5],2);
ageDistrStudy1 = periodCaseModelByAge(1:7,:);
ageDistrStudy1Perc = ageDistrStudy1./repmat(sum(ageDistrStudy1,1),length(ageDistrStudy1(:,1)),1);
ageDistrStudy1PercPrctile = prctile(ageDistrStudy1Perc,[50,2.5,97.5],2);
ageDistrStudy2 = periodCaseModelByAge(8:15,:);
ageDistrStudy2Perc = ageDistrStudy2./repmat(sum(ageDistrStudy2,1),length(ageDistrStudy2(:,1)),1);
ageDistrStudy2PercPrctile = prctile(ageDistrStudy2Perc,[50,2.5,97.5],2);
ageDistrStudy3 = periodCaseModelByAge(16:36,:);
ageDistrStudy3Perc = ageDistrStudy3./repmat(sum(ageDistrStudy3,1),length(ageDistrStudy3(:,1)),1);
ageDistrStudy3PercPrctile = prctile(ageDistrStudy3Perc,[50,2.5,97.5],2);

periodCasePertussisUse = ageDistrPertussis(ageDistrPertussis.year_end_rev<=cutoffCOVID,:);
periodCasePertussisUse.shanghai_perc = periodCasePertussisUse.shanghai;
periodCasePertussisUse.shanghai_perc(1:7) = periodCasePertussisUse.shanghai(1:7)/sum(periodCasePertussisUse.shanghai(1:7));
periodCasePertussisUse.shanghai_perc(8:15) = periodCasePertussisUse.shanghai(8:15)/sum(periodCasePertussisUse.shanghai(8:15));
periodCasePertussisUse.shanghai_perc(16:36) = periodCasePertussisUse.shanghai(16:36)/sum(periodCasePertussisUse.shanghai(16:36));

periodCasePertussisUse.shanghai_perc_model_mid = periodCasePertussisUse.shanghai_perc;
periodCasePertussisUse.shanghai_perc_model_lb = periodCasePertussisUse.shanghai_perc;
periodCasePertussisUse.shanghai_perc_model_ub = periodCasePertussisUse.shanghai_perc;
periodCasePertussisUse.shanghai_perc_model_mid = [ageDistrStudy1PercPrctile(:,1);ageDistrStudy2PercPrctile(:,1);ageDistrStudy3PercPrctile(:,1)];
periodCasePertussisUse.shanghai_perc_model_lb = [ageDistrStudy1PercPrctile(:,2);ageDistrStudy2PercPrctile(:,2);ageDistrStudy3PercPrctile(:,2)];
periodCasePertussisUse.shanghai_perc_model_ub = [ageDistrStudy1PercPrctile(:,3);ageDistrStudy2PercPrctile(:,3);ageDistrStudy3PercPrctile(:,3)];

% Plot
figure6 = fig_period_rsv_by_age_groups(periodCasePertussisUse);


% 4. Revised age distribution 2024
ageDistrStudy1 = periodCaseModelByAge(1:7,:);
ageDistrStudy1Perc = ageDistrStudy1./repmat(sum(ageDistrStudy1,1),length(ageDistrStudy1(:,1)),1);
ageDistrStudy1PercPrctile = prctile(ageDistrStudy1Perc,[50,2.5,97.5],2);
ageDistrStudy2 = periodCaseModelByAge(8:15,:);
ageDistrStudy2Perc = ageDistrStudy2./repmat(sum(ageDistrStudy2,1),length(ageDistrStudy2(:,1)),1);
ageDistrStudy2PercPrctile = prctile(ageDistrStudy2Perc,[50,2.5,97.5],2);
ageDistrStudy3 = [periodCaseModelByAge(16:21,:);sum(periodCaseModelByAge(22:25,:),1);sum(periodCaseModelByAge(26:31,:),1);periodCaseModelByAge(32:36,:)];
ageDistrStudy3Perc = ageDistrStudy3./repmat(sum(ageDistrStudy3,1),length(ageDistrStudy3(:,1)),1);
ageDistrStudy3PercPrctile = prctile(ageDistrStudy3Perc,[50,2.5,97.5],2);

periodCasePertussisUseRev = ageDistrPertussis(ageDistrPertussis.year_end_rev<=cutoffCOVID,:);
periodCasePertussisUseKeep = periodCasePertussisUseRev(1:21,:);
periodCasePertussisUseKeep{22,:} = [
    periodCasePertussisUseRev{22,1:2},...
    periodCasePertussisUseRev{22,3},...
    periodCasePertussisUseRev{25,4},...
    sum(periodCasePertussisUseRev{22:25,5:10},1),...
    periodCasePertussisUseRev{22,11:12}];
periodCasePertussisUseKeep{23,:} = [
    periodCasePertussisUseRev{26,1:2},...
    periodCasePertussisUseRev{26,3},...
    periodCasePertussisUseRev{31,4},...
    sum(periodCasePertussisUseRev{26:31,5:10},1),...
    periodCasePertussisUseRev{25,11:12}];
periodCasePertussisUseKeep{24:28,:} = periodCasePertussisUseRev{32:36,:};
periodCasePertussisUseKeep.shanghai_perc = periodCasePertussisUseKeep.shanghai;
periodCasePertussisUseKeep.shanghai_perc(1:7) = periodCasePertussisUseKeep.shanghai(1:7)/sum(periodCasePertussisUseKeep.shanghai(1:7));
periodCasePertussisUseKeep.shanghai_perc(8:15) = periodCasePertussisUseKeep.shanghai(8:15)/sum(periodCasePertussisUseKeep.shanghai(8:15));
periodCasePertussisUseKeep.shanghai_perc(16:28) = periodCasePertussisUseKeep.shanghai(16:28)/sum(periodCasePertussisUseKeep.shanghai(16:28));
periodCasePertussisUseKeep.shanghai_perc_model_mid = periodCasePertussisUseKeep.shanghai_perc;
periodCasePertussisUseKeep.shanghai_perc_model_lb = periodCasePertussisUseKeep.shanghai_perc;
periodCasePertussisUseKeep.shanghai_perc_model_ub = periodCasePertussisUseKeep.shanghai_perc;
periodCasePertussisUseKeep.shanghai_perc_model_mid = [ageDistrStudy1PercPrctile(:,1);ageDistrStudy2PercPrctile(:,1);ageDistrStudy3PercPrctile(:,1)];
periodCasePertussisUseKeep.shanghai_perc_model_lb = [ageDistrStudy1PercPrctile(:,2);ageDistrStudy2PercPrctile(:,2);ageDistrStudy3PercPrctile(:,2)];
periodCasePertussisUseKeep.shanghai_perc_model_ub = [ageDistrStudy1PercPrctile(:,3);ageDistrStudy2PercPrctile(:,3);ageDistrStudy3PercPrctile(:,3)];

figure7 = fig_period_rsv_by_age_groups_rev_2024(periodCasePertussisUseKeep);

% 5. Plot MRBP proportion
prcMonthlyAvgRho = prctile(monthlyAvgRho,[50,2.5,97.5],3);
[prcDataAvgRhoMRBP,prcDataAvgRhoMRBPCI] = binofit(allObsMutant(1:(end-1),1),allObsTest(1:(end-1),2));
[prcDataAvgRhoMT28,prcDataAvgRhoMT28CI] = binofit(allObsMutant(1:(end-1),2),allObsTest(1:(end-1),2));
% Monthly
figure8 = fig_MRBP(dateZero,allObsTest(1:(end-1),:),prcMonthlyAvgRho,prcDataAvgRhoMRBP,prcDataAvgRhoMRBPCI,prcDataAvgRhoMT28,prcDataAvgRhoMT28CI);
% Every three months (quarterly aggregated data, monthly model estimates)
figure9 = fig_MRBP_quarterly(dateZero, allObsTest(1:(end-1),:), allObsMutant(1:(end-1),:), prcMonthlyAvgRho);

% 6. Annual infection attack rates after adjusting for reporting
% Calculate yearly IAR for a custom age group X-Y
% Example: Calculate for age group 0-5 years
ageX = [0,1,2, 5,12,19,40,60];   % Lower bound of age group (years)
ageY = [1,2,5,11,18,39,59,100];   % Upper bound of age group (years)
for iiAge = 1:length(ageX)
    [~, yearlyIARprctile] = calcAgeGroupIAR(ageX(iiAge), ageY(iiAge), yearlyAgeSpecificIARRev, ageGroupLower, ageGroupUpper, totalPopulation);
    yearlyIARprctileRec(:,:,iiAge) = yearlyIARprctile*100;
end
% 2015-2019
disp(mean(yearlyIARprctileRec(2:6,:,:)));
% 2021-2022
disp(mean(yearlyIARprctileRec(8:9,:,:)));
% 2024
yearlyIARprctileRec(end,:,:)
disp(yearlyIARprctileRec(end,:,:)./mean(yearlyIARprctileRec(2:6,:,:)));

% Reporting rates
totalPopMatrix = repmat(totalPopulation,numRnd,1);
prctile(mean(mcEpsilonByAge(:,1:5),2),[50,2.5,97.5])
prctile(mean(mcEpsilonByAge(:,6:12),2),[50,2.5,97.5])

prctile(mean(mcEpsilonByAge(:,13:16),2),[50,2.5,97.5])

prctile(sum(...
    (mcEpsilonByAge(:,1:6).*(totalPopMatrix(:,1:6)./(repmat(sum(totalPopMatrix(:,1:6),2),1,6)))),2),[50,2.5,97.5])
prctile(sum(...
    (mcEpsilonByAge(:,7:12).*(totalPopMatrix(:,7:12)./(repmat(sum(totalPopMatrix(:,7:12),2),1,6)))),2),[50,2.5,97.5])
prctile(sum(...
    (mcEpsilonByAge(:,13:16).*(totalPopMatrix(:,13:16)./(repmat(sum(totalPopMatrix(:,13:16),2),1,4)))),2),[50,2.5,97.5])
prctile(sum(...
    (mcEpsilonByAge(:,17:25).*(totalPopMatrix(:,17:25)./(repmat(sum(totalPopMatrix(:,17:25),2),1,9)))),2),[50,2.5,97.5])
