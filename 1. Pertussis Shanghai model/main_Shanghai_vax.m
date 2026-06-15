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
    days(datetime('2024-01-10','Format','yyyy-MM-dd')-dateZero),...
    days(datetime('2024-05-31','Format','yyyy-MM-dd')-dateZero)];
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

% 2. Parameters
% Parameters in Table 1 (to be estimated)
% Average duration of maternally derived immunity (days)
xiMaternalImmunity = 1/60;
% Average duration of post-infection immunity (days)
% omegaInfectionImmunity = 1/(28*365);
% Average duration of exposure (days)
sigmaExposure = 1/8;
% Average duration of primary infection (days)
gammaZeroPrimaryInfection = 1/14;
% Proportion asymptomatic (<1 yr, 1-4 yr, 5-14 yr, and 15+ yr)
pAsym = [0, 0, 0, 0];
% Relative reduction in infectiousness for asymptomatic infections
alphaReductionInfectiousness = 1;
% Probability of RSV transmission per physical contact
qTransmissPhysical = 0.0058;
% Relative reduction in probability of RSV transmission per conversational contact compared to physical contact
% qTransmissConversation = 1;
% Relative amplitude of transmission during peak
b1AmpTransmissPeak = 1;
% Seasonal shift in transmission
phiSeasonalShift = 0.5;
% Seasonal wavelength constant
psiSeasonalWavelength = 0.38;
% Seed
% Initial proportion (at t = 0) of people who are infected (i.e. in epidemiological compartments E, I or A) with RSV
iniInfectiousProp = 1e-6;
% Initial proportion (at t = 0) of people who not-infected but are protected (in epidemiological compartment R) from RSV
iniRecoveredProp = 1e-6;

% Probability that an RSV infection is reported (0-23 months; 2-4 yrs; 5-14 yrs; 15-54 yrs; 56-74 yr; 75 or above)
expReport = [-4.5, -0.633];
epsilonReport17 = 4.5*10^-3;
epsilonReport18 = 3.5*10^-3;
epsilonReport19 = 2.5*10^-3;
epsilonReport20 = 2.5*10^-3;
epsilonReport21 = 2.5*10^-3;

% Seropositive probability of RSV infected S E I A individuals 
probSeropos = 0.1;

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
% oVaxCoverage = [0, 0.95/4*1, repmat(0.95/4*2,1,10), 0.95/4*3, 0.95*ones(1,12)];
oVaxCoverage = [0, 0, ...
    0.95/4*1, 0.95/4*2, 0.95/4*3, ...
    repmat(0.95/4*3,1,8), 0.95*ones(1,12)];
% oVaxEffectiveness = 0.872;
oVaxEffectiveness = 0.90;
oVaxDuration = 4.2*365.25;
% COVID effect
covidReduction = [0.17,0.20,0.15,0.25,3.45];

% Initial proportion of strains
relTransmiss = [1,1.1];
rho_1 = [0.001,0.0001];

% Likelihood
x0 = [...
    qTransmissPhysical,...
    b1AmpTransmissPeak,phiSeasonalShift,psiSeasonalWavelength,...
    iniInfectiousProp, iniRecoveredProp,...
    expReport, epsilonReport17,epsilonReport18,epsilonReport19,epsilonReport20,epsilonReport21,...
    probSeropos,...
    oVaxDuration,...
    covidReduction,...
    covidEnd,...
    relTransmiss,rho_1];

% MLE
% Lower and upper bound
x0LowerBound = [...
    1e-9,...
    1e-9, 1e-9, 1e-9,...
    1e-9, 1e-9,...
    -10, -10,...
    1e-9, 1e-9, 1e-9, 1e-9, 1e-9,...
    1e-9,...
    1*365.25,...
    0,0,0,0,0,...
    covidStart,covidStart,covidStart,covidStart,...
    0, 0, 0, 0];

x0UpperBound = [...
    1,...
    200, 1, 20,...
    1, 1,...
    0, 0,...
    1, 1, 1, 1, 1,...
    1,...
    100*365.25,...
    1,1,1,1,5000,...
    cutoffCOVID,cutoffCOVID,cutoffCOVID,cutoffCOVID,...
    10, 10, 1, 1];

% MLE
dirFolder = 'mcmc_result';
if ~(exist(dirFolder,'dir')==7)
    mkdir(dirFolder);
end
% Point estimates from fmincon
redeffun = @(x)negTotalLogLikelihood(x,...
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
options = optimoptions(@fmincon,'Display','iter','MaxFunEvals',30000);

negA = zeros(3,length(x0));
negB = zeros(3,1);

negA(1,21:22) = [1,-1];
negA(2,22:23) = [1,-1];
negA(3,23:24) = [1,-1];

if exist(strcat('mcmc_result/',countryText,'_mcmc_res.csv'),'file') == 2
    mcmcRes = readmatrix(strcat('mcmc_result/',countryText,'_mcmc_res.csv'));
    mcmcRes = mcmcRes(mcmcRes(:,1)~=0,:);
    x0 = mcmcRes(end,:);
    xfmin = fmincon(redeffun,x0,negA,negB,[],[],x0LowerBound,x0UpperBound,[],options);
    write_matrix_new(xfmin,strcat('mcmc_result/',countryText,'_mle.csv'),'w',',','dec');
else
    if exist(strcat('mcmc_result/',countryText,'_mle.csv'),'file') == 2
        temp = readmatrix(strcat('mcmc_result/',countryText,'_mle.csv'));
        x0(1:length(temp)) = temp;
        xfmin = fmincon(redeffun,x0,negA,negB,[],[],x0LowerBound,x0UpperBound,[],options);
        write_matrix_new(xfmin,strcat('mcmc_result/',countryText,'_mle.csv'),'w',',','dec');
    else
        xfmin = fmincon(redeffun,x0,negA,negB,[],[],x0LowerBound,x0UpperBound,[],options);
        write_matrix_new(xfmin,strcat('mcmc_result/',countryText,'_mle.csv'),'w',',','dec');
    end
end

disp(['MLE neg log likelihood: ',num2str(negTotalLogLikelihood(...
    xfmin,...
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
    covidStart))]); 

% MCMC
mcSteps = 50000;
if exist(strcat('mcmc_result/',countryText,'_parameter_step.csv'),'file') == 2
    stepSize = readmatrix(strcat('mcmc_result/',countryText,'_parameter_step.csv'));
else
    stepSize = abs(0.05*xfmin);
end

blockUpdateGroup = [
    1,2;
    3,4;
    5,6;
    7,8;
    9,9;
    10,10;
    11,11;
    12,12;
    13,13;
    14,14;
    15,15;
    16,24;
    25,28];

out = mcmcParallelBlock(countryText,mcSteps,...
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
    covidStart,...
    xfmin,stepSize,x0LowerBound,x0UpperBound,blockUpdateGroup);


