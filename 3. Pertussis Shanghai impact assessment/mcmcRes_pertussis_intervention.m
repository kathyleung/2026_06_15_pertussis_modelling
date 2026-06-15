function out = mcmcRes_pertussis_intervention(x0,...
    monthlyPertussisCases,ageDistrPertussis,indicesPertussisAgeDistrAge,...
    seroprevData,~,indicesSeroAge,...
    dateCocirculation,allObsIncidence,allObsTest,~,...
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
    oVaxEffectiveness,oVaxCoverageBefore2025,oVaxCoverageAfter2025,dateChangeSchedule,oVaxCoverageBooster,...
    xiMaternalImmunity, sigmaExposure, gammaZeroPrimaryInfection,...
    totalPopulation, ageGroupDefRangeAll, muBirthRate,populationSizeTable,populationSizeTableRev,...
    phyContactMatr, conversationContactMatr,...
    dateZero,dateStart,cutoffDTwP,cutoffCOVID, numDays, numTimeSteps, dt,...
    covidStart)

% Parameters in Table 1 (to be estimated)
% Average duration of maternally derived immunity (days)
% xiMaternalImmunity = x0(1);
% Average duration of post-infection immunity (days)
% Proportion asymptomatic (<1 yr, 1-4 yr, 5-14 yr, and 15+ yr)
pAsym = [0,0,0,0];
% Relative reduction in infectiousness for asymptomatic infections
alphaReductionInfectiousness = 1;
% Probability of RSV transmission per physical contact
qTransmissPhysical = x0(1);
% Relative reduction in probability of RSV transmission per conversational contact compared to physical contact
qTransmissConversation = 1;
% Relative amplitude of transmission during peak
b1AmpTransmissPeak = x0(2);
% Seasonal shift in transmission
phiSeasonalShift = x0(3);
% Seasonal wavelength constant
psiSeasonalWavelength = x0(4);
% Seed
% Initial proportion (at t = 0) of people who are infected (i.e. in epidemiological compartments E, I or A) with RSV
iniInfectiousProp = x0(5);
% Initial proportion (at t = 0) of people who not-infected but are protected (in epidemiological compartment R) from RSV
iniRecoveredProp = x0(6);

% Probability that an RSV infection is reported (0-4 yr; 5-54 yr; 55+ yr)
expReport = [x0(7), x0(8)];
epsilonReport17 = x0(9);
epsilonReport18 = x0(10);
epsilonReport19 = x0(11);
epsilonReport20 = x0(12);
epsilonReport21 = x0(13);

% Seropositive probability of RSV infected S E I A
probSeropos = x0(14);

% Vaccine
oVaxDurationAP = x0(15);
oVaxDuration = [100*365.25,oVaxDurationAP];
covidReduction = x0(16:20);
covidEnd = x0(21:24);

% Fitness
relTransmiss = x0(25:26);
rho1 = x0(27:28);

numCocirculationDays = length(allObsIncidence);

% ===== OPTIMIZATION: Vectorized generation time distribution =====
genTimeDistrAVS = zeros(numCocirculationDays, length(relTransmiss));
% First time point uses ii-1=0 as lower bound
genTimeDistrAVS(1,:) = hypoExpCDF(sigmaExposure,gammaZeroPrimaryInfection,1.5) - hypoExpCDF(sigmaExposure,gammaZeroPrimaryInfection,0);
% Remaining time points
for ii = 2:numCocirculationDays
    cdfUpper = hypoExpCDF(sigmaExposure,gammaZeroPrimaryInfection,ii+0.5);
    cdfLower = hypoExpCDF(sigmaExposure,gammaZeroPrimaryInfection,ii-0.5);
    genTimeDistrAVS(ii,:) = cdfUpper - cdfLower;
end
genTimeDistrAVR = genTimeDistrAVS;

% COVID reduction
% Ensure unique sample points for interp1 by adding small offsets to avoid duplicates
covidXPoints = [dateStart+1, covidStart, covidEnd, dateStart+numDays];
covidYPoints = [1, covidReduction(1:(end-1)), 1, 1];
% Sort and remove duplicates (keep first occurrence's y-value)
[covidXPointsUnique, uniqueIdx] = unique(covidXPoints, 'stable');
covidYPointsUnique = covidYPoints(uniqueIdx);
% Sort in ascending order for interp1
[covidXPointsSorted, sortIdx] = sort(covidXPointsUnique);
covidYPointsSorted = covidYPointsUnique(sortIdx);
covidReductionArr = interp1(covidXPointsSorted, covidYPointsSorted, (dateStart+1):(dateStart+numDays), "linear");

% Fitness loglikelihood: set rho_d 
for iiCountry = 1:length(allObsIncidence(1,:))
    obsIncidence = allObsIncidence(:,iiCountry);
    % Relative transmissibility
    % Two time period
    % 1. MSBP and ptxp1-MRBP
    rho_d_1 = zeros(length(dateCocirculation(1):(dateCocirculation(2)-1)),1);
    for ii = 1:length(dateCocirculation(1):(dateCocirculation(2)-1))
        if ii == 1
            rho_d_1(ii,1) = rho1(1);
        else
            for jj = 1:length(relTransmiss(1))
                XAVR_1 = relTransmiss(jj)*(flip(genTimeDistrAVR(1:(ii-1),jj))'*(obsIncidence(1:(ii-1),1).*rho_d_1(1:(ii-1),1)));
            end
            XAVS_1 = flip(genTimeDistrAVS(1:(ii-1),1))'*(obsIncidence(1:(ii-1),:).*(1-sum(rho_d_1(1:(ii-1),:),2)));
            rho_d_1(ii,:) = XAVR_1/(sum(XAVR_1,2) + XAVS_1);
        end
    end
 
    % 2. MSBP and ptxp3-MRBP
    rho_d_2 = zeros(length(length(dateCocirculation(1):dateCocirculation(2)):length(allObsIncidence)),1);
    obsIncidenceRev = obsIncidence(length(dateCocirculation(1):dateCocirculation(2)):length(allObsIncidence),1);
    for ii = 1:length(length(dateCocirculation(1):dateCocirculation(2)):length(allObsIncidence))
        if ii == 1
            rho_d_2(ii,1) = rho1(2);
        else
            for jj = (length(relTransmiss(1))+1):length(relTransmiss)
                XAVR_2 = relTransmiss(jj)*(flip(genTimeDistrAVR(1:(ii-1),jj))'*(obsIncidenceRev(1:(ii-1),:).*rho_d_2(1:(ii-1),1)));
            end
            XAVS_2 = flip(genTimeDistrAVS(1:(ii-1),1))'*(obsIncidenceRev(1:(ii-1),:).*(1-sum(rho_d_2(1:(ii-1),:),2)));
            rho_d_2(ii,:) = XAVR_2/(sum(XAVR_2,2) + XAVS_2);
        end
    end
    rho_d_temp = [rho_d_1;rho_d_2];
    rho_d = zeros(length(rho_d_temp),2);
    rho_d(1:length(rho_d_1),1) = rho_d_1;
    rho_d((length(rho_d_1)+1):end,2) = rho_d_2;

    % Monthly likelihood
    obsArr = 1+allObsTest(:,1)-allObsTest(1,1);
    sumTest = zeros(length(obsArr)-1,1);
    sumRes = zeros(length(obsArr)-1,length(relTransmiss));
    for jj = 1:(length(obsArr)-1)
        sumTest(jj,1) = sum(obsIncidence(obsArr(jj):(obsArr(jj+1)-1),1));
        for kk = 1:length(relTransmiss)
            sumRes(jj,kk) = obsIncidence(obsArr(jj):(obsArr(jj+1)-1),1)'*(rho_d(obsArr(jj):(obsArr(jj+1)-1),kk));
        end
    end
end

rho_d_keep = [(min(allObsTest(:,1)):max(allObsTest(:,1)))',rho_d];
rho_d_find = [covidEnd(1:(end-1))',interp1(rho_d_keep(:,1),rho_d_keep(:,2),covidEnd(1:(end-1))',"linear"),interp1(rho_d_keep(:,1),rho_d_keep(:,3),covidEnd(1:(end-1))',"linear")];

if any(isnan(rho_d_find(:,3)))
    rho_d_find(:,3) = 1;
end

outSEIR_intervention = age_SEIR_pertussis_intervention_impact_mex(...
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
    oVaxCoverageBefore2025,oVaxCoverageAfter2025,dateChangeSchedule,oVaxCoverageBooster,...
    oVaxEffectiveness,oVaxDuration,...
    totalPopulation,ageGroupDefRangeAll,muBirthRate,populationSizeTable,populationSizeTableRev,...
    phyContactMatr,conversationContactMatr,...
    iniInfectiousProp, iniRecoveredProp,...
    dateZero,dateStart,cutoffDTwP,numDays,numTimeSteps,dt,...
    dateCocirculation, covidStart, covidEnd,...
    xiMaternalImmunity,sigmaExposure,...
    gammaZeroPrimaryInfection,...
    pAsym,alphaReductionInfectiousness,...
    qTransmissPhysical,qTransmissConversation,...
    b1AmpTransmissPeak,phiSeasonalShift,psiSeasonalWavelength,probSeropos,covidReductionArr,relTransmiss,rho1,rho_d_find);

numAgeGroups = length(totalPopulation);

% Reporting rates
epsilonReportArr = exp(expReport(1)+expReport(2)*ageGroupDefRangeAll(1:(find(ageGroupDefRangeAll==2)-1)));
epsilonByAge = [...
    epsilonReportArr,...
    interp1([2,3,7],[epsilonReportArr(end),epsilonReport17,epsilonReport18],ageGroupDefRangeAll(ageGroupDefRangeAll>2&ageGroupDefRangeAll<=7),"linear"),...
    interp1([7,13],[epsilonReport18,epsilonReport19],ageGroupDefRangeAll(ageGroupDefRangeAll>7&ageGroupDefRangeAll<=13),"linear"),...
    interp1([13,18],[epsilonReport19,epsilonReport20],ageGroupDefRangeAll(ageGroupDefRangeAll>13&ageGroupDefRangeAll<=18),"linear"),...
    interp1([18,59],[epsilonReport20,epsilonReport21],ageGroupDefRangeAll(ageGroupDefRangeAll>18&ageGroupDefRangeAll<=59),"linear"),...
    repmat(epsilonReport21,1,length(find(ageGroupDefRangeAll>59)))];

% Daily incidence
% ===== OPTIMIZATION: Vectorized daily incidence calculation =====
numTimeStepsPerDay = round(1/dt);
dayIndices = reshape(1:numTimeSteps, numTimeStepsPerDay, numDays)';

% Sum stateZ over age groups
stateZ_MSBP = sum(outSEIR_intervention.stateZ(:,:,1), 2);  
stateZ_MRBP = sum(outSEIR_intervention.stateZ(:,:,2), 2); 
dailyIncidence_MSBP = zeros(numDays, 1);
dailyIncidence_MRBP = zeros(numDays, 1);
for iiDay = 1:numDays
    dailyIncidence_MSBP(iiDay,:) = sum(stateZ_MSBP(dayIndices(iiDay,:),:), 1);
    dailyIncidence_MRBP(iiDay,:) = sum(stateZ_MRBP(dayIndices(iiDay,:),:), 1);
end

% Fitness loglikelihood
for iiCountry = 1:length(allObsIncidence(1,:))
    % Relative transmissibility
    % Two time period
    % 1. MSBP and ptxp1-MRBP    
    XAVR_1 = dailyIncidence_MRBP(dateCocirculation(1):(dateCocirculation(2)-1));
    XAVS_1 = dailyIncidence_MSBP(dateCocirculation(1):(dateCocirculation(2)-1));
    rho_d_1 = XAVR_1./(XAVR_1+XAVS_1);
 
    % 2. MSBP and ptxp3-MRBP
    XAVR_2 = dailyIncidence_MRBP(dateCocirculation(2):end);
    XAVS_2 = dailyIncidence_MSBP(dateCocirculation(2):end);
    rho_d_2 = XAVR_2./(XAVR_2+XAVS_2);
    
    rho_d_temp = [rho_d_1;rho_d_2];
    rho_d = zeros(length(rho_d_temp),2);
    rho_d(1:length(rho_d_1),1) = rho_d_1;
    rho_d((length(rho_d_1)+1):end,2) = rho_d_2;

    % Monthly likelihood
    obsArr = 1+allObsTest(:,1)-allObsTest(1,1);
    sumTest = zeros(length(obsArr)-1,1);
    sumRes = zeros(length(obsArr)-1,length(relTransmiss));
    for jj = 1:(length(obsArr)-1)
        sumTest(jj,1) = sum(obsIncidence(obsArr(jj):(obsArr(jj+1)-1),1));
        for kk = 1:length(relTransmiss)
            sumRes(jj,kk) = obsIncidence(obsArr(jj):(obsArr(jj+1)-1),1)'*(rho_d(obsArr(jj):(obsArr(jj+1)-1),kk));
        end
    end
    monthlyAvgRho = sumRes./repmat(sumTest,1,length(sumRes(1,:)));
    tempMonthlyAvgRho = [1-sum(monthlyAvgRho,2),monthlyAvgRho];
    tempMonthlyAvgRho(tempMonthlyAvgRho<=0) = 1e-7;
    tempMonthlyAvgRho(tempMonthlyAvgRho>=1) = 1-1e-7;
end

% Daily incidence
dayIndices = reshape(1:numTimeSteps, [], numDays)';
dailyAgeSpecificIncidence_intervention = zeros(numDays, numAgeGroups,2);
dailyAgeSpecificIncidence_intervention_population = zeros(numDays, numAgeGroups,2);
for iiDay = 1:numDays
    dailyAgeSpecificIncidence_intervention(iiDay,:,:) = sum(outSEIR_intervention.stateZ(dayIndices(iiDay,:),:,:), 1);
    dailyAgeSpecificIncidence_intervention_population(iiDay,:,:) = sum(outSEIR_intervention.inc_rate(dayIndices(iiDay,:),:,:), 1);
end

% Likelihood for monthly lab
monthlyPertussisUse = monthlyPertussisCases(monthlyPertussisCases.month_end<=cutoffCOVID,:);
monthlyIncidence = zeros(length(monthlyPertussisUse.month_start),numAgeGroups);
% Pre-compute these indices once at the beginning
indicesForMonthly = cell(length(monthlyPertussisUse.month_start), 1);
for iiMonth = 1:length(monthlyPertussisUse.month_start)
    indicesForMonthly{iiMonth} = (monthlyPertussisUse.month_start(iiMonth)/dt+1):(monthlyPertussisUse.month_end(iiMonth)/dt);
end
for iiMonth = 1:length(monthlyPertussisUse.month_start)
    monthlyIncidence(iiMonth,:) = sum(sum(outSEIR_intervention.stateZ(indicesForMonthly{iiMonth},:,:),1),3);
end

monthlyReportPre = monthlyIncidence.*repmat(epsilonByAge,length(monthlyPertussisUse.month_start),1);
monthlyReportPre(monthlyPertussisUse.month_start>covidEnd(end-1),:) = covidReduction(end)*monthlyReportPre(monthlyPertussisUse.month_start>covidEnd(end-1),:);
monthlyReport = sum(monthlyReportPre,2);

% Find indices for monthly pertussis data
periodCasePertussisUse = ageDistrPertussis(ageDistrPertussis.year_end_rev<cutoffCOVID,:);
ageDefPeriodPertussis = unique([periodCasePertussisUse.age_start;periodCasePertussisUse.age_end]);
[~, indicesMonthlyPertussis] = ismember(ageDefPeriodPertussis(ageDefPeriodPertussis~=0), ageGroupDefRangeAll);
indicesMonthlyPertussis = indicesMonthlyPertussis(indicesMonthlyPertussis~=1);
indicesMonthlyPertussis(indicesMonthlyPertussis>=length(ageGroupDefRangeAll)) = length(ageGroupDefRangeAll)-1;
% Find indices for yearly pertussis data
monthlyReportByAge = zeros(length(monthlyReportPre(:,1)),length(indicesMonthlyPertussis(:,1)));
dailyAgeSpecificIncidenceGroup = zeros(length(dailyAgeSpecificIncidence_intervention(:,1)),length(indicesMonthlyPertussis(:,1)));
populationAgeGroup = zeros(1,length(indicesMonthlyPertussis(:,1)));
for iiRec = 1:length(indicesMonthlyPertussis)
    if iiRec == 1
        monthlyReportByAge(:,iiRec) = sum(monthlyReportPre(:,1:indicesMonthlyPertussis(iiRec)),2);
        dailyAgeSpecificIncidenceGroup(:,iiRec) = sum(dailyAgeSpecificIncidence_intervention(:,1:indicesMonthlyPertussis(iiRec)),2);
        populationAgeGroup(:,iiRec) = sum(totalPopulation(1:indicesMonthlyPertussis(iiRec)),2);
    else
        monthlyReportByAge(:,iiRec) = sum(monthlyReportPre(:,(indicesMonthlyPertussis(iiRec-1)+1):indicesMonthlyPertussis(iiRec)),2);
        dailyAgeSpecificIncidenceGroup(:,iiRec) = sum(dailyAgeSpecificIncidence_intervention(:,(indicesMonthlyPertussis(iiRec-1)+1):indicesMonthlyPertussis(iiRec)),2);
        populationAgeGroup(:,iiRec) = sum(totalPopulation((indicesMonthlyPertussis(iiRec-1)+1):indicesMonthlyPertussis(iiRec)),2);
    end
end

% Likelihood for pertussis age distribution
periodCasePertussisUse = ageDistrPertussis(ageDistrPertussis.year_end_rev<=cutoffCOVID,:);
indicesPertussisAgeDistrAgeUse = indicesPertussisAgeDistrAge(ageDistrPertussis.year_end_rev<=cutoffCOVID,:);
yearlyAgeSpecificIncidence = zeros(length(periodCasePertussisUse.year_start),numAgeGroups);
for iiYear = 1:length(periodCasePertussisUse.year_start)
    yearlyAgeSpecificIncidence(iiYear,:) = sum(sum(outSEIR_intervention.stateZ((periodCasePertussisUse.year_start_rev(iiYear)/dt):(periodCasePertussisUse.year_end_rev(iiYear)/dt),:,:),1),3);
end
yearlyReport = yearlyAgeSpecificIncidence.*repmat(epsilonByAge,length(periodCasePertussisUse.year_start),1);
% Find indices for yearly pertussis data
yearlyReportByAge = zeros(length(yearlyReport(:,1)),1);
for iiRec = 1:length(indicesPertussisAgeDistrAgeUse(:,1))
    yearlyReportByAge(iiRec,1) = sum(yearlyReport(iiRec,...
        indicesPertussisAgeDistrAgeUse(iiRec,indicesPertussisAgeDistrAgeUse(iiRec,:)>0)),2);
end
yearlyReportByAge(yearlyReportByAge==0|isnan(yearlyReportByAge)) = 1e-9;

% Three study
rec1 = sum(periodCasePertussisUse.shanghai(1:7))*(yearlyReportByAge(1:7)/sum(yearlyReportByAge(1:7)));
rec2 = sum(periodCasePertussisUse.shanghai(8:15))*(yearlyReportByAge(8:15)/sum(yearlyReportByAge(8:15)));
rec3 = sum(periodCasePertussisUse.shanghai(16:36))*(yearlyReportByAge(16:36)/sum(yearlyReportByAge(16:36)));
periodCaseModelByAge = [rec1;rec2;rec3];

% Likelihood for pertussis serology
seroTotalPopulation = (...
    outSEIR_intervention.stateM +...
    outSEIR_intervention.stateS0 + ...
    outSEIR_intervention.stateE0 + ...
    outSEIR_intervention.stateI0 + ...
    outSEIR_intervention.stateA0 + ...
    outSEIR_intervention.stateR0 + ...
    outSEIR_intervention.stateVmab1 +...
    outSEIR_intervention.stateVmab2 +...
    outSEIR_intervention.stateVmvax1 +...
    outSEIR_intervention.stateVmvax2 +...
    outSEIR_intervention.stateVpvax01DTwp +...
    outSEIR_intervention.stateVpvax02DTwp +...
    outSEIR_intervention.stateVpvax01DTap +...
    outSEIR_intervention.stateVpvax02DTap);
allStateR = (...
    probSeropos*outSEIR_intervention.stateM +...
    0*outSEIR_intervention.stateS0 + ...
    0*outSEIR_intervention.stateE0 + ...
    0*outSEIR_intervention.stateI0 + ...
    0*outSEIR_intervention.stateA0 + ...
    probSeropos*outSEIR_intervention.stateR0 + ...
    probSeropos*outSEIR_intervention.stateVmab1 +...
    probSeropos*outSEIR_intervention.stateVmab2 +...
    probSeropos*outSEIR_intervention.stateVmvax1 +...
    probSeropos*outSEIR_intervention.stateVmvax2 +...
    probSeropos*outSEIR_intervention.stateVpvax01DTwp +...
    probSeropos*outSEIR_intervention.stateVpvax02DTwp +...
    probSeropos*outSEIR_intervention.stateVpvax01DTap +...
    probSeropos*outSEIR_intervention.stateVpvax02DTap);

% Seroprevalence pertussis
allStateRMeta = zeros(length(indicesSeroAge(:,1)),1);
for iiSero = 1:length(indicesSeroAge(:,1))
    allStateRMeta(iiSero,1) = sum(sum(sum(allStateR(seroprevData.year_start_rev(iiSero):seroprevData.year_end_rev(iiSero),indicesSeroAge(iiSero,indicesSeroAge(iiSero,:)>0,:)),2)),3)/...
        sum(sum(sum(seroTotalPopulation(seroprevData.year_start_rev(iiSero):seroprevData.year_end_rev(iiSero),indicesSeroAge(iiSero,indicesSeroAge(iiSero,:)>0,:)),2)),3);
end
allStateRMetaUse = allStateRMeta;
allStateRMetaUse(allStateRMetaUse>1) = 1-1e-6;

% Output struct
out = struct();
out.outSEIR_intervention = outSEIR_intervention;
out.dailyAgeSpecificIncidence_intervention = dailyAgeSpecificIncidence_intervention;
out.dailyAgeSpecificIncidence_intervention_population = dailyAgeSpecificIncidence_intervention_population;
out.dailyAgeSpecificIncidenceGroup = dailyAgeSpecificIncidenceGroup;
out.populationAgeGroup = populationAgeGroup;
out.monthlyReport = monthlyReport;
out.monthlyReportByAge = monthlyReportByAge;
out.allStateRMetaUse = allStateRMetaUse;
out.epsilonByAge = epsilonByAge;
out.periodCaseModelByAge = periodCaseModelByAge;
out.monthlyAvgRho = tempMonthlyAvgRho;

end