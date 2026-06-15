function [...
    stateM,...
    stateS0,...
    stateE0,...
    stateI0,...
    stateA0,...
    stateR0,...
    stateVmab1,stateVmab2,stateVmvax1,stateVmvax2,...
    stateVpvax01DTwp,stateVpvax02DTwp,...
    stateVpvax01DTap,stateVpvax02DTap,...
    pAsym_arr] = ...
    age_SEIR_initial_conditions_intervention(...
    stateM,...
    stateS0,...
    stateE0,...
    stateI0,...
    stateA0,...
    stateR0,...
    stateVmab1,stateVmab2,stateVmvax1,stateVmvax2,...
    stateVpvax01DTwp,stateVpvax02DTwp,...
    stateVpvax01DTap,stateVpvax02DTap,...
    totalPopulation, ageGroupDefRangeAll,...
    iniInfectiousL1, iniRecoveredL2,...
    xiMaternalImmunity, sigmaExposure,...
    gammaZeroPrimaryInfection,...
    pAsym,...
    mAbCoverage,mVaxCoverage,oVaxCoverage)

numAgeGroups = length(ageGroupDefRangeAll)-1;

% Precompute pa_xi, pa0, pa1, pa2, pa3 for each age group
pa_xi_a = zeros(1, numAgeGroups);
pa0 = zeros(1, numAgeGroups);
pAsym_arr = zeros(1, numAgeGroups);

for iiAge = 1:numAgeGroups
    lower = ageGroupDefRangeAll(iiAge);
    upper = ageGroupDefRangeAll(iiAge+1);
    length_a = upper - lower;

    % Compute pa_xi (proportion with maternal protection)
    numerator = exp(-365 * xiMaternalImmunity * lower) - exp(-365 * xiMaternalImmunity * upper);
    pa_xi_a(iiAge) = numerator / (365 * xiMaternalImmunity * length_a);

    % Poisson integration by parts, summarized
    pa0(iiAge) = 1;
end

% Assign initial conditions to state variables
for iiAge = 1:numAgeGroups
    Na = totalPopulation(iiAge);
    lower = ageGroupDefRangeAll(iiAge);

    % Determine pAsym index based on age group
    if lower < 1
        pa_idx = 1;
    elseif lower >= 1 && lower < 5
        pa_idx = 2;
    elseif lower >= 5 && lower < 15
        pa_idx = 3;
    else
        pa_idx = 4;
    end

    % Get current parameters for age group a
    pa_xi = pa_xi_a(iiAge);
    % current_pa = [pa0(iiAge), pa1(iiAge), pa2(iiAge), pa3(iiAge)];

    % Initial conditions for each exposure level (i=0 to 3)
    current_pa = pa0(iiAge);
    non_infected = (1 - iniInfectiousL1(iiAge));
    susceptible_non_infected = (1 - iniRecoveredL2(iiAge)) * non_infected;
    infected = iniInfectiousL1(iiAge);
    gamma_i = gammaZeroPrimaryInfection;


    % Compute values
    recovery_prob = gamma_i / (sigmaExposure + gamma_i);
    S_val = Na * (1 - pa_xi) * current_pa * (1-oVaxCoverage(iiAge)) * susceptible_non_infected;
    E_val = Na * (1 - pa_xi) * current_pa * (1-oVaxCoverage(iiAge)) * (sigmaExposure / (sigmaExposure + gamma_i)) * infected;
    A_val = Na * (1 - pa_xi) * current_pa * (1-oVaxCoverage(iiAge)) * recovery_prob * pAsym(pa_idx) * infected;
    I_val = Na * (1 - pa_xi) * current_pa * (1-oVaxCoverage(iiAge)) * recovery_prob * (1 - pAsym(pa_idx)) * infected;
    R_val = Na * (1 - pa_xi) * current_pa * (1-oVaxCoverage(iiAge)) * iniRecoveredL2(iiAge) * non_infected;

    % S0 and Vpvax0: shared susceptible to both strains, split evenly for bookkeeping
    stateS0(1,iiAge,:) = S_val/2;
    stateVpvax01DTwp(1,iiAge,:) = (Na * (1 - pa_xi) * current_pa * oVaxCoverage(iiAge)/2)/2;
    stateVpvax02DTwp(1,iiAge,:) = (Na * (1 - pa_xi) * current_pa * oVaxCoverage(iiAge)/2)/2;
    stateVpvax01DTap(1,iiAge,:) = (0 * Na * (1 - pa_xi) * current_pa * oVaxCoverage(iiAge)/2)/2;
    stateVpvax02DTap(1,iiAge,:) = (0 * Na * (1 - pa_xi) * current_pa * oVaxCoverage(iiAge)/2)/2;
    % E0, I0, A0, R0: strain-specific, initially all in strain 1 (MSBP)
    stateE0(1,iiAge,1) = E_val;
    stateE0(1,iiAge,2) = 0;
    stateA0(1,iiAge,1) = A_val;
    stateA0(1,iiAge,2) = 0;
    stateI0(1,iiAge,1) = I_val;
    stateI0(1,iiAge,2) = 0;
    stateR0(1,iiAge,1) = R_val;
    stateR0(1,iiAge,2) = 0;

    % Additional initial conditions
    % M, Vmab, Vmvax: maternal protection compartments, shared across strains
    % Split evenly for bookkeeping (individuals are protected from both strains)
    stateM(1,iiAge,:) = (Na * pa_xi * (1-mAbCoverage(iiAge)-mVaxCoverage(iiAge)))/2;
    stateVmab1(1,iiAge,:) = (Na * pa_xi * mAbCoverage(iiAge)/2)/2;
    stateVmab2(1,iiAge,:) = (Na * pa_xi * mAbCoverage(iiAge)/2)/2;
    stateVmvax1(1,iiAge,:) = (Na * pa_xi * mVaxCoverage(iiAge)/2)/2;
    stateVmvax2(1,iiAge,:) = (Na * pa_xi * mVaxCoverage(iiAge)/2)/2;
    
    pAsym_arr(iiAge) = pAsym(pa_idx);

end

end