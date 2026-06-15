function out = logPriorDistribution(params)
    % Parameters are assumed to be in the order:
    % 1. xi (maternal immunity rate)
    % 2. omega (post-infection immunity rate)
    % 3. sigma (exposure rate)
    % 4. gamma0 (primary infection rate)
    % 5. g1 (Weibull shape=34.224, scale=0.879)
    % 6. g2 (Lognormal mu=-0.561, sigma=0.163)
    % 7. delta1 (Beta(35.583, 11.417))
    % 8. delta2 (Beta(22.829, 3.171))
    % 9. delta3 (Beta(6.117, 12.882))
    % 10. pAsym<1 (Beta(3.003, 29.997))
    % 11. pAsym1-4 (Beta(8.996, 43.004))
    % 12. pAsym5-14 (Beta(38.033, 34.967))
    % 13. pAsym15+ (Beta(35.955, 11.045))
    % 14. alpha (Uniform(0,1))
    % 15. q_p (Uniform(0,1))
    % 16. q_c (Uniform(0,1))
    % 17. b1 (Uniform(0,5))
    % 18. phi (Uniform(0,1))
    % 19. psi (Uniform(0,1))
    % 20. l1 (Uniform(0,1))
    % 21. l2 (Uniform(0,1))

    % % Probability that an RSV infection is reported (0-4 yr; 5-54 yr; 55+ yr)
    % expReport = [x0(22), x0(23)];
    % epsilonReport17 = x0(24);
    % epsilonReport18 = x0(25);
    % epsilonReport19 = x0(26);
    % epsilonReport20 = x0(27);
    % epsilonReport21 = x0(28);
    % 
    % % Seropositive probability of RSV infected S E I A
    % probSeropos = x0(29);
    % 
    % % Vaccine
    % oVaxEffectiveness = x0(30);
    % oVaxDuration = x0(31:32);
    % covidReduction = x0(33:end);

    log_prior = zeros(1,28);
    
    % % 1. xi: D_maternal = 1/xi ~ Uniform(14, 365)
    % % 2-3 months
    % xiMaternalImmunity = params(1);
    % if xiMaternalImmunity <= 0
    %     log_p = -1e9;
    % else
    %     D_maternal = 1 / xiMaternalImmunity;
    %     log_p = log(normpdf(D_maternal, 90, 2*365.2));
    %     if isinf(log_p) && log_p < 0
    %         log_p = -1e9;
    %     else
    %         log_p = log_p - 2*log(xiMaternalImmunity);
    %     end
    % end
    % log_prior(1) = log_p;

    % % 2. omega: D_immunity = 1/omega 
    % % 5-80 years
    % omegaInfectionImmunity = params(1);
    % if omegaInfectionImmunity <= 0
    %     log_p = -1e9;
    % else
    %     D_immunity = 1 / omegaInfectionImmunity;
    %     if D_immunity < 0*365.25 || D_immunity > 1000*365.25
    %         log_p = -1e9;
    %     else
    %         log_p = 0;
    %     end
    % end
    % log_prior(1) = log_p;

    % % 3. sigma: D_exposure = 1/sigma
    % % 7-10 days
    % sigmaExposure = params(3);
    % if sigmaExposure <= 0
    %     log_p = -1e9;
    % else
    %     D_exposure = 1 / sigmaExposure;
    %     log_p = log(gampdf(D_exposure, 3.5, 2));
    %     if isinf(log_p) && log_p < 0
    %         log_p = -1e9; 
    %     else
    %         log_p =  log_p - 2*log(sigmaExposure);
    %     end
    % end
    % log_prior(3) = log_p;

    % % 4. gamma0: D_primary = 1/gamma0 
    % % Onset - 3 weeks
    % gammaZeroPrimaryInfection = params(4);
    % if gammaZeroPrimaryInfection <= 0
    %     log_p = -1e9;
    % else
    %     D_primary = 1 / gammaZeroPrimaryInfection;
    %     log_p = log(gampdf(D_primary, 14, 2)); % scale, shape in MATLAB
    %     if isinf(log_p) && log_p < 0
    %         log_p = -1e9;
    %     else
    %         log_p = log_p - 2*log(gammaZeroPrimaryInfection);
    %     end
    % end
    % log_prior(4) = log_p;
    % 

    % % 5. g1 ~ Weibull(shape = 34.224, scale = 0.879)
    % g1ReductionInfectiousDuration = params(2);
    % if g1ReductionInfectiousDuration <= 0
    %     log_p = -1e9;
    % else
    %     log_p = log(wblpdf(g1ReductionInfectiousDuration, 0.879, 34.224)); % scale, shape
    %     if isinf(log_p) && log_p < 0
    %         log_p = -1e9; 
    %     end
    % end
    % log_prior(2) = log_p;

    % % 6. g2 ~ Lognormal(mu=-0.561, sigma=0.163)
    % g2ReductionInfectiousDuration = params(3);
    % if g2ReductionInfectiousDuration <= 0
    %     log_p = -1e9; 
    % else
    %     log_p = log(lognpdf(g2ReductionInfectiousDuration, -0.561, 0.163));
    %     if isinf(log_p) && log_p < 0
    %         log_p = -1e9; 
    %     end
    % end
    % log_prior(3) = log_p;
    
    % % Parameter 7-13. Beta distributed parameters
    % % delta1RelSuscep
    % % delta2RelSuscep
    % % delta3RelSuscep
    % % pAsym
    % beta_params = [
    %     35.583, 11.417;    % delta1
    %     22.829, 3.171;     % delta2
    %     6.117, 12.882;     % delta3
    %     3.003, 29.997;     % pAsym<1
    %     8.996, 43.004;     % pAsym1-4
    %     38.033, 34.967;    % pAsym5-14
    %     35.955, 11.045     % pAsym15+
    % ];
    % for iiBeta = 1:4
    %     val = params(iiBeta);
    %     if val < 0 || val > 1
    %         log_prior = -1e9; 
    %     end
    %     a = beta_params(iiBeta, 1);
    %     b = beta_params(iiBeta, 2);
    %     log_prior(iiBeta) = log(betapdf(val, a, b));
    % end
    
    % Parameter 14-16. Uniform(0,1) parameters
    % alphaReductionInfectiousness
    % qTransmissPhysical
    % qTransmissConversation
    for iiUniform = 1
        val = params(iiUniform);
        if val < 0 || val > 1
            log_prior(iiUniform) = -1e9;
        else
            log_prior(iiUniform) = 0;
        end
    end

    % val = params(6);
    % if val < 0 || val > 1
    %     log_prior(15) = -1e9;
    % else
    %     log_prior(12) = log(normpdf(0.1,0.1));
    % end

    % 17. b1AmpTransmissPeak - uniform distribution
    val = params(2);
    if val < 0 || val > 5
        log_prior(14) = -1e9;
    else
        log_prior(14) = log(1/5);
    end

    % Parameter 18-21. Uniform(0,1) parameters
    % phiSeasonalShift
    % psiSeasonalWavelength
    % iniInfectiousProp
    % iniRecoveredProp
    for iiUniform = 3:6
        val = params(iiUniform);
        if val < 0 || val > 1
            log_prior(iiUniform)  = -1e9;
        else
            log_prior(iiUniform)  = 0;
        end
    end

    % Reporting rate
    valReport = params(7:8);
    epsilonReportArr = exp(valReport(1)+valReport(2)*(0:24)/12);
    if any(epsilonReportArr<0)||any(epsilonReportArr>1)
        log_prior(7:8) = -1e9;
    else
        log_prior(7:8)  = 0;
    end

    for iiUniformReport = 9:13
        val = params(iiUniformReport);
        if val < 0 || val > 1
            log_prior(iiUniformReport)  = -1e9;
        else
            log_prior(iiUniformReport)  = 0;
        end
    end

    % % Seropositive probability of RSV infected S E I A
    probSeropos = params(14);
    if probSeropos < 0 || probSeropos > 1
        log_prior(14)  = -1e9;
    else
        log_prior(14)  = 0;
    end

    % % Vaccine effectiveness and duration: https://www.cmaj.ca/content/188/16/E399.short
    % % oVaxEffectiveness = x0(30);
    % oVaxEffectiveness = params(27);
    % if oVaxEffectiveness < 0 || oVaxEffectiveness > 1
    %     log_p = -1e9; 
    % else
    %     log_p = log(normpdf(oVaxEffectiveness, 0.8, 0.1));
    %     if isinf(log_p) && log_p < 0
    %         log_p = -1e9; 
    %     end
    % end
    % log_prior(27) = log_p;

    % oVaxDurationWholeCell = params(27);
    % if oVaxDurationWholeCell <= 0
    %     log_p = -1e9;
    % else
    %     if oVaxDurationWholeCell < 1*365.25 || oVaxDurationWholeCell > 100*365.25
    %         log_p  = -1e9;
    %     else
    %         log_p  = 0;
    %     end
    % end
    % log_prior(27) = log_p;

    % oVaxDurationAcellular = params(28);
    % if oVaxDurationAcellular <= 0
    %     log_p = -1e9;
    % else
    %     if oVaxDurationAcellular < 1*365.25 || oVaxDurationAcellular > 100*365.25
    %         log_p  = -1e9;
    %     else
    %         log_p  = 0;
    %     end
    % end
    % log_prior(28) = log_p;


    out = sum(log_prior);

end