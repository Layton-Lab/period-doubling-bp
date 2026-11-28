% my_test_parameter_sensitivity_v2.m
%
% Local one-at-a-time parameter sensitivity analysis.
%
% Perturbs, individually, by +/- SENS_FRAC:
%   1. Overall sleep-wake amplitude
%      (both RSNA sleep drop and vascular sleep drop are scaled together)
%   2. Sleep-associated tubular Na reabsorption relief
%   3. Salt-sensitive tubular Na reabsorption multiplier
%
% Key fix relative to previous sensitivity driver:
%   The salt-sensitive TNa multiplier is implemented exactly as in Study 6:
%       BP_PTreabsorb_param(1) = BP_PTreabsorb_param_base(1)*SS_reab_mult;
%       BP_PTreabsorb_param(3) = BP_PTreabsorb_param_base(3)*SS_reab_mult;
%
% Outputs:
%   Table_parameter_sensitivity_v2.csv
%   parameter_sensitivity_v2_results.mat
%
% Notes:
%   - UNa is clamped to nonnegative before integration.
%   - Night/day UNa is computed using sum*dt, not trapz over disjoint subsets.
%   - Change SENS_FRAC to 0.10 for +/-10% or 0.05 for +/-5%.

clear all; close all; clc;

fprintf('\n================ PARAMETER SENSITIVITY V2 ================\n');

%% User settings

SENS_FRAC = 0.05;      % use 0.10 for +/-10%; 0.05 for +/-5%

% Base scenario for the sensitivity analysis.
% For the main manuscript baseline, use Na=1.0 and TubNa phase=4.
% To test vulnerability under stress, try Na=1.5 and TubNa phase=20.
BASE_NA_SCALE = 1.0;
BASE_TUBNA_PHASE = 4;

%% Baseline healthy young model settings

human = 1;
gg = 2;              % 1 = male, 2 = female
sex = gg - 1;
age = 40;

if sex == 0
    IG = 'Human_IG_Data/human_male_ss_0_0_0_rsna1.mat';
else
    IG = 'Human_IG_Data/human_female_ss_0_0_0_rsna1.mat';
end

scale_K_intake  = 1.0;

%% Phenotype flags

htn_rsna = 1;
htn_renin = 1;
htn_raa = 1;
htn_ald = 1;

htn_ACE = 1;
htn_chym = 1;
htn_NEP = 1;
htn_ACE2 = 1;
htn_Ang24 = 1;

scale_gfr = 1.0;

m_RSNA = false;
m_RAS = false;
m_Reab = false;

f_RSNA = false;
f_RAS = false;
f_Reab = false;

y_RAS = false;
y_RSNA = false;
y_Reab = false;
y_glom = false;
y_vas = false;

%% Calibrated rhythms and sleep/wake

circ_rsna_base = [1, 0.10, 12, 24];
circ_vas_base  = [1, 0.13, 14, 24];
circ_ren_base  = [1, 0.20,  6, 24];
circ_ald_base  = [1, 0.20,  6, 24];
circ_na_base   = [1, 0.06, BASE_TUBNA_PHASE, 24];

sleepwake_base = [1, 0.10, 0.20, 2, 4];
sleep_na_relief_base = [1, 0.25];

%% Treatment switches off

kappa_ACEi = 0;
kappa_ARB = 0;
kappa_AngII = 0;

kappa_f = 0;
kappa_f_md = 0;

NSAID = 0;

myo_ind = 0;
water_ind = 0;

do_insulin = true;
do_FF = true;

MKX = 0;
MKXslope = 0;

alt_sim = false;

species = {'rat','human'};
gender = {'male','female'};

%% Normal K diet defaults

if (sex == 0 && not(f_Reab)) || m_Reab

    BP_PTreabsorb_param_base = [0.8 1.0 0.802];
    K_PTreabsorb_param  = [0 0.67];

else

    [est,~] = estrogen(age);

    if y_Reab
        est = 1;
    end

    mf_scaling = 0.9597;

    m_BP_PTreabsorb_param = [mf_scaling * 0.8 1.0 0.802];
    m_K_PTreabsorb_param  = [0 0.67];

    f_BP_PTreabsorb_param = [0.65 1.0 0.8];
    f_K_PTreabsorb_param  = [0 0.55];

    BP_PTreabsorb_param_base(1:2) = est*f_BP_PTreabsorb_param(1:2) + ...
        (1-est)*m_BP_PTreabsorb_param(1:2);

    BP_PTreabsorb_param_base(3) = f_BP_PTreabsorb_param(3);

    K_PTreabsorb_param = est*f_K_PTreabsorb_param + ...
        (1-est)*m_K_PTreabsorb_param;

end

%% Parameters

pars_BP = get_pars(species{human+1},gender{gg},age, ...
    'RSNA',htn_rsna, ...
    'R_aa',htn_raa, ...
    'Renin',htn_renin, ...
    'ALD',htn_ald, ...
    'low GFR',scale_gfr, ...
    'RAS',[htn_ACE, htn_chym, htn_NEP, htn_ACE2, htn_Ang24], ...
    'm_Reab',m_Reab, ...
    'm_RAS',m_RAS, ...
    'f_Reab',f_Reab, ...
    'f_RAS',f_RAS, ...
    'y_Reab',y_Reab, ...
    'y_glom',y_glom, ...
    'y_vas',y_vas);

params_K = set_params(sex,age,scale_K_intake,m_Reab,f_Reab);
[pars_K,~] = pars2vector(params_K,0);

%% Initial conditions

SS_data_struct = load(IG,'SSdata');
SS_data_IG = SS_data_struct.SSdata;

if length(SS_data_IG) == 83
    SS_data_IG(84) = 0.126;
end

x0_BP = SS_data_IG;

if sex == 0
    temp = load('./SS/SS_5vars_male.mat');
else
    temp = load('./SS/SS_5vars_female.mat');
end

x0_K = temp.SS;

plasmaK = pars_BP(19);
V_b = x0_BP(30);

x0_K(2) = V_b * plasmaK;

x0 = [x0_BP x0_K];

%% DAE mass matrix and solver options

tchange = 0;

days = 7;
dt_out = 10;              % minutes
tspan = 0:dt_out:(days*24*60);

M = zeros(length(x0));

ind_alg = [29 35 46 48 50 51 56 62 65 67 68 69 70 71 72 85:89];

for i = 1:length(ind_alg)
    M(ind_alg(i),ind_alg(i)) = 1;
end

M(46,44) = -3/4;
M(50,34) = -0.2;

options = odeset('Mass',M, ...
    'RelTol',1e-2, ...
    'AbsTol',1e-2*ones(1,length(x0)), ...
    'MaxStep',60);

%% Sensitivity cases

sens_cases = {};

sens_cases{end+1}.Parameter = 'Baseline';
sens_cases{end}.Perturbation_percent = 0;
sens_cases{end}.SleepWakeScale = 1.0;
sens_cases{end}.SleepNaReliefScale = 1.0;
sens_cases{end}.SS_reab_mult = 1.0;

params_to_test = {'Sleep-wake amplitude', 'Sleep Na relief', 'Salt-sensitive TNa multiplier'};
perturbations = [-SENS_FRAC, +SENS_FRAC];

for ipar = 1:length(params_to_test)
    for idelta = 1:length(perturbations)

        delta = perturbations(idelta);

        sens_cases{end+1}.Parameter = params_to_test{ipar};
        sens_cases{end}.Perturbation_percent = 100*delta;
        sens_cases{end}.SleepWakeScale = 1.0;
        sens_cases{end}.SleepNaReliefScale = 1.0;
        sens_cases{end}.SS_reab_mult = 1.0;

        switch params_to_test{ipar}
            case 'Sleep-wake amplitude'
                sens_cases{end}.SleepWakeScale = 1 + delta;

            case 'Sleep Na relief'
                sens_cases{end}.SleepNaReliefScale = 1 + delta;

            case 'Salt-sensitive TNa multiplier'
                sens_cases{end}.SS_reab_mult = 1 + delta;
        end
    end
end

%% Storage

nCases = length(sens_cases);
results = struct();

%% Run sensitivity cases

for k = 1:nCases

    fprintf('\n====================================================\n');
    fprintf('%s, perturbation %+g%%\n', sens_cases{k}.Parameter, sens_cases{k}.Perturbation_percent);
    fprintf('====================================================\n');

    scale_Na_intake = BASE_NA_SCALE;

    circ_rsna = circ_rsna_base;
    circ_vas  = circ_vas_base;
    circ_ren  = circ_ren_base;
    circ_ald  = circ_ald_base;
    circ_na   = circ_na_base;

    sleepwake = sleepwake_base;
    sleep_na_relief = sleep_na_relief_base;

    % Perturb overall sleep-wake amplitude by scaling both sleep drops.
    sleepwake(2) = sleepwake_base(2) * sens_cases{k}.SleepWakeScale;
    sleepwake(3) = sleepwake_base(3) * sens_cases{k}.SleepWakeScale;

    % Perturb sleep-associated tubular sodium reabsorption relief.
    sleep_na_relief(2) = sleep_na_relief_base(2) * sens_cases{k}.SleepNaReliefScale;

    % Perturb salt-sensitive TNa multiplier exactly as in Study 6.
    SS_reab_mult = sens_cases{k}.SS_reab_mult;
    BP_PTreabsorb_param = BP_PTreabsorb_param_base;
    BP_PTreabsorb_param(1) = BP_PTreabsorb_param_base(1) * SS_reab_mult;
    BP_PTreabsorb_param(3) = BP_PTreabsorb_param_base(3) * SS_reab_mult;

    rhs = @(t,x) all_eqns(t,x,pars_BP,pars_K,sex,age,tchange, ...
        'ACEi',kappa_ACEi, ...
        'ARB',kappa_ARB, ...
        'AngII',kappa_AngII, ...
        'furosemide',[kappa_f,kappa_f_md], ...
        'NSAID',NSAID, ...
        'Impaired Myogenic Response',myo_ind, ...
        'Low Water Intake',water_ind, ...
        'SS', true, ...
        'alt_sim', alt_sim, ...
        'do_MKX', [MKX, MKXslope], ...
        'do_insulin', do_insulin, ...
        'do_FF', do_FF, ...
        'high K', BP_PTreabsorb_param, ...
        'TGF_eff', K_PTreabsorb_param, ...
        'Na intake', scale_Na_intake, ...
        'm_RSNA', m_RSNA, ...
        'f_RSNA', f_RSNA, ...
        'f_Reab', f_Reab, ...
        'y_RSNA', y_RSNA, ...
        'y_RAS', y_RAS, ...
        'y_Reab', y_Reab, ...
        'y_vas', y_vas, ...
        'Circadian RSNA', circ_rsna, ...
        'Circadian Vascular', circ_vas, ...
        'Circadian Renin', circ_ren, ...
        'Circadian Aldosterone', circ_ald, ...
        'Circadian Tubular Na', circ_na, ...
        'Sleep Wake', sleepwake, ...
        'Sleep Natriuresis Relief', sleep_na_relief);

    try
        [t,x] = ode15s(rhs, tspan, x0, options);
    catch ME
        warning('Solver failed for case %s %+g%%: %s', ...
            sens_cases{k}.Parameter, sens_cases{k}.Perturbation_percent, ME.message);

        results(k).Parameter = sens_cases{k}.Parameter;
        results(k).Perturbation_percent = sens_cases{k}.Perturbation_percent;
        results(k).status = 'Failed';
        continue;
    end

    if t(end) < tspan(end)
        warning('Incomplete run for case %s %+g%%. Ended at t=%.2f min.', ...
            sens_cases{k}.Parameter, sens_cases{k}.Perturbation_percent, t(end));

        results(k).Parameter = sens_cases{k}.Parameter;
        results(k).Perturbation_percent = sens_cases{k}.Perturbation_percent;
        results(k).status = 'Incomplete';
        continue;
    end

    %% Extract final day

    time_days = t/(60*24);
    last_day = time_days >= (days-1);

    clock_hour = mod(t/60,24);
    t_clock = clock_hour(last_day);
    t_final = t(last_day);

    MAP = x(last_day,42);
    UNa = max(x(last_day,27),0);
    GFR = x(last_day,18);

    %% Metrics

    MAP_mean = mean(MAP);
    MAP_amp = 0.5*(max(MAP)-min(MAP));

    day_ind = (t_clock >= 6 & t_clock < 22);
    night_ind = (t_clock < 6 | t_clock >= 22);

    MAP_day = mean(MAP(day_ind));
    MAP_night = mean(MAP(night_ind));

    pct_dip = 100*(MAP_day - MAP_night)/MAP_day;

    if pct_dip >= 10
        dip_status = 'Dipper';
    elseif pct_dip >= 0
        dip_status = 'Non-dipper';
    else
        dip_status = 'Reverse dipper';
    end

    [~,iMAPmax] = max(MAP);
    [~,iMAPmin] = min(MAP);
    MAP_peak_time = t_clock(iMAPmax);
    MAP_trough_time = t_clock(iMAPmin);

    [~,iUNamax] = max(UNa);
    [~,iUNamin] = min(UNa);
    UNa_peak_time = t_clock(iUNamax);
    UNa_trough_time = t_clock(iUNamin);

    [~,iGFRmax] = max(GFR);
    [~,iGFRmin] = min(GFR);
    GFR_peak_time = t_clock(iGFRmax);
    GFR_trough_time = t_clock(iGFRmin);

    dt = mean(diff(t_final));

    UNa24 = sum(UNa)*dt;
    UNa_day = sum(UNa(day_ind))*dt;
    UNa_night = sum(UNa(night_ind))*dt;

    if UNa_day > 0
        night_day_Na_ratio = UNa_night / UNa_day;
    else
        night_day_Na_ratio = NaN;
    end

    %% Store

    results(k).Parameter = sens_cases{k}.Parameter;
    results(k).Perturbation_percent = sens_cases{k}.Perturbation_percent;
    results(k).SleepWakeScale = sens_cases{k}.SleepWakeScale;
    results(k).SleepNaReliefScale = sens_cases{k}.SleepNaReliefScale;
    results(k).SS_reab_mult = SS_reab_mult;
    results(k).Na_scale = BASE_NA_SCALE;
    results(k).TubNa_phase = BASE_TUBNA_PHASE;

    results(k).MAP_mean = MAP_mean;
    results(k).MAP_amp = MAP_amp;
    results(k).MAP_day = MAP_day;
    results(k).MAP_night = MAP_night;
    results(k).Percent_dip = pct_dip;
    results(k).UNa24 = UNa24;
    results(k).UNa_day = UNa_day;
    results(k).UNa_night = UNa_night;
    results(k).Night_day_UNa_ratio = night_day_Na_ratio;
    results(k).Dipping_status = dip_status;

    results(k).MAP_peak_time = MAP_peak_time;
    results(k).MAP_trough_time = MAP_trough_time;
    results(k).UNa_peak_time = UNa_peak_time;
    results(k).UNa_trough_time = UNa_trough_time;
    results(k).GFR_peak_time = GFR_peak_time;
    results(k).GFR_trough_time = GFR_trough_time;

    results(k).status = dip_status;

    fprintf('MAP mean             = %.4f\n', MAP_mean);
    fprintf('MAP amplitude        = %.4f\n', MAP_amp);
    fprintf('MAP day              = %.4f\n', MAP_day);
    fprintf('MAP night            = %.4f\n', MAP_night);
    fprintf('Percent dip          = %.4f %%\n', pct_dip);
    fprintf('Dipping status       = %s\n', dip_status);
    fprintf('MAP peak/trough      = %.2f / %.2f h\n', MAP_peak_time, MAP_trough_time);
    fprintf('UNa peak/trough      = %.2f / %.2f h\n', UNa_peak_time, UNa_trough_time);
    fprintf('GFR peak/trough      = %.2f / %.2f h\n', GFR_peak_time, GFR_trough_time);
    fprintf('24h UNa integral     = %.4f\n', UNa24);
    fprintf('Night/day UNa ratio  = %.4f\n', night_day_Na_ratio);

end

%% Build sensitivity table

base_idx = find(strcmp({results.Parameter},'Baseline'),1);

if isempty(base_idx) || ~isfield(results(base_idx),'MAP_mean')
    error('Baseline run failed; cannot compute sensitivity deltas.');
end

base = results(base_idx);

Parameter_col = {};
Perturb_col = [];
SleepWakeScale_col = [];
SleepNaReliefScale_col = [];
SSreab_col = [];
MAPmean_col = [];
MAPamp_col = [];
PctDip_col = [];
UNa24_col = [];
NightDayNa_col = [];
MAPpeak_col = [];
UNapeak_col = [];
Status_col = {};

Delta_MAPmean_col = [];
Delta_MAPamp_col = [];
Delta_PctDip_col = [];
Delta_UNa24_col = [];
Delta_NightDayNa_col = [];

PctDelta_MAPmean_col = [];
PctDelta_MAPamp_col = [];
PctDelta_PctDip_col = [];
PctDelta_UNa24_col = [];
PctDelta_NightDayNa_col = [];

for k = 1:nCases

    if ~isfield(results(k),'MAP_mean')
        continue;
    end

    Parameter_col{end+1,1} = results(k).Parameter;
    Perturb_col(end+1,1) = results(k).Perturbation_percent;
    SleepWakeScale_col(end+1,1) = results(k).SleepWakeScale;
    SleepNaReliefScale_col(end+1,1) = results(k).SleepNaReliefScale;
    SSreab_col(end+1,1) = results(k).SS_reab_mult;

    MAPmean_col(end+1,1) = results(k).MAP_mean;
    MAPamp_col(end+1,1) = results(k).MAP_amp;
    PctDip_col(end+1,1) = results(k).Percent_dip;
    UNa24_col(end+1,1) = results(k).UNa24;
    NightDayNa_col(end+1,1) = results(k).Night_day_UNa_ratio;
    MAPpeak_col(end+1,1) = results(k).MAP_peak_time;
    UNapeak_col(end+1,1) = results(k).UNa_peak_time;
    Status_col{end+1,1} = results(k).Dipping_status;

    Delta_MAPmean_col(end+1,1) = results(k).MAP_mean - base.MAP_mean;
    Delta_MAPamp_col(end+1,1) = results(k).MAP_amp - base.MAP_amp;
    Delta_PctDip_col(end+1,1) = results(k).Percent_dip - base.Percent_dip;
    Delta_UNa24_col(end+1,1) = results(k).UNa24 - base.UNa24;
    Delta_NightDayNa_col(end+1,1) = results(k).Night_day_UNa_ratio - base.Night_day_UNa_ratio;

    PctDelta_MAPmean_col(end+1,1) = 100*(results(k).MAP_mean - base.MAP_mean)/base.MAP_mean;
    PctDelta_MAPamp_col(end+1,1) = 100*(results(k).MAP_amp - base.MAP_amp)/base.MAP_amp;
    PctDelta_PctDip_col(end+1,1) = 100*(results(k).Percent_dip - base.Percent_dip)/base.Percent_dip;
    PctDelta_UNa24_col(end+1,1) = 100*(results(k).UNa24 - base.UNa24)/base.UNa24;
    PctDelta_NightDayNa_col(end+1,1) = 100*(results(k).Night_day_UNa_ratio - base.Night_day_UNa_ratio)/base.Night_day_UNa_ratio;

end

SensitivityTable = table(Parameter_col,Perturb_col,SleepWakeScale_col, ...
    SleepNaReliefScale_col,SSreab_col,MAPmean_col,MAPamp_col,PctDip_col, ...
    UNa24_col,NightDayNa_col,MAPpeak_col,UNapeak_col,Status_col, ...
    Delta_MAPmean_col,Delta_MAPamp_col,Delta_PctDip_col,Delta_UNa24_col, ...
    Delta_NightDayNa_col,PctDelta_MAPmean_col,PctDelta_MAPamp_col, ...
    PctDelta_PctDip_col,PctDelta_UNa24_col,PctDelta_NightDayNa_col, ...
    'VariableNames', {'Parameter','Perturbation_percent','SleepWakeScale', ...
    'SleepNaReliefScale','SS_reab_mult','MAP_mean','MAP_amp','Percent_dip', ...
    'UNa24','Night_day_UNa_ratio','MAP_peak_time','UNa_peak_time', ...
    'Dipping_status','Delta_MAP_mean','Delta_MAP_amp','Delta_Percent_dip', ...
    'Delta_UNa24','Delta_Night_day_UNa_ratio','PctDelta_MAP_mean', ...
    'PctDelta_MAP_amp','PctDelta_Percent_dip','PctDelta_UNa24', ...
    'PctDelta_Night_day_UNa_ratio'});

disp(' ');
disp('================ PARAMETER SENSITIVITY TABLE ================');
disp(SensitivityTable);

writetable(SensitivityTable,'Table_parameter_sensitivity_v2.csv');

save('parameter_sensitivity_v2_results.mat', ...
    'results','SensitivityTable','SENS_FRAC','BASE_NA_SCALE','BASE_TUBNA_PHASE', ...
    'circ_rsna_base','circ_vas_base','circ_ren_base','circ_ald_base', ...
    'circ_na_base','sleepwake_base','sleep_na_relief_base','BP_PTreabsorb_param_base');

fprintf('\nSaved:\n');
fprintf('  Table_parameter_sensitivity_v2.csv\n');
fprintf('  parameter_sensitivity_v2_results.mat\n');
