% my_test_debug_rsna_multiplier.m
% Debug actual circadian/sleep/wake multipliers used inside bp_eqns.m.
%
% Before running:
%   1. Back up your current bp_eqns.m.
%   2. Replace bp_eqns.m with bp_eqns_debug.m, or rename bp_eqns_debug.m to bp_eqns.m.
%
% This driver runs two cases:
%   A) All rhythms
%   B) No RSNA rhythm, with sleep/wake still on
%
% Expected result for case B:
%   RSNA_circ should be exactly 1 at all times.
%   RSNA_sleep should vary during sleep.
%   RSNA_total should equal RSNA_sleep.

clear all; close all; clc;

global CIRC_DEBUG_LOG

%% Baseline settings

human = 1;
gg = 2;              % 1 = male, 2 = female
sex = gg - 1;
age = 40;

if sex == 0
    IG = 'Human_IG_Data/human_male_ss_0_0_0_rsna1.mat';
else
    IG = 'Human_IG_Data/human_female_ss_0_0_0_rsna1.mat';
end

scale_Na_intake = 1.0;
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

%% Calibrated baseline rhythms

circ_rsna_base = [1, 0.10, 12, 24];
circ_vas_base  = [1, 0.12, 14, 24];
circ_ren_base  = [1, 0.20,  6, 24];
circ_ald_base  = [1, 0.20,  6, 24];
circ_na_base   = [1, 0.08,  4, 24];
sleepwake_base = [1, 0.10, 0.18, 2, 4];

%% Two debug cases

cases = {};

cases{end+1}.name = 'All rhythms';
cases{end}.circ_rsna = circ_rsna_base;
cases{end}.circ_vas  = circ_vas_base;
cases{end}.circ_ren  = circ_ren_base;
cases{end}.circ_ald  = circ_ald_base;
cases{end}.circ_na   = circ_na_base;
cases{end}.sleepwake = sleepwake_base;

cases{end+1}.name = 'No RSNA rhythm';
cases{end}.circ_rsna = circ_rsna_base;
cases{end}.circ_rsna(1) = 0;
cases{end}.circ_vas  = circ_vas_base;
cases{end}.circ_ren  = circ_ren_base;
cases{end}.circ_ald  = circ_ald_base;
cases{end}.circ_na   = circ_na_base;
cases{end}.sleepwake = sleepwake_base;

%% Treatment flags off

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
    BP_PTreabsorb_param = [0.8 1.0 0.802];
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
    BP_PTreabsorb_param(1:2) = est*f_BP_PTreabsorb_param(1:2) + (1-est)*m_BP_PTreabsorb_param(1:2);
    BP_PTreabsorb_param(3) = f_BP_PTreabsorb_param(3);
    K_PTreabsorb_param = est*f_K_PTreabsorb_param + (1-est)*m_K_PTreabsorb_param;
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
dt_out = 10;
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

%% Run and collect multiplier logs

all_logs = cell(length(cases),1);
all_metrics = struct();

for k = 1:length(cases)

    fprintf('\n====================================================\n');
    fprintf('%s\n', cases{k}.name);
    fprintf('====================================================\n');

    CIRC_DEBUG_LOG = [];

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
        'Circadian RSNA', cases{k}.circ_rsna, ...
        'Circadian Vascular', cases{k}.circ_vas, ...
        'Circadian Renin', cases{k}.circ_ren, ...
        'Circadian Aldosterone', cases{k}.circ_ald, ...
        'Circadian Tubular Na', cases{k}.circ_na, ...
        'Sleep Wake', cases{k}.sleepwake, ...
        'Debug Multipliers', true);

    [t,x] = ode15s(rhs, tspan, x0, options);

    rawlog = CIRC_DEBUG_LOG;

    % Deduplicate by time because ode15s calls the RHS multiple times at the same time.
    [~,ia] = unique(rawlog(:,1),'stable');
    logu = rawlog(ia,:);

    % Keep final day only.
    final_day_log = logu(logu(:,1) >= (days-1)*24*60,:);
    all_logs{k} = final_day_log;

    % Final day state metrics.
    time_days = t/(60*24);
    last_day = time_days >= (days-1);
    clock_hour = mod(t/60,24);
    t_clock = clock_hour(last_day);
    MAP = x(last_day,42);
    RSNA_state = x(last_day,33);

    day_ind = (t_clock >= 6 & t_clock < 22);
    night_ind = (t_clock < 6 | t_clock >= 22);
    MAP_day = mean(MAP(day_ind));
    MAP_night = mean(MAP(night_ind));
    pct_dip = 100*(MAP_day - MAP_night)/MAP_day;

    all_metrics(k).name = cases{k}.name;
    all_metrics(k).pct_dip = pct_dip;
    all_metrics(k).MAP_day = MAP_day;
    all_metrics(k).MAP_night = MAP_night;
    all_metrics(k).RSNA_state_min = min(RSNA_state);
    all_metrics(k).RSNA_state_max = max(RSNA_state);

    fprintf('MAP day/night/pct dip = %.3f / %.3f / %.3f %%\n', MAP_day, MAP_night, pct_dip);
    fprintf('RSNA state min/max    = %.4f / %.4f\n', min(RSNA_state), max(RSNA_state));

    fprintf('RSNA_circ min/max     = %.6f / %.6f\n', min(final_day_log(:,3)), max(final_day_log(:,3)));
    fprintf('RSNA_sleep min/max    = %.6f / %.6f\n', min(final_day_log(:,4)), max(final_day_log(:,4)));
    fprintf('RSNA_total min/max    = %.6f / %.6f\n', min(final_day_log(:,5)), max(final_day_log(:,5)));
    fprintf('Vas_circ min/max      = %.6f / %.6f\n', min(final_day_log(:,6)), max(final_day_log(:,6)));
    fprintf('Vas_sleep min/max     = %.6f / %.6f\n', min(final_day_log(:,7)), max(final_day_log(:,7)));
    fprintf('Vas_total min/max     = %.6f / %.6f\n', min(final_day_log(:,8)), max(final_day_log(:,8)));

    if strcmp(cases{k}.name,'No RSNA rhythm')
        tol = 1e-10;
        max_abs_error = max(abs(final_day_log(:,3) - 1));
        fprintf('CHECK: max |RSNA_circ - 1| = %.3e\n', max_abs_error);
        if max_abs_error < tol
            fprintf('PASS: RSNA circadian multiplier is flat at 1.\n');
        else
            fprintf('FAIL: RSNA circadian multiplier is not flat at 1.\n');
        end
    end

end

%% Plots of actual multipliers used by bp_eqns.m

figure('Name','Debug actual multipliers used inside bp_eqns');

for k = 1:length(cases)
    L = all_logs{k};
    tclock = L(:,2);

    subplot(3,2,1); hold on; grid on;
    plot(tclock,L(:,3),'LineWidth',2,'DisplayName',cases{k}.name);
    title('RSNA circadian multiplier'); xlabel('Clock time (h)'); ylabel('mult'); xlim([0 24]);

    subplot(3,2,3); hold on; grid on;
    plot(tclock,L(:,4),'LineWidth',2,'DisplayName',cases{k}.name);
    title('RSNA sleep multiplier'); xlabel('Clock time (h)'); ylabel('mult'); xlim([0 24]);

    subplot(3,2,5); hold on; grid on;
    plot(tclock,L(:,5),'LineWidth',2,'DisplayName',cases{k}.name);
    title('RSNA total multiplier'); xlabel('Clock time (h)'); ylabel('mult'); xlim([0 24]);

    subplot(3,2,2); hold on; grid on;
    plot(tclock,L(:,6),'LineWidth',2,'DisplayName',cases{k}.name);
    title('Vascular circadian multiplier'); xlabel('Clock time (h)'); ylabel('mult'); xlim([0 24]);

    subplot(3,2,4); hold on; grid on;
    plot(tclock,L(:,7),'LineWidth',2,'DisplayName',cases{k}.name);
    title('Vascular sleep multiplier'); xlabel('Clock time (h)'); ylabel('mult'); xlim([0 24]);

    subplot(3,2,6); hold on; grid on;
    plot(tclock,L(:,8),'LineWidth',2,'DisplayName',cases{k}.name);
    title('Vascular total multiplier'); xlabel('Clock time (h)'); ylabel('mult'); xlim([0 24]);
end

for j = 1:6
    subplot(3,2,j);
    legend('Location','best');
end

%% Save debug output

save('debug_rsna_multiplier_results.mat','all_logs','all_metrics','cases');
