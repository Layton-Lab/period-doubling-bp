% my_test_calibrate_sleep_dipper.m
%
% Healthy-young baseline dipper calibration
% with circadian rhythms + sleep/wake modulation
%

clear all; close all; clc;

%% ------------------------------------------------------------------------
% BASELINE SETTINGS
% -------------------------------------------------------------------------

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

%% ------------------------------------------------------------------------
% HYPERTENSION FLAGS
% -------------------------------------------------------------------------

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

%% ------------------------------------------------------------------------
% CIRCADIAN RHYTHMS
% -------------------------------------------------------------------------
% Format:
% [on/off, amplitude, peak hour, period]

circ_rsna = [1, 0.10, 12, 24];

circ_vas  = [1, 0.12, 14, 24];

circ_ren  = [1, 0.20,  6, 24];

circ_ald  = [1, 0.20,  6, 24];

circ_na   = [1, 0.08,  4, 24];

%% ------------------------------------------------------------------------
% SLEEP / WAKE MODULATION
% -------------------------------------------------------------------------
%
% Format:
%
% [on/off, rsna_sleep_drop, vascular_sleep_drop, ...
%  sleep_center_hour, sleep_halfwidth]
%
% Example below:
% sleep centered at 2 AM
% spanning roughly 22:00 -- 06:00
%

sleepwake = [1, 0.10, 0.18, 2, 4];


%% ------------------------------------------------------------------------
% TREATMENT FLAGS OFF
% -------------------------------------------------------------------------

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

%% ------------------------------------------------------------------------
% SPECIES LABELS
% -------------------------------------------------------------------------

species = {'rat','human'};
gender = {'male','female'};

%% ------------------------------------------------------------------------
% K TRANSPORT DEFAULTS
% -------------------------------------------------------------------------

if (sex == 0 && not(f_Reab)) || m_Reab

    BP_PTreabsorb_param = [0.8 1.0 0.802];
    K_PTreabsorb_param  = [0 0.67];

else

    [est,~] = estrogen(age);

    if y_Reab
        est = 1;
    end

    mf_scaling = 0.9597;

    m_BP_PTreabsorb_param = ...
        [mf_scaling * 0.8 1.0 0.802];

    m_K_PTreabsorb_param  = [0 0.67];

    f_BP_PTreabsorb_param = [0.65 1.0 0.8];
    f_K_PTreabsorb_param  = [0 0.55];

    BP_PTreabsorb_param(1:2) = ...
        est*f_BP_PTreabsorb_param(1:2) + ...
        (1-est)*m_BP_PTreabsorb_param(1:2);

    BP_PTreabsorb_param(3) = ...
        f_BP_PTreabsorb_param(3);

    K_PTreabsorb_param = ...
        est*f_K_PTreabsorb_param + ...
        (1-est)*m_K_PTreabsorb_param;

end

%% ------------------------------------------------------------------------
% MODEL PARAMETERS
% -------------------------------------------------------------------------

pars_BP = get_pars( ...
    species{human+1}, ...
    gender{gg}, ...
    age, ...
    'RSNA',htn_rsna, ...
    'R_aa',htn_raa, ...
    'Renin',htn_renin, ...
    'ALD',htn_ald, ...
    'low GFR',scale_gfr, ...
    'RAS',[htn_ACE, htn_chym, htn_NEP, ...
           htn_ACE2, htn_Ang24], ...
    'm_Reab',m_Reab, ...
    'm_RAS',m_RAS, ...
    'f_Reab',f_Reab, ...
    'f_RAS',f_RAS, ...
    'y_Reab',y_Reab, ...
    'y_glom',y_glom, ...
    'y_vas',y_vas);

params_K = ...
    set_params(sex,age,scale_K_intake,m_Reab,f_Reab);

[pars_K,~] = pars2vector(params_K,0);

%% ------------------------------------------------------------------------
% INITIAL CONDITIONS
% -------------------------------------------------------------------------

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

%% ------------------------------------------------------------------------
% DAE MASS MATRIX
% -------------------------------------------------------------------------

tchange = 0;

days = 7;

dt_out = 10; % minutes

tspan = 0:dt_out:(days*24*60);

M = zeros(length(x0));

ind_alg = [29 35 46 48 50 51 56 ...
           62 65 67 68 69 70 71 72 85:89];

for i = 1:length(ind_alg)
    M(ind_alg(i),ind_alg(i)) = 1;
end

M(46,44) = -3/4;

M(50,34) = -0.2;

%% ------------------------------------------------------------------------
% SOLVER OPTIONS
% -------------------------------------------------------------------------

options = odeset( ...
    'Mass',M, ...
    'RelTol',1e-2, ...
    'AbsTol',1e-2*ones(1,length(x0)), ...
    'MaxStep',60);

%% ------------------------------------------------------------------------
% DEFINE RHS
% -------------------------------------------------------------------------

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
    'Sleep Wake', sleepwake);

%% ------------------------------------------------------------------------
% SOLVE
% -------------------------------------------------------------------------

fprintf('\nRunning baseline sleep/wake dipper calibration...\n');

[t,x] = ode15s(rhs, tspan, x0, options);

fprintf('Simulation complete.\n');

%% ------------------------------------------------------------------------
% EXTRACT FINAL DAY
% -------------------------------------------------------------------------

time_days = t/(60*24);

last_day = time_days >= (days-1);

clock_hour = mod(t/60,24);

t_clock = clock_hour(last_day);

MAP = x(last_day,42);

UNa = x(last_day,27);

GFR = x(last_day,18);

%% ------------------------------------------------------------------------
% METRICS
% -------------------------------------------------------------------------

MAP_mean = mean(MAP);

MAP_amp = 0.5*(max(MAP)-min(MAP));

day_ind = (t_clock >= 6 & t_clock < 22);

night_ind = (t_clock < 6 | t_clock >= 22);

MAP_day = mean(MAP(day_ind));

MAP_night = mean(MAP(night_ind));

pct_dip = ...
    100*(MAP_day - MAP_night)/MAP_day;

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

%% ------------------------------------------------------------------------
% PRINT RESULTS
% -------------------------------------------------------------------------

fprintf('\n');
fprintf('====================================================\n');
fprintf('BASELINE SLEEP/WAKE DIPPER CALIBRATION\n');
fprintf('====================================================\n');

fprintf('MAP mean             = %.4f\n', MAP_mean);

fprintf('MAP amplitude        = %.4f\n', MAP_amp);

fprintf('MAP day              = %.4f\n', MAP_day);

fprintf('MAP night            = %.4f\n', MAP_night);

fprintf('Percent dip          = %.4f %%\n', pct_dip);

fprintf('Dipping status       = %s\n', dip_status);

fprintf('MAP peak/trough      = %.2f / %.2f h\n', ...
    MAP_peak_time, MAP_trough_time);

fprintf('UNa peak/trough      = %.2f / %.2f h\n', ...
    UNa_peak_time, UNa_trough_time);

fprintf('GFR peak/trough      = %.2f / %.2f h\n', ...
    GFR_peak_time, GFR_trough_time);

%% ------------------------------------------------------------------------
% PLOTS
% -------------------------------------------------------------------------

figure;

subplot(3,1,1);

plot(t_clock,MAP,'LineWidth',2);

xlabel('Clock time (h)');
ylabel('MAP');

title(sprintf( ...
    'MAP   (%% dip = %.2f%%, %s)', ...
    pct_dip, dip_status));

grid on;

subplot(3,1,2);

plot(t_clock,UNa,'LineWidth',2);

xlabel('Clock time (h)');
ylabel('Urinary Na');

title('Urinary sodium excretion');

grid on;

subplot(3,1,3);

plot(t_clock,GFR,'LineWidth',2);

xlabel('Clock time (h)');
ylabel('GFR');

title('GFR');

grid on;