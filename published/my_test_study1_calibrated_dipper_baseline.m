% my_test_study1_calibrated_dipper_baseline_relief.m
%
% Study 1:
% Calibrated healthy young dipper baseline
% with reduced tubular Na rhythm and sleep natriuresis relief.

clear all; close all; clc;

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

scale_Na_intake = 1.0;
scale_K_intake  = 1.0;

%% Phenotype flags

htn_rsna = 1; htn_renin = 1; htn_raa = 1; htn_ald = 1;
htn_ACE = 1; htn_chym = 1; htn_NEP = 1; htn_ACE2 = 1; htn_Ang24 = 1;
scale_gfr = 1.0;

m_RSNA = false; m_RAS = false; m_Reab = false;
f_RSNA = false; f_RAS = false; f_Reab = false;
y_RAS = false; y_RSNA = false; y_Reab = false; y_glom = false; y_vas = false;

%% Calibrated circadian rhythms
% Format: [on/off, amplitude, peak_hour, period_h]

circ_rsna = [1, 0.10, 12, 24];
% circ_vas  = [1, 0.12, 14, 24];
circ_vas = [1, 0.13, 14, 24];      % was 0.12
circ_ren  = [1, 0.20,  6, 24];
circ_ald  = [1, 0.20,  6, 24];

% Reduced from 0.08 to reduce excessive nighttime Na shutdown.
circ_na   = [1, 0.06,  4, 24];

%% Sleep/wake modulation
% Format: [on/off, rsna_sleep_drop, vascular_sleep_drop, sleep_center, sleep_halfwidth]

% sleepwake = [1, 0.10, 0.18, 2, 4];
sleepwake = [1, 0.10, 0.20, 2, 4]; % vascular sleep drop was 0.18

%% Sleep natriuresis relief
% Format: [on/off, relief_strength]
% This optional model knob offsets excessive sleep-associated tubular Na retention
% so nighttime urinary Na does not collapse unrealistically close to zero.

sleep_na_relief = [1, 0.25];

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

    BP_PTreabsorb_param(1:2) = est*f_BP_PTreabsorb_param(1:2) + ...
        (1-est)*m_BP_PTreabsorb_param(1:2);

    BP_PTreabsorb_param(3) = f_BP_PTreabsorb_param(3);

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

%% Solve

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

fprintf('\nRunning Study 1 calibrated dipper baseline with natriuresis relief...\n');
[t,x] = ode15s(rhs, tspan, x0, options);
fprintf('Simulation complete.\n');

%% Extract final day

time_days = t/(60*24);
last_day = time_days >= (days-1);
clock_hour = mod(t/60,24);
t_clock = clock_hour(last_day);
t_final = t(last_day);

MAP = x(last_day,42);
UNa = x(last_day,27);
GFR = x(last_day,18);
RSNA = x(last_day,33);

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

[~,iMAPmax] = max(MAP); [~,iMAPmin] = min(MAP);
MAP_peak_time = t_clock(iMAPmax);
MAP_trough_time = t_clock(iMAPmin);

[~,iUNamax] = max(UNa); [~,iUNamin] = min(UNa);
UNa_peak_time = t_clock(iUNamax);
UNa_trough_time = t_clock(iUNamin);

[~,iGFRmax] = max(GFR); [~,iGFRmin] = min(GFR);
GFR_peak_time = t_clock(iGFRmax);
GFR_trough_time = t_clock(iGFRmin);

UNa24 = trapz(t_final,UNa);
UNa_day = trapz(t_final(day_ind),UNa(day_ind));
UNa_night = trapz(t_final(night_ind),UNa(night_ind));
night_day_Na_ratio = UNa_night / UNa_day;

%% Print results

fprintf('\n');
fprintf('====================================================\n');
fprintf('STUDY 1: CALIBRATED HEALTHY DIPPER BASELINE + RELIEF\n');
fprintf('====================================================\n');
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

%% Plots

% figure('Name','Study 1: calibrated healthy dipper baseline with natriuresis relief');
% 
% subplot(2,2,1);
% plot(t_clock,MAP,'LineWidth',2);
% xlabel('Clock time (h)'); ylabel('MAP');
% title(sprintf('MAP: %.2f%% dip (%s)',pct_dip,dip_status));
% grid on; xlim([0 24]);
% 
% subplot(2,2,2);
% plot(t_clock,RSNA,'LineWidth',2);
% xlabel('Clock time (h)'); ylabel('RSNA');
% title('RSNA');
% grid on; xlim([0 24]);
% 
% subplot(2,2,3);
% plot(t_clock,UNa,'LineWidth',2);
% xlabel('Clock time (h)'); ylabel('Urinary Na');
% title('Urinary sodium excretion');
% grid on; xlim([0 24]);
% 
% subplot(2,2,4);
% plot(t_clock,GFR,'LineWidth',2);
% xlabel('Clock time (h)'); ylabel('GFR');
% title('GFR');
% grid on; xlim([0 24]);

%% Plots

% Build rhythm multiplier curves for display only
tt = linspace(0,24,500);

rsna_mult = 1 + circ_rsna(2)*cos(2*pi*(tt - circ_rsna(3))/circ_rsna(4));
vas_mult  = 1 + circ_vas(2)*cos(2*pi*(tt - circ_vas(3))/circ_vas(4));
ren_mult  = 1 + circ_ren(2)*cos(2*pi*(tt - circ_ren(3))/circ_ren(4));
ald_mult  = 1 + circ_ald(2)*cos(2*pi*(tt - circ_ald(3))/circ_ald(4));
tub_mult  = 1 + circ_na(2)*cos(2*pi*(tt - circ_na(3))/circ_na(4));

% Approximate smooth sleep window for display.
% This is only for plotting; model computation remains in bp_eqns/all_eqns.
sleep_center = sleepwake(4);
sleep_halfwidth = sleepwake(5);

% Circular distance from sleep center
d = abs(mod(tt - sleep_center + 12,24) - 12);

sleep_profile = 1 ./ (1 + exp(4*(d - sleep_halfwidth)));

rsna_sleep_mult = 1 - sleepwake(2)*sleep_profile;
vas_sleep_mult  = 1 - sleepwake(3)*sleep_profile;

fig = figure('Name','Study 1: calibrated healthy dipper baseline');
fig.Position = [100, 100, 500, 1000]; 

subplot(5,1,1);
plot(t_clock(1:end-1),MAP(1:end-1),'LineWidth',2);
xlabel('Clock time (h)');
ylabel('MAP (mmHg)');
% title(sprintf('MAP: %.2f%% dip (%s)',pct_dip,dip_status));
text(0.2,99,'A','FontSize',16)
grid on;
xlim([0 24]);

subplot(5,1,2);
plot(t_clock(1:end-1),UNa(1:end-1),'LineWidth',2);
xlabel('Clock time (h)');
ylabel('Urinary Na (mmol/min)');
% title('Urinary sodium excretion');
text(0.2,0.56,'B','FontSize',16)
grid on;
xlim([0 24]);

subplot(5,1,3);
plot(t_clock(1:end-1),GFR(1:end-1),'LineWidth',2);
xlabel('Clock time (h)');
ylabel('GFR (ml/min)');
% title('GFR');
text(0.2,4,'C','FontSize',16)
grid on;
xlim([0 24]);

subplot(5,1,[4,5]);
hold on;
h1 = plot(tt,rsna_mult,'LineWidth',1.5,'DisplayName','RSNA circ');
h2 = plot(tt,vas_mult,'LineWidth',1.5,'DisplayName','Vascular circ');
h3 = plot(tt,ren_mult,'LineWidth',1.5,'DisplayName','Renin circ');
h4 = plot(tt,ald_mult,'LineWidth',1.5,'DisplayName','Aldosterone circ');
h5 = plot(tt,tub_mult,'LineWidth',1.5,'DisplayName','Tubular Na circ');
h6 = plot(tt,rsna_sleep_mult,'--','LineWidth',1.5,'DisplayName','RSNA sleep');
h7 = plot(tt,vas_sleep_mult,'--','LineWidth',1.5,'DisplayName','Vascular sleep');
xlabel('Clock time (h)');
ylabel('Multiplier');
% title('Imposed circadian and sleep/wake multipliers');
text(0.2,1.17,'D','FontSize',16)
yl = ylim;
ylim = ([yl(1) 1.2]);
xlim([0 24]);
patch([0 6 6 0], [yl(1) yl(1) yl(2)-0.001 yl(2)-0.001], 'black', ...
      'FaceAlpha', 0.2, 'EdgeColor', 'none');
patch([20 24 24 20], [yl(1) yl(1) yl(2)-0.001 yl(2)-0.001], 'black', ...
      'FaceAlpha', 0.2, 'EdgeColor', 'none');grid on;
legend([h1,h2,h3,h4,h5,h6,h7],'Location','southoutside');

%% Save output

save('study1_calibrated_dipper_baseline_relief_results.mat', ...
    't','x','t_clock','MAP','RSNA','UNa','GFR', ...
    'MAP_mean','MAP_amp','MAP_day','MAP_night','pct_dip','dip_status', ...
    'MAP_peak_time','MAP_trough_time', ...
    'UNa_peak_time','UNa_trough_time', ...
    'GFR_peak_time','GFR_trough_time', ...
    'UNa24','night_day_Na_ratio', ...
    'circ_rsna','circ_vas','circ_ren','circ_ald','circ_na','sleepwake','sleep_na_relief');
