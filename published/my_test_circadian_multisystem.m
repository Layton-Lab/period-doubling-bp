% my_test_circadian_multisystem.m
% Healthy young baseline simulation with circadian rhythms imposed on
% RSNA, direct vascular tone, renin secretion, aldosterone secretion/effect,
% and tubular sodium transport.
%
% The model time variable is in minutes.  Clock time is therefore t/60.
% RSNA forcing: N_rsna(t) = N_rsna0 * [1 + A*cos(2*pi*(clock_hour - phi)/24)]
% where phi is the clock hour at which baseline RSNA peaks.

clear all; close all; clc;

human = 1;
gg = 2;              % 1 = male, 2 = female
sex = gg - 1;
age = 40;            % healthy young/pre-menopausal baseline

if sex == 0
    IG = 'Human_IG_Data/human_male_ss_0_0_0_rsna1.mat';
else
    IG = 'Human_IG_Data/human_female_ss_0_0_0_rsna1.mat';
end

% Healthy baseline: no hypertension, normal Na/K intake, no drugs.
scale_Na_intake = 1.0;
scale_K_intake  = 1.0;
htn_rsna = 1; htn_renin = 1; htn_raa = 1; htn_ald = 1;
htn_ACE = 1; htn_chym = 1; htn_NEP = 1; htn_ACE2 = 1; htn_Ang24 = 1;
scale_gfr = 1.0;

m_RSNA = false; m_RAS = false; m_Reab = false;
f_RSNA = false; f_RAS = false; f_Reab = false;
y_RAS = false; y_RSNA = false; y_Reab = false; y_glom = false; y_vas = false;

% Circadian parameter set: [on/off, amplitude, peak clock time, period].
% These are intentionally modest first-pass values.  They are effective
% parameter modulations, not direct fits to measured concentrations.
% RSNA amplitude has been reduced from +/-25% to +/-7% so that RSNA does
% not have to generate the whole MAP rhythm by itself.
circ_rsna = [1, 0.07, 12, 24];  % baseline RSNA drive, peak midday
circ_vas  = [1, 0.06, 14, 24];  % direct systemic vascular resistance, peak afternoon
circ_ren  = [1, 0.20,  6, 24];  % renin secretion, peak early morning
circ_ald  = [1, 0.20,  6, 24];  % aldosterone target/effect, peak early morning
circ_na   = [1, 0.08,  4, 24];  % tubular Na reabsorption, peak late night/early morning

circ_rsna_A = circ_rsna(2); circ_rsna_phi = circ_rsna(3); circ_rsna_period = circ_rsna(4);
circ_vas_A  = circ_vas(2);  circ_vas_phi  = circ_vas(3);  circ_vas_period  = circ_vas(4);
circ_ren_A  = circ_ren(2);  circ_ren_phi  = circ_ren(3);  circ_ren_period  = circ_ren(4);
circ_ald_A  = circ_ald(2);  circ_ald_phi  = circ_ald(3);  circ_ald_period  = circ_ald(4);
circ_na_A   = circ_na(2);   circ_na_phi   = circ_na(3);   circ_na_period   = circ_na(4);

% Drug/treatment switches off.
kappa_ACEi = 0; kappa_ARB = 0; kappa_AngII = 0;
kappa_f = 0; kappa_f_md = 0; NSAID = 0;
myo_ind = 0; water_ind = 0;

% K model/default flags.
do_insulin = true; do_FF = true; MKX = 0; MKXslope = 0; alt_sim = false;

species = {'rat','human'};
gender = {'male','female'};

% Normal K diet defaults copied from my_test.m.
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
    K_PTreabsorb_param  = est*f_K_PTreabsorb_param + (1-est)*m_K_PTreabsorb_param;
end

% Parameters.
pars_BP = get_pars(species{human+1},gender{gg},age,'RSNA',htn_rsna,'R_aa',htn_raa,'Renin',htn_renin,'ALD',htn_ald, ...
    'low GFR',scale_gfr, 'RAS', [htn_ACE, htn_chym, htn_NEP, htn_ACE2, htn_Ang24], ...
    'm_Reab',m_Reab,'m_RAS',m_RAS,'f_Reab',f_Reab,'f_RAS',f_RAS,'y_Reab',y_Reab,'y_glom',y_glom,'y_vas',y_vas);

params_K = set_params(sex,age,scale_K_intake,m_Reab,f_Reab);
[pars_K,~] = pars2vector(params_K,0);

% Initial conditions.
SS_data_struct = load(IG,'SSdata');
SS_data_IG = SS_data_struct.SSdata;
if length(SS_data_IG) == 83
    SS_data_IG(84) = 0.126;  % water intake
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

% Simulate 7 days, output every 10 min. Ignore the first 2 days for summary
% statistics if you want to avoid start-up transients.
tchange = 0;
days = 7;
dt_out = 10;  % minutes
tspan = 0:dt_out:(days*24*60);

M = zeros(length(x0));
ind = [29 35 46 48 50 51 56 62 65 67 68 69 70 71 72 85:89];
for i=1:length(ind)
    M(ind(i),ind(i)) = 1;
end
M(46,44) = -3/4;  % a_baro, a_auto
M(50,34) = -0.2;

options = odeset('Mass',M,'RelTol',1e-2,'AbsTol',1e-3*ones(1,length(x0)));

[t,x] = ode15s(@(t,x) all_eqns(t,x,pars_BP,pars_K,sex,age,tchange, ...
    'ACEi',kappa_ACEi,'ARB',kappa_ARB,'AngII',kappa_AngII, ...
    'furosemide',[kappa_f,kappa_f_md],'NSAID',NSAID', ...
    'Impaired Myogenic Response',myo_ind,'Low Water Intake',water_ind, ...
    'SS', true, 'alt_sim', alt_sim, ...
    'do_MKX', [MKX, MKXslope], ...
    'do_insulin', do_insulin, ...
    'do_FF', do_FF, ...
    'high K', BP_PTreabsorb_param, ...
    'TGF_eff', K_PTreabsorb_param, ...
    'Na intake', scale_Na_intake, ...
    'm_RSNA', m_RSNA, 'f_RSNA', f_RSNA, 'f_Reab', f_Reab, ...
    'y_RSNA', y_RSNA, 'y_RAS', y_RAS, 'y_Reab', y_Reab, 'y_vas', y_vas, ...
    'Circadian RSNA', circ_rsna, ...
    'Circadian Vascular', circ_vas, ...
    'Circadian Renin', circ_ren, ...
    'Circadian Aldosterone', circ_ald, ...
    'Circadian Tubular Na', circ_na), ...
    tspan, x0, options);

% Extract variables of interest.
time_days = t/(60*24);
clock_hour = mod(t/60,24);
rsna = x(:,1);
map = x(:,42);
gfr = x(:,7);
phi_usod = x(:,27);
phi_u = x(:,83);
R_aa = x(:,73);
PRC = x(:,65);

% Imposed circadian multipliers for plotting.
rsna_drive = 1 + circ_rsna_A*cos(2*pi*(clock_hour - circ_rsna_phi)/circ_rsna_period);
vas_drive  = 1 + circ_vas_A *cos(2*pi*(clock_hour - circ_vas_phi )/circ_vas_period );
ren_drive  = 1 + circ_ren_A *cos(2*pi*(clock_hour - circ_ren_phi )/circ_ren_period );
ald_drive  = 1 + circ_ald_A *cos(2*pi*(clock_hour - circ_ald_phi )/circ_ald_period );
na_drive   = 1 + circ_na_A  *cos(2*pi*(clock_hour - circ_na_phi  )/circ_na_period  );

% Summary over the final 24 hours.
last_day = time_days >= (days-1);
fprintf('\nFinal-day summaries, healthy young baseline with multisystem circadian rhythms:\n');
fprintf('RSNA: mean %.4f, min %.4f, max %.4f\n', mean(rsna(last_day)), min(rsna(last_day)), max(rsna(last_day)));
fprintf('MAP:  mean %.4f, min %.4f, max %.4f mmHg, amplitude %.4f mmHg\n', ...
    mean(map(last_day)), min(map(last_day)), max(map(last_day)), max(map(last_day))-min(map(last_day)));
fprintf('GFR:  mean %.4f, min %.4f, max %.4f\n', mean(gfr(last_day)), min(gfr(last_day)), max(gfr(last_day)));
fprintf('Urinary Na flow: mean %.4f, min %.4f, max %.4f\n', mean(phi_usod(last_day)), min(phi_usod(last_day)), max(phi_usod(last_day)));

% Plot all days.
figure('Name','Multisystem circadian rhythms: all simulated days');
tiledlayout(4,1);
nexttile; plot(time_days, rsna_drive, 'LineWidth', 1.5); ylabel('RSNA drive'); grid on;
nexttile; plot(time_days, rsna, 'LineWidth', 1.5); ylabel('RSNA state'); grid on;
nexttile; plot(time_days, map, 'LineWidth', 1.5); ylabel('MAP'); grid on;
nexttile; plot(time_days, gfr, 'LineWidth', 1.5); ylabel('GFR'); xlabel('Time (days)'); grid on;

% Plot final day by clock time.
figure('Name','Multisystem circadian rhythms: final day by clock time');
tiledlayout(4,1);
nexttile; plot(clock_hour(last_day), rsna(last_day), 'LineWidth', 1.5); ylabel('RSNA'); grid on; xlim([0 24]);
nexttile; plot(clock_hour(last_day), map(last_day), 'LineWidth', 1.5); ylabel('MAP'); grid on; xlim([0 24]);
nexttile; plot(clock_hour(last_day), phi_usod(last_day), 'LineWidth', 1.5); ylabel('Urinary Na'); grid on; xlim([0 24]);
nexttile; plot(clock_hour(last_day), phi_u(last_day), 'LineWidth', 1.5); ylabel('Urine flow'); xlabel('Clock time (h)'); grid on; xlim([0 24]);

% Optional diagnostic plot: mechanisms downstream of RSNA.
figure('Name','Circadian forcing multipliers: final day');
tiledlayout(5,1);
nexttile; plot(clock_hour(last_day), rsna_drive(last_day), 'LineWidth', 1.5); ylabel('RSNA'); grid on; xlim([0 24]);
nexttile; plot(clock_hour(last_day), vas_drive(last_day),  'LineWidth', 1.5); ylabel('Vascular'); grid on; xlim([0 24]);
nexttile; plot(clock_hour(last_day), ren_drive(last_day),  'LineWidth', 1.5); ylabel('Renin'); grid on; xlim([0 24]);
nexttile; plot(clock_hour(last_day), ald_drive(last_day),  'LineWidth', 1.5); ylabel('Aldo'); grid on; xlim([0 24]);
nexttile; plot(clock_hour(last_day), na_drive(last_day),   'LineWidth', 1.5); ylabel('Tub Na'); xlabel('Clock time (h)'); grid on; xlim([0 24]);

figure('Name','Multisystem circadian downstream diagnostics: final day');
tiledlayout(4,1);
nexttile; plot(clock_hour(last_day), R_aa(last_day), 'LineWidth', 1.5); ylabel('R_{aa}'); grid on; xlim([0 24]);
nexttile; plot(clock_hour(last_day), PRC(last_day), 'LineWidth', 1.5); ylabel('PRC'); grid on; xlim([0 24]);
nexttile; plot(clock_hour(last_day), x(last_day,55), 'LineWidth', 1.5); ylabel('Aldosterone'); grid on; xlim([0 24]);
nexttile; plot(clock_hour(last_day), gfr(last_day), 'LineWidth', 1.5); ylabel('GFR'); xlabel('Clock time (h)'); grid on; xlim([0 24]);
