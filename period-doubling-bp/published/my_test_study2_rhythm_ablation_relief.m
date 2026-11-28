% my_test_rhythm_ablation_relief.m
% Study 2: Rhythm ablation with calibrated sleep/wake + natriuresis relief
%
% Outputs:
%   Figure 3: rhythm ablation summary
%   Table 3: rhythm ablation metrics
%
% Notes:
%   - UNa is clamped to nonnegative before integration.
%   - Night/day UNa is computed using sum*dt, not trapz over discontinuous subsets.

clear all; close all; clc;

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

%% Calibrated rhythms and sleep/wake

circ_rsna_base = [1, 0.10, 12, 24];
circ_vas_base  = [1, 0.13, 14, 24];
circ_ren_base  = [1, 0.20,  6, 24];
circ_ald_base  = [1, 0.20,  6, 24];
circ_na_base   = [1, 0.06,  4, 24];

sleepwake_base = [1, 0.10, 0.20, 2, 4];
sleep_na_relief_base = [1, 0.25];

%% Ablation cases

cases = {};

cases{end+1}.name = 'All rhythms';
cases{end}.shortname = 'Baseline';
cases{end}.use_RSNA = 1;
cases{end}.use_vascular = 1;
cases{end}.use_renin = 1;
cases{end}.use_aldo = 1;
cases{end}.use_tubNa = 1;
cases{end}.use_sleepwake = 1;
cases{end}.use_sleep_na_relief = 1;

cases{end+1}.name = 'No RSNA rhythm';
cases{end}.shortname = 'RSNA';
cases{end}.use_RSNA = 0;
cases{end}.use_vascular = 1;
cases{end}.use_renin = 1;
cases{end}.use_aldo = 1;
cases{end}.use_tubNa = 1;
cases{end}.use_sleepwake = 1;
cases{end}.use_sleep_na_relief = 1;

cases{end+1}.name = 'No vascular rhythm';
cases{end}.shortname = 'Vascular';
cases{end}.use_RSNA = 1;
cases{end}.use_vascular = 0;
cases{end}.use_renin = 1;
cases{end}.use_aldo = 1;
cases{end}.use_tubNa = 1;
cases{end}.use_sleepwake = 1;
cases{end}.use_sleep_na_relief = 1;

cases{end+1}.name = 'No renin rhythm';
cases{end}.shortname = 'Renin';
cases{end}.use_RSNA = 1;
cases{end}.use_vascular = 1;
cases{end}.use_renin = 0;
cases{end}.use_aldo = 1;
cases{end}.use_tubNa = 1;
cases{end}.use_sleepwake = 1;
cases{end}.use_sleep_na_relief = 1;

cases{end+1}.name = 'No aldosterone rhythm';
cases{end}.shortname = 'ALD';
cases{end}.use_RSNA = 1;
cases{end}.use_vascular = 1;
cases{end}.use_renin = 1;
cases{end}.use_aldo = 0;
cases{end}.use_tubNa = 1;
cases{end}.use_sleepwake = 1;
cases{end}.use_sleep_na_relief = 1;

cases{end+1}.name = 'No tubular Na rhythm';
cases{end}.shortname = 'TNa';
cases{end}.use_RSNA = 1;
cases{end}.use_vascular = 1;
cases{end}.use_renin = 1;
cases{end}.use_aldo = 1;
cases{end}.use_tubNa = 0;
cases{end}.use_sleepwake = 1;
cases{end}.use_sleep_na_relief = 1;

cases{end+1}.name = 'No sleep/wake';
cases{end}.shortname = 'Sleep/wake';
cases{end}.use_RSNA = 1;
cases{end}.use_vascular = 1;
cases{end}.use_renin = 1;
cases{end}.use_aldo = 1;
cases{end}.use_tubNa = 1;
cases{end}.use_sleepwake = 0;
cases{end}.use_sleep_na_relief = 1;

cases{end+1}.name = 'No sleep natriuresis relief';
cases{end}.shortname = 'Na relief';
cases{end}.use_RSNA = 1;
cases{end}.use_vascular = 1;
cases{end}.use_renin = 1;
cases{end}.use_aldo = 1;
cases{end}.use_tubNa = 1;
cases{end}.use_sleepwake = 1;
cases{end}.use_sleep_na_relief = 0;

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

%% Storage

results = struct();

nCases = length(cases);

MAP_traces = cell(nCases,1);
UNa_traces = cell(nCases,1);
GFR_traces = cell(nCases,1);
time_traces = cell(nCases,1);

%% Run ablation cases

for k = 1:nCases

    fprintf('\n====================================================\n');
    fprintf('%s\n', cases{k}.name);
    fprintf('====================================================\n');

    circ_rsna = circ_rsna_base;
    circ_vas  = circ_vas_base;
    circ_ren  = circ_ren_base;
    circ_ald  = circ_ald_base;
    circ_na   = circ_na_base;

    sleepwake = sleepwake_base;
    sleep_na_relief = sleep_na_relief_base;

    circ_rsna(1) = cases{k}.use_RSNA;
    circ_vas(1)  = cases{k}.use_vascular;
    circ_ren(1)  = cases{k}.use_renin;
    circ_ald(1)  = cases{k}.use_aldo;
    circ_na(1)   = cases{k}.use_tubNa;

    sleepwake(1) = cases{k}.use_sleepwake;
    sleep_na_relief(1) = cases{k}.use_sleep_na_relief;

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
        warning('Solver failed for case %s: %s', cases{k}.name, ME.message);
        results(k).name = cases{k}.name;
        results(k).shortname = cases{k}.shortname;
        results(k).status = 'Failed';
        continue;
    end

    if t(end) < tspan(end)
        warning('Incomplete run for case %s. Ended at t=%.2f min.', ...
            cases{k}.name, t(end));
        results(k).name = cases{k}.name;
        results(k).shortname = cases{k}.shortname;
        results(k).status = 'Incomplete';
        continue;
    end

    %% Extract final day

%     time_days = t/(60*24);
%     last_day = time_days >= (days-1);
%     clock_hour = mod(t/60,24);
%     t_clock = clock_hour(last_day);
% 
%     MAP = x(last_day,42);
%     % Clamp urinary Na excretion to nonnegative for diagnostic integration.
%     % Tiny negative values are numerical artifacts.
%     UNa = max(x(last_day,27),0);
%     GFR = x(last_day,18);

    time_days = t/(60*24);
    last_day = time_days >= (days-1) & time_days < days;
    
    t_final = t(last_day);
    t_clock = mod(t_final/60,24);
    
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

    %% Sodium integrals
    % Use sum*dt rather than trapz over disjoint day/night subsets.

    dt = mean(diff(t_final));

    UNa24 = sum(UNa)*dt;

    UNa_day = sum(UNa(day_ind))*dt;
    UNa_night = sum(UNa(night_ind))*dt;

    if UNa_day > 0
        night_day_Na_ratio = UNa_night / UNa_day;
    else
        night_day_Na_ratio = NaN;
    end

    %% Store traces

    time_traces{k} = t_clock;
    MAP_traces{k} = MAP;
    UNa_traces{k} = UNa;
    GFR_traces{k} = GFR;

    %% Store results

    results(k).name = cases{k}.name;
    results(k).shortname = cases{k}.shortname;
    results(k).status = dip_status;

    results(k).MAP_mean = MAP_mean;
    results(k).MAP_amp = MAP_amp;
    results(k).MAP_day = MAP_day;
    results(k).MAP_night = MAP_night;
    results(k).pct_dip = pct_dip;

    results(k).MAP_peak_time = MAP_peak_time;
    results(k).MAP_trough_time = MAP_trough_time;

    results(k).UNa_peak_time = UNa_peak_time;
    results(k).UNa_trough_time = UNa_trough_time;

    results(k).GFR_peak_time = GFR_peak_time;
    results(k).GFR_trough_time = GFR_trough_time;

    results(k).UNa24 = UNa24;
    results(k).UNa_day = UNa_day;
    results(k).UNa_night = UNa_night;
    results(k).night_day_Na_ratio = night_day_Na_ratio;

    %% Print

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

%% Build Table 3

case_names = {};
status_names = {};
MAPmean_col = [];
MAPamp_col = [];
MAPday_col = [];
MAPnight_col = [];
PctDip_col = [];
UNa24_col = [];
NightDayNa_col = [];

for k = 1:nCases

    if isfield(results(k),'MAP_mean')

        case_names{end+1,1} = results(k).name;
        MAPmean_col(end+1,1) = results(k).MAP_mean;
        MAPamp_col(end+1,1) = results(k).MAP_amp;
        MAPday_col(end+1,1) = results(k).MAP_day;
        MAPnight_col(end+1,1) = results(k).MAP_night;
        PctDip_col(end+1,1) = results(k).pct_dip;
        UNa24_col(end+1,1) = results(k).UNa24;
        NightDayNa_col(end+1,1) = results(k).night_day_Na_ratio;
        status_names{end+1,1} = results(k).status;

    end

end

Table3 = table(case_names, MAPmean_col, MAPamp_col, MAPday_col, ...
    MAPnight_col, PctDip_col, UNa24_col, NightDayNa_col, status_names, ...
    'VariableNames', {'Case','MAP_mean','MAP_amp','MAP_day','MAP_night', ...
    'Percent_dip','UNa24','Night_day_UNa_ratio','Status'});

disp(' ');
disp('================ TABLE 3: RHYTHM ABLATION SUMMARY ================');
disp(Table3);

writetable(Table3,'Table3_rhythm_ablation_summary.csv');

save('study2_rhythm_ablation_results.mat', ...
    'results','cases','Table3', ...
    'time_traces','MAP_traces','UNa_traces','GFR_traces');

%% Figure 3

valid = arrayfun(@(r) isfield(r,'MAP_mean'), results);

shortnames = {results(valid).shortname};
pctdip = [results(valid).pct_dip];
mapmean = [results(valid).MAP_mean];
nightdayna = [results(valid).night_day_Na_ratio];

xvals = 1:length(shortnames);

figure('Name','Figure 3: Study 2 rhythm ablation summary', ...
    'Units','normalized','Position',[0.1 0.1 0.75 0.75]);

tiledlayout(2,2,'TileSpacing','compact','Padding','compact');

%% Panel A: representative MAP traces

axA = nexttile;
hold(axA,'on'); grid(axA,'on');

selected_names = {'Baseline','Vascular','TNa','Sleep/wake'};

for s = 1:length(selected_names)

    idx = find(strcmp(shortnames,selected_names{s}));

    if ~isempty(idx)
        t_this = time_traces{idx};
        MAP_this = MAP_traces{idx};

        % Optional: close the curve visually at 24 h
        t_plot = [t_this; 24];
        MAP_plot = [MAP_this; MAP_this(1)];

        plot(t_plot, MAP_plot, 'LineWidth', 2, ...
            'DisplayName', selected_names{s});
    end

end

set(gca,'Fontsize',14)
xlabel('Clock time (h)');
ylabel('MAP');
% title('A. Representative MAP waveforms');
text(0.2,104,'A','Fontsize',16)
xlim([0 24]);
legend('Location','best');

%% Panel B: percent dipping

axB = nexttile;
hold(axB,'on'); grid(axB,'on');

bar(xvals,pctdip);
% yline(10,'--','10% dipper threshold','LineWidth',1.5);
yline(10,'--','','LineWidth',1.5);

set(gca,'XTick',xvals,'XTickLabel',shortnames,'XTickLabelRotation',35,'Fontsize',14);
ylabel('Percent dip');
% title('B. Percent dipping');
text(0.1,13.5,'B','Fontsize',16)

%% Panel C: mean MAP

axC = nexttile;
hold(axC,'on'); grid(axC,'on');

bar(xvals,mapmean);

set(gca,'XTick',xvals,'XTickLabel',shortnames,'XTickLabelRotation',35,'Fontsize',14);
ylabel('Mean MAP');
% title('C. Mean MAP');
text(0.1,97,'C','Fontsize',16)

%% Panel D: night/day urinary Na ratio

axD = nexttile;
hold(axD,'on'); grid(axD,'on');

bar(xvals,nightdayna);

set(gca,'XTick',xvals,'XTickLabel',shortnames,'XTickLabelRotation',35,'Fontsize',14);
ylabel('Night/day UNa ratio');
% title('D. Night/day urinary Na');
text(0.1,0.58,'D','Fontsize',16)
ylim([0 0.6]);

%% Save figure

savefig('Figure3_rhythm_ablation_summary.fig');

try
    exportgraphics(gcf,'Figure3_rhythm_ablation_summary.png','Resolution',300);
    exportgraphics(gcf,'Figure3_rhythm_ablation_summary.pdf','ContentType','vector');
catch
    print(gcf,'Figure3_rhythm_ablation_summary','-dpng','-r300');
end

fprintf('\nSaved:\n');
fprintf('  Figure3_rhythm_ablation_summary.png\n');
fprintf('  Figure3_rhythm_ablation_summary.pdf\n');
fprintf('  Table3_rhythm_ablation_summary.csv\n');
fprintf('  study2_rhythm_ablation_results.mat\n');