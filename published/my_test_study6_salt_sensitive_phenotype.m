% my_test_study6_salt_sensitive_phenotype.m
% Study 6: Salt-sensitive phenotype and circadian tubular Na timing
%
% Outputs:
%   Figure 7: Salt-sensitive vulnerability to TubNa misalignment
%   Table 7: Salt-sensitive phenotype summary
%
% Figure 7 panels:
%   A. Percent dip vs salt-sensitive reabsorption multiplier
%   B. Mean MAP vs salt-sensitive reabsorption multiplier
%   C. Night/day UNa ratio vs salt-sensitive reabsorption multiplier
%   D. Representative MAP traces
%   E. Representative urinary Na traces
%   F. Dipper/non-dipper status map
%
% Notes:
%   - UNa is clamped to nonnegative before integration.
%   - Night/day UNa is computed using sum*dt.
%   - Main comparison: aligned TubNa phase = 4 h vs misaligned phase = 20 h.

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

scale_K_intake = 1.0;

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

circ_rsna = [1, 0.10, 12, 24];
circ_vas  = [1, 0.13, 14, 24];
circ_ren  = [1, 0.20,  6, 24];
circ_ald  = [1, 0.20,  6, 24];

circ_na_base = [1, 0.06, 4, 24];

sleepwake = [1, 0.10, 0.20, 2, 4];
sleep_na_relief = [1, 0.25];

%% Study 6 sweep settings

Na_sweep = [1.0 1.5 2.0];

TubNa_phase_sweep = [4 20];   % aligned vs misaligned

SS_reab_mult_sweep = [1.00 1.02 1.04 1.06];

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

%% Storage

nSS = length(SS_reab_mult_sweep);
nNa = length(Na_sweep);
nPhase = length(TubNa_phase_sweep);

PctDip_mat = NaN(nSS,nNa,nPhase);
MAPmean_mat = NaN(nSS,nNa,nPhase);
MAPamp_mat = NaN(nSS,nNa,nPhase);
UNa24_mat = NaN(nSS,nNa,nPhase);
NightDayNa_mat = NaN(nSS,nNa,nPhase);
Status_mat = NaN(nSS,nNa,nPhase);   % 1 = dipper, 0 = non-dipper/reverse

status_cell = cell(nSS,nNa,nPhase);

results = struct();
rr = 0;

MAP_traces = cell(nSS,nNa,nPhase);
UNa_traces = cell(nSS,nNa,nPhase);
GFR_traces = cell(nSS,nNa,nPhase);
time_traces = cell(nSS,nNa,nPhase);

%% Run simulations

for iSS = 1:nSS

    SS_reab_mult = SS_reab_mult_sweep(iSS);

    for iNa = 1:nNa

        scale_Na_intake = Na_sweep(iNa);

        for ip = 1:nPhase

            tub_phase = TubNa_phase_sweep(ip);

            fprintf('\n====================================================\n');
            fprintf('SS reab mult = %.2f, Na intake = %.2f, TubNa phase = %.2f h\n', ...
                SS_reab_mult, scale_Na_intake, tub_phase);
            fprintf('====================================================\n');

            circ_na = circ_na_base;
            circ_na(3) = tub_phase;

            % Salt-sensitive phenotype:
            % Increase effective tubular Na reabsorption parameters.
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

                warning('Solver failed: SS %.2f, Na %.2f, phase %.2f: %s', ...
                    SS_reab_mult, scale_Na_intake, tub_phase, ME.message);

                rr = rr + 1;
                results(rr).SS_reab_mult = SS_reab_mult;
                results(rr).Na_scale = scale_Na_intake;
                results(rr).TubNa_phase = tub_phase;
                results(rr).status = 'Failed';

                status_cell{iSS,iNa,ip} = 'Failed';

                continue;

            end

            if t(end) < tspan(end)

                warning('Incomplete run: SS %.2f, Na %.2f, phase %.2f ended at %.2f min.', ...
                    SS_reab_mult, scale_Na_intake, tub_phase, t(end));

                rr = rr + 1;
                results(rr).SS_reab_mult = SS_reab_mult;
                results(rr).Na_scale = scale_Na_intake;
                results(rr).TubNa_phase = tub_phase;
                results(rr).status = 'Incomplete';

                status_cell{iSS,iNa,ip} = 'Incomplete';

                continue;

            end

            %% Extract final day

            time_days = t/(60*24);
            last_day = time_days >= (days-1);

            clock_hour = mod(t/60,24);
            t_clock = clock_hour(last_day);
            t_final = t(last_day);

            MAP = x(last_day,42);

            % Clamp urinary sodium excretion to nonnegative.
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
                dip_numeric = 1;
            elseif pct_dip >= 0
                dip_status = 'Non-dipper';
                dip_numeric = 0;
            else
                dip_status = 'Reverse dipper';
                dip_numeric = 0;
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

            dt = mean(diff(t_final));

            UNa24 = sum(UNa)*dt;

            UNa_day = sum(UNa(day_ind))*dt;
            UNa_night = sum(UNa(night_ind))*dt;

            if UNa_day > 0
                night_day_Na_ratio = UNa_night / UNa_day;
            else
                night_day_Na_ratio = NaN;
            end

            %% Store matrices

            PctDip_mat(iSS,iNa,ip) = pct_dip;
            MAPmean_mat(iSS,iNa,ip) = MAP_mean;
            MAPamp_mat(iSS,iNa,ip) = MAP_amp;
            UNa24_mat(iSS,iNa,ip) = UNa24;
            NightDayNa_mat(iSS,iNa,ip) = night_day_Na_ratio;
            Status_mat(iSS,iNa,ip) = dip_numeric;

            status_cell{iSS,iNa,ip} = dip_status;

            %% Store traces

            MAP_traces{iSS,iNa,ip} = MAP;
            UNa_traces{iSS,iNa,ip} = UNa;
            GFR_traces{iSS,iNa,ip} = GFR;
            time_traces{iSS,iNa,ip} = t_clock;

            %% Store struct

            rr = rr + 1;

            results(rr).SS_reab_mult = SS_reab_mult;
            results(rr).Na_scale = scale_Na_intake;
            results(rr).TubNa_phase = tub_phase;

            results(rr).MAP_mean = MAP_mean;
            results(rr).MAP_amp = MAP_amp;
            results(rr).MAP_day = MAP_day;
            results(rr).MAP_night = MAP_night;
            results(rr).pct_dip = pct_dip;
            results(rr).status = dip_status;

            results(rr).MAP_peak_time = MAP_peak_time;
            results(rr).MAP_trough_time = MAP_trough_time;

            results(rr).UNa_peak_time = UNa_peak_time;
            results(rr).UNa_trough_time = UNa_trough_time;

            results(rr).GFR_peak_time = GFR_peak_time;
            results(rr).GFR_trough_time = GFR_trough_time;

            results(rr).UNa24 = UNa24;
            results(rr).UNa_day = UNa_day;
            results(rr).UNa_night = UNa_night;
            results(rr).night_day_Na_ratio = night_day_Na_ratio;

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
    end
end

%% Build Table 7

SS_col = [];
Na_col = [];
Phase_col = [];
MAPmean_col = [];
MAPamp_col = [];
MAPday_col = [];
MAPnight_col = [];
PctDip_col = [];
UNa24_col = [];
NightDayNa_col = [];
Status_col = {};

for r = 1:length(results)

    if isfield(results(r),'MAP_mean') && ~isempty(results(r).MAP_mean)

        SS_col(end+1,1) = results(r).SS_reab_mult;
        Na_col(end+1,1) = results(r).Na_scale;
        Phase_col(end+1,1) = results(r).TubNa_phase;

        MAPmean_col(end+1,1) = results(r).MAP_mean;
        MAPamp_col(end+1,1) = results(r).MAP_amp;
        MAPday_col(end+1,1) = results(r).MAP_day;
        MAPnight_col(end+1,1) = results(r).MAP_night;
        PctDip_col(end+1,1) = results(r).pct_dip;
        UNa24_col(end+1,1) = results(r).UNa24;
        NightDayNa_col(end+1,1) = results(r).night_day_Na_ratio;
        Status_col{end+1,1} = results(r).status;

    end

end

Table7 = table(SS_col,Na_col,Phase_col,MAPmean_col,MAPamp_col, ...
    MAPday_col,MAPnight_col,PctDip_col,UNa24_col,NightDayNa_col,Status_col, ...
    'VariableNames', {'SS_reab_mult','Na_scale','TubNa_phase', ...
    'MAP_mean','MAP_amp','MAP_day','MAP_night','Percent_dip', ...
    'UNa24','Night_day_UNa_ratio','Status'});

disp(' ');
disp('================ TABLE 7: SALT-SENSITIVE PHENOTYPE SUMMARY ================');
disp(Table7);

writetable(Table7,'Table7_salt_sensitive_phenotype_summary.csv');

%% Save data

save('study6_salt_sensitive_phenotype_results.mat', ...
    'results','Table7', ...
    'SS_reab_mult_sweep','Na_sweep','TubNa_phase_sweep', ...
    'PctDip_mat','MAPmean_mat','MAPamp_mat','UNa24_mat', ...
    'NightDayNa_mat','Status_mat','status_cell', ...
    'MAP_traces','UNa_traces','GFR_traces','time_traces', ...
    'circ_rsna','circ_vas','circ_ren','circ_ald','circ_na_base', ...
    'sleepwake','sleep_na_relief');

%% Figure 7
% Use Na = 2.0 as the main stress condition for the summary curves.
% Compare aligned phase 4h vs misaligned phase 20h.

Na_for_fig = 1.5;
[~,iNaFig] = min(abs(Na_sweep - Na_for_fig));

idx_phase_aligned = find(TubNa_phase_sweep == 4,1);
idx_phase_misaligned = find(TubNa_phase_sweep == 20,1);

pct_aligned = squeeze(PctDip_mat(:,iNaFig,idx_phase_aligned));
pct_misaligned = squeeze(PctDip_mat(:,iNaFig,idx_phase_misaligned));

map_aligned = squeeze(MAPmean_mat(:,iNaFig,idx_phase_aligned));
map_misaligned = squeeze(MAPmean_mat(:,iNaFig,idx_phase_misaligned));

ndna_aligned = squeeze(NightDayNa_mat(:,iNaFig,idx_phase_aligned));
ndna_misaligned = squeeze(NightDayNa_mat(:,iNaFig,idx_phase_misaligned));

figure('Name','Figure 7: Salt-sensitive vulnerability to TubNa misalignment', ...
    'Units','normalized','Position',[0.06 0.06 0.88 0.82]);

tiledlayout(2,3,'TileSpacing','compact','Padding','compact');

%% Panel A: Percent dip

nexttile;
hold on; grid on;

h(1) = plot(SS_reab_mult_sweep,pct_aligned,'o-','LineWidth',2,'MarkerSize',7, ...
    'DisplayName','Physiologic phase (4 h)');

h(2) = plot(SS_reab_mult_sweep,pct_misaligned,'s-','LineWidth',2,'MarkerSize',7, ...
    'DisplayName','Delayed phase (20 h)');

set(gca,"FontSize",14)

h(3) = yline(10,'--','10% threshold','LineWidth',1.5,'FontSize',14);

xlabel('Salt-sensitive reabsorption multiplier');
ylabel('Percent dip');
% title(sprintf('A. Dipping, Na scale %.1f',Na_sweep(iNaFig)));
text(1.002,17.7,'A','FontSize',16)
legend(h(1:2), 'Location','best');
xlim([1,1.06])

%% Panel B: Mean MAP

nexttile;
hold on; grid on;

plot(SS_reab_mult_sweep,map_aligned,'o-','LineWidth',2,'MarkerSize',7, ...
    'DisplayName','Physiologic phase (4 h)');

plot(SS_reab_mult_sweep,map_misaligned,'s-','LineWidth',2,'MarkerSize',7, ...
    'DisplayName','Delayed phase (20 h)');

set(gca,"FontSize",14)

xlabel('Salt-sensitive reabsorption multiplier');
ylabel('Mean MAP');
% title('B. Mean MAP');
text(1.002,95.8,'B','FontSize',16)
legend('Location','southeast');
xlim([1,1.06])

%% Panel C: Night/day UNa ratio

nexttile;
hold on; grid on;

plot(SS_reab_mult_sweep,ndna_aligned,'o-','LineWidth',2,'MarkerSize',7, ...
    'DisplayName','Physiologic phase (4 h)');

plot(SS_reab_mult_sweep,ndna_misaligned,'s-','LineWidth',2,'MarkerSize',7, ...
    'DisplayName','Delayed phase (20 h)');

set(gca,"FontSize",14)

xlabel('Salt-sensitive reabsorption multiplier');
ylabel('Night/day UNa ratio');
% title('C. Night/day urinary Na');
text(1.002,5.8,'C','FontSize',16)
legend('Location','best');
xlim([1,1.06])

%% Representative traces
% Show lowest and highest SS multiplier at high salt, aligned vs misaligned.

iSS_low = 1;
iSS_high = nSS;

%% Panel D: Representative MAP traces

nexttile;
hold on; grid on;

if ~isempty(MAP_traces{iSS_low,iNaFig,idx_phase_aligned})
    plot(time_traces{iSS_low,iNaFig,idx_phase_aligned}(1:end-1), ...
        MAP_traces{iSS_low,iNaFig,idx_phase_aligned}(1:end-1), ...
        'LineWidth',2,'DisplayName','SS low, 4h');
end

if ~isempty(MAP_traces{iSS_low,iNaFig,idx_phase_misaligned})
    plot(time_traces{iSS_low,iNaFig,idx_phase_misaligned}(1:end-1), ...
        MAP_traces{iSS_low,iNaFig,idx_phase_misaligned}(1:end-1), ...
        'LineWidth',2,'DisplayName','SS low, 20h');
end

if ~isempty(MAP_traces{iSS_high,iNaFig,idx_phase_aligned})
    plot(time_traces{iSS_high,iNaFig,idx_phase_aligned}(1:end-1), ...
        MAP_traces{iSS_high,iNaFig,idx_phase_aligned}(1:end-1), ...
        'LineWidth',2,'DisplayName','SS high, 4h');
end

if ~isempty(MAP_traces{iSS_high,iNaFig,idx_phase_misaligned})
    plot(time_traces{iSS_high,iNaFig,idx_phase_misaligned}(1:end-1), ...
        MAP_traces{iSS_high,iNaFig,idx_phase_misaligned}(1:end-1), ...
        'LineWidth',2,'DisplayName','SS high, 20h');
end

set(gca,"FontSize",14)

xlabel('Clock time (h)');
ylabel('MAP');
% title('D. Representative MAP');
text(0.2,104.1,'D','FontSize',16)
xlim([0 24]);
legend('Location','best');

%% Panel E: Representative UNa traces

nexttile;
hold on; grid on;

if ~isempty(UNa_traces{iSS_low,iNaFig,idx_phase_aligned})
    plot(time_traces{iSS_low,iNaFig,idx_phase_aligned}(1:end-1), ...
        UNa_traces{iSS_low,iNaFig,idx_phase_aligned}(1:end-1), ...
        'LineWidth',2,'DisplayName','SS low, 4h');
end

if ~isempty(UNa_traces{iSS_low,iNaFig,idx_phase_misaligned})
    plot(time_traces{iSS_low,iNaFig,idx_phase_misaligned}(1:end-1), ...
        UNa_traces{iSS_low,iNaFig,idx_phase_misaligned}(1:end-1), ...
        'LineWidth',2,'DisplayName','SS low, 20h');
end

if ~isempty(UNa_traces{iSS_high,iNaFig,idx_phase_aligned})
    plot(time_traces{iSS_high,iNaFig,idx_phase_aligned}(1:end-1), ...
        UNa_traces{iSS_high,iNaFig,idx_phase_aligned}(1:end-1), ...
        'LineWidth',2,'DisplayName','SS high, 4h');
end

if ~isempty(UNa_traces{iSS_high,iNaFig,idx_phase_misaligned})
    plot(time_traces{iSS_high,iNaFig,idx_phase_misaligned}(1:end-1), ...
        UNa_traces{iSS_high,iNaFig,idx_phase_misaligned}(1:end-1), ...
        'LineWidth',2,'DisplayName','SS high, 20h');
end

set(gca,"FontSize",14)

xlabel('Clock time (h)');
ylabel('Urinary Na');
% title('E. Representative urinary Na');
text(0.2,1.17,'E','FontSize',16)
xlim([0 24]);
legend('Location','best');

%% Panel F: Status map
% Show percent dip as heatmap for misaligned phase across salt and SS.
% Contour marks dipper threshold.

nexttile;

misaligned_pct = squeeze(PctDip_mat(:,:,idx_phase_misaligned));

imagesc(SS_reab_mult_sweep,Na_sweep,misaligned_pct');
set(gca,'YDir','normal','FontSize',14);

colorbar;
xlabel('Salt-sensitive reabsorption multiplier');
ylabel('Na intake scale');
% title('F. Misaligned phase: percent dip');
text(0.993,2.2,'F','FontSize',16)

hold on;
contour(SS_reab_mult_sweep,Na_sweep,misaligned_pct',[10 10],'k--','LineWidth',1.5);

%% Save figure

savefig('Figure7_salt_sensitive_vulnerability.fig');

try
    exportgraphics(gcf,'Figure7_salt_sensitive_vulnerability.png','Resolution',300);
    exportgraphics(gcf,'Figure7_salt_sensitive_vulnerability.pdf','ContentType','vector');
catch
    print(gcf,'Figure7_salt_sensitive_vulnerability','-dpng','-r300');
end

fprintf('\nSaved:\n');
fprintf('  Figure7_salt_sensitive_vulnerability.png\n');
fprintf('  Figure7_salt_sensitive_vulnerability.pdf\n');
fprintf('  Table7_salt_sensitive_phenotype_summary.csv\n');
fprintf('  study6_salt_sensitive_phenotype_results.mat\n');