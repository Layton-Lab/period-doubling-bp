% my_test_study4_salt_tubNa_2D_sweep.m
% Study 4: Salt intake x tubular Na rhythm amplitude sweep
%
% Outputs:
%   Figure 5: Salt x TubNa interaction
%
% Figure 5 panels:
%   A. Percent dip
%   B. Night/day UNa ratio
%   C. Mean MAP
%
% Notes:
%   - UNa is clamped to nonnegative before integration.
%   - Night/day UNa is computed using sum*dt.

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

%% Study 4 sweeps

Na_sweep  = [0.5 1.0 1.5 2.0];
amp_sweep = [0.00 0.25 0.50 0.75 1.00];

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

nNa = length(Na_sweep);
nAmp = length(amp_sweep);

MAPmean_mat = NaN(nNa,nAmp);
MAPamp_mat  = NaN(nNa,nAmp);
PctDip_mat  = NaN(nNa,nAmp);
UNa24_mat   = NaN(nNa,nAmp);
NightDayNa_mat = NaN(nNa,nAmp);

status_cell = cell(nNa,nAmp);

results = struct();
rr = 0;

%% Run 2D sweep

%% Run 2D sweep using continuation in Na intake
% For each TubNa rhythm scale, increase Na intake sequentially.
% The final state from the previous Na intake is used as the initial
% condition for the next Na intake.

for iAmp = 1:nAmp

    amp_scale = amp_sweep(iAmp);

    % Reset initial condition at the start of each TubNa amplitude branch
    x0_branch = x0;

    for iNa = 1:nNa

        scale_Na_intake = Na_sweep(iNa);

        fprintf('\n====================================================\n');
        fprintf('Na intake scale = %.2f, TubNa rhythm scale = %.2f\n', ...
            scale_Na_intake, amp_scale);
        fprintf('Continuation IC: previous Na level at same TubNa scale\n');
        fprintf('====================================================\n');

        circ_na = circ_na_base;
        circ_na(2) = circ_na_base(2) * amp_scale;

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
            [t,x] = ode15s(rhs, tspan, x0_branch, options);
        catch ME
            warning('Solver failed for Na=%.2f, TubNa=%.2f: %s', ...
                scale_Na_intake, amp_scale, ME.message);

            rr = rr + 1;
            results(rr).Na_scale = scale_Na_intake;
            results(rr).TubNa_scale = amp_scale;
            results(rr).status = 'Failed';

            status_cell{iNa,iAmp} = 'Failed';

            continue;
        end

        if t(end) < tspan(end)

            warning('Incomplete run for Na=%.2f, TubNa=%.2f. Ended at t=%.2f min.', ...
                scale_Na_intake, amp_scale, t(end));

            rr = rr + 1;
            results(rr).Na_scale = scale_Na_intake;
            results(rr).TubNa_scale = amp_scale;
            results(rr).status = 'Incomplete';

            status_cell{iNa,iAmp} = 'Incomplete';

            % Do not update continuation IC if incomplete
            continue;
        end

        % Update continuation initial condition for next Na intake
        x0_branch = x(end,:);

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

        MAPmean_mat(iNa,iAmp) = MAP_mean;
        MAPamp_mat(iNa,iAmp) = MAP_amp;
        PctDip_mat(iNa,iAmp) = pct_dip;
        UNa24_mat(iNa,iAmp) = UNa24;
        NightDayNa_mat(iNa,iAmp) = night_day_Na_ratio;
        status_cell{iNa,iAmp} = dip_status;

        %% Store struct

        rr = rr + 1;

        results(rr).Na_scale = scale_Na_intake;
        results(rr).TubNa_scale = amp_scale;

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

%% Summary table

fprintf('\n\n================ STUDY 4: SALT x TUBULAR Na RHYTHM SWEEP ================\n');

fprintf('%8s %10s %10s %10s %10s %10s %12s %14s %12s\n', ...
    'NaScale', ...
    'TubScale', ...
    'MAPmean', ...
    'MAPamp', ...
    'PctDip', ...
    'UNa24', ...
    'NightDayNa', ...
    'UNaPeak', ...
    'Status');

for rr2 = 1:length(results)

    if isfield(results(rr2),'MAP_mean')

        fprintf('%8.2f %10.2f %10.3f %10.3f %10.3f %10.2f %12.3f %14.2f %12s\n', ...
            results(rr2).Na_scale, ...
            results(rr2).TubNa_scale, ...
            results(rr2).MAP_mean, ...
            results(rr2).MAP_amp, ...
            results(rr2).pct_dip, ...
            results(rr2).UNa24, ...
            results(rr2).night_day_Na_ratio, ...
            results(rr2).UNa_peak_time, ...
            results(rr2).status);

    else

        fprintf('%8.2f %10.2f %10s %10s %10s %10s %12s %14s %12s\n', ...
            results(rr2).Na_scale, ...
            results(rr2).TubNa_scale, ...
            'NaN','NaN','NaN','NaN','NaN','NaN', ...
            results(rr2).status);

    end

end

%% Save data

save('study4_salt_tubNa_2D_sweep_results.mat', ...
    'results', ...
    'Na_sweep', ...
    'amp_sweep', ...
    'MAPmean_mat', ...
    'MAPamp_mat', ...
    'PctDip_mat', ...
    'UNa24_mat', ...
    'NightDayNa_mat', ...
    'status_cell', ...
    'circ_rsna','circ_vas','circ_ren','circ_ald','circ_na_base', ...
    'sleepwake','sleep_na_relief');

%% Figure 5: Salt x TubNa interaction

figure('Name','Figure 5: Salt x TubNa interaction', ...
        'Units','normalized','Position',[0.25 0.08 0.2 0.85]);
%     'Units','normalized','Position',[0.08 0.25 0.85 0.35]);

tiledlayout(3,1,'TileSpacing','compact','Padding','compact');

%% Panel A: Percent dipping

nexttile;
imagesc(amp_sweep,Na_sweep,PctDip_mat);
set(gca,'YDir','normal','FontSize',13);
colorbar;
xlabel('Tubular Na rhythm scale','FontSize',14);
ylabel('Na intake scale','FontSize',14);
title('A. Percent dip','FontSize',16);

hold on;
contour(amp_sweep,Na_sweep,PctDip_mat,[10 10],'k--','LineWidth',1.5);

%% Panel B: Night/day UNa ratio

nexttile;
imagesc(amp_sweep,Na_sweep,NightDayNa_mat);
set(gca,'YDir','normal','FontSize',13);
colorbar;
xlabel('Tubular Na rhythm scale','FontSize',14);
ylabel('Na intake scale','FontSize',14);
title('B. Night/day urinary Na','FontSize',16);

%% Panel C: Mean MAP

nexttile;
imagesc(amp_sweep,Na_sweep,MAPmean_mat);
set(gca,'YDir','normal','FontSize',13);
colorbar;
xlabel('Tubular Na rhythm scale','FontSize',14);
ylabel('Na intake scale','FontSize',14);
title('C. Mean MAP','FontSize',16);

%% Save figure

savefig('Figure5_salt_tubNa_interaction.fig');

try
    exportgraphics(gcf,'Figure5_salt_tubNa_interaction.png','Resolution',300);
    exportgraphics(gcf,'Figure5_salt_tubNa_interaction.pdf','ContentType','vector');
catch
    print(gcf,'Figure5_salt_tubNa_interaction','-dpng','-r300');
end

fprintf('\nSaved:\n');
fprintf('  Figure5_salt_tubNa_interaction.png\n');
fprintf('  Figure5_salt_tubNa_interaction.pdf\n');
fprintf('  study4_salt_tubNa_2D_sweep_results.mat\n');