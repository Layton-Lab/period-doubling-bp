% This is a model of long-term model blood pressure regulation.
% It is adopted with modifications from Karaaslan 2005 and Leete 2018.

% This function file is to solve for the steady state solution in different scenarios.

% Input
% t        - time
% x        - variables
% x_p      - variable derivatives
% pars     - parameters
% tchange  - time at which to change RPP in simulation
% varargin - cell containing different scenarios and the corresponding parameters 
%            it is a variable length input argument

% Output
% f        - left hand side of f(t,x(t),x'(t);theta) = 0.

function f = bp_eqns(t,x,pars,age,tchange,varargin)

%% Retrieve species and sex identifier. 

spe_par = pars(1);
sex_par = pars(2);
if     spe_par == 1
    species = 'human';
elseif spe_par == 0
    species = 'rat';
end
% sex_par = 0;
if     sex_par == 1
    sex = 'male';
elseif sex_par == 0
    sex = 'female';
end

%% Retrieve species specific additional things.

if strcmp(species, 'rat')
    % Steady state variable values
    SSdata_input     = pars(end-92:end);
    pars(end-92:end) = '';
    
    % Fixed variable parameters
    fixed_var_pars  = pars(end-8:end);
    pars(end-8:end) = '';
end

% Scaling factors
% Rat value = Human value x SF
% Note: This includes conversion of units.
SF_S = pars(end-3); % sodium flow
SF_U = pars(end-2); % urine flow
SF_R = pars(end-1); % resistance
SF_V = pars(end  ); % volume

%% Default parameter inputs for changes in simulation.

% Drugs & treatment
kappa_AngII_inp = 0; % Ang II infusion rate fmol/ml/min
kappa_ACEi_inp  = 0; % ACE inhibitor %
kappa_ARB_inp   = 0; % Angiotensin receptor blocker %
kappa_f_inp     = 0; % Furosemide values. array of length 2
kappa_f_md_inp  = 0; % Furosemide values. array of length 2
NSAID           = 0; % NSAID indicator. O for none, 1 for normal, 2 for high dose.
denervation     = false;

% Renal perfusion pressure
RPP_ind = false; % Boolean for controlling renal perfusion pressure
RPP_per = 0    ; % Renal perfusion pressure mmHg

% Autoregulatory mechanisms
denerve     = false; % Boolean for unilateral renal denervation by fixing rsna = 1, which is baseline.
no_TGF      = false; % Boolean for canceling the tubuloglomerular feedback.
no_Myo      = false; % Boolean for canceling the myogenic response.
lin_Myo     = false; % Boolean for having linear myogenic response.
imp_Myo_ind = false; % Boolean for having impaired myogenic response.

% Water intake
fix_win     = false; % Boolean for fixing water intake.
low_win_ind = false; % Boolean for having low water intake.

% Sex specific mechanisms
m_RSNA = false; % Boolean for having male RSNA in the female model.
f_RSNA = false; % Boolean for having female RSNA in the male model.
f_Reab = false; % Boolean for having female tubular transport in the male model.
m_AT2R = false; % Boolean for having male effect of AT2R in the female model.
y_RSNA = false; % Boolean for having young RSNA in the old model.
y_RAS  = false; % Boolean for having young RAS in the old model.
y_Reab = false; % Boolean for having young renal transport in the old model.
y_vas  = false; % Boolean for having young renal vascular tone in the old model.

% PT Na and water reabsorption with a regular K diet
eta_ptsodreab_eq = pars(9 );
eta_dtsodreab_scale = 1;
B_twreab = 0.8;

scale_sodin = 1;

% Circadian RSNA options
% circ_rsna = [on/off, amplitude, peak_time_hours, period_hours]
% Time t is in minutes in this model, so it is converted to clock hours below.
circ_rsna_on = false;
circ_rsna_amp = 0;
circ_rsna_phi = 12;
circ_rsna_period = 24;

% Additional circadian rhythm options, each encoded as
% [on/off, amplitude, peak_time_hours, period_hours].
% These are effective parameter modulations, not direct state-variable fits.
circ_vas_on = false;   circ_vas_amp = 0;   circ_vas_phi = 14;   circ_vas_period = 24;
circ_ren_on = false;   circ_ren_amp = 0;   circ_ren_phi = 6;    circ_ren_period = 24;
circ_ald_on = false;   circ_ald_amp = 0;   circ_ald_phi = 6;    circ_ald_period = 24;
circ_na_on  = false;   circ_na_amp  = 0;   circ_na_phi  = 4;    circ_na_period  = 24;

% Sleep/wake autonomic modulation options. Encoded as
% [on/off, RSNA_drop, vascular_drop, sleep_center_hour, sleep_half_width_hours].
% The multiplier is 1 during wake and approximately (1 - drop) at the
% middle of the sleep interval. Default center 2 h, half-width 4 h gives
% a smooth sleep window from about 22:00 to 06:00.
sleepwake_on = false;
sleep_rsna_drop = 0;
sleep_vas_drop = 0;
sleep_center = 2;
sleep_halfwidth = 4;

% Optional sleep natriuresis relief. Encoded as [on/off, relief_fraction].
% This reduces the effective tubular Na reabsorption multiplier during sleep
% to prevent unrealistic near-zero nighttime urinary Na excretion while leaving
% RSNA/vascular sleep-wake modulation intact.
sleep_na_relief_on = false;
sleep_na_relief = 0;

%% Read and assign optional parameters.

% The odd inputs of varargin are strings for each scenario. The
% corresponding even inputs are the values for the effect parameters to
% modify something.

for i = 1:2:length(varargin)
    % Drugs
    if     strcmp(varargin{i},'AngII')
        kappa_AngII_inp = varargin{i + 1};
    elseif strcmp(varargin{i},'ACEi')
        kappa_ACEi_inp  = varargin{i + 1};
    elseif strcmp(varargin{i},'ARB')
        kappa_ARB_inp   = varargin{i + 1};
    elseif strcmp(varargin{i},'furosemide')
        f_dose          = varargin{i + 1};
        kappa_f_inp     = f_dose(1);
        kappa_f_md_inp  = f_dose(2);
    elseif strcmp(varargin{i},'NSAID')
        NSAID           = varargin{i + 1};
        
    % Renal perfusion pressure    
    elseif strcmp(varargin{i},'RPP')
        RPP_ind = true;
        RPP_per    = varargin{i + 1}{1};
        SSdata_fix = varargin{i + 1}{2};
        
    % Autoregulatory mechanisms    
    elseif strcmp(varargin{i},'Denerve')
        denerve     = varargin{i + 1}{1};
        SSdata_fix  = varargin{i + 1}{2};
    elseif strcmp(varargin{i},'No TGF')
        no_TGF      = varargin{i + 1};
    elseif strcmp(varargin{i},'No Myo')
        no_Myo      = varargin{i + 1};
    elseif strcmp(varargin{i},'Linear Myo')
        lin_Myo     = varargin{i + 1};
    elseif strcmp(varargin{i},'Impaired Myogenic Response')
        imp_Myo_ind = varargin{i+1};
        
    % Water intake    
    elseif strcmp(varargin{i},'Fixed Water Intake')
        fix_win     = varargin{i + 1}{1};
        SSdata_fix  = varargin{i + 1}{2};
    elseif strcmp(varargin{i},'Low Water Intake')
        low_win_ind = varargin{i+1};
        
    % Sex specific mechanisms    
    elseif strcmp(varargin{i},'m_RSNA') 
        m_RSNA = varargin{i + 1};
    elseif strcmp(varargin{i},'f_RSNA') 
        f_RSNA = varargin{i + 1};
    elseif strcmp(varargin{i},'f_Reab') 
        f_Reab = varargin{i + 1};
    elseif strcmp(varargin{i},'m_RSNA_m_Reab')
        m_RSNA = varargin{i + 1};
    elseif strcmp(varargin{i},'m_AT2R')
        m_AT2R = varargin{i + 1};

    % young vs. old females
    elseif strcmp(varargin{i},'y_Reab') 
        y_Reab = varargin{i + 1};
    elseif strcmp(varargin{i},'y_RSNA')
        y_RSNA = varargin{i + 1};
    elseif strcmp(varargin{i},'y_RAS')
        y_RAS = varargin{i + 1};
    elseif strcmp(varargin{i},'y_vas')
        y_vas = varargin{i + 1};

    % K diet effect
    elseif strcmp(varargin{i},'high K')
        temp             = varargin{i + 1};
        eta_ptsodreab_eq = temp(1);
        eta_dtsodreab_scale= temp(2);
        B_twreab         = temp(3);
    % Na intake scaling
    elseif strcmp(varargin{i},'Na intake')
        scale_sodin = varargin{i + 1};
    elseif strcmp(varargin{i},'Circadian RSNA')
        circ_rsna = varargin{i + 1};
        circ_rsna_on = logical(circ_rsna(1));
        circ_rsna_amp = circ_rsna(2);
        circ_rsna_phi = circ_rsna(3);
        circ_rsna_period = circ_rsna(4);
    elseif strcmp(varargin{i},'Circadian Vascular')
        circ_vas = varargin{i + 1};
        circ_vas_on = logical(circ_vas(1));
        circ_vas_amp = circ_vas(2);
        circ_vas_phi = circ_vas(3);
        circ_vas_period = circ_vas(4);
    elseif strcmp(varargin{i},'Circadian Renin')
        circ_ren = varargin{i + 1};
        circ_ren_on = logical(circ_ren(1));
        circ_ren_amp = circ_ren(2);
        circ_ren_phi = circ_ren(3);
        circ_ren_period = circ_ren(4);
    elseif strcmp(varargin{i},'Circadian Aldosterone')
        circ_ald = varargin{i + 1};
        circ_ald_on = logical(circ_ald(1));
        circ_ald_amp = circ_ald(2);
        circ_ald_phi = circ_ald(3);
        circ_ald_period = circ_ald(4);
    elseif strcmp(varargin{i},'Circadian Tubular Na')
        circ_na = varargin{i + 1};
        circ_na_on = logical(circ_na(1));
        circ_na_amp = circ_na(2);
        circ_na_phi = circ_na(3);
        circ_na_period = circ_na(4);
    elseif strcmp(varargin{i},'Sleep Wake')
        sleepwake = varargin{i + 1};
        sleepwake_on = logical(sleepwake(1));
        sleep_rsna_drop = sleepwake(2);
        sleep_vas_drop = sleepwake(3);
        if length(sleepwake) >= 4
            sleep_center = sleepwake(4);
        end
        if length(sleepwake) >= 5
            sleep_halfwidth = sleepwake(5);
        end
    elseif strcmp(varargin{i},'Sleep Natriuresis Relief')
        sleep_na_relief_vec = varargin{i + 1};
        sleep_na_relief_on = logical(sleep_na_relief_vec(1));
        if length(sleep_na_relief_vec) >= 2
            sleep_na_relief = sleep_na_relief_vec(2);
        end
    end
end

% Renal perfusion pressure
if RPP_ind
    if     t <  tchange
        RPP = SSdata_fix(42);
    elseif t >= tchange 
        RPP = RPP_per * tanh(5 * (t-tchange)) + SSdata_fix(42);
    end
end

% Drugs
deltat = 30; % minutes over which to continuously increase drug dose
if     t < tchange
    kappa_AngII = 0; 
    kappa_ACEi  = 0;
    kappa_ARB   = 0;
    kappa_f     = 0;
    kappa_f_md  = 0; 
elseif tchange <= t && t < (tchange  + deltat)
    kappa_AngII = kappa_AngII_inp / (deltat) * (t-tchange); 
    kappa_ACEi  = kappa_ACEi_inp  / (deltat) * (t-tchange);
    kappa_ARB   = kappa_ARB_inp   / (deltat) * (t-tchange);
    kappa_f     = kappa_f_inp     / (deltat) * (t-tchange);
    kappa_f_md  = kappa_f_md_inp  / (deltat) * (t-tchange);
elseif (tchange  + deltat) <= t 
    kappa_AngII = kappa_AngII_inp; 
    kappa_ACEi  = kappa_ACEi_inp ;
    kappa_ARB   = kappa_ARB_inp  ;
    kappa_f     = kappa_f_inp    ;
    kappa_f_md  = kappa_f_md_inp ;
end

%% Retrieve parameters by name.

N_rsna           = pars(3 );

% Circadian and sleep/wake multipliers.
%
% IMPORTANT: RSNA and vascular multipliers are mean-normalized over 24 h.
% Thus an ablation such as "No RSNA rhythm" removes the time-varying
% RSNA circadian component without changing the 24-h mean RSNA drive.
% This makes rhythm-ablation comparisons cleaner: timing/amplitude are
% changed, but the daily average effective drive is preserved.
clock_hour = mod(t/60,24);

% Instantaneous circadian multipliers.
mult_rsna_circ = 1;
mult_vas_circ  = 1;
mult_ren       = 1;
mult_ald       = 1;
mult_na        = 1;

if circ_rsna_on
    mult_rsna_circ = 1 + circ_rsna_amp * cos(2*pi*(clock_hour - circ_rsna_phi)/circ_rsna_period);
end
if circ_vas_on
    mult_vas_circ = 1 + circ_vas_amp * cos(2*pi*(clock_hour - circ_vas_phi)/circ_vas_period);
end
if circ_ren_on
    mult_ren = 1 + circ_ren_amp * cos(2*pi*(clock_hour - circ_ren_phi)/circ_ren_period);
end
if circ_ald_on
    mult_ald = 1 + circ_ald_amp * cos(2*pi*(clock_hour - circ_ald_phi)/circ_ald_period);
end
if circ_na_on
    mult_na = 1 + circ_na_amp * cos(2*pi*(clock_hour - circ_na_phi)/circ_na_period);
end

% % Instantaneous sleep/wake multipliers.
% mult_rsna_sleep = 1;
% mult_vas_sleep  = 1;
% sleep_gate = 0;
% 
% if sleepwake_on
%     sleep_dist = abs(mod(clock_hour - sleep_center + 12,24) - 12);
%     if sleep_dist <= sleep_halfwidth
%         sleep_gate = 0.5 * (1 + cos(pi * sleep_dist / sleep_halfwidth));
%     else
%         sleep_gate = 0;
%     end
%     mult_rsna_sleep = 1 - sleep_rsna_drop * sleep_gate;
%     mult_vas_sleep  = 1 - sleep_vas_drop  * sleep_gate;
% end

% Instantaneous sleep/wake gate and multipliers.
mult_rsna_sleep = 1;
mult_vas_sleep  = 1;

% Compute sleep gate whenever either sleep-wake autonomic modulation
% or sleep natriuresis relief is active.
sleep_gate = 0;
if sleepwake_on || sleep_na_relief_on
    sleep_dist = abs(mod(clock_hour - sleep_center + 12,24) - 12);
    if sleep_dist <= sleep_halfwidth
        sleep_gate = 0.5 * (1 + cos(pi * sleep_dist / sleep_halfwidth));
    else
        sleep_gate = 0;
    end
end

% Apply sleep-associated RSNA and vascular suppression only when sleepwake_on.
if sleepwake_on
    mult_rsna_sleep = 1 - sleep_rsna_drop * sleep_gate;
    mult_vas_sleep  = 1 - sleep_vas_drop  * sleep_gate;
end

% Optional relief of nighttime tubular Na reabsorption. This is intentionally
% applied after the intrinsic tubular circadian multiplier so that the model can
% retain a circadian transporter rhythm without completely suppressing nighttime
% urinary Na excretion.
if sleep_na_relief_on
    mult_na = mult_na * (1 - sleep_na_relief * sleep_gate);
end

% Raw combined multipliers.
mult_rsna_raw = mult_rsna_circ * mult_rsna_sleep;
mult_vas_raw  = mult_vas_circ  * mult_vas_sleep;

% Compute 24-h mean of the same raw multipliers on a clock-hour grid.
% This numerical mean handles phase-dependent overlap between the circadian
% sinusoid and the sleep/wake gate.
clock_grid = linspace(0,24,1001);
clock_grid = clock_grid(1:end-1);  % avoid duplicate 0/24 point

rsna_circ_grid = ones(size(clock_grid));
vas_circ_grid  = ones(size(clock_grid));

if circ_rsna_on
    rsna_circ_grid = 1 + circ_rsna_amp * cos(2*pi*(clock_grid - circ_rsna_phi)/circ_rsna_period);
end
if circ_vas_on
    vas_circ_grid = 1 + circ_vas_amp * cos(2*pi*(clock_grid - circ_vas_phi)/circ_vas_period);
end

rsna_sleep_grid = ones(size(clock_grid));
vas_sleep_grid  = ones(size(clock_grid));

if sleepwake_on
    sleep_dist_grid = abs(mod(clock_grid - sleep_center + 12,24) - 12);
    sleep_gate_grid = zeros(size(clock_grid));
    sleep_ind = sleep_dist_grid <= sleep_halfwidth;
    sleep_gate_grid(sleep_ind) = 0.5 * (1 + cos(pi * sleep_dist_grid(sleep_ind) / sleep_halfwidth));

    rsna_sleep_grid = 1 - sleep_rsna_drop * sleep_gate_grid;
    vas_sleep_grid  = 1 - sleep_vas_drop  * sleep_gate_grid;
end

mean_rsna_mult = mean(rsna_circ_grid .* rsna_sleep_grid);
mean_vas_mult  = mean(vas_circ_grid  .* vas_sleep_grid);

mult_rsna = mult_rsna_raw / mean_rsna_mult;
mult_vas  = mult_vas_raw  / mean_vas_mult;

N_rsna = N_rsna * mult_rsna;
R_aass           = pars(4 );
R_eass           = pars(5 );
P_B              = pars(6 );
P_go             = pars(7 );
C_gcf            = pars(8 );
% eta_ptsodreab_eq = pars(9 );
eta_dtsodreab_eq = pars(10);
eta_cdsodreab_eq = pars(11);
K_vd             = pars(12);
K_bar            = pars(13) * SF_R;
R_bv             = pars(14) * SF_R;
N_adhs_eq        = pars(15);
T_adh            = pars(16);
Phi_sodin_const  = pars(17);
N_als_eq         = pars(18);
C_K              = pars(19);
T_al             = pars(20);
N_rs             = pars(21);
X_PRCPRA         = pars(22);
h_renin          = pars(23);
h_AGT            = pars(24);
h_AngI           = pars(25);
h_AngII          = pars(26);
h_Ang17          = pars(27);
h_AngIV          = pars(28);
h_AT1R           = pars(29);
h_AT2R           = pars(30);
k_AGT            = pars(31);
c_ACE            = pars(32);
c_Chym           = pars(33);
c_NEP            = pars(34);
c_ACE2           = pars(35);
c_IIIV           = pars(36);
c_AT1R           = pars(37);
c_AT2R           = pars(38);
AT1R_eq          = pars(39);   %AT1R_eq = AT1R_eq * 2;
AT2R_eq          = pars(40);
Psi_AT2RAA_eq    = pars(41);
Psi_AT2REA_eq    = pars(42);
ALD_eq           = pars(43);

% Species specific parameters for water transport
if     strcmp(species, 'human')
pt_sod_reab_EQ   = pars(44);
dt_sod_reab_EQ   = pars(45);
cd_sod_reab_EQ   = pars(46);
A_twreab         = pars(47);
elseif strcmp(species, 'rat')
eta_ptwreab_eq   = pars(44);
eta_dtwreab_eq   = pars(45);
eta_cdwreab_eq   = pars(46);
end

%% Retrieve variables by name.

rsna          = x(1 ); 
alpha_map     = x(2 ); 
alpha_rap     = x(3 ); 
R_r           = x(4 ); 
beta_rsna     = x(5 ); 
Phi_rb        = x(6 ); 
Phi_gfilt     = x(7 ); 
P_f           = x(8 ); 
P_gh          = x(9 ); 
Sigma_tgf     = x(10); 
Phi_filsod    = x(11); 
Phi_ptsodreab = x(12); 
eta_ptsodreab = x(13); 
gamma_filsod  = x(14); 
gamma_at      = x(15); 
gamma_rsna    = x(16); 
Phi_mdsod     = x(17); 
Phi_dtsodreab = x(18); 
eta_dtsodreab = x(19); 
psi_al        = x(20); 
Phi_dtsod     = x(21); 
Phi_cdsodreab = x(22); 
eta_cdsodreab = x(23); 
lambda_dt     = x(24); 
lambda_anp    = x(25); 
lambda_al     = x(26); 
Phi_usod      = x(27); 
Phi_sodin     = x(28);
V_ecf         = x(29); 
V_b           = x(30); 
P_mf          = x(31); 
Phi_vr        = x(32); 
Phi_co        = x(33); 
P_ra          = x(34); 
vas           = x(35); 
vas_f         = x(36); 
vas_d         = x(37); 
R_a           = x(38); 
R_ba          = x(39); 
R_vr          = x(40); 
R_tp          = x(41); 
P_ma          = x(42); 
epsilon_aum   = x(43); 
a_auto        = x(44); 
a_chemo       = x(45); 
a_baro        = x(46); 
C_adh         = x(47);  
N_adh         = x(48);  
N_adhs        = x(49); 
delta_ra      = x(50); 
M_sod         = x(51); 
C_sod         = x(52); 
nu_mdsod      = x(53); 
nu_rsna       = x(54); 
C_al          = x(55); 
N_al          = x(56);  
N_als         = x(57); 
xi_ksod       = x(58); 
xi_map        = x(59); 
xi_at         = x(60); 
hatC_anp      = x(61); 
AGT           = x(62); 
nu_AT1        = x(63); 
R_sec         = x(64); 
PRC           = x(65); 
PRA           = x(66); 
AngI          = x(67); 
AngII         = x(68); 
AT1R          = x(69); 
AT2R          = x(70); 
Ang17         = x(71); 
AngIV         = x(72); 
R_aa          = x(73); 
R_ea          = x(74); 
Sigma_myo     = x(75); 
Psi_AT1RAA    = x(76); 
Psi_AT1REA    = x(77); 
Psi_AT2RAA    = x(78); 
Psi_AT2REA    = x(79); 

% Species specific variables for water transport
if     strcmp(species, 'human')
Phi_twreab    = x(80); 
mu_adh        = x(81); 
mu_Na         = x(82); 
Phi_u         = x(83); 
Phi_win       = x(84); 
elseif strcmp(species, 'rat')
Phi_ptwreab   = x(80); 
eta_ptwreab   = x(81);  
mu_ptsodreab  = x(82);  
Phi_mdu       = x(83);  
Phi_dtwreab   = x(84); 
eta_dtwreab   = x(85); 
mu_dtsodreab  = x(86); 
Phi_dtu       = x(87);  
Phi_cdwreab   = x(88); 
eta_cdwreab   = x(89); 
mu_cdsodreab  = x(90); 
mu_adh        = x(91); 
Phi_u         = x(92); 
Phi_win       = x(93); 
end

%% Differential algebraic equation system f(t,x,x') = 0.

f = zeros(length(x),1);

% compute parameters for estrogen regulation of RAS
[est,est_RAS] = estrogen(age);

if y_RAS
    est_RAS.Ren = 1;
    est_RAS.AGT = 1;
    est_RAS.ACE = 1;
    est_RAS.AT1R = 1;
    est_RAS.AT2R = 1;
end

% rsna
rsna0 = N_rsna * alpha_map * alpha_rap;
% [rsna0  N_rsna  alpha_map  alpha_rap]
if     (strcmp(sex,'male') && not(f_RSNA))
        f(1 ) = rsna - rsna0;
elseif strcmp(sex,'female') || f_RSNA
    if   m_RSNA
        f(1 ) = rsna - rsna0;
    else
        if y_RSNA %& rsna > 1
            f_exp = 1/rsna0;
        else
            f_exp = est*(1/rsna0)+(1-est);  % becomes more male-like as estrogen level declines
        end
        if denervation
            f_exp = 1/(rsna0^2);
        end
%       f(1 ) = rsna - rsna0^(1/rsna0);
        f(1 ) = rsna - rsna0^f_exp;
%         [rsna0 1/rsna0 est*(1/rsna0)+(1-est) est rsna0^f_exp rsna0^(est*(1/rsna0)+(1-est))]
    end
end
% alpha_map
if     strcmp(species, 'human')
    alphamap_a = 100;
elseif strcmp(species, 'rat')
    alphamap_a = fixed_var_pars(1);
end
f(2 ) = alpha_map - ( 0.5 + 1 / (1 + exp((P_ma - alphamap_a) / 15)) );
% alpha_rap
f(3 ) = alpha_rap - ( 1 - 0.008 * P_ra );
% R_r
f(4 ) = R_r - ( R_aa + R_ea );
% beta_rsna
if   denerve
    f(5 ) = beta_rsna - ( SSdata_fix(5) );
else
    f(5 ) = beta_rsna - ( 2 / (1 + exp(-3.16 * (rsna - 1))) );
end
% Phi_rb
if     RPP_ind
    f(6 ) = Phi_rb - ( RPP / R_r );
else
    f(6 ) = Phi_rb - ( P_ma / R_r );
end
% Phi_gfilt
f(7 ) = Phi_gfilt - ( P_f * C_gcf );
% P_f
f(8 ) = P_f - ( P_gh - (P_B + P_go) );
% f(8 ) = P_f - ((59.7-18-28)/59.7 * P_gh );
% P_gh
if     RPP_ind
    f(9 ) = P_gh - ( RPP - Phi_rb * R_aa );
else
    f(9 ) = P_gh - ( P_ma - Phi_rb * R_aa );
end
% Sigma_tgf
if     strcmp(species, 'human')
    if strcmp (sex, 'male')
        Sigmatgf_a = 3.859 * SF_S;
    else
       Sigmatgf_a = 2.0 * SF_S;
    end
elseif strcmp(species, 'rat')
    Sigmatgf_a = fixed_var_pars(2);
end
if     no_TGF
    f(10) = Sigma_tgf - ( 1 );
elseif NSAID == 1
    f(10) = Sigma_tgf - ( 0.644032 + 1.188073289 / (2.0285174154 + exp(((1-kappa_f_md) * Phi_mdsod - 3.859*SF_S)/(-0.9617*SF_S))));
elseif NSAID > 11
    f(10) = Sigma_tgf - ( 1 );
else  % normal TGF
    if strcmp (sex, 'male')
        f(10) = Sigma_tgf - ( 0.3408 + 3.449 / (3.88 + exp(((1-kappa_f_md) * Phi_mdsod - Sigmatgf_a) / (-0.9617 * SF_S) )) );
    else
        f(10) = Sigma_tgf - ( 0.3408 + 3.449 / (3.88 + exp(((1-kappa_f_md) * (3.24/5.51) * Phi_mdsod - Sigmatgf_a) / (-0.9617 * SF_S) )) );
    end
end
% Phi_filsod
f(11) = Phi_filsod - ( Phi_gfilt * C_sod );
% Phi_ptsodreab
f(12) = Phi_ptsodreab - ( Phi_filsod * eta_ptsodreab );
% eta_ptsodreab
f(13) = eta_ptsodreab - ( (1-kappa_f)* eta_ptsodreab_eq * mult_na * gamma_filsod * gamma_at * gamma_rsna );
% f(13) = eta_ptsodreab - ( (1-0.1*(scale_sodin-1)) * (1-kappa_f)* eta_ptsodreab_eq * gamma_filsod * gamma_at * gamma_rsna );
% gamma_filsod
if     strcmp(species, 'human')
    gammafilsod_a = 0.85; gammafilsod_b = 18;
elseif strcmp(species, 'rat')
    gammafilsod_a = 0.8 ; gammafilsod_b = fixed_var_pars(3);
end
f(14) = gamma_filsod - ( gammafilsod_a + 0.3 / (1 + exp((Phi_filsod - gammafilsod_b)/(138 * SF_S) )) );
% gamma_at
if     strcmp(species, 'human')
    gammaat_c = 2.6/2.3418; gammaat_d = 0.95; gammaat_a = 0.12 ; 
    gammaat_b = 2.3418;
elseif strcmp(species, 'rat')
    gammaat_c = 0.8017; gammaat_d = 0.92; gammaat_a = 0.136;
    gammaat_b = -1/(1-gammaat_c) * log(gammaat_a/(1-gammaat_d) - 1);
end
f(15) = gamma_at - ( gammaat_d + gammaat_a / (1 + exp(-gammaat_b * ((AT1R/AT1R_eq) - gammaat_c)) ) );
% gamma_rsna
if   denerve
    f(16) = gamma_rsna - ( SSdata_fix(16) );
else
    f(16) = gamma_rsna - ( 0.72 + 0.56 / (1 + exp((1 - rsna) / 2.18)) );
end
% Phi_mdsod
f(17) = Phi_mdsod - ( Phi_filsod - Phi_ptsodreab );
% Phi_dtsodreab
f(18) = Phi_dtsodreab - ( Phi_mdsod * eta_dtsodreab );
% eta_dtsodreab
% f(19) = eta_dtsodreab - ( eta_dtsodreab_eq * psi_al * eta_dtsodreab_scale );
f(19) = eta_dtsodreab - ( psi_al * min(1.0, eta_dtsodreab_eq * eta_dtsodreab_scale * mult_na) );
% psi_al
if     strcmp(species, 'human')
    f(20) = psi_al - (0.17 + 0.94/(1+exp((0.48 - 1.2*log(C_al))/0.88)));
elseif strcmp(species, 'rat')
    psial_b = 0.1; psial_d = 1.05 / psial_b; psial_a = (1 + psial_b) * psial_d;
    psial_c = -1/ALD_eq * log((psial_a / (1 + psial_d) - 1) / psial_b);
    f(20) = psi_al - ( psial_a / (1 + psial_b * exp(-psial_c * C_al)) - psial_d );
end
% Phi_dtsod
f(21) = Phi_dtsod - ( Phi_mdsod - Phi_dtsodreab );
% Phi_cdsodreab
f(22) = Phi_cdsodreab - ( Phi_dtsod * eta_cdsodreab );
% eta_cdsodreab
eta_cdsodreab0 = ( eta_cdsodreab_eq * mult_na * lambda_dt * lambda_anp * lambda_al);
if     strcmp(species, 'human')
    f(23) = eta_cdsodreab - ( eta_cdsodreab0 );
elseif strcmp(species, 'rat')
    etacd_a = 0.02;
    if     eta_cdsodreab0 <= eta_cdsodreab_eq + etacd_a
        f(23) = eta_cdsodreab - ( eta_cdsodreab0);
    elseif eta_cdsodreab0 > eta_cdsodreab_eq + etacd_a
        etacd_b = 12;
        etacd_c = (eta_cdsodreab_eq + etacd_a) - (1/etacd_b) * atanh((eta_cdsodreab_eq + etacd_a));
        f(23) = eta_cdsodreab - ( tanh(etacd_b * (eta_cdsodreab0 - etacd_c)) );
    end
end
% lambda_dt
if     strcmp(species, 'human')
    lambdadt_a = 0.82   ; lambdadt_b = 0.39         ;
    lambdadt_c = 1/0.375; lambdadt_d = 1.7625 * SF_S;
elseif strcmp(species, 'rat')
    lambdadt_a = 0.8;
    lambdadt_d = fixed_var_pars(4);
    lambdadt_b = 0.275; lambdadt_c = 2.3140;
end
f(24) = lambda_dt - ( lambdadt_a + lambdadt_b/ (1 + exp(lambdadt_c/SF_S * (Phi_dtsod - lambdadt_d)) ) );
% lambda_anp
f(25) = lambda_anp - ( -0.1 * hatC_anp + 1.1 );
% lambda_al
if     strcmp(species, 'human')
    lambdaal_a = 1/0.76;
elseif strcmp(species, 'rat')
    lambdaal_a = (ALD_eq^0.06);
end
f(26) = lambda_al - ( 1/lambdaal_a * C_al^0.06 );
% Phi_usod
if     strcmp(species, 'human')
    f(27) = Phi_usod - max(0,( Phi_dtsod - Phi_cdsodreab ));
elseif strcmp(species, 'rat')
    f(27) = Phi_usod -       ( Phi_dtsod - Phi_cdsodreab  );
end
% Phi_sodin
if     strcmp(species, 'human')
    sodin_E = 0.14; sodin_C = 0.14; sodin_D = 0.765; sodin_L = 0.1;
    sodin_B = (sodin_L*sodin_C - sodin_E*sodin_C +(sodin_E - 0.126)*sodin_C*ALD_eq^sodin_D)/(0.126-sodin_L);
    sodin_A = (0.126-sodin_E)*(sodin_B+sodin_C*ALD_eq^sodin_D);
    if strcmp(sex,'male')
        f(28) = Phi_sodin - scale_sodin * Phi_sodin_const; %max(0,sodin_A/(sodin_B+sodin_C*C_al^sodin_D)+sodin_E);
    else
        age_scaling = 1 - max(age-50,0)*0.005;  % 5% decline every decade after age 50
        f(28) = Phi_sodin - scale_sodin * 0.9*age_scaling*Phi_sodin_const; %(max(0,sodin_A/(sodin_B+sodin_C*C_al^sodin_D)+sodin_E));
    end    
elseif strcmp(species, 'rat')
    f(28) = Phi_sodin - ( Phi_sodin_const );
end
% V_ecf, ODE
% f(29) = V_ecf_p - ( Phi_win - Phi_u );
f(29) = ( Phi_win - Phi_u );
% V_b
if     strcmp(species, 'human')
    if strcmp (sex, 'male')
        f(30) = V_b - ( 0.325 * V_ecf );
    else
        f(30) = V_b - ( 0.325 * V_ecf );
    end
elseif strcmp(species, 'rat')
    f(30) = V_b - ( SF_V*( 4.5479 + 2.4312 / (1 + exp(-(V_ecf - 18.1128*SF_V) * (0.4744/SF_V) )) ) );
end
% P_mf
if strcmp(sex,'male')
    pmf_a = (7.4360/SF_V);
else
    pmf_a = 1.1*(7.4360/SF_V);
end
f(31) = P_mf - ( ( pmf_a * V_b - 30.18) * epsilon_aum );
% Phi_vr
f(32) = Phi_vr - ( (P_mf - P_ra) / R_vr );
% Phi_co
f(33) = Phi_co - ( Phi_vr );
% P_ra
if     strcmp(species, 'human')
    if     strcmp(sex,'male')
        pra_a =  0; %0.8268;
    elseif strcmp(sex,'female')
        pra_a =   0; %0.8245;
    end
    f(34) = P_ra - ( 0.2787 * exp(Phi_co * 0.2281 * SF_R) - pra_a );
elseif strcmp(species, 'rat')
    pra_a = 0.2787 * exp(SSdata_input(33) * 0.2281 * SF_R);
    pra_a = pra_a + 0.01 * pra_a;
    f(34) = P_ra - ( max( 0, 0.2787 * exp(Phi_co * 0.2281 * SF_R) - pra_a ) );
end
% vas, ODE
% f(35) = vas_p - ( 1 / 1000 * (vas_f - vas_d) );
f(35) = ( 1 / 1000 * (vas_f - vas_d) );
% vas_f
if     strcmp(species, 'human')
    if strcmp(sex, 'male')
        vasf_a = 0.4799;
    else
        vasf_a = 0.4799; %*1.15;
    end
elseif strcmp(species, 'rat')
    vasf_a = -1/SSdata_input(33) * log(1/11.312);
end
f(36) = vas_f - ( (11.312 * exp(-Phi_co * vasf_a)) / 100 );
% f(36), [vas_f, Phi_co, vasf_a], 
% vas_d
f(37) = vas_d - ( vas * K_vd );
% [f(37), vas_d, vas, K_vd]
% R_a
f(38) = R_a - ( R_ba * epsilon_aum );
% R_ba
f(39) = R_ba - ( K_bar / vas );
% R_vr
f(40) = R_vr - ( (8 * R_bv + R_a) / 31 );
% R_tp
f(41) = R_tp - ( mult_vas * ( R_a + R_bv ) );
% P_ma
f(42) = P_ma - ( Phi_co * R_tp );
% epsilon_aum
if     strcmp(species, 'human')
    epsilonaum_a = 1;
elseif strcmp(species, 'rat')
    epsilonaum_a = 4/5;
end
f(43) = epsilon_aum - ( epsilonaum_a * (a_chemo + a_baro) );
% a_auto
if     strcmp(species, 'human')
    aauto_a = 0.011;
elseif strcmp(species, 'rat')
    aauto_a = fixed_var_pars(5);
end
f(44) = a_auto - ( 3.0042 * exp(-aauto_a * P_ma) );
% a_chemo
f(45) = a_chemo - ( 1/4 * a_auto );
% a_baro, a_auto, ODE
% f(46) = a_baro_p - ( 3/4 * (a_auto_p - 0.0000667 * (a_baro - 1)) );
f(46) = ( 3/4 * (- 0.0000667 * (a_baro - 1)) );
% C_adh
f(47) = C_adh - ( 4 * N_adh );
% N_adh, ODE
% f(48) = N_adh_p - ( 1/T_adh * (N_adhs - N_adh) );
f(48) = ( 1/T_adh * (N_adhs - N_adh) );
% N_adhs
if     strcmp(species, 'human')
    Nadhs_a = 141;
elseif strcmp(species, 'rat')
    Nadhs_a = fixed_var_pars(6);
end
f(49) = N_adhs - ( N_adhs_eq * (max( 0, C_sod - Nadhs_a) + max( 0, epsilon_aum - 1 ) - delta_ra) / 3 );
% delta_ra, ODE
% f(50) = delta_ra_p - ( 0.2 * P_ra_p - 0.0007 * delta_ra );
f(50) = ( - 0.0007 * delta_ra );
% M_sod, ODE
% f(51) = M_sod_p - ( Phi_sodin - Phi_usod );
f(51) = ( Phi_sodin - Phi_usod );
% C_sod
f(52) = C_sod - ( M_sod / V_ecf );
% nu_mdsod
if     strcmp(species, 'human')
    if     strcmp(sex,'male')
        numdsod_a = 1.731 * SF_S;
    elseif strcmp(sex,'female')
%         numdsod_a = (est*1.637+(1-est)*0.3) * SF_S;
        numdsod_a = (est*2.25+(1-est)*0.3) * SF_S;
    end
elseif strcmp(species, 'rat')
    numdsod_a = fixed_var_pars(7);
end
if NSAID > 0
    f(53) = nu_mdsod - ( 0.2262 + 83.4095/ (77.6196 + exp(((1-kappa_f_md) * Phi_mdsod - numdsod_a) / (0.6056 * SF_S) )) );
else
    f(53) = nu_mdsod - ( 0.2262 + 28.04  / (11.56   + exp(((1-kappa_f_md) * Phi_mdsod - numdsod_a) / (0.6056 * SF_S) )) );
end
% nu_rsna
if     strcmp(species, 'human')
    nursna_a = 0.8667;
elseif strcmp(species, 'rat')
    nursna_a = 0.8662;
end
if   denerve
    f(54) = nu_rsna - ( SSdata_fix(54) );
else
    f(54) = nu_rsna - ( 1.822 - 2.056 / (1.358 + exp(rsna - nursna_a)) );
end
% C_al
if     strcmp(species, 'human')
    f(55) = C_al - ( max( 1, N_al * ALD_eq ) );
elseif strcmp(species, 'rat')
    f(55) = C_al - (         N_al * ALD_eq   );
end
% N_al, ODE
% f(56) = N_al_p - ( 1/T_al * (N_als - N_al) );
f(56) = ( 1/T_al * (N_als - N_al) );
% N_als
f(57) = N_als - ( mult_ald * N_als_eq * xi_ksod * xi_map * xi_at );
% if strcmp(sex,'female')
%     f(57) = N_als - ( N_als_eq );
% end
% xi_ksod
if     strcmp(species, 'human')
    if strcmp(sex,'male')
        C_K_ref = 4.2;
        xi_ksod_par = 6;
    else
%         C_K_ref = 4.1;
        C_K_ref = 4.0;
        xi_ksod_par = 6;
    end
    f(58) = xi_ksod - ( max( 0, (C_K / C_sod) / (C_K_ref/144/(xi_ksod_par+1)) - xi_ksod_par ) );
elseif strcmp(species, 'rat')
    f(58) = xi_ksod - ( 5 / ( 1 + exp(0.265 * (C_sod/C_K - fixed_var_pars(8))) ) ); 
end

% xi_map
if P_ma <= 100
    f(59) = xi_map - ( (1/exp(-0.0425 * 100)) * exp(-0.0425 * P_ma) );
else
    f(59) = xi_map - ( 1 );
end
% xi_at
if     strcmp(species, 'human')
    if strcmp(sex,'male')
        xiat_a = 0.47; 
    else
        xiat_a = 0.47; 
    end
    xiat_b = 2.4; xiat_c = 1.5*1.301/0.8;
    xiat_d = 2.82/0.8/xiat_c;
    if strcmp(sex,'female')
        xiat_d = xiat_d - 0.4;
%     if strcmp(sex,'female')
%             xiat_c = 10*xiat_c;
%     end
elseif strcmp(species, 'rat')
    xiat_a = 0.2; xiat_b = 1.7 - xiat_a; xiat_c = 4.9;
    xiat_d = 1 + 1/xiat_c * log(xiat_b/(1-xiat_a) - 1);
    end
f(60) = xi_at - ( xiat_a + xiat_b / (1 + exp(-xiat_c * ((AT1R/AT1R_eq) - xiat_d)) ) );
% hatC_anp
f(61) = hatC_anp - ( 7.4052 - 6.554 / (1 + exp(P_ra - 3.762)) ); 

% AGT, ODE
% f(62) = AGT_p - ( k_AGT - PRA - log(2)/h_AGT * AGT );
f(62) = ( est_RAS.AGT * k_AGT - PRA - log(2)/h_AGT * AGT );
% nu_AT1
if     strcmp(species, 'human')
    f(63) = nu_AT1 - ( 10^(0.0102 - 0.95 * log10(AT1R / AT1R_eq)) );
elseif strcmp(species, 'rat')
    f(63) = nu_AT1 - ( (AT1R / AT1R_eq)^(-0.95) );
end
% R_sec
f(64) = R_sec - ( mult_ren * est_RAS.Ren * N_rs * nu_mdsod * nu_rsna * nu_AT1 );
% PRC, ODE
% f(65) = PRC_p - ( R_sec - log(2)/h_renin * PRC );
f(65) = ( R_sec - log(2)/h_renin * PRC );
% PRA, X_PRCPRA = 1.0167
% f(66) = PRA - ( PRC * X_PRCPRA );
f(66) = PRA - ( PRC * X_PRCPRA * 2 * (AGT/(AGT + 520385*(0.7+0.3*est))) );
% AngI, ODE
% f(67) = AngI_p - ( PRA - ((1-kappa_ACEi) * c_ACE + c_Chym + c_NEP) * AngI - log(2)/h_AngI * AngI );
f(67) = ( PRA - ((1-kappa_ACEi) * est_RAS.ACE * c_ACE + c_Chym + c_NEP) * AngI - log(2)/h_AngI * AngI );
% AngII, ODE
% f(68) = AngII_p - ( kappa_AngII + ((1-kappa_ACEi) * c_ACE + c_Chym) * AngI - (c_ACE2 + c_IIIV + (1-kappa_ARB) * c_AT1R + c_AT2R) * AngII - log(2)/h_AngII * AngII );
f(68) = ( kappa_AngII + ((1-kappa_ACEi) * est_RAS.ACE * c_ACE + c_Chym) * AngI - (c_ACE2 + c_IIIV + (1-kappa_ARB) * est_RAS.AT1R * c_AT1R + est_RAS.AT2R * c_AT2R) * AngII - log(2)/h_AngII * AngII );
% AT1R, ODE
% f(69) = AT1R_p - ( (1-kappa_ARB) * c_AT1R * AngII - log(2)/h_AT1R * AT1R );
f(69) = ( (1-kappa_ARB) * est_RAS.AT1R * c_AT1R * AngII - log(2)/h_AT1R * AT1R );
% AT2R, ODE
% f(70) = AT2R_p - ( c_AT2R * AngII - log(2)/h_AT2R * AT2R );
f(70) = ( est_RAS.AT2R * c_AT2R * AngII - log(2)/h_AT2R * AT2R );
% Ang17, ODE
% f(71) = Ang17_p - ( c_NEP * AngI + c_ACE2 * AngII - log(2)/h_Ang17 * Ang17 );
f(71) = ( c_NEP * AngI + c_ACE2 * AngII - log(2)/h_Ang17 * Ang17 );
% AngIV, ODE
% f(72) = AngIV_p - ( c_IIIV * AngII - log(2)/h_AngIV * AngIV );
f(72) = ( c_IIIV * AngII - log(2)/h_AngIV * AngIV );
% R_aa
if y_vas
    f(73) = R_aa - ( R_aass * beta_rsna * Sigma_tgf * Sigma_myo * Psi_AT1RAA * Psi_AT2RAA );
else
    change = beta_rsna * Sigma_tgf * Sigma_myo * Psi_AT1RAA * Psi_AT2RAA;
    if or(change > 1, age <= 50) 
        f(73) = R_aa - ( R_aass * change );
    else
%        f(73) = R_aa - ( R_aass * (1+(change-1) / (1+0.01*(age-50))));
        f(73) = R_aa - ( R_aass * (1+(change-1) / (1+0.5*(1-est))));
    end
%     f(73) = R_aa - ( R_aass * (1 + 0.1* max(0, beta_rsna * Sigma_tgf * Sigma_myo * Psi_AT1RAA * Psi_AT2RAA - 1) ));
%     f(73) = R_aa - min(2,(1 + 0.1*max(0,age-50)))*( R_aass * beta_rsna * Sigma_tgf * Sigma_myo * Psi_AT1RAA * Psi_AT2RAA );
end
% f(73) = R_aa - ( R_aass * 0.9130 * Sigma_tgf );
% R_ea
if y_vas
     f(74) = R_ea - ( R_eass * Psi_AT1REA * Psi_AT2REA );
else
    change = Psi_AT1REA * Psi_AT2REA;
%     f(74) = R_ea - ( R_eass * Psi_AT1REA * Psi_AT2REA );
% else
    f(74) = R_ea - ( R_eass * (1+(change-1) / (1+0.2*0.5*(1-est))));
%     f(74) = R_ea - min(1.5,(1 + 0.05*max(0,age-50)))*( R_eass * Psi_AT1REA * Psi_AT2REA );
end
% Sigma_myo
if     strcmp(species, 'human')
    if imp_Myo_ind
        sigmamyo_a = 1.2; sigmamyo_b = 0.3;
    else
        sigmamyo_a = 0.9; sigmamyo_b = 1.0;
    end 
    sigmamyo_d = 0.9;
    sigmamyo_c = 9;
    sigmamyo_e = 62;
elseif strcmp(species, 'rat')
    sigmamyo_a = 0.75; sigmamyo_b = 1.2; 
    sigmamyo_d = 0.6;
    sigmamyo_c = sigmamyo_b / (1-sigmamyo_a) - 1;
    sigmamyo_e = fixed_var_pars(9);
end
if     no_Myo
    f(75) = Sigma_myo - ( 1 );
elseif lin_Myo
    f(75) = Sigma_myo - ( 5 * (P_gh / sigmamyo_e - 1) + 1 );
else
    f(75) = Sigma_myo - ( sigmamyo_a + sigmamyo_b / ( 1 + sigmamyo_c * exp(-sigmamyo_d * (P_gh - sigmamyo_e)) ) );
end
% Psi_AT1RAA
% f(76) = Psi_AT1RAA - ( 0.8   + 0.2092 * (AT1R / AT1R_eq) - 0.0092 / (AT1R / AT1R_eq) );
f(76) = Psi_AT1RAA - ( 0.8-1.5*0.1070   + 2.5*0.2092 * (AT1R / AT1R_eq) - 0.0092 / (AT1R / AT1R_eq) );
% Psi_AT1REA
f(77) = Psi_AT1REA - ( 0.925 + 0.0835 * (AT1R / AT1R_eq) - 0.0085 / (AT1R / AT1R_eq) );
% Psi_AT2RAA
if     strcmp(species, 'human')
    psiat2raa_a = 0.9;
    psiat2raa_b = 1 - psiat2raa_a;
    psiat2raa_c = 1;
elseif strcmp(species, 'rat')
    psiat2raa_a = 0.75;
    psiat2raa_b = 1 - psiat2raa_a;
    psiat2raa_c = 0.15;
end
if     strcmp(sex,'male') 
        f(78) = Psi_AT2RAA - ( 1 );
elseif strcmp(sex,'female')
%     if   or(m_AT2R, age>50)
    if   or(m_AT2R, and(age>50,not(y_RAS)))
        f(78) = Psi_AT2RAA - ( 1 );
    else
        f(78) = Psi_AT2RAA - ( Psi_AT2RAA_eq * (psiat2raa_a + psiat2raa_b * exp(-psiat2raa_c * (AT2R/AT2R_eq - 1))) );
    end
end
% Psi_AT2REA
if     strcmp(species, 'human')
    psiat2rea_a = 0.9;
    psiat2rea_b = 1 - psiat2rea_a;
    psiat2rea_c = 1;
elseif strcmp(species, 'rat')
    psiat2rea_a = 0.8;
    psiat2rea_b = 1 - psiat2rea_a;
    psiat2rea_c = 0.15;
end
if     strcmp(sex,'male')
        f(79) = Psi_AT2REA - ( 1 );
elseif strcmp(sex,'female')
%     if  or(m_AT2R, age>50)
    if   or(m_AT2R, and(age>50,not(y_RAS)))
        f(79) = Psi_AT2REA - ( 1 );
    else
        f(79) = Psi_AT2REA - ( Psi_AT2REA_eq * (psiat2rea_a + psiat2rea_b * exp(-psiat2rea_c * (AT2R/AT2R_eq - 1))) );
    end    
end

if     strcmp(species, 'human')
    % Phi_twreab
    if strcmp(sex, 'male') && not(f_Reab)
%        f(80) = Phi_twreab - ( A_twreab - 0.001* 1/(mu_adh) + (B_twreab + 0.08 * tanh( 8.5 * (mu_Na-1)) ) * Phi_gfilt );
        f(80) = Phi_twreab - ( A_twreab - 0.001* 1/(mu_adh) + (B_twreab + 0.08 * tanh( 8.5 * (1.0845-1)) ) * Phi_gfilt );
    else
        male_twreab = 0.97*( A_twreab - 0.001* 1/(mu_adh) + (B_twreab + 0.08 * tanh( 8.5 * (1.0845-1)) ) * Phi_gfilt );
        female_twreab = 0.985*( 1.06*(A_twreab - 0.001* 1/(mu_adh)) + 1.11*((B_twreab+0.2*0.06617) + 1.2*0.08 * tanh( 8.5 * (mu_Na-1)) ) * Phi_gfilt );

        if or(y_Reab, age<=50)  % use young parameter even if this is an old model
            f(80) = Phi_twreab - female_twreab;
        else
            f(80) = Phi_twreab - (est*female_twreab + (1-est)*0.98*male_twreab); %est*female_twreab + (1-est)*male_twreab;
%         f(80) = Phi_twreab - 0.99*( 0.8*(A_twreab - 0.001* 1/(mu_adh)) + 1.06*((B_twreab) + 0.08 * tanh( 8.5 * (1.2*mu_Na-1)) ) * Phi_gfilt );
%         [1.08*(A_twreab - 0.001* 1/(mu_adh)), 1.08*((B_twreab+0.3*0.06617) + 1.3*0.08 * tanh( 8.5 * (mu_Na-1)) ) * Phi_gfilt ]
%         f(80) = Phi_twreab - ( 1.08*(A_twreab - 0.001* 1/(mu_adh)) + 1.08*(B_twreab + 0.08 * tanh( 8.5 * (mu_Na-1)) ) * Phi_gfilt );
%         f(80) = Phi_twreab - ( 1.055*(A_twreab - 0.001* 1/(mu_adh)) + 1.038*(B_twreab + 0.08 * tanh( 8.5 * (mu_Na-1)) ) * Phi_gfilt );
        end
    end
    % mu_adh
    f(81) = mu_adh - ( 0.3313 + 0.8 / (1 + exp( 0.6 - 3.7 * log10(C_adh) )) );
    % mu_Na
    f(82) = mu_Na -  ( (Phi_ptsodreab + Phi_dtsodreab + Phi_cdsodreab) / (pt_sod_reab_EQ + dt_sod_reab_EQ + cd_sod_reab_EQ) );
    % Phi_u
    if (kappa_ACEi == 0) && (kappa_f == 0) && (kappa_f_md == 0) && (NSAID == 0)
        f(83) = Phi_u - ( max(2*0.0003     , Phi_gfilt - Phi_twreab ) );
    else   
        f(83) = Phi_u - ( max(0.0003*0.2 , Phi_gfilt - Phi_twreab ) );
    end
    % Phi_win
    if low_win_ind
        f(84) = Phi_win - (max(0, 0.0177    / (3.9271  + 18.22*C_adh^-1.607) - 0.002));
    else
        if strcmp(sex,'male')
            f(84) = Phi_win - (max(0, 0.0078541 / (0.65451 + 18.22*C_adh^-1.607) - 0.002));
        else
            f(84) = Phi_win - (max(0, 0.9*(0.0078541 / (0.65451 + 18.22*C_adh^-2.907) - 0.002)));
        end
    end
elseif strcmp(species, 'rat')
    % Phi_ptwreab
    f(80) = Phi_ptwreab - ( Phi_gfilt * eta_ptwreab );
    % eta_ptwreab
    f(81) = eta_ptwreab - ( eta_ptwreab_eq * mu_ptsodreab );
    % mu_ptsodreab
    musodreab_a = 0.12; musodreab_b = 10;
    f(82) = mu_ptsodreab - ( musodreab_a * tanh(musodreab_b * (eta_ptsodreab/eta_ptsodreab_eq - 1)) + 1 );
    % Phi_mdu
    f(83) = Phi_mdu - ( Phi_gfilt - Phi_ptwreab );
    % Phi_dtwreab
    f(84) = Phi_dtwreab - ( Phi_mdu * eta_dtwreab );
    % eta_dtwreab
    f(85) = eta_dtwreab - ( eta_dtwreab_eq * mu_dtsodreab );
    % mu_dtsodreab
    f(86) = mu_dtsodreab - ( musodreab_a * tanh(musodreab_b * (eta_dtsodreab/eta_dtsodreab_eq - 1)) + 1 );
    % Phi_dtu
    f(87) = Phi_dtu - ( Phi_mdu - Phi_dtwreab );
    % Phi_cdwreab
    f(88) = Phi_cdwreab - ( Phi_dtu * eta_cdwreab );
    % eta_cdwreab
    f(89) = eta_cdwreab - ( eta_cdwreab_eq * mu_cdsodreab * mu_adh );
    % mu_cdsodreab
    f(90) = mu_cdsodreab - ( musodreab_a * tanh(musodreab_b * (eta_cdsodreab/eta_cdsodreab_eq - 1)) + 1 );
    % mu_adh
    muadh_a = 1.0328; muadh_b = 0.1938;
    muadh_c = -1/4 * log((muadh_a - 1) / muadh_b);
    f(91) = mu_adh - ( muadh_a - muadh_b * exp(-muadh_c * C_adh) );
    % Phi_u
    f(92) = Phi_u - ( Phi_dtu - Phi_cdwreab );
    % Phi_win
    if     fix_win
        f(93) = Phi_win - ( SSdata_fix(93) );
    else
%         phiwin_a = 0.8; phiwin_c = 0.002313;
%         phiwin_b = SSdata_input(47) + 1 / phiwin_a * log(phiwin_c*SF_U / 0.030 - 1);
%         f(93) = Phi_win - ( phiwin_c * SF_U / (1 + exp(-phiwin_a * (C_adh - phiwin_b))) );
%         phiwin_a = 0.45; phiwin_c = 0.006; phiwin_d = 0.000;
        phiwin_a = 0.94; phiwin_c = 0.0027; phiwin_d = 0.025;
        phiwin_b = SSdata_input(47) + 1 / phiwin_a * log(phiwin_c*SF_U / (0.030 - phiwin_d) - 1);
        f(93) = Phi_win - ( (phiwin_c * SF_U / (1 + exp(-phiwin_a * (C_adh - phiwin_b))) + phiwin_d) );
%         f(93) = Phi_win - ( 0.03 );
%         f(93) = Phi_win - ( 0.03 * Phi_sodin_const/2.4424/2 + (0.03-0.03/2) );
    end
end
% f', pause

% [nu_rsna, beta_rsna, gamma_rsna]

end





























