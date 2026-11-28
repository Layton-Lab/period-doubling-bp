% This solves the steady state system of equations. Saves output to Human_Data/

% Required input parameters:
% human - 1 to run a human simulation, 0 for the rat simulation
% gg - 1 for male, 2 for female
% IG - string containing the filename of the initial guess for the solver

% Optional input parameters: (each should be a string followed by a value)
% 'ACEi', # - 0 for no treatment, 1 for normal dose, 2 for high dose. Default is 0.
% 'furosemide', # - 0 for no treatment, 1 for normal dose, 2 for high dose. Default is 0.
% 'NSAID', # - 0 for no treatment 1 for normal dose, 2 for high dose. Default is 0.
% 'Impaired Myogenic Response', # - 0 for normal, 1 for impaired. Default is 0.
% 'Low Water Intake', # - 0 for normal, 1 for low water intake. Default is 0.
% 'RSNA', # - value by which N_rsna is multiplied by to induce hypertension. In my simulations it is 1 for normotensive simulations, 2.5 for hypertensive. Default is 1.

function [isimag,t,x] = bp_time_stepping(human,gg,IG,scale_Sodin,scale_Raa,pars_K2BP,varargin)
species = {'rat','human'};
gender     = {'male', 'female'};

%% Define default imputs
AA = 1;
ACEi = 0;
furosemide = 0;
NSAID = 0;
myo_ind = 0;
water_ind = 0;

%% Read and assign optional variables
for i = 1:2:length(varargin)
    if strcmp(varargin{i},'ACEi')
        ACEi = varargin{i + 1}; %ACEi indicator
    elseif strcmp(varargin{i},'furosemide')
        furosemide = varargin{i + 1}; %furosemide indicator
    elseif strcmp(varargin{i},'NSAID')
        NSAID = varargin{i+1}; %indicator
   elseif strcmp(varargin{i},'Impaired Myogenic Response')
        myo_ind = varargin{i+1}; %indicator 0 for normal, 1 for impaired
   elseif strcmp(varargin{i},'Low Water Intake')
        water_ind = varargin{i+1};%indicator 0 for normal, 1 for low
    elseif strcmp(varargin{i},'RSNA')
        AA = varargin{i+1}; %multiply N_rsna by to simulate hypertension
    end
end

%% Parameters
pars = get_pars(species{human+1},gender{gg},scale_Sodin,scale_Raa,'RSNA',AA);

%% overwrite with values from K model
% pars(19) = pars_K2BP(1);
% plasma_K = pars(19)

%% Drug Treatments
kappa_ACEi = 0;
kappa_f = 0;
kappa_f_md = 0;

if ACEi == 1
    kappa_ACEi = 0.76;
elseif ACEi > 1
    kappa_ACEi = 0.90;
end
if furosemide == 1
    kappa_f = 0.15;
    kappa_f_md = 0.4;
elseif furosemide ==2
    kappa_f = 0.3;
    kappa_f_md = 0.5;
end 

%% Variables initial guess

SS_data_struct = load(IG,'SSdata');
SS_data_IG = SS_data_struct.SSdata;

  if length(SS_data_IG) ==83
       SS_data_IG(84) = 0.126;
  end

% Order
% x  = [rsna; alpha_map; alpha_rap; R_r; beta_rsna; Phi_rb; Phi_gfilt; ...
%       P_f; P_gh; Sigma_tgf; Phi_filsod; Phi_ptsodreab; eta_ptsodreab; ...
%       gamma_filsod; gamma_at; gamma_rsna; Phi_mdsod; Phi_dtsodreab; ...
%       eta_dtsodreab; psi_al; Phi_dtsod; Phi_cdsodreab; eta_cdsodreab; ...
%       lambda_al; lambda_dt; lambda_anp; Phi_usod; Phi_win; V_ecf; V_b; P_mf; ...
%       Phi_vr; Phi_co; P_ra; vas; vas_f; vas_d; R_a; R_ba; R_vr; R_tp; ...
%       P_ma; epsilon_aum; a_auto; a_chemo; a_baro; C_adh; N_adh; ...
%       N_adhs; delta_ra; ; Phi_u; M_sod; ...
%       C_sod; nu_mdsod; nu_rsna; C_al; N_al; N_als; xi_ksod; xi_map; ...
%       xi_at; hatC_anp; AGT; nu_AT1; R_sec; PRC; PRA; AngI; AngII; ...
%       AT1R; AT2R; Ang17; AngIV; R_aa; R_ea; Sigma_myo; Psi_AT1RAA; ...
%       Psi_AT1REA; Psi_AT2RAA; Psi_AT2REA;...
%       Phi_sodin; Phi_twreab; mu_adh; mu_Na];

% Initial guess for the variables.
% Find the steady state solution, so the derivative is 0.
% Arbitrary value for time to input. (needs to be bigger than tchange + 30)
x0 = SS_data_IG; x_p0 = zeros(84,1); t = 0;
%     P_ma0 = x0(42)
%     P_ra0 = x0(32)


% perturb ECF
% x0(29) = x0(29)*0.95;
% x0(30) = 0.325*x0(29);
% x0(51) = x0(29)*x0(52);

% if gg==2
%     x0(29) = x0(29)*0.1;  % V_ecf
%     x0(30) = x0(30)*0.1;  % V_b
%     x0(51) = x0(51)*0.5;  % M_sod
% end

%% Find steady state solution
tchange=0;
% 
%options = optimset(); options = optimset('Display','off');
options = optimset('Display','off','MaxFunEvals',8200+10000);
% [SSdata, residual, ...
%  exitflag, output] = fsolve(@(x) bp_reg_mod(t,x,x_p0,pars,tchange,...
%                                             'ACEi',kappa_ACEi,'furosemide',[kappa_f,kappa_f_md],'NSAID',NSAID',...
%                                             'Impaired Myogenic Response',myo_ind,'Low Water Intake',water_ind), ...
%                             x0, options);
tspan = [0:1000];
M = zeros(length(x0));
ind = [29 35 46 48 50 51 56 62 65 67 68 69 70 71 72];
for i=1:length(ind)
    M(ind,ind) = 1; 
end
% now fill in extra entries
M(46,44) = -3/4;  % a_baro, a_auto
M(50,34) = -0.2;
options = odeset('Mass',M,'RelTol',1e-4,'AbsTol',1e-6*ones(1,length(x0)));
f = bp_eqns(t,x0,pars,tchange,...
                                            'ACEi',kappa_ACEi,'furosemide',[kappa_f,kappa_f_md],'NSAID',NSAID',...
                                            'Impaired Myogenic Response',myo_ind,'Low Water Intake',water_ind);
% f'
% max(abs(f))
% pause
[t,x] = ode15s(@(t,x) bp_eqns(t,x,pars,tchange,...
                                            'ACEi',kappa_ACEi,'furosemide',[kappa_f,kappa_f_md],'NSAID',NSAID',...
                                            'Impaired Myogenic Response',myo_ind,'Low Water Intake',water_ind), ...
                            tspan,x0, options);
y=x(end,:);

% %Check for imaginary solution.
if not (isreal(y))
    %disp('Imaginary number returned.')
    isimag = 1;
else
    isimag = 0;
end

% Set any values that are within machine precision of 0 equal to 0.
for i = 1:length(y)
    if abs(y(i)) < eps*100
        y(i) = 0;
    end
end


save_name_ending = '';
if water_ind
    save_name_ending = strcat(save_name_ending,'_lowwaterintake');
end
if myo_ind
    save_name_ending = strcat(save_name_ending,'_impairedmyo');
end


% save_data_name = sprintf('%s_%s_ss_%s_%s_%s_rsna%s%s.mat', species{human+1},gender{gg},num2str(ACEi),num2str(furosemide),num2str(NSAID),num2str(AA),save_name_ending);
% save_data_name = strcat('Human_Data/', save_data_name);
% save(save_data_name, 'SSdata', 'residual', 'exitflag', 'output'


end






























