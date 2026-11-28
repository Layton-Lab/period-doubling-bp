study = 0;  % Normotensive, baseline young vs old 
% study = 1;  % RAS HTN
% study = 2;  % RSNA HTN
% study = 3;  % RAA HTN
% study = 4;  % Ang II HTN
% study = 5;  % Combined HTN

% 1: pre baseline       2: post baseline
% 3-6: post RAS, RSNA, renal, vasculature rejuvenated
% 7-8: pre / post ARB
% 9-10: pre / post ACEi
% 11-12: pre / post renal denerv

% Normotensive, baseline young vs old 
P_ma_norm    =   [95.9348	103.8801	99.9030	    103.7680	104.4616	99.0381		90.9526	    98.0451	    92.9743	    99.7510	    95.8253	    103.6293];
R_aa_norm   =   [30.2352	39.4798	    36.0806	    39.3781	    38.8688	    33.8268		20.3730	    32.5857	    28.1710	    35.1272	    30.1484	    39.2573];
AngII_norm   =   [5.0601	    5.5481	    5.4969	    5.5452	    4.5218	    5.6487		21.6932	    24.1365	    2.2174	    2.3909	    5.0560	    5.5418];
AT1R_norm    =   [2.6104	    6.0780	    2.8357	    6.0748	    4.9536	    6.1881		0.5595	    1.3221	    1.1439	    2.6192	    2.6082	    6.0710];

% RAS HTN
P_ma_ras    =   [103.5262	115.0515	107.1065	113.3058	113.8102	110.6033	94.6677	    101.5934	100.2603	110.4362	103.2156	111.6689];
R_aa_ras    =   [33.9326	51.8742	    39.1718	    50.1643	    48.9969	    46.4316		24.5173	    36.6059	    32.1271	    45.4559	    33.7061	    48.5662];
AngII_ras   =   [14.9992	16.6572	    16.3406	    16.5771	    13.2644	    17.0430		64.6091	    67.6163	    10.0466	    10.9368	    14.6289	    16.5012];
AT1R_ras    =    [7.7377	    18.2480	    8.4297	    18.1603	    14.3579	    18.6706		1.6665	    3.7037	    5.1827	    11.9812	    7.5467	    18.0771];

% RSNA HTN
P_ma_rsna    =   [105.8822	117.4511	111.3590	117.1672	117.7448	111.9359	98.3866	    107.8932	101.3104	110.8510	102.9140	116.7633];
R_aa_rsna    =   [38.3733	51.1365     45.4972	    50.8978	    50.2428	    44.5237		25.4756	    40.4218	    35.3340	    44.2138	    36.0366	    50.5605];
AngII_rsna   =   [5.3760	    5.8052	    5.7980	    5.8002	    4.6807	    5.9545		23.3393	    25.7117     2.3854	    2.5234	    5.3019	    5.7932];
AT1R_rsna    =   [2.7733	    6.3596	    2.9910	    6.3541	    5.1277	    6.5232		0.6020	    1.4084	    1.2306	    2.7644	    2.7351	    6.3464];

% RAA HTN
P_ma_raa    =   [111.8157	128.2513	124.0211	123.7076	129.4913	115.9548	107.9925	122.8355	109.5818	124.2206	110.5157	119.8232];
R_aa_raa    =   [44.2723	62.1157	    58.4759	    58.1380	    61.2672	    49.0734		31.9983	    53.8456	    42.9472	    56.8932	    43.1943	    54.7458];
AngII_raa   =   [4.7951	    5.1123	    5.0521	    5.0449	    4.2183	    5.2941		21.0564	    22.3277	    2.1303	    2.2006	    4.7806	    4.9826];
AT1R_raa    =   [2.4737	    5.6006	    2.6062	    5.5267	    4.6211	    5.7997		0.5431	    1.2230	    1.0989	    2.4107	    2.4662	    5.4584];

% Ang II infusion
P_ma_ang2    =   [122.2678	141.1816	132.5608	130.1875	144.8756	131.3902	99.1393	    108.2098	122.2876	141.1718	118.1977	123.1712];
R_aa_ang2    =   [90.0340	203.9313	105.9930	176.0518	212.5089	181.6198	29.5442	    43.6399	    89.9807	    203.7802	84.0274	    158.3391];
AngII_ang2   =   [176.9749	173.6761	177.0074	173.6690	173.6035	173.6832	184.1193	186.3382	176.8551	173.5187	176.9723	173.6643];
AT1R_ang2    =   [91.2963	190.2626	91.3131	    190.2548	190.1830	190.2703	4.7491	    10.2067	    91.2345	    190.0901	91.2950	    190.2496];

% Combined HTN
P_ma_all    =   [127.7214	145.7863	136.0682	144.7725	147.7150	135.3991	120.1437	131.3348	122.8787	135.1241	127.5876	141.7636];
R_aa_all    =   [55.2185	77.4713	    65.9538	    76.8692	    77.9267	    65.7666		40.7668	    60.9300	    53.0962	    65.9738	    55.1082	    73.9983];
AngII_all   =   [7.5974	    8.4469	    8.1750	    8.3560	    6.9521	    8.6023		32.8835	    35.0018	    3.3600	    3.5132	    7.5952	    8.3318];
AT1R_all    =   [3.9193	    9.2536	    4.2173	    9.3550	    7.7833	    9.4239		0.8482	    1.9172	    1.7334	    3.8487	    3.9182	    9.2305];


if study == 0
    % Normotensive, baseline young vs old 
    P_ma = P_ma_norm;
    R_aa = R_aa0_norm;
    AngII = AngII_norm;
    AT1R = AT1R_norm;

elseif study == 1
    % RAS HTN
    %           young       old         old, y_RAS  old, y_RSNA old,y_renal old, y_vase young ARB   old ARB     young ACEi  old ACEi           
    P_ma = P_ma_ras;
    R_aa = R_aa_ras;
    AngII = AngII_ras;
    AT1R = AT1R_ras;

elseif study == 2
    % RSNA HTN
    P_ma = P_ma_rsna;
    R_aa = R_aa_rsna;
    AngII =AngII_rsna;
    AT1R = AT1R_rsna;

elseif study == 3
    % RAA HTN
    P_ma = P_ma_raa;
    R_aa = R_aa_raa;
    AngII =AngII_raa;
    AT1R = AT1R_raa;

elseif study == 4
    % Ang II infusion
    P_ma = P_ma_ang2;
    R_aa = R_aa_ang2;
    AngII =AngII_ang2;
    AT1R = AT1R_ang2;

elseif study == 5
    % Combined HTN
    P_ma = P_ma_all;
    R_aa = R_aa_all;
    AngII =AngII_all;
    AT1R = AT1R_all;

end


close all

fignum = 1;

% make_drug_plots (P_ma, R_aa, AngII, AT1R, 1)

P_ma_mat = [P_ma_norm(1:6); P_ma_ras(1:6); P_ma_rsna(1:6); P_ma_raa(1:6); P_ma_all(1:6); P_ma_ang2(1:6)];
R_aa_mat = [R_aa_norm(1:6); R_aa_ras(1:6); R_aa_rsna(1:6); R_aa_raa(1:6); R_aa_all(1:6); R_aa_ang2(1:6)];
AngII_mat = [AngII_norm(1:6); AngII_ras(1:6); AngII_rsna(1:6); AngII_raa(1:6); AngII_all(1:6); AngII_ang2(1:6)];
AT1R_mat = [AT1R_norm(1:6); AT1R_ras(1:6); AT1R_rsna(1:6); AT1R_raa(1:6); AT1R_all(1:6); AT1R_ang2(1:6)];
make_rejuv_plots (P_ma_mat, R_aa_mat, AngII_mat, AT1R_mat, 1)

