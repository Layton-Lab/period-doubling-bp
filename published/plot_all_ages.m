P_ma    =   [95.9348	95.9348	    100.6336	103.8801	106.4006	108.5225	110.3839    112.0725];
GFR     =   [0.1055	    0.1055	    0.1022	    0.1030	    0.1031	    0.1027	    0.1020  0.1013];
    C_sod   =   [142.3886	142.3886	142.5504	142.6191	142.6424	142.6402	142.6217    142.5966];
    Phi_mdsod = [5.5650	    5.5650	    4.1766	    3.9485	    3.8518	    3.7973	    3.7614      3.7351];
Prox_FR = (GFR.*C_sod-Phi_mdsod)./(GFR.*C_sod);
R_aa    =   [30.2352	30.2352	    35.8187     39.4798	    42.4993	    45.2126	    47.7470     50.1666];
R_ea    =   [49.4931	49.4931	    51.0528	    52.4202	    53.4285	    54.2915	    55.0848	    55.8422];
PRC     =   [16.6892	16.6892	    18.0009	    18.9784	    19.9556	    20.8905	    21.7841     22.6438];
AGT     =   [513770.7229	513770.7188	    384925.1630     307384.1498	    255404.9193	    218169.3482	    190203.9306 168441.8361];
AngI    =   [7.5766	    7.5766	    7.4837	    7.0932	    6.7476	    6.4382	    6.1610      5.9125];
AngII   =   [5.0601	    5.0601	    5.6896	    5.5481	    5.3463	    5.1403	    4.9444      4.7629];
AT1R    =   [2.6104	    2.6104	    5.2282	    6.0780	    6.3870	    6.4671	    6.4389      6.3571];

AngI(end)/AngI(1)
AT1R(end)/AT1R(1)
age = [30:5:80];

figure(1), clf

% plot MAP effects
subplot(3,3,1)
data = [repmat(P_ma(1),1,length(find(age<45))),P_ma];
plot(age,data,'-*k')
set(gca,'Fontsize',16)
ylabel('MAP (mmHg)','Fontsize',20)
xlabel('Age (years)','FontSize',18)
ylim([80 120]);
yl = ylim;
xlim([age(1) age(end)])
text(30,yl(2)*(1+(yl(2)-yl(1))/yl(2)*0.1),'A','Fontsize',28);

% plot proximal renal reabsorption effects
% subplot(3,3,3)
% data = [repmat(Prox_FR(1),1,length(find(age<45))),Prox_FR];
% plot(age,data,'-*k')
% set(gca,'Fontsize',16)
% ylabel('Proximal FR','Fontsize',20)
% xlabel('Age (years)','FontSize',18)
% yl = ylim;
% ylim([0.5 0.8]);
% xlim([age(1) age(end)])
% % text(25.,yl(2),'A','Fontsize',28);

% plot R_AA effects
subplot(3,3,2)
data = [repmat(R_aa(1),1,length(find(age<45))),R_aa];
plot(age,data,'-*k')
set(gca,'Fontsize',16)
ylabel('AA resistance (mmHg min l^{-1})','Fontsize',20)
xlabel('Age (years)','FontSize',18)
ylim([20 60]);
yl = ylim;
xlim([age(1) age(end)])
text(30,yl(2)*(1+(yl(2)-yl(1))/yl(2)*0.1),'B','Fontsize',28);

% plot R_EA effects
subplot(3,3,3)
data = [repmat(R_ea(1),1,length(find(age<45))),R_ea];
plot(age,data,'-*k')
set(gca,'Fontsize',16)
% ylabel('\Omega_{AA} (mmHg min l^{-1})','Fontsize',20)
ylabel('EA resistance (mmHg min l^{-1})','Fontsize',20)
xlabel('Age (years)','FontSize',18)
ylim([20 60]);
yl = ylim;
xlim([age(1) age(end)])
text(30,yl(2)*(1+(yl(2)-yl(1))/yl(2)*0.1),'C','Fontsize',28);

% plot GFR effects
subplot(3,3,4)
data = [repmat(GFR(1),1,length(find(age<45))),GFR];
plot(age,data,'-*k')
set(gca,'Fontsize',16)
ylabel('GFR (l/min)','Fontsize',20)
xlabel('Age (years)','FontSize',18)
ylim([0.09 0.12]);
yl = ylim;
xlim([age(1) age(end)])
text(30,yl(2)*(1+(yl(2)-yl(1))/yl(2)*0.1),'D','Fontsize',28);

% plot renin effects
subplot(3,3,5)
data = [repmat(PRC(1),1,length(find(age<45))),PRC];
plot(age,data,'-*k')
set(gca,'Fontsize',16)
ylabel('[renin] (fmol ml^{-1})','Fontsize',20)
xlabel('Age (years)','FontSize',18)
ylim([10 30]);
yl = ylim;
xlim([age(1) age(end)])
text(30,yl(2)*(1+(yl(2)-yl(1))/yl(2)*0.1),'E','Fontsize',28);

% plot AGT effects
subplot(3,3,6)
data = [repmat(AGT(1),1,length(find(age<45))),AGT];
plot(age,data,'-*k')
set(gca,'Fontsize',16)
ylabel('[AGT] (fmol ml^{-1})','Fontsize',20)
xlabel('Age (years)','FontSize',18)
ylim([0 600000]);
yl = ylim;
xlim([age(1) age(end)])
text(30,yl(2)*(1+(yl(2)-yl(1))/yl(2)*0.1),'F','Fontsize',28);

% plot Ang I effects
subplot(3,3,7)
data = [repmat(AngI(1),1,length(find(age<45))),AngI];
plot(age,data,'-*k')
set(gca,'Fontsize',16)
ylabel('[Ang I] (fmol ml^{-1})','Fontsize',20)
xlabel('Age (years)','FontSize',18)
ylim([3 9]);
yl = ylim;
xlim([age(1) age(end)])
text(30,yl(2)*(1+(yl(2)-yl(1))/yl(2)*0.1),'G','Fontsize',28);

% plot Ang II effects
subplot(3,3,8)
data = [repmat(AngII(1),1,length(find(age<45))),AngII];
plot(age,data,'-*k')
set(gca,'Fontsize',16)
ylabel('[Ang II] (fmol ml^{-1})','Fontsize',20)
xlabel('Age (years)','FontSize',18)
ylim([1 7]);
yl = ylim;
xlim([age(1) age(end)])
text(30,yl(2)*(1+(yl(2)-yl(1))/yl(2)*0.1),'H','Fontsize',28);

% plot AT1R-AngII effects
subplot(3,3,9)
data = [repmat(AT1R(1),1,length(find(age<45))),AT1R];
plot(age,data,'-*k')
set(gca,'Fontsize',16)
ylabel('[AT1R] (fmol ml^{-1})','Fontsize',20)
xlabel('Age (years)','FontSize',18)
ylim([1 9]);
yl = ylim;
xlim([age(1) age(end)])
text(30,yl(2)*(1+(yl(2)-yl(1))/yl(2)*0.1),'I','Fontsize',28);

