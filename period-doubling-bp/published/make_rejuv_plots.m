function make_rejuv_plots (P_ma, R_aa, AngII, AT1R, fignum)

% plot MAP effects

figure(fignum)
subplot(2,6,1:5)
data = P_ma(1:5,:);
bar(data);
set(gca,'Fontsize',14)
set(gca,'XTickLabel',{'NTN', 'HTN-RAS','HTN-RSNA','HTN-AA','HTN-All'})
legend({'PreM','PostM','RAS', 'RNSA', 'Renal', 'Vas'},'Location','northwest','Fontsize',14,'Orientation','horizontal')
ti = get(gca,'TightInset');
ylim([50 160]);
yl = ylim;
ylim([50 yl(2)]);
% set(gca,'Position',[ti(1) ti(2) 1-ti(3)-ti(1) 1-ti(4)-ti(2)]);
text(0.5, yl(2)+0.1*(yl(2)-yl(1)), 'A: MAP (mmHg)','Fontsize',16)

subplot(2,6,6)
data = P_ma(6,:);
b = bar(data);
b.FaceColor = 'flat';
color_map = [0 0.4470 0.7410;
    0.8500 0.3250 0.0980;
    0.9290 0.6940 0.1250;
    0.4940 0.1840 0.5560;
    0.4660 0.6740 0.1880;
    0.3010 0.7450 0.9330];
b.CData = color_map
set(gca,'Fontsize',14)
set(gca,'XTickLabel',{''})
% legend({'PreM','PostM','RAS', 'RNSA', 'Renal', 'Vas'},'Location','northwest','Fontsize',14,'Orientation','horizontal')
ti = get(gca,'TightInset');
ylim([50 160]);
text(1,yl(1)-0.15*yl(1), 'HTN-AngII','FontSize',14)

% Afferent arteriole resistance

subplot(2,6,7:11)
data = R_aa(1:5,:);
bar(data);
set(gca,'Fontsize',14)
set(gca,'XTickLabel',{'NTN', 'HTN-RAS','HTN-RSNA','HTN-AA','HTN-All'})
% set(gca,'XTickLabel',{'PreM','PostM','RAS','RSNA','Renal','Vas','ARB','ACEi'})
% legend({'Baseline','ARB','ACEi','RDN'},'Location','northwest','Fontsize',18)
ti = get(gca,'TightInset');
% ylim([0.0 80]);
yl = ylim;
% text(0.,yl(2),'B','Fontsize',28);
text(0.5, yl(2)+0.1*(yl(2)-yl(1)),'B: AA resistance (mmHg min l^{-1})','Fontsize',16)

subplot(2,6,12)
data = R_aa(6,:);
b = bar(data);
b.FaceColor = 'flat';
color_map = [0 0.4470 0.7410;
    0.8500 0.3250 0.0980;
    0.9290 0.6940 0.1250;
    0.4940 0.1840 0.5560;
    0.4660 0.6740 0.1880;
    0.3010 0.7450 0.9330];
b.CData = color_map
set(gca,'Fontsize',14)
set(gca,'XTickLabel',{''})
% legend({'PreM','PostM','RAS', 'RNSA', 'Renal', 'Vas'},'Location','northwest','Fontsize',14,'Orientation','horizontal')
ti = get(gca,'TightInset');
text(1,-15, 'HTN-AngII','FontSize',14)

% Ang II level

figure(fignum+1)
subplot(2,6,1:5)
data = AngII(1:5,:);
bar(data);
set(gca,'Fontsize',14)
set(gca,'XTickLabel',{'NTN', 'HTN-RAS','HTN-RSNA','HTN-AA','HTN-All'})
legend({'PreM','PostM','RAS', 'RNSA', 'Renal', 'Vas'},'Location','northwest','Fontsize',14,'Orientation','horizontal')
ti = get(gca,'TightInset');
ylim([0.0 22]);
yl = ylim;
% text(0.,yl(2),'C','Fontsize',28);
text(0.5, yl(2)+0.12*(yl(2)-yl(1)),'A: [Ang II] (fmol ml^{-1})','Fontsize',16)

subplot(2,6,6)
data = AngII(6,:);
b = bar(data);
b.FaceColor = 'flat';
color_map = [0 0.4470 0.7410;
    0.8500 0.3250 0.0980;
    0.9290 0.6940 0.1250;
    0.4940 0.1840 0.5560;
    0.4660 0.6740 0.1880;
    0.3010 0.7450 0.9330];
b.CData = color_map
set(gca,'Fontsize',14)
set(gca,'XTickLabel',{''})
% legend({'PreM','PostM','RAS', 'RNSA', 'Renal', 'Vas'},'Location','northwest','Fontsize',14,'Orientation','horizontal')
ti = get(gca,'TightInset');
text(1,-12, 'HTN-AngII','FontSize',14)

% AT1R-bound Ang II 

subplot(2,6,7:11)
data = AT1R(1:5,:);
bar(data);
set(gca,'Fontsize',14)
set(gca,'XTickLabel',{'NTN', 'HTN-RAS','HTN-RSNA','HTN-AA','HTN-All','HTN-AngII'})
% legend({'Baseline','ARB','ACEi','RDN'},'Location','northwest','Fontsize',18)
ti = get(gca,'TightInset');
% ylim([0.0 0.8]);
yl = ylim;
% text(0.,yl(2),'D','Fontsize',28);
text(0.5, yl(2)+0.12*(yl(2)-yl(1)),'B: [AT1R-bound Ang II] (fmol ml^{-1})','Fontsize',16)

subplot(2,6,12)
data = AT1R(6,:);
b = bar(data);
b.FaceColor = 'flat';
color_map = [0 0.4470 0.7410;
    0.8500 0.3250 0.0980;
    0.9290 0.6940 0.1250;
    0.4940 0.1840 0.5560;
    0.4660 0.6740 0.1880;
    0.3010 0.7450 0.9330];
b.CData = color_map
set(gca,'Fontsize',14)
set(gca,'XTickLabel',{''})
% legend({'PreM','PostM','RAS', 'RNSA', 'Renal', 'Vas'},'Location','northwest','Fontsize',14,'Orientation','horizontal')
ti = get(gca,'TightInset');
text(1,-12, 'HTN-AngII','FontSize',14)

