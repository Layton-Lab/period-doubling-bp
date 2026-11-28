function make_drug_plots (P_ma, R_aa, AngII, AT1R, fignum)

% plot MAP effects

figure(fignum)
% data = P_ma(1:6);
data = P_ma([1 7 9 11; 2 8 10 12]);
bar(data);
% b.FaceColor = 'flat';
% b.CData(1:2,:) = [1 0 0; 0 0 1];
% for col = [3:6]
%     b.CData(col,:) = [0 1 1];
% end
set(gca,'Fontsize',18)
set(gca,'XTickLabel',{'PreM','PostM','RAS','RSNA','Renal','Vas','ARB','ACEi'})
legend({'Baseline','ARB','ACEi','RDN'},'Location','northwest','Fontsize',18)
ylabel('MAP (mmHg)','Fontsize',24)
ti = get(gca,'TightInset');
% ylim([50 110]);
yl = ylim;
ylim([50 yl(2)]);
% set(gca,'Position',[ti(1) ti(2) 1-ti(3)-ti(1) 1-ti(4)-ti(2)]);
text(0.2,yl(2),'A','Fontsize',28);

% AA resistance

figure(fignum+1)
data = R_aa([1 7 9 11; 2 8 10 12]);
bar(data);
set(gca,'Fontsize',18)
set(gca,'XTickLabel',{'PreM','PostM','RAS','RSNA','Renal','Vas','ARB','ACEi'})
legend({'Baseline','ARB','ACEi','RDN'},'Location','northwest','Fontsize',18)
ylabel('AA resistance (mmHg min l^{-1})','Fontsize',24)
ti = get(gca,'TightInset');
% ylim([0.0 0.8]);
yl = ylim;
text(0.2,yl(2),'B','Fontsize',28);

% Ang II level

figure(fignum+2)
data = AngII([1 7 9 11; 2 8 10 12]);
bar(data);
set(gca,'Fontsize',18)
set(gca,'XTickLabel',{'PreM','PostM','RAS','RSNA','Renal','Vas','ARB','ACEi'})
legend({'Baseline','ARB','ACEi','RDN'},'Location','northwest','Fontsize',18)
ylabel('[Ang II] (fmol ml^{-1})','Fontsize',24)
ti = get(gca,'TightInset');
% ylim([0.0 0.8]);
yl = ylim;
text(0.2,yl(2),'C','Fontsize',28);

% AT1R-bound Ang II 

figure(fignum+3)
data = AT1R([1 7 9 11; 2 8 10 12]);
bar(data);
set(gca,'Fontsize',18)
set(gca,'XTickLabel',{'PreM','PostM','RAS','RSNA','Renal','Vas','ARB','ACEi'})
legend({'Baseline','ARB','ACEi','RDN'},'Location','northwest','Fontsize',18)
ylabel('[AT1R-bound Ang II] (fmol ml^{-1})','Fontsize',24)
ti = get(gca,'TightInset');
% ylim([0.0 0.8]);
yl = ylim;
text(0.2,yl(2),'D','Fontsize',28);


