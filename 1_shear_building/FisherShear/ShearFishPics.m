% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
clc
clear all
close all

%% T-optimality of combined FIM (normalized)- Mode 1
% dof=0:6;
% 
% Topti=xlsread('Version2',1,'C4:C10');
% 
% figure(1)
% plot(dof,Topti);
% 
% set(gca, ...
%   'Box'         , 'on'     , ...
%   'TickDir'     , 'in'     , ...
%   'TickLength'  , [.015 .015] , ...
%   'XMinorTick'  , 'off'      , ...
%   'YMinorTick'  , 'off'      , ...
%   'XGrid'       , 'on'      , ...
%   'YGrid'       , 'off'      , ...
%   'LineWidth'   , 2         );
% xlabel('Degree of Freedom','fontsize',24,'fontweight','bold','FontName','Times New Roman');
% set(gca,'FontSize',24,'fontweight','bold','linewidth',1.5)
% xlim([0 6])
% 
% set(gca,'Xtick',0:1:6, 'XTickLabel',{'DOF 7', 'DOF 6', 'DOF 5', 'DOF 4', 'DOF 3', 'DOF 2', 'DOF 1'})
% % set(hAx(2),'XTickLabel',[]);
% 
% ylabel('T-Optimality of Normalized FIM (\times 10^{-6})','fontsize',24,'fontweight','bold','FontName','Times New Roman');
% % ylim([1 1.2])

%% T-optimality of combined FIM (normalized)- Mode 2
% dof=0:6;
% 
% Topti=xlsread('Version2',1,'G4:G10');
% 
% figure(1)
% plot(dof,Topti);
% 
% set(gca, ...
%   'Box'         , 'on'     , ...
%   'TickDir'     , 'in'     , ...
%   'TickLength'  , [.015 .015] , ...
%   'XMinorTick'  , 'off'      , ...
%   'YMinorTick'  , 'off'      , ...
%   'XGrid'       , 'on'      , ...
%   'YGrid'       , 'off'      , ...
%   'LineWidth'   , 2         );
% xlabel('Degree of Freedom','fontsize',24,'fontweight','bold','FontName','Times New Roman');
% set(gca,'FontSize',24,'fontweight','bold','linewidth',1.5)
% xlim([0 6])
% 
% set(gca,'Xtick',0:1:6, 'XTickLabel',{'DOF 2', 'DOF 3', 'DOF 7', 'DOF 6', 'DOF 1', 'DOF 4', 'DOF 5'})
% % set(hAx(2),'XTickLabel',[]);
% 
% ylabel('T-Optimality of Normalized FIM (\times 10^{-4})','fontsize',24,'fontweight','bold','FontName','Times New Roman');
% % ylim([1 1.2])

%% T-optimality of combined FIM (normalized)- Mode 3
% dof=0:6;
% 
% Topti=xlsread('Version2',1,'K4:K10');
% 
% figure(1)
% plot(dof,Topti);
% 
% set(gca, ...
%   'Box'         , 'on'     , ...
%   'TickDir'     , 'in'     , ...
%   'TickLength'  , [.015 .015] , ...
%   'XMinorTick'  , 'off'      , ...
%   'YMinorTick'  , 'off'      , ...
%   'XGrid'       , 'on'      , ...
%   'YGrid'       , 'off'      , ...
%   'LineWidth'   , 2         );
% xlabel('Degree of Freedom','fontsize',24,'fontweight','bold','FontName','Times New Roman');
% set(gca,'FontSize',24,'fontweight','bold','linewidth',1.5)
% xlim([0 6])
% 
% set(gca,'Xtick',0:1:6, 'XTickLabel',{'DOF 1', 'DOF 2', 'DOF 4', 'DOF 5', 'DOF 7', 'DOF 3', 'DOF 6'})
% % set(hAx(2),'XTickLabel',[]);
% 
% ylabel('T-Optimality of Normalized FIM (\times 10^{-8})','fontsize',24,'fontweight','bold','FontName','Times New Roman');
% % ylim([1 1.2])

%% T-optimality of combined FIM (normalized)- Mode 4
dof=0:6;

Topti=xlsread('Version2',1,'O4:O10');

figure(1)
plot(dof,Topti);

set(gca, ...
  'Box'         , 'on'     , ...
  'TickDir'     , 'in'     , ...
  'TickLength'  , [.015 .015] , ...
  'XMinorTick'  , 'off'      , ...
  'YMinorTick'  , 'off'      , ...
  'XGrid'       , 'on'      , ...
  'YGrid'       , 'off'      , ...
  'LineWidth'   , 2         );
xlabel('Degree of Freedom','fontsize',24,'fontweight','bold','FontName','Times New Roman');
set(gca,'FontSize',24,'fontweight','bold','linewidth',1.5)
xlim([0 6])

set(gca,'Xtick',0:1:6, 'XTickLabel',{'DOF 1', 'DOF 3', 'DOF 5', 'DOF 7', 'DOF 6', 'DOF 4', 'DOF 2'})
% set(hAx(2),'XTickLabel',[]);

ylabel('T-Optimality of Normalized FIM (\times 10^{-4})','fontsize',24,'fontweight','bold','FontName','Times New Roman');
% ylim([1 1.2])