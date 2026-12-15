% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
clc
clear all
close all

%taking the three modes (generated in google sheets)

%% Topt of mode shape plot
% dof=0:8;
% 
% % for mode shapes
% 
% Topti=[1.167429027 1.164846772 1.164830309 1.134634344 1.134591684 1.095122263 1.095044072 1.031075887 1];
% 
% 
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
% xlim([0 8])
% 
% set(gca,'Xtick',0:1:8, 'XTickLabel',{'DOF 6', 'DOF 14', 'DOF 16', 'DOF 4', 'DOF 8', 'DOF 12', 'DOF 18', 'DOF 2', 'DOF 10'})
% % set(hAx(2),'XTickLabel',[]);
% 
% ylabel('Normalized T-Optimality','fontsize',24,'fontweight','bold','FontName','Times New Roman');
% % ylim([1 1.2])



%% Topt of freq plot
% dof=0:8;
% 
% % for frq
% 
% Topti=[1.367391243 1.367344756 1.338662709 1.337454719 1.193470684 1.191393877 1.097679344 1.097499676 1];
% 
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
% xlim([0 8])
% 
% set(gca,'Xtick',0:1:8, 'XTickLabel',{'DOF 12', 'DOF 18', 'DOF 8', 'DOF 4', 'DOF 14', 'DOF 16', 'DOF 2', 'DOF 10', 'DOF 6'})
% % set(hAx(2),'XTickLabel',[]);
% 
% ylabel('Normalized T-Optimality','fontsize',24,'fontweight','bold','FontName','Times New Roman');
% % ylim([1 1.2])


%% T-optimality of combined FIM (normalized)- Mode 1

% dof=0:8;
% 
% % for frq
% 
% Topti=xlsread('HH_Fisher',2,'C4:C12');
% 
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
% xlim([0 8])
% 
% set(gca,'Xtick',0:1:8, 'XTickLabel',{'DOF 6', 'DOF 14', 'DOF 16', 'DOF 4', 'DOF 8', 'DOF 12', 'DOF 18', 'DOF 2', 'DOF 10'})
% % set(hAx(2),'XTickLabel',[]);
% 
% ylabel('T-Optimality of Normalized FIM','fontsize',24,'fontweight','bold','FontName','Times New Roman');
% % title('Optimal Input Location for Identification of Mode 1','fontsize',30,'fontweight','bold','FontName','Times New Roman');

%% T-optimality of combined FIM (normalized)- Mode 2

% dof=0:8;
% 
% % for frq
% 
% Topti=xlsread('HH_Fisher',2,'F4:F12');
% 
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
% xlim([0 8])
% 
% set(gca,'Xtick',0:1:8, 'XTickLabel',{'DOF 12', 'DOF 18', 'DOF 8', 'DOF 4', 'DOF 16', 'DOF 14', 'DOF 2', 'DOF 10', 'DOF 6'})
% % set(hAx(2),'XTickLabel',[]);
% 
% ylabel('T-Optimality of Normalized FIM','fontsize',24,'fontweight','bold','FontName','Times New Roman');


%% T-optimality of combined FIM (normalized)- Mode 3

dof=0:8;

% for frq

Topti=xlsread('HH_Fisher',2,'I4:I12');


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
xlim([0 8])

set(gca,'Xtick',0:1:8, 'XTickLabel',{'DOF 18', 'DOF 12', 'DOF 6', 'DOF 10', 'DOF 2', 'DOF 14', 'DOF 16', 'DOF 8', 'DOF 4'})
% set(hAx(2),'XTickLabel',[]);

ylabel('T-Optimality of Normalized FIM','fontsize',24,'fontweight','bold','FontName','Times New Roman');