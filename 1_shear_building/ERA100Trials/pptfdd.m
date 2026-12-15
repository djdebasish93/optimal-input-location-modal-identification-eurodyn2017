% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
clc
clear all
close all

%% for truss both hinged single actuator known input (Kalman vs fisher)

dof=xlsread('pptfigs',3,'A127:A136');
Dopti=xlsread('pptfigs',3,'C127:C136');
L2=xlsread('pptfigs',3,'D127:D136');
%  L3=(1:10)';

figure(4)
 [hAx,hLine1,hLine2]=plotyy(dof,Dopti,dof,L2);
% [hAx,hLine1,hLine2]=plotyy(dof, Dopti, dof, [L2 L3]);

set(gca, ...
  'Box'         , 'on'     , ...
  'TickDir'     , 'in'     , ...
  'TickLength'  , [.015 .015] , ...
  'XMinorTick'  , 'off'      , ...
  'YMinorTick'  , 'off'      , ...
  'XGrid'       , 'on'      , ...
  'YGrid'       , 'off'      , ...
  'LineWidth'   , 2         );
xlabel('Degree of Freedom Combinations','fontsize',24,'fontweight','bold','FontName','Times New Roman');
set(gca,'FontSize',24,'fontweight','bold','linewidth',1.5)
xlim([0 9])

set(gca,'Xtick',0:1:9, 'XTickLabel',{'DOF 10', 'DOF 8', 'DOF 2', 'DOF 6', 'DOF 3', 'DOF 5', 'DOF 1', 'DOF 7', 'DOF 9', 'DOF 4'})
set(hAx(2),'XTickLabel',[]);

set(get(hAx(1), 'Ylabel'), 'String', 'D-Optimality Norm','fontsize',24,'fontweight','bold','FontName'   , 'Times New Roman');
set(get(hAx(2), 'Ylabel'), 'String', 'L^{2} Norm of standard deviation of error','fontsize',24,'fontweight','bold','FontName'   , 'Times New Roman');