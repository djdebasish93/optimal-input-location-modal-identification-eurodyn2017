% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
clc
clear all
close all

for i=1:7
    ForceAllDof(:,:,i)=xlsread('ForceAllDof',i,'B5:AN17'); 
end

Undam=1:4; 

DamMat=[6:9; 11:14; 16:19; 21:24; 26:29; 31:34; 36:39];

Damage=7;

% Mode=[7 2 1 1];
Mode=[1 5 6 2];

% load Mass_global.mat
load('Mass_global.mat')

Und_Freq=[ForceAllDof(1,Undam(1),Mode(1)),  ForceAllDof(1,Undam(2),Mode(2)), ForceAllDof(1, Undam(3), Mode(3)), ForceAllDof(1,Undam(4),Mode(4))];
Und_Phi=[ForceAllDof(7:13,Undam(1),Mode(1)),  ForceAllDof(7:13,Undam(2),Mode(2)), ForceAllDof(7:13, Undam(3), Mode(3)), ForceAllDof(7:13,Undam(4),Mode(4))];

Dam_Freq=[ForceAllDof(1,DamMat(Damage,1),Mode(1)),  ForceAllDof(1,DamMat(Damage,2),Mode(2)), ...
                            ForceAllDof(1,DamMat(Damage,3),Mode(3)), ForceAllDof(1,DamMat(Damage,4),Mode(4))];
                        
Dam_Phi=[ForceAllDof(7:13,DamMat(Damage,1),Mode(1)),  ForceAllDof(7:13,DamMat(Damage,2),Mode(2)), ...
                            ForceAllDof(7:13,DamMat(Damage,3),Mode(3)), ForceAllDof(7:13,DamMat(Damage,4),Mode(4))];
                        
[ S, V ] = Bernal_Shear( Und_Phi, Und_Freq, Dam_Phi, Dam_Freq, Mass_global  );

 sv=diag(S);
 figure(30)
%     semilogy(sv)                  % plot singular values
     plot(sv)
    xlabel('Singular Value')
    ylabel('log(sv)')
    grid on
    
    Dof_Nos=7;           %no of dof
    LoadVec=V(:,5:Dof_Nos);                     %% check this value always
    Force_K=zeros(size(LoadVec));
    

    for k=1:size(LoadVec,2)
        for m=1:size(LoadVec,1)
            Force_K(m,k)=sum(LoadVec(m:Dof_Nos,k));
        end
    end
    
    ForceK_abs=abs(Force_K);
% ForceK_abs=Force_K;
sigma=zeros(size(ForceK_abs));
 for i=1:size(ForceK_abs,2)
    sigma(:,i)=ForceK_abs(:,i)./max(ForceK_abs(:,i));
 end
 
 newsigma=sum(sigma,2);
 bernal=zeros(size(newsigma));
  for i=1:Dof_Nos
   bernal(i)=newsigma(i)./max(newsigma);
  end

  figure(40)
  
%       bar(bernal,0.5)
     
     %% Plot bar graph and color it
% Bar graph figure
hBar = bar(bernal);

% Get a handle to the children
hBarChildren = get(hBar, 'Children');

% Set the colors we want to use
myBarColors = ['b'; 'r'];

% This defines which bar will be using which index of "myBarColors", i.e. the first
%  two bars will be colored in "clrCerulean", the next 6 will be colored in "clrOrangeRed"
%  and the last 4 bars will be colored in "clrOliveGreen"
index = [1 1 1 1 1 1 2];

% Set the index as CData to the children
set(hBarChildren, 'CData', index);

% % And set the custom colormap. Takes care of everything else
% colormap(myBarColors);
     
     set(gca, ...
  'Box'         , 'on'     , ...
  'TickDir'     , 'out'     , ...
  'TickLength'  , [.015 .015] , ...
  'XMinorTick'  , 'off'      , ...
  'YMinorTick'  , 'off'      , ...
  'XGrid'       , 'off'      , ...
  'YGrid'       , 'off'      , ...
  'LineWidth'   , 2         );
xlabel('Element Number','fontsize',24,'fontweight','bold','FontName','Times New Roman');
set(gca,'FontSize',24,'fontweight','bold','linewidth',1.5)
 xlim([0 8])
set(gca, 'XTickLabel',{1, 2, 3, 4, 5, 6, 7})

ylabel('Normalized Cumulative Stress','fontsize',24,'fontweight','bold','FontName'   , 'Times New Roman');
 ylim([0 1])
% set(gca,'Ytick',0.975:0.005:1.005)
set(gca,'FontSize',24,'fontweight','bold','linewidth',1.5)
 set(legend,'FontSize',24,'FontName'   , 'Times New Roman');
 
 title('Damage at k_7', 'FontSize',30,'FontName'   , 'Times New Roman')

