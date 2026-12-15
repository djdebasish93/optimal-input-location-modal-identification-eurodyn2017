% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
clc
clear all
close all

Dof_Nos=7;           %no of dof
Mass=2500*ones(1,Dof_Nos); 
Stiff=10^6*5*ones(1,Dof_Nos);

Reqd_Modes=1:4;

ForceDof=7;

[ Undamaged_Freq, Undamaged_Zeta, Undamaged_MAC, Undamaged_ModeShapes, Mass_global, Err_Freq1, Err_Damp1,  Err_Mac1] = AllFuncShear( Dof_Nos, Mass, Stiff, ForceDof );
deba_reqd1=[Undamaged_Freq'; Undamaged_Zeta'; Undamaged_MAC';  Err_Freq1; Err_Damp1; Err_Mac1; Undamaged_ModeShapes];
deba_reqd2=deba_reqd1(:,1:4);


  
deba_dam=[];
for Damage_Member=1:7

Stiff_Damaged=10^6*5*ones(1,Dof_Nos); 
Stiff_Damaged(Damage_Member)=10^6*5*0.8;
  
[ Damaged_Freq, Damaged_Zeta, Damaged_MAC, Damaged_ModeShapes, Mass_global, Err_Freq2, Err_Damp2,  Err_Mac2] = AllFuncShear( Dof_Nos, Mass, Stiff_Damaged, ForceDof );
deba_reqd3=[Damaged_Freq'; Damaged_Zeta'; Damaged_MAC'; Err_Freq2; Err_Damp2; Err_Mac2; Damaged_ModeShapes];
deba_reqd4=deba_reqd3(:,1:4);

deba_dam=[deba_dam, deba_reqd4];
end

Dof7All=[deba_reqd2, deba_dam];


save Dof7All.mat Dof7All
save Mass_global.mat Mass_global


% Und_Freq=Undamaged_Freq(Reqd_Modes);
% Und_Phi=Undamaged_ModeShapes(:,Reqd_Modes);
% 
% Dam_Freq=Damaged_Freq(Reqd_Modes);
% Dam_Phi=Damaged_ModeShapes(:,Reqd_Modes);
% 
% [ S, V ] = Bernal_Shear( Und_Phi, Und_Freq, Dam_Phi, Dam_Freq, Mass_global  );
% 
%  sv=diag(S);
% %  figure(30)
% % %     semilogy(sv)                  % plot singular values
% %      plot(sv)
% %     xlabel('Singular Value')
% %     ylabel('log(sv)')
% %     grid on
%     
%     LoadVec=V(:,3:Dof_Nos);                     %% check this value always
%     Force_K=zeros(size(LoadVec));
%     
% 
%     for k=1:size(LoadVec,2)
%         for m=1:size(LoadVec,1)
%             Force_K(m,k)=sum(LoadVec(m:Dof_Nos,k));
%         end
%     end
%     
%     ForceK_abs=abs(Force_K);
% % ForceK_abs=Force_K;
% sigma=zeros(size(ForceK_abs));
%  for i=1:size(ForceK_abs,2)
%     sigma(:,i)=ForceK_abs(:,i)./max(ForceK_abs(:,i));
%  end
%  
%  newsigma=sum(sigma,2);
%  bernal=zeros(size(newsigma));
%   for i=1:Dof_Nos
%    bernal(i)=newsigma(i)./max(newsigma);
%   end
% 
%   figure(40)
%   
% %      bar(bernal,0.5)
%      
%      %% Plot bar graph and color it
% % Bar graph figure
% hBar = bar(bernal);
% 
% % Get a handle to the children
% hBarChildren = get(hBar, 'Children');
% 
% % Set the colors we want to use
% myBarColors = ['b'; 'r'];
% 
% % This defines which bar will be using which index of "myBarColors", i.e. the first
% %  two bars will be colored in "clrCerulean", the next 6 will be colored in "clrOrangeRed"
% %  and the last 4 bars will be colored in "clrOliveGreen"
% index = [1 2 1 1 1 1 1];
% 
% % Set the index as CData to the children
% set(hBarChildren, 'CData', index);
% 
% % % And set the custom colormap. Takes care of everything else
% % colormap(myBarColors);
%      
%      set(gca, ...
%   'Box'         , 'on'     , ...
%   'TickDir'     , 'out'     , ...
%   'TickLength'  , [.015 .015] , ...
%   'XMinorTick'  , 'off'      , ...
%   'YMinorTick'  , 'off'      , ...
%   'XGrid'       , 'off'      , ...
%   'YGrid'       , 'off'      , ...
%   'LineWidth'   , 2         );
% xlabel('Element Number','fontsize',24,'fontweight','bold','FontName','Times New Roman');
% set(gca,'FontSize',24,'fontweight','bold','linewidth',1.5)
%  xlim([0 8])
% set(gca, 'XTickLabel',{1, 2, 3, 4, 5, 6, 7})
% 
% ylabel('Normalized Cumulative Stress','fontsize',24,'fontweight','bold','FontName'   , 'Times New Roman');
%  ylim([0 1])
% % set(gca,'Ytick',0.975:0.005:1.005)
% set(gca,'FontSize',24,'fontweight','bold','linewidth',1.5)
%  set(legend,'FontSize',24,'FontName'   , 'Times New Roman');
%  
%  title('Force at dof 2 & Damage at k_2')

