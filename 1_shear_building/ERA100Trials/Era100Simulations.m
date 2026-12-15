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

Total_trial=1000;

Mass_lhs=2000*ones(Total_trial,Dof_Nos)+(3000-2000)*lhsdesign(Total_trial,Dof_Nos);
% Stiff_lhs=2*10^6*ones(Total_trial,Dof_Nos)+10^6*(8-2)*lhsdesign(Total_trial,Dof_Nos);  
Stiff_lhs=4*10^6*ones(Total_trial,Dof_Nos)+10^6*(6-4)*lhsdesign(Total_trial,Dof_Nos);  

Mass=2500*ones(1,Dof_Nos); 
Stiff=10^6*5*ones(1,Dof_Nos);

Reqd_Modes=1:4;

Big_Mat=zeros(13,Dof_Nos,Total_trial, Dof_Nos);
Error_Mat=zeros(3,numel(Reqd_Modes),Total_trial, Dof_Nos);

Error_Mat_Mean=zeros(3,numel(Reqd_Modes), Dof_Nos);
Error_Mat_Std=zeros(3,numel(Reqd_Modes), Dof_Nos);

% for ForceDof=1:7;
% 
% for trial=1:Total_trial
%     ForceDof
%     trial
%     tic
%     
%     Mass=Mass_lhs(trial,:);
%     Stiff=Stiff_lhs(trial,:);
% 
% [ Undamaged_Freq, Undamaged_Zeta, Undamaged_MAC, Undamaged_ModeShapes, ~, Err_Freq1, Err_Damp1,  Err_Mac1] =...
%                         AllFuncShear( Dof_Nos, Mass, Stiff, ForceDof );
% deba_reqd1=[Undamaged_Freq'; Undamaged_Zeta'; Undamaged_MAC';  Err_Freq1; Err_Damp1; Err_Mac1; Undamaged_ModeShapes];
% 
% Big_Mat(:,:,trial,ForceDof )=deba_reqd1;
% Error_Mat(:,:,trial,ForceDof )=deba_reqd1(4:6,Reqd_Modes);
% 
% clearvars Mass Stiff Undamaged_Freq Undamaged_Zeta Undamaged_MAC Err_Freq1 Err_Damp1 Err_Mac1 Undamaged_ModeShapes deba_reqd1
% 
% toc
% end
% 
% Error_Mat_Mean(:,:,ForceDof)=mean(Error_Mat(:,:,:,ForceDof),3);
% Error_Mat_Std(:,:,ForceDof)=std(Error_Mat(:,:,:,ForceDof),[],3);
% 
% end
% 
% Error_Mat_Std_2D = permute(Error_Mat_Std,[1 3 2]);
% Error_Mat_Std_2D = reshape(Error_Mat_Std_2D,[],size(Error_Mat_Std,2),1);
% 
% save Big_Mat.mat Big_Mat
% save Error_Mat.mat Error_Mat
% save Error_Mat_Mean.mat Error_Mat_Mean
% save Error_Mat_Std.mat Error_Mat_Std



%% better



for trial=1:Total_trial
   
    
    Mass=Mass_lhs(trial,:);
    Stiff=Stiff_lhs(trial,:);
    
for ForceDof=1:7;
     ForceDof
    trial
    tic

[ Undamaged_Freq, Undamaged_Zeta, Undamaged_MAC, Undamaged_ModeShapes, ~, Err_Freq1, Err_Damp1,  Err_Mac1] =...
                        AllFuncShear( Dof_Nos, Mass, Stiff, ForceDof );
deba_reqd1=[Undamaged_Freq'; Undamaged_Zeta'; Undamaged_MAC';  Err_Freq1; Err_Damp1; Err_Mac1; Undamaged_ModeShapes];

Big_Mat(:,:,trial,ForceDof )=deba_reqd1;
Error_Mat(:,:,trial,ForceDof )=deba_reqd1(4:6,Reqd_Modes);

 clearvars Undamaged_Freq Undamaged_Zeta Undamaged_MAC Err_Freq1 Err_Damp1 Err_Mac1 Undamaged_ModeShapes deba_reqd1

toc
end

 clearvars Mass Stiff

end

for ForceDof=1:7;
    Error_Mat_Mean(:,:,ForceDof)=mean(Error_Mat(:,:,:,ForceDof),3);
    Error_Mat_Std(:,:,ForceDof)=std(Error_Mat(:,:,:,ForceDof),[],3);
end



Error_Mat_Std_2D = permute(Error_Mat_Std,[1 3 2]);
Error_Mat_Std_2D = reshape(Error_Mat_Std_2D,[],size(Error_Mat_Std,2),1);

save Big_Mat.mat Big_Mat
save Error_Mat.mat Error_Mat
save Error_Mat_Mean.mat Error_Mat_Mean
save Error_Mat_Std.mat Error_Mat_Std



  


