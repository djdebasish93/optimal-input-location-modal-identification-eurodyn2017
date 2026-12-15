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

ForceDof=2;

[ Undamaged_Freq, Undamaged_ModeShapes, Mass_global, Err_Freq1, Err_Damp1,  Err_Mac1] = AllFuncShear( Dof_Nos, Mass, Stiff, ForceDof );
  
Damage_Member=1;
Stiff_Damaged=10^6*5*ones(1,Dof_Nos); 
Stiff_Damaged(Damage_Member)=10^6*5*0.8;
  
[ Damaged_Freq, Damaged_ModeShapes, Mass_global, Err_Freq2, Err_Damp2,  Err_Mac2] = AllFuncShear( Dof_Nos, Mass, Stiff_Damaged, ForceDof );

Reqd_Modes=1;

Und_Freq=Undamaged_Freq(Reqd_Modes);
Und_Phi=Undamaged_ModeShapes(:,Reqd_Modes);

Dam_Freq=Damaged_Freq(Reqd_Modes);
Dam_Phi=Damaged_ModeShapes(:,Reqd_Modes);

[ S, V ] = Bernal_Shear( Und_Phi, Und_Freq, Dam_Phi, Dam_Freq, Mass_global  );

 sv=diag(S);
 figure(30)
%     semilogy(sv)                  % plot singular values
     plot(sv)
    xlabel('Singular Value')
    ylabel('log(sv)')
    grid on
    
    LoadVec=V(:,3:Dof_Nos);
    Force_K=zeros(size(LoadVec));
    
%     for k=1:size(LoadVec,2)
%         Force_K(1,k)=LoadVec(1,k);
%         for m=2:size(LoadVec,1)
%             Force_K(m,k)=LoadVec(m,k)+LoadVec(m-1,k);
%         end
%     end

    for k=1:size(LoadVec,2)
        for m=1:size(LoadVec,1)
            Force_K(m,k)=sum(LoadVec(m:Dof_Nos,k));
        end
    end
    
    ForceK_abs=abs(Force_K);
% ForceK_abs=Force_K;
 for i=1:size(ForceK_abs,2)
    sigma(:,i)=ForceK_abs(:,i)./max(ForceK_abs(:,i));
 end
 
 newsigma=sum(sigma,2);
 
  for i=1:Dof_Nos
   bernal(i)=newsigma(i)./max(newsigma);
  end

  figure(40)
     bar(bernal)
