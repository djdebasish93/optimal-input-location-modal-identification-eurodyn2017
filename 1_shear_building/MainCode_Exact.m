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
Damping_ratio=0.03;

Reqd_Modes=4;

[ Mass_global, Stiff_global, ~, Omega_Hz, Exactphi ] = MatrixCal( Dof_Nos, Mass, Stiff, Damping_ratio );


Damage_Member=7;

Stiff_Damaged=10^6*5*ones(1,Dof_Nos); 
Stiff_Damaged(Damage_Member)=10^6*5*0.8;

[ ~, DamStiff_global, ~, DamOmega_Hz, DamExactphi ] = MatrixCal( Dof_Nos, Mass, Stiff_Damaged, Damping_ratio );


Und_Freq=Omega_Hz(Reqd_Modes);
Und_Phi=Exactphi(:,Reqd_Modes);

Dam_Freq=DamOmega_Hz(Reqd_Modes);
Dam_Phi=DamExactphi(:,Reqd_Modes);

[ S, V ] = Bernal_Shear( Und_Phi, Und_Freq, Dam_Phi, Dam_Freq, Mass_global  );

 sv=diag(S);
%  figure(30)
% %     semilogy(sv)                  % plot singular values
%      plot(sv)
%     xlabel('Singular Value')
%     ylabel('log(sv)')
%     grid on
    
    LoadVec=V(:,3:Dof_Nos);                     %% check this value always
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
     bar(bernal)

