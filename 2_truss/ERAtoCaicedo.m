% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
clc
clear all
close all

load Member_mat.mat 
load Mass_global.mat 

%% by Exact

% load freq.mat 
% load Exactphi.mat
% Omega_rad=freq*2*pi;

 %% by ERA
load reqd_freq2.mat 
load reqd_modeshapes2.mat 
Omega_rad=reqd_freq2*2*pi;

Member_nos=19;                   %no of members
Dof_nos=18;                   % no of dof (9 movable joint)

%% technique for obtaining the modal to physical
Nos_idmodes=2;

% % for exact
% Reqd_phi=Exactphi(:,1:Nos_idmodes);
% Reqd_Lambda=diag(Omega_rad(1:Nos_idmodes).^2);

% % for ERA
Reqd_phi=reqd_modeshapes2(:,1:Nos_idmodes);
Reqd_Lambda=diag(Omega_rad(1:Nos_idmodes).^2);

% Reqd_phi=reqd_modeshapes2(:,[1 2 4]);
% Reqd_Lambda=diag(Omega_rad([1 2 4]).^2);

%% mass orthogonality check
Ortho=zeros(Nos_idmodes);
for i=1:Nos_idmodes
    for j=1:Nos_idmodes
        Ortho(i,j)=Reqd_phi(1:Dof_nos,i)'*Mass_global*Reqd_phi(1:Dof_nos,j);
    end
end

% Phi_norma=Reqd_phi(1:Dof_nos,1:Nos_idmodes)*inv(Ortho);



%% mode shape modification
CC=Reqd_phi(1:Dof_nos,:)'*Mass_global*Reqd_phi(1:Dof_nos,:);
[VV,DD]=eig(CC);
Shi=Reqd_phi(1:Dof_nos,:)*inv(sqrt(DD));

% DD=chol(CC);
% Shi=Reqd_phi(1:Dof_nos,:)*inv(DD);

clearvars Reqd_phi

Reqd_phi=Shi;


%%


M_Phi_Lambda=Mass_global*Reqd_phi*Reqd_Lambda;
Right_Side=reshape(M_Phi_Lambda,[],1);


 for i=1:Member_nos
     Reqd_global=zeros(Dof_nos);
     
    Member_row=Member_mat(i,:);
    Member_length=Member_mat(:,1);
    Member_angle=Member_mat(:,2);
    Transform=[cos(Member_angle(i)) sin(Member_angle(i)) 0 0;
        -sin(Member_angle(i)) cos(Member_angle(i)) 0 0;
        0 0 cos(Member_angle(i)) sin(Member_angle(i));
        0 0  -sin(Member_angle(i)) cos(Member_angle(i))];
     
   %% modal to physical
   Reqd_stiffness=[ 1 0 -1 0;
                 0 0  0 0;
                 -1 0 1 0;
                 0  0 0 0];
  Trans_Reqd=Transform'*Reqd_stiffness*Transform;
                                                 
          for j=1:4          
            for k=1:4
               if Member_row(2+j)~=0 
                 if Member_row(2+k)~=0
                    ii=Member_row(2+j);
                    jj=Member_row(2+k);
                  Reqd_global(ii,jj)= Reqd_global(ii,jj)+Trans_Reqd(j,k);
                end
                  end
              end
          end  
          Reqd_st(:,Nos_idmodes*(i-1)+1:Nos_idmodes*i)=Reqd_global*Reqd_phi;
 end
       
 Left_Side=reshape(Reqd_st,[],Member_nos);

unknowns=Left_Side\Right_Side

NewLeftSide=[sum(Left_Side(:,1:4),2) sum(Left_Side(:,5:9),2) sum(Left_Side(:,10:14),2) sum(Left_Side(:,15:19),2)];
% NewLeftSide=[sum(Left_Side(:,1:9),2)  sum(Left_Side(:,10:19),2) ];
unknowns2=NewLeftSide\Right_Side