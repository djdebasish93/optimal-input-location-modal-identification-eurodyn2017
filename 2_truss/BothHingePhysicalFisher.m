% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
clc
clear all
close all

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Truss Model
Member_nos=19;                   %no of members
Dof_nos=18;                   % no of dof (9 movable joint)

Member_area=36e-6*ones(1,Member_nos);
Young_modulus=2e11;                % young modulus in N/m2
Rho=7850;               % density of steel in kg/m3

Length_panel=0.6;
Height_truss=0.2;
Hypoteneus=sqrt((0.5*Length_panel)^2+Height_truss^2);
Angle_member=atan(Height_truss*2/Length_panel);

Member_mat=[ Length_panel       0       1       2       3       4;
        Length_panel       0       3        4      5         6;
        Length_panel       0       5       6       7           8;
        Length_panel       0       7       8       9           10;
        
        Length_panel       0       0       0       11          12;
        Length_panel       0       11      12      13      14;
        Length_panel       0       13      14      15      16;
        Length_panel       0       15      16      17      18;
        Length_panel       0       17      18      0      0;
        
        Hypoteneus      pi-Angle_member       1       2       0       0;
        Hypoteneus           Angle_member        1       2       11      12;
         Hypoteneus      pi-Angle_member       3       4       11       12;
        Hypoteneus           Angle_member        3       4       13      14;    
         Hypoteneus      pi-Angle_member       5       6       13       14;
        Hypoteneus           Angle_member        5       6       15      16;
        Hypoteneus      pi-Angle_member       7       8       15       16;
        Hypoteneus           Angle_member        7       8       17      18;
        Hypoteneus      pi-Angle_member       9       10       17       18;
        Hypoteneus           Angle_member        9       10       0      0;];

      

Stiff_global=zeros(Dof_nos,Dof_nos);               % stiffness matrix
Mass_global=zeros(Dof_nos,Dof_nos);
  for i=1:Member_nos
      
    Member_row=Member_mat(i,:);
    Member_length=Member_mat(:,1);
    Member_angle=Member_mat(:,2);
    Transform=[cos(Member_angle(i)) sin(Member_angle(i)) 0 0;
        -sin(Member_angle(i)) cos(Member_angle(i)) 0 0;
        0 0 cos(Member_angle(i)) sin(Member_angle(i));
        0 0  -sin(Member_angle(i)) cos(Member_angle(i))];
    
    Member_stiffness(i)=Young_modulus*Member_area(i)/Member_length(i);
    Local_stiffness=Young_modulus*Member_area(i)/Member_length(i)*[ 1 0 -1 0;
                 0 0  0 0;
                 -1 0 1 0;
                 0  0 0 0];
  Trans_stiff=Transform'*Local_stiffness*Transform;
  
  %     M1=RO*Ar(i)*l(i)/2*[      1,   0,  0 ,  0;...
%                           0,   1,   0,  0;...
%                           0,   0,   1,  0;...
%                           0,   0,   0,  1];

    Local_mass=Rho*Member_area(i)*Member_length(i)/6*[      2,   0,  1 ,  0;...
                                                        0,   2,   0,  1;...
                                                        1,   0,   2,  0;...
                                                        0,   1,   0,  2];
                                                    
   Trans_mass=Transform'*Local_mass*Transform;                                                 
                                               
          for j=1:4          
            for k=1:4
               if Member_row(2+j)~=0 
                 if Member_row(2+k)~=0
                    ii=Member_row(2+j);
                    jj=Member_row(2+k);
                    Stiff_global(ii,jj)=Stiff_global(ii,jj)+Trans_stiff(j,k);
                  Mass_global(ii,jj)=Mass_global(ii,jj)+Trans_mass(j,k);
                end
                  end
              end
          end  
       end
          


Additional_mass0=[3.189+2.92, 3.002+3.1, 3.076+3.028, 3.07+2.986];          %% wt of disks
Additional_mass=Additional_mass0+(0.519+0.289)*ones(1,4);       %% weight of pans
Additional_mass_dof=[12, 14, 16, 18];
Mass_dof=zeros(1,Dof_nos);
for i=1:numel(Additional_mass_dof)
    Mass_dof(Additional_mass_dof(i))=Additional_mass(i);
end
Additional_massmat=Mass_dof+0.2*ones(1,Dof_nos);       %% extra 200 grams for small gusset plates, screws and accelerometers
                                            
Mass_global=Mass_global+diag(Additional_massmat);



[Exactphi,Lambda]=eig(Stiff_global,Mass_global);
lambda=diag(Lambda);
freq=sqrt(lambda)/2/pi;

[freq,indx]=sort(freq,'ascend');
Exactphi1=zeros(size(Exactphi));

for i=1:length(freq); 
    Exactphi1(:,i)=Exactphi(:,indx(i)); 
end
Exactphi=Exactphi1;

Omega_rad=sort(sqrt(eig(Stiff_global,Mass_global)));        %rayleigh damping
Omega_Hz=Omega_rad/2/pi


%% for drawing figures of mode shapes

Nos_idmodes=4;
unit_Phi=zeros(Dof_nos,Nos_idmodes);
for i=1:Nos_idmodes
    unit_Phi(:,i)=Exactphi(:,i)./max(Exactphi(:,i));
end

%  save unit_Phi.mat unit_Phi

Member_posmat=[ Length_panel       0       1       2       3       4;
        Length_panel       0       3        4      5         6;
        Length_panel       0       5       6       7           8;
        Length_panel       0       7       8       9           10;
        
        Length_panel       0       19       20       11          12;
        Length_panel       0       11      12      13      14;
        Length_panel       0       13      14      15      16;
        Length_panel       0       15      16      17      18;
        Length_panel       0       17      18      21      22;
        
        Hypoteneus      pi-Angle_member       1       2       19       20;
        Hypoteneus           Angle_member        1       2       11      12;
         Hypoteneus      pi-Angle_member       3       4       11       12;
        Hypoteneus           Angle_member        3       4       13      14;    
         Hypoteneus      pi-Angle_member       5       6       13       14;
        Hypoteneus           Angle_member        5       6       15      16;
        Hypoteneus      pi-Angle_member       7       8       15       16;
        Hypoteneus           Angle_member        7       8       17      18;
        Hypoteneus      pi-Angle_member       9       10       17       18;
        Hypoteneus           Angle_member        9       10       21      22;];
    
    Node_positions=[0.3 0.2 0.9 0.2 1.5 0.2 2.1 0.2 2.7 0.2 0.6 0 1.2 0 1.8 0 2.4 0 0 0 3 0];

unit_posPhi=zeros(numel(Node_positions), Nos_idmodes);
unit_posPhi(1:Dof_nos, 1:Nos_idmodes)=unit_Phi;
 
    
    for k=1:Nos_idmodes
    for i=1:Member_nos
    Member_posrow=Member_posmat(i,:);
             for j=1:4          
                    ii=Member_posrow(2+j);
                        Movement(i,j,k)=unit_posPhi(ii,k);
                        Truss_nodes(i,j)=Node_positions(ii);
                end
                  end
%               end
Newpos(:,:,k)=Truss_nodes-Movement(:,:,k)*0.1;

figure(3+k)
     for e=1:Member_nos
        plot(Truss_nodes(e,[1 3]),Truss_nodes(e,[2 4]),'b');
        hold on
        plot(Newpos(e,[1 3],k),Newpos(e,[2 4],k),'r');
        hold on
    end
    axis equal 
%     clearvars Newpos Truss_nodes Movement
    end
    
    %% Fisher Information Matrix (Physical Parameters-stiffness)
    
  %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Excitation data
Force_amp=100;          %S=input('Force intensity of white noise   ');
Time_step=0.0005;           % dt=input('Time step  ');
Duration=4;         %Duration=input('Time duration  ');

Time_series=(Time_step:Time_step:Duration)';        %time series
Nt=length(Time_series);

% rayleigh damping
Damping_ratio=0.03;      %damping ratios
Alpha_cal=2*Damping_ratio/(Omega_rad(1)+Omega_rad(2))*Omega_rad(1)*Omega_rad(2);
Beta_cal=2*Damping_ratio/(Omega_rad(1)+Omega_rad(2));
Damp_global=Alpha_cal*Mass_global+Beta_cal*Stiff_global;  


%%      impulse function
Force_vec=zeros(Nt,1);
Force_vec(1,1)=Force_amp;

len_forcevec=length(Force_vec);
force(1,:)=0;
force(2:len_forcevec+1,1)=Time_series;
force(2:len_forcevec+1,2)=Force_vec;

Timecal=force(:,1);
Forcecal=force(:,2);


% State transition matrix
Acal=zeros(2*Dof_nos);
Acal(1:Dof_nos,Dof_nos+1:2*Dof_nos)=eye(Dof_nos);
Acal(Dof_nos+1:2*Dof_nos,1:Dof_nos)=-inv(Mass_global)*Stiff_global;
Acal(Dof_nos+1:2*Dof_nos,Dof_nos+1:2*Dof_nos)=-inv(Mass_global)*Damp_global;

combs1=nchoosek([2:2:18],1);

 for z=1:size(combs1,1)
   z
% Excitation localization matrix 
Location=zeros(Dof_nos,1); Location(combs1(z,1))=1.0;
Location
Bcal=zeros(2*Dof_nos,1);
Bcal(Dof_nos+1:2*Dof_nos)=inv(Mass_global)*Location;

% initial condition
Initial_con=zeros(2*Dof_nos,1);   % initial conditions
[~,Xcal]=lsim(Acal,Bcal,Acal,Bcal,Forcecal,Timecal,Initial_con);

%  [Ycal,~]=lsim(Acal,Bcal,Acal,Bcal,Forcecal,Timecal,Initial_con);
% 
% % Acceleration response
% Acc_pure=Ycal(:,Dof_nos+1:2*Dof_nos);


LocSensor=eye(Dof_nos); % Location of Sensors

%%
for i=1:size(Xcal,1)
fkp(:,:,i)=trussjacob(Dof_nos, Member_nos, Xcal(i,:),Member_mat,Beta_cal);
matr(:,:,i)=-LocSensor*inv(Mass_global)*fkp(:,:,i);
fkptrans(:,:,i)=matr(:,:,i)'*matr(:,:,i);
fkptransmodi(:,:,i)=matr(:,:,i)*matr(:,:,i)';

end


for i=1:size(fkptrans,1)
    for j=1:size(fkptrans,1)
        fisherinf(i,j)=Time_step*trapz(fkptrans(i,j,:));
    end
end

for i=1:size(fkptransmodi,1)
    for j=1:size(fkptransmodi,1)
        fisherinfmodi(i,j)=Time_step*trapz(fkptransmodi(i,j,:));
    end
end 

z

Dopt(z)=det(fisherinf);
 Aopt(z)=trace(inv(fisherinf));
 Topt(z)=trace(fisherinf);
 
 Doptmodi(z)=det(fisherinfmodi);
 Aoptmodi(z)=trace(inv(fisherinfmodi));
 Toptmodi(z)=trace(fisherinfmodi);

 end

[~,jana1]=sort(Dopt,'descend')
[~,jana2]=sort(Aopt,'ascend')
[~,jana3]=sort(Topt,'descend')

[~,jana1modi]=sort(Doptmodi,'descend')
[~,jana2modi]=sort(Aoptmodi,'ascend')
[~,jana3modi]=sort(Toptmodi,'descend')


    
    