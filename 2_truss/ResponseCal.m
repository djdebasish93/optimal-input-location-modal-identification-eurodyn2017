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

Damping_ratio=0.03;      %damping ratios
[Exactphi,Lambda]=eig(Stiff_global,Mass_global);
lambda=diag(Lambda);
freq=sqrt(lambda)/2/pi;

[freq,indx]=sort(freq,'ascend');
Exactphi1=zeros(size(Exactphi));

for i=1:length(freq); 
    Exactphi1(:,i)=Exactphi(:,indx(i)); 
end
Exactphi=Exactphi1;

save Member_mat.mat Member_mat
save Mass_global.mat Mass_global
save freq.mat freq
save Exactphi.mat Exactphi

Omega_rad=sort(sqrt(eig(Stiff_global,Mass_global)));        %rayleigh damping
Alpha_cal=2*Damping_ratio/(Omega_rad(1)+Omega_rad(2))*Omega_rad(1)*Omega_rad(2);
Beta_cal=2*Damping_ratio/(Omega_rad(1)+Omega_rad(2));
Damp_global=Alpha_cal*Mass_global+Beta_cal*Stiff_global;  
Omega_Hz=Omega_rad/2/pi


 
 %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Excitation data
Force_amp=100;          %S=input('Force intensity of white noise   ');
Time_step=0.0005;           % dt=input('Time step  ');
Duration=4;         %Duration=input('Time duration  ');

Time_series=(Time_step:Time_step:Duration)';        %time series
Nt=length(Time_series);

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

z=14;

% for z=1:Dof_nos
   
% Excitation localization matrix 
Location=zeros(Dof_nos,1); Location(z)=1.0;
Bcal=zeros(2*Dof_nos,1);
Bcal(Dof_nos+1:2*Dof_nos)=inv(Mass_global)*Location;

% initial condition
Initial_con=zeros(2*Dof_nos,1);   % initial conditions
 [Ycal,~]=lsim(Acal,Bcal,Acal,Bcal,Forcecal,Timecal,Initial_con);

% Acceleration response
Acc_pure=Ycal(:,Dof_nos+1:2*Dof_nos);

Noise_percen=0;               %input(noise % in acceleration responses);

 % Add measurement noise            % % calculate the rms of all measurements
Len_accpure=length(Acc_pure(:,1));
for i=1:Dof_nos
   Noise_random=randn(Len_accpure,1);
   Acc_noise(:,i)=Acc_pure(:,i)+Noise_percen/100*std(Acc_pure(:,i))*Noise_random;
end


clearvars Location Bcal Initial_con Ycal Acc_pure Noise_percen Len_accpure Noise_random 

% baseline corrected acceleration time history
figure(2)
for i=1:Dof_nos
subplot(4,5,i)
plot(Acc_noise(:,i))
end


%% FFT
 
FFTsize = 1:1:size(Acc_noise,1);
FFTfreq = FFTsize/Time_step/size(Acc_noise,1);

for i=1:size(Acc_noise,2)
FFTa(:,i)=fft(Acc_noise(:,i));
Amp_FFT(:,i) = 2*abs(FFTa(:,i))/(0.5*size(Acc_noise,1));
end

figure (3)
for i=1:Dof_nos
subplot(4,5,i);
semilogx(FFTfreq,Amp_FFT(:,i),'b');
grid on; 
% xlabel('Freq in Hz','fontsize',14);
% ylabel('fourier','fontsize',14);
% title('Plot of Fourier Spectrum wrt Wn','fontsize',14);
end



save Acc_noise.mat Acc_noise

% end




