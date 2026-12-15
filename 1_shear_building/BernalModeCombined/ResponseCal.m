% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [ Acc_noise ] = ResponseCal( Dof_nos, ForceDof, Noise_percen, Mass_global, Stiff_global, Damp_global, Time_step )

% Dof_nos=7;

% Excitation data
Force_amp=100;          %S=input('Force intensity of white noise   ');
% Time_step=0.01;           % dt=input('Time step  ');
Duration=10;         %Duration=input('Time duration  ');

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
   
% Excitation localization matrix 
Location=zeros(Dof_nos,1); Location(ForceDof)=1.0;
Bcal=zeros(2*Dof_nos,1);
Bcal(Dof_nos+1:2*Dof_nos)=inv(Mass_global)*Location;

% initial condition
Initial_con=zeros(2*Dof_nos,1);   % initial conditions
 [Ycal,~]=lsim(Acal,Bcal,Acal,Bcal,Forcecal,Timecal,Initial_con);

% Acceleration response
Acc_pure=Ycal(:,Dof_nos+1:2*Dof_nos);

% Noise_percen=0;               %input(noise % in acceleration responses);

 % Add measurement noise            % % calculate the rms of all measurements
Len_accpure=length(Acc_pure(:,1));
Acc_noise=zeros(size(Acc_pure));
for i=1:Dof_nos
   Noise_random=randn(Len_accpure,1);
   Acc_noise(:,i)=Acc_pure(:,i)+Noise_percen/100*std(Acc_pure(:,i))*Noise_random;
end


clearvars Location Bcal Initial_con Ycal Acc_pure Noise_percen Len_accpure Noise_random 


end

