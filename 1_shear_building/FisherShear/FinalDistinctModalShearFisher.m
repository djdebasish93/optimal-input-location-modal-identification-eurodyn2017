% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
clc
clear all;
close all

%% Excitation data
Force_Amp=100;          %S=input('Force intensity of white noise   ');
Time_Step=0.01;           % dt=input('Time step  ');
Duration=1;             %Duration=input('Time duration  ');
Findx=1;                %Filter index =1 -  use a filter to handle the direct pass-through problem. 

time=[Time_Step:Time_Step:Duration]';
Nt=length(time);

%%      impulse function
forcevec=zeros(Nt,1);
forcevec(1,1)=Force_Amp;

%%

ll=length(forcevec);
force(1,:)=0;
force(2:ll+1,1)=time;
force(2:ll+1,2)=forcevec;
% forcevec=forcevec';

figure(1)
 plot(force(:,1), force(:,2))


Nos_Dof=7;           %no of dof

Mass=[2500*ones(1,Nos_Dof)];
Mass_Mat=diag(Mass);

Stiff=10^6*7.5*ones(1,Nos_Dof);

Stiff_Mat=zeros(Nos_Dof);
Stiff_Mat(Nos_Dof,Nos_Dof)=Stiff(Nos_Dof);
Stiff_Mat(Nos_Dof,Nos_Dof-1)=-Stiff(Nos_Dof);
Stiff_Mat(1,1)=Stiff(1)+Stiff(2);
Stiff_Mat(1,2)=-Stiff(2);
for i=2:Nos_Dof-1
    Stiff_Mat(i,i)=Stiff(i)+Stiff(i+1);
    Stiff_Mat(i,i+1)=-Stiff(i+1);
    Stiff_Mat(i,i-1)=-Stiff(i);
end

[Phi,Lambda]=eig(Stiff_Mat,Mass_Mat);
Lambda=diag(Lambda);
Omega=sort(sqrt(Lambda));       %freq in rad/sec
Freq=Omega/2/pi         % freq in hz

[Freq,indx]=sort(Freq,'ascend');
Phi1=zeros(size(Phi));

for i=1:length(Freq); 
    Phi1(:,i)=Phi(:,indx(i)); 
end
Phi=Phi1;           % this produces mass normalized mode shape itself

%damping matrix construction
Zeta=0.03*ones(1,Nos_Dof) ;      %damping ratios


for ModeNo=1:4
    omeg=Omega(ModeNo);
    zet=Zeta(ModeNo);
    omeg_d=omeg/sqrt(1-zet^2);
    
    I1_pre=exp(-zet*omeg*time).*sin(omeg_d*time);               %% expression of I1
    I1=conv(forcevec,I1_pre)*Time_Step;                             %% convolution integral of I1
    I1_ul=I1(1:length(forcevec));                               %% taking the first half of convolution integral of I1
    
    eta=1/omeg_d*I1_ul;
    
    I2_pre=exp(-zet*omeg*time).*cos(omeg_d*time);               %% expression of I2
    I2=conv(forcevec,I2_pre)*Time_Step;                             %% convolution integral of I2
    I2_ul=I2(1:length(forcevec));                                   %% taking the first half of convolution integral of I2
    
    etadot=-zet*omeg*eta+I2_ul;                                                             %% expression of eta_tilde_dot
    etaddot=forcevec -2*zet*omeg*etadot-omeg^2*eta;             %% expression of eta_tilde_ddot
    
    I1w_pre=time.*exp(-zet*omeg*time).*(sqrt(1-zet^2)*cos(omeg_d*time)-zet*sin(omeg_d*time));           %% expression of del I1 by del w
      I1w=conv(forcevec,I1w_pre)*Time_Step;
      I1w_ul=I1w(1:length(forcevec));
      
      I2w_pre=-time.*exp(-zet*omeg*time).*(sqrt(1-zet^2)*sin(omeg_d*time)+zet*cos(omeg_d*time));            %% expression of del I2 by del w
      I2w=conv(forcevec, I2w_pre)*Time_Step;
      I2w_ul=I2w(1:length(forcevec));   
      
      etaddot_w= -(1-2*zet^2)/sqrt(1-zet^2)*(I1_ul+omeg* I1w_ul)-2*zet*(I2_ul+omeg* I2w_ul);            %% exp of del_eta_ddot by del omega
      
      I1z_ul=omeg/sqrt(1-zet^2)*I2w_ul;             %% expression of del I1 by del zeta
      I2z_ul=-omeg/sqrt(1-zet^2)*I1w_ul;            %% expression of del I2 by del zeta
      
       etaddot_z=omeg/sqrt(1-zet^2)*(zet*(3-2*zet^2)/(1-zet^2)*I1_ul-(1-zet^2)*I1z_ul)-2*omeg*(I2_ul+zet* I2z_ul);    
    
end










