% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
clc
clear all
close all

load Acc_noise.mat

%% check this value from "ExptDataSim"
Time_step=0.0005;           % dt=input('Time step  '); %% sampling frequency is 2000 Hz
Desamplerate=1;             % down sampling rate
dt=Time_step*Desamplerate;

%% ERA starts

Dof_nos=18;   % Dof_nos=18, if support dof neglected and 
                                % Dof_nos=20, if support dof considered
                                
 Imp_Resp=Acc_noise(:,1:Dof_nos)';     

%% only vertical
% Dof_nos=10;   % Dof_nos=18, if support dof neglected and 
%                                 % Dof_nos=20, if support dof considered
%                                 
%  Imp_Resp=Acc_resampled(:,2:2:18)';     
 %%
 
inputs=1;                    
[outputs,npts]=size(Imp_Resp);    % Now 'npts' represents the total data points in acceleration.

%  for ncols=100:100:700
ncols=600;     % no. of columns in hankel matrix
                               % p=no. of columns should be approx 10 times
%  ncols=100;                               % than no of identified modes
                               
nrows=ncols*outputs*4;       % no of rows should be at least 3 times more than no of columns

%ncols+nrows/output<=npts

%%     find block sizes

brows=fix(nrows/outputs); % brows = how many output blocks.
nrows=outputs*brows; % Redefine the row numbers.

bcols=fix(ncols/inputs); % bcols = how many time steps.
ncols=inputs*bcols; % Redefine the column numbers.
m=inputs; % inputs number.
q=outputs; % outputs number.

%%     Form the Hankel matrix H(0).

H0=zeros(nrows,ncols);
for ii=1:brows
    H0((ii-1)*q+1:ii*q,1:bcols*m)=Imp_Resp(:,(ii-1)*m+1:(bcols+ii-1)*m); 
end


%%   Singular Value Decomposition of Hankel Matrix

[R1,Sigma1,S1]=svd(H0,0);
sv=diag(Sigma1);

figure
    semilogy(sv)                  % plot singular values
    xlabel('Singular Value')
    ylabel('log(sv)')
    grid on
    
    
    
%% order of the system: Estimate the Singular Value Cutoff:     
  %      cut=2*n;    
           cut=10;
%       cut=numel(sv);

%%     Truncate the matrices using the cutoff

DD=diag(sqrt(sv(1:cut)));      % build square root of the singular values.
Dinv=inv(DD);						% (sigma)^(-1/2)
Rn=R1(:,1:cut);                 % use only the principal eigenvectors 
Sn=S1(:,1:cut);                 


%%     Build the second Hankel matrix H(1).

H1=zeros(nrows,ncols);
for ii=1:brows
    H1((ii-1)*q+1:ii*q,1:bcols*m)=Imp_Resp(:,ii*m+1:(bcols+ii)*m); 
end

%%    Calculate the realization of A and find eigenvalues and eigenvectors

AA=Dinv*Rn'*H1*Sn*Dinv ;        % build Ad matrix as per ERA. 
BB=DD*Sn';
BB=BB(:,1:m) ;           % build Bd matrix as per ERA. 
CC=Rn*DD;
CC=CC(1:q,:);                 % build Cd matrix as per ERA. 
% clear H0 H1;
[Vectors,Values]=eig(AA);

%%    Extract the freq and damping factor information from eigenvalues

Lambda=diag(Values);           % roots in the Z-plane

fs=1/dt;            % sampling frequency
s=log(Lambda).*fs;           % log is taken to convert it from the discrete time to the continuous time
zeta=-real(s)./abs(s)*100;        % damping factors: in percentage
fd=imag(s)./2./pi;                          % damped natural freqs:
f_undamped=abs(s)./2./pi;           % undamped natural frequency in Hz

%%  Calculate Mode Shape, Modal Participation factors

shapes=CC*Vectors; % Mode shapes.

relshapes=optrealms(shapes);   % complex mode shape to real mode shapes

%% everything is coming as a pair (natural frequency, zeta and mode shapes) so converting to single values

reqd_freq=f_undamped(2:2:end);
reqd_zeta=zeta(2:2:end);
reqd_modeshapes=relshapes(:,2:2:end);

[reqd_freq2,indx]=sort(reqd_freq,'ascend');
reqd_modeshapes2=zeros(size(reqd_modeshapes));
reqd_zeta2=zeros(numel(reqd_freq),1);

for i=1:length(reqd_freq); 
    reqd_modeshapes2(:,i)=reqd_modeshapes(:,indx(i)); 
    reqd_zeta2(i)=reqd_zeta(indx(i));
end

% deba_need=[reqd_freq2 reqd_zeta2];

% i did this for varying the column nos: no change is noticed
ncols
 reqd_freq2
%  end

save reqd_freq2.mat reqd_freq2
save reqd_zeta2.mat reqd_zeta2
save reqd_modeshapes2.mat reqd_modeshapes2
    
