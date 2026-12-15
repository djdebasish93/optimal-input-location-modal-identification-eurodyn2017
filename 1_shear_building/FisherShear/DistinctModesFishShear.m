% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
clc
clear all;
close all

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Excitation data
S=100;          %S=input('Force intensity of white noise   ');
dt=0.01;           % dt=input('Time step  ');
Duration=100;             %Duration=input('Time duration  ');
Findx=1;                %Filter index =1 -  use a filter to handle the direct pass-through problem. 

time=[dt:dt:Duration]';
Nt=length(time);

%%      impulse function
forcevec=zeros(Nt,1);
forcevec(1,1)=S;

%%

ll=length(forcevec);
force(1,:)=0;
force(2:ll+1,1)=time;
force(2:ll+1,2)=forcevec;
forcevec=forcevec';



 plot(force(:,1), force(:,2))


%The 10-DOF Linear System

n=7;           %no of dof

m=[2500*ones(1,n)];

mass=diag(m);

k=10^6*7.5*ones(1,n);

stiff=zeros(n);
stiff(n,n)=k(n);stiff(n,n-1)=-k(n);stiff(1,1)=k(1)+k(2);stiff(1,2)=-k(2);
for i=2:n-1
    stiff(i,i)=k(i)+k(i+1);
    stiff(i,i+1)=-k(i+1);
    stiff(i,i-1)=-k(i);
end

[phi,lambda]=eig(stiff,mass);
lambda=diag(lambda);
omega=sort(sqrt(lambda));       %freq in rad/sec
freq=omega/2/pi         % freq in hz

[freq,indx]=sort(freq,'ascend');
phi1=zeros(size(phi));

for i=1:length(freq); 
    phi1(:,i)=phi(:,indx(i)); 
end
phi=phi1;           % this produces mass normalized mode shape itself

%damping matrix construction
zeta=0.03*ones(1,n) ;      %damping ratios

for i=1:n
    omega_d(i)=omega(i)/(sqrt(1-(zeta(i))^2));
    
    I1_pre(i,:)=firstI(zeta(i),omega(i),omega_d(i),time);
     I1(i,:)=conv(forcevec,I1_pre(i,:))*dt;
     I1_ul(i,:)=I1(i,1:length(forcevec));
     
     eta(i,:)=1/omega_d(i)*I1_ul(i,:);
     
     I2_pre(i,:)=secondI(zeta(i),omega(i),omega_d(i),time);
     I2(i,:)=conv(forcevec,I2_pre(i,:))*dt;
     I2_ul(i,:)=I2(i,1:length(forcevec));
     
     etadot(i,:)=-zeta(i)*omega(i)*eta(i,:)+I2_ul(i,:);
     etaddot(i,:)=forcevec-2*zeta(i)*omega(i)*etadot(i,:)-(omega(i))^2*eta(i,:);
      
      I1w_pre(i,:)=firstI_omega(zeta(i), omega(i), omega_d(i), time);
      I1w(i,:)=conv(forcevec,I1w_pre(i,:))*dt;
      I1w_ul(i,:)=I1w(i,1:length(forcevec));
      
      I2w_pre(i,:)=secondI_omega(zeta(i), omega(i), omega_d(i), time);
      I2w(i,:)=conv(forcevec,I2w_pre(i,:))*dt;
      I2w_ul(i,:)=I2w(i,1:length(forcevec));     
      
      etaddot_w(i,:)= -(1-2*(zeta(i))^2)/sqrt(1-(zeta(i))^2)*(I1_ul(i,:)+omega(i)* I1w_ul(i,:))...
                                            -2*zeta(i)*(I2_ul(i,:)+omega(i)* I2w_ul(i,:));
      
      I1z_ul(i,:)=omega(i)/sqrt(1-(zeta(i))^2)*I2w_ul(i,:);
      I2z_ul(i,:)=-omega(i)/sqrt(1-(zeta(i))^2)*I1w_ul(i,:);
      
       etaddot_z(i,:)=omega(i)/sqrt(1-(zeta(i))^2)*(zeta(i)*(3-2*(zeta(i))^2)/(1-(zeta(i))^2)*I1_ul(i,:)-(1-(zeta(i))^2)*I1z_ul(i,:))...
                                        -2*omega(i)*(I2_ul(i,:)+zeta(i)* I2z_ul(i,:));    
end

diagphi=diag(phi);


for act_loc=1%:n
actphi=phi(act_loc,:);
Q1=diagphi.*actphi';

for i=1:length(forcevec)
    Q11(:,i)=Q1.*etaddot_w(:,i);
    Q11_new(:,:,i)=diag(Q11(:,i));              % matrix y1 with partial derivative with omega
    
     Q22(:,i)=Q1.*etaddot_z(:,i);
    Q22_new(:,:,i)=diag(Q22(:,i));              % matrix y1 with partial derivative with zeta   
    
       Q33(:,:,i)=ones(n,1)*(actphi.*eta(:,i)');
       
       Q44(:,:,i)=phi.*(ones(n,1)*eta(:,i)');
end


QQ=repmat(Q33,1,n);

QQ(:,n*(act_loc-1)+1:act_loc*n,:)=zeros(n,n,length(forcevec));
QQ(:,n*(act_loc-1)+1:act_loc*n,:)=Q44;

QQ(act_loc,:,:)=2*QQ(act_loc,:,:);

 fish_pre=[Q11_new, Q22_new, QQ];
 
 %% distinct mode evaluation
for mo=1:n
    tic
%     mode_omega(:,:,:,mo)=fish_pre(:,mo,:);
%     mode_zeta(:,:,:,mo)=fish_pre(:,n+mo,:);
    
    mode_omega(1,mo,:)=fish_pre(mo,mo,:);
    mode_zeta(1,mo,:)=fish_pre(mo,n+mo,:);
    mode_shapes(:,:,:,mo)=fish_pre(:,2*n+mo:n:size(fish_pre,2),:);
    
    mode_all(:,:,:,mo)=fish_pre(:,[mo n+mo 2*n+mo:n:size(fish_pre,2)],:);
    
    for i=1:length(forcevec)
%     fisher(:,:,i)=fish_pre(:,:,i)*fish_pre(:,:,i)';
    
    fisher_modeomega(1,mo,:)=mode_omega(1,mo,:).^2;
    fisher_modezeta(1,mo,:)=mode_zeta(1,mo,:).^2;
    fisher_modeshapes(:,:,i,mo)=mode_shapes(:,:,i,mo)'*mode_shapes(:,:,i,mo);
    
    fisher_modeall(:,:,i,mo)=mode_all(:,:,i,mo)'*mode_all(:,:,i,mo);
    
    end

% for i=1:length(forcevec)
% %     fisher(:,:,i)=fish_pre(:,:,i)*fish_pre(:,:,i)';
%     
%     fisher_modeomega(:,:,i,mo)=mode_omega(:,:,i,mo)'*mode_omega(:,:,i,mo);
%     fisher_modezeta(:,:,i,mo)=mode_zeta(:,:,i,mo)'*mode_zeta(:,:,i,mo);
%     fisher_modeshapes(:,:,i,mo)=mode_shapes(:,:,i,mo)'*mode_shapes(:,:,i,mo);
%     
% end
toc
    
end

for i=1:n
    fisherinf_modeomega(1,i)=dt*trapz(fisher_modeomega(1,i,:));
    fisherinf_modezeta(1,i)=dt*trapz(fisher_modezeta(1,i,:));
    for j=1:n
        for mo=1:n
            fisherinf_modeshapes(j,i,mo)=dt*trapz(fisher_modeshapes(j,i,:,mo));
        end
    end
end

for i=1:n+2 %% this fisher consists modeshape and freq zeta
    for j=1:n+2
        for mo=1:n
            fisherinf_modeall(j,i,mo)=dt*trapz(fisher_modeall(j,i,:,mo));
        end
    end
end

    
      


    Opt_modeomega(act_loc,:)=fisherinf_modeomega;
    Opt_modezeta(act_loc,:)=fisherinf_modezeta;

for mo=1:n
%     Dopt_modeshapes(act_loc,mo)=det(fisherinf_modeshapes(:,:,mo));
%     Aopt_modeshapes(act_loc,mo)=trace(inv(fisherinf_modeshapes(:,:,mo)));
    Topt_modeshapes(act_loc,mo)=trace(fisherinf_modeshapes(:,:,mo));
     Topt_modeall(act_loc,mo)=trace(fisherinf_modeall(:,:,mo));
     
     Trans(:,:,mo)=diag([1/omega(mo), 1/zeta(mo), ones(1,n)]);   
     Normalized_FishAll(:,:,mo)=inv(Trans(:,:,mo))'*fisherinf_modeall(:,:,mo)*inv(Trans(:,:,mo));
     Norm_Topt_All(act_loc,mo)=trace(Normalized_FishAll(:,:,mo));
     
     
     
end
 
end