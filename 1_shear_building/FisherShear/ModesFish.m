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

%%                 random white noise                             
% if Findx==1
%    filter_order = 6;
%    filter_cutoff = 20; %Hz
%    [filt_num,filt_den] = butter(filter_order,filter_cutoff*2*dt);
%    Nt2=Nt+2*filter_order;
% else
%    Nt2=Nt;
% end;
% 
% forcevec=S*randn(Nt2,1);
% 
% if Findx==1
%    forcevec= filter(filt_num,filt_den,forcevec);
%    forcevec= forcevec(Nt2-Nt+1:end,:);
% end;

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


for act_loc=1:n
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
% for mo=1:n
% %     mode_omega(:,:,:,mo)=fish_pre(:,mo,:);
% %     mode_zeta(:,:,:,mo)=fish_pre(:,n+mo,:);
%     
%     mode_omega(1,mo,:)=fish_pre(mo,mo,:);
%     mode_zeta(1,mo,:)=fish_pre(mo,n+mo,:);
%     mode_shapes(:,:,:,mo)=fish_pre(:,2*n+mo:n:size(fish_pre,2),:);
%     
%     for i=1:length(forcevec)
% %     fisher(:,:,i)=fish_pre(:,:,i)*fish_pre(:,:,i)';
%     
%     fisher_modeomega(1,mo,:)=mode_omega(1,mo,:).^2;
%     fisher_modezeta(1,mo,:)=mode_zeta(1,mo,:).^2;
%     fisher_modeshapes(:,:,i,mo)=mode_shapes(:,:,i,mo).'*mode_shapes(:,:,i,mo);
%     
%     end
% 
% % for i=1:length(forcevec)
% % %     fisher(:,:,i)=fish_pre(:,:,i)*fish_pre(:,:,i)';
% %     
% %     fisher_modeomega(:,:,i,mo)=mode_omega(:,:,i,mo)'*mode_omega(:,:,i,mo);
% %     fisher_modezeta(:,:,i,mo)=mode_zeta(:,:,i,mo)'*mode_zeta(:,:,i,mo);
% %     fisher_modeshapes(:,:,i,mo)=mode_shapes(:,:,i,mo)'*mode_shapes(:,:,i,mo);
% %     
% % end
% 
%     
% end
% 
% for i=1:n
% fisherinf_modeomega(1,i)=dt*trapz(fisher_modeomega(1,i,:));
% fisherinf_modezeta(1,i)=dt*trapz(fisher_modezeta(1,i,:));
% 
% for j=1:n
%     for mo=1:n
%     fisherinf_modeshapes(j,i,mo)=dt*trapz(fisher_modeshapes(j,i,:,mo));
%     end
% end
% end
% 
% 
%     Opt_modeomega(act_loc,:)=fisherinf_modeomega;
%     Opt_modezeta(act_loc,:)=fisherinf_modezeta;
% 
% for mo=1:n
% %     Dopt_modeshapes(act_loc,mo)=det(fisherinf_modeshapes(:,:,mo));
% %     Aopt_modeshapes(act_loc,mo)=trace(inv(fisherinf_modeshapes(:,:,mo)));
%     Topt_modeshapes(act_loc,mo)=trace(fisherinf_modeshapes(:,:,mo));
%         
% end

%% combined mode evaluation
modeNos=1:4;

for i=1:length(forcevec)
%     fisher(:,:,i)=fish_pre(:,:,i)*fish_pre(:,:,i)';
    
    fisher_omega(:, :, i)=Q11_new(modeNos, modeNos, i)'*Q11_new(modeNos, modeNos, i);
%     modifisher_omega(:,:,i)=Q11_new(:,:,i)*Q11_new(:,:,i)';
    
   fisher_zeta(:, :, i)=Q22_new(modeNos, modeNos, i)'*Q22_new(modeNos, modeNos, i);
%     modifisher_zeta(:,:,i)=Q22_new(:,:,i)*Q22_new(:,:,i)';
    
	fisher_phi(:,:,i)=QQ(:,1:numel(modeNos)*n,i)'*QQ(:,1:numel(modeNos)*n,i);
    modifisher_phi(:,:,i)=QQ(:,1:numel(modeNos)*n,i)*QQ(:,1:numel(modeNos)*n,i)';
end

for i=1:numel(modeNos)
    for j=1:numel(modeNos)
%         fisherinf(i,j)=dt*trapz(fisher(i,j,:));
        
        fisherinf_omega(i,j)=dt*trapz(fisher_omega(i,j,:));
%         modifisherinf_omega(i,j)=dt*trapz(modifisher_omega(i,j,:));
        
        fisherinf_zeta(i,j)=dt*trapz(fisher_zeta(i,j,:));
%         modifisherinf_zeta(i,j)=dt*trapz(modifisher_zeta(i,j,:));
  
    end
end

for i=1:size(fisher_phi,1)
    for j=1:size(fisher_phi,2)
          fisherinf_phi(i,j)=dt*trapz(fisher_phi(i,j,:));
       end
end     
        
for i=1:size(modifisher_phi,1)
    for j=1:size(modifisher_phi,2)
        modifisherinf_phi(i,j)=dt*trapz(modifisher_phi(i,j,:));
               end
end

% fish(:,:,act_loc)=fisherinf;

fish_omega(:,:,act_loc)=fisherinf_omega;
% modifish_omega(:,:,act_loc)=modifisherinf_omega;

fish_zeta(:,:,act_loc)=fisherinf_zeta;
% modifish_zeta(:,:,act_loc)=modifisherinf_zeta;

fish_phi(:,:,act_loc)=fisherinf_phi;
modifish_phi(:,:,act_loc)=modifisherinf_phi;

% Dopt(act_loc)=det(fish(:,:,act_loc));
%  Aopt(act_loc)=trace(inv(fish(:,:,act_loc)));
%  Topt(act_loc)=trace(fish(:,:,act_loc));
 
%  Dopt_omega(act_loc)=det(fish_omega(:,:,act_loc));
%  Aopt_omega(act_loc)=trace(inv(fish_omega(:,:,act_loc)));
 Topt_omega(act_loc)=trace(fish_omega(:,:,act_loc));
 
%   Doptmodi_omega(act_loc)=det(modifish_omega(:,:,act_loc));
%  Aoptmodi_omega(act_loc)=trace(inv(modifish_omega(:,:,act_loc)));
%  Toptmodi_omega(act_loc)=trace(modifish_omega(:,:,act_loc));
 
 
%  Dopt_zeta(act_loc)=det(fish_zeta(:,:,act_loc));
%  Aopt_zeta(act_loc)=trace(inv(fish_zeta(:,:,act_loc)));
 Topt_zeta(act_loc)=trace(fish_zeta(:,:,act_loc));
 
%   Doptmodi_zeta(act_loc)=det(modifish_zeta(:,:,act_loc));
%  Aoptmodi_zeta(act_loc)=trace(inv(modifish_zeta(:,:,act_loc)));
%  Toptmodi_zeta(act_loc)=trace(modifish_zeta(:,:,act_loc));
 
%     Dopt_phi(act_loc)=det(fish_phi(:,:,act_loc));
%  Aopt_phi(act_loc)=trace(inv(fish_phi(:,:,act_loc)));
 Topt_phi(act_loc)=trace(fish_phi(:,:,act_loc));
 
%    Doptmodi_phi(act_loc)=det(modifish_phi(:,:,act_loc));
%  Aoptmodi_phi(act_loc)=trace(inv(modifish_phi(:,:,act_loc)));
 Toptmodi_phi(act_loc)=trace(modifish_phi(:,:,act_loc));

 
end

%% Topt of mode shape plot
% dof=0:6;
% 
% % for mode shapes
% Topti=[1.177661943 1.165183581 1.144707372 1.115885543 1.085018627 1.046236474 1];
% 
% 
% 
% figure(1)
% plot(dof,Topti);
% 
% set(gca, ...
%   'Box'         , 'on'     , ...
%   'TickDir'     , 'in'     , ...
%   'TickLength'  , [.015 .015] , ...
%   'XMinorTick'  , 'off'      , ...
%   'YMinorTick'  , 'off'      , ...
%   'XGrid'       , 'on'      , ...
%   'YGrid'       , 'off'      , ...
%   'LineWidth'   , 2         );
% xlabel('Degree of Freedom','fontsize',24,'fontweight','bold','FontName','Times New Roman');
% set(gca,'FontSize',24,'fontweight','bold','linewidth',1.5)
% xlim([0 6])
% 
% set(gca,'Xtick',0:1:6, 'XTickLabel',{'DOF 7', 'DOF 6', 'DOF 5', 'DOF 4', 'DOF 3', 'DOF 2', 'DOF 1'})
% % set(hAx(2),'XTickLabel',[]);
% 
% ylabel('Normalized T-Optimality','fontsize',24,'fontweight','bold','FontName','Times New Roman');
% % ylim([1 1.2])


%% Topt of omega plot
dof=0:6;

% for omega

Topti=[1.139179302 1.134288578 1.125896338 1.076816634 1.066389156 1.06598651 1];

figure(1)
plot(dof,Topti);

set(gca, ...
  'Box'         , 'on'     , ...
  'TickDir'     , 'in'     , ...
  'TickLength'  , [.015 .015] , ...
  'XMinorTick'  , 'off'      , ...
  'YMinorTick'  , 'off'      , ...
  'XGrid'       , 'on'      , ...
  'YGrid'       , 'off'      , ...
  'LineWidth'   , 2         );
xlabel('Degree of Freedom','fontsize',24,'fontweight','bold','FontName','Times New Roman');
set(gca,'FontSize',24,'fontweight','bold','linewidth',1.5)
xlim([0 6])

set(gca,'Xtick',0:1:6, 'XTickLabel',{'DOF 7', 'DOF 3', 'DOF 2', 'DOF 6', 'DOF 4', 'DOF 1', 'DOF 5'})
% set(hAx(2),'XTickLabel',[]);

ylabel('Normalized T-Optimality','fontsize',24,'fontweight','bold','FontName','Times New Roman');
% ylim([1 1.2])





