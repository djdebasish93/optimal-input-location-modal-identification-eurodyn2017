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

    
    %% Fisher Information Matrix (Modal Parameter Identification)
    
  %% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Excitation data
Force_amp=100;          %S=input('Force intensity of white noise   ');
Time_step=0.0005;           % dt=input('Time step  ');
Duration=4;         %Duration=input('Time duration  ');

Time_series=(Time_step:Time_step:Duration)';        %time series
Nt=length(Time_series);

% rayleigh damping
zeta=0.03*ones(1,Dof_nos);      %damping ratios
omega=Omega_rad;

%%      impulse function
Force_vec=zeros(Nt,1);
Force_vec(1,1)=Force_amp;

len_forcevec=length(Force_vec);
force(1,:)=0;
force(2:len_forcevec+1,1)=Time_series;
force(2:len_forcevec+1,2)=Force_vec;

Timecal=force(:,1);
Forcecal=force(:,2);

time=Timecal;
forcevec=Forcecal';
dt=Time_step;
phi=Exactphi;


n=18; % no of modes want to identify

for i=1:n
    omega_d(i)=omega(i)*(sqrt(1-(zeta(i))^2));
    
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

% combs1=nchoosek([2:2:18],1);


for act_loc=2:2:18
    act_loc
    tic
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
    fisher_modeshapes(:,:,i,mo)=mode_shapes(:,:,i,mo).'*mode_shapes(:,:,i,mo);
    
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
 toc
 
  %% combined mode evaluation
% modeNos=1:2;
% 
% for i=1:length(forcevec)
% %     fisher(:,:,i)=fish_pre(:,:,i)*fish_pre(:,:,i)';
%     
%     fisher_omega(:, :, i)=Q11_new(modeNos, modeNos, i)'*Q11_new(modeNos, modeNos, i);
% %     modifisher_omega(:,:,i)=Q11_new(:,:,i)*Q11_new(:,:,i)';
%     
%    fisher_zeta(:, :, i)=Q22_new(modeNos, modeNos, i)'*Q22_new(modeNos, modeNos, i);
% %     modifisher_zeta(:,:,i)=Q22_new(:,:,i)*Q22_new(:,:,i)';
%     
% 	fisher_phi(:,:,i)=QQ(:,1:numel(modeNos)*n,i)'*QQ(:,1:numel(modeNos)*n,i);
%     modifisher_phi(:,:,i)=QQ(:,1:numel(modeNos)*n,i)*QQ(:,1:numel(modeNos)*n,i)';
% end
% 
% for i=1:numel(modeNos)
%     for j=1:numel(modeNos)
% %         fisherinf(i,j)=dt*trapz(fisher(i,j,:));
%         
%         fisherinf_omega(i,j)=dt*trapz(fisher_omega(i,j,:));
% %         modifisherinf_omega(i,j)=dt*trapz(modifisher_omega(i,j,:));
%         
%         fisherinf_zeta(i,j)=dt*trapz(fisher_zeta(i,j,:));
% %         modifisherinf_zeta(i,j)=dt*trapz(modifisher_zeta(i,j,:));
%   
%     end
% end
% 
% for i=1:size(fisher_phi,1)
%     for j=1:size(fisher_phi,2)
%           fisherinf_phi(i,j)=dt*trapz(fisher_phi(i,j,:));
%        end
% end     
%         
% for i=1:size(modifisher_phi,1)
%     for j=1:size(modifisher_phi,2)
%         modifisherinf_phi(i,j)=dt*trapz(modifisher_phi(i,j,:));
%                end
% end
% 
% % fish(:,:,act_loc)=fisherinf;
% 
% fish_omega(:,:,act_loc)=fisherinf_omega;
% % modifish_omega(:,:,act_loc)=modifisherinf_omega;
% 
% fish_zeta(:,:,act_loc)=fisherinf_zeta;
% % modifish_zeta(:,:,act_loc)=modifisherinf_zeta;
% 
% fish_phi(:,:,act_loc)=fisherinf_phi;
% modifish_phi(:,:,act_loc)=modifisherinf_phi;
% 
% % Dopt(act_loc)=det(fish(:,:,act_loc));
% %  Aopt(act_loc)=trace(inv(fish(:,:,act_loc)));
% %  Topt(act_loc)=trace(fish(:,:,act_loc));
%  
% %  Dopt_omega(act_loc)=det(fish_omega(:,:,act_loc));
% %  Aopt_omega(act_loc)=trace(inv(fish_omega(:,:,act_loc)));
%  Topt_omega(act_loc)=trace(fish_omega(:,:,act_loc));
%  
% %   Doptmodi_omega(act_loc)=det(modifish_omega(:,:,act_loc));
% %  Aoptmodi_omega(act_loc)=trace(inv(modifish_omega(:,:,act_loc)));
% %  Toptmodi_omega(act_loc)=trace(modifish_omega(:,:,act_loc));
%  
%  
% %  Dopt_zeta(act_loc)=det(fish_zeta(:,:,act_loc));
% %  Aopt_zeta(act_loc)=trace(inv(fish_zeta(:,:,act_loc)));
%  Topt_zeta(act_loc)=trace(fish_zeta(:,:,act_loc));
%  
% %   Doptmodi_zeta(act_loc)=det(modifish_zeta(:,:,act_loc));
% %  Aoptmodi_zeta(act_loc)=trace(inv(modifish_zeta(:,:,act_loc)));
% %  Toptmodi_zeta(act_loc)=trace(modifish_zeta(:,:,act_loc));
%  
% %     Dopt_phi(act_loc)=det(fish_phi(:,:,act_loc));
% %  Aopt_phi(act_loc)=trace(inv(fish_phi(:,:,act_loc)));
%  Topt_phi(act_loc)=trace(fish_phi(:,:,act_loc));
%  
% %    Doptmodi_phi(act_loc)=det(modifish_phi(:,:,act_loc));
% %  Aoptmodi_phi(act_loc)=trace(inv(modifish_phi(:,:,act_loc)));
%  Toptmodi_phi(act_loc)=trace(modifish_phi(:,:,act_loc));
 
 
 
 
end