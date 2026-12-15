% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
clc
clear all
close all

load reqd_freq2.mat 
load reqd_zeta2.mat 
load reqd_modeshapes2.mat 

load Exactphi.mat

Dof_nos=18;







%% for drawing figures of mode shapes

Nos_idmodes=4;

 unit_Phi=zeros(Dof_nos,Nos_idmodes);
for i=1:Nos_idmodes
    unit_Phi(:,i)=reqd_modeshapes2(1:Dof_nos,i)./max(reqd_modeshapes2(1:Dof_nos,i));
end                 

% for i=1:Nos_idmodes
%     unit_Phi(:,i)=Exactphi(1:Dof_nos,i)./max(Exactphi(1:Dof_nos,i));
% end       

Reqd_phi=reqd_modeshapes2;

  for i=1:5
      for j=1:Nos_idmodes
 MAC_value(i,j)= (abs(Exactphi(:,i)'*Reqd_phi(:,j)))^2/...
     ((Exactphi(:,i)'*Exactphi(:,i))*(Reqd_phi(:,j)'*Reqd_phi(:,j)));
      end
  end

  Member_nos=19;

Length_panel=0.6;
Height_truss=0.2;
Hypoteneus=sqrt((0.5*Length_panel)^2+Height_truss^2);
Angle_member=atan(Height_truss*2/Length_panel);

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