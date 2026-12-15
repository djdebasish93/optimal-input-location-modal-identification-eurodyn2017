% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [ Final_Freq, Final_Zeta, Mac, Final_ModeShapes, Mass_global, Err_Freq, Err_Damp,  Err_Mac] = AllFuncShear( Dof_Nos, Mass, Stiff, ForceDof )

Damping_ratio=0.03;

[ Mass_global, Stiff_global, Damp_global, Omega_Hz, Exactphi ] = MatrixCal( Dof_Nos, Mass, Stiff, Damping_ratio );

Noise_percen=0;

Time_step=0.01;

 [ Acc_noise ] = ResponseCal( Dof_Nos, ForceDof, Noise_percen, Mass_global, Stiff_global, Damp_global, Time_step );
 
 cut=2*Dof_Nos;
 [ Final_Freq, Final_Zeta, Final_ModeShapes ] = EraOutput( Acc_noise', cut, Time_step  );
 
  MAC  = Mac2D( Exactphi, Final_ModeShapes );
  Mac=diag(MAC);
  
  Err_Freq=zeros(1,Dof_Nos);
  Err_Damp=zeros(1,Dof_Nos);
  Err_Mac=zeros(1,Dof_Nos);
  
  for i=1:Dof_Nos
    Err_Freq(i)=(Final_Freq(i)-Omega_Hz(i))/Omega_Hz(i)*100;
    Err_Damp(i)=(Final_Zeta(i)-Damping_ratio*100)/(Damping_ratio*100)*100;
    Err_Mac(i)=(1-Mac(i))*100;
  end


end

