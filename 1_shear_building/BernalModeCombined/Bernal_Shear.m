% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [ S, V ] = Bernal_Shear( Undamaged_Phi, Undamaged_Omega, Damaged_Phi, Damaged_Omega, Mass_global  )

 v_un=(Undamaged_Phi'*Mass_global*Undamaged_Phi)^0.5;
 Lam_un=diag((Undamaged_Omega*2*pi).^2);
 
 Flex_un=Undamaged_Phi*inv(v_un)*inv(Lam_un)*inv(v_un)*Undamaged_Phi';
 
  v_dam=(Damaged_Phi'*Mass_global*Damaged_Phi)^0.5;
 Lam_dam=diag((Damaged_Omega*2*pi).^2);
 
 Flex_dam=Damaged_Phi*inv(v_dam)*inv(Lam_dam)*inv(v_dam)*Damaged_Phi';
 
 Flex_del=Flex_dam-Flex_un;
 
 [U,S,V]=svd(Flex_del);


end

