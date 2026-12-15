% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function I2w_pre=secondI_omega(zeta, omega,omega_d,time)

I2w_pre=-time.*exp(-zeta*omega*time).*(sqrt(1-zeta^2)*sin(omega_d*time)+zeta*cos(omega_d*time));