% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [I1_pre, I1w_pre, I2_pre, I2w_pre]=modaljacobs(zeta, omega,omega_d,time)

I1_pre=exp(-zeta*omega*time).*sin(omega_d*time);
I1w_pre=time.*exp(-zeta*omega*time).*(sqrt(1-zeta^2)*cos(omega_d*time)-zeta*sin(omega_d*time));
I2_pre=exp(-zeta*omega*time).*cos(omega_d*time);
I2w_pre=-time.*exp(-zeta*omega*time).*(sqrt(1-zeta^2)*sin(omega_d*time)+zeta*cos(omega_d*time));