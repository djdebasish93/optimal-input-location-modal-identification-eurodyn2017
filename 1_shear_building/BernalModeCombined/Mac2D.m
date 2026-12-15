% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [ MAC ] = Mac2D( AnalyticalPhi, ExperimentalPhi )

  for i=1:size(AnalyticalPhi,2)
      for j=1:size(ExperimentalPhi,2)
            MAC(i,j)= (abs(AnalyticalPhi(:,i)'*ExperimentalPhi(:,j)))^2/...
                ((AnalyticalPhi(:,i)'*AnalyticalPhi(:,i))*(ExperimentalPhi(:,j)'*ExperimentalPhi(:,j)));
      end
  end


end

