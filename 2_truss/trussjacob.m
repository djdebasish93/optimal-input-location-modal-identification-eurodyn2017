% -------------------------------------------------------------------------
% Part of the code for: D. Jana, K. Prajapat, S. Mukhopadhyay, S. Ray Chaudhuri (2017).
% "Optimal Input Location for Modal Identification"
% Procedia Engineering. https://doi.org/10.1016/j.proeng.2017.09.228
% If you use this code, please cite the paper above. (MIT License)
% -------------------------------------------------------------------------
function [fkp]=trussjacob(n,m,xk,a,a1)
% element information
x1=xk(1:n);                                 
x2=xk(n+1:2*n);                                 

% fkp=zeros(10,11);
for i=1:m
    K1=zeros(n);
    p=a(i,:);
    s=a(:,2);
    T=[  cos(s(i))   sin(s(i))       0         0;
        -sin(s(i))   cos(s(i))       0         0;
              0         0       cos(s(i))    sin(s(i));
              0         0      -sin(s(i))    cos(s(i))];
          k=[1 0 -1 0;
             0 0  0 0;
             -1 0 1 0;
             0  0 0 0];
  smd=T'*k*T;
          for j=1:4          
            for k=1:4
               if p(2+j)~=0 
                 if p(2+k)~=0
                    ii=p(2+j);
                    jj=p(2+k);
                    K1(ii,jj)=K1(ii,jj)+smd(j,k);
                  
                end
                  end
              end
          end  
          
%           size(K1)
%           size(x1)
%           size(x2)
%           size(a1)
%    
%      dj=K1*x1'+K1*x2*a1
           fkp(:,i)=K1*x1'+K1*x2'*a1;
end
% K1
end         





% load s1.txt;load s2.txt;load s3.txt;load s4.txt;load s5.txt;load s6.txt;load s7.txt;load s8.txt;load s9.txt;load s10.txt;load s11.txt;
% x=xk(1:n); fkp1=zeros(n,11);
% fkp1(:,1)=s1*x;fkp1(:,2)=s2*x;fkp1(:,3)=s3*x;
% fkp1(:,4)=s4*x;fkp1(:,5)=s5*x;fkp1(:,6)=s6*x;
% fkp1(:,7)=s7*x;fkp1(:,8)=s8*x;fkp1(:,9)=s9*x;
% fkp1(:,10)=s10*x;fkp1(:,11)=s11*x;
% %%%%derivative with respect to c%%%%%
% damp=x4*mass+x5*stiff;
% xp=xk(n+1:2*n); 
% fcp=zeros(n,11);
% fcp(:,1)=s1*xp;fcp(:,2)=s2*xp;fcp(:,3)=s3*xp;
% fcp(:,4)=s4*xp;fcp(:,5)=s5*xp;fcp(:,6)=s6*xp;
% fcp(:,7)=s7*xp;fcp(:,8)=s8*xp;fcp(:,9)=s9*xp;
% fcp(:,10)=s10*xp;fcp(:,11)=s11*xp;
% 
% fkp=fkp1+fcp*x5;