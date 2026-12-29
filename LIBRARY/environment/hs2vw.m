function  Vw = hs2vw(Hs)
% This function converts the significant wave height Hs into an equivalent wind
% speed Vw according to 
% 
%        Vwc= sqrt((Hs*g/0.21));
%
% Use:  [Vw]=hs2vw(Hs)
% Hs -Significant wave height [m].
% Vw -Wind speed [m/s]

constant = mssConstants();
g = constant.g;
Vw = sqrt((Hs*g/0.21));
