%Demo: example use of frequency-domain identification of radiation models
%of marine structures based on hydrodynamic data including 
%infinite-frequency added mass.
%
% Created by Tristan Perez (tristan.perez@ntnu.no)
% Date 2009/9/1, Trondheim, Norway.
% Revision:

clear all

% Load the shared WAMIT catalogue data (structure vessel).
load('fpso.mat','vessel');

%Extract the data from the vessel structure

Dof = [3,3]; %Use coupling 3-3 heave-heave
Nf = length(vessel.freqs);
W=vessel.freqs(1:Nf-1)';
Ainf=vessel.A(Dof(1),Dof(2),Nf);

A = reshape(vessel.A(Dof(1),Dof(2),1:Nf-1),1,length(W))';
B = reshape(vessel.B(Dof(1),Dof(2),1:Nf-1),1,length(W))';

%Define the structure with identification algorithm options
FDIopt.OrdMax     = 20;
FDIopt.AinfFlag   = 1;
FDIopt.Method     = 2;
FDIopt.Iterations = 20;
FDIopt.PlotFlag   = 0;
FDIopt.LogLin     = 1;
FDIopt.wsFactor   = 0.1;  
FDIopt.wminFactor = 0.1;
FDIopt.wmaxFactor = 5;

%call identification routine
[Krad,Ainf_hat]=FDIRadMod(W,A,Ainf,B,FDIopt,Dof);

