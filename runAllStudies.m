clear
clc
close all

parameterStudy('Ha',[0 1 2 3 4]);

parameterStudy('beta',[0.5 1 2 5]);

parameterStudy('Pr',[3 5 7 10]);

parameterStudy('Nb',[0.1 0.3 0.5 0.7]);

parameterStudy('Nt',[0.0 0.1 0.2 0.3]);

parameterStudy('Ec',[0.0 0.2 0.4 0.6]);

parameterStudy('Kr',[0.0 0.1 0.2 0.3]);
disp(' ');
disp('===========================================')
disp(' ALL PARAMETER STUDIES COMPLETED ')
disp('===========================================')